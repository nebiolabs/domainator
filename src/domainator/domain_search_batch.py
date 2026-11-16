"""Search a database for many references in one pass, keeping each reference's hits apart.

Each profile of the -r/--reference files is a query: each HMM, covariance model, or reference
sequence. Each query gets the hits that domain_search would find for it alone, but the database
is read and parsed only once for all of them, which is much faster than running domain_search
once per query when, as for large databases, parsing is the slow step:

    domainator domain_search_batch -i uniprot.fasta -r Pfam-A.hmm --max_hits 1000 --genbank_dir_out pfam_hits

Queries don't compete with each other: a protein that several queries hit is a hit of each of
them, with that query's Domain_Search best-hit annotation. The references named by --decoys or
--decoys_file are not queries, but compete with every query, as in domain_search: a CDS or
protein whose best hit is a decoy is not a hit of any query. So each query's hits are the hits of
domain_search with the same options and only that query and the decoys as references. Every
reference must have a different name, because queries are named after their references.

--max_hits applies to each query: each keeps its best-scoring --max_hits hits. --dedup applies to
each query's hits, and --pad aligns each query's hits with each other.

--genbank_dir_out and --fasta_dir_out write a file for each query into a directory: <query>.gb or
<query>.fasta, where characters other than letters, digits, '.', '_' and '-' in the query name
become '_'. A query without hits gets an empty file. -o/--genbank_out and --fasta_out write the
hits of every query to one file, where a record that several queries hit appears once for each.

Without --max_hits or --pad, hits are written as they are found, in input order, and the one-file
outputs interleave the queries. Otherwise they are written after the search completes: query by
query, in the order of the references, and best first.

Writing the per-query files as hits are found (without --max_hits or --pad) keeps a file open for
each query and per-query output, so many queries can exceed the system's limit on open files; give
--max_hits, which writes the files one at a time, if it does. With --max_hits, the search holds
up to --max_hits hits per query in memory.
"""

import os
import re
from collections import defaultdict
from contextlib import ExitStack
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple, Union

from Bio.SeqRecord import SeqRecord

from domainator import domainate, select_by_cds
from domainator.cli.common import add_output, add_seq_outputs, check_outputs, declare_outputs, tool_parser
from domainator.dedup import RecordDeduplicator, TopHits
from domainator.domain_search import (SEARCH_MITIGATION_OPTIONS, _domain_search_worker, _search_task_results,
                                      add_search_arguments, check_search_options, prepare_search, search_description,
                                      shared_references, whole_contig_guidance)
from domainator.errors import InputError
from domainator.output_guardrails import max_output_gb_to_bytes
from domainator.outputs import OutputBudget, SeqOutputs
from domainator.seqio import db_name_from_path
from domainator.taxonomy import NCBITaxonomy

GENBANK_EXTENSION = ".gb"
FASTA_EXTENSION = ".fasta"
_SPARE_OPEN_FILES = 256  # for the inputs, the worker pool, and everything else


class _domain_search_batch_worker(_domain_search_worker):
    """Pool task: search one partition or batch of records, and return its hits by query."""

    def __call__(self, task) -> List[Tuple[str, SeqRecord]]:
        """Search one task (see _domain_search_worker).

        Returns:
            (query, hit) pairs: in input order, or, with max_hits, at most max_hits hits of each
            query (the best of this task), grouped by query.
        """
        decoys = frozenset(self.decoy_names or ())
        if self.max_hits is None:
            out = list()
            for query, rec in domainate._domainate_by_query(self._records(task), decoys=decoys, **self._domainate_options()):
                out.extend((query, hit) for hit in self._outputs_for(rec))
            return out
        top_hits: Dict[str, TopHits] = {}
        for query, rec in domainate._domainate_by_query(self._records(task), decoys=decoys, **self._domainate_options()):
            query_hits = top_hits.get(query)
            if query_hits is None:
                query_hits = top_hits[query] = TopHits(self.max_hits, self.dedup)
            for hit in self._outputs_for(rec):
                query_hits.add(hit)
        return [(query, hit) for query, query_hits in top_hits.items() for hit in query_hits.records()]


def batch_queries(reference_groups: dict, reference_files: Sequence[str], decoys: Optional[Iterable[str]] = None) -> List[str]:
    """The queries of a batch search: the names of the references that are not decoys, in the
    order of ``reference_files``, and in each file, in the order of its references.

    Args:
        reference_groups: the references, as domainate.read_references reads them.
        reference_files: the files they were read from.
        decoys: the names of the decoy references.

    Raises:
        InputError: if two references have the same name.
    """
    decoys = set(decoys or ())
    queries = list()
    seen_names: Set[str] = set()
    seen_databases = set()
    for file in reference_files:
        database = db_name_from_path(file)
        for algorithm, databases in reference_groups.items():
            if database not in databases or (algorithm, database) in seen_databases:
                continue
            seen_databases.add((algorithm, database))
            for name in databases[database]:
                if name in seen_names:
                    raise InputError(f"More than one reference is named {name!r}. domain_search_batch names each query "
                                     "after its reference, so every reference must have a different name.")
                seen_names.add(name)
                if name not in decoys:
                    queries.append(name)
    return queries


def query_file_names(queries: Iterable[str]) -> Dict[str, str]:
    """The file name stem of each query's per-query output: its name, with every character other
    than a letter, digit, '.', '_' or '-' replaced by '_' (and a leading '_' for a name that would
    otherwise start with '.').

    Raises:
        InputError: if two queries get the same file name, ignoring case (as some file systems do).
    """
    names = dict()
    by_folded = dict()
    for query in queries:
        name = re.sub(r"[^A-Za-z0-9._-]", "_", query)
        if name == "" or name.startswith("."):
            name = "_" + name
        other = by_folded.get(name.casefold())
        if other is not None:
            raise InputError(f"The queries {other!r} and {query!r} would both be written to files named {name!r} "
                             "(ignoring case). Rename one of the references.")
        by_folded[name.casefold()] = query
        names[query] = name
    return names


def domain_search_batch(targets: Iterable[Union[SeqRecord, Tuple[str, int, int]]], *, references: List[str], z: int,
                        evalue: float = 0.001, max_hits: Optional[int] = None, max_overlap: float = 1, cpu: int = 0,
                        batch_size: int = 10000, add_annotations: bool = False,
                        cds_range: Optional[Tuple[int, int]] = None, kb_range: Optional[Tuple[float, float]] = None,
                        whole_contig: bool = False, normalize_direction: bool = True, translate: bool = False,
                        gene_call: Optional[str] = None, min_evalue: float = 0.0,
                        ncbi_taxonomy: Optional[NCBITaxonomy] = None, include_taxids: Optional[Iterable[int]] = None,
                        exclude_taxids: Optional[Iterable[int]] = None, taxonomy_expr: Optional[str] = None,
                        taxonomy_unknown: str = "exclude", alphabet: str = "protein", max_mode: bool = False,
                        max_region_overlap: float = 1.0, strand: Optional[str] = None, decoys: Optional[Set[str]] = None,
                        max_hits_per_contig: Optional[int] = None, partial: str = "include",
                        dedup: str = "none") -> Iterator[Tuple[str, SeqRecord]]:
    """Search ``targets`` for each of ``references`` separately, in one pass, and yield each
    query's hit regions.

    Each reference that is not a decoy is a query. A query's hits are the hits that
    domain_search.domain_search, given the same arguments and only that query and the decoys as
    references, would yield. The keywords are as for domain_search, except that ``max_hits``
    and ``dedup`` apply to each query separately. The parent keeps up to ``max_hits`` hits per
    query in memory.

    Yields:
        (query, hit) pairs. Without max_hits, in input order, the queries interleaved; with
        max_hits, query by query in the order of ``references`` (see batch_queries), best first.

    Raises:
        InputError: if two references have the same name.
    """
    check_search_options(max_hits, dedup, translate)
    references_for_workers = shared_references(references)
    queries = batch_queries(references_for_workers.get(), references, decoys)
    task_results = _search_task_results(
        _domain_search_batch_worker, targets, shared_references=references_for_workers, z=z, evalue=evalue,
        max_hits=max_hits, max_overlap=max_overlap, cpu=cpu, batch_size=batch_size, add_annotations=add_annotations,
        cds_range=cds_range, kb_range=kb_range, whole_contig=whole_contig, normalize_direction=normalize_direction,
        translate=translate, gene_call=gene_call, min_evalue=min_evalue, ncbi_taxonomy=ncbi_taxonomy,
        include_taxids=include_taxids, exclude_taxids=exclude_taxids, taxonomy_expr=taxonomy_expr,
        taxonomy_unknown=taxonomy_unknown, alphabet=alphabet, max_mode=max_mode, max_region_overlap=max_region_overlap,
        strand=strand, decoys=decoys, max_hits_per_contig=max_hits_per_contig, partial=partial, dedup=dedup)

    if max_hits is None:
        deduplicators: Dict[str, RecordDeduplicator] = {}
        for hits in task_results:
            for query, rec in hits:
                deduplicator = deduplicators.get(query)
                if deduplicator is None:
                    deduplicator = deduplicators[query] = RecordDeduplicator(dedup)
                if deduplicator.keep(rec):
                    yield query, rec
        return

    # Each task returns at most max_hits hits per query, which the parent merges per query.
    top_hits = {query: TopHits(max_hits, dedup) for query in queries}
    for hits in task_results:
        for query, rec in hits:
            top_hits[query].add(rec)
    for query in queries:
        for rec in top_hits.pop(query).records():
            yield query, rec


def _reserve_open_files(count: int) -> None:
    """Make sure that the process can have ``count`` more files open, raising its soft limit on
    open files if needed, or raise InputError."""
    try:
        import resource
    except ImportError:  # not a Unix: no limit to check
        return
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    needed = count + _SPARE_OPEN_FILES
    if soft == resource.RLIM_INFINITY or needed <= soft:
        return
    if hard == resource.RLIM_INFINITY or needed <= hard:
        try:
            resource.setrlimit(resource.RLIMIT_NOFILE, (needed, hard))
            return
        except (ValueError, OSError):
            pass
    raise InputError(f"Writing the per-query files as hits are found needs about {needed} open files, but this "
                     f"system allows {hard if hard != resource.RLIM_INFINITY else soft}. Give --max_hits, which writes "
                     "the per-query files one at a time, or write one file with -o/--fasta_out.")


def build_parser():
    parser = tool_parser(search_description(__doc__))

    def add_outputs(parser):
        add_seq_outputs(parser, genbank_help="Write the hits of every query to this GenBank file. A .gz/.bgz name "
                        "writes BGZF (block-gzip), which later domainator steps can read and partition directly.",
                        fasta_help="Write the hits of every query to this FASTA file.")
        add_output(parser, "genbank_dir", "Write the hits of each query to its own GenBank file, <query>.gb, in this "
                   "directory, which is created if needed.", directory=True)
        add_output(parser, "fasta_dir", "Write the hits of each query to its own FASTA file, <query>.fasta, in this "
                   "directory, which is created if needed.", directory=True)

    add_search_arguments(
        parser, add_outputs=add_outputs,
        max_hits_help="the maximum number of CDSs returned for each query, keeping the best-scoring ones by the "
                      "bitscore of the query. If not supplied, return all hits passing the evalue threshold.")
    declare_outputs(parser, ["genbank_out", "fasta_out", "genbank_dir_out", "fasta_dir_out"])
    return parser


def main(argv):
    parser = build_parser()
    params = parser.parse_args(argv)
    check_outputs(parser, params)
    partitions, search, reference_groups = prepare_search(parser, params)
    queries = batch_queries(reference_groups, params.reference, search["decoys"])
    del reference_groups  # domain_search_batch reads its own copy
    if not queries:
        raise InputError("Every reference is a decoy, so there are no queries to search for.")

    directories = {kind: directory for kind, directory in (("genbank", params.genbank_dir_out), ("fasta", params.fasta_dir_out))
                   if directory is not None}
    file_names = query_file_names(queries) if directories else {}
    for directory in directories.values():
        if os.path.exists(directory) and not os.path.isdir(directory):
            raise InputError(f"{directory} exists and is not a directory.")
        os.makedirs(directory, exist_ok=True)

    # One --max_output_gb budget for all the outputs. It is measured against uncompressed size.
    output_options = dict(budget=OutputBudget(max_output_gb_to_bytes(params.max_output_gb)),
                          mitigation_options=SEARCH_MITIGATION_OPTIONS, extra_guidance=whole_contig_guidance(params))

    def query_outputs(query: str) -> SeqOutputs:
        genbank, fasta = (os.path.join(directories[kind], file_names[query] + extension) if kind in directories else None
                          for kind, extension in (("genbank", GENBANK_EXTENSION), ("fasta", FASTA_EXTENSION)))
        return SeqOutputs(genbank, fasta, **output_options)

    streaming = params.max_hits is None and not params.pad
    if streaming and directories:
        _reserve_open_files(len(queries) * len(directories))
    hits = domain_search_batch(partitions, **search)

    with ExitStack() as stack:
        combined = None
        if params.genbank_out is not None or params.fasta_out is not None:
            combined = stack.enter_context(SeqOutputs(params.genbank_out, params.fasta_out, **output_options))
        if streaming:
            open_outputs: Dict[str, SeqOutputs] = {}
            for query, rec in hits:
                if combined is not None:
                    combined.write(rec)
                if directories:
                    outputs = open_outputs.get(query)
                    if outputs is None:
                        outputs = open_outputs[query] = stack.enter_context(query_outputs(query))
                    outputs.write(rec)
            written = set(open_outputs)
        else:
            by_query = defaultdict(list)
            for query, rec in hits:
                by_query[query].append(rec)
            for query in queries:
                records = list(select_by_cds.deduplicate_and_pad(by_query.pop(query, ()), pad=params.pad,
                                                                 anchor=params.anchor, best_first=True))
                if combined is not None:
                    combined.write_all(records)
                if directories:
                    with query_outputs(query) as outputs:
                        outputs.write_all(records)
            written = set(queries)
        if directories:
            for query in queries:
                if query not in written:
                    with query_outputs(query):  # an empty file: the query has no hits
                        pass
