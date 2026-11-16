""" Annotate sequence files with protein or nucleic-acid references.

Protein references are searched against CDSs or protein records with hmmsearch or phmmer.
Nucleic-acid references are searched against whole nucleotide contigs with nhmmer or infernal cmsearch.
Hits passing the threshold are added to the output GenBank file as new Domainator features.

Every input record is retained, including records without qualifying hits. Use
domain_search to select matching records or hit neighborhoods instead.
Both tools perform similarity searches; annotation versus search describes their
output contract, not whether an alignment is performed.

The -i/--input files contain the records being annotated; -r/--reference supplies
the references to search for.

Supported references include protein HMMs, protein FASTA, nucleotide FASTA, nucleotide HMMs, and infernal CM files.
Protein inputs cannot be searched with nucleotide references.

With --system_models, domainate also finds systems (sets of domains found together in one
neighborhood; see find_systems) and adds them as Domain_System features. The profiles in the
models' reference files are searched along with -r, each with the larger of -e and its loosest
model threshold, and without --max_hits_per_cds or --max_overlap, so that detection, not the
search, chooses between overlapping hits. A hit counts as evidence only if it also passes -e.

NOTES: genbank files that contain translation annotations in their CDS features will run much faster than those without translation annotations.
    domainator domainate stores the entire reference set in memory, so it is not suitable for cases where the reference
    set is larger than your system memory (this may change in future versions).
"""
import contextlib
import copy
import os
import warnings
import sys
import threading
from jsonargparse import ActionConfigFile
from jsonargparse.typing import NonNegativeFloat, PositiveFloat
from typing import NamedTuple, List, Dict, Optional, Sequence, Set, Tuple, Union, AbstractSet, Any, Iterable, Iterator
from domainator.cli.common import (add_alphabet, add_input, add_list_and_file, add_seq_outputs, add_system_detection, add_system_models,
                                   check_outputs, declare_outputs, list_and_file_to_dict_keys, reject_stdin, tool_parser)
from domainator._mp import resolve_cpu
from domainator.outputs import write_seq_outputs
from domainator.output_guardrails import add_max_output_gb_argument, max_output_gb_to_bytes
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, BeforePosition, AfterPosition
from domainator import DOMAIN_FEATURE_NAME, DOMAIN_SEARCH_BEST_HIT_NAME
from domainator.cli.common import partial_help
from domainator.locations import feature_intervals, overlap_fraction
from domainator.model import get_hit_names, get_hit_scores, get_sources, set_hit_best_score, set_hit_names, set_hit_scores
from domainator.offsets import count_peptides
from domainator.partial import PARTIAL_CHOICES, codon_offset, fragment_status_allowed, get_fragment_status, normalize_cds_translation, on_contig_translation
from domainator.taxonomy.records import get_taxid, location_taxid, source_taxids, taxid_allowed, TaxonomyFilter
from domainator.model import get_cds_unique_name
from domainator.errors import InputError
from domainator.find_systems import annotate_systems
from domainator.systems.native import read_system_models, select_models
from domainator.systems.search import model_profile_evalues, model_reference_files
from domainator.seqio import db_name_from_path, parse_seqfiles, get_file_type
from domainator.hmmio import read_hmms, read_infernal_cms, read_pyhmmer_fastas, read_pyhmmer_peptide_fastas, is_nucleic_acid_alphabet, peek_hmm_alphabet
import pyhmmer
import pyinfernal
import pyrodigal
from pathlib import Path
from domainator import foldseek as foldseek_lib
from domainator.lean_record import LeanContig, lean_to_seqrecord, lean_translate, LEAN_SEARCH_TYPES, materialize_lean_search, LeanSearchContig, LeanFastaContig
from domainator.location_ops import overlay

#TODO: add support for distinguishing complete domains from cutoff domains. For example see the pfam or hmmer domain graphics. I think this can be done by comparing the size of the domain consensus to the domain border coords (from domain.Alignment) on the hits.
#TODO: also look at: https://github.com/Larofeticus/hpc_hmmsearch, https://www.higithub.com/apcamargo/repo/hpc_pfam_search, https://docs.nersc.gov/performance/case-studies/hmmer3/
#TODO: add progress bar
#TODO: For phmmer hits, show the alignment as part of the annotation


MAX_PROTEIN_SIZE = 100_000
NUCLEIC_ACID_REFERENCE_GROUPS = {"nhmmer", "infernal"}


_is_nucleic_acid_alphabet = is_nucleic_acid_alphabet


def _fasta_is_nucleic_acid(file_name: str) -> bool:
    with pyhmmer.easel.SequenceFile(file_name, digital=True) as seq_file:
        for seq in seq_file:
            return is_nucleic_acid_alphabet(seq.alphabet)
    return False


def _hmm_is_nucleic_acid(file_name: str) -> bool:
    alphabet = peek_hmm_alphabet(file_name)
    if alphabet is None:
        return False
    return is_nucleic_acid_alphabet(alphabet)


def _reference_is_nucleic_acid(file_name: str) -> bool:
    file_type = get_file_type(file_name)
    if file_type == "cm":
        return True
    if file_type == "hmm":
        return _hmm_is_nucleic_acid(file_name)
    return file_type == "fasta" and _fasta_is_nucleic_acid(file_name)


def has_nucleic_acid_references(reference_groups) -> bool:
    return any(group in reference_groups for group in NUCLEIC_ACID_REFERENCE_GROUPS)


def get_reference_length(reference) -> int:
    try:
        return reference.M
    except AttributeError:
        return len(reference.sequence)


def get_max_reference_length(reference_groups, algorithm: str) -> int:
    if algorithm not in reference_groups:
        return 0
    max_length = 0
    for db_dict in reference_groups[algorithm].values():
        for reference in db_dict.values():
            max_length = max(max_length, get_reference_length(reference))
    return max_length


def get_contig_search_sequence(record: SeqRecord, extension_length: int = 0) -> str:
    sequence = ''.join(filter(str.isalpha, str(record.seq)))
    if record.annotations.get("topology") == "circular" and extension_length > 0:
        sequence += sequence[:extension_length]
    return sequence


def validate_input_molecule_types(molecule_types, reference_groups):
    if "protein" in molecule_types and has_nucleic_acid_references(reference_groups):
        raise ValueError("Cannot search protein inputs with a nucleotide reference.")


def get_input_molecule_types(input_files, default_molecule_type="protein"):
    molecule_types = set()
    for input_file in input_files:
        for rec in parse_seqfiles((input_file,), None, default_molecule_type=default_molecule_type, max_recs=1):
            molecule_types.add(rec.annotations["molecule_type"])
    return molecule_types

#{"name": <hmm_name> as str, "desc": <hmm_description> as str, "evalue": <domain_evalue> as float,
#        "score": <domain_score> as float, "start": <current_left> as int, "end": <current_right> as int}
class HMMDatabase(dict):
    """The HMMs of one reference database, by name, that also keeps them as optimized profiles.

    pyhmmer's hmmsearch converts each HMM query to an optimized profile on every call, which is
    once per batch of targets; converting once and passing the profiles saves that. HMMER
    changes an optimized profile while searching with it (it is reconfigured for each target's
    length), so each thread gets its own.
    """
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._per_thread = threading.local()

    def __reduce__(self):
        return (HMMDatabase, (dict(self),))

    def optimized_profiles(self):
        optimized = getattr(self._per_thread, "optimized", None)
        if optimized is None:
            optimized = []
            for hmm in self.values():
                background = pyhmmer.plan7.Background(hmm.alphabet)
                profile = pyhmmer.plan7.Profile(hmm.M, hmm.alphabet)
                profile.configure(hmm, background)
                optimized.append(profile.to_optimized())
            self._per_thread.optimized = optimized
        return optimized


class SearchResult(NamedTuple):
    name: str
    """hmm profile name (hmm_name)"""
    desc: str
    """hmm profile description (description)"""
    acc: str
    """hmm profile accession (hmm_accession)"""
    evalue: float
    """hit evalue (i_evalue)"""
    score: float
    """hit bitscore (score)"""
    start: int
    """start position on sequence (env_from)"""
    end: int
    """end position on sequence (env_to)"""
    database: str
    """name of hmm file containing profile"""
    identity: float
    """percent identity of hit (based on alignment length)"""
    rstart: int
    """start position on reference hmm (hmm_from)"""
    rend: int
    """end position on reference hmm (hmm_to)"""
    rlen: Union[str, int] = "."
    """length of reference hmm (hmm_length)"""
    program:str = "."
    """name of program that made the hit (hmmsearch, phmmer, foldseek)"""
    strand: int = 1
    """strand of the hit on the target sequence"""
    tmscore: Optional[float] = None
    """structural alignment TM-score, if the backend computed one"""
    lddt: Optional[float] = None
    """structural alignment lDDT, if the backend computed one"""
    rmsd: Optional[float] = None
    """structural alignment RMSD, in Angstroms, if the backend computed one"""
    prob: Optional[float] = None
    """backend-reported probability that the hit is a true homolog, if computed"""




# Optional metrics that only structural backends produce. Emitted as qualifiers only
# when present, so GenBank output from the sequence backends is unchanged.
STRUCTURAL_METRIC_FIELDS = ("tmscore", "lddt", "rmsd", "prob")


PARTIAL_HELP = partial_help("Which CDSs/proteins to search")

def domain_feature_qualifiers(hit: SearchResult, cds_id: str) -> Dict[str, List[str]]:
    """Build the qualifier dict shared by every Domainator/Domain_Search feature.

    Args:
        hit (SearchResult): the hit to describe.
        cds_id (str): value for the cds_id qualifier. Protein records use
            f'0_1_{len(contig)}', CDS hits use the parent CDS's cds_id, and whole-contig
            nucleic acid hits use '.'.

    Returns:
        dict of qualifier name -> single-element list of strings.
    """
    desc = hit.desc
    if desc.strip() == "":
        desc = "."
    acc = hit.acc
    if acc.strip() == "":
        acc = "."
    qualifiers = {
        'program': [hit.program],
        'database': [hit.database],
        'description': [desc],
        'accession': [acc],
        'evalue': [f"{hit.evalue:.1e}"],
        'score': [f"{hit.score:.1f}"],
        'name': [hit.name],
        'identity': [f"{hit.identity:.1f}"],
        'cds_id': [cds_id],
        'rstart': [f"{hit.rstart}"],
        'rend': [f"{hit.rend}"],
        'rlen': [f"{hit.rlen}"],
    }
    for field in STRUCTURAL_METRIC_FIELDS:
        value = getattr(hit, field, None)
        if value is not None:
            qualifiers[field] = [f"{value:.3f}"]
    return qualifiers


def hmmer_hits_to_search_results(hits, references, evalue, db_name, min_evalue, program, out, evalues=None, cutoffs=False):
    """evalues: per-reference e-value thresholds that replace evalue, by reference name.
    cutoffs: the hits were searched with bit_cutoffs; keep the domains HMMER includes under them,
    instead of filtering by e-value."""

    for top_hits in hits: # each top_hits covers a single hmm
        for hit in top_hits:
            hit_name = hit.name.split(",")
            contig_index = int(hit_name[0])
            cds_index = int(hit_name[1])
            for domain in hit.domains:
                if cutoffs:
                    passes = hit.included and domain.included
                else:
                    passes = domain.i_evalue <= (evalues.get(domain.alignment.hmm_name, evalue) if evalues else evalue)
                if passes and domain.i_evalue >= min_evalue:
                    domain_name = domain.alignment.hmm_name
                    domain_accession = domain.alignment.hmm_accession
                    match_positions = sum(1 for c in domain.alignment.identity_sequence if c.isalpha())
                    
                    # TODO: maybe add an alignment length and envelope length to the SearchResult? Currently, identity is based on alignment size, but start and end are from the envelope, which can be confusing.
                    # print(domain.alignment.hmm_sequence)
                    # print(domain.alignment.identity_sequence)
                    # print(domain.alignment.target_sequence)
                    # print(domain.alignment.hmm_to - (domain.alignment.hmm_from - 1))
                    # print(domain.env_to - (domain.env_from - 1))

                    identity = 100 * match_positions / (domain.alignment.hmm_to - (domain.alignment.hmm_from - 1))

                    if references[domain_name].description is None: #TODO: add test case for hmmer and protein queries that lack descriptions
                        domain_description = ""
                    else:
                        domain_description = references[domain_name].description #domain.alignment.hmm_name.decode()
                    # if domain_description == "":
                    #     domain_description = ""
                    domain_evalue = domain.i_evalue
                    score = domain.score
                    start = domain.env_from - 1
                    end = domain.env_to
                    ref_start = domain.alignment.hmm_from
                    ref_end = domain.alignment.hmm_to
                    try:
                        ref_len = references[domain_name].M
                    except AttributeError:
                        ref_len = len(references[domain_name].sequence)

                    if contig_index not in out:
                        out[contig_index] = dict()
                    if cds_index not in out[contig_index]:
                        out[contig_index][cds_index] = list()
                    out[contig_index][cds_index].append(SearchResult(domain_name, domain_description, domain_accession, domain_evalue, score, start, end, db_name, identity, ref_start, ref_end, ref_len, program))

def foldseek_hits_to_search_results(hits, references, evalue, db_name, min_evalue, program, out):
    #["query","target","qheader","theader","pident","alnlen","mismatch","gapopen","qstart","qend","tstart","tend","evalue","bits"]
    for hit in hits:
        hit_name = hit.query.split(",")
        contig_index = int(hit_name[0])
        cds_index = int(hit_name[1])
        domain_name = hit.target
        domain_accession = ""
        domain_description = hit.theader
        domain_evalue = float(hit.evalue)
        # foldseek's own -e already bounds this, but --min_evalue has no foldseek
        # equivalent, so both bounds are applied here to match the hmmer path.
        if not (domain_evalue <= evalue and domain_evalue >= min_evalue):
            continue
        score = float(hit.bits)
        start = int(hit.qstart) - 1
        end = int(hit.qend)
        ref_start = int(hit.tstart)
        ref_end = int(hit.tend)
        identity = float(hit.pident)
        ref_len = int(hit.tlen)

        if contig_index not in out: #TODO: deduplicate, code with hmmer_hits_to_search_results
            out[contig_index] = dict()
        if cds_index not in out[contig_index]:
            out[contig_index][cds_index] = list()
        
        out[contig_index][cds_index].append(SearchResult(domain_name, domain_description, domain_accession, domain_evalue, score, start, end, db_name, identity, ref_start, ref_end, ref_len, program))


def nhmmer_hits_to_search_results(hits, references, evalue, db_name, min_evalue, out, evalues=None):
    """evalues: per-reference e-value thresholds that replace evalue, by reference name."""

    for top_hits in hits:
        query_name = top_hits.query.name
        reference = references[query_name]
        threshold = evalues.get(query_name, evalue) if evalues else evalue
        if reference.description is None:
            query_description = ""
        else:
            query_description = reference.description
        for hit in top_hits:
            hit_name = hit.name.split(",")
            contig_index = int(hit_name[0])
            contig_length = int(hit_name[2]) if len(hit_name) > 2 else None
            for domain in hit.domains:
                if domain.i_evalue <= threshold and domain.i_evalue >= min_evalue:
                    identity_sequence = getattr(domain.alignment, "identity_sequence", "")
                    match_positions = sum(1 for c in identity_sequence if c.isalpha())
                    alignment_length = domain.alignment.hmm_to - (domain.alignment.hmm_from - 1)
                    identity = 0.0
                    if alignment_length > 0:
                        identity = 100 * match_positions / alignment_length
                    if contig_index not in out:
                        out[contig_index] = dict()
                    if -1 not in out[contig_index]:
                        out[contig_index][-1] = list()
                    try:
                        reference_length = reference.M
                    except AttributeError:
                        reference_length = len(reference.sequence)
                    start = domain.env_from - 1
                    end = domain.env_to
                    if start > end:
                        start, end = end - 1, start + 1
                        strand = -1
                    else:
                        strand = 1
                    if contig_length is not None and start >= contig_length:
                        continue
                    out[contig_index][-1].append(
                        SearchResult(
                            query_name,
                            query_description,
                            "",
                            domain.i_evalue,
                            domain.score,
                            start,
                            end,
                            db_name,
                            identity,
                            domain.alignment.hmm_from,
                            domain.alignment.hmm_to,
                            reference_length,
                            "nhmmer",
                            strand,
                        )
                    )


def infernal_hits_to_search_results(hits, references, evalue, db_name, min_evalue, out, evalues=None):
    """evalues: per-reference e-value thresholds that replace evalue, by reference name."""

    for top_hits in hits:
        query_name = top_hits.query.name
        query_description = top_hits.query.description if top_hits.query.description is not None else ""
        query_accession = top_hits.query.accession if top_hits.query.accession is not None else ""
        reference = references[query_name]
        threshold = evalues.get(query_name, evalue) if evalues else evalue
        for hit in top_hits:
            # TopHits keeps the hits Infernal marked as overlapping duplicates of a better
            # hit (cmsearch never reports them); skip them, or a locus is annotated twice.
            if hit.duplicate:
                continue
            if hit.evalue <= threshold and hit.evalue >= min_evalue:
                hit_name = hit.name.split(",")
                contig_index = int(hit_name[0])
                contig_length = int(hit_name[2]) if len(hit_name) > 2 else None
                if contig_index not in out:
                    out[contig_index] = dict()
                if -1 not in out[contig_index]:
                    out[contig_index][-1] = list()
                target_from = hit.alignment.target_from
                target_to = hit.alignment.target_to
                strand = -1 if hit.strand == "-" else 1
                start = min(target_from, target_to) - 1
                end = max(target_from, target_to)
                if contig_length is not None and start >= contig_length:
                    continue
                out[contig_index][-1].append(
                    SearchResult(
                        query_name,
                        query_description,
                        query_accession,
                        hit.evalue,
                        hit.score,
                        start,
                        end,
                        db_name,
                        0.0,
                        hit.alignment.cm_from,
                        hit.alignment.cm_to,
                        reference.M,
                        "infernal",
                        strand,
                    )
                )

    
    


def read_references(reference_files: Optional[List[str]], foldseek: Optional[List[str]]) -> Dict[str, Dict[str, Union[ Dict[str, pyhmmer.plan7.HMM], Dict[str, pyhmmer.easel.DigitalSequence], str]]]:
    """
    Args: 
        reference_files: list of str
            a list of hmm or fasta files

    Returns: dict of dicts of dicts of pyhmmer.Plan7.HMM objects (hmmsearch),
                pyhmmer.easel.DigitalSequence objects (phmmer), 
                paths to foldseek databases.
            algorithm: db_name: seq_or_profile_name: HMM or DigitalSequence
            or
            "foldseek": db_name: db_path

    """

    out = {}
    hmm_files = []
    nucleotide_hmm_files = []
    cm_files = []
    fasta_files = []
    nucleotide_fasta_files = []
    if reference_files is not None:
        for file in reference_files:
            file_type = get_file_type(file)
            if file_type == "structure":
                raise RuntimeError(
                    f"'{file}' is a protein structure file, which cannot be used as a "
                    "domainator domainate reference. Use domainator structure_domainate to annotate with "
                    "reference structures, or turn them into a foldseek database with "
                    "'domainator structure_to_genbank --db_out' and pass that with --foldseek."
                )
            if file_type not in {"fasta", "hmm", "cm"}:
                raise RuntimeError("Reference files must be fasta, hmmer, or infernal cm.")
            if file_type == "hmm":
                if _hmm_is_nucleic_acid(file):
                    nucleotide_hmm_files.append(file)
                else:
                    hmm_files.append(file)
            elif file_type == "cm":
                cm_files.append(file)
            else:
                if _fasta_is_nucleic_acid(file):
                    nucleotide_fasta_files.append(file)
                else:
                    fasta_files.append(file)
    
    if len(hmm_files) > 0:
        out["hmmsearch"] = {db_name: HMMDatabase(hmms) for db_name, hmms in read_hmms(hmm_files).items()}
    if len(fasta_files) > 0:
        out["phmmer"] = read_pyhmmer_peptide_fastas(fasta_files)
    if len(nucleotide_hmm_files) > 0:
        out["nhmmer"] = read_hmms(nucleotide_hmm_files)
    if len(nucleotide_fasta_files) > 0:
        out["nhmmer"] = {**out.get("nhmmer", {}), **read_pyhmmer_fastas(nucleotide_fasta_files)}
    if len(cm_files) > 0:
        out["infernal"] = read_infernal_cms(cm_files)

    if foldseek is not None:
        out["foldseek"] = dict()
        for file in foldseek:
            out["foldseek"][Path(file).name] = file
    
    return out

BIT_CUTOFFS = ("gathering", "trusted", "noise")
"""The profile score cutoffs --bit_cutoffs can use, as in hmmsearch --cut_ga, --cut_tc and --cut_nc."""


def _split_by_cutoffs(queries, hmms, bit_cutoffs: str, db_name: str):
    """(profiles that have the bit_cutoffs, profiles that don't), warning about the second."""
    with_cutoffs, without = list(), list()
    for query, hmm in zip(queries, hmms):
        (with_cutoffs if getattr(hmm.cutoffs, f"{bit_cutoffs}_available")() else without).append(query)
    if without:
        warnings.warn(f"{len(without)} of the {len(with_cutoffs) + len(without)} profiles of database {db_name} have no "
                      f"{bit_cutoffs} cutoffs, so they were searched with the e-value threshold instead.")
    return with_cutoffs, without


def run_search(proteins, nucleic_acids, infernal_nucleic_acids, foldseek, references, evalue:int, cpu:int, z=None, min_evalue:float=0.0, max_mode:bool=False, foldseek_device=None, foldseek_path=None, prostt5_weights=None, prostt5_device=None, profile_evalues=None, bit_cutoffs=None):
    """
    Args:
        proteins: list
            a list of pyhmmer.easel.DigitalSequence objects

        foldseek: list
            a list of foldseek foldseek fasta strings

        references: dict of dicts of dicts of pyhmmer.Plan7.HMM objects (hmmsearch) or pyhmmer.easel.DigitalSequence objects (phmmer).
             algorithm: db_name: seq_or_profile_name: HMM or DigitalSequence
            

        evalue: float
            The threshold E value for the hmmsearch hit to be reported

        cpu: int
            The number of CPU cores to be used to run hmmsearch


        z: if set, then pass to hmmsearch as the -Z parameter

        algorithm: hmmsearch, phmmer, or foldseek depending on what the reference type is.

        bit_cutoffs: "gathering", "trusted" or "noise": search protein profiles that have these score
            cutoffs with them (hmmsearch --cut_ga, --cut_tc, --cut_nc) instead of evalue.
        profile_evalues: e-value thresholds that replace evalue for some references, by
            (db_name, reference name). Not applied to foldseek databases.

    Returns: dict of dicts of lists of SearchResults
            contig_index: cds_index: [SearchResult]
    """

    out = dict()
    if len(proteins) == 0 and len(nucleic_acids) == 0 and len(infernal_nucleic_acids) == 0:
        return out


    # one block for all the searches of this batch (pyhmmer would otherwise build one per search)
    protein_block = pyhmmer.easel.DigitalSequenceBlock(pyhmmer.easel.Alphabet.amino(), proteins)
    varargs={"sequences": protein_block, "cpus": cpu, "Z": z, "E": evalue, "domE": evalue, "incdomE": evalue}
    if max_mode:
        varargs["bias_filter"] = False
        varargs["F1"] = 1.0
        varargs["F2"] = 1.0
        varargs["F3"] = 1.0

    with contextlib.ExitStack() as stack:
        foldseek_query = None
        for (algorithm, db_dict) in references.items():

            for db_name in db_dict:
                evalues = {name: value for (db, name), value in profile_evalues.items() if db == db_name} if profile_evalues else {}
                search_evalue = max([evalue, *evalues.values()])
                db_varargs = {**varargs, "E": search_evalue, "domE": search_evalue, "incdomE": search_evalue} if evalues else varargs
                if algorithm == "hmmsearch":
                    queries = db_dict[db_name]
                    queries = queries.optimized_profiles() if isinstance(queries, HMMDatabase) else list(queries.values())
                    if bit_cutoffs is not None:
                        queries, without = _split_by_cutoffs(queries, db_dict[db_name].values(), bit_cutoffs, db_name)
                        if queries:
                            hits = pyhmmer.hmmer.hmmsearch(queries, **{key: value for key, value in varargs.items() if key not in ("E", "domE", "incdomE")},
                                                           bit_cutoffs=bit_cutoffs)
                            hmmer_hits_to_search_results(hits, db_dict[db_name], evalue, db_name, min_evalue, "hmmsearch", out, cutoffs=True)
                        queries = without
                    if queries:
                        hits = pyhmmer.hmmer.hmmsearch(queries, **db_varargs)
                        hmmer_hits_to_search_results(hits, db_dict[db_name], evalue, db_name, min_evalue, "hmmsearch", out, evalues)
                elif algorithm == "phmmer":
                    hits = pyhmmer.hmmer.phmmer(db_dict[db_name].values(), **db_varargs)
                    hmmer_hits_to_search_results(hits, db_dict[db_name], evalue, db_name, min_evalue, "phmmer", out, evalues)
                elif algorithm == "foldseek":
                    if foldseek_query is None:
                        # 3Di prediction (ProstT5 above all) depends only on the queries: once per batch.
                        foldseek_query = stack.enter_context(foldseek_lib.QueryDb(proteins, foldseek, cpu, foldseek_path=foldseek_path, prostt5_weights=prostt5_weights, prostt5_device=prostt5_device))
                    hits = foldseek_query.search(db_dict[db_name], E=evalue, device=foldseek_device)
                    foldseek_hits_to_search_results(hits, db_dict[db_name], evalue, db_name, min_evalue, "foldseek", out)
                elif algorithm == "nhmmer":
                    hits = pyhmmer.hmmer.nhmmer(db_dict[db_name].values(), nucleic_acids, cpus=cpu, E=search_evalue, incE=search_evalue)
                    nhmmer_hits_to_search_results(hits, db_dict[db_name], evalue, db_name, min_evalue, out, evalues)
                elif algorithm == "infernal":
                    infernal_sequences = pyhmmer.easel.DigitalSequenceBlock(pyhmmer.easel.Alphabet.rna(), infernal_nucleic_acids)
                    hits = pyinfernal.cmsearch(db_dict[db_name].values(), infernal_sequences, cpus=cpu, parallel="queries")
                    infernal_hits_to_search_results(hits, db_dict[db_name], evalue, db_name, min_evalue, out, evalues)
    return out


def clean_rec(rec, clear_best_hit=False, clear_domainator_annotations=False, clear_CDS_annotations=False):
    """
        adds translation and normalized cds_id to SeqRecord objects. Removes best_hit annotations if they exist
        
        rec: Domainator SeqRecord
        
        clear_best_hit: if True, then clear any domainator.DOMAIN_SEARCH_BEST_HIT_NAME annotations

        clear_domainator_annotations: if True, then clear any domainator annotations

        clear_CDS_annotations: if True, then clear any CDS annotations
    """
    new_list = list()
    CDS_counter = 0

    for feature in rec.features:

        if clear_best_hit and feature.type == DOMAIN_SEARCH_BEST_HIT_NAME: # TODO: it would be nice to move this into the genbank parser, like by adding an option to skip features with certain names
            continue
        elif feature.type == DOMAIN_FEATURE_NAME and clear_domainator_annotations:
            continue
        elif feature.type == 'CDS' and clear_CDS_annotations:
            continue

        # add translations and normalized cds_id
        if rec.annotations['molecule_type'] != "protein":
            if feature.type == 'CDS' and "pseudo" not in feature.qualifiers and "pseudogene" not in feature.qualifiers:
                feature.qualifiers['cds_id'] = [get_cds_unique_name(feature)]
                CDS_counter += 1
                normalize_cds_translation(feature, rec.seq)

        
        

        new_list.append(feature)

    
    rec.features = new_list
    return CDS_counter


def _lean_clean(lean, clear_best_hit=False, clear_domainator_annotations=False, clear_CDS_annotations=False):
    """clean_rec for a LeanContig (the bulk fast path).

    Mirrors clean_rec's feature filtering and translation, but on lean features
    and without building any Biopython objects. ``cds_id`` is *deferred* to
    materialization (it is only needed for hit output), unlike clean_rec which
    sets it eagerly. Feature order is preserved so the (contig_index, feature_index)
    protein naming stays consistent with the materialized record.
    """
    new_list = []
    CDS_counter = 0
    is_protein = lean.annotations.get('molecule_type') == "protein"
    for feature in lean.features:
        if clear_best_hit and feature.type == DOMAIN_SEARCH_BEST_HIT_NAME:
            continue
        elif feature.type == DOMAIN_FEATURE_NAME and clear_domainator_annotations:
            continue
        elif feature.type == 'CDS' and clear_CDS_annotations:
            continue

        if not is_protein:
            if feature.type == 'CDS' and "pseudo" not in feature.qualifiers and "pseudogene" not in feature.qualifiers:
                CDS_counter += 1
                translation = feature.qualifiers.get('translation')
                translation = translation[0] if translation else ""
                if len(translation) != 0:
                    # Same trimming as utils.normalize_cds_translation, on the lean feature.
                    translation = on_contig_translation(translation, len(feature), codon_offset(feature), *feature.partial_ends)
                    if translation is None:
                        warnings.warn(f"Translation of a partial CDS on {lean.id} is longer than its location, and both ends are partial. Re-translating from the contig.")
                        translation = ""
                if len(translation) == 0:
                    translation = lean_translate(feature, lean.seq)
                feature.qualifiers['translation'] = [translation]

        new_list.append(feature)

    lean.features = new_list
    return CDS_counter


def _materialize_lean_for_annotation(lean):
    """Convert a hit LeanContig to a full SeqRecord and finish clean_rec's work.

    Runs the cds_id-setting part of clean_rec (clear flags are False because
    _lean_clean already filtered); translation is already set, so it is left
    untouched. The result is identical to the SeqRecord the Biopython path would
    hold at annotation time.
    """
    record = lean_to_seqrecord(lean)
    clean_rec(record, clear_best_hit=False, clear_domainator_annotations=False, clear_CDS_annotations=False)
    return record


def _materialize_lean_contig(contig, dropped_types):
    """Returns contig as a full, cleaned SeqRecord if it is a lean/search record, otherwise unchanged."""
    if LEAN_SEARCH_TYPES and isinstance(contig, LEAN_SEARCH_TYPES):
        return _materialize_lean_for_annotation(materialize_lean_search(contig, dropped_types))
    elif isinstance(contig, LeanContig):
        return _materialize_lean_for_annotation(contig)
    return contig


def get_prot_list(contig, unique_id, dropped_types=None, allowed_taxids=None, partial="include"):
    """

    Gets a dictionary of every protein to be annotated from the contig
    if a peptide sequence is passed in, then return the peptide sequence
    if a DNA sequence is passed in then extract the CDS translations.

    Args:
        contig: a SeqRecord, LeanContig, or LeanSearchContig
        unique_id: a unique id for the contig
        dropped_types: feature kinds cleared before indexing (for LeanSearchContig,
            so the (contig, feature_index) names match the materialized record)
        allowed_taxids: if not None, a set of allowed taxids; a CDS is yielded only when its
            taxid -- the longest `source` feature covering it (per-record for protein/FASTA) --
            is in the set. This is the pre-hmmer taxonomy filter: excluded CDSs are never searched.
        partial: "include" (default) searches every protein/CDS, "exclude" skips fragments, "only" searches only fragments.
            A CDS is a fragment if its location has a '<' or '>' marker; a protein record if utils.get_fragment_status says so
            (e.g. a UniProt " (Fragment)" header). Excluded proteins/CDSs are never searched.

    Returns:
        iterator of (name, protein_sequence)
        sequence names are contig_index, cds_index

    """
    i = unique_id

    # Native search-record fast path (GenBank or FASTA): peptides come from Rust
    # without building any per-feature Python objects (the bulk-path win). For
    # FASTA nucleotide records cds_peptides() is empty (searched whole by nhmmer).
    if LEAN_SEARCH_TYPES and isinstance(contig, LEAN_SEARCH_TYPES):
        if contig.molecule_type == "protein":
            if allowed_taxids is not None and not taxid_allowed(contig.taxid(), allowed_taxids, f"record {contig.id!r}"):
                return
            if not fragment_status_allowed(contig.fragment(), partial):
                return
            prot = ''.join(filter(str.isalnum, contig.seq))
            if len(prot) > MAX_PROTEIN_SIZE:
                warnings.warn(f"Skipping protein longer than {MAX_PROTEIN_SIZE} aa: {contig.id}")
            else:
                yield (f"{i},0", prot)
        else:
            dropped = set(dropped_types) if dropped_types else set()
            if allowed_taxids is not None:
                # Per-CDS taxid (longest covering source) computed in Rust; skip excluded CDSs.
                for feature_index, prot, taxid in contig.cds_peptides_with_taxid(dropped, partial):
                    if not taxid_allowed(taxid, allowed_taxids, f"record {contig.id!r}, CDS index {feature_index}"):
                        continue
                    if len(prot) > MAX_PROTEIN_SIZE:
                        warnings.warn(f"Skipping protein longer than {MAX_PROTEIN_SIZE} aa: {contig.id}")
                    else:
                        yield (f"{i},{feature_index}", prot)
            else:
                for feature_index, prot in contig.cds_peptides(dropped, partial):
                    if len(prot) > MAX_PROTEIN_SIZE:
                        warnings.warn(f"Skipping protein longer than {MAX_PROTEIN_SIZE} aa: {contig.id}")
                    else:
                        yield (f"{i},{feature_index}", prot)
        return

    #prot_list = list()
    if contig.annotations['molecule_type'] == "protein":
        if allowed_taxids is not None and not taxid_allowed(get_taxid(contig), allowed_taxids, f"record {contig.id!r}"):
            return
        if not fragment_status_allowed(get_fragment_status(contig), partial):
            return
        j = 0 #0 because there is only one
        prot = ''.join(filter(str.isalnum, str(contig.seq)))
        if len(prot) > MAX_PROTEIN_SIZE:
            warnings.warn(f"Skipping protein longer than {MAX_PROTEIN_SIZE} aa: {contig.id}")
        else:
            yield (f"{i},{j}", prot)
    else:
        sources = get_sources(contig) if allowed_taxids is not None else None
        for j, feature in enumerate(contig.features):
            # skip over not cds features
            if feature.type == 'CDS' and "pseudo" not in feature.qualifiers and "pseudogene" not in feature.qualifiers:
                if allowed_taxids is not None:
                    taxid = location_taxid(feature_intervals(feature), sources)
                    if not taxid_allowed(taxid, allowed_taxids, f"record {contig.id!r}, CDS {feature.location}"):
                        continue
                if partial != "include" and not fragment_status_allowed(get_fragment_status(feature), partial):
                    continue
                prot = ''.join(filter(str.isalnum, feature.qualifiers['translation'][0]))
                if len(prot) > MAX_PROTEIN_SIZE:
                    warnings.warn(f"Skipping protein longer than {MAX_PROTEIN_SIZE} aa: {contig.id}")
                else:
                    yield (f"{i},{j}", prot)

    #return prot_list


def _nucleotide_contig_searchable(rec, allowed_taxids) -> bool:
    """Whether a nucleotide contig should be searched under the taxonomy filter.

    FASTA contigs carry one taxid in the description -> searchable iff that taxid is allowed.
    For GenBank, if a single `source` covers the whole contig the contig has one taxid →
    search only if allowed (the common-case pre-search bypass). If no source covers the whole
    contig (gappy multi-source), a hit region resolves post-search to its longest covering
    source's taxon, or 32644 for an uncovered region / no-taxon source -- so the contig can be
    skipped pre-search only when none of those is allowed. Surviving gappy contigs are searched
    and filtered per hit region in _annotate_contig."""
    if LeanFastaContig is not None and isinstance(rec, LeanFastaContig):
        return taxid_allowed(rec.taxid(), allowed_taxids, f"record {rec.id!r}")
    if LeanSearchContig is not None and isinstance(rec, LeanSearchContig):
        whole = rec.whole_contig_taxid()
        gappy_source_taxids = rec.source_taxids
    else:
        sources = get_sources(rec)
        if not sources:  # FASTA-style materialized record: per-record taxid from description
            return taxid_allowed(get_taxid(rec), allowed_taxids, f"record {rec.id!r}")
        whole = location_taxid([(0, len(rec.seq))], sources)
        gappy_source_taxids = lambda: source_taxids(rec)
    if whole is not None:
        return taxid_allowed(whole, allowed_taxids, f"record {rec.id!r}")
    if isinstance(allowed_taxids, TaxonomyFilter) and allowed_taxids.unknown == "error":
        return True
    # Gappy: skip only if neither an uncovered/no-taxon region (32644) nor any source is allowed.
    if taxid_allowed(None, allowed_taxids):
        return True
    return any(taxid_allowed(t, allowed_taxids) for t in gappy_source_taxids())


def get_pyhmmer_digital_sequence(name, prot):
    return pyhmmer.easel.TextSequence(name=bytes(name, encoding='utf8'),sequence=prot).digitize(pyhmmer.easel.Alphabet.amino())


def get_pyhmmer_digital_nucleotide_sequence(name, sequence, alphabet=None):
    if alphabet is None:
        alphabet = pyhmmer.easel.Alphabet.dna()
    return pyhmmer.easel.TextSequence(name=bytes(name, encoding='utf8'), sequence=sequence).digitize(alphabet)


def circular_hit_segments(hit: SearchResult, contig_length: int):
    if hit.end <= contig_length:
        return [(hit.start, hit.end)]
    return [(hit.start, contig_length), (0, hit.end - contig_length)]


def circular_hit_contains(container: SearchResult, contained: SearchResult, contig_length: int) -> bool:
    container_segments = circular_hit_segments(container, contig_length)
    for contained_segment in circular_hit_segments(contained, contig_length):
        if not any(segment[0] <= contained_segment[0] and segment[1] >= contained_segment[1] for segment in container_segments):
            return False
    return True


def deduplicate_contig_hits(contig: SeqRecord, hits_list: List[SearchResult]) -> List[SearchResult]:
    if contig.annotations.get("topology") != "circular":
        return hits_list
    contig_length = len(contig)
    kept = list()
    for hit in sorted(hits_list, key=lambda x: x.score, reverse=True):
        if any(
            existing.name == hit.name and existing.database == hit.database and existing.program == hit.program and circular_hit_contains(existing, hit, contig_length)
            for existing in kept
        ):
            continue
        kept.append(hit)
    return kept


def build_contig_hit_location(contig: SeqRecord, hit: SearchResult):
    if contig.annotations.get("topology") == "circular" and hit.end > len(contig):
        return CompoundLocation([
            FeatureLocation(hit.start, len(contig), strand=hit.strand),
            FeatureLocation(0, hit.end - len(contig), strand=hit.strand),
        ])
    return FeatureLocation(hit.start, min(hit.end, len(contig)), strand=hit.strand)

def filter_by_overlap(hits, allowed_percent_overlap, presorted=False, by_db=False):
    """
    Removes domains that overlap another domain with a higher bitscore by more than
    allowed_percent_overlap (a fraction of the domain's length)

    Args:
        hits: list of SearchResult
            All of the hits and the information on them for a domain

        allowed_percent_overlap: float
            The highest percentage overlap which will be allowed between domains

    Returns:
        a list of tuples of the hits of a coding sequence with the non-overlapping domains 
        with the highest bitscores
    """
    no_overlap_hits = []
    if not presorted:
        hits.sort(key=lambda x: x.score, reverse=True)  # sort by bitscore
    
    no_overlap_hits = dict()

    
    for i in range(0, len(hits)):
        if by_db:
            i_db = hits[i].database
        else:
            i_db = None
        
        # Add the first hit as this is the one with the highest bitscore
        if i_db not in no_overlap_hits:
            no_overlap_hits[i_db] = [hits[i]]
            continue
           # Number of non-overlapping hits the current hit does not overlap with
        
        non_overlap_count = 0
        for j in range(0, len(no_overlap_hits[i_db])):
            # Same rule as filter_domains: overlapping a kept hit by more than the allowed fraction rejects a hit.
            if overlap_fraction((no_overlap_hits[i_db][j].start, no_overlap_hits[i_db][j].end), (hits[i].start, hits[i].end)) <= allowed_percent_overlap:
                non_overlap_count += 1

        # If it does not overlap all of the kept hits then add it to the list of kept hists
        if non_overlap_count == len(no_overlap_hits[i_db]):
            no_overlap_hits[i_db].append(hits[i])
    # flatten no_overlap_hits
    no_overlap_hits = [hit for sublist in no_overlap_hits.values() for hit in sublist]
    return no_overlap_hits


def add_protein_annotations(contig:SeqRecord, hits_list:List[SearchResult] , max_hits:int, max_overlap:float, no_annotations:bool, best_annotation:bool, overlap_by_db:bool=False):
    """add annoations to a protein contig

    Args:
        contig (SeqRecord): SeqRecord to add annotations to
        hits_list (List[SearchResult]): List of SearchResult objects
        max_hits (int): the maximum number of annotations to add to the contig
        max_overlap (float): the maximum fractional of overlap between domains to be included in the annotated contig. If >= 1, then no overlap filtering will be done.
        no_annotations (bool): if true, then no annotations will be added to the contig
        best_annotation (bool): if True then add a special Domainator annotation to each peptide or CDS with the best hit from this search.
        overlap_by_db (bool): if True, then filter by overlap by database. If False, then filter by overlap by all databases.
    """
    hits_list.sort(key=lambda x: x.score, reverse=True)
    set_hit_best_score(contig, hits_list[0].score)
    set_hit_names(contig, {0: hits_list[0].name}) # 0 is a dummy variable, since there is only one CDS in a protein contig.
    if best_annotation:
        hit = hits_list[0]
        location = FeatureLocation(hit.start, hit.end, strand=1)
        #namedtuple("SearchResult", ["name", "desc", "evalue", "score", "start", "end", "database"])
        f = SeqFeature(location=location, type=DOMAIN_SEARCH_BEST_HIT_NAME,
                        qualifiers=domain_feature_qualifiers(hit, f'0_1_{len(contig)}'))
        contig.features.append(f)
    if not no_annotations:
        for hit in filter_by_overlap(hits_list[:max_hits], max_overlap,  presorted=True, by_db=overlap_by_db):
            # Create new domain feature with information on the HMMER hit
            location = FeatureLocation(hit.start, hit.end, strand=1)
            #namedtuple("SearchResult", ["name", "desc", "evalue", "score", "start", "end", "database"])
            f = SeqFeature(location=location, type=DOMAIN_FEATURE_NAME,
                            qualifiers=domain_feature_qualifiers(hit, f'0_1_{len(contig)}'))
            contig.features.append(f)

#contig.features, cds_index, seq_group_index, contig_index, db_index, database_names, hits, max_hits, max_overlap
#contig, contigs_list[contig_id], max_hits, max_overlap
def add_nucleic_acid_annotations(contig:SeqRecord, hits:Dict[int,List[SearchResult]] , max_hits:int, max_overlap:float, no_annotations:bool, best_annotation:bool, overlap_by_db:bool=False, keep_contig_hits:bool=False):
    """add annoations to a nucleic acid contig

    Args:
        contig (SeqRecord): SeqRecord to add annotations to
        hits_list (Dict[List[SearchResult]]): Keys are cds_index
        max_hits (int): the maximum number of annotations to add to the contig
        max_overlap (float): the maximum fractional of overlap between domains to be included in the annotated contig. If >= 1, then no overlap filtering will be done.
        no_annotations (bool): if true, then no annotations will be added to the contig
        best_annotation (bool): if True then add a special Domainator annotation to each peptide or CDS with the best hit from this search.
        overlap_by_db (bool): if True, then filter by overlap by database. If False, then filter by overlap by all databases.
        keep_contig_hits (bool): if True, then add to the hit scores and names that add_contig_nucleic_acid_annotations
            set for this contig, instead of replacing them.
    """
    hit_scores = dict(get_hit_scores(contig)) if keep_contig_hits else dict()
    best_hits = dict(get_hit_names(contig)) if keep_contig_hits else dict()
    for feature_id in hits: #iterate through the CDS features
        feature = contig.features[feature_id]
        hits[feature_id].sort(key=lambda x: x.score, reverse=True)
        hit_scores[feature_id] = hits[feature_id][0].score
        best_hits[feature_id] = hits[feature_id][0].name
        offset = codon_offset(feature) # residue 0 starts codon_start - 1 nucleotides into the CDS
        if best_annotation:
            hit = hits[feature_id][0]
            annot_length = (hit.end - hit.start) * 3
            try:
                location = overlay(feature.location, offset + hit.start*3, annot_length)
            except ValueError as e:
                warnings.warn(f"Could not overlay location for {hit.name} on {contig.name}, {feature.qualifiers['cds_id'][0]}: {e}. Skipping annotation.")
                continue
            f = SeqFeature(location=location, type=DOMAIN_SEARCH_BEST_HIT_NAME, 
                            qualifiers=domain_feature_qualifiers(hit, feature.qualifiers['cds_id'][0]))

            contig.features.append(f)
        
        if not no_annotations:
            for hit in filter_by_overlap(hits[feature_id][:max_hits], max_overlap, presorted=True, by_db=overlap_by_db):
                # Create new domain feature with information on the HMMER hit
                annot_length = (hit.end - hit.start) * 3
                try:
                    location = overlay(feature.location, offset + hit.start*3, annot_length)
                except ValueError as e:
                    warnings.warn(f"Could not overlay location for {hit.name} on {contig.name}, {feature.qualifiers['cds_id'][0]}: {e}. Skipping annotation.")
                    continue

                f = SeqFeature(location=location, type=DOMAIN_FEATURE_NAME, 
                                qualifiers=domain_feature_qualifiers(hit, feature.qualifiers['cds_id'][0]))

                contig.features.append(f)
    
    # makes a temporary annotation in the SeqRecord containing a {cds_index: best_domain_score}
    set_hit_scores(contig, hit_scores)
    set_hit_names(contig, best_hits)


def add_contig_nucleic_acid_annotations(contig: SeqRecord, hits_list: List[SearchResult], max_hits: int, max_overlap: float, no_annotations: bool, best_annotation: bool, overlap_by_db: bool = False, max_hits_per_contig: Optional[int] = None):
    hits_list = deduplicate_contig_hits(contig, hits_list)
    hits_list.sort(key=lambda x: x.score, reverse=True)
    set_hit_best_score(contig, hits_list[0].score)
    hit_scores = dict()
    hit_names = dict()

    if best_annotation:
        best_hits = filter_by_overlap(hits_list if max_hits_per_contig is None else hits_list[:max_hits_per_contig], max_overlap, presorted=True, by_db=overlap_by_db)
        for hit in best_hits:
            feature_index = len(contig.features)
            contig.features.append(
                SeqFeature(
                    location=build_contig_hit_location(contig, hit),
                    type=DOMAIN_SEARCH_BEST_HIT_NAME,
                    qualifiers=domain_feature_qualifiers(hit, '.'),
                )
            )
            hit_scores[feature_index] = hit.score
            hit_names[feature_index] = hit.name

    set_hit_scores(contig, hit_scores)
    set_hit_names(contig, hit_names)

    if no_annotations:
        return

    for hit in filter_by_overlap(hits_list[:max_hits], max_overlap, presorted=True, by_db=overlap_by_db):
        contig.features.append(
            SeqFeature(
                location=build_contig_hit_location(contig, hit),
                type=DOMAIN_FEATURE_NAME,
                qualifiers=domain_feature_qualifiers(hit, '.'),
            )
        )
        

def domainator_inner(contigs_list, proteins_list, nucleic_acid_list, infernal_nucleic_acid_list, foldseek_list, reference_groups, evalue, cpu, z, hits_only, no_annotations, max_hits, max_overlap, best_annotation, min_evalue=0.0, max_mode=False, overlap_by_db=False, max_hits_per_contig=None, foldseek_device=None, dropped_types=None, allowed_taxids=None, foldseek_path=None, prostt5_weights=None, prostt5_device=None, profile_evalues=None, bit_cutoffs=None):
    """

    Args:
        contigs_list (_type_): 
        proteins_list (_type_): 
        foldseek_list (_type_):
        reference_groups (_type_): 
        evalue (_type_): 
        cpu (_type_): 
        z (_type_): 
        hits_only (_type_): 
        no_annotations (_type_): 
        max_hits (_type_): 
        max_overlap (_type_): 
        best_annotation (_type_): 
        min_evalue (float, optional): . Defaults to 0.0.
        max_mode (bool, optional): . Defaults to False.
        overlap_by_db (bool, optional): Defaults to False.
        max_hits_per_contig (int, optional): Maximum number of independent hits per contig. Defaults to None (unlimited).
        profile_evalues (dict, optional): e-value thresholds that replace evalue for some references, by (db_name, reference name).
        bit_cutoffs (str, optional): search protein profiles with their gathering, trusted or noise cutoffs (see run_search).

    Returns:
        : 
    """
    hits =  run_search(proteins_list, nucleic_acid_list, infernal_nucleic_acid_list, foldseek_list, reference_groups, evalue, cpu, z, min_evalue=min_evalue, max_mode=max_mode, foldseek_device=foldseek_device, foldseek_path=foldseek_path, prostt5_weights=prostt5_weights, prostt5_device=prostt5_device, profile_evalues=profile_evalues, bit_cutoffs=bit_cutoffs) # returns a dict of dicts of lists of SearchResults, where keys are contig_index, cds_index
    return _annotate_hits(contigs_list, hits, hits_only=hits_only, dropped_types=dropped_types, max_hits=max_hits,
                          max_overlap=max_overlap, no_annotations=no_annotations, best_annotation=best_annotation,
                          overlap_by_db=overlap_by_db, max_hits_per_contig=max_hits_per_contig, allowed_taxids=allowed_taxids)


def _annotate_hits(contigs_list, hits, *, hits_only, dropped_types, **annotation) -> List[int]:
    """Annotate the contigs of ``contigs_list`` with their ``hits`` (from run_search), replacing
    each lean record that is returned by a full SeqRecord, and return the indices of the contigs
    to yield: those with hits if ``hits_only``, else all. ``annotation`` is the keywords of
    _annotate_contig."""
    for contig_id in hits:
        # Hit-conversion boundary: a record only becomes a full SeqRecord once it
        # has a hit. Non-hit lean/search records are only materialized if they are returned (below).
        contig = _materialize_lean_contig(contigs_list[contig_id], dropped_types)
        contigs_list[contig_id] = contig
        _annotate_contig(contig, hits[contig_id], **annotation)

    if hits_only:
        return_contigs = sorted(hits.keys())
    else:
        return_contigs = list(range(len(contigs_list)))
        for contig_id in return_contigs: # contigs without hits are returned too, so they need to be full SeqRecords
            contigs_list[contig_id] = _materialize_lean_contig(contigs_list[contig_id], dropped_types)

    return return_contigs


def split_hits_by_query(contig_hits: Dict[int, List[SearchResult]], decoys: AbstractSet[str] = frozenset()) -> Dict[str, Dict[int, List[SearchResult]]]:
    """Split the hits of one contig (``{feature index: [hits]}``, as run_search gives them) by
    query: each reference that is not a decoy. A query's hits are its own hits on the contig, with
    every decoy hit on the contig beside them, as a search for that query and the decoys alone
    would find them. Queries are in the order of their first hit; contigs where only decoys hit
    have no queries."""
    by_query: Dict[str, Dict[int, List[SearchResult]]] = {}
    decoy_hits: Dict[int, List[SearchResult]] = {}
    for feature_id, feature_hits in contig_hits.items():
        for hit in feature_hits:
            if hit.name in decoys:
                decoy_hits.setdefault(feature_id, []).append(hit)
            else:
                by_query.setdefault(hit.name, {}).setdefault(feature_id, []).append(hit)
    if decoy_hits:
        by_query = {query: {feature_id: query_hits.get(feature_id, []) + decoy_hits.get(feature_id, [])
                            for feature_id in contig_hits if feature_id in query_hits or feature_id in decoy_hits}
                    for query, query_hits in by_query.items()}
    return by_query


def _annotate_hits_by_query(contigs_list, hits, *, decoys, dropped_types, **annotation) -> List[Tuple[str, SeqRecord]]:
    """Like _annotate_hits with hits_only, but each contig is annotated separately for each
    query that hit it (see split_hits_by_query), as a search for that query alone would annotate
    it. Returns (query, annotated copy of the contig) pairs, in contig order."""
    out = list()
    for contig_id in sorted(hits):
        by_query = split_hits_by_query(hits[contig_id], decoys)
        if not by_query:
            continue
        contig = _materialize_lean_contig(contigs_list[contig_id], dropped_types)
        for query, query_hits in by_query.items():
            # The annotations add features and set annotations, so each query gets its own
            # feature list and annotations; the features themselves are only read downstream.
            record = copy.copy(contig)
            record.features = list(contig.features)
            record.annotations = dict(contig.annotations)
            _annotate_contig(record, query_hits, **annotation)
            out.append((query, record))
    return out


def _annotate_contig(contig: SeqRecord, contig_hits: Dict[int, List[SearchResult]], *, max_hits, max_overlap, no_annotations,
                     best_annotation, overlap_by_db, max_hits_per_contig, allowed_taxids):
    """Annotate ``contig`` (a full SeqRecord) with its hits: ``{feature index: [hits]}``, where
    a protein's hits are at 0 and a nucleotide contig's contig-level hits at -1."""
    if contig.annotations['molecule_type'] == "protein":
        add_protein_annotations(contig, contig_hits[0], max_hits, max_overlap, no_annotations, best_annotation, overlap_by_db=overlap_by_db)
        return
    cds_hits = {feature_id: feature_hits for feature_id, feature_hits in contig_hits.items() if feature_id != -1}
    contig_hits = contig_hits.get(-1)
    if contig_hits and allowed_taxids is not None:
        # Whole-contig nucleotide hits couldn't be taxonomy-filtered pre-search (the
        # region is only known now). For GenBank records, drop hits whose region's
        # longest covering source is not allowed (a no-op for single-source contigs
        # that already passed pre-search; the real work is gappy multi-source contigs).
        # FASTA records have no source features -- their per-record taxid was already
        # checked pre-search -- so leave their hits alone.
        sources = get_sources(contig)
        if sources:
            # Use the mapped hit location (handles origin-spanning hits on circular
            # contigs, which build_contig_hit_location splits into a join) so the
            # region is resolved in the same coordinates as the source features.
            def _hit_allowed(h):
                loc = build_contig_hit_location(contig, h)
                region = [(int(p.start), int(p.end)) for p in loc.parts]
                return taxid_allowed(location_taxid(region, sources), allowed_taxids,
                                     f"record {contig.id!r}, nucleotide hit {loc}")
            contig_hits = [h for h in contig_hits if _hit_allowed(h)]
    if contig_hits:
        add_contig_nucleic_acid_annotations(contig, contig_hits, max_hits, max_overlap, no_annotations, best_annotation, overlap_by_db=overlap_by_db, max_hits_per_contig=max_hits_per_contig)
    if cds_hits:
        add_nucleic_acid_annotations(contig, cds_hits, max_hits, max_overlap, no_annotations, best_annotation, overlap_by_db=overlap_by_db,
                                     keep_contig_hits=bool(contig_hits))

# Bases on each side of the origin of a circular contig that are searched for genes crossing it. Longer than nearly all genes.
CIRCULAR_GENE_CALL_WINDOW = 20000
# prodigal never predicts genes that overlap by more than this on the same strand, or on opposite strands
# (MAX_SAM_OVLP and MAX_OPP_OVLP in prodigal). An origin-crossing gene overlapping a gene from the main pass by more conflicts with it.
_PRODIGAL_MAX_SAME_STRAND_OVERLAP = 60
_PRODIGAL_MAX_OPPOSITE_STRAND_OVERLAP = 200

def _prodigal_linear_location(pred, rec_len):
    """The location of a prodigal gene on a linear sequence, and its codon_start.

    A gene that runs off the edge of the sequence is extended to the edge (prodigal stops it at the last whole codon), and the extended
    end is marked with '<' or '>'. codon_start is set if the 5' end was extended.
    """
    strand = pred.strand
    start = pred.begin - 1
    end = pred.end
    five_prime_extension = 0 # bases added to the 5' end by extending it to the edge of the contig
    # pyrodigal's partial_begin and partial_end refer to the left and right ends of the sequence, regardless of strand.
    if pred.partial_begin:
        if start < 3:
            if strand != -1:
                five_prime_extension = start
            start = 0
        start = BeforePosition(start)
    if pred.partial_end:
        if rec_len - end < 3:
            if strand == -1:
                five_prime_extension = rec_len - end
            end = rec_len
        end = AfterPosition(end)
    return FeatureLocation(start, end, strand), five_prime_extension + 1

def _prodigal_origin_genes(orf_finder, seq:bytes, existing_locations):
    """Finds the genes that cross the origin of a circular sequence.

    prodigal treats sequences as linear, so the main pass can't call genes that cross the origin. Here prodigal is run on a window
    spanning the origin (the end of the sequence followed by its start), and the genes that cross the junction are mapped back
    to the sequence as joins. The rest of the window's genes are ignored: the main pass already called them, using the whole sequence.
    Genes that conflict with the main pass (they overlap a main-pass gene more than prodigal itself would allow) are skipped.

    Args:
        orf_finder: the pyrodigal.GeneFinder used for the main pass
        seq: the sequence of the circular contig
        existing_locations: locations of the genes from the main pass

    Returns:
        list of (location, translation) for the genes that cross the origin
    """
    seq_len = len(seq)
    # bases from the end and from the start of the sequence. Short sequences are rotated whole, so no base is used twice.
    left = min(CIRCULAR_GENE_CALL_WINDOW, seq_len - seq_len // 2)
    right = min(CIRCULAR_GENE_CALL_WINDOW, seq_len // 2)
    window = seq[seq_len - left:] + seq[:right]
    out = list()
    for pred in orf_finder.find_genes(window):
        start = pred.begin - 1
        end = pred.end
        if pred.partial_begin or pred.partial_end or not (start < left < end):
            continue
        before_origin = FeatureLocation(seq_len - left + start, seq_len, pred.strand)
        after_origin = FeatureLocation(0, end - left, pred.strand)
        parts = [before_origin, after_origin] if pred.strand != -1 else [after_origin, before_origin] # in order along the gene
        location = CompoundLocation(parts, operator="join")
        conflict = False
        for existing in existing_locations:
            max_overlap = _PRODIGAL_MAX_SAME_STRAND_OVERLAP if existing.strand == location.strand else _PRODIGAL_MAX_OPPOSITE_STRAND_OVERLAP
            overlap = sum(max(0, min(int(a.end), int(b.end)) - max(int(a.start), int(b.start))) for a in location.parts for b in existing.parts)
            if overlap > max_overlap:
                conflict = True
                break
        if not conflict:
            out.append((location, pred.translate()))
    return out

def prodigal_CDS_annotate(rec:SeqRecord):
    """Annotate a SeqRecord with CDS features using prodigal

    Args:
        rec (SeqRecord): SeqRecord to annotate

    On linear contigs, genes that run off the edge of the contig are kept, as partial CDSs: like GenBank partial CDSs, they are extended
    to the edge (prodigal stops them at the last whole codon), marked with '<' or '>', and given a codon_start if the 5' end is partial.
    The translation is prodigal's, of the codons on the contig.
    On circular contigs, the ends of the sequence aren't real ends. Genes that cross the origin are called separately
    (see _prodigal_origin_genes) and annotated as joins across the origin.
    """
    orf_finder = pyrodigal.GeneFinder(meta=True)
    circular = rec.annotations.get("topology") == "circular"
    seq = bytes(rec.seq)

    genes = list() # (location, translation, codon_start)
    for pred in orf_finder.find_genes(seq):
        if circular and (pred.partial_begin or pred.partial_end):
            continue # called whole by _prodigal_origin_genes, if it crosses the origin
        location, codon_start = _prodigal_linear_location(pred, len(rec))
        genes.append((location, pred.translate(), codon_start))
    if circular and len(seq) > 0:
        genes.extend((location, translation, 1) for location, translation in _prodigal_origin_genes(orf_finder, seq, [gene[0] for gene in genes]))

    for i, (location, translation, codon_start) in enumerate(genes, start=1):
        qualifiers = {"translation":[translation], "gene_id":[f"{rec.id}_{i}"]}
        if codon_start != 1:
            qualifiers["codon_start"] = [str(codon_start)]
        feature = SeqFeature(location=location, type="CDS", qualifiers=qualifiers)
        feature.qualifiers['cds_id'] = [get_cds_unique_name(feature)]
        rec.features.append(feature)

def domainate(records: Iterable[SeqRecord], *, references: Optional[Iterable[str]], z: int, evalue: float = 0.001,
              max_hits_per_cds: Optional[int] = None, max_overlap: float = 1, cpu: int = 0, batch_size: int = 10000,
              pre_parsed_references: Optional[Dict[str, Dict[str, Any]]] = None,
              best_annotation: bool = False, gene_call: Optional[str] = None, min_evalue: float = 0.0,
              max_mode: bool = False, foldseek: Optional[List[str]] = None,
              esm2_3di_weights: Optional[str] = None, esm2_3di_device: str = "cuda:0", overlap_by_db: bool = False,
              max_hits_per_contig: Optional[int] = None, foldseek_device: str = "cpu", partial: str = "include",
              foldseek_path: Optional[str] = None, prostt5_weights: Optional[str] = None,
              prostt5_device: str = "cpu", system_models: Optional[Sequence[Any]] = None,
              systems: Optional[Set[str]] = None, max_system_overlap: float = 1.0,
              max_systems_per_contig: Optional[int] = None, truncated_systems: str = "exclude",
              bit_cutoffs: Optional[str] = None) -> Iterator[SeqRecord]:
    """Annotate every input record with domain hits, retaining records without hits.

    Search references against proteins/CDSs or nucleotide contigs, adding Domainator
    features passing evalue, min_evalue, overlap, and hit-count thresholds. references=None
    uses pre_parsed_references. z is HMMER's database size, cpu=0 uses all cores, and
    batch_size bounds the protein search batches. gene_call and partial control CDSs
    searched; max_mode disables heuristic filters. Foldseek options configure optional
    structural searches. best_annotation also adds Domain_Search best-hit features.
    Use domain_search for taxonomy filtering, hit-only output, or optional annotations.
    bit_cutoffs ("gathering", "trusted" or "noise") searches protein HMM profiles that have those
    score cutoffs with them instead of evalue, like hmmsearch --cut_ga; then evalue doesn't
    filter system evidence either.

    system_models (model files, directories holding systems.yaml, or ModelCollections; see
    find_systems) also annotates the systems the models find, as Domain_System features.
    systems restricts the models to these names (``name`` or ``database:name``). The profiles
    in the models' reference files are searched too, each with the larger of evalue and its
    loosest model threshold, and are exempt from max_hits_per_cds and max_overlap, so that
    detection, not the search, chooses between hits. As in find_systems, a hit counts as
    evidence only if it also passes evalue. max_system_overlap, max_systems_per_contig and
    truncated_systems are as for find_systems. Protein records get no systems.
    """
    search = dict(z=z, evalue=evalue, cpu=cpu, batch_size=batch_size, min_evalue=min_evalue, max_mode=max_mode,
                  partial=partial, bit_cutoffs=bit_cutoffs)
    first_pass = dict(
        max_hits_per_cds=max_hits_per_cds, max_overlap=max_overlap, best_annotation=best_annotation,
        gene_call=gene_call, foldseek=foldseek, esm2_3di_weights=esm2_3di_weights, esm2_3di_device=esm2_3di_device,
        overlap_by_db=overlap_by_db, max_hits_per_contig=max_hits_per_contig, foldseek_device=foldseek_device,
        foldseek_path=foldseek_path, prostt5_weights=prostt5_weights, prostt5_device=prostt5_device)
    if system_models is None:
        yield from _domainate(records, references=references, pre_parsed_references=pre_parsed_references,
                              **search, **first_pass)
        return

    collections = read_system_models(system_models)
    if systems is not None:
        collections = select_models(collections, systems)
    model_files = model_reference_files(collections)
    model_databases = {db_name_from_path(path) for path in model_files}
    # A reference that is also a model's reference file is searched only once, as a model profile.
    if references is not None:
        model_paths = {os.path.realpath(path) for path in model_files}
        references = [path for path in references if os.path.realpath(path) not in model_paths]
    elif pre_parsed_references is not None:
        pre_parsed_references = {algorithm: {db: refs for db, refs in databases.items() if db not in model_databases}
                                 for algorithm, databases in pre_parsed_references.items()}
        pre_parsed_references = {algorithm: databases for algorithm, databases in pre_parsed_references.items() if databases}
    searches_references = bool(references) or foldseek is not None or (references is None and bool(pre_parsed_references))
    if not searches_references and not model_files:
        raise InputError("Nothing to search: give references, or system models that list reference_files.")

    stream = records
    if searches_references:
        stream = _domainate(stream, references=references, pre_parsed_references=pre_parsed_references, **search, **first_pass)
    if model_files:
        stream = _domainate(stream, references=None, pre_parsed_references=read_references(model_files, foldseek=None),
                            max_hits_per_cds=None, max_overlap=1, best_annotation=False,
                            gene_call=None if searches_references else gene_call,
                            profile_evalues=model_profile_evalues(collections, model_files, evalue), **search)
    # with bit_cutoffs, the profiles' cutoffs replace evalue, so it doesn't filter evidence either
    yield from annotate_systems(stream, collections, evalue=None if bit_cutoffs is not None else evalue, partial=partial,
                                max_system_overlap=max_system_overlap, max_systems_per_contig=max_systems_per_contig,
                                truncated_systems=truncated_systems)


def _domainate(records: Iterable[SeqRecord], *, references: Optional[Iterable[str]], z: int, evalue: float = 0.001,
              max_hits_per_cds: Optional[int] = None, max_overlap: float = 1, cpu: int = 0, batch_size: int = 10000,
              hits_only: bool = False, no_annotations: bool = False, pre_parsed_references: Optional[Dict[str, Dict[str, Any]]] = None,
              best_annotation: bool = False, gene_call: Optional[str] = None, min_evalue: float = 0.0,
              allowed_taxids: Optional[Union[AbstractSet[int], TaxonomyFilter]] = None,
              max_mode: bool = False, foldseek: Optional[List[str]] = None,
              esm2_3di_weights: Optional[str] = None, esm2_3di_device: str = "cuda:0", overlap_by_db: bool = False,
              max_hits_per_contig: Optional[int] = None, foldseek_device: str = "cpu", partial: str = "include",
              foldseek_path: Optional[str] = None, prostt5_weights: Optional[str] = None,
              prostt5_device: str = "cpu", profile_evalues: Optional[Dict[Tuple[str, str], float]] = None,
              bit_cutoffs: Optional[str] = None) -> Iterator[SeqRecord]:
    """Annotate the CDSs (or proteins) of ``records`` with their domain hits, yielding each record.

    Searches the proteins, and with nucleotide references the contigs, against ``references``
    (hmmsearch, phmmer, nhmmer, Infernal or Foldseek) and adds a Domainator feature for each hit
    kept.

    Args:
        records: the contigs or proteins (SeqRecords).
        references: HMM, covariance model or protein FASTA files to search with. With None (and
            no ``foldseek``), ``pre_parsed_references`` is used instead.
        z: the database size for e-values (hmmsearch's Z), as ``-Z``.
        evalue: keep hits with an e-value at most this.
        max_hits_per_cds: keep at most this many hits per CDS or protein (None: all).
        max_overlap: the largest fraction of a hit that may overlap a better hit on the same CDS
            (1: no overlap filter).
        cpu: threads for the search (0: all cores).
        batch_size: how many proteins to search at a time.
        hits_only: yield only records with at least one hit.
        no_annotations: add no Domainator features (with ``best_annotation``, record only the
            best hits).
        pre_parsed_references: references already read with ``read_references``, used when
            ``references`` is None.
        best_annotation: also add a Domain_Search feature for the best hit of each CDS or
            protein, as domain_search does.
        gene_call: "all" deletes the existing CDS and Domainator annotations and calls genes on
            every contig; "unannotated" calls genes only on contigs without CDSs; None keeps the
            existing CDSs.
        min_evalue: keep hits with an e-value at least this.
        allowed_taxids: search only the CDSs whose taxid is in this set (the per-CDS filter
            domain_search uses; see ``get_prot_list``).
        max_mode: turn off HMMER's heuristic filters: much slower, but more sensitive.
        foldseek: Foldseek databases to search.
        esm2_3di_weights: the ESM-2 3Di checkpoint that predicts the 3Di sequences the Foldseek
            search needs.
        esm2_3di_device: the device to run the ESM-2 3Di model on.
        prostt5_weights: foldseek's ProstT5 weights (from 'foldseek databases ProstT5'): have
            foldseek predict the 3Di sequences with ProstT5 instead of ESM-2 3Di. One of
            ``esm2_3di_weights`` and ``prostt5_weights`` is needed to search ``foldseek``.
        prostt5_device: "cpu" to run ProstT5 on the CPU, or a CUDA device ("cuda", "cuda:0", ...).
        overlap_by_db: apply ``max_overlap`` within each database separately.
        max_hits_per_contig: with ``best_annotation``, the most best-hit features to add per
            contig for contig-level (nhmmer or Infernal) hits. None: all.
        foldseek_device: "cpu" to run the Foldseek search on the CPU, or a CUDA
            device ("cuda", "cuda:0", ...).
        partial: which proteins/CDSs to search, by fragment status: "include" (all, the
            default), "exclude" (skip fragments), or "only" (only fragments). CDSs with '<' or
            '>' location markers are fragments, as are protein records with a UniProt
            " (Fragment)" header. See partial.get_fragment_status.
        foldseek_path: the foldseek program, if it is not on the PATH.
        profile_evalues: e-value thresholds that replace ``evalue`` for some references, by
            (database, reference name), such as the profiles of system models.
        bit_cutoffs: "gathering", "trusted" or "noise": protein HMM profiles that have these
            score cutoffs are searched with them, like hmmsearch --cut_ga, --cut_tc or --cut_nc,
            instead of with ``evalue``; profiles without them use ``evalue``, with a warning.

    Yields:
        The annotated records (with ``hits_only``, only those with hits).
    """

    annotation = _annotation_options(max_hits_per_cds, max_overlap, no_annotations, best_annotation, overlap_by_db, max_hits_per_contig, allowed_taxids)
    for contigs_list, hits, dropped_types in _searched_batches(
            records, references=references, z=z, evalue=evalue, cpu=cpu, batch_size=batch_size,
            pre_parsed_references=pre_parsed_references, best_annotation=best_annotation, gene_call=gene_call,
            min_evalue=min_evalue, allowed_taxids=allowed_taxids, max_mode=max_mode, foldseek=foldseek,
            esm2_3di_weights=esm2_3di_weights, esm2_3di_device=esm2_3di_device, foldseek_device=foldseek_device,
            partial=partial, foldseek_path=foldseek_path, prostt5_weights=prostt5_weights, prostt5_device=prostt5_device,
            profile_evalues=profile_evalues, bit_cutoffs=bit_cutoffs):
        for contig_id in _annotate_hits(contigs_list, hits, hits_only=hits_only, dropped_types=dropped_types, **annotation):
            yield contigs_list[contig_id]


def _annotation_options(max_hits_per_cds, max_overlap, no_annotations, best_annotation, overlap_by_db, max_hits_per_contig, allowed_taxids):
    """The keywords of _annotate_contig, from the options of _domainate."""
    return dict(max_hits=sys.maxsize if max_hits_per_cds is None else max_hits_per_cds, max_overlap=max_overlap,
                no_annotations=no_annotations, best_annotation=best_annotation, overlap_by_db=overlap_by_db,
                max_hits_per_contig=max_hits_per_contig, allowed_taxids=allowed_taxids)


def _domainate_by_query(records: Iterable[SeqRecord], *, decoys: AbstractSet[str] = frozenset(),
                        max_hits_per_cds: Optional[int] = None, max_overlap: float = 1, no_annotations: bool = False,
                        best_annotation: bool = False, overlap_by_db: bool = False, max_hits_per_contig: Optional[int] = None,
                        **search) -> Iterator[Tuple[str, SeqRecord]]:
    """Search ``records`` once, and annotate each record with hits separately for each query
    (reference) that hit it, as _domainate with ``hits_only`` would annotate it in a search for
    that query alone. ``decoys`` are references that are not queries: each query's annotations
    also have the decoy hits, as in a search for that query and the decoys.

    ``search`` is the keywords of _domainate that are not listed here (``references``, ``z``,
    ``evalue``, ...).

    Yields:
        (query, annotated copy of a record) pairs: the records in input order, and each
        record's queries in the order of their first hit on it.
    """
    annotation = _annotation_options(max_hits_per_cds, max_overlap, no_annotations, best_annotation, overlap_by_db,
                                     max_hits_per_contig, search.get("allowed_taxids"))
    for contigs_list, hits, dropped_types in _searched_batches(records, best_annotation=best_annotation, **search):
        yield from _annotate_hits_by_query(contigs_list, hits, decoys=decoys, dropped_types=dropped_types, **annotation)


def _searched_batches(records: Iterable[SeqRecord], *, references: Optional[Iterable[str]], z: int, evalue: float = 0.001,
                      cpu: int = 0, batch_size: int = 10000, pre_parsed_references: Optional[Dict[str, Dict[str, Any]]] = None,
                      best_annotation: bool = False, gene_call: Optional[str] = None, min_evalue: float = 0.0,
                      allowed_taxids: Optional[Union[AbstractSet[int], TaxonomyFilter]] = None,
                      max_mode: bool = False, foldseek: Optional[List[str]] = None,
                      esm2_3di_weights: Optional[str] = None, esm2_3di_device: str = "cuda:0",
                      foldseek_device: str = "cpu", partial: str = "include",
                      foldseek_path: Optional[str] = None, prostt5_weights: Optional[str] = None,
                      prostt5_device: str = "cpu", profile_evalues: Optional[Dict[Tuple[str, str], float]] = None,
                      bit_cutoffs: Optional[str] = None) -> Iterator[Tuple[List[SeqRecord], Dict, Set[str]]]:
    """Prepare ``records`` for searching and search them in batches of about ``batch_size``
    proteins (see _domainate for the keywords).

    Yields:
        (contigs, hits, dropped_types) for each batch: the batch's records (lean or full), the
        run_search hits by contig index and feature index, and the feature types cleared before
        indexing, which _materialize_lean_contig needs.
    """
    cpu = resolve_cpu(cpu)
    if bit_cutoffs not in (None, *BIT_CUTOFFS):
        raise ValueError(f"bit_cutoffs must be one of {', '.join(BIT_CUTOFFS)}, not {bit_cutoffs}")
    search = dict(evalue=evalue, cpu=cpu, z=z, min_evalue=min_evalue, max_mode=max_mode, foldseek_device=foldseek_device,
                  foldseek_path=foldseek_path, prostt5_weights=prostt5_weights, prostt5_device=prostt5_device,
                  profile_evalues=profile_evalues, bit_cutoffs=bit_cutoffs)
    if references is None and foldseek is None:
        reference_groups = pre_parsed_references
    else:
        reference_groups = read_references(references, foldseek=foldseek)

    if "foldseek" in reference_groups:
        if (esm2_3di_weights is None) == (prostt5_weights is None):
            raise ValueError("Searching foldseek databases needs exactly one of esm2_3di_weights and prostt5_weights.")
        if prostt5_weights is not None:
            foldseek_builder = foldseek_lib.ProstT5Builder()
        else:
            foldseek_builder = foldseek_lib.foldseekBuilder(esm2_3di_device, esm2_3di_weights)

    if gene_call not in (None, 'all', 'unannotated'):
        raise ValueError("gene_call must be one of None, 'all', or 'unannotated'")
    
    clear_domainator_annotations = False
    clear_CDS_annotations = False
    if gene_call == 'all':
        clear_domainator_annotations = True
        clear_CDS_annotations = True

    # Feature kinds cleared before indexing. For the LeanSearchContig fast path this
    # must be applied consistently when extracting search peptides and when
    # materializing a hit, so the (contig_index, feature_index) names line up.
    dropped_types = set()
    if best_annotation:
        dropped_types.add(DOMAIN_SEARCH_BEST_HIT_NAME)
    if clear_domainator_annotations:
        dropped_types.add(DOMAIN_FEATURE_NAME)
    if clear_CDS_annotations:
        dropped_types.add("CDS")

    if partial not in PARTIAL_CHOICES:
        raise ValueError(f"partial must be one of {', '.join(PARTIAL_CHOICES)}, not {partial}")
    
    contigs_list = list()
    proteins_list = list()
    nucleic_acid_list = list()
    infernal_nucleic_acid_list = list()
    foldseek_list = list()
    contig_index = 0

    nhmmer_extension = get_max_reference_length(reference_groups, "nhmmer")
    infernal_extension = get_max_reference_length(reference_groups, "infernal")
    
    # The lean fast path handles the common case (no gene calling, no foldseek);
    # other cases need a full SeqRecord, so materialize lean records up front.
    needs_full_record = (gene_call is not None) or ("foldseek" in reference_groups)

    for rec in records:
        if LEAN_SEARCH_TYPES and isinstance(rec, LEAN_SEARCH_TYPES):
            if needs_full_record:
                # Complex case: materialize to a full record and treat as usual.
                rec = lean_to_seqrecord(materialize_lean_search(rec, None))
                CDS_count = clean_rec(rec, best_annotation, clear_domainator_annotations, clear_CDS_annotations)
            else:
                # Bulk fast path: no per-feature objects, no clean_rec; the search
                # object yields peptides directly and is materialized only on hit.
                CDS_count = 0
        elif isinstance(rec, LeanContig):
            if needs_full_record:
                rec = lean_to_seqrecord(rec)
                CDS_count = clean_rec(rec, best_annotation, clear_domainator_annotations, clear_CDS_annotations)
            else:
                CDS_count = _lean_clean(rec, best_annotation, clear_domainator_annotations, clear_CDS_annotations)
        else:
            CDS_count = clean_rec(rec, best_annotation, clear_domainator_annotations, clear_CDS_annotations)
        if CDS_count == 0 and rec.annotations['molecule_type'] != "protein" and gene_call is not None:
            prodigal_CDS_annotate(rec)
        contigs_list.append(rec)
        if "foldseek" in reference_groups:
            foldseek_list.extend([foldseek_builder(name, prot) for name, prot in get_prot_list(rec, contig_index, dropped_types, allowed_taxids=allowed_taxids, partial=partial)])
        if "hmmsearch" in reference_groups or "phmmer" in reference_groups or "foldseek" in reference_groups:
            proteins_list.extend([get_pyhmmer_digital_sequence(name, prot) for (name, prot) in get_prot_list(rec, contig_index, dropped_types, allowed_taxids=allowed_taxids, partial=partial)])
        # Whole-contig nucleotide search can't pre-filter per region (the hit envelope is
        # unknown until after the search), so we only skip a contig pre-search when its
        # taxonomy excludes it entirely; surviving contigs are post-filtered per hit region
        # in _annotate_contig. _nucleotide_contig_searchable returns False to skip.
        nucleotide_ok = allowed_taxids is None or _nucleotide_contig_searchable(rec, allowed_taxids)
        if "nhmmer" in reference_groups and rec.annotations['molecule_type'] != "protein" and nucleotide_ok:
            nucleic_acid_list.append(get_pyhmmer_digital_nucleotide_sequence(f"{contig_index},contig,{len(rec)}", get_contig_search_sequence(rec, nhmmer_extension)))
        if "infernal" in reference_groups and rec.annotations['molecule_type'] != "protein" and nucleotide_ok:
            infernal_nucleic_acid_list.append(get_pyhmmer_digital_nucleotide_sequence(f"{contig_index},contig,{len(rec)}", get_contig_search_sequence(rec, infernal_extension), pyhmmer.easel.Alphabet.rna()))
        contig_index += 1
        if len(proteins_list) >= batch_size:
            yield contigs_list, run_search(proteins_list, nucleic_acid_list, infernal_nucleic_acid_list, foldseek_list, reference_groups, **search), dropped_types
            contigs_list = list()
            proteins_list = list()
            nucleic_acid_list = list()
            infernal_nucleic_acid_list = list()
            foldseek_list = list()
            contig_index = 0

    yield contigs_list, run_search(proteins_list, nucleic_acid_list, infernal_nucleic_acid_list, foldseek_list, reference_groups, **search), dropped_types


def build_parser():
    parser = tool_parser(__doc__)


    add_input(parser, "the genbank or fasta files to annotate. Genbank files can be nucleotide (with CDS annotations) or peptide. Fasta files can be protein or nucleotide; use --alphabet to specify which.", stdin=False)
    add_alphabet(parser)
    
    parser.add_argument('-r', '--reference', required=False, type=str,
                        default=None, nargs='+',
                        help="References to search for in the --input records. Supported types are protein HMMs, protein FASTA, nucleotide FASTA, nucleotide HMMs, and infernal CM files.")
    
    parser.add_argument("--foldseek", nargs="+", default=None, type=str, required=False,
                        help="Foldseek database files.")
    parser.add_argument("--esm2_3di_weights", default=None, type=str, required=False,
                        help="checkpoint file for esm2_3Di model.") # TODO: this should be automated.
    parser.add_argument("--esm2_3di_device", default="cuda:0", type=str, required=False,
                        help="device to use for esm2_3Di model.")
    parser.add_argument("--prostt5_weights", default=None, type=str, required=False,
                        help="foldseek's ProstT5 weights directory (from 'foldseek databases ProstT5 weights tmp'). "
                        "foldseek then predicts the 3Di sequences with ProstT5, instead of the esm2_3Di model.")
    parser.add_argument("--prostt5_device", default="cpu", type=str, required=False,
                        help="device to run ProstT5 on: 'cpu', or a CUDA device string ('cuda', 'cuda:0', ...), "
                        "which requires a GPU build of foldseek.")
    parser.add_argument("--foldseek_device", default="cpu", type=str, required=False,
                        help="device to use for the foldseek search. 'cpu' for a CPU-only search, "
                        "or a CUDA device string ('cuda', 'cuda:0', 'cuda:1', ...) to enable GPU-accelerated search. "
                        "GPU search requires a recent foldseek and a GPU-compatible (padded) target database "
                        "(see 'foldseek makepaddedseqdb').")
    parser.add_argument("--foldseek_path", default=None, type=str, required=False,
                        help="path to the foldseek executable, if it is not on the PATH.")
    
    add_seq_outputs(parser)


    parser.add_argument('-Z', default=1000, type=int, 
                        help="Passed as the -Z parameter to hmmsearch: Assert that the total number of targets in your searches is <x>, for the purposes of per-sequence E-value calculations, rather than the actual number of targets seen. "
                        "\n"
                        "Set to 0 to use the number of target sequences in the input. "
                        "Supplying -Z is recommended for most use cases of domainate, as it will speed up the search and make comparisons between searches more meaningful.")

    parser.add_argument('-e', '--evalue', type=PositiveFloat, default=0.001, 
                        help="threshold E value for the domain hit. Must be <=10.")
    
    parser.add_argument('--min_evalue', type=NonNegativeFloat, default=0.0,
                        help="hits with E value LOWER (as in BETTER) than this will be filtered out. NOT FREQUENTLY USED. Use only if you want to eliminate close matches. Must be >=0. [default 0]")

    parser.add_argument('--bit_cutoffs', type=str, default=None, choices=BIT_CUTOFFS,
                        help="Search protein HMM profiles with their own score cutoffs instead of -e, as hmmsearch "
                             "--cut_ga, --cut_tc and --cut_nc do: gathering (GA), trusted (TC) or noise (NC). A hit is "
                             "kept when its sequence and domain scores reach the profile's two cutoffs. Profiles without "
                             "them, and other reference types, use -e.")

    parser.add_argument('--max_hits_per_cds', type=int, default=None,
                        help="the maximum number of domains to be reported per CDS. If not specified, then all hits are reported.")
    
    parser.add_argument('--max_mode', action="store_true", default=False,
                        help="Run hmmsearch, phmmer, or nhmmer in maximum sensitivity mode, which is much slower, but more sensitive.")

    parser.add_argument("--partial", type=str, default="include", choices=PARTIAL_CHOICES, help=PARTIAL_HELP)

    parser.add_argument('--cpu', type=int, default=0,
                        help="the number of cores of the cpu which are used at a time to run the search (0: one thread per physical core)")
    parser.add_argument('--max_overlap', type=float, default=1,
                        help="the maximum fractional of overlap between domains to be included in the annotated genbank. If >= 1, then no overlap filtering will be done.")
    parser.add_argument("--overlap_by_db", action='store_true', default=False,
                        help="If activated, then overlap filtering will be done by database, rather than all together.")

    parser.add_argument("--batch_size", type=int, default=10000, required=False,
                        help="How many target sequences to search at one time in a batch. Increasing this number might improve speeds at the cost of memory.")
    #TODO: maybe add an hmm_batch_size parameter in case there are really huge hmm files that don't all fit in memory?
 

    parser.add_argument('--gene_call', type=str, default=None, choices=["all", "unannotated"], required=False,
                        help="When activated, new CDS annotations will be added with Prodigal in Metagenomic mode. If 'all', then any existing CDS annotations will be deleted and all contigs will be re-annotated. If 'unannotated', then only contigs without CDS annotations will be annotated. "
                        "If you supply a nucleotide fasta file, be sure to also specify --alphabet nucleotide. "
                        "-Z 0 can't be used with gene calling, because the number of target sequences isn't known until the genes are called.")

    add_system_models(parser)
    add_list_and_file(parser, "systems", help="With --system_models, only look for the models with these names "
                                              "(name or database:name).")
    add_system_detection(parser)

    add_max_output_gb_argument(parser)
    parser.add_argument('--config', action=ActionConfigFile)
    declare_outputs(parser, ["genbank_out", "fasta_out"])
    return parser


def main(argv):
    parser = build_parser()
    params = parser.parse_args(argv)

    if params.evalue > 10:
        parser.error("-e/--evalue must be <= 10.")
    if params.Z == 0 and params.gene_call is not None:
        parser.error("-Z 0 can't be used with --gene_call: give the database size explicitly.")

    if params.reference is None and params.foldseek is None and params.system_models is None:
        parser.error("You must specify at least one reference database (-r/--reference, --foldseek or --system_models).")
    if params.foldseek is not None and (params.esm2_3di_weights is None) == (params.prostt5_weights is None):
        parser.error("--foldseek needs exactly one of --esm2_3di_weights and --prostt5_weights.")
    if params.max_hits_per_cds is not None and params.max_hits_per_cds < 1:
        parser.error("--max_hits_per_cds must be at least 1. Leave it out to report all hits.")
    check_outputs(parser, params)
    reject_stdin(parser, params.input, "it reads its input more than once (to detect sequence types and count proteins)")

    collections = None
    references = params.reference
    if params.system_models is not None:
        collections = read_system_models(params.system_models)
        systems = list_and_file_to_dict_keys(params.systems, params.systems_file, as_set=True)
        if systems is not None:
            collections = select_models(collections, systems)
        model_files = model_reference_files(collections)
        if references is not None:  # searched as model profiles instead
            model_paths = {os.path.realpath(path) for path in model_files}
            references = [path for path in references if os.path.realpath(path) not in model_paths] or None
        if not model_files and references is None and params.foldseek is None:
            parser.error("The --system_models list no reference_files to search: give -r/--reference too.")
    reference_groups = read_references(references, foldseek=params.foldseek)
    molecule_types = get_input_molecule_types(params.input, default_molecule_type=params.alphabet)
    validate_input_molecule_types(molecule_types, reference_groups)
    if collections is not None and "protein" in molecule_types and any(map(_reference_is_nucleic_acid, model_files)):
        raise ValueError("Cannot search protein inputs with a nucleotide reference.")

    ## figure out if we are using every contig or just certain, named contigs ##
    #contigs_needed = list_and_file_to_dict_keys(params.contigs, params.contigs_file)

    Z = params.Z
    if Z == 0:
        Z = 0
        for file_path in params.input: 
            Z += count_peptides(file_path)


    # Run
    annotated = domainate(
            parse_seqfiles(params.input, None, filetype_override=None, default_molecule_type=params.alphabet),
            references=None,
            z=Z,
            evalue=params.evalue,
            min_evalue=params.min_evalue,
            max_hits_per_cds=params.max_hits_per_cds,
            max_overlap=params.max_overlap,
            cpu=params.cpu,
            batch_size=params.batch_size,
            pre_parsed_references=reference_groups,
            gene_call=params.gene_call,
            max_mode=params.max_mode,
            bit_cutoffs=params.bit_cutoffs,
            foldseek=None,
            esm2_3di_weights=params.esm2_3di_weights,
            esm2_3di_device=params.esm2_3di_device,
            foldseek_device=params.foldseek_device,
            foldseek_path=params.foldseek_path,
            prostt5_weights=params.prostt5_weights,
            prostt5_device=params.prostt5_device,
            overlap_by_db=params.overlap_by_db,
            partial=params.partial,
            system_models=collections,
            max_system_overlap=params.max_system_overlap,
            max_systems_per_contig=params.max_systems_per_contig,
            truncated_systems=params.truncated_systems,
        )
    write_seq_outputs(annotated, genbank=params.genbank_out, fasta=params.fasta_out,
                      max_output_bytes=max_output_gb_to_bytes(params.max_output_gb),
                      mitigation_options=["--max_hits_per_cds", "--evalue"])
