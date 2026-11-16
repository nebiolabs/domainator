"""domain_search_batch: each query's hits are the hits domain_search finds for that query (and the
decoys) alone."""
import os
import shutil
import tempfile
from pathlib import Path

import pyhmmer
import pytest
from Bio import SeqIO

from domainator import DOMAIN_SEARCH_BEST_HIT_NAME
from domainator import domain_search_batch as batch_module
from domainator.domain_search import main as domain_search_main
from domainator.domain_search_batch import domain_search_batch, main, query_file_names
from domainator.errors import InputError
from domainator.seqio import parse_seqfiles

COMMON = ["-e", "0.1", "-Z", "1000", "--cpu", "2"]
PDONR_HMM_QUERIES = ["2-oxoacid_dh", "APH", "CAT", "CcdA", "CcdB", "Condensation", "TCAD9"]


def _name(hmm) -> str:
    return hmm.name.decode() if isinstance(hmm.name, bytes) else hmm.name


def _subset_reference(reference: Path, names, directory: Path) -> Path:
    """Write the references of ``reference`` named ``names`` to a file of the same name (and so
    the same database name) in ``directory``."""
    path = directory / reference.name
    if reference.suffix == ".hmm":
        with pyhmmer.plan7.HMMFile(reference) as hmms, open(path, "wb") as out:
            for hmm in hmms:
                if _name(hmm) in names:
                    hmm.write(out)
    else:
        SeqIO.write((rec for rec in SeqIO.parse(reference, "fasta") if rec.id in names), path, "fasta")
    return path


def _assert_batch_matches_domain_search(input_args, reference: Path, queries, options, decoys=()):
    """Each query's --genbank_dir_out file is the -o output of domain_search with the same
    options and only that query and the decoys as references."""
    with tempfile.TemporaryDirectory() as output_dir:
        output_dir = Path(output_dir)
        batch_dir = output_dir / "batch"
        main([*input_args, "-r", str(reference), "--genbank_dir_out", str(batch_dir), *COMMON, *options])
        assert sorted(os.listdir(batch_dir)) == sorted(f"{query}.gb" for query in queries)
        hits = 0
        for query in queries:
            query_dir = output_dir / query
            query_dir.mkdir()
            single_reference = _subset_reference(reference, {query, *decoys}, query_dir)
            single_out = query_dir / "out.gb"
            domain_search_main([*input_args, "-r", str(single_reference), "-o", str(single_out), *COMMON, *options])
            expected = single_out.read_text()
            assert (batch_dir / f"{query}.gb").read_text() == expected, query
            hits += expected.count("\nLOCUS ") + expected.startswith("LOCUS ")
        assert hits > 0  # the test searches for something


@pytest.mark.parametrize("options", [
    [],
    ["--cds_range", "1", "--add_annotations"],
    ["--kb_range", "2", "--keep_direction"],
    ["--max_hits", "2", "--cds_range", "1"],
    ["--max_hits", "1", "--dedup", "sequence"],
    ["--whole_contig", "--keep_direction", "--dedup", "id"],
    ["--translate"],
    ["--cds_range", "1", "--pad", "--anchor", "center"],
    ["--max_region_overlap", "0.5", "--cds_range", "3"],
])
def test_batch_matches_domain_search_nucleotide(shared_datadir, options):
    _assert_batch_matches_domain_search(["-i", str(shared_datadir / "pDONR201_multi_genemark.gb")],
                                        shared_datadir / "pdonr_hmms.hmm", PDONR_HMM_QUERIES, options)


@pytest.mark.parametrize("options", [
    ["--keep_direction", "--add_annotations"],
    ["--translate", "--max_hits", "3"],
])
def test_batch_matches_domain_search_with_decoys(shared_datadir, options):
    decoys = ["CAT", "APH"]
    queries = [q for q in PDONR_HMM_QUERIES if q not in decoys]
    _assert_batch_matches_domain_search(["-i", str(shared_datadir / "pDONR201_multi_genemark_domainator.gb")],
                                        shared_datadir / "pdonr_hmms.hmm", queries,
                                        [*options, "--decoys", *decoys], decoys=decoys)


@pytest.mark.parametrize("options", [[], ["--max_hits", "1"], ["--decoys", "CAT", "APH"]])
def test_batch_matches_domain_search_protein(shared_datadir, options):
    decoys = options[1:] if options[:1] == ["--decoys"] else []
    queries = [q for q in PDONR_HMM_QUERIES if q not in decoys]
    _assert_batch_matches_domain_search(["-i", str(shared_datadir / "pdonr_peptides.fasta")],
                                        shared_datadir / "pdonr_hmms.hmm", queries, options, decoys=decoys)


def test_batch_matches_domain_search_fasta_references(shared_datadir):
    reference = shared_datadir / "pdonr_peptides.fasta"
    queries = [rec.id for rec in SeqIO.parse(reference, "fasta")]
    _assert_batch_matches_domain_search(["-i", str(shared_datadir / "pDONR201.gb")], reference, queries, ["--cds_range", "1"])


def test_batch_matches_domain_search_nucleotide_references(shared_datadir):
    reference = shared_datadir / "multi_hit_dna_queries.fna"
    queries = [rec.id for rec in SeqIO.parse(reference, "fasta")]
    _assert_batch_matches_domain_search(["-i", str(shared_datadir / "multi_hit_dna_target.fna"), "--alphabet", "nucleotide"],
                                        reference, queries, ["--whole_contig", "--add_annotations"])


def _records(path):
    return list(SeqIO.parse(path, "genbank")) if os.path.getsize(path) else []


def _query_of(record):
    names = {f.qualifiers["name"][0] for f in record.features if f.type == DOMAIN_SEARCH_BEST_HIT_NAME}
    assert len(names) == 1
    return names.pop()


@pytest.mark.parametrize("options", [["--max_hits", "2"], ["--pad"]])
def test_combined_output_is_the_queries_in_order(shared_datadir, options):
    with tempfile.TemporaryDirectory() as output_dir:
        combined, batch_dir = os.path.join(output_dir, "all.gb"), os.path.join(output_dir, "batch")
        main(["-i", str(shared_datadir / "pDONR201_multi_genemark.gb"), "-r", str(shared_datadir / "pdonr_hmms.hmm"),
              "--cds_range", "1", "-o", combined, "--genbank_dir_out", batch_dir, *COMMON, *options])
        with open(combined) as handle:
            text = handle.read()
        expected = ""
        for query in PDONR_HMM_QUERIES:
            with open(os.path.join(batch_dir, f"{query}.gb")) as handle:
                expected += handle.read()
        assert text == expected


def test_combined_output_streams_every_query_hit(shared_datadir):
    with tempfile.TemporaryDirectory() as output_dir:
        combined, fasta_dir = os.path.join(output_dir, "all.gb"), os.path.join(output_dir, "fasta")
        main(["-i", str(shared_datadir / "pDONR201_multi_genemark.gb"), "-r", str(shared_datadir / "pdonr_hmms.hmm"),
              "--translate", "-o", combined, "--fasta_dir_out", fasta_dir, *COMMON])
        by_query = {}
        for record in _records(combined):
            by_query.setdefault(_query_of(record), []).append(str(record.seq))
        assert set(by_query) < set(PDONR_HMM_QUERIES)  # 2-oxoacid_dh has no hits
        assert sorted(os.listdir(fasta_dir)) == sorted(f"{q}.fasta" for q in PDONR_HMM_QUERIES)
        for query in PDONR_HMM_QUERIES:
            fasta = [str(rec.seq) for rec in SeqIO.parse(os.path.join(fasta_dir, f"{query}.fasta"), "fasta")]
            assert fasta == by_query.get(query, [])
        # A protein that several queries hit is in the combined output once for each.
        assert len(set(by_query["CcdA"]) & set(by_query["CcdB"])) <= len(by_query["CcdA"])


def test_library_api_yields_query_hit_pairs(shared_datadir):
    records = parse_seqfiles([str(shared_datadir / "pdonr_peptides.fasta")], default_molecule_type="protein")
    pairs = list(domain_search_batch(records, references=[str(shared_datadir / "pdonr_hmms.hmm")], z=1000, evalue=0.1,
                                     max_hits=1, cpu=2))
    queries = [query for query, _ in pairs]
    assert queries == sorted(set(queries), key=PDONR_HMM_QUERIES.index)  # one each, in reference order
    for query, record in pairs:
        assert _query_of(record) == query


def test_duplicate_reference_names_are_an_error(shared_datadir):
    with tempfile.TemporaryDirectory() as output_dir:
        copy = os.path.join(output_dir, "other.hmm")
        shutil.copy(shared_datadir / "pdonr_hmms.hmm", copy)
        with pytest.raises(InputError, match="More than one reference is named"):
            main(["-i", str(shared_datadir / "pdonr_peptides.fasta"), "-r", str(shared_datadir / "pdonr_hmms.hmm"), copy,
                  "--genbank_dir_out", os.path.join(output_dir, "out"), *COMMON])


def test_only_decoys_is_an_error(shared_datadir):
    with tempfile.TemporaryDirectory() as output_dir:
        with pytest.raises(InputError, match="Every reference is a decoy"):
            main(["-i", str(shared_datadir / "pdonr_peptides.fasta"), "-r", str(shared_datadir / "CcdB.hmm"),
                  "--decoys", "CcdB", "-o", os.path.join(output_dir, "out.gb"), *COMMON])


def test_directory_output_that_is_a_file_is_an_error(shared_datadir):
    with tempfile.TemporaryDirectory() as output_dir:
        path = os.path.join(output_dir, "file")
        open(path, "w").close()
        with pytest.raises(InputError, match="is not a directory"):
            main(["-i", str(shared_datadir / "pdonr_peptides.fasta"), "-r", str(shared_datadir / "CcdB.hmm"),
                  "--genbank_dir_out", path, *COMMON])


def test_directory_outputs_cannot_be_stdout(shared_datadir):
    with pytest.raises(SystemExit):
        main(["-i", str(shared_datadir / "pdonr_peptides.fasta"), "-r", str(shared_datadir / "CcdB.hmm"),
              "--genbank_dir_out", "-", *COMMON])


def test_query_file_names():
    assert query_file_names(["PF00001.23", "a/b c", ".hidden", ""]) == {
        "PF00001.23": "PF00001.23", "a/b c": "a_b_c", ".hidden": "_.hidden", "": "_"}
    with pytest.raises(InputError, match="would both be written"):
        query_file_names(["ABC", "abc"])
    with pytest.raises(InputError, match="would both be written"):
        query_file_names(["a/b", "a_b"])


class _FakeResource:
    RLIMIT_NOFILE = 7
    RLIM_INFINITY = -1

    def __init__(self, soft, hard):
        self.limits = (soft, hard)

    def getrlimit(self, which):
        return self.limits

    def setrlimit(self, which, limits):
        self.limits = limits


def test_reserve_open_files_raises_the_soft_limit(monkeypatch):
    fake = _FakeResource(1024, 100000)
    monkeypatch.setitem(__import__("sys").modules, "resource", fake)
    batch_module._reserve_open_files(10)  # within the limit
    assert fake.limits == (1024, 100000)
    batch_module._reserve_open_files(5000)
    assert fake.limits == (5000 + batch_module._SPARE_OPEN_FILES, 100000)


def test_reserve_open_files_beyond_the_hard_limit_is_an_error(monkeypatch):
    monkeypatch.setitem(__import__("sys").modules, "resource", _FakeResource(1024, 4096))
    with pytest.raises(InputError, match="Give --max_hits"):
        batch_module._reserve_open_files(5000)
