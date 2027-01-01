"""The viewer's readers of tree, alignment and annotation-table files, run in Node.

Where build_tree reads the same file, the viewer must make the same bundle of it. XML trees need a
browser's parser, so they are in test_viewer_open_files_browser.py.
"""

import json
import shutil
import subprocess

import pytest
from Bio import Phylo

from domainator.build_tree import _tree_from_newick, read_msa, tree_view
from domainator.seqio import parse_seqfiles
from domainator.viewer_bundle import metadata_payload, read_node_metadata
from domainator.viewer_html import _script

pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")

_SCRIPTS = ("common/open_files.js", "common/table_files.js", "views/tree/tree_files.js", "views/tree/msa_files.js")

_RUN = """
const input = JSON.parse(require('fs').readFileSync(0, 'utf8'));
let result;
try {
    result = input.ids ? matchNodeNames(input.entries, input.ids) : parseDataText(input.text, input.name);
    if (input.column !== undefined) { result = typedColumn(result.table.rows.map(row => row[input.column])); }
} catch (error) {
    result = {error: error.message};
}
process.stdout.write(JSON.stringify(result));
"""


def _node(tmp_path, data):
    script = tmp_path / "run.js"
    script.write_text("".join(_script(name) for name in _SCRIPTS) + _RUN)
    result = subprocess.run(["node", str(script)], input=json.dumps(data), capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


def _parse(tmp_path, text, name="file.txt", **options):
    return _node(tmp_path, {"text": text, "name": name, **options})


def _assert_same_tree(parsed, newick_path):
    expected = _tree_from_newick(newick_path)
    assert parsed["tree"]["view"] == tree_view(expected)
    assert parsed["tree"]["leafNames"] == expected.leaf_names()


@pytest.mark.parametrize("fixture", ["tree_support.newick", "FeSOD_score_dist.newick"])
def test_newick_reads_as_build_tree_reads_it(tmp_path, shared_datadir, fixture):
    path = shared_datadir / fixture
    _assert_same_tree(_parse(tmp_path, path.read_text(), fixture), path)


@pytest.mark.parametrize("newick", [
    "((A,B),C);", "((A:1,B),C:2)root;", "('it''s':1,'a (b); c':2e-3)0.5:3;", "(A:1,B:-0.1)\n;", "(A:0);", "(A:1,(B:1,C:1)95/99:1)",
])
def test_newick_details_match_build_tree(tmp_path, newick):
    path = tmp_path / "t.nwk"
    path.write_text(newick)
    _assert_same_tree(_parse(tmp_path, newick, "t.nwk"), path)


def test_newick_handles_a_very_deep_tree(tmp_path):
    depth = 20000
    text = "(" * depth + "L0" + "".join(f",L{i}:1)" for i in range(1, depth + 1)) + ";"
    assert len(_parse(tmp_path, text)["tree"]["leafNames"]) == depth + 1


@pytest.mark.parametrize("newick, support, columns", [
    ("((A:1[&&NHX:S=human:T=9606],B:1[&&NHX:S=mouse])n1:1[&&NHX:B=88:D=Y],C:1);", 88,
     {"species": ["human", "mouse", None], "taxonomy_id": [9606, None, None]}),
    ('((A[&rate=0.5,range={1,2}]:1,B[&rate=2]:1)[&posterior=0.98,!color="#ff0000"]:[&x=1]1,C:1);', 0.98,
     {"rate": [0.5, 2, None], "range": ["{1,2}", None, None]}),
    ("((A:1,B:1):1[75],C:1);", 75, {}),
])
def test_newick_comments_give_support_and_leaf_metadata(tmp_path, newick, support, columns):
    tree = _parse(tmp_path, newick)["tree"]
    assert tree["view"]["support"][1] == support and tree["view"]["length"][1] == 1
    metadata = tree["metadata"]
    assert {column["name"]: [row[i] for row in metadata["rows"]] for i, column in enumerate(metadata["columns"])} == columns


@pytest.mark.parametrize("text, message", [
    ("((A,B),C;", "parentheses"), ("(A,B));", "parentheses"), ("(A,A);", "repeated: A"), ("(A,);", "needs a name"),
    ("(A:x,B:1);", "not a number"), ("(A B)(C);", 'has a "("'), ("('A,B);", "never closed"),
])
def test_a_bad_newick_tree_says_what_is_wrong(tmp_path, text, message):
    assert message in _parse(tmp_path, text)["error"]


def test_nexus_trees_read_as_newick_ones(tmp_path, shared_datadir):
    path = shared_datadir / "tree_support.newick"
    nexus = tmp_path / "t.nex"
    Phylo.convert(path, "newick", nexus, "nexus")
    assert _parse(tmp_path, nexus.read_text(), "t.nex")["tree"]["leafNames"] == _tree_from_newick(path).leaf_names()

    text = """#NEXUS
    [a comment; with a semicolon]
    Begin taxa; Dimensions ntax=3; Taxlabels A 'B; b' C; End;
    Begin trees;
        Translate 1 A, 2 'B; b', [x] 3 C;
        tree 'one = 1' [&lnP=-3.5] = [&R] ((1:1,2:2)90:3,3:4);
        tree two = ((1,3),2);
    End;
    """
    tree = _parse(tmp_path, text)["tree"]
    assert tree["leafNames"] == ["A", "B; b", "C"]
    assert tree["view"]["length"] == [0, 3, 1, 2, 4] and tree["view"]["support"][1] == 90
    assert "more than one tree" in tree["notes"][0]


@pytest.mark.parametrize("text", [
    "#NEXUS\nbegin data;\ndimensions ntax=3 nchar=8;\nformat datatype=dna gap=- missing=?;\nmatrix\nA ACGT\n ACGT\n'b b' AC-TAC{AG}T\nC ACGTACG?\n;\nend;",
    "#NEXUS\nbegin characters;\ndimensions nchar=8;\nformat datatype=dna interleave=yes gap=~ matchchar=.;\n"
    "matrix\nA ACGT\n'b b' ..~.\nC ....\n\nA ACGT\n'b b' ..?.\nC ...?\n;\nend;",
])
def test_nexus_matrices(tmp_path, text):
    alignment = _parse(tmp_path, text, "x.nex")["alignment"]
    assert alignment["entries"] == [["A"], ["b b"], ["C"]]
    assert alignment["sequences"] == ["ACGTACGT", "AC-TAC?T", "ACGTACG?"]
    assert alignment["alphabet"] == "nucleotide"


@pytest.mark.parametrize("fixture", ["FeSOD_20.aln", "FeSOD_20.sto", "FeSOD_20_clustallike.txt"])
def test_alignment_formats_read_as_the_fasta_does(tmp_path, shared_datadir, fixture):
    fasta = shared_datadir / "FeSOD_20.afa"
    expected = read_msa(fasta, [record.id for record in parse_seqfiles([fasta], filetype_override="fasta")])
    for path in (fasta, shared_datadir / "msa_formats" / fixture):
        alignment = _parse(tmp_path, path.read_text(), path.name)["alignment"]
        assert {key: alignment[key] for key in ("alphabet", "length", "sequences")} == expected
        assert [names[-1] for names in alignment["entries"]] == [record.id for record in parse_seqfiles([fasta], filetype_override="fasta")]


def test_phylip_layouts(tmp_path, shared_datadir):
    formats = shared_datadir / "msa_formats"
    read = {name: _parse(tmp_path, (formats / name).read_text())["alignment"] for name in
            ("phylip_interleaved.txt", "phylip_sequential.txt", "phylip_wide_names.txt", "FeSOD_20.phy", "FeSOD_20.phys")}
    assert read["phylip_interleaved.txt"] == read["phylip_sequential.txt"]
    assert read["phylip_sequential.txt"]["entries"] == [["Turkey"], ["Salmo gair"], ["H. Sapiens"], ["Chimp"], ["Gorilla"]]
    assert read["phylip_wide_names.txt"]["entries"][0] == ["alpha_long_name"]
    fasta = _parse(tmp_path, (shared_datadir / "FeSOD_20.afa").read_text())["alignment"]
    assert read["FeSOD_20.phy"]["sequences"] == read["FeSOD_20.phys"]["sequences"] == fasta["sequences"]


def test_other_alignment_details(tmp_path, shared_datadir):
    formats = shared_datadir / "msa_formats"
    counts = _parse(tmp_path, (formats / "clustal_residue_counts.txt").read_text())["alignment"]
    assert counts["sequences"] == ["MKV-LLAGWWHK", "MKVALL-GWWHK", "MRV-LLAGWFHK"]
    a2m = _parse(tmp_path, (formats / "FeSOD_20.a2m").read_text())["alignment"]
    assert len(a2m["sequences"]) == 20 and not any(letter.islower() for sequence in a2m["sequences"] for letter in sequence)
    assert "insertions" in a2m["notes"][0]
    assert "not all the same length" in _parse(tmp_path, ">a\nACG\n>b\nAC\n")["error"]
    assert "3 sequences of length 4" in _parse(tmp_path, "3 4\na ACGT\nb ACGT\n")["error"]


@pytest.mark.parametrize("fixture", ["tree_support_metadata.tsv", "FeSOD_metadata.tsv"])
def test_table_columns_have_the_types_the_build_tools_give_them(tmp_path, shared_datadir, fixture):
    path = shared_datadir / fixture
    table = _parse(tmp_path, path.read_text(), fixture)["table"]
    expected = metadata_payload(read_node_metadata([path], [row[0] for row in table["rows"]]))
    assert table["header"][1:] == [column["name"] for column in expected["columns"]]
    for i, column in enumerate(expected["columns"]):
        assert _parse(tmp_path, path.read_text(), fixture, column=i + 1) == {
            "type": column["type"], "values": [row[i] for row in expected["rows"]]}


def test_table_quoting_delimiters_and_types(tmp_path):
    table = _parse(tmp_path, '\ufeffname,note,n\r\nA,"x, ""y""\nz",1\r\n\r\nB,,2.5\r\n', "t.csv")["table"]
    assert table == {"header": ["name", "note", "n"], "rows": [["A", 'x, "y"\nz', "1"], ["B", "", "2.5"]]}
    assert _parse(tmp_path, "name;a\nA;1,5\n")["table"]["rows"] == [["A", "1,5"]]
    assert _parse(tmp_path, '"group"\t"size"\n"A"\t"x"\t3\n')["table"] == {"header": ["", "group", "size"], "rows": [["A", "x", "3"]]}
    assert _parse(tmp_path, "n\tv\nA\t12345678901234567890\n", column=1) == {"type": "str", "values": ["12345678901234567890"]}
    assert _parse(tmp_path, "n\tv\nA\t1e3\nB\tNA\n", column=1) == {"type": "int", "values": [1000, None]}
    assert "the header has 2" in _parse(tmp_path, "n\tv\nA\t1\t2\nB\t1\n")["error"]


@pytest.mark.parametrize("text, message", [("  \n", "empty"), ("just some words\n", "not a kind of file")])
def test_an_unknown_file_is_refused(tmp_path, text, message):
    assert message in _parse(tmp_path, text)["error"]


def test_name_matching(tmp_path):
    def match(entries, ids):
        return _node(tmp_path, {"entries": entries, "ids": ids})

    assert match([["b x", "b"], ["a"], ["z"]], ["a", "b"]) == {"nodes": [1, 0, -1], "loose": 0, "repeated": []}
    assert match([["sp|P1|X"], ["a"]], ["a", "sp_P1_X"]) == {"nodes": [1, 0], "loose": 1, "repeated": []}
    # Two names that could each be the node, or one that could be either of two, match nothing.
    assert match([["a.1"], ["a-1"]], ["a_1", "q"])["nodes"] == [-1, -1]
    assert match([["a.1"]], ["a_1", "a-1"])["nodes"] == [-1]
    assert match([["a"], ["a"]], ["a"]) == {"nodes": [0, -1], "loose": 0, "repeated": [1]}
