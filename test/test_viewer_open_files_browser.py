"""Browser-driven tests of opening trees, alignments and annotation tables in the Domainator Viewer.

They skip when Playwright or Chromium is not installed, like test_viewer_tree_browser.py. The
readers themselves are tested in test_viewer_open_files_js.py.
"""

import base64
import gzip
import json

import pytest
from Bio import Phylo

from domainator import viewer
from domainator.build_tree import _tree_from_newick, read_msa, tree_view
from domainator.viewer import _read_bundle

sync_api = pytest.importorskip("playwright.sync_api")


@pytest.fixture
def page(tmp_path):
    html = tmp_path / "viewer.html"
    viewer.main(["--html_out", str(html)])
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error as exc:
            pytest.skip(f"Chromium not available for Playwright; run 'playwright install chromium'. ({exc})")
        page = browser.new_page(viewport={"width": 1400, "height": 1100}, accept_downloads=True)
        page.set_default_timeout(10000)
        page.pageerrors = []
        page.on("pageerror", lambda exc: page.pageerrors.append(str(exc)))
        page.goto(html.as_uri())
        try:
            yield page
            assert page.pageerrors == []
        finally:
            browser.close()


def _open(page, *paths):
    """Opens the files together and returns the status line they end with."""
    page.evaluate("setStatus('')")
    with page.expect_file_chooser() as chooser:
        page.click("#bundle-file")
    chooser.value.set_files([str(path) for path in paths])
    page.wait_for_function("() => !/^(Reading|$)/.test(document.getElementById('bundle-status').textContent)")
    return page.text_content("#bundle-status")


def _column(page, name):
    return page.evaluate("name => Object.fromEntries(state.bundle.nodes.map((id, i) => [id, metadataValue(i, name)]))", name)


def _write(path, text):
    path.write_text(text)
    return path


def test_a_tree_its_alignment_and_a_table_open_together(page, shared_datadir, tmp_path):
    newick = shared_datadir / "FeSOD_score_dist.newick"
    status = _open(page, shared_datadir / "FeSOD_metadata.tsv", shared_datadir / "msa_formats" / "FeSOD_20.sto", newick)
    assert status.startswith("Loaded FeSOD_score_dist with 20 nodes.")
    assert "Aligned 20 of 20 leaves" in status and "Annotated 20 of 20 leaves" in status
    assert page.is_visible("#tree-canvas") and page.is_visible("#msa-canvas") and page.is_visible("#export-fasta")

    # What a session saves is the bundle build_tree would have written.
    with page.expect_download() as download:
        page.click("#save-session")
    session = tmp_path / "session.dvb"
    download.value.save_as(session)
    _, bundle = _read_bundle(session)
    tree = _tree_from_newick(newick)
    assert bundle["nodes"] == tree.leaf_names()
    assert bundle["views"]["tree"] == tree_view(tree, read_msa(shared_datadir / "FeSOD_20.afa", tree.leaf_names()))
    assert [column["name"] for column in bundle["metadata"]["columns"]][:2] == ["Type", "Accession"]

    status = _open(page, session)
    assert "20 nodes" in status and "skipped" not in status
    assert page.is_visible("#msa-canvas")


def test_files_are_added_one_at_a_time(page, shared_datadir, tmp_path):
    alignment = _write(tmp_path / "a.fasta", ">A\nAC-T\n>B\nACGT\n>other\nACGT\n")
    assert "open its tree first" in _open(page, alignment)
    assert "open a tree or a bundle first" in _open(page, shared_datadir / "tree_support_metadata.tsv")

    assert _open(page, shared_datadir / "tree_support.newick").startswith("Loaded tree_support with 7 nodes.")
    assert not page.is_visible("#msa-canvas") and not page.is_visible("#export-fasta")
    page.select_option("#tree-shape", "circular")
    status = _open(page, alignment)
    assert "Aligned 2 of 7 leaves" in status and "Leaves with no sequence: 5, for example C." in status
    assert "Left out 1 sequence(s)" in status and "rectangular tree layout" in status
    page.select_option("#tree-shape", "rectangular")
    assert page.is_visible("#msa-canvas")
    assert "2 column(s) added." in _open(page, shared_datadir / "tree_support_metadata.tsv")
    assert _column(page, "size")["A"] == 3
    page.select_option("#color-by", "group")

    # The alignment survives rerooting and is in the session.
    page.click("#tree-root-midpoint")
    assert page.evaluate("state.bundle.views.tree.msa.sequences.filter(Boolean)") == ["AC-T", "ACGT"]


def test_a_table_updates_columns_only_after_asking(page, shared_datadir, tmp_path):
    _open(page, shared_datadir / "tree_support.newick", shared_datadir / "tree_support_metadata.tsv")
    table = _write(tmp_path / "new.csv", "name,size,color\nA,big,red\nB,5,\nnobody,1,blue\n")
    messages = []
    page.once("dialog", lambda dialog: (messages.append(dialog.message), dialog.dismiss()))
    assert "canceled" in _open(page, table)
    assert '"size"' in messages[0]
    assert _column(page, "size")["A"] == 3 and page.evaluate("state.metadataColumns.length") == 2

    page.once("dialog", lambda dialog: dialog.accept())
    status = _open(page, table)
    assert "Annotated 2 of 7 leaves" in status and "1 column(s) added, 1 updated" in status and "1 row(s) for other names" in status
    # Leaves the table does not list keep their values, as text now that the column has some.
    size = _column(page, "size")
    assert (size["A"], size["B"], size["C"]) == ("big", "5", "2")
    assert page.evaluate("metadataColumn('size').type") == "str"
    # Saying the same again changes nothing, so it does not ask.
    assert "2 updated" in _open(page, table)


def test_tables_without_a_header_or_with_names_in_another_column(page, shared_datadir, tmp_path):
    _open(page, shared_datadir / "tree_support.newick")
    _open(page, _write(tmp_path / "plain.tsv", "A\tx\nB\ty\n"))
    assert _column(page, "column_2")["A"] == "x" and _column(page, "column_2")["B"] == "y"
    status = _open(page, _write(tmp_path / "second.tsv", "id\tleaf\tv\n1\tA\t7\n2\tB\t8\n"))
    assert 'Names are from its column "leaf"' in status
    assert _column(page, "v")["B"] == 8 and _column(page, "id")["A"] == 1


@pytest.mark.parametrize("file_format", ["phyloxml", "nexml", "nexus"])
def test_other_tree_formats(page, shared_datadir, tmp_path, file_format):
    newick = shared_datadir / "tree_support.newick"
    path = tmp_path / f"tree.{file_format}"
    Phylo.convert(newick, "newick", path, file_format)
    status = _open(page, path)
    assert "7 nodes" in status
    expected = tree_view(_tree_from_newick(newick))
    view = page.evaluate("state.bundle.views.tree")
    assert page.evaluate("state.bundle.nodes") == list("ABCDEFG")
    assert view["parent"] == expected["parent"] and view["leaf_nodes"] == expected["leaf_nodes"]
    assert view["length"] == pytest.approx(expected["length"])
    if file_format == "phyloxml":
        assert view["support"] == expected["support"] and view["label"] == expected["label"]


def test_phyloxml_annotations_become_metadata(page, tmp_path):
    path = _write(tmp_path / "t.xml", """<?xml version="1.0"?>
<phyloxml xmlns="http://www.phyloxml.org"><phylogeny rooted="true"><clade>
  <clade branch_length="0.1"><name>x</name><taxonomy><id>9606</id><scientific_name>Homo sapiens</scientific_name></taxonomy>
    <property ref="t:depth" datatype="xsd:int" applies_to="node">12</property></clade>
  <clade><branch_length>0.2</branch_length><taxonomy><scientific_name>Mus musculus</scientific_name></taxonomy></clade>
</clade></phylogeny></phyloxml>""")
    _open(page, path)
    assert page.evaluate("state.bundle.nodes") == ["x", "Mus musculus"]
    assert _column(page, "scientific_name")["x"] == "Homo sapiens" and _column(page, "t:depth")["x"] == 12
    assert "neither phyloXML nor NeXML" in _open(page, _write(tmp_path / "other.xml", "<a/>"))
    assert "not well-formed" in _open(page, _write(tmp_path / "bad.xml", "<phyloxml><a></phyloxml>"))


def test_a_file_that_cannot_be_read_changes_nothing(page, shared_datadir, tmp_path):
    newick = shared_datadir / "tree_support.newick"
    _open(page, newick)
    matrix = tmp_path / "m.hdf5"
    matrix.write_bytes(b"\x89HDF\r\n\x1a\n")
    for bad, message in ((_write(tmp_path / "bad.nwk", "((A,B);"), "bad.nwk: the Newick tree's parentheses"), (matrix, "hdf5")):
        status = _open(page, shared_datadir / "FeSOD_score_dist.newick", bad)
        assert status.startswith("Could not open") and message in status
        assert page.evaluate("state.bundle.name") == "tree_support"
    assert "x.json: Unsupported bundle format: other" in _open(page, _write(tmp_path / "x.json", '{"format": "other"}'))
    assert "one tree or bundle at a time" in _open(page, newick, shared_datadir / "FeSOD_score_dist.newick")


def test_dropped_and_gzipped_files_open(page, shared_datadir):
    data = base64.b64encode(gzip.compress((shared_datadir / "tree_support.newick").read_bytes())).decode()
    page.evaluate("""data => {
        const transfer = new DataTransfer();
        transfer.items.add(new File([base64ToBytes(data)], 'dropped.nwk.gz'));
        for (const type of ['dragover', 'drop']) {
            document.body.dispatchEvent(new DragEvent(type, {dataTransfer: transfer, bubbles: true, cancelable: true}));
        }
    }""", data)
    page.wait_for_function("() => document.getElementById('bundle-status').textContent.startsWith('Loaded dropped with 7 nodes')")
    assert not page.evaluate("document.body.classList.contains('dropping-files')")


def test_a_table_annotates_a_network(page, shared_datadir, tmp_path):
    from domainator import build_ssn
    bundle = tmp_path / "net.dvb"
    matrix = _write(tmp_path / "m.tsv", "\ta\tb\tc\na\t9\t5\t1\nb\t5\t9\t0\nc\t1\t0\t9\n")
    build_ssn.main(["-i", str(matrix), "--dvb_out", str(bundle)])
    assert "3 nodes" in _open(page, bundle)
    assert "Annotated 2 of 3 nodes" in _open(page, _write(tmp_path / "t.tsv", "id\tfamily\na\tx\nb\ty\n"))
    assert _column(page, "family") == {"a": "x", "b": "y", "c": None}
    page.select_option("#color-by", "family")
    assert "shown beside a tree" in _open(page, _write(tmp_path / "a.fa", ">a\nAC\n>b\nAC\n"))


def test_a_table_annotates_a_projection(page, shared_datadir, tmp_path):
    from domainator import build_projection
    bundle = tmp_path / "projection.dvb"
    build_projection.main(["-i", str(shared_datadir / "scorefull.tsv"), "--dvb_out", str(bundle),
                           "--metadata", str(shared_datadir / "metadata_FeSOD_20.tsv")])
    _open(page, bundle)
    assert page.evaluate("document.body.dataset.activeView") == "projection"
    before = page.evaluate("state.metadataColumns.map(column => column.name)")
    group = _column(page, "group")
    first, second = page.evaluate("state.bundle.nodes.slice(0, 2)")
    status = _open(page, _write(tmp_path / "t.tsv", f"id\tfamily\n{first}\tx\n{second}\ty\n"))
    assert "Annotated 2 of" in status and "1 column(s) added" in status
    # The new column joins the ones already there.
    assert page.evaluate("state.metadataColumns.map(column => column.name)") == [*before, "family"]
    assert _column(page, "group") == group
    assert _column(page, "family")[first] == "x"
    page.select_option("#color-by", "family")
    assert page.evaluate("state.nodeColorCache[0] !== state.nodeColorCache[1]")
