"""Browser-driven tests of the Domainator Viewer's tree view (build_tree --html_out).

Like test_ssn_viewer_browser.py, these load the self-contained page in headless Chromium via
Playwright and skip when it is not installed (pip install -e ".[test,browser]" and playwright
install chromium).
"""

import gzip
import json
import shutil

import numpy as np
import pandas as pd
import pytest

from domainator import build_ssn, build_tree
from domainator.colors import get_palette
from domainator.data_matrix import DataMatrix
from domainator.seqio import parse_seqfiles
from domainator.viewer import _read_bundle

sync_api = pytest.importorskip("playwright.sync_api")


def _loaded_page(html_path, viewport=None):
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error as exc:
            pytest.skip(f"Chromium not available for Playwright; run 'playwright install chromium'. ({exc})")
        page = browser.new_page(viewport=viewport or {"width": 1400, "height": 1100}, accept_downloads=True)
        page.pageerrors = []
        page.requests = []
        page.on("pageerror", lambda exc: page.pageerrors.append(str(exc)))
        page.on("request", lambda request: page.requests.append(request.url) if not request.url.startswith(("file:", "data:", "blob:")) else None)
        page.goto(html_path.as_uri())
        page.wait_for_function("() => document.getElementById('bundle-status').textContent.startsWith('Loaded')")
        try:
            yield page
        finally:
            browser.close()


@pytest.fixture(scope="module")
def small_html(tmp_path_factory, shared_datadir_module):
    out = tmp_path_factory.mktemp("tree_small") / "small.html"
    build_tree.main(["--newick", str(shared_datadir_module / "tree_support.newick"), "--html_out", str(out),
                     "--metadata", str(shared_datadir_module / "tree_support_metadata.tsv"), "--color_by", "group"])
    return out


@pytest.fixture(scope="module")
def msa_html(tmp_path_factory, shared_datadir_module):
    out = tmp_path_factory.mktemp("tree_msa") / "fesod.html"
    build_tree.main(["-i", str(shared_datadir_module / "FeSOD_score_dist.tsv"), "--html_out", str(out),
                     "--metadata", str(shared_datadir_module / "FeSOD_metadata.tsv"), "--msa", str(shared_datadir_module / "FeSOD_20.afa"),
                     "--quiet"])
    return out


@pytest.fixture(scope="module")
def shared_datadir_module(tmp_path_factory, request):
    """test/data, copied once for the module's page builders."""
    source = request.path.parent / "data"
    target = tmp_path_factory.mktemp("data")
    for name in ("tree_support.newick", "tree_support_metadata.tsv", "FeSOD_score_dist.tsv", "FeSOD_metadata.tsv", "FeSOD_20.afa"):
        shutil.copy(source / name, target / name)
    return target


@pytest.fixture
def page(small_html):
    yield from _loaded_page(small_html)


@pytest.fixture
def msa_page(msa_html):
    yield from _loaded_page(msa_html)


def _leaf_point(page, name):
    """Where leaf `name`'s tip is on the screen, in client coordinates."""
    page.locator("#tree-canvas").scroll_into_view_if_needed()
    return page.evaluate("""name => {
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const g = treeGeometry(rect.width, rect.height);
        const node = state.tree.view.leaf_nodes[state.bundle.nodes.indexOf(name)];
        return {x: rect.left + g.xPx(node), y: rect.top + g.yPx(state.tree.layout.nodeRow[node])};
    }""", name)


def _node_point(page, node):
    page.locator("#tree-canvas").scroll_into_view_if_needed()
    return page.evaluate("""node => {
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const g = treeGeometry(rect.width, rect.height);
        return {x: rect.left + g.xPx(node), y: rect.top + g.yPx(state.tree.layout.nodeRow[node])};
    }""", node)


def _selected(page):
    return sorted(page.evaluate("Array.from(state.selectedNodeIndices).map(i => state.bundle.nodes[i])"))


def _select_names(page, names):
    page.evaluate("""names => {
        state.selectedNodeIndices = new Set(names.map(name => state.bundle.nodes.indexOf(name)));
        updateMetadataTable();
    }""", names)


def _leaf_order(page):
    return page.evaluate("state.tree.layout.rowNode.map(node => nodeId(state.tree.treeToBundle[node]))")


def _pixel(page, canvas_id, x, y):
    """The color of the canvas pixel at client point (x, y), as "#rrggbb"."""
    return page.evaluate("""([id, x, y]) => {
        const canvas = document.getElementById(id);
        const rect = canvas.getBoundingClientRect();
        const ratio = canvas.width / rect.width;
        const [r, g, b] = canvas.getContext('2d').getImageData(Math.round((x - rect.left) * ratio), Math.round((y - rect.top) * ratio), 1, 1).data;
        return '#' + [r, g, b].map(v => v.toString(16).padStart(2, '0')).join('').toUpperCase();
    }""", [canvas_id, x, y])


def test_tree_page_opens_the_tree_view(page):
    assert page.evaluate("document.body.dataset.activeView") == "tree"
    assert page.evaluate("state.tree.layout.rowNode.length") == 7
    assert page.is_visible("#tree-canvas")
    assert not page.is_visible("#cluster-view") and not page.is_visible("#split-chart")
    assert not page.is_visible("#msa-pane")
    assert page.locator("#metadata-table tbody tr").count() == 7
    assert page.pageerrors == [] and page.requests == []


def test_click_leaf_and_clade(page):
    point = _leaf_point(page, "C")
    page.mouse.click(point["x"] + 15, point["y"])
    assert _selected(page) == ["C"]
    assert page.locator("#metadata-table tbody tr").count() == 1
    clade = page.evaluate("state.tree.view.parent[state.tree.view.leaf_nodes[state.bundle.nodes.indexOf('C')]]")
    point = _node_point(page, clade)
    page.mouse.click(point["x"], point["y"])
    assert _selected(page) == ["C", "D"]
    page.mouse.click(point["x"], point["y"])
    assert _selected(page) == []
    assert page.pageerrors == []


def test_double_click_collapses_and_expand_all_restores(page):
    clade_x = page.evaluate("state.tree.view.label.indexOf('clade_x')")
    point = _node_point(page, clade_x)
    page.mouse.dblclick(point["x"], point["y"])
    assert page.evaluate("Array.from(state.tree.collapsed)") == [clade_x]
    assert page.evaluate("state.tree.layout.rowNode.length") == 4
    # The collapsed clade's row toggles all of its leaves.
    point = _node_point(page, clade_x)
    page.mouse.click(point["x"] + 30, point["y"])
    assert _selected(page) == ["C", "D", "E", "F"]
    page.click("#tree-expand-all")
    assert page.evaluate("state.tree.layout.rowNode.length") == 7


def test_shift_drag_selects_and_alt_deselects(page):
    a, b = _leaf_point(page, "A"), _leaf_point(page, "B")
    page.keyboard.down("Shift")
    page.mouse.move(a["x"] - 30, a["y"] - 6)
    page.mouse.down()
    page.mouse.move(b["x"] + 40, b["y"] + 6, steps=4)
    page.mouse.up()
    page.keyboard.up("Shift")
    assert _selected(page) == ["A", "B"]
    page.keyboard.down("Shift")
    page.keyboard.down("Alt")
    page.mouse.move(a["x"] - 30, a["y"] - 6)
    page.mouse.down()
    page.mouse.move(a["x"] + 40, a["y"] + 6, steps=4)
    page.mouse.up()
    page.keyboard.up("Alt")
    page.keyboard.up("Shift")
    assert _selected(page) == ["B"]


def test_leaves_take_the_color_by_palette(page, shared_datadir_module):
    palette = get_palette(pd.read_csv(shared_datadir_module / "tree_support_metadata.tsv", sep="\t", index_col=0)["group"])
    for leaf, group in (("A", "alpha"), ("G", "beta"), ("E", "gamma")):
        point = _leaf_point(page, leaf)
        assert _pixel(page, "tree-canvas", point["x"], point["y"]) == palette[group].upper()
    page.select_option("#color-by", "")
    point = _leaf_point(page, "A")
    assert _pixel(page, "tree-canvas", point["x"], point["y"]) != palette["alpha"].upper()


def test_ladderize_puts_smaller_clades_first(page):
    leaf_order = "state.tree.layout.rowNode.map(node => state.bundle.nodes[state.tree.treeToBundle[node]])"
    assert page.evaluate(leaf_order) == list("ABCDEFG")
    page.check("#tree-ladderize")
    assert page.evaluate(leaf_order) == ["G", "A", "B", "E", "F", "C", "D"]


def test_cut_fills_cluster_numbers_and_exports_them(page):
    assert page.input_value("#tree-cut") == "0"
    assert page.locator("#tree-show-cut-line").count() == 0
    assert page.evaluate("state.bundle.nodes.map((_, i) => treeClusterNumbers().numberFor(i))") == [1] * 7
    page.evaluate("document.getElementById('tree-cut').value = 250; document.getElementById('tree-cut').dispatchEvent(new Event('input'))")
    assert page.text_content("#tree-cut-label") == "0.25"
    page.click("#metadata-panel-add")
    page.click("#metadata-add-cluster-column")
    column = page.evaluate("state.metadataColumnIndexByName.get('tree_cluster')")
    numbers = page.evaluate(f"state.metadataByNodeIndex.map(row => row[{column}])")
    assert numbers == [1, 1, 2, 2, 3, 4, 5]
    with page.expect_download() as download:
        page.click("#export-selected")
    lines = open(download.value.path()).read().splitlines()
    assert lines[0].split("\t")[:2] == ["node_id", "tree_cluster"]
    assert [line.split("\t")[1] for line in lines[1:]] == ["1", "1", "2", "2", "3", "4", "5"]


def test_newick_export_matches_build_tree(page, shared_datadir_module, tmp_path):
    with page.expect_download() as download:
        page.click("#export-newick")
    assert download.value.suggested_filename == "small.nwk"
    expected = build_tree.get_newick(build_tree._tree_from_newick(shared_datadir_module / "tree_support.newick"))
    assert open(download.value.path()).read().strip() == expected
    for leaf in ("A", "C", "D", "G"):
        point = _leaf_point(page, leaf)
        page.mouse.click(point["x"] + 15, point["y"])
    with page.expect_download() as download:
        page.click("#export-newick")
    assert open(download.value.path()).read().strip() == "(A:0.4,(C:0.1,D:0.15)75:0.25,G:1);"


def test_view_exports(page):
    with page.expect_download() as download:
        page.click("#export-png")
    assert download.value.suggested_filename == "small_view.png"
    assert open(download.value.path(), "rb").read(8) == b"\x89PNG\r\n\x1a\n"
    with page.expect_download() as download:
        page.click("#export-svg")
    svg = open(download.value.path()).read()
    assert svg.startswith("<svg") and ">G</text>" in svg and "90</text>" in svg


def test_session_round_trip(page, small_html):
    clade_x = page.evaluate("state.tree.view.label.indexOf('clade_x')")
    point = _node_point(page, clade_x)
    page.mouse.dblclick(point["x"], point["y"])
    point = _leaf_point(page, "G")
    page.mouse.click(point["x"] + 15, point["y"])
    page.evaluate("document.getElementById('tree-cut').value = 500; document.getElementById('tree-cut').dispatchEvent(new Event('input'))")
    page.check("#tree-ladderize")
    with page.expect_download() as download:
        page.click("#save-session")
    assert download.value.suggested_filename == "small_session.dvb"
    session = download.value.path()
    bundle = json.loads(gzip.open(session).read())
    assert bundle["format"] == "domainator_viewer_bundle" and bundle["app_state"]["view"]["tree_collapsed"] == [clade_x]

    page.goto(small_html.as_uri())
    page.wait_for_function("() => document.getElementById('bundle-status').textContent.startsWith('Loaded')")
    page.set_input_files("#bundle-file", session)
    page.wait_for_function("() => state.tree && state.tree.collapsed.size === 1")
    assert _selected(page) == ["G"]
    assert page.input_value("#tree-cut") == "500"
    assert page.is_checked("#tree-ladderize")
    assert page.evaluate("state.tree.layout.rowNode.length") == 4
    assert "skipped" not in page.text_content("#bundle-status")
    assert page.pageerrors == []


def test_alignment_rows_line_up_with_the_tree(msa_page, shared_datadir_module):
    page = msa_page
    assert page.is_visible("#msa-pane") and page.is_visible("#export-fasta")
    sequences = {record.id: str(record.seq) for record in parse_seqfiles([shared_datadir_module / "FeSOD_20.afa"], filetype_override="fasta")}
    rows = page.evaluate("state.tree.layout.rowNode.map(node => [state.bundle.nodes[state.tree.treeToBundle[node]], msaRowSequence(node)])")
    assert [sequence for _, sequence in rows] == [sequences[name] for name, _ in rows]
    # The cell of a row's first residue has that residue's color, at the row's height in the tree.
    name = rows[3][0]
    column = next(i for i, letter in enumerate(sequences[name]) if letter != "-")
    color = page.evaluate("([letter, column]) => msaResidueColor(letter, column, 'protein')", [sequences[name][column], column])
    leaf = _leaf_point(page, name)
    cell = page.evaluate("""column => {
        const rect = document.getElementById('msa-canvas').getBoundingClientRect();
        return rect.left + (column + 0.5) * msaColumnWidth() - state.tree.msaScrollX;
    }""", column)
    assert _pixel(page, "msa-canvas", cell, leaf["y"]) == color.upper()
    assert page.pageerrors == []


def test_alignment_scrolls_and_zooms(msa_page):
    page = msa_page
    box = page.locator("#msa-canvas").bounding_box()
    page.mouse.move(box["x"] + 100, box["y"] + 200)
    page.keyboard.down("Shift")
    page.mouse.wheel(0, 300)
    page.keyboard.up("Shift")
    page.wait_for_timeout(50)
    assert page.evaluate("state.tree.msaScrollX") == 300
    page.keyboard.down("Control")
    page.mouse.wheel(0, -200)
    page.keyboard.up("Control")
    page.wait_for_timeout(50)
    assert float(page.input_value("#msa-column-width")) > 10


def test_fasta_export(msa_page, shared_datadir_module):
    page = msa_page
    sequences = {record.id: str(record.seq) for record in parse_seqfiles([shared_datadir_module / "FeSOD_20.afa"], filetype_override="fasta")}
    name = page.evaluate("state.bundle.nodes[0]")
    point = _leaf_point(page, name)
    page.mouse.click(point["x"] + 15, point["y"])
    with page.expect_download() as download:
        page.click("#export-fasta")
    assert download.value.suggested_filename == "fesod_selected.afa"
    exported = {record.id: str(record.seq) for record in parse_seqfiles([download.value.path()], filetype_override="fasta")}
    assert exported == {name: sequences[name]}
    page.select_option("#export-fasta-gaps", "ungapped")
    with page.expect_download() as download:
        page.click("#export-fasta")
    exported = {record.id: str(record.seq) for record in parse_seqfiles([download.value.path()], filetype_override="fasta")}
    assert exported == {name: sequences[name].replace("-", "")}


def test_ctrl_wheel_zooms_rows(msa_page):
    page = msa_page
    before = page.evaluate("state.tree.rowHeight")
    box = page.locator("#tree-canvas").bounding_box()
    page.mouse.move(box["x"] + 100, box["y"] + 100)
    page.keyboard.down("Control")
    page.mouse.wheel(0, -300)
    page.keyboard.up("Control")
    page.wait_for_timeout(50)
    assert page.evaluate("state.tree.rowHeight") > before


def test_one_page_opens_network_and_tree_bundles(tmp_path, shared_datadir_module):
    names = ["a", "b", "c"]
    matrix = DataMatrix(np.array([[0, 5, 1], [5, 0, 0], [1, 0, 0]], dtype=float), names, names, data_type="score")
    matrix_path = tmp_path / "m.hdf5"
    DataMatrix.write_hdf(matrix.data, matrix_path, names, names, data_type="score")
    network = tmp_path / "net.dvb"
    html = tmp_path / "net.html"
    build_ssn.main(["-i", str(matrix_path), "--dvb_out", str(network), "--html_out", str(html)])
    dvb = tmp_path / "small.dvb"
    build_tree.main(["--newick", str(shared_datadir_module / "tree_support.newick"), "--dvb_out", str(dvb)])
    for page in _loaded_page(html):
        assert page.evaluate("document.body.dataset.activeView") == "ssn"
        page.set_input_files("#bundle-file", str(dvb))
        page.wait_for_function("() => document.body.dataset.activeView === 'tree'")
        assert page.is_visible("#tree-canvas") and not page.is_visible("#cluster-view")
        assert page.evaluate("state.tree.layout.rowNode.length") == 7
        page.set_input_files("#bundle-file", str(network))
        page.wait_for_function("() => document.body.dataset.activeView === 'ssn'")
        page.wait_for_function("() => document.getElementById('stat-clusters').textContent !== '0'")
        assert page.is_visible("#cluster-view") and not page.is_visible("#tree-canvas")
        assert page.locator("#metadata-table tbody tr").count() == 3
        assert page.pageerrors == []


def test_reroot_controls_monophyly_collapse_and_restore(page):
    original = page.evaluate("treeTopology(state.tree.view)")
    assert not page.is_disabled("#tree-root-midpoint")
    assert page.is_disabled("#tree-root-selection") and page.is_disabled("#tree-root-original")
    page.evaluate("""() => {
        const tree = state.tree;
        tree.collapsed.add(tree.view.label.indexOf('clade_x'));
        const c = tree.view.leaf_nodes[state.bundle.nodes.indexOf('C')];
        tree.collapsed.add(tree.view.parent[c]);
        state.selectedNodeIndices = new Set(['C', 'D'].map(name => state.bundle.nodes.indexOf(name)));
        treeComputeLayout(); renderTreeView(); updateMetadataTable();
        document.getElementById('tree-cut').value = '500';
    }""")
    assert not page.is_disabled("#tree-root-selection")
    page.click("#tree-root-selection")
    assert _selected(page) == ["C", "D"]
    assert page.input_value("#tree-cut") == "0"
    collapsed = page.evaluate("Array.from(state.tree.collapsed, node => treeCladeLeaves(node).map(nodeId).sort())")
    assert collapsed == [["C", "D"]]
    assert "Expanded 1" in page.text_content("#bundle-status")
    assert page.evaluate("state.tree.view === state.bundle.views.tree")
    assert page.evaluate("Array.from(state.tree.rootDistance).every(Number.isFinite)")
    assert not page.is_disabled("#tree-root-original")
    page.evaluate("""() => {
        state.selectedNodeIndices = new Set(['A', 'C'].map(name => state.bundle.nodes.indexOf(name)));
        updateMetadataTable();
    }""")
    assert page.is_disabled("#tree-root-selection")
    page.click("#tree-root-original")
    assert page.evaluate("treeTopology(state.tree.view)") == original
    assert _selected(page) == ["A", "C"]
    assert page.is_disabled("#tree-root-original")
    assert page.pageerrors == []


def test_reroot_session_retains_current_and_original_topology(msa_page):
    page = msa_page
    original = page.evaluate("treeTopology(state.tree.view)")
    sequences = page.evaluate("state.tree.msa.sequences")
    page.click("#tree-root-midpoint")
    page.evaluate("""() => {
        state.selectedNodeIndices = new Set([0]); updateMetadataTable();
    }""")
    page.click("#tree-root-selection")
    rooted = page.evaluate("treeTopology(state.tree.view)")
    assert rooted != original
    with page.expect_download() as downloaded:
        page.click("#save-session")
    bundle = json.loads(gzip.open(downloaded.value.path()).read())
    assert _read_bundle(downloaded.value.path())[1]["views"]["tree"] == bundle["views"]["tree"]
    assert bundle["views"]["tree"]["parent"] == rooted["parent"]
    assert bundle["app_state"]["view"]["tree_rooting"]["original"] == original
    page.evaluate("bundle => installBundle(bundle)", bundle)
    assert page.evaluate("treeTopology(state.tree.view)") == rooted
    assert page.evaluate("state.tree.msa.sequences") == sequences
    assert page.evaluate("Array.from(state.selectedNodeIndices)") == [0]
    assert "skipped" not in page.text_content("#bundle-status")
    page.click("#tree-root-original")
    assert page.evaluate("treeTopology(state.tree.view)") == original
    assert page.evaluate("state.tree.msa.sequences") == sequences
    assert page.pageerrors == []


def test_invalid_rooting_session_is_skipped_not_partially_applied(page):
    original = page.evaluate("treeTopology(state.tree.view)")
    note = page.evaluate("""() => applySessionState({view: {tree_rooting: {
        original: treeTopology(state.tree.view), location: {a: 0, b: 9999, offset: 1}
    }}})""")
    assert "skipped 1 saved setting" in note
    assert page.evaluate("treeTopology(state.tree.view)") == original
    assert page.evaluate("state.tree.rootLocation") is None
    assert page.pageerrors == []


def test_entire_tree_export_keeps_collapsed_clades(page):
    page.evaluate("""() => {
        state.tree.collapsed.add(state.tree.view.label.indexOf('clade_x'));
        treeComputeLayout(); renderTreeView();
    }""")
    page.select_option("#export-extent", "entire")
    with page.expect_download() as downloaded:
        page.click("#export-svg")
    svg = downloaded.value.path().read_text()
    assert ">C</text>" not in svg and ">D</text>" not in svg
    assert "clade_x (4 leaves)</text>" in svg
    assert page.evaluate("state.tree.collapsed.size") == 1
    assert page.pageerrors == []


@pytest.mark.parametrize("selection,enabled", [
    ([], False), (["C"], False), (["A", "C"], False), (["C", "E", "F"], False),
    (["C", "D"], True), (["C", "D", "E", "F"], True), (list("ABCDEFG"), True),
])
def test_swap_children_requires_one_internal_clade(page, selection, enabled):
    _select_names(page, selection)
    assert page.is_enabled("#tree-swap-children") is enabled
    assert page.pageerrors == []


def test_swap_moves_whole_subtrees_without_reversing_their_descendants(page):
    original = page.evaluate("treeTopology(state.tree.view)")
    _select_names(page, list("ABCDEFG"))
    page.click("#tree-swap-children")
    assert _leaf_order(page) == ["G", "C", "D", "E", "F", "A", "B"]
    assert page.evaluate("treeTopology(state.tree.view)") == original
    assert _selected(page) == list("ABCDEFG")
    page.click("#tree-swap-children")
    assert _leaf_order(page) == list("ABCDEFG")
    assert page.pageerrors == []


def test_swap_preserves_ladderization_inside_subtrees_and_middle_children(page):
    page.check("#tree-ladderize")
    before = _leaf_order(page)
    _select_names(page, ["C", "D", "E", "F"])
    page.click("#tree-swap-children")
    assert page.is_checked("#tree-ladderize")
    assert _leaf_order(page) == ["G", "A", "B", "C", "D", "F", "E"]
    # F is the middle child and the C/D subtree has not been reversed.
    with page.expect_download() as downloaded:
        page.click("#export-newick")
    assert downloaded.value.path().read_text().strip() == "((C:0.1,D:0.15)75:0.05,F:0.2,E:0.4)clade_x;"
    page.click("#tree-swap-children")
    assert _leaf_order(page) == before
    assert page.pageerrors == []


def test_swap_is_visible_in_newick_and_image_exports(page):
    c = _leaf_point(page, "C")
    d = _leaf_point(page, "D")
    page.mouse.click(c["x"] + 15, c["y"])
    page.mouse.click(d["x"] + 15, d["y"])
    assert page.is_enabled("#tree-swap-children")
    page.click("#tree-swap-children")
    assert _leaf_order(page) == ["A", "B", "D", "C", "E", "F", "G"]
    with page.expect_download() as downloaded:
        page.click("#export-newick")
    assert downloaded.value.path().read_text().strip() == "(D:0.15,C:0.1)75;"
    page.select_option("#export-extent", "entire")
    with page.expect_download() as downloaded:
        page.click("#export-svg")
    svg = downloaded.value.path().read_text()
    assert svg.index(">D</text>") < svg.index(">C</text>")
    assert page.pageerrors == []


def test_swapped_alignment_rows_keep_their_sequences_and_descendant_order(msa_page):
    page = msa_page
    page.check("#tree-ladderize")
    expected = page.evaluate("""() => {
        const tree = state.tree;
        const groups = tree.layout.displayChildren[0].map(child => tree.layout.rowNode
            .filter(node => node >= child && node < tree.subtreeEnd[child]).map(node => nodeId(tree.treeToBundle[node])));
        [groups[0], groups[groups.length - 1]] = [groups[groups.length - 1], groups[0]];
        return groups.flat();
    }""")
    original = page.evaluate("Object.fromEntries(state.bundle.nodes.map((name, i) => [name, state.tree.msa.sequences[i]]))")
    _select_names(page, list(original))
    page.click("#tree-swap-children")
    assert _leaf_order(page) == expected
    assert page.is_checked("#tree-ladderize")
    rows = page.evaluate("state.tree.layout.rowNode.map(node => [nodeId(state.tree.treeToBundle[node]), msaRowSequence(node)])")
    assert all(sequence == original[name] for name, sequence in rows)
    assert page.pageerrors == []


@pytest.mark.parametrize("cut", [0, 250, 1000])
def test_child_order_and_cut_position_round_trip_and_missing_defaults_left(page, cut):
    _select_names(page, ["C", "D"])
    page.click("#tree-swap-children")
    page.evaluate("cut => { document.getElementById('tree-cut').value = cut; }", cut)
    with page.expect_download() as downloaded:
        page.click("#save-session")
    bundle = json.loads(gzip.open(downloaded.value.path()).read())
    assert bundle["app_state"]["view"]["tree_child_order"]
    assert bundle["app_state"]["view"]["tree_cut"] == str(cut)
    assert "tree_show_cut_line" not in bundle["app_state"]["view"]
    page.evaluate("bundle => installBundle(bundle)", bundle)
    assert _leaf_order(page) == ["A", "B", "D", "C", "E", "F", "G"]
    assert page.input_value("#tree-cut") == str(cut)
    assert "skipped" not in page.text_content("#bundle-status")
    del bundle["app_state"]["view"]["tree_child_order"]
    del bundle["app_state"]["view"]["tree_cut"]
    page.evaluate("bundle => installBundle(bundle)", bundle)
    assert _leaf_order(page) == list("ABCDEFG")
    assert page.input_value("#tree-cut") == "0"
    assert page.locator("#tree-show-cut-line").count() == 0
    assert page.evaluate("state.tree.childOrder.size") == 0
    assert page.pageerrors == []


def test_retired_cut_visibility_session_field_is_skipped_without_losing_cut_position(page):
    page.evaluate("""() => {
        const bundle = JSON.parse(JSON.stringify(state.bundle));
        bundle.app_state = collectSessionState();
        bundle.app_state.view.tree_cut = '250';
        bundle.app_state.view.tree_show_cut_line = false;
        installBundle(bundle);
    }""")
    assert page.input_value("#tree-cut") == "250"
    assert "tree_show_cut_line (unknown)" in page.text_content("#bundle-status")
    assert page.locator("#tree-show-cut-line").count() == 0
    assert 'stroke-dasharray="5 4"' in page.evaluate("buildTreeViewSVG()")
    assert page.pageerrors == []


def test_invalid_saved_child_order_is_skipped_atomically(page):
    _select_names(page, ["C", "D"])
    page.click("#tree-swap-children")
    before = page.evaluate("Array.from(state.tree.childOrder)")
    note = page.evaluate("""() => {
        const [node, children] = Array.from(state.tree.childOrder)[0];
        return applySessionState({view: {tree_child_order: [
            {node, children}, {node: 0, children: [9999, 9999, 9999]}
        ]}});
    }""")
    assert "skipped 1 saved setting" in note
    assert page.evaluate("Array.from(state.tree.childOrder)") == before
    assert page.pageerrors == []


def test_reroot_keeps_manual_child_orders(page):
    _select_names(page, ["C", "D"])
    page.click("#tree-swap-children")
    _select_names(page, ["G"])
    page.click("#tree-root-selection")
    assert page.evaluate("state.tree.childOrder.size") == 1
    order = _leaf_order(page)
    assert order.index("D") + 1 == order.index("C")
    # The order around the node is kept when the root moves to another of its branches too.
    around = order[order.index("C"):] + order[:order.index("C")]
    _select_names(page, ["C"])
    page.click("#tree-root-selection")
    assert page.evaluate("state.tree.childOrder.size") == 1
    order = _leaf_order(page)
    assert order[order.index("C"):] + order[:order.index("C")] == around
    assert "Cleared" not in page.text_content("#bundle-status")
    page.click("#tree-root-original")
    order = _leaf_order(page)
    assert order.index("D") + 1 == order.index("C")
    assert page.pageerrors == []


def test_reroot_reports_a_child_order_at_a_root_that_is_no_longer_a_branching(page):
    page.evaluate("""() => {
        const bundle = JSON.parse(JSON.stringify(state.bundle));
        bundle.nodes = ['A', 'B', 'C'];
        bundle.metadata.rows = bundle.nodes.map(() => bundle.metadata.columns.map(() => null));
        bundle.views.tree = {parent: [-1, 0, 1, 1, 0], length: [0, 2, 1, 3, 8], label: Array(5).fill(null),
            support: Array(5).fill(null), leaf_nodes: [2, 3, 4], msa: null};
        installBundle(bundle);
    }""")
    _select_names(page, ["A", "B", "C"])
    page.evaluate("updateMetadataTable()")
    page.click("#tree-swap-children")
    assert _leaf_order(page) == ["C", "A", "B"]
    _select_names(page, ["A"])
    page.evaluate("updateMetadataTable()")
    page.click("#tree-root-selection")
    assert "Cleared 1 manual child order" in page.text_content("#bundle-status")
    assert page.pageerrors == []


def test_sessions_rerooted_by_earlier_versions_can_still_restore_the_root(page):
    original = page.evaluate("treeTopology(state.tree.view)")
    page.evaluate("""() => {
        const bundle = JSON.parse(JSON.stringify(state.bundle));
        const tree = state.tree;
        const location = treeSelectionRootLocation(tree, tree.view.leaf_nodes[bundle.nodes.indexOf('C')]);
        const legacy = treeRootedTopology(tree.rootOriginal, location, true).view;
        if (JSON.stringify(legacy) === JSON.stringify(treeRootedTopology(tree.rootOriginal, location).view)) {
            throw new Error('the two orders are the same here');
        }
        Object.assign(bundle.views.tree, legacy);
        bundle.app_state = {state_version: 1, view: {tree_rooting: {original: treeTopology(tree.rootOriginal), location}}};
        installBundle(bundle);
    }""")
    assert "skipped" not in page.text_content("#bundle-status")
    page.click("#tree-root-original")
    assert page.evaluate("treeTopology(state.tree.view)") == original
    assert page.pageerrors == []


# ---- Circular and unrooted layouts ----

SHAPES = ["circular", "unrooted"]


def _radial_point(page, node, outward=0):
    """Where a node of a circular or unrooted tree is on the page, or a point `outward` from it."""
    return page.evaluate("""([node, outward]) => {
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const g = treeRadialGeometry(rect.width, rect.height);
        const angle = state.tree.layout.radial.angle[node];
        return {x: rect.left + g.sx(node) + outward * Math.cos(angle), y: rect.top + g.sy(node) + outward * Math.sin(angle)};
    }""", [node, outward])


def _radial_leaf(page, name):
    return page.evaluate("name => state.tree.view.leaf_nodes[state.bundle.nodes.indexOf(name)]", name)


def _set_cut(page, position):
    page.evaluate("""position => { const cut = document.getElementById('tree-cut');
        cut.value = position; cut.dispatchEvent(new Event('input')); }""", position)


@pytest.mark.parametrize("shape", SHAPES)
def test_radial_clicks_toggle_leaves_labels_and_clades(page, shape):
    page.select_option("#tree-shape", shape)
    page.locator("#tree-canvas").scroll_into_view_if_needed()
    leaf = _radial_leaf(page, "C")
    page.mouse.click(*_radial_point(page, leaf).values())
    assert _selected(page) == ["C"]
    page.mouse.click(*_radial_point(page, leaf, 12).values())
    assert _selected(page) == []
    # The branch above the clade of C and D, and then the clade's node.
    clade = page.evaluate("node => state.tree.view.parent[node]", leaf)
    page.mouse.click(*_radial_point(page, clade, -12).values())
    assert _selected(page) == ["C", "D"]
    page.mouse.click(*_radial_point(page, clade).values())
    assert _selected(page) == []
    assert page.pageerrors == []


def test_clicking_a_circular_arc_toggles_its_clade(page):
    page.select_option("#tree-shape", "circular")
    page.locator("#tree-canvas").scroll_into_view_if_needed()
    clade = page.evaluate("state.tree.view.label.indexOf('clade_x')")
    point = page.evaluate("""node => {
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const g = treeRadialGeometry(rect.width, rect.height);
        const {angle} = state.tree.layout.radial;
        const at = angle[node] + 0.6 * (angle[state.tree.children[node][0]] - angle[node]);
        return [rect.left + g.origin.x + g.radiusOf(node) * Math.cos(at), rect.top + g.origin.y + g.radiusOf(node) * Math.sin(at)];
    }""", clade)
    page.mouse.click(*point)
    assert _selected(page) == ["C", "D", "E", "F"]


@pytest.mark.parametrize("shape", SHAPES)
def test_radial_collapse_and_expand(page, shape):
    page.select_option("#tree-shape", shape)
    page.locator("#tree-canvas").scroll_into_view_if_needed()
    clade = page.evaluate("state.tree.view.label.indexOf('clade_x')")
    camera = page.evaluate("state.tree.camera")
    page.mouse.dblclick(*_radial_point(page, clade).values())
    assert page.evaluate("Array.from(state.tree.collapsed)") == [clade]
    assert page.evaluate("state.tree.layout.rowNode.length") == 4
    assert page.evaluate("state.tree.camera") == camera
    page.mouse.click(*_radial_point(page, clade, 10).values())
    assert _selected(page) == ["C", "D", "E", "F"]
    page.click("#tree-expand-all")
    assert page.evaluate("state.tree.layout.rowNode.length") == 7
    assert page.pageerrors == []


@pytest.mark.parametrize("shape", SHAPES)
def test_radial_box_selects_and_alt_deselects(page, shape):
    page.select_option("#tree-shape", shape)
    page.locator("#tree-canvas").scroll_into_view_if_needed()

    def drag(point, size):
        page.mouse.move(point["x"] - size, point["y"] - size)
        page.mouse.down()
        page.mouse.move(point["x"] + size, point["y"] + size, steps=3)
        page.mouse.up()

    page.keyboard.down("Shift")
    drag(_radial_point(page, _radial_leaf(page, "E")), 15)
    assert _selected(page) == ["E"]
    box = page.locator("#tree-canvas").bounding_box()
    middle = {"x": box["x"] + box["width"] / 2, "y": box["y"] + box["height"] / 2}
    drag(middle, min(box["width"], box["height"]) / 2 - 3)
    assert _selected(page) == list("ABCDEFG")
    page.keyboard.down("Alt")
    drag(_radial_point(page, _radial_leaf(page, "E")), 15)
    page.keyboard.up("Alt")
    page.keyboard.up("Shift")
    assert _selected(page) == list("ABCDFG")
    assert page.pageerrors == []


@pytest.mark.parametrize("shape", SHAPES)
def test_radial_zoom_pan_focus_and_reset(page, shape):
    page.select_option("#tree-shape", shape)
    page.locator("#tree-canvas").scroll_into_view_if_needed()
    fitted = page.evaluate("state.tree.camera")
    leaf = _radial_leaf(page, "G")
    before = _radial_point(page, leaf)
    page.mouse.move(before["x"], before["y"])
    page.mouse.wheel(0, -400)
    page.wait_for_function("zoom => state.tree.camera.zoom > zoom * 1.5", arg=fitted["zoom"])
    # A wheel event's place is in whole pixels, and the zoom magnifies what that rounds off.
    zoomed = _radial_point(page, leaf)
    assert zoomed == pytest.approx(before, abs=1)
    page.mouse.down()
    page.mouse.move(before["x"] + 60, before["y"] + 25, steps=3)
    page.mouse.up()
    moved = _radial_point(page, leaf)
    assert (moved["x"] - zoomed["x"], moved["y"] - zoomed["y"]) == pytest.approx((60, 25), abs=0.01)
    assert _selected(page) == []
    _select_names(page, ["E"])
    page.evaluate("updateMetadataTable()")
    page.click("#focus-selection")
    box = page.evaluate("""() => { const r = document.getElementById('tree-canvas').getBoundingClientRect();
        return [r.left + r.width / 2, r.top + r.height / 2]; }""")
    assert list(_radial_point(page, _radial_leaf(page, "E")).values()) == pytest.approx(box, abs=0.01)
    page.click("#reset-view")
    assert page.evaluate("state.tree.camera") == fitted
    assert page.pageerrors == []


@pytest.mark.parametrize("shape", SHAPES)
def test_everything_fits_the_canvas_at_first(page, shape):
    page.select_option("#tree-shape", shape)
    canvas = page.evaluate("""() => {
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const g = treeRadialGeometry(rect.width, rect.height);
        const extent = treeRadialExtent(g.zoom, g);
        return [extent.halfWidth <= rect.width / 2, extent.halfHeight <= rect.height / 2,
            Math.max(extent.halfWidth / rect.width, extent.halfHeight / rect.height)];
    }""")
    assert canvas[:2] == [True, True] and canvas[2] > 0.4


def test_alignment_is_shown_only_beside_a_rectangular_tree(msa_page):
    page = msa_page
    controls = ["#msa-pane", "#msa-scheme", "#msa-column-width", "#tree-row-height"]
    assert all(page.is_visible(each) for each in controls)
    assert not page.is_visible("#tree-daylight")
    narrow = page.locator("#tree-canvas").bounding_box()["width"]
    for shape in SHAPES:
        page.select_option("#tree-shape", shape)
        assert not any(page.is_visible(each) for each in controls)
        assert page.is_visible("#export-fasta") and page.is_visible("#export-fasta-gaps")
        assert page.is_visible("#tree-daylight") is (shape == "unrooted")
        assert page.locator("#tree-canvas").bounding_box()["width"] > narrow * 1.2
    with page.expect_download() as download:
        page.click("#export-fasta")
    assert open(download.value.path()).read().count(">") == 20
    page.select_option("#tree-shape", "rectangular")
    assert all(page.is_visible(each) for each in controls)
    assert page.pageerrors == []


@pytest.mark.parametrize("shape", SHAPES)
def test_radial_cut_makes_the_same_clusters_and_is_drawn(page, shape):
    clusters = "state.bundle.nodes.map((_, i) => treeClusterNumbers().numberFor(i))"
    _set_cut(page, 400)
    expected = page.evaluate(clusters)
    assert len(set(expected)) > 1
    page.select_option("#tree-shape", shape)
    assert page.evaluate(clusters) == expected
    marker = "stroke=\"#c8553d\""
    assert marker in page.evaluate("buildTreeViewSVG()")
    for end in (0, 1000):
        _set_cut(page, end)
        assert marker not in page.evaluate("buildTreeViewSVG()")


@pytest.mark.parametrize("shape", SHAPES)
def test_radial_tree_rerooted_keeps_shape_selection_and_clades(page, shape):
    page.select_option("#tree-shape", shape)
    _select_names(page, ["C", "D"])
    page.evaluate("updateMetadataTable()")
    page.click("#tree-root-selection")
    assert page.input_value("#tree-shape") == shape
    assert _selected(page) == ["C", "D"]
    assert page.evaluate("state.tree.layout.radial.shape") == shape
    assert page.evaluate("state.tree.camera !== null")
    page.click("#tree-root-original")
    assert page.pageerrors == []


@pytest.mark.parametrize("shape,daylight", [("circular", False), ("unrooted", True)])
def test_radial_session_round_trip_and_old_sessions_open_rectangular(page, shape, daylight):
    page.select_option("#tree-shape", shape)
    if daylight:
        page.check("#tree-daylight")
    page.evaluate("state.tree.camera = {x: 0.25, y: -0.5, zoom: 500}; renderTreeView()")
    with page.expect_download() as download:
        page.click("#save-session")
    bundle = json.loads(gzip.open(download.value.path()).read())
    view = bundle["app_state"]["view"]
    assert (view["tree_shape"], view["tree_daylight"]) == (shape, daylight)
    assert view["tree_camera"] == {"center_x": 0.25, "center_y": -0.5, "zoom": 500}
    page.evaluate("bundle => installBundle(bundle)", bundle)
    assert page.input_value("#tree-shape") == shape and page.is_checked("#tree-daylight") is daylight
    assert page.evaluate("state.tree.camera") == {"x": 0.25, "y": -0.5, "zoom": 500}
    assert "skipped" not in page.text_content("#bundle-status")
    for key in ("tree_shape", "tree_daylight", "tree_camera"):
        del view[key]
    page.evaluate("bundle => installBundle(bundle)", bundle)
    assert page.input_value("#tree-shape") == "rectangular" and not page.is_checked("#tree-daylight")
    assert page.evaluate("state.tree.camera") is None
    assert "skipped" not in page.text_content("#bundle-status")
    view["tree_camera"] = {"center_x": 0, "center_y": None, "zoom": 5}
    view["tree_shape"] = "spiral"
    page.evaluate("bundle => installBundle(bundle)", bundle)
    status = page.text_content("#bundle-status")
    assert "view.tree_camera (malformed tree camera)" in status and "view.tree_shape" in status
    assert page.pageerrors == []


def test_daylight_control_explains_its_limit(page):
    page.select_option("#tree-shape", "unrooted")
    assert page.is_enabled("#tree-daylight")
    page.evaluate("""() => {
        const count = TREE_DAYLIGHT_MAX_TIPS + 1;
        const bundle = JSON.parse(JSON.stringify(state.bundle));
        bundle.nodes = Array.from({length: count}, (_, i) => 'n' + i);
        bundle.metadata.rows = bundle.nodes.map(() => bundle.metadata.columns.map(() => null));
        bundle.views.tree = {parent: [-1, ...Array(count).fill(0)], length: [0, ...Array(count).fill(1)],
            label: Array(count + 1).fill(null), support: Array(count + 1).fill(null),
            leaf_nodes: Array.from({length: count}, (_, i) => i + 1), msa: null};
        installBundle(bundle);
    }""")
    page.select_option("#tree-shape", "unrooted")
    assert page.is_disabled("#tree-daylight")
    assert "1,000" in page.get_attribute("#tree-daylight-control", "title")
    assert page.pageerrors == []


@pytest.mark.parametrize("shape", SHAPES)
def test_color_bars_surround_a_radial_tree(page, shape):
    page.select_option("#tree-shape", shape)
    # Looking just inside the outer edge of the bar in every direction.
    seen = """() => {
        const canvas = document.getElementById('tree-canvas');
        const rect = canvas.getBoundingClientRect(), ratio = canvas.width / rect.width;
        const g = treeRadialGeometry(rect.width, rect.height);
        const ends = treeRadialEnds(g.zoom, g), radiusAt = ends && treeOutline(ends);
        const context = canvas.getContext('2d');
        const colors = [];
        for (let i = 0; i < 72; i++) {
            const at = i * Math.PI / 36 + 0.01;
            const radius = (radiusAt ? radiusAt(at) + TREE_RADIAL_BAR_GAP : g.ringStart) + TREE_COLOR_STRIP / 2;
            colors.push(Array.from(context.getImageData(Math.round((g.origin.x + radius * Math.cos(at)) * ratio),
                Math.round((g.origin.y + radius * Math.sin(at)) * ratio), 1, 1).data).slice(0, 3).join());
        }
        return colors;
    }"""
    colors = page.evaluate(seen)
    assert "255,255,255" not in colors and len(set(colors)) >= 3
    page.uncheck("#tree-show-color-bars")
    assert page.evaluate("treeRadialGeometry(800, 600).stripWidth") == 0
    drawn = page.evaluate("buildTreeViewSVG()")
    page.check("#tree-show-color-bars")
    assert page.evaluate("buildTreeViewSVG()").count("<path") > drawn.count("<path")
    assert page.pageerrors == []


_PLACES = """() => {
    const g = treeRadialGeometry(800, 600), {view} = state.tree;
    return state.bundle.nodes.map((_, i) => {
        let node = view.leaf_nodes[i];
        while (!Number.isFinite(g.sx(node))) { node = view.parent[node]; }
        return [g.sx(node), g.sy(node)];
    });
}"""


@pytest.mark.parametrize("daylight", [False, True])
@pytest.mark.parametrize("ladderize", [False, True])
@pytest.mark.parametrize("mode", ["phylogram", "cladogram"])
def test_rerooting_moves_only_the_root_marker_of_an_unrooted_tree(page, daylight, ladderize, mode):
    page.select_option("#tree-shape", "unrooted")
    page.select_option("#tree-layout", mode)
    page.set_checked("#tree-daylight", daylight)
    page.set_checked("#tree-ladderize", ladderize)
    _select_names(page, ["A", "B"])
    page.evaluate("updateMetadataTable()")
    page.click("#tree-swap-children")
    page.evaluate("""() => {
        const c = state.tree.view.leaf_nodes[state.bundle.nodes.indexOf('C')];
        treeToggleCollapsed(state.tree.view.parent[c]);
        state.tree.camera = {x: 0.1, y: 0.2, zoom: 300}; renderTreeView();
    }""")
    marker = "() => { const g = treeRadialGeometry(800, 600); return [g.sx(0), g.sy(0)]; }"
    before, root = page.evaluate(_PLACES), page.evaluate(marker)
    roots = [root]
    for how in (["G"], ["E"], ["B"], "midpoint", "original"):
        if isinstance(how, list):
            _select_names(page, how)
            page.evaluate("updateMetadataTable()")
            how = "selection"
        page.click(f"#tree-root-{how}")
        assert page.evaluate("state.tree.collapsed.size") == 1
        after = page.evaluate(_PLACES)
        assert [value for each in after for value in each] == pytest.approx([value for each in before for value in each], abs=1e-6)
        roots.append(page.evaluate(marker))
    assert roots[-1] == pytest.approx(root, abs=1e-6)
    assert len({(round(x, 3), round(y, 3)) for x, y in roots}) >= 4
    assert page.pageerrors == []


def test_root_marker_can_be_hidden_and_is_saved(page):
    marker = 'stroke="#1e2a2f" stroke-width="2"'
    drawn = lambda: marker in page.evaluate("buildTreeViewSVG()")
    for shape in ("rectangular", "circular"):
        page.select_option("#tree-shape", shape)
        assert not page.is_visible("#tree-show-root") and not drawn()
    page.select_option("#tree-shape", "unrooted")
    assert page.is_visible("#tree-show-root") and page.is_checked("#tree-show-root") and drawn()
    _set_cut(page, 400)
    page.uncheck("#tree-show-root")
    assert not drawn()
    with page.expect_download() as download:
        page.click("#save-session")
    bundle = json.loads(gzip.open(download.value.path()).read())
    assert bundle["app_state"]["view"]["tree_show_root"] is False
    page.evaluate("bundle => installBundle(bundle)", bundle)
    assert not page.is_checked("#tree-show-root") and not drawn()
    assert "skipped" not in page.text_content("#bundle-status")
    del bundle["app_state"]["view"]["tree_show_root"]
    page.evaluate("bundle => installBundle(bundle)", bundle)
    assert page.is_checked("#tree-show-root") and drawn()
    assert page.pageerrors == []


def test_unrooted_branch_colors_and_highlights_do_not_depend_on_the_root(page):
    page.select_option("#tree-shape", "unrooted")
    # How much of the drawing is in each branch color, and highlighted, for a selection.
    drawn = """names => {
        state.selectedNodeIndices = new Set(names.map(name => state.bundle.nodes.indexOf(name)));
        const totals = {};
        let path = 0, from = null;
        const context = {beginPath() { path = 0; }, moveTo(x, y) { from = [x, y]; },
            lineTo(x, y) { path += Math.hypot(x - from[0], y - from[1]); from = [x, y]; },
            stroke() { totals[this.strokeStyle] = (totals[this.strokeStyle] || 0) + path; }};
        drawRadialBranches(context, treeRadialGeometry(800, 600), treeCladeSummaries());
        return totals;
    }"""
    selections = [[], ["C"], ["A", "B"], ["C", "D", "E", "F"]]
    before = [page.evaluate(drawn, names) for names in selections]
    assert len(before[0]) >= 3 and all(len(each) == len(before[0]) + 1 for each in before[1:])
    for root in ("G", "C", "E", "A"):
        _select_names(page, [root])
        page.evaluate("updateMetadataTable()")
        page.click("#tree-root-selection")
        for names, expected in zip(selections, before):
            assert page.evaluate(drawn, names) == pytest.approx(expected, abs=1e-6)
    assert page.pageerrors == []
