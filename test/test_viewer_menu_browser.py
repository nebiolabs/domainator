"""Browser-driven tests of the right-click menu on the Domainator Viewer's canvases.

They skip when Playwright or Chromium is not installed, like test_viewer_tree_browser.py.
"""

import pytest

from domainator import build_projection, build_ssn, build_tree

sync_api = pytest.importorskip("playwright.sync_api")


@pytest.fixture(scope="module")
def pages(tmp_path_factory, request):
    """One page per view, by name."""
    data = request.path.parent / "data"
    out = tmp_path_factory.mktemp("menu")
    matrix = out / "m.tsv"
    matrix.write_text("\ta\tb\tc\td\na\t9\t5\t1\t0\nb\t5\t9\t0\t0\nc\t1\t0\t9\t0\nd\t0\t0\t0\t9\n")
    build_ssn.main(["-i", str(matrix), "--html_out", str(out / "ssn.html")])
    build_tree.main(["--newick", str(data / "tree_support.newick"), "--html_out", str(out / "tree.html")])
    build_tree.main(["-i", str(data / "FeSOD_score_dist.tsv"), "--msa", str(data / "FeSOD_20.afa"), "--quiet", "--html_out", str(out / "msa.html")])
    build_projection.main(["-i", str(data / "scorefull.tsv"), "--html_out", str(out / "projection.html")])
    return out


@pytest.fixture
def open_view(pages):
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except sync_api.Error as exc:
            pytest.skip(f"Chromium not available for Playwright; run 'playwright install chromium'. ({exc})")
        opened = []

        def load(name):
            page = browser.new_page(viewport={"width": 1400, "height": 1000}, accept_downloads=True)
            page.set_default_timeout(10000)
            page.pageerrors = []
            page.on("pageerror", lambda exc: page.pageerrors.append(str(exc)))
            page.goto((pages / f"{name}.html").as_uri())
            page.wait_for_function("() => document.getElementById('bundle-status').textContent.startsWith('Loaded')")
            page.evaluate("viewerCanvas().scrollIntoView({block: 'center'})")
            opened.append(page)
            return page

        try:
            yield load
            assert all(page.pageerrors == [] for page in opened)
        finally:
            browser.close()


def _corner(page):
    """A point of the canvas with nothing under it, clear of its rounded corner."""
    return page.evaluate("(() => { const r = viewerCanvas().getBoundingClientRect(); return [r.left + 12, r.top + 12]; })()")


def _tree_node(page, node):
    return page.evaluate("""node => {
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const g = treeGeometry(rect.width, rect.height);
        return [rect.left + g.xPx(node), rect.top + g.yPx(state.tree.layout.nodeRow[node])];
    }""", node)


def _menu(page, point):
    """Right-clicks the point and returns the menu's enabled commands."""
    page.mouse.click(*point, button="right")
    assert page.is_visible("#view-menu")
    return page.eval_on_selector_all("#view-menu button:not(:disabled) .menu-label", "labels => labels.map(label => label.textContent)")


def _resize(page, width, height):
    """Resizes the window and waits until the page has seen it. The resize event arrives late,
    and would close a menu opened before it."""
    page.evaluate("() => { window.resizeSeen = false; window.addEventListener('resize', () => { window.resizeSeen = true; }, {once: true}); }")
    page.set_viewport_size({"width": width, "height": height})
    page.wait_for_function("() => window.resizeSeen")


def _run(page, label):
    page.locator("#view-menu button").filter(has=page.get_by_text(label, exact=True)).click()
    assert not page.is_visible("#view-menu")


def _settings(page):
    """The menu's view settings: whether each is on, or the choice it has."""
    return page.evaluate("""Object.fromEntries(Array.from(document.querySelectorAll('.menu-settings button'), button => [
        button.querySelector('.menu-label').textContent,
        button.querySelector('.menu-value')?.textContent ?? (button.hasAttribute('aria-checked') ? button.getAttribute('aria-checked') === 'true' : null),
    ]))""")


def _choose(page, setting, option):
    page.locator("#view-menu button").filter(has=page.get_by_text(setting, exact=True)).hover()
    page.get_by_role("menuitemradio", name=option, exact=True).click()
    assert not page.is_visible("#view-menu") and not page.is_visible("#view-submenu")


def _titles(page):
    return page.eval_on_selector_all("#view-menu .menu-title", "titles => titles.map(title => title.textContent)")


def _selected(page):
    return page.evaluate("Array.from(state.selectedNodeIndices, i => nodeId(i)).sort()")


@pytest.mark.parametrize("view, many", [("ssn", "nodes"), ("tree", "leaves"), ("projection", "points")])
def test_selection_commands_in_every_view(open_view, view, many):
    page = open_view(view)
    everything = page.evaluate("viewerNodeIds().slice().sort()")
    corner = _corner(page)
    commands = _menu(page, corner)
    assert commands[:2] == ["Invert selection", f"Select all {many}"] and "Reset view" in commands
    assert _titles(page) == []
    _run(page, f"Select all {many}")
    assert _selected(page) == everything

    _menu(page, corner)
    _run(page, f"Clear selection ({len(everything)} {many})")
    assert _selected(page) == [] and page.is_disabled("#clear-selection")
    assert page.text_content("#selection-summary").startswith("0 ")

    page.evaluate("replaceSelection([0])")
    _menu(page, corner)
    _run(page, "Invert selection")
    assert len(_selected(page)) == len(everything) - 1
    _menu(page, corner)
    _run(page, "Focus selection")
    _menu(page, corner)
    with page.expect_download() as download:
        _run(page, "Export view SVG")
    assert download.value.suggested_filename.endswith(".svg")


def test_network_targets_are_the_node_and_its_cluster(open_view):
    page = open_view("ssn")
    # At the lowest threshold a, b and c are one cluster, and d is alone.
    page.evaluate("""(() => { const slider = document.getElementById('threshold-slider');
        slider.value = slider.min; slider.dispatchEvent(new Event('input')); slider.dispatchEvent(new Event('change')); })()""")
    page.wait_for_function("() => state.visibleLayout.length === 2")
    point = page.evaluate("""(() => {
        const item = state.visibleLayout.find(entry => componentMembers(entry.componentId).length === 3);
        const component = state.bundle.views.ssn.hierarchy.nodes[item.componentId];
        const dot = componentMemberLayout(component, item).find(entry => nodeId(entry.memberIndex) === 'a');
        const at = worldToScreenPoint(dot.x, dot.y);
        const rect = clusterCanvas.getBoundingClientRect();
        return [rect.left + at.x * rect.width / clusterCanvas.width, rect.top + at.y * rect.height / clusterCanvas.height];
    })()""")
    _menu(page, point)
    assert _titles(page) == ["a", "Cluster of 3 nodes"]
    _run(page, "Select cluster")
    assert _selected(page) == ["a", "b", "c"]
    _menu(page, point)
    _run(page, "Deselect node")
    assert _selected(page) == ["b", "c"]
    _menu(page, point)
    _run(page, "Select only this node")
    assert _selected(page) == ["a"]

    # Dragging with the right button does not pan, then or after the button is up.
    before = page.evaluate("state.viewTransform.offsetX")
    page.mouse.move(*point)
    page.mouse.down(button="right")
    page.keyboard.press("Escape")
    page.mouse.move(point[0] + 60, point[1] + 30)
    page.mouse.up(button="right")
    page.mouse.move(point[0] + 90, point[1] + 30)
    assert page.evaluate("state.viewTransform.offsetX") == before


def test_tree_targets_are_leaves_and_clades(open_view):
    page = open_view("tree")
    clade = page.evaluate("state.tree.view.label.indexOf('clade_x')")
    leaf = page.evaluate("state.tree.view.leaf_nodes[state.bundle.nodes.indexOf('G')]")
    _menu(page, _tree_node(page, clade))
    assert _titles(page) == ["clade_x: Clade of 4 leaves"]
    _run(page, "Select clade")
    assert _selected(page) == ["C", "D", "E", "F"]
    _menu(page, _tree_node(page, leaf))
    assert _titles(page) == ["G"]
    _run(page, "Select only this leaf")
    assert _selected(page) == ["G"]

    # Commands on a clade act on it, whatever is selected.
    first = page.evaluate("nodeId(state.tree.treeToBundle[state.tree.layout.rowNode[2]])")
    _menu(page, _tree_node(page, clade))
    _run(page, "Swap children")
    assert page.evaluate("nodeId(state.tree.treeToBundle[state.tree.layout.rowNode[2]])") != first
    _menu(page, _tree_node(page, clade))
    _run(page, "Collapse clade")
    assert page.evaluate("Array.from(state.tree.collapsed)") == [clade]
    commands = _menu(page, _tree_node(page, clade))
    assert "Expand clade" in commands and "Swap children" not in commands
    _run(page, "Expand all clades")
    assert page.evaluate("state.tree.collapsed.size") == 0

    _menu(page, _tree_node(page, clade))
    _run(page, "Root on this clade")
    assert "Rooted on that clade as outgroup" in page.text_content("#bundle-status")
    leaves = page.evaluate("state.tree.children[0].map(child => treeCladeLeaves(child).map(i => nodeId(i)).sort())")
    assert ["C", "D", "E", "F"] in leaves and _selected(page) == ["G"]
    _menu(page, _corner(page))
    _run(page, "Restore original root")
    assert page.evaluate("state.tree.rootLocation") is None
    commands = _menu(page, _tree_node(page, 0))
    assert _titles(page) == ["Whole tree, 7 leaves"] and not any(text.startswith(("Root on", "Collapse")) for text in commands)


@pytest.mark.parametrize("shape", ["circular", "unrooted"])
def test_menu_in_other_tree_layouts(open_view, shape):
    page = open_view("tree")
    page.select_option("#tree-shape", shape)
    page.evaluate("viewerCanvas().scrollIntoView({block: 'center'})")
    point = page.evaluate("""(() => {
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const g = treeRadialGeometry(rect.width, rect.height);
        const node = state.tree.view.leaf_nodes[state.bundle.nodes.indexOf('G')];
        return [rect.left + g.sx(node), rect.top + g.sy(node)];
    })()""")
    _menu(page, point)
    assert _titles(page) == ["G"]
    _run(page, "Select leaf")
    assert _selected(page) == ["G"]


def test_menu_over_the_alignment_and_on_a_point(open_view):
    page = open_view("msa")
    box = page.locator("#msa-canvas").bounding_box()
    _menu(page, (box["x"] + 100, box["y"] + 200))
    title, = _titles(page)
    _run(page, "Select leaf")
    assert _selected(page) == [title]

    page = open_view("projection")
    point = page.evaluate("""(() => {
        const rect = viewerCanvas().getBoundingClientRect();
        const scales = projectionScales(rect.width, rect.height);
        const [xs, ys] = projectionPair().map(axis => state.projection.view.coords[axis]);
        return [rect.left + scales.sx(xs[0]), rect.top + scales.sy(ys[0])];
    })()""")
    _menu(page, point)
    title, = _titles(page)
    assert title in page.evaluate("viewerNodeIds()")
    _run(page, "Select point")
    assert _selected(page) == [title]


def test_menu_closes_and_stays_in_the_window(open_view):
    page = open_view("tree")
    corner = _corner(page)
    for close in (lambda: page.keyboard.press("Escape"), lambda: page.mouse.wheel(0, 50),
                  lambda: page.mouse.click(5, 5),
                  lambda: page.evaluate("window.scrollBy(0, 40)"), lambda: page.set_viewport_size({"width": 1390, "height": 1000})):
        _menu(page, corner)
        close()
        page.wait_for_function("() => !viewMenuIsOpen()")
        corner = _corner(page)
    assert _selected(page) == []

    box = page.locator("#tree-canvas").bounding_box()
    _resize(page, int(box["x"] + box["width"]), 500)
    page.evaluate("viewerCanvas().scrollIntoView({block: 'end'})")
    box = page.locator("#tree-canvas").bounding_box()
    _menu(page, (box["x"] + box["width"] - 4, min(496, box["y"] + box["height"] - 4)))
    menu = page.locator("#view-menu").bounding_box()
    assert menu["x"] >= 0 and menu["y"] >= 0
    assert menu["x"] + menu["width"] <= page.evaluate("window.innerWidth") and menu["y"] + menu["height"] <= 500


def test_menu_from_the_keyboard(open_view):
    page = open_view("tree")
    page.evaluate("replaceSelection([0, 1])")
    _menu(page, _corner(page))
    # Nothing has the focus at first, so a stray Enter or digit does nothing.
    page.keyboard.press("Enter")
    page.keyboard.press("3")
    assert page.is_visible("#view-menu") and len(_selected(page)) == 2
    page.keyboard.press("ArrowDown")
    assert page.evaluate("document.activeElement.textContent") == "Clear selection (2 leaves)"
    page.keyboard.press("Enter")
    assert _selected(page) == [] and not page.is_visible("#view-menu")


def test_tree_settings(open_view):
    page = open_view("tree")
    corner = _corner(page)
    _menu(page, corner)
    assert _settings(page) == {
        "Tree layout": "Rectangular", "Branch lengths": "As given (phylogram)", "Ladderize (smaller clades first)": False,
        "Show support values": True, "Show leaf labels": True, "Color tree": True, "Show color bars": True}
    _choose(page, "Branch lengths", "Equal (cladogram)")
    assert page.input_value("#tree-layout") == "cladogram" and page.evaluate("state.tree.layout.maxX") == 3
    _menu(page, corner)
    _run(page, "Show leaf labels")
    assert not page.is_checked("#tree-show-labels")
    for label, control in (("Color tree", "#tree-color-branches"), ("Show color bars", "#tree-show-color-bars")):
        _menu(page, corner)
        _run(page, label)
        assert not page.is_checked(control)

    _menu(page, corner)
    _choose(page, "Tree layout", "Unrooted")
    assert page.input_value("#tree-shape") == "unrooted" and page.evaluate("state.tree.layout.radial !== null")
    corner = _corner(page)
    _menu(page, corner)
    settings = _settings(page)
    assert settings["Show root marker"] is True and settings["Spread clades evenly (equal daylight)"] is False
    assert settings["Tree layout"] == "Unrooted" and settings["Show leaf labels"] is False
    before = page.evaluate("viewerCanvas().toDataURL()")
    _run(page, "Show root marker")
    assert not page.is_checked("#tree-show-root") and page.evaluate("viewerCanvas().toDataURL()") != before
    _menu(page, corner)
    assert _settings(page)["Show root marker"] is False


def test_alignment_and_network_and_projection_settings(open_view):
    page = open_view("msa")
    _menu(page, _corner(page))
    _choose(page, "Alignment colors", "Identity to consensus")
    assert page.input_value("#msa-scheme") == "identity"

    page = open_view("ssn")
    _menu(page, _corner(page))
    settings = _settings(page)
    assert settings["Layout algorithm"] == "Packed (no edges)" and settings["Sort clusters by size"] is True
    assert not any(name in settings for name in ("Render nodes", "Show edge score labels", "Collapse long paths"))
    _run(page, "Sort clusters by size")
    assert page.get_attribute("#sort-components-by-size", "aria-pressed") == "false"
    _menu(page, _corner(page))
    _choose(page, "Layout algorithm", "Treemap (no edges)")
    assert page.evaluate("currentLayoutAlgorithm()") == "treemap"
    page.fill("#min-cluster-size", "2")
    page.evaluate("viewerCanvas().scrollIntoView({block: 'center'})")
    commands = _menu(page, _corner(page))
    assert "Collapse long paths" in _settings(page) and "Collapse long paths" not in commands
    assert "Sort clusters by size" not in commands  # a treemap has no order

    page = open_view("projection")
    _menu(page, _corner(page))
    assert _settings(page) == {}


def test_side_menu_from_the_keyboard_and_at_the_edge(open_view):
    page = open_view("tree")
    box = page.evaluate("(() => { const r = viewerCanvas().getBoundingClientRect(); return [r.left, r.top, r.right]; })()")
    _menu(page, (box[0] + 12, box[1] + 12))
    button = page.locator("#view-menu button[aria-haspopup]").first
    button.focus()
    page.keyboard.press("ArrowRight")
    assert page.evaluate("document.activeElement.textContent") == "Rectangular"
    page.keyboard.press("ArrowLeft")
    assert not page.is_visible("#view-submenu") and page.evaluate("document.activeElement.getAttribute('aria-haspopup')") == "menu"
    page.keyboard.press("Enter")
    page.keyboard.press("Escape")
    assert not page.is_visible("#view-submenu") and page.is_visible("#view-menu")
    page.keyboard.press("ArrowRight")
    page.keyboard.press("ArrowDown")
    page.keyboard.press("Enter")
    assert page.input_value("#tree-shape") == "circular" and not page.is_visible("#view-menu")

    # Without room on the right, the side menu opens on the left. It closes when the pointer
    # rests on another command.
    _resize(page, int(box[2]), 1000)
    page.evaluate("viewerCanvas().scrollIntoView({block: 'center'})")
    right = page.evaluate("Math.min(window.innerWidth, viewerCanvas().getBoundingClientRect().right) - 15")
    _menu(page, (right, _corner(page)[1]))
    page.locator("#view-menu button[aria-haspopup]").first.hover()
    page.wait_for_selector("#view-submenu", state="visible")
    menu, side = page.locator("#view-menu").bounding_box(), page.locator("#view-submenu").bounding_box()
    assert 0 <= side["x"] and side["x"] + side["width"] <= menu["x"] + 5
    page.locator("#view-menu button").filter(has_text="Invert selection").hover()
    page.wait_for_selector("#view-submenu", state="hidden")
    assert page.is_visible("#view-menu")
