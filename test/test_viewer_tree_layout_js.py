"""The viewer's circular and unrooted tree layouts, and the SVG context they are exported with,
run in Node."""

import json
import math
import re
import shutil
import subprocess

import pytest

from domainator.viewer_html import _script

pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")

_LAYOUT = """
const input = JSON.parse(require('fs').readFileSync(0, 'utf8'));
const elements = {
    'tree-layout': {value: input.mode}, 'tree-shape': {value: input.shape},
    'tree-ladderize': {checked: false}, 'tree-daylight': {checked: input.daylight},
};
const document = {getElementById: id => elements[id]};
const state = {tree: createTreeState({views: {tree: input.view}})};
(input.collapsed || []).forEach(node => state.tree.collapsed.add(node));
treeComputeLayout();
const {radial, rowNode, visibleOrder, displayChildren} = state.tree.layout;
process.stdout.write(JSON.stringify({
    px: Array.from(radial.px), py: Array.from(radial.py), angle: Array.from(radial.angle),
    unitsPerLength: radial.unitsPerLength, halfWidth: radial.halfWidth, halfHeight: radial.halfHeight,
    tips: rowNode, visible: visibleOrder, displayChildren,
}));
"""


def _node(tmp_path, scripts, body, data):
    script = tmp_path / "run.js"
    script.write_text("".join(_script(name) for name in scripts) + body)
    result = subprocess.run(["node", str(script)], input=json.dumps(data), capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


def _layout(tmp_path, view, shape, daylight=False, mode="phylogram", collapsed=()):
    return _node(tmp_path, ["views/tree/tree.js", "views/tree/radial_layout.js", "views/tree/rooting.js"], _LAYOUT,
                 {"view": view, "shape": shape, "daylight": daylight, "mode": mode, "collapsed": list(collapsed)})


def _view(parent, length):
    parents = set(parent)
    return {"parent": parent, "length": length, "support": [None] * len(parent), "label": [None] * len(parent),
            "leaf_nodes": [node for node in range(len(parent)) if node not in parents]}


def _grown(leaves, skew):
    """A deterministic binary tree with uneven branch lengths; `skew` 0 is a caterpillar."""
    parent, length = [], []
    stack = [(leaves, -1)]
    while stack:
        count, above = stack.pop()
        node = len(parent)
        parent.append(above)
        length.append(0 if node == 0 else 0.1 + (node * 37 % 23) / 10)
        if count > 1:
            left = max(1, int(count * skew))
            stack += [(count - left, node), (left, node)]
    return _view(parent, length)


TREES = {
    "two": _view([-1, 0, 0], [0, 1, 3]),
    "star": _view([-1, 0, 0, 0, 0, 0], [0, 1, 2, 3, 4, 5]),
    "nested": _view([-1, 0, 1, 1, 0], [0, 2, 1, 3, 8]),
    "multifurcating": _view([-1, 0, 1, 1, 1, 0, 5, 5, 5, 5, 0], [0, 1, 2, 1, 2, 3, 1, 1, 0, 2, 4]),
    "stem": _view([-1, 0, 1, 1], [0, 9, 2, 4]),
    "balanced": _grown(40, 0.5),
    "caterpillar": _grown(40, 0),
}


def _drawn(view, layout, node):
    above = view["parent"][node]
    return math.hypot(layout["px"][node] - layout["px"][above], layout["py"][node] - layout["py"][above])


def _crosses(a, b, c, d):
    def side(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    tolerance = 1e-12
    return (side(a, b, c) * side(a, b, d) < -tolerance) and (side(c, d, a) * side(c, d, b) < -tolerance)


def _crossings(view, layout):
    points = list(zip(layout["px"], layout["py"]))
    branches = [(points[view["parent"][node]], points[node]) for node in layout["visible"] if node > 0]
    return sum(_crosses(*first, *second) for i, first in enumerate(branches) for second in branches[:i])


@pytest.mark.parametrize("daylight", [False, True])
@pytest.mark.parametrize("name", TREES)
def test_unrooted_branches_keep_their_lengths_and_do_not_cross(tmp_path, name, daylight):
    view = TREES[name]
    layout = _layout(tmp_path, view, "unrooted", daylight)
    for node in range(1, len(view["parent"])):
        assert _drawn(view, layout, node) == pytest.approx(view["length"][node] * layout["unitsPerLength"], abs=1e-9)
    assert _crossings(view, layout) == 0
    assert max(layout["halfWidth"], layout["halfHeight"]) == pytest.approx(1)
    assert max(map(abs, layout["px"])) == pytest.approx(layout["halfWidth"])
    assert max(map(abs, layout["py"])) == pytest.approx(layout["halfHeight"])
    # The same tree is always drawn the same way.
    assert _layout(tmp_path, view, "unrooted", daylight) == layout


def _gaps(view, layout, center):
    """The angles between the clades around an internal node, seen from it."""
    children = layout["displayChildren"]
    below = lambda node: [node] + [each for child in children[node] for each in below(child)]
    groups = [below(child) for child in children[center]]
    if center > 0:
        inside = set(below(center))
        groups.insert(0, [node for node in range(len(view["parent"])) if node not in inside])
    arcs = []
    for group in groups:
        angles = sorted(math.atan2(layout["py"][node] - layout["py"][center], layout["px"][node] - layout["px"][center])
                        for node in group)
        # An arc of points is what is left of the circle without the widest gap between them.
        spaces = [(after - before, after, before) for before, after in zip(angles, angles[1:])]
        spaces.append((angles[0] + 2 * math.pi - angles[-1], angles[0], angles[-1]))
        _, start, end = max(spaces)
        arcs.append((start, end))
    arcs.sort()
    return [(after[0] - before[1]) % (2 * math.pi) for before, after in zip(arcs, arcs[1:] + arcs[:1])]


def test_daylight_evens_the_gaps_around_a_node(tmp_path):
    view = TREES["nested"]
    spread = _gaps(view, _layout(tmp_path, view, "unrooted", True), 1)
    assert max(spread) - min(spread) < 0.02
    view = TREES["multifurcating"]
    before = _gaps(view, _layout(tmp_path, view, "unrooted", False), 0)
    after = _gaps(view, _layout(tmp_path, view, "unrooted", True), 0)
    assert max(after) - min(after) < 0.1 < max(before) - min(before)


def test_daylight_is_skipped_above_its_limit(tmp_path):
    view = _grown(1001, 0.5)
    assert _layout(tmp_path, view, "unrooted", True) == _layout(tmp_path, view, "unrooted", False)
    # Collapsing a clade brings the tree under it.
    clade = next(node for node in range(1, len(view["parent"])) if view["parent"].count(node) == 2)
    assert _layout(tmp_path, view, "unrooted", True, collapsed=[clade]) != _layout(tmp_path, view, "unrooted", False, collapsed=[clade])


@pytest.mark.parametrize("mode", ["phylogram", "cladogram"])
@pytest.mark.parametrize("daylight", [False, True])
def test_a_root_with_two_children_is_a_point_on_a_straight_branch(tmp_path, mode, daylight):
    view = TREES["balanced"]
    layout = _layout(tmp_path, view, "unrooted", daylight, mode)
    left, right = (node for node, parent in enumerate(view["parent"]) if parent == 0)
    turn = (layout["angle"][right] - layout["angle"][left]) % (2 * math.pi)
    assert turn == pytest.approx(math.pi)
    if mode == "cladogram":
        lengths = [_drawn(view, layout, node) for node in range(1, len(view["parent"]))]
        assert lengths[left - 1] + lengths[right - 1] == pytest.approx(layout["unitsPerLength"])
        assert all(length == pytest.approx(layout["unitsPerLength"])
                   for node, length in enumerate(lengths, 1) if node not in (left, right))


@pytest.mark.parametrize("name", TREES)
def test_circular_tips_are_evenly_spaced_and_as_far_out_as_the_root_distance(tmp_path, name):
    view = TREES[name]
    layout = _layout(tmp_path, view, "circular")
    tips = layout["tips"]
    slot = 2 * math.pi / len(tips)
    assert [layout["angle"][tip] for tip in tips] == pytest.approx([(i + 0.5) * slot - math.pi / 2 for i in range(len(tips))])
    distance = [0.0] * len(view["parent"])
    for node in range(1, len(distance)):
        distance[node] = distance[view["parent"][node]] + view["length"][node]
    for node, expected in enumerate(distance):
        assert math.hypot(layout["px"][node], layout["py"][node]) == pytest.approx(expected / max(distance), abs=1e-9)


@pytest.mark.parametrize("shape,daylight", [("circular", False), ("unrooted", False), ("unrooted", True)])
@pytest.mark.parametrize("view", [
    _view([-1], [0]), _view([-1, 0], [0, 1]), _view([-1, 0, 0, 0], [0, 0, 0, 0]),
    _view([-1, 0, 1, 1, 0], [0, 0, 0, 1, 0]),
], ids=["one_leaf", "one_branch", "zero_lengths", "coincident"])
def test_degenerate_trees_have_finite_places(tmp_path, view, shape, daylight):
    layout = _layout(tmp_path, view, shape, daylight)
    assert all(math.isfinite(value) for key in ("px", "py", "angle") for value in layout[key])
    assert math.isfinite(layout["unitsPerLength"]) and layout["unitsPerLength"] > 0


@pytest.mark.parametrize("shape,daylight", [("circular", False), ("unrooted", False), ("unrooted", True)])
def test_deep_trees_do_not_need_recursion(tmp_path, shape, daylight):
    depth = 20000
    parent = [-1] + list(range(depth)) + [depth, depth]
    layout = _layout(tmp_path, _view(parent, [0] + [1] * (len(parent) - 1)), shape, daylight)
    assert len(layout["tips"]) == 2 and all(map(math.isfinite, layout["px"]))


@pytest.mark.parametrize("shape,daylight", [("circular", False), ("unrooted", False), ("unrooted", True)])
def test_a_collapsed_clade_is_one_tip(tmp_path, shape, daylight):
    view = TREES["multifurcating"]
    layout = _layout(tmp_path, view, shape, daylight, collapsed=[5])
    assert layout["tips"] == [2, 3, 4, 5, 10]
    assert layout["px"][6] is None


_OUTLINE = """
const input = JSON.parse(require('fs').readFileSync(0, 'utf8'));
const radiusAt = treeOutline(input);
const places = treeOutlinePlaces(input, radiusAt);
process.stdout.write(JSON.stringify({places, radii: input.map(end => radiusAt(Math.atan2(end.y, end.x))),
    around: Array.from({length: 360}, (_, i) => radiusAt(i * Math.PI / 180))}));
"""


@pytest.mark.parametrize("daylight", [False, True])
@pytest.mark.parametrize("name", [name for name in TREES])
def test_outline_is_outside_every_tip_and_keeps_their_order(tmp_path, name, daylight):
    layout = _layout(tmp_path, TREES[name], "unrooted", daylight)
    ends = [{"x": 300 * layout["px"][tip], "y": 300 * layout["py"][tip], "angle": layout["angle"][tip]} for tip in layout["tips"]]
    outline = _node(tmp_path, ["views/tree/radial_layout.js"], _OUTLINE, ends)
    for end, radius in zip(ends, outline["radii"]):
        assert radius >= math.hypot(end["x"], end["y"]) - 1e-9
    assert min(outline["around"]) > 0
    places = outline["places"]
    turns = [(after - before) % (2 * math.pi) for before, after in zip(places, places[1:] + places[:1])]
    assert all(turn > 0 for turn in turns) and sum(turns) == pytest.approx(2 * math.pi)


# ---- The SVG context ----

_SVG = """
const input = JSON.parse(require('fs').readFileSync(0, 'utf8'));
const document = {createElement: () => ({getContext: () => ({})})};
const escapeXml = text => text;
const svgColorParts = color => ({color, opacity: 1});
const ctx = createSvgContext(100, 100);
input.forEach(([name, ...values]) => ctx[name](...values));
process.stdout.write(JSON.stringify(ctx.toSVG()));
"""


def _svg(tmp_path, *calls):
    return _node(tmp_path, ["common/svg_context.js"], _SVG, calls)


def test_svg_without_rotation_is_unchanged(tmp_path):
    svg = _svg(tmp_path, ["translate", 10, 20], ["scale", 2, 2], ["beginPath"], ["moveTo", 1, 2], ["lineTo", 3, 4],
               ["rect", 0, 0, 5, 6], ["arc", 5, 5, 2, 0, 2 * math.pi], ["closePath"], ["fill"],
               ["fillRect", 1, 1, 2, 3], ["strokeRect", 1, 1, 2, 3], ["fillText", "A", 4, 5])
    assert '<path d="M12 24L16 28M10 20h10v12h-10ZM16 30a4 4 0 1 0 8 0a4 4 0 1 0 -8 0Z" fill="#000000"/>' in svg
    assert '<rect x="12" y="22" width="4" height="6" fill="#000000"/>' in svg
    assert '<text x="18" y="30" style=' in svg and "rotate" not in svg


def test_svg_rotation_turns_points_rectangles_and_text(tmp_path):
    svg = _svg(tmp_path, ["translate", 50, 50], ["save"], ["rotate", math.pi / 2], ["beginPath"], ["moveTo", 0, 0],
               ["lineTo", 10, 0], ["stroke"], ["fillRect", 0, 0, 10, 5], ["fillText", "A", 10, 0], ["restore"],
               ["fillText", "B", 1, 1])
    assert 'd="M50 50L50 60"' in svg
    assert 'd="M50 50L50 60L45 60L45 50Z"' in svg
    assert '<text x="50" y="60" transform="rotate(90 50 60)"' in svg
    assert '<text x="51" y="51" style=' in svg


@pytest.mark.parametrize("start,end,anticlockwise,sweep", [
    (0, math.pi / 3, False, math.pi / 3), (0, math.pi / 3, True, -5 * math.pi / 3),
    (math.pi, -math.pi / 2, False, math.pi / 2), (0, 1.99 * math.pi, False, 1.99 * math.pi), (2, 1, True, -1),
])
def test_svg_arcs_go_the_way_a_canvas_draws_them(tmp_path, start, end, anticlockwise, sweep):
    svg = _svg(tmp_path, ["beginPath"], ["arc", 50, 50, 40, start, end, anticlockwise], ["stroke"])
    path = re.search(r'd="([^"]+)"', svg).group(1)
    first = [float(value) for value in re.match(r"M(\S+) ([^A]+)", path).groups()]
    arcs = re.findall(r"A40 40 0 0 ([01]) (\S+) ([^A]+)", path)
    angles = [math.atan2(y - 50, x - 50) for x, y in [first] + [(float(x), float(y)) for _, x, y in arcs]]
    assert {flag for flag, _, _ in arcs} == {"0" if anticlockwise else "1"}
    turned = sum((after - before + math.pi) % (2 * math.pi) - math.pi for before, after in zip(angles, angles[1:]))
    assert turned == pytest.approx(sweep, abs=0.01)


# ---- Rerooting ----

_REROOT = """
const input = JSON.parse(require('fs').readFileSync(0, 'utf8'));
const elements = {
    'tree-layout': {value: input.mode}, 'tree-shape': {value: 'unrooted'},
    'tree-ladderize': {checked: input.ladderize}, 'tree-daylight': {checked: input.daylight},
};
const document = {getElementById: id => elements[id]};
const state = {tree: createTreeState({views: {tree: input.view}})};
const places = () => {
    treeComputeLayout();
    const {radial} = state.tree.layout;
    return state.tree.view.leaf_nodes.map(node => [radial.px[node], radial.py[node]]);
};
const first = state.tree;
const results = [places()];
const locations = input.view.parent.slice(1).map((_, i) => treeSelectionRootLocation(first, i + 1));
locations.push(...input.view.parent.map((_, node) => node).filter(node => node > 0 && first.children[node].length > 0).map(node => ({node})));
for (const location of locations) {
    const result = treeRootedTopology(first.rootOriginal, location);
    state.tree = createTreeState({views: {tree: result.view}});
    state.tree.rootOrigins = result.origins;
    results.push(places());
}
process.stdout.write(JSON.stringify(results));
"""


@pytest.mark.parametrize("mode", ["phylogram", "cladogram"])
@pytest.mark.parametrize("ladderize", [False, True])
@pytest.mark.parametrize("daylight", [False, True])
@pytest.mark.parametrize("name", ["nested", "multifurcating", "balanced", "caterpillar"])
def test_an_unrooted_drawing_is_the_same_from_every_root(tmp_path, name, daylight, ladderize, mode):
    results = _node(tmp_path, ["views/tree/tree.js", "views/tree/radial_layout.js", "views/tree/rooting.js"], _REROOT,
                    {"view": TREES[name], "daylight": daylight, "ladderize": ladderize, "mode": mode})
    first = [value for place in results[0] for value in place]
    assert len(results) > len(TREES[name]["leaf_nodes"])
    for other in results[1:]:
        assert [value for place in other for value in place] == pytest.approx(first, abs=1e-7)
