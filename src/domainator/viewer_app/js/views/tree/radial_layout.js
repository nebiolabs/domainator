    // ---- Tree view: circular and unrooted layouts ----
    //
    // treeRadialLayout places the visible nodes of a tree around a point, from the layout
    // treeComputeLayout made of it. It returns arrays over the tree's nodes: px and py, the
    // node's place in world units (y down, as on a canvas, and the tree's half-extent 1), and
    // angle, the direction of the branch that ends at the node, which is outward at a tip.
    // unitsPerLength turns a distance along a branch, in the layout's x units, into world units.

    // Equal-daylight looks at the whole tree from every internal node in every sweep, so its
    // time grows with the square of the tree's size.
    const TREE_DAYLIGHT_MAX_TIPS = 1000;
    const TREE_DAYLIGHT_SWEEPS = 5;
    // A sweep that turns no clade further than this, in radians, is the last.
    const TREE_DAYLIGHT_SETTLED = 0.005;

    function treeWrapAngle(angle) {
        const turn = 2 * Math.PI;
        const wrapped = ((angle % turn) + turn) % turn;
        return wrapped > Math.PI ? wrapped - turn : wrapped;
    }

    function treeRadialLayout(tree, layout, {shape, cladogram, daylight}) {
        return shape === 'circular' ? treeCircularLayout(tree, layout) : treeUnrootedLayout(tree, layout, cladogram, daylight);
    }

    // Rows become equal slots clockwise from the top, and x the distance from the center.
    function treeCircularLayout(tree, layout) {
        const px = new Float64Array(tree.count).fill(NaN);
        const py = new Float64Array(tree.count).fill(NaN);
        const angle = new Float64Array(tree.count).fill(NaN);
        layout.visibleOrder.forEach(node => {
            const radius = layout.x[node] / layout.maxX;
            angle[node] = treeRowAngle(layout, layout.nodeRow[node]);
            px[node] = radius * Math.cos(angle[node]);
            py[node] = radius * Math.sin(angle[node]);
        });
        return {shape: 'circular', px, py, angle, halfWidth: 1, halfHeight: 1, unitsPerLength: 1 / layout.maxX};
    }

    function treeRowAngle(layout, row) {
        return 2 * Math.PI * (row + 0.5) / layout.rowNode.length - Math.PI / 2;
    }

    // Ladderizes without regard to where the root is: the branches around each node go from the
    // one that leads to the fewest leaves to the one that leads to the most, the branch to its
    // parent among them. Ties go by the original tree's nodes, which rerooting does not renumber.
    function treeLadderizeUnrooted(tree, displayChildren) {
        for (let node = 0; node < tree.count; node++) {
            if (displayChildren[node].length === 0) { continue; }
            const neighbors = displayChildren[node].map(child => ({
                child, leaves: tree.leafCount[child], origin: treeNeighborOrigin(tree, node, child),
            }));
            if (node > 0) {
                neighbors.push({
                    child: null, leaves: tree.leafCount[0] - tree.leafCount[node],
                    origin: treeNeighborOrigin(tree, node, tree.view.parent[node]),
                });
            }
            neighbors.sort((left, right) => left.leaves - right.leaves || left.origin - right.origin);
            const first = neighbors.findIndex(neighbor => neighbor.child === null) + 1;
            displayChildren[node] = neighbors.map((_, i) => neighbors[(first + i) % neighbors.length].child)
                .filter(child => child !== null);
        }
    }

    // The visible tree walked from a tip instead of from its root, so that an unrooted drawing
    // is the same wherever the root is. The tip is the one with the bundle's first leaf. Returns
    // arrays over the tree's nodes: `up`, the node each is reached from (-1 for the tip), `down`,
    // the nodes reached from it, in order around it; and `walk`, the nodes in the order they are
    // reached, in which everything beyond a node is the run from place[node] up to end[node].
    function treeWalkFromTip(tree, layout) {
        const {visibleOrder, displayChildren} = layout;
        const isTip = node => displayChildren[node].length === 0 || tree.collapsed.has(node);
        const visible = new Uint8Array(tree.count);
        visibleOrder.forEach(node => { visible[node] = 1; });
        let start = tree.view.leaf_nodes[0];
        while (!visible[start]) { start = tree.view.parent[start]; }
        const up = new Int32Array(tree.count).fill(-1);
        const down = new Array(tree.count).fill(null);
        const place = new Int32Array(tree.count).fill(-1);
        const end = new Int32Array(tree.count);
        const walk = [];
        const stack = [start];
        while (stack.length > 0) {
            const node = stack.pop();
            place[node] = walk.length;
            walk.push(node);
            const neighbors = node > 0 ? [tree.view.parent[node]] : [];
            if (!isTip(node)) { neighbors.push(...displayChildren[node]); }
            const first = neighbors.indexOf(up[node]) + 1;
            down[node] = neighbors.map((_, i) => neighbors[(first + i) % neighbors.length]).filter(other => other !== up[node]);
            for (let i = down[node].length - 1; i >= 0; i--) {
                up[down[node][i]] = node;
                stack.push(down[node][i]);
            }
        }
        for (let i = walk.length - 1; i >= 0; i--) {
            const node = walk[i];
            end[node] = down[node].length > 0 ? end[down[node][down[node].length - 1]] : i + 1;
        }
        return {walk, up, down, place, end, isTip};
    }

    // The length each branch of an unrooted tree is drawn with, held by the node it is walked
    // to: its own, or in a cladogram 1. A node with only two branches, such as a root placed on a
    // branch, is a point along one, so there the pieces together are 1.
    function treeUnrootedLengths(tree, layout, {walk, up, down, isTip}, cladogram) {
        const length = new Float64Array(tree.count);
        const piece = new Int32Array(tree.count);
        const pieces = new Int32Array(tree.count);
        walk.slice(1).forEach(node => {
            const from = up[node];
            if (!cladogram) {
                length[node] = Math.abs(layout.x[node] - layout.x[from]);
                return;
            }
            piece[node] = up[from] >= 0 && !isTip(from) && down[from].length === 1 ? piece[from] : node;
            pieces[piece[node]]++;
        });
        if (cladogram) {
            walk.slice(1).forEach(node => { length[node] = 1 / pieces[piece[node]]; });
        }
        return length;
    }

    function treeUnrootedLayout(tree, layout, cladogram, daylight) {
        const {visibleOrder, rowNode} = layout;
        const order = treeWalkFromTip(tree, layout);
        const {walk, up, down, isTip} = order;
        const length = treeUnrootedLengths(tree, layout, order, cladogram);

        // Equal angle: everything beyond a branch gets a share of the circle in proportion to
        // its tips, and the branch runs down the middle of that share. Each keeps to its own
        // sector, so no two branches cross. `heading` is the direction a branch is walked in.
        // The first tip's sector is the first one clockwise from the top.
        const heading = new Float64Array(tree.count);
        const sectorStart = new Float64Array(tree.count);
        const tips = new Int32Array(tree.count);
        for (let i = walk.length - 1; i >= 0; i--) {
            if (isTip(walk[i])) { tips[walk[i]] = 1; }
            if (i > 0) { down[walk[i]].forEach(node => { tips[walk[i]] += tips[node]; }); }
        }
        const slot = 2 * Math.PI / rowNode.length;
        sectorStart[walk[0]] = slot - Math.PI / 2;
        heading[walk[0]] = slot / 2 + Math.PI / 2;
        walk.forEach(node => {
            let start = sectorStart[node];
            down[node].forEach(next => {
                sectorStart[next] = start;
                heading[next] = start + slot * tips[next] / 2;
                start += slot * tips[next];
            });
        });

        const px = new Float64Array(tree.count).fill(NaN);
        const py = new Float64Array(tree.count).fill(NaN);
        const place = () => walk.forEach((node, i) => {
            px[node] = i === 0 ? 0 : px[up[node]] + length[node] * Math.cos(heading[node]);
            py[node] = i === 0 ? 0 : py[up[node]] + length[node] * Math.sin(heading[node]);
        });
        place();
        if (daylight && rowNode.length <= TREE_DAYLIGHT_MAX_TIPS) {
            treeSpreadDaylight(order, px, py, heading);
            // Placed again from the directions, so that rounding cannot change a branch's length.
            place();
        }
        // The direction of each node's branch from its parent, whichever way it was walked.
        const angle = new Float64Array(tree.count).fill(NaN);
        angle[0] = -Math.PI / 2;
        visibleOrder.slice(1).forEach(node => {
            const parent = tree.view.parent[node];
            angle[node] = up[node] === parent ? heading[node] : heading[parent] + Math.PI;
        });

        // Center the tree, and scale its longer side to 2. A collapsed clade reaches to the end
        // of its wedge.
        let [x0, x1, y0, y1] = [Infinity, -Infinity, Infinity, -Infinity];
        const reach = (x, y) => {
            x0 = Math.min(x0, x);
            x1 = Math.max(x1, x);
            y0 = Math.min(y0, y);
            y1 = Math.max(y1, y);
        };
        visibleOrder.forEach(node => {
            reach(px[node], py[node]);
            if (tree.collapsed.has(node)) {
                const wedge = layout.cladeMaxX[node] - layout.x[node];
                reach(px[node] + wedge * Math.cos(angle[node]), py[node] + wedge * Math.sin(angle[node]));
            }
        });
        const unitsPerLength = 2 / (Math.max(x1 - x0, y1 - y0) || 2);
        visibleOrder.forEach(node => {
            px[node] = (px[node] - (x0 + x1) / 2) * unitsPerLength;
            py[node] = (py[node] - (y0 + y1) / 2) * unitsPerLength;
        });
        return {
            shape: 'unrooted', px, py, angle, unitsPerLength,
            halfWidth: (x1 - x0) / 2 * unitsPerLength, halfHeight: (y1 - y0) / 2 * unitsPerLength,
        };
    }

    // Equal daylight: standing at each internal node, turns the clades around it until the gaps
    // between them are equal. `order` is treeWalkFromTip's.
    function treeSpreadDaylight({walk, up, down, place, end}, px, py, heading) {
        // How far each node is turned from the direction of its branch at the center node,
        // followed along the tree so that a clade can wrap past half a turn.
        const turned = new Float64Array(px.length);
        const seen = new Float64Array(px.length);
        let arc = null;
        const look = (center, node, from) => {
            const dx = px[node] - px[center];
            const dy = py[node] - py[center];
            // A node on top of the center is seen where the node before it was.
            seen[node] = dx === 0 && dy === 0 ? seen[from] : Math.atan2(dy, dx);
            turned[node] = turned[from] + treeWrapAngle(seen[node] - seen[from]);
            arc.low = Math.min(arc.low, turned[node]);
            arc.high = Math.max(arc.high, turned[node]);
        };
        const begin = (node, direction) => {
            seen[node] = direction;
            turned[node] = 0;
            arc = {direction, low: 0, high: 0};
            return arc;
        };
        const centers = walk.filter((node, i) => i > 0 && down[node].length >= 2);
        for (let sweep = 0; sweep < TREE_DAYLIGHT_SWEEPS; sweep++) {
            let farthest = 0;
            for (const center of centers) {
                // Everything on the near side of the center, seen through the node before it:
                // the way back to the start first, then the rest, which is walked to from there.
                begin(up[center], heading[center] + Math.PI);
                const back = new Set([up[center]]);
                for (let node = up[center]; up[node] >= 0; node = up[node]) {
                    look(center, up[node], node);
                    back.add(up[node]);
                }
                for (let i = 0; i < walk.length; i++) {
                    if (i === place[center]) {
                        i = end[center] - 1;
                    } else if (!back.has(walk[i])) {
                        look(center, walk[i], up[walk[i]]);
                    }
                }
                const arcs = [arc];
                down[center].forEach(next => {
                    begin(next, heading[next]);
                    for (let i = place[next] + 1; i < end[next]; i++) { look(center, walk[i], up[walk[i]]); }
                    arc.next = next;
                    arcs.push(arc);
                });
                const daylight = (2 * Math.PI - arcs.reduce((sum, each) => sum + each.high - each.low, 0)) / arcs.length;
                if (!(daylight > 0)) { continue; }
                let edge = arcs[0].direction + arcs[0].high + daylight;
                arcs.slice(1).forEach(({next, direction, low, high}) => {
                    const turn = treeWrapAngle(edge - (direction + low));
                    edge += high - low + daylight;
                    farthest = Math.max(farthest, Math.abs(turn));
                    const cos = Math.cos(turn);
                    const sin = Math.sin(turn);
                    for (let i = place[next]; i < end[next]; i++) {
                        const node = walk[i];
                        const dx = px[node] - px[center];
                        const dy = py[node] - py[center];
                        px[node] = px[center] + dx * cos - dy * sin;
                        py[node] = py[center] + dx * sin + dy * cos;
                        heading[node] += turn;
                    }
                });
            }
            if (farthest < TREE_DAYLIGHT_SETTLED) { break; }
        }
    }

    // ---- The outline of an unrooted tree ----

    // The directions the outline's distance from the center is sampled in, and how far to each
    // side, in samples, it is smoothed over.
    const TREE_OUTLINE_SAMPLES = 720;
    const TREE_OUTLINE_WINDOW = 60;

    // A smooth closed curve around `ends`, the points where the tips' labels end ({x, y, angle}
    // from the center, in order around the tree): a function from a direction to the curve's
    // distance from the center.
    function treeOutline(ends) {
        const turn = 2 * Math.PI;
        const samples = TREE_OUTLINE_SAMPLES;
        const sampleOf = direction => ((direction / turn * samples) % samples + samples) % samples;
        const farthest = new Float64Array(samples);
        const seen = [];
        ends.forEach(({x, y}) => {
            const distance = Math.hypot(x, y);
            const at = sampleOf(Math.atan2(y, x));
            seen.push(at);
            // Both neighbors, as radiusAt interpolates between them.
            [Math.floor(at), Math.floor(at) + 1].forEach(i => {
                farthest[i % samples] = Math.max(farthest[i % samples], distance);
            });
        });
        // Wide enough to reach across the widest gap between tips, or the curve would fall to
        // the center there.
        seen.sort((left, right) => left - right);
        let gap = samples - seen[seen.length - 1] + seen[0];
        for (let i = 1; i < seen.length; i++) { gap = Math.max(gap, seen[i] - seen[i - 1]); }
        const window = Math.min(samples / 2, Math.max(TREE_OUTLINE_WINDOW, Math.ceil(gap / 2) + 2));
        // The farthest tip near each direction, then the mean of those, taken twice over half
        // as far to round the corners off: every value averaged over is at least the distance
        // here, so the curve never falls inside a label.
        const near = new Float64Array(samples);
        for (let i = 0; i < samples; i++) {
            for (let j = -window; j <= window; j++) {
                near[i] = Math.max(near[i], farthest[(i + j + samples) % samples]);
            }
        }
        const half = Math.floor(window / 2);
        const averaged = values => values.map((_, i) => {
            let sum = 0;
            for (let j = -half; j <= half; j++) { sum += values[(i + j + samples) % samples]; }
            return sum / (2 * half + 1);
        });
        const smooth = averaged(averaged(near));
        return direction => {
            const at = sampleOf(direction);
            const low = Math.floor(at) % samples;
            return smooth[low] + (smooth[(low + 1) % samples] - smooth[low]) * (at - Math.floor(at));
        };
    }

    // Each tip's place on the outline, as a direction from the center: where its branch, drawn
    // on, would meet the curve.
    function treeOutlinePlaces(ends, radiusAt) {
        const outside = ({x, y, angle}, distance) => {
            const pointX = x + distance * Math.cos(angle);
            const pointY = y + distance * Math.sin(angle);
            return Math.hypot(pointX, pointY) >= radiusAt(Math.atan2(pointY, pointX));
        };
        return treeOrderedDirections(ends.map(end => {
            let low = 0;
            // Beyond the whole curve, from anywhere inside it.
            let high = 1;
            while (!outside(end, high) && high < 1e9) { high *= 2; }
            for (let i = 0; i < 40; i++) {
                const middle = (low + high) / 2;
                if (outside(end, middle)) { high = middle; } else { low = middle; }
            }
            return Math.atan2(end.y + high * Math.sin(end.angle), end.x + high * Math.cos(end.angle));
        }));
    }

    // `directions` (the same tips' directions, in order around the tree) moved as little as it
    // takes for them to increase around one turn, each a little past the one before it.
    function treeOrderedDirections(directions) {
        const count = directions.length;
        const turn = 2 * Math.PI;
        if (count < 2) { return directions.slice(); }
        // Start after the widest gap, which leaves the most room where the circle is cut.
        let first = 0;
        let widest = -Infinity;
        directions.forEach((direction, i) => {
            const gap = treeWrapAngle(direction - directions[(i + count - 1) % count]);
            if (gap > widest) {
                widest = gap;
                first = i;
            }
        });
        const spacing = turn / count / 4;
        const unwound = [directions[first]];
        for (let i = 1; i < count; i++) {
            unwound.push(unwound[i - 1] + treeWrapAngle(directions[(first + i) % count] - directions[(first + i - 1) % count]));
        }
        // Isotonic regression: runs that are out of order take their mean.
        const runs = [];
        unwound.forEach((direction, i) => {
            runs.push({sum: direction - i * spacing, size: 1});
            while (runs.length > 1) {
                const last = runs[runs.length - 1];
                const before = runs[runs.length - 2];
                if (before.sum / before.size <= last.sum / last.size) { break; }
                before.sum += last.sum;
                before.size += last.size;
                runs.pop();
            }
        });
        const ordered = runs.flatMap(run => Array(run.size).fill(run.sum / run.size)).map((value, i) => value + i * spacing);
        const span = ordered[count - 1] - ordered[0];
        const room = turn - spacing;
        const squeeze = span > room ? room / span : 1;
        const result = new Array(count);
        ordered.forEach((value, i) => { result[(first + i) % count] = ordered[0] + (value - ordered[0]) * squeeze; });
        return result;
    }
