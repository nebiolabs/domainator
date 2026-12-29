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

    // The length an unrooted tree draws the branch above `node` with: its own, or in a cladogram
    // 1. A root with two children is a point on one branch, not a node of the unrooted tree, so
    // there its two halves together are 1.
    function treeUnrootedLength(tree, layout, node, cladogram) {
        const parent = tree.view.parent[node];
        if (!cladogram) {
            return layout.x[node] - layout.x[parent];
        }
        return parent === 0 && layout.displayChildren[0].length === 2 ? 0.5 : 1;
    }

    function treeUnrootedLayout(tree, layout, cladogram, daylight) {
        const {visibleOrder, displayChildren} = layout;
        const order = {
            place: new Int32Array(tree.count).fill(-1),
            end: new Int32Array(tree.count),
        };
        const tips = new Int32Array(tree.count);
        const isTip = node => displayChildren[node].length === 0 || tree.collapsed.has(node);
        visibleOrder.forEach((node, i) => { order.place[node] = i; });
        for (let i = visibleOrder.length - 1; i >= 0; i--) {
            const node = visibleOrder[i];
            if (isTip(node)) {
                tips[node] = 1;
                order.end[node] = i + 1;
            } else {
                displayChildren[node].forEach(child => { tips[node] += tips[child]; });
                order.end[node] = order.end[displayChildren[node][displayChildren[node].length - 1]];
            }
        }

        // Equal angle: each clade gets a share of the circle in proportion to its tips, and its
        // branch runs down the middle of that share. Every clade stays in its own sector, so no
        // two branches cross.
        const angle = new Float64Array(tree.count).fill(NaN);
        const sectorStart = new Float64Array(tree.count);
        sectorStart[0] = -Math.PI / 2;
        angle[0] = -Math.PI / 2;
        visibleOrder.forEach(node => {
            if (isTip(node)) { return; }
            let start = sectorStart[node];
            displayChildren[node].forEach(child => {
                const sector = 2 * Math.PI * tips[child] / tips[0];
                sectorStart[child] = start;
                angle[child] = start + sector / 2;
                start += sector;
            });
        });

        const length = new Float64Array(tree.count);
        visibleOrder.forEach(node => {
            if (node > 0) { length[node] = treeUnrootedLength(tree, layout, node, cladogram); }
        });
        const px = new Float64Array(tree.count).fill(NaN);
        const py = new Float64Array(tree.count).fill(NaN);
        const place = () => visibleOrder.forEach(node => {
            const parent = tree.view.parent[node];
            px[node] = node === 0 ? 0 : px[parent] + length[node] * Math.cos(angle[node]);
            py[node] = node === 0 ? 0 : py[parent] + length[node] * Math.sin(angle[node]);
        });
        place();
        if (daylight && tips[0] <= TREE_DAYLIGHT_MAX_TIPS) {
            treeSpreadDaylight(tree, layout, order, isTip, px, py, angle);
            // Placed again from the angles, so that rounding cannot change a branch's length.
            place();
        }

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
    // between them are equal. `order` gives each node's place in visibleOrder and the place
    // after its clade's last node, so a clade is a run of visibleOrder.
    function treeSpreadDaylight(tree, layout, order, isTip, px, py, angle) {
        const {visibleOrder, displayChildren} = layout;
        const parentOf = tree.view.parent;
        // How far each node is turned from the direction of its branch at the center node,
        // followed along the tree so that a clade can wrap past half a turn.
        const turned = new Float64Array(tree.count);
        const heading = new Float64Array(tree.count);
        let arc = null;
        const look = (center, node, from) => {
            const dx = px[node] - px[center];
            const dy = py[node] - py[center];
            // A node on top of the center is seen where the node before it was.
            heading[node] = dx === 0 && dy === 0 ? heading[from] : Math.atan2(dy, dx);
            turned[node] = turned[from] + treeWrapAngle(heading[node] - heading[from]);
            arc.low = Math.min(arc.low, turned[node]);
            arc.high = Math.max(arc.high, turned[node]);
        };
        const begin = (node, direction) => {
            heading[node] = direction;
            turned[node] = 0;
            arc = {direction, low: 0, high: 0};
            return arc;
        };
        const centers = visibleOrder.filter(node => !isTip(node) && displayChildren[node].length + (node > 0 ? 1 : 0) >= 3);
        for (let sweep = 0; sweep < TREE_DAYLIGHT_SWEEPS; sweep++) {
            let farthest = 0;
            for (const center of centers) {
                const arcs = [];
                if (center > 0) {
                    // Everything not below the center, seen through its parent: the ancestors
                    // first, then the rest, whose parents all come before them.
                    begin(parentOf[center], angle[center] + Math.PI);
                    for (let node = parentOf[center]; node > 0; node = parentOf[node]) {
                        look(center, parentOf[node], node);
                    }
                    const ancestorEnd = order.place[center];
                    const ancestors = new Set();
                    for (let node = parentOf[center]; node >= 0; node = parentOf[node]) { ancestors.add(node); }
                    for (let i = 0; i < visibleOrder.length; i++) {
                        if (i === ancestorEnd) {
                            i = order.end[center] - 1;
                        } else if (!ancestors.has(visibleOrder[i])) {
                            look(center, visibleOrder[i], parentOf[visibleOrder[i]]);
                        }
                    }
                    arcs.push({...arc, child: null});
                }
                displayChildren[center].forEach(child => {
                    begin(child, angle[child]);
                    for (let i = order.place[child] + 1; i < order.end[child]; i++) {
                        look(center, visibleOrder[i], parentOf[visibleOrder[i]]);
                    }
                    arcs.push({...arc, child});
                });
                const daylight = (2 * Math.PI - arcs.reduce((sum, each) => sum + each.high - each.low, 0)) / arcs.length;
                if (!(daylight > 0)) { continue; }
                let next = arcs[0].direction + arcs[0].high + daylight;
                arcs.slice(1).forEach(({child, direction, low, high}) => {
                    const turn = treeWrapAngle(next - (direction + low));
                    next += high - low + daylight;
                    farthest = Math.max(farthest, Math.abs(turn));
                    const cos = Math.cos(turn);
                    const sin = Math.sin(turn);
                    for (let i = order.place[child]; i < order.end[child]; i++) {
                        const node = visibleOrder[i];
                        const dx = px[node] - px[center];
                        const dy = py[node] - py[center];
                        px[node] = px[center] + dx * cos - dy * sin;
                        py[node] = py[center] + dx * sin + dy * cos;
                        angle[node] += turn;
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
