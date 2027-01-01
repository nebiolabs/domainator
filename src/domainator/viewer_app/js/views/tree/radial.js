    // ---- Tree view: drawing and pointing at circular and unrooted trees ----
    //
    // Both shapes are placed by radial_layout.js in world units, and seen through
    // state.tree.camera. treeRadialGeometry turns the two into pixels, as treeGeometry does the
    // rows of a rectangular tree; the thresholds that hide labels, markers and support values
    // when rows are low go by how far apart the tips are.

    const TREE_RADIAL_PADDING = 16;
    const TREE_RADIAL_ZOOM_MIN = 10;
    const TREE_RADIAL_ZOOM_MAX = 1e6;
    // How much of the shorter side of the canvas a label may take before it is shortened.
    const TREE_RADIAL_LABEL_SHARE = 0.22;
    // Room between the labels and the color bars, and how far apart tips must be for lines
    // leading from them to an unrooted tree's bars.
    const TREE_RADIAL_BAR_GAP = 4;
    const TREE_LEADER_MIN_ROW = 4;
    const TREE_LEADER_COLOR = 'rgba(92, 106, 112, 0.3)';
    const TREE_SCALE_BAR_PIXELS = 120;
    const TREE_ROOT_MARKER_RADIUS = 5;

    // The sizes of the annotations at a zoom. Labels are measured once, at the largest font,
    // because zooming and fitting pass through many sizes.
    function treeRadialSizes(zoom, width, height, full) {
        const tree = state.tree;
        const {radial, rowNode} = tree.layout;
        let around = 1;
        if (radial.shape === 'unrooted') {
            around = rowNode.reduce((sum, node) => sum + Math.hypot(radial.px[node], radial.py[node]), 0) / rowNode.length;
        }
        const spacing = Math.min(TREE_ROW_HEIGHT_MAX, 2 * Math.PI * around * zoom / rowNode.length);
        const sizes = treeAnnotationSizes(Math.max(TREE_ROW_HEIGHT_MIN, spacing));
        let textWidth = 0;
        let labelWidths = state.labelStyles.map(() => 0);
        if (sizes.labels) {
            const scale = sizes.fontSize / TREE_LABEL_FONT_MAX;
            // A little more than measured, as text does not scale exactly with its font size.
            labelWidths = treeLabelWidths(TREE_LABEL_FONT_MAX).map(each => each === 0 ? 0 : (each - 8) * scale * 1.02 + 9);
            textWidth = labelWidths.reduce((sum, each) => sum + each, 0);
            if (!full) { textWidth = Math.min(textWidth, Math.min(width, height) * TREE_RADIAL_LABEL_SHARE); }
        }
        return {...sizes, labelWidths, annotationWidth: sizes.markerWidth + textWidth};
    }

    // Where the annotations of an unrooted tree's tips end, in pixels from the world's origin;
    // null when it has no color bars, and so no outline.
    function treeRadialEnds(zoom, sizes) {
        const {radial, rowNode, cladeMaxX, x} = state.tree.layout;
        if (radial.shape !== 'unrooted' || sizes.colorBars.length === 0) { return null; }
        return rowNode.map(node => {
            const wedge = state.tree.collapsed.has(node) ? (cladeMaxX[node] - x[node]) * radial.unitsPerLength * zoom : 0;
            const reach = wedge + sizes.annotationWidth;
            return {
                x: radial.px[node] * zoom + reach * Math.cos(radial.angle[node]),
                y: radial.py[node] * zoom + reach * Math.sin(radial.angle[node]),
                angle: radial.angle[node],
            };
        });
    }

    // Half the width and height, in pixels, of everything drawn at a zoom.
    function treeRadialExtent(zoom, sizes) {
        const {radial} = state.tree.layout;
        const ends = treeRadialEnds(zoom, sizes);
        if (ends) {
            const radiusAt = treeOutline(ends);
            let [halfWidth, halfHeight] = [0, 0];
            for (let i = 0; i < 360; i++) {
                const direction = i * Math.PI / 180;
                const radius = radiusAt(direction) + sizes.stripWidth;
                halfWidth = Math.max(halfWidth, Math.abs(radius * Math.cos(direction)));
                halfHeight = Math.max(halfHeight, Math.abs(radius * Math.sin(direction)));
            }
            return {halfWidth, halfHeight};
        }
        const around = sizes.annotationWidth + sizes.stripWidth;
        return {halfWidth: radial.halfWidth * zoom + around, halfHeight: radial.halfHeight * zoom + around};
    }

    // The largest zoom at which the tree and its annotations fit the canvas.
    function treeFitCamera(width, height) {
        const room = {width: Math.max(20, width / 2 - TREE_RADIAL_PADDING), height: Math.max(20, height / 2 - TREE_RADIAL_PADDING)};
        let low = TREE_RADIAL_ZOOM_MIN;
        // The longer side's half-extent is 1 unit, so it alone fills the canvas at this zoom.
        let high = Math.max(low, room.width, room.height);
        for (let i = 0; i < 12; i++) {
            const middle = (low + high) / 2;
            const extent = treeRadialExtent(middle, treeRadialSizes(middle, width, height, false));
            if (extent.halfWidth <= room.width && extent.halfHeight <= room.height) { low = middle; } else { high = middle; }
        }
        return {x: 0, y: 0, zoom: low};
    }

    // `options` can give the camera, the pixel that is the center of the view, and whether
    // annotations are drawn in full, for an export.
    function treeRadialGeometry(width, height, options = {}) {
        const tree = state.tree;
        const {layout} = tree;
        const {radial} = layout;
        const camera = options.camera ?? tree.camera ?? treeFitCamera(width, height);
        const full = options.fullAnnotations === true;
        const sizes = treeRadialSizes(camera.zoom, width, height, full);
        const center = options.center ?? {x: width / 2, y: height / 2};
        const origin = {x: center.x - camera.x * camera.zoom, y: center.y - camera.y * camera.zoom};
        return {
            ...sizes, width, height, camera, origin, center,
            zoom: camera.zoom,
            fullAnnotations: full,
            // A distance along a branch, in pixels.
            lengthPx: length => length * radial.unitsPerLength * camera.zoom,
            sx: node => origin.x + radial.px[node] * camera.zoom,
            sy: node => origin.y + radial.py[node] * camera.zoom,
            // How far a node is from the center of a circular tree, and its rings begin.
            radiusOf: node => layout.x[node] / layout.maxX * camera.zoom,
            ringStart: camera.zoom + sizes.annotationWidth + TREE_RADIAL_BAR_GAP,
        };
    }

    // The end of the wedge of a tip that is a collapsed clade, in pixels from the tip.
    function treeRadialWedge(geometry, node) {
        const {cladeMaxX, x} = state.tree.layout;
        return state.tree.collapsed.has(node) ? Math.max(8, geometry.lengthPx(cladeMaxX[node] - x[node])) : 0;
    }

    // Calls visit(start, end, value) for each run of tips with the same value, null left out.
    function treeRowRuns(valueOf, visit) {
        const count = state.tree.layout.rowNode.length;
        let start = 0;
        for (let row = 1; row <= count; row++) {
            if (row === count || valueOf(row) !== valueOf(start)) {
                if (valueOf(start) !== null) { visit(start, row - 1, valueOf(start)); }
                start = row;
            }
        }
    }

    // Adds the part of a ring between two directions to the path; from the center when `inner`
    // is 0.
    function appendRingSector(ctx, origin, inner, outer, start, end) {
        const at = (radius, angle) => [origin.x + radius * Math.cos(angle), origin.y + radius * Math.sin(angle)];
        ctx.moveTo(...at(inner, start));
        ctx.arc(origin.x, origin.y, outer, start, end);
        if (inner > 0) {
            if (end - start >= 2 * Math.PI) { ctx.moveTo(...at(inner, end)); }
            ctx.arc(origin.x, origin.y, inner, end, start, true);
        }
        ctx.closePath();
    }

    // The strip a tip's annotations are drawn in, as a path: `length` outward from the tip.
    function appendTipStrip(ctx, geometry, node, length) {
        const angle = state.tree.layout.radial.angle[node];
        const [x, y] = [geometry.sx(node), geometry.sy(node)];
        const [cos, sin] = [Math.cos(angle), Math.sin(angle)];
        const half = Math.min(geometry.rowHeight / 2, 9);
        ctx.moveTo(x + half * sin, y - half * cos);
        ctx.lineTo(x + length * cos + half * sin, y + length * sin - half * cos);
        ctx.lineTo(x + length * cos - half * sin, y + length * sin + half * cos);
        ctx.lineTo(x - half * sin, y + half * cos);
        ctx.closePath();
    }

    // Shades the selected tips and outlines the ones in the previewed preset: sectors of a
    // circular tree, and the strips an unrooted tree's labels are in.
    function drawRadialSelection(ctx, geometry, summary) {
        const tree = state.tree;
        const {layout} = tree;
        const {rowNode} = layout;
        const isSelected = row => summary.selected[rowNode[row]] > 0 && summary.selected[rowNode[row]] === tree.leafCount[rowNode[row]];
        const isPreviewed = row => summary.previewed[rowNode[row]] > 0;
        ctx.fillStyle = TREE_SELECTION_BAND;
        ctx.strokeStyle = VIEW_PREVIEW_OUTLINE;
        ctx.lineWidth = 1;
        if (layout.radial.shape === 'circular') {
            const outer = geometry.ringStart + geometry.stripWidth;
            const sector = (start, end) => {
                ctx.beginPath();
                appendRingSector(ctx, geometry.origin, 0, outer, treeRowAngle(layout, start - 0.5), treeRowAngle(layout, end + 0.5));
            };
            treeRowRuns(row => isSelected(row) || null, (start, end) => {
                sector(start, end);
                ctx.fill();
            });
            treeRowRuns(row => isPreviewed(row) || null, (start, end) => {
                sector(start, end);
                ctx.stroke();
            });
            return;
        }
        rowNode.forEach((node, row) => {
            if (!isSelected(row) && !isPreviewed(row)) { return; }
            ctx.beginPath();
            appendTipStrip(ctx, geometry, node, treeRadialWedge(geometry, node) + geometry.annotationWidth);
            if (isSelected(row)) { ctx.fill(); }
            if (isPreviewed(row)) { ctx.stroke(); }
        });
    }

    // Calls line(node, x1, y1, x2, y2) for each visible branch and arc(node, radius, start, end)
    // for each internal node of a circular tree with more than one child.
    function forEachRadialBranch(geometry, line, arc) {
        const tree = state.tree;
        const {layout} = tree;
        const circular = layout.radial.shape === 'circular';
        const {angle} = layout.radial;
        layout.visibleOrder.forEach(node => {
            if (node > 0) {
                const parent = tree.view.parent[node];
                // A circular tree's branch starts on its parent's arc, not at its parent.
                const fromX = circular ? geometry.origin.x + geometry.radiusOf(parent) * Math.cos(angle[node]) : geometry.sx(parent);
                const fromY = circular ? geometry.origin.y + geometry.radiusOf(parent) * Math.sin(angle[node]) : geometry.sy(parent);
                line(node, fromX, fromY, geometry.sx(node), geometry.sy(node));
            }
            const children = layout.displayChildren[node];
            if (circular && children.length > 1 && !tree.collapsed.has(node)) {
                arc(node, geometry.radiusOf(node), angle[children[0]], angle[children[children.length - 1]]);
            }
        });
    }

    // Per node, the color of the branch above it in an unrooted tree, null for none: the color
    // all the leaves on one side of it share, whichever side the root is on. When each side has
    // a color of its own it is the smaller side's, or of equal sides the one without the
    // bundle's first leaf.
    function treeUnrootedBranchColors(tree, colors) {
        const {children, leafCount} = tree;
        // The colors of two groups of leaves taken together; undefined is a group of none.
        const merge = (left, right) => left === undefined ? right : right === undefined || left === right ? left : null;
        // The color of the leaves that are not below each node.
        const outside = new Array(tree.count);
        for (let node = 0; node < tree.count; node++) {
            let before = outside[node];
            children[node].forEach(child => {
                outside[child] = before;
                before = merge(before, colors[child]);
            });
            let after;
            for (let i = children[node].length - 1; i >= 0; i--) {
                const child = children[node][i];
                outside[child] = merge(outside[child], after);
                after = merge(after, colors[child]);
            }
        }
        const firstLeaf = tree.view.leaf_nodes[0];
        return colors.map((below, node) => {
            const beyond = outside[node] ?? null;
            if (below === null || beyond === null) { return below ?? beyond; }
            const rest = leafCount[0] - leafCount[node];
            const holdsFirst = firstLeaf >= node && firstLeaf < tree.subtreeEnd[node];
            return leafCount[node] < rest || (leafCount[node] === rest && !holdsFirst) ? below : beyond;
        });
    }

    function drawRadialBranches(ctx, geometry, summary) {
        const tree = state.tree;
        const {origin, width, height} = geometry;
        const colorBranches = document.getElementById('tree-color-branches').checked;
        const unrooted = tree.layout.radial.shape === 'unrooted';
        const branchColors = unrooted ? treeUnrootedBranchColors(tree, summary.color) : summary.color;
        // Whether all the leaves below a node are selected; in an unrooted tree, all the leaves
        // on either side of its branch.
        const isSelected = node => {
            const rest = tree.leafCount[0] - tree.leafCount[node];
            return summary.selected[node] === tree.leafCount[node] ||
                (unrooted && rest > 0 && summary.selected[0] - summary.selected[node] === rest);
        };
        const margin = 6;
        const batches = new Map();
        const selected = {lines: [], arcs: []};
        const add = (node, kind, values) => {
            const color = (colorBranches && branchColors[node]) || VIEW_INK;
            if (!batches.has(color)) { batches.set(color, {lines: [], arcs: []}); }
            batches.get(color)[kind].push(values);
            if (isSelected(node)) { selected[kind].push(values); }
        };
        // The nearest and the farthest the canvas is from the center, for arcs out of view.
        const nearest = Math.hypot(Math.max(-origin.x, 0, origin.x - width), Math.max(-origin.y, 0, origin.y - height));
        const farthest = Math.hypot(Math.max(origin.x, width - origin.x), Math.max(origin.y, height - origin.y));
        forEachRadialBranch(geometry, (node, x1, y1, x2, y2) => {
            if (Math.max(x1, x2) >= -margin && Math.min(x1, x2) <= width + margin &&
                    Math.max(y1, y2) >= -margin && Math.min(y1, y2) <= height + margin) {
                add(node, 'lines', [x1, y1, x2, y2]);
            }
        }, (node, radius, start, end) => {
            if (radius > 0.05 && radius >= nearest - margin && radius <= farthest + margin) {
                add(node, 'arcs', [radius, start, end]);
            }
        });
        const stroke = ({lines, arcs}) => {
            ctx.beginPath();
            lines.forEach(([x1, y1, x2, y2]) => {
                ctx.moveTo(x1, y1);
                ctx.lineTo(x2, y2);
            });
            arcs.forEach(([radius, start, end]) => {
                ctx.moveTo(origin.x + radius * Math.cos(start), origin.y + radius * Math.sin(start));
                ctx.arc(origin.x, origin.y, radius, start, end);
            });
            ctx.stroke();
        };
        ctx.lineCap = 'round';
        if (selected.lines.length + selected.arcs.length > 0) {
            ctx.strokeStyle = TREE_SELECTION_BRANCH;
            ctx.lineWidth = 5;
            stroke(selected);
        }
        ctx.lineWidth = geometry.rowHeight < 2 ? 0.75 : 1.25;
        batches.forEach((batch, color) => {
            ctx.strokeStyle = color;
            stroke(batch);
        });
    }

    function drawCircularColorBars(ctx, geometry, summary) {
        const {layout} = state.tree;
        geometry.colorBars.forEach((style, index) => {
            const inner = geometry.ringStart + index * (TREE_COLOR_STRIP + 2);
            treeRowRuns(row => treeStripColor(style, layout.rowNode[row], summary), (start, end, color) => {
                ctx.fillStyle = color;
                ctx.beginPath();
                appendRingSector(ctx, geometry.origin, inner, inner + TREE_COLOR_STRIP,
                    treeRowAngle(layout, start - 0.5), treeRowAngle(layout, end + 0.5));
                ctx.fill();
            });
        });
    }

    // An unrooted tree's color bars: bands along its outline, each tip's part of a band where
    // its branch would meet it, and a faint line from the tip's label to there.
    function drawUnrootedColorBars(ctx, geometry, summary) {
        const {layout} = state.tree;
        const {rowNode, radial} = layout;
        const {origin} = geometry;
        const ends = treeRadialEnds(geometry.zoom, geometry);
        if (!ends) { return; }
        const radiusAt = treeOutline(ends);
        const directions = treeOutlinePlaces(ends, radiusAt);
        const at = (direction, offset) => {
            const radius = radiusAt(direction) + TREE_RADIAL_BAR_GAP + offset;
            return [origin.x + radius * Math.cos(direction), origin.y + radius * Math.sin(direction)];
        };
        const count = rowNode.length;
        // edges[i] is between tip i - 1 and tip i, and edges[count] is edges[0] a turn later.
        const unwound = directions.slice();
        for (let i = 1; i < count; i++) {
            while (unwound[i] < unwound[i - 1]) { unwound[i] += 2 * Math.PI; }
        }
        const edges = [(unwound[0] + unwound[count - 1] - 2 * Math.PI) / 2];
        for (let i = 1; i < count; i++) { edges.push((unwound[i - 1] + unwound[i]) / 2); }
        edges.push(edges[0] + 2 * Math.PI);

        if (geometry.rowHeight >= TREE_LEADER_MIN_ROW) {
            ctx.strokeStyle = TREE_LEADER_COLOR;
            ctx.lineWidth = 0.75;
            ctx.beginPath();
            rowNode.forEach((node, i) => {
                const reach = treeRadialWedge(geometry, node) + geometry.annotationWidth;
                ctx.moveTo(geometry.sx(node) + reach * Math.cos(radial.angle[node]), geometry.sy(node) + reach * Math.sin(radial.angle[node]));
                ctx.lineTo(...at(directions[i], 0));
            });
            ctx.stroke();
        }
        geometry.colorBars.forEach((style, index) => {
            const offset = index * (TREE_COLOR_STRIP + 2);
            treeRowRuns(row => treeStripColor(style, rowNode[row], summary), (first, last, color) => {
                const [start, end] = [edges[first], edges[last + 1]];
                const steps = Math.max(1, Math.ceil((end - start) / (Math.PI / 180)));
                ctx.fillStyle = color;
                ctx.beginPath();
                ctx.moveTo(...at(start, offset));
                for (let i = 1; i <= steps; i++) { ctx.lineTo(...at(start + (end - start) * i / steps, offset)); }
                for (let i = steps; i >= 0; i--) { ctx.lineTo(...at(start + (end - start) * i / steps, offset + TREE_COLOR_STRIP)); }
                ctx.closePath();
                ctx.fill();
            });
        });
    }

    // The cut: a circle around a circular tree's root, or a tick across every branch of an
    // unrooted tree that crosses it.
    function drawRadialCut(ctx, geometry) {
        const cutX = treeCutX();
        if (!Number.isFinite(cutX) || !(cutX > 0)) { return; }
        const {layout, view} = state.tree;
        ctx.strokeStyle = VIEW_ACCENT;
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        if (layout.radial.shape === 'circular') {
            ctx.setLineDash([5, 4]);
            const radius = cutX / layout.maxX * geometry.zoom;
            ctx.moveTo(geometry.origin.x + radius, geometry.origin.y);
            ctx.arc(geometry.origin.x, geometry.origin.y, radius, 0, 2 * Math.PI);
            ctx.stroke();
            ctx.setLineDash([]);
            return;
        }
        const tick = Math.min(6, Math.max(2.5, geometry.rowHeight / 2));
        layout.visibleOrder.forEach(node => {
            const parent = view.parent[node];
            if (node === 0 || !(layout.x[parent] < cutX && layout.x[node] >= cutX)) { return; }
            const share = (cutX - layout.x[parent]) / (layout.x[node] - layout.x[parent]);
            const x = geometry.sx(parent) + share * (geometry.sx(node) - geometry.sx(parent));
            const y = geometry.sy(parent) + share * (geometry.sy(node) - geometry.sy(parent));
            const angle = layout.radial.angle[node];
            ctx.moveTo(x - tick * Math.sin(angle), y + tick * Math.cos(angle));
            ctx.lineTo(x + tick * Math.sin(angle), y - tick * Math.cos(angle));
        });
        ctx.stroke();
    }

    // Where an unrooted tree's root is. Rerooting moves nothing else in the drawing, and the cut
    // and the clades a click selects are measured from it.
    function drawTreeRootMarker(ctx, geometry) {
        if (state.tree.layout.radial.shape !== 'unrooted' || !document.getElementById('tree-show-root').checked) { return; }
        ctx.beginPath();
        ctx.moveTo(geometry.sx(0) + TREE_ROOT_MARKER_RADIUS, geometry.sy(0));
        ctx.arc(geometry.sx(0), geometry.sy(0), TREE_ROOT_MARKER_RADIUS, 0, 2 * Math.PI);
        ctx.fillStyle = '#ffffff';
        ctx.fill();
        ctx.strokeStyle = VIEW_INK;
        ctx.lineWidth = 2;
        ctx.stroke();
    }

    function drawRadialTree(ctx, geometry, summary) {
        const tree = state.tree;
        const {layout} = tree;
        const {radial, rowNode} = layout;
        const {width, height} = geometry;
        ctx.save();
        ctx.fillStyle = '#ffffff';
        ctx.fillRect(0, 0, width, height);
        drawRadialSelection(ctx, geometry, summary);
        drawRadialBranches(ctx, geometry, summary);
        if (radial.shape === 'circular') {
            drawCircularColorBars(ctx, geometry, summary);
        } else {
            drawUnrootedColorBars(ctx, geometry, summary);
        }

        ctx.font = geometry.fontSize + 'px ' + VIEW_FONT;
        ctx.textBaseline = 'middle';
        ctx.textAlign = 'left';
        rowNode.forEach(node => {
            const x = geometry.sx(node);
            const y = geometry.sy(node);
            const wedge = treeRadialWedge(geometry, node);
            const around = wedge + geometry.annotationWidth + geometry.rowHeight;
            if (x < -around || x > width + around || y < -around || y > height + around) { return; }
            drawTreeTip(ctx, geometry, summary, node, {
                x, y, angle: radial.angle[node], wedge, reach: wedge + geometry.annotationWidth,
            });
        });

        if (treeShowSupport() && tree.hasSupport && geometry.rowHeight >= TREE_SUPPORT_MIN_ROW) {
            ctx.font = '9px ' + VIEW_FONT;
            ctx.fillStyle = VIEW_MUTED;
            ctx.textBaseline = 'bottom';
            layout.visibleOrder.forEach(node => {
                if (tree.children[node].length === 0 || tree.collapsed.has(node)) { return; }
                const text = treeSupportText(node);
                if (!text) { return; }
                // Beside the branch, just short of the node.
                const angle = radial.angle[node];
                const x = geometry.sx(node) - 3 * Math.cos(angle);
                const y = geometry.sy(node) - 3 * Math.sin(angle);
                if (x < 0 || x > width || y < 0 || y > height) { return; }
                ctx.textAlign = 'right';
                drawTreeText(ctx, text, x, y, angle);
            });
        }

        drawRadialCut(ctx, geometry);
        drawTreeRootMarker(ctx, geometry);

        if (treeLayoutMode() === 'phylogram') {
            const length = niceLength(TREE_SCALE_BAR_PIXELS / geometry.lengthPx(1));
            const left = TREE_PADDING_LEFT;
            const right = left + geometry.lengthPx(length);
            const y = height - 12;
            ctx.strokeStyle = VIEW_INK;
            ctx.lineWidth = 1.5;
            ctx.beginPath();
            ctx.moveTo(left, y);
            ctx.lineTo(right, y);
            ctx.stroke();
            ctx.font = '11px ' + VIEW_FONT;
            ctx.fillStyle = VIEW_INK;
            ctx.textAlign = 'left';
            ctx.textBaseline = 'middle';
            ctx.fillText(formatTreeLength(length), right + 6, y);
        }
        ctx.restore();
    }

    function renderRadialTree(pane, summary) {
        const tree = state.tree;
        if (tree.camera === null) {
            tree.camera = treeFitCamera(pane.width, pane.height);
        }
        drawRadialTree(pane.ctx, treeRadialGeometry(pane.width, pane.height), summary);
        drawTreeSelectionBox();
    }

    // The viewport as it is shown, or everything at the current zoom.
    function treeRadialExportSize() {
        const tree = state.tree;
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const size = {width: rect.width, height: rect.height, treeWidth: rect.width, msaWidth: 0, options: {}};
        if (entireContentExport()) {
            const {zoom} = tree.camera ?? treeFitCamera(rect.width, rect.height);
            const extent = treeRadialExtent(zoom, treeRadialSizes(zoom, rect.width, rect.height, true));
            // Below the tree there is room for the scale bar.
            size.width = Math.ceil(Math.max(240, 2 * (extent.halfWidth + TREE_RADIAL_PADDING)));
            size.height = Math.ceil(2 * (extent.halfHeight + TREE_RADIAL_PADDING) + TREE_PADDING_BOTTOM);
            size.treeWidth = size.width;
            size.options = {
                camera: {x: 0, y: 0, zoom}, center: {x: size.width / 2, y: extent.halfHeight + TREE_RADIAL_PADDING},
                fullAnnotations: true, preview: false,
            };
        }
        validateImageExportSize(Math.round(size.width), Math.round(size.height));
        return size;
    }

    // ---- Pointer ----

    function treeSegmentDistance(point, x1, y1, x2, y2) {
        const [dx, dy] = [x2 - x1, y2 - y1];
        const along = Math.max(0, Math.min(1, ((point.x - x1) * dx + (point.y - y1) * dy) / (dx * dx + dy * dy || 1)));
        return Math.hypot(point.x - x1 - along * dx, point.y - y1 - along * dy);
    }

    // As treeHitTest: the tip whose annotations the point is on, then an internal node, then a
    // branch or, in a circular tree, the arc a clade's branches start from.
    function treeRadialHitTest(point) {
        const tree = state.tree;
        const {layout} = tree;
        const {radial, rowNode} = layout;
        const geometry = treeRadialGeometry(point.width, point.height);
        const dx = point.x - geometry.origin.x;
        const dy = point.y - geometry.origin.y;
        const distance = Math.hypot(dx, dy);
        const direction = Math.atan2(dy, dx);
        let best = null;
        let bestDistance = Infinity;
        if (radial.shape === 'circular') {
            const turn = (((direction + Math.PI / 2) / (2 * Math.PI)) % 1 + 1) % 1;
            const node = rowNode[Math.min(rowNode.length - 1, Math.floor(turn * rowNode.length))];
            if (distance >= geometry.radiusOf(node) - TREE_HIT_SLOP && distance <= geometry.ringStart + geometry.stripWidth) {
                return node;
            }
        } else {
            const half = Math.max(TREE_HIT_SLOP, Math.min(9, geometry.rowHeight / 2));
            rowNode.forEach(node => {
                const [x, y] = [point.x - geometry.sx(node), point.y - geometry.sy(node)];
                const [cos, sin] = [Math.cos(radial.angle[node]), Math.sin(radial.angle[node])];
                const along = x * cos + y * sin;
                const across = Math.abs(y * cos - x * sin);
                if (across <= half && across < bestDistance && along >= -TREE_HIT_SLOP &&
                        along <= treeRadialWedge(geometry, node) + geometry.annotationWidth) {
                    best = node;
                    bestDistance = across;
                }
            });
            if (best !== null) { return best; }
        }
        bestDistance = TREE_HIT_SLOP;
        const consider = (node, away) => {
            if (away <= bestDistance) {
                best = node;
                bestDistance = away;
            }
        };
        layout.visibleOrder.forEach(node => {
            if (layout.displayChildren[node].length > 0 && !tree.collapsed.has(node)) {
                consider(node, Math.hypot(geometry.sx(node) - point.x, geometry.sy(node) - point.y));
            }
        });
        if (best !== null) { return best; }
        forEachRadialBranch(geometry, (node, x1, y1, x2, y2) => {
            consider(node, treeSegmentDistance(point, x1, y1, x2, y2));
        }, (node, radius, start, end) => {
            const turn = ((direction - start) % (2 * Math.PI) + 2 * Math.PI) % (2 * Math.PI);
            if (turn <= end - start) { consider(node, Math.abs(distance - radius)); }
        });
        return best;
    }

    // The tips a box is over.
    function treeRadialTipsInBox(box) {
        const geometry = treeRadialGeometry(box.width, box.height);
        const [x0, x1] = [Math.min(box.x0, box.x1), Math.max(box.x0, box.x1)];
        const [y0, y1] = [Math.min(box.y0, box.y1), Math.max(box.y0, box.y1)];
        return state.tree.layout.rowNode.filter(node => {
            const [x, y] = [geometry.sx(node), geometry.sy(node)];
            return x >= x0 && x <= x1 && y >= y0 && y <= y1;
        });
    }

    // Zooms by `factor`, keeping what is under the point in place.
    function treeZoomCamera(factor, point) {
        const camera = state.tree.camera ?? treeFitCamera(point.width, point.height);
        const zoom = Math.max(TREE_RADIAL_ZOOM_MIN, Math.min(TREE_RADIAL_ZOOM_MAX, camera.zoom * factor));
        const [dx, dy] = [point.x - point.width / 2, point.y - point.height / 2];
        state.tree.camera = {
            x: camera.x + dx / camera.zoom - dx / zoom,
            y: camera.y + dy / camera.zoom - dy / zoom,
            zoom,
        };
    }

    // Centers the view on `nodes`, zooming out only if they do not fit.
    function treeCenterCamera(nodes) {
        const tree = state.tree;
        const {radial} = tree.layout;
        const rect = document.getElementById('tree-canvas').getBoundingClientRect();
        const camera = tree.camera ?? treeFitCamera(rect.width, rect.height);
        let [x0, x1, y0, y1] = [Infinity, -Infinity, Infinity, -Infinity];
        nodes.forEach(node => {
            x0 = Math.min(x0, radial.px[node]);
            x1 = Math.max(x1, radial.px[node]);
            y0 = Math.min(y0, radial.py[node]);
            y1 = Math.max(y1, radial.py[node]);
        });
        const around = 2 * treeRadialSizes(camera.zoom, rect.width, rect.height, false).annotationWidth;
        const fits = (room, span) => span > 0 ? Math.max(40, room - around) / span : Infinity;
        tree.camera = {
            x: (x0 + x1) / 2, y: (y0 + y1) / 2,
            zoom: Math.max(TREE_RADIAL_ZOOM_MIN, Math.min(camera.zoom, fits(rect.width, x1 - x0), fits(rect.height, y1 - y0))),
        };
    }
