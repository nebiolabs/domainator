    // The tree view: the hooks the shared code (js/common/) calls while a .dvb bundle holding a
    // tree is open. See VIEWS in viewer.js.
    VIEWS.tree = {
        opens: bundle => Object.keys(bundle.views)[0] === 'tree',
        bundleNoun: 'tree',
        hasClusters: true,
        canvas: document.getElementById('tree-canvas'),
        nodeIds: () => state.bundle.nodes,
        repaintNow: renderTreeView,
        scheduleRepaint: scheduleTreeRender,
        // The clade each leaf is in, cutting the tree at the slider.
        exportColumns: () => {
            const clusterNumbers = treeClusterNumbers();
            return [{name: 'tree_cluster', valueFor: clusterNumbers.numberFor}];
        },
        clusterAssignments: () => {
            const clusterNumbers = treeClusterNumbers();
            return {
                defaultName: 'tree_cluster',
                clusterCount: clusterNumbers.clusterCount,
                numberFor: clusterNumbers.numberFor,
                description: () => {
                    const cutX = treeCutX();
                    return Number.isFinite(cutX) ? 'cutting the tree at ' + formatTreeLength(cutX) : 'with no cut (one per leaf)';
                },
            };
        },
        metadataNoteText: ({selectedCount, pagerActive, filterDescription, sortDescription}) => {
            const sorted = sortDescription ? ', sorted by ' + sortDescription : '';
            if (selectedCount === 0) {
                return (pagerActive ? 'No leaves selected. Browse the full table with the pager' : 'No leaves selected. Showing the full table') +
                    filterDescription + sorted + '.';
            }
            return pagerActive
                ? 'Showing one page of the selected rows in the table' + filterDescription + sorted + '. Use the pager to browse more rows. Export includes the full filtered selection.'
                : 'Click a leaf to toggle it, click a branch to toggle its clade, Shift-drag a box to add leaves, click table rows to stage them, shift-click to select or deselect row ranges, use the search box to filter rows, and click a column header to sort' +
                    (sortDescription ? ' by ' + sortDescription : '') + '.';
        },
        reset: bundle => {
            if (state.tree && state.tree.pendingFrame !== null) {
                cancelAnimationFrame(state.tree.pendingFrame);
            }
            state.tree = createTreeState(bundle);
        },
        enableControls: () => {
            const tree = state.tree;
            ['reset-view', 'export-png', 'export-png-scale', 'export-svg', 'tree-row-height', 'tree-cut',
                'tree-expand-all', 'export-newick', 'export-fasta'].forEach(id => {
                document.getElementById(id).disabled = false;
            });
            document.getElementById('tree-shape').value = 'rectangular';
            document.getElementById('tree-daylight').checked = false;
            document.getElementById('tree-show-root').checked = true;
            document.getElementById('tree-show-support').disabled = !tree.hasSupport;
            document.getElementById('tree-cut').value = String(TREE_CUT_DEFAULT);
            document.getElementById('metadata-add-cluster-column').title =
                'Number every leaf by the clade it is in when the tree is cut at the "Cut tree at" slider, largest clade first. Defaults to the name tree_cluster.';
        },
        afterSessionApplied: () => {},
        afterInstalled: () => {
            updateTreeShapeControls();
            treeComputeLayout();
            updateTreeCutLabel();
            renderTreeView();
        },
        sessionFields: shared => [
            domValueField('view', 'tree_shape', 'tree-shape'),
            domCheckboxField('view', 'tree_daylight', 'tree-daylight'),
            domCheckboxField('view', 'tree_show_root', 'tree-show-root'),
            domValueField('view', 'tree_layout', 'tree-layout'),
            domCheckboxField('view', 'tree_ladderize', 'tree-ladderize'),
            domCheckboxField('view', 'tree_show_labels', 'tree-show-labels'),
            domCheckboxField('view', 'tree_show_color_bars', 'tree-show-color-bars'),
            domCheckboxField('view', 'tree_color_branches', 'tree-color-branches'),
            domCheckboxField('view', 'tree_show_support', 'tree-show-support'),
            domValueField('view', 'tree_cut', 'tree-cut'),
            domValueField('view', 'msa_scheme', 'msa-scheme'),
            domValueField('view', 'msa_column_width', 'msa-column-width'),
            shared.colorBy,
            shared.labelBy,
            shared.exportPngScale,
            shared.exportExtent,
            {
                section: 'view',
                key: 'tree_rooting',
                get: () => ({original: treeTopology(state.tree.rootOriginal), location: state.tree.rootLocation}),
                set: restoreTreeRootingState,
            },
            {
                section: 'view',
                key: 'tree_child_order',
                get: () => Array.from(state.tree.childOrder, ([node, children]) => ({node, children: children.slice()}))
                    .sort((left, right) => left.node - right.node),
                set: restoreTreeChildOrder,
            },
            {
                // Collapsed clades by their node's place in the tree's arrays, which a session
                // file carries along with the clades.
                section: 'view',
                key: 'tree_collapsed',
                get: () => Array.from(state.tree.collapsed).sort((left, right) => left - right),
                set: value => {
                    const nodes = (value || []).map(Number);
                    if (nodes.some(node => !Number.isInteger(node) || node <= 0 || node >= state.tree.count || treeIsLeaf(node))) {
                        throw new Error('not internal nodes of this tree');
                    }
                    state.tree.collapsed = new Set(nodes);
                },
            },
            {
                section: 'view',
                key: 'tree_scroll',
                get: () => ({
                    row_height: state.tree.rowHeight,
                    scroll_y: state.tree.scrollY,
                    msa_scroll_x: state.tree.msaScrollX,
                }),
                set: value => {
                    if (!value || !(value.row_height > 0) || !Number.isFinite(value.scroll_y) || !Number.isFinite(value.msa_scroll_x)) {
                        throw new Error('malformed tree scroll');
                    }
                    state.tree.rowHeight = Number(value.row_height);
                    state.tree.scrollY = Number(value.scroll_y);
                    state.tree.msaScrollX = Number(value.msa_scroll_x);
                },
            },
            {
                // The view of a circular or unrooted tree; null until one has been drawn.
                section: 'view',
                key: 'tree_camera',
                get: () => state.tree.camera === null ? null : {
                    center_x: state.tree.camera.x,
                    center_y: state.tree.camera.y,
                    zoom: state.tree.camera.zoom,
                },
                set: value => {
                    if (value === null || value === undefined) {
                        state.tree.camera = null;
                        return;
                    }
                    if (!Number.isFinite(value.center_x) || !Number.isFinite(value.center_y) ||
                            !Number.isFinite(value.zoom) || !(value.zoom > 0)) {
                        throw new Error('malformed tree camera');
                    }
                    state.tree.camera = {
                        x: value.center_x, y: value.center_y,
                        zoom: Math.max(TREE_RADIAL_ZOOM_MIN, Math.min(TREE_RADIAL_ZOOM_MAX, value.zoom)),
                    };
                },
            },
            shared.filter,
            shared.nullOrder,
            shared.rowsPerPage,
            shared.sort,
            shared.columnWidths,
            shared.customPalettes,
            shared.categoricalColumns,
            shared.nodeIds,
            shared.presets,
        ],
        exportPng: exportTreePNG,
        exportSvg: exportTreeSVG,
        focusSelection: treeFocusSelection,
        resetView: treeResetView,
        nodeNouns: {one: 'leaf', many: 'leaves'},
        menuTargets: treeMenuTargets,
        menuSettings: () => ['tree-shape', 'tree-daylight', 'tree-layout', 'tree-show-root', 'tree-ladderize', 'tree-show-support',
            'tree-show-labels', 'tree-color-branches', 'tree-show-color-bars', 'msa-scheme'],
        menuActions: () => [
            ...(state.tree.collapsed.size > 0 ? [{label: 'Expand all clades', run: treeExpandAll}] : []),
            ...(state.tree.rootLocation !== null ? [{label: 'Restore original root', run: () => rerootTree('original')}] : []),
        ],
        updateSelectionControls: selectedCount => {
            document.getElementById('focus-selection').disabled = selectedCount === 0;
            updateTreeRootControls();
            updateTreeSwapControl();
        },
    };
