    // ---- The canvas's right-click menu ----
    //
    // Selection commands, then what can be done with the thing under the pointer, then the view.
    // The open view says what is under the pointer (menuTargets) and adds commands of its own
    // (menuActions). A command is {label, run, disabled}, and a target is {title, noun, nodes,
    // actions}: what it is, its node indices, and the commands only it has.

    const MENU_FOCUS_KEYS = {ArrowDown: 1, ArrowUp: -1, Home: 'first', End: 'last'};

    // Moves the keyboard focus among a menu's enabled buttons: by 1 or -1, or to the 'first' or
    // 'last'. preventScroll, because scrolling closes a menu.
    function moveMenuFocus(menu, delta) {
        const items = Array.from(menu.querySelectorAll('button:not(:disabled)'));
        if (items.length === 0) { return; }
        const current = items.indexOf(document.activeElement);
        let next;
        if (delta === 'first' || (current < 0 && delta === 1)) {
            next = 0;
        } else if (delta === 'last' || current < 0) {
            next = items.length - 1;
        } else {
            next = (current + delta + items.length) % items.length;
        }
        items[next].focus({preventScroll: true});
    }

    function viewMenuIsOpen() {
        return !document.getElementById('view-menu').hidden;
    }

    function closeViewMenu() {
        const menu = document.getElementById('view-menu');
        menu.hidden = true;
        menu.textContent = '';
    }

    function countLabel(count) {
        const {one, many} = activeView().nodeNouns;
        return count.toLocaleString() + ' ' + (count === 1 ? one : many);
    }

    // Makes `nodes` the selection, in place of the current one.
    function replaceSelection(nodes) {
        state.selectedNodeIndices = new Set(nodes);
        resetMetadataPage();
        clearMetadataRowSelection();
        repaintNow();
        updateMetadataTable();
    }

    function menuTargetCommands({noun, nodes, actions}) {
        const selection = state.selectedNodeIndices;
        const chosen = nodes.filter(node => selection.has(node)).length;
        const commands = [chosen === nodes.length
            ? {label: 'Deselect ' + noun, run: () => {
                const dropped = new Set(nodes);
                replaceSelection(Array.from(selection).filter(node => !dropped.has(node)));
            }}
            : {label: 'Select ' + noun, run: () => replaceSelection([...selection, ...nodes])}];
        if (selection.size > chosen) {
            commands.push({label: 'Select only this ' + noun, run: () => replaceSelection(nodes)});
        }
        commands.push(...actions);
        if (nodes.length === 1) {
            commands.push({label: 'Copy name', run: async () => {
                try {
                    await writeTextToClipboard(String(nodeId(nodes[0])));
                    setStatus('Copied "' + nodeId(nodes[0]) + '".');
                } catch (error) {
                    setStatus('Could not copy the name: ' + error.message);
                }
            }});
        }
        return commands;
    }

    function openViewMenu(event) {
        const view = activeView();
        const count = state.selectedNodeIndices.size;
        const sections = [
            {title: '', commands: [
                {label: 'Clear selection' + (count > 0 ? ' (' + countLabel(count) + ')' : ''), disabled: count === 0,
                    run: () => replaceSelection([])},
                {label: 'Focus selection', disabled: count === 0, run: () => view.focusSelection()},
                {label: 'Invert selection', run: () => replaceSelection(
                    state.allNodeIndices.filter(node => !state.selectedNodeIndices.has(node)))},
                {label: 'Select all ' + view.nodeNouns.many, disabled: count === viewerNodeCount(),
                    run: () => replaceSelection(state.allNodeIndices)},
            ]},
            ...view.menuTargets(event).map(target => ({title: target.title, commands: menuTargetCommands(target)})),
            {title: '', commands: [
                ...view.menuActions(),
                {label: 'Reset view', run: () => view.resetView()},
                {label: 'Export view PNG', run: () => runImageExport(() => view.exportPng())},
                {label: 'Export view SVG', run: () => runImageExport(() => view.exportSvg())},
            ]},
        ];

        const menu = document.getElementById('view-menu');
        menu.replaceChildren(...sections.map(({title, commands}) => {
            const group = document.createElement('div');
            group.className = 'menu-section';
            group.setAttribute('role', 'group');
            if (title !== '') {
                group.setAttribute('aria-label', title);
                const heading = document.createElement('div');
                heading.className = 'menu-title';
                heading.textContent = title;
                heading.title = title;
                group.append(heading);
            }
            commands.forEach(({label, run, disabled}) => {
                const button = document.createElement('button');
                button.type = 'button';
                button.setAttribute('role', 'menuitem');
                button.textContent = label;
                button.disabled = Boolean(disabled);
                button.addEventListener('click', () => {
                    closeViewMenu();
                    run();
                });
                group.append(button);
            });
            return group;
        }));
        hideViewTip();
        menu.hidden = false;
        // Placed once it has a size, and kept inside the window.
        menu.style.left = Math.max(8, Math.min(event.clientX, window.innerWidth - menu.offsetWidth - 8)) + 'px';
        menu.style.top = Math.max(8, Math.min(event.clientY, window.innerHeight - menu.offsetHeight - 8)) + 'px';
        menu.scrollTop = 0;
        menu.dataset.canvasTop = String(view.canvas.getBoundingClientRect().top);
        // The menu itself, not its first command, so that a stray Enter runs nothing.
        menu.focus({preventScroll: true});
    }

    function setupViewMenu() {
        const menu = document.getElementById('view-menu');
        ['cluster-view', 'tree-canvas', 'msa-canvas', 'projection-canvas'].forEach(id => {
            document.getElementById(id).addEventListener('contextmenu', event => {
                if (!state.bundle) { return; }
                event.preventDefault();
                openViewMenu(event);
            });
        });
        menu.addEventListener('contextmenu', event => event.preventDefault());
        // Captured, and before the page acts on them: anything done outside the menu closes it.
        ['pointerdown', 'wheel'].forEach(type => {
            window.addEventListener(type, event => {
                if (viewMenuIsOpen() && !menu.contains(event.target)) { closeViewMenu(); }
            }, {capture: true, passive: true});
        });
        // A scroll event can arrive after the scroll that caused it, so what counts is whether
        // the canvas has moved from under the menu.
        window.addEventListener('scroll', () => {
            if (viewMenuIsOpen() && Math.abs(viewerCanvas().getBoundingClientRect().top - Number(menu.dataset.canvasTop)) > 1) {
                closeViewMenu();
            }
        }, {capture: true, passive: true});
        window.addEventListener('resize', closeViewMenu);
        window.addEventListener('blur', closeViewMenu);
        document.addEventListener('keydown', event => {
            if (!viewMenuIsOpen()) { return; }
            if (event.key === 'Escape' || event.key === 'Tab') {
                event.preventDefault();
                closeViewMenu();
            } else if (Object.hasOwn(MENU_FOCUS_KEYS, event.key)) {
                event.preventDefault();
                moveMenuFocus(menu, MENU_FOCUS_KEYS[event.key]);
            }
        });
    }
