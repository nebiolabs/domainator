    // ---- The canvas's right-click menu ----
    //
    // Selection commands, then what can be done with the thing under the pointer, then view
    // settings, then the view. The open view says what is under the pointer (menuTargets), which
    // View Settings controls to offer (menuSettings) and what commands to add (menuActions).
    //
    // A command is {label, run}, and optionally disabled, title (its tooltip), checked (for a
    // setting), or value and options (the commands of a side menu, in place of run). A target is
    // {title, noun, nodes, actions}: what it is, its node indices, and the commands only it has.

    // How long the pointer rests on a command before the side menu opens or closes, so that it
    // can cross other commands on its way there.
    const SUBMENU_DELAY_MS = 220;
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
        closeViewSubmenu();
        const menu = document.getElementById('view-menu');
        menu.hidden = true;
        menu.textContent = '';
    }

    function closeViewSubmenu() {
        clearTimeout(state.viewSubmenuTimer);
        const submenu = document.getElementById('view-submenu');
        submenu.hidden = true;
        submenu.textContent = '';
        document.querySelector('#view-menu [aria-expanded="true"]')?.setAttribute('aria-expanded', 'false');
    }

    // Opens the side menu of a command that has options, beside its button.
    function openViewSubmenu(button, {label, options}) {
        closeViewSubmenu();
        const submenu = document.getElementById('view-submenu');
        submenu.replaceChildren(...options.map(option => menuButton(option, 'menuitemradio')));
        submenu.setAttribute('aria-label', label);
        submenu.hidden = false;
        button.setAttribute('aria-expanded', 'true');
        const menuRect = document.getElementById('view-menu').getBoundingClientRect();
        const overlap = 4;
        const right = menuRect.right - overlap;
        placeMenu(submenu, right + submenu.offsetWidth <= window.innerWidth - 8 ? right : menuRect.left - submenu.offsetWidth + overlap,
            button.getBoundingClientRect().top - 6);
    }

    // Shows a menu with its corner at a point, moved as far as it must be to fit in the window.
    function placeMenu(menu, left, top) {
        menu.style.left = Math.max(8, Math.min(left, window.innerWidth - menu.offsetWidth - 8)) + 'px';
        menu.style.top = Math.max(8, Math.min(top, window.innerHeight - menu.offsetHeight - 8)) + 'px';
        menu.scrollTop = 0;
    }

    function menuButton(command, role) {
        const {label, run, disabled, title, checked, value, options} = command;
        const button = document.createElement('button');
        button.type = 'button';
        button.setAttribute('role', role);
        button.disabled = Boolean(disabled);
        button.title = title || '';
        const text = document.createElement('span');
        text.className = 'menu-label';
        text.textContent = label;
        button.append(text);
        if (checked !== undefined) { button.setAttribute('aria-checked', String(checked)); }
        if (options) {
            const current = document.createElement('span');
            current.className = 'menu-value';
            current.textContent = value;
            button.append(current);
            button.setAttribute('aria-haspopup', 'menu');
            button.setAttribute('aria-expanded', 'false');
            button.addEventListener('click', event => {
                openViewSubmenu(button, command);
                // A click from the keyboard has no pointer to go on with.
                if (event.detail === 0) { moveMenuFocus(document.getElementById('view-submenu'), 'first'); }
            });
        } else {
            button.addEventListener('click', () => {
                closeViewMenu();
                run();
            });
        }
        if (role !== 'menuitemradio') {
            button.addEventListener('pointerenter', () => {
                clearTimeout(state.viewSubmenuTimer);
                if (button.getAttribute('aria-expanded') === 'true') { return; }
                state.viewSubmenuTimer = setTimeout(() => {
                    if (options) { openViewSubmenu(button, command); } else { closeViewSubmenu(); }
                }, SUBMENU_DELAY_MS);
            });
        }
        return button;
    }

    // The command for a View Settings control, with the control's own label, choices and state, or
    // null while View Settings does not show it.
    function menuSetting(id) {
        const control = document.getElementById(id);
        if (control.closest('[hidden]')) { return null; }
        const change = () => control.dispatchEvent(new Event('change', {bubbles: true}));
        const base = {disabled: control.disabled, title: control.title || control.closest('.control')?.title};
        if (control.tagName === 'BUTTON') {
            const [label] = control.textContent.split(':');
            const pressed = control.getAttribute('aria-pressed');
            return {...base, label, run: () => control.click(), ...(pressed === null ? {} : {checked: pressed === 'true'})};
        }
        const label = control.labels[0].textContent.trim();
        if (control.tagName === 'SELECT') {
            return {
                ...base, label, value: control.selectedOptions[0].textContent,
                options: Array.from(control.options, option => ({
                    label: option.textContent, checked: option.selected,
                    run: () => {
                        if (control.value !== option.value) {
                            control.value = option.value;
                            change();
                        }
                    },
                })),
            };
        }
        return {...base, label, checked: control.checked, run: () => {
            control.checked = !control.checked;
            change();
        }};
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
            {title: '', settings: true, commands: view.menuSettings().map(menuSetting).filter(setting => setting !== null)},
            {title: '', commands: [
                ...view.menuActions(),
                {label: 'Reset view', run: () => view.resetView()},
                {label: 'Export view PNG', run: () => runImageExport(() => view.exportPng())},
                {label: 'Export view SVG', run: () => runImageExport(() => view.exportSvg())},
            ]},
        ].filter(({commands}) => commands.length > 0);

        closeViewMenu();
        const menu = document.getElementById('view-menu');
        menu.replaceChildren(...sections.map(({title, settings, commands}) => {
            const group = document.createElement('div');
            group.className = settings ? 'menu-section menu-settings' : 'menu-section';
            group.setAttribute('role', 'group');
            if (title !== '') {
                group.setAttribute('aria-label', title);
                const heading = document.createElement('div');
                heading.className = 'menu-title';
                heading.textContent = title;
                heading.title = title;
                group.append(heading);
            }
            group.append(...commands.map(command =>
                menuButton(command, command.checked === undefined ? 'menuitem' : 'menuitemcheckbox')));
            return group;
        }));
        hideViewTip();
        menu.hidden = false;
        placeMenu(menu, event.clientX, event.clientY);
        menu.dataset.canvasTop = String(view.canvas.getBoundingClientRect().top);
        // The menu itself, not its first command, so that a stray Enter runs nothing.
        menu.focus({preventScroll: true});
    }

    function setupViewMenu() {
        const menu = document.getElementById('view-menu');
        const submenu = document.getElementById('view-submenu');
        ['cluster-view', 'tree-canvas', 'msa-canvas', 'projection-canvas'].forEach(id => {
            document.getElementById(id).addEventListener('contextmenu', event => {
                if (!state.bundle) { return; }
                event.preventDefault();
                openViewMenu(event);
            });
        });
        [menu, submenu].forEach(element => element.addEventListener('contextmenu', event => event.preventDefault()));
        submenu.addEventListener('pointerenter', () => clearTimeout(state.viewSubmenuTimer));
        menu.addEventListener('scroll', closeViewSubmenu);
        // Captured, and before the page acts on them: anything done outside the menu closes it.
        ['pointerdown', 'wheel'].forEach(type => {
            window.addEventListener(type, event => {
                if (viewMenuIsOpen() && !menu.contains(event.target) && !submenu.contains(event.target)) { closeViewMenu(); }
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
            const inSubmenu = submenu.contains(document.activeElement);
            const opener = menu.querySelector('[aria-expanded="true"]');
            if (opener && (event.key === 'Escape' || (event.key === 'ArrowLeft' && inSubmenu))) {
                event.preventDefault();
                closeViewSubmenu();
                opener.focus({preventScroll: true});
            } else if (event.key === 'ArrowRight' && !inSubmenu && document.activeElement?.getAttribute('aria-haspopup') === 'menu') {
                event.preventDefault();
                document.activeElement.click();
            } else if (event.key === 'Escape' || event.key === 'Tab') {
                event.preventDefault();
                closeViewMenu();
            } else if (Object.hasOwn(MENU_FOCUS_KEYS, event.key)) {
                event.preventDefault();
                moveMenuFocus(inSubmenu ? submenu : menu, MENU_FOCUS_KEYS[event.key]);
            }
        });
    }
