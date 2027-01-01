    // ---- Tree view: tree files ----
    //
    // Newick (with NHX or BEAST/FigTree comments), NEXUS, phyloXML and NeXML files, read into the
    // bundle build_tree --newick makes. A reader fills in the tree's nodes in preorder
    // (newTreeNodes), and finishTree checks them and makes the view's arrays.

    // Comment keys that give a branch's support: NHX's B, and those of BEAST, MrBayes and others.
    const TREE_SUPPORT_KEYS = ['B', 'posterior', 'prob', 'bootstrap', 'support'];
    // Metadata column names for NHX's one-letter keys.
    const NHX_COLUMN_NAMES = {S: 'species', T: 'taxonomy_id', E: 'EC', AC: 'accession', GN: 'gene'};

    // Parallel arrays over the nodes: length is null where the file gives none, support is null
    // or a number, and annotations is a Map of column name to text.
    function newTreeNodes() {
        return {parent: [], length: [], name: [], support: [], annotations: []};
    }

    function addTreeNode(nodes, parent) {
        nodes.parent.push(parent);
        nodes.length.push(null);
        nodes.name.push(null);
        nodes.support.push(null);
        nodes.annotations.push(new Map());
        return nodes.parent.length - 1;
    }

    // {view, leafNames, metadata, notes} of a file's nodes, with the rules build_tree --newick
    // has: numeric internal labels are support values, a tree with no branch lengths at all gets
    // length 1 everywhere, and every leaf needs a name of its own.
    function finishTree(nodes, notes) {
        const count = nodes.parent.length;
        const childCount = new Int32Array(count);
        for (let node = 1; node < count; node++) { childCount[nodes.parent[node]] += 1; }
        const hasLengths = nodes.length.some((length, node) => node > 0 && length !== null);
        const view = {
            parent: nodes.parent,
            length: nodes.length.map((length, node) => node === 0 ? 0 : hasLengths ? length ?? 0 : 1),
            label: new Array(count).fill(null),
            support: new Array(count).fill(null),
            leaf_nodes: [],
            msa: null,
        };
        if (view.length.some(length => !Number.isFinite(length))) {
            throw new Error('a branch length is not a number');
        }
        for (let node = 0; node < count; node++) {
            if (childCount[node] === 0) {
                view.leaf_nodes.push(node);
                continue;
            }
            const name = nodes.name[node] || null;
            const isNumber = name !== null && TABLE_NUMBER.test(name);
            view.label[node] = isNumber ? null : name;
            view.support[node] = isNumber ? Number(name) : nodes.support[node];
        }

        const leafNames = view.leaf_nodes.map(node => nodes.name[node] || '');
        const unnamed = leafNames.filter(name => name === '').length;
        if (unnamed > 0) {
            throw new Error('every leaf of the tree needs a name, and ' + unnamed.toLocaleString() + ' have none');
        }
        const seen = new Set();
        const repeated = new Set();
        leafNames.forEach(name => { if (seen.has(name)) { repeated.add(name); } seen.add(name); });
        if (repeated.size > 0) {
            throw new Error('leaf names must be unique; repeated: ' + Array.from(repeated).slice(0, 10).join(', '));
        }

        // What the file says about its leaves becomes metadata columns.
        const columnNames = new Set();
        view.leaf_nodes.forEach(node => nodes.annotations[node].forEach((_, key) => columnNames.add(key)));
        const columns = [];
        const rows = leafNames.map(() => []);
        columnNames.forEach(key => {
            const {type, values} = typedColumn(view.leaf_nodes.map(node => nodes.annotations[node].get(key) ?? ''));
            columns.push({name: key === 'node_id' ? 'node_id_2' : key, type});
            rows.forEach((row, leaf) => { row.push(values[leaf]); });
        });
        return {view, leafNames, metadata: {columns, rows}, notes};
    }

    // The bundle that opens the tree, as build_tree --dvb_out would write it.
    function treeBundle(tree, name) {
        return {
            format: VIEWER_BUNDLE_FORMAT,
            version: VIEWER_BUNDLE_VERSION,
            name,
            domainator_version: DOMAINATOR_VERSION,
            nodes: tree.leafNames,
            metadata: tree.metadata,
            defaults: {color_by: null, label_by: null, categorical_columns: []},
            views: {tree: tree.view},
        };
    }

    // ---- Newick ----

    // Stores what a bracketed Newick comment says about `node`: NHX ([&&NHX:S=human:B=100]),
    // BEAST and FigTree ([&posterior=0.98,height=1.2]), or a bare support value ([98]).
    function readNewickComment(nodes, node, comment) {
        const text = comment.trim();
        if (TABLE_NUMBER.test(text)) {
            nodes.support[node] ??= Number(text);
            return;
        }
        const pairs = [];
        if (text.startsWith('&&NHX')) {
            text.split(':').slice(1).forEach(part => {
                const equals = part.indexOf('=');
                if (equals > 0) { pairs.push([part.slice(0, equals), part.slice(equals + 1), true]); }
            });
        } else if (text.startsWith('&')) {
            for (const match of text.slice(1).matchAll(/([^=,{}]+)=(\{[^}]*\}|"[^"]*"|'[^']*'|[^,]*)/g)) {
                pairs.push([match[1], match[2].replace(/^(["'])(.*)\1$/, '$2'), false]);
            }
        }
        pairs.forEach(([rawKey, rawValue, nhx]) => {
            const key = rawKey.trim();
            const value = rawValue.trim();
            if (TREE_SUPPORT_KEYS.includes(key)) {
                if (TABLE_NUMBER.test(value)) { nodes.support[node] ??= Number(value); }
            } else if (!key.startsWith('!')) {  // FigTree's own display settings
                nodes.annotations[node].set(nhx && Object.hasOwn(NHX_COLUMN_NAMES, key) ? NHX_COLUMN_NAMES[key] : key, value);
            }
        });
    }

    // The nodes of the Newick tree at the start of `text`, and where it ends. Underscores in
    // names are kept, as in the names of an alignment or a table that goes with the tree.
    function readNewick(text) {
        const nodes = newTreeNodes();
        const isParent = [];
        const label = /[^(),:;[]+/y;
        let node = addTreeNode(nodes, -1);
        let depth = 0;
        let expectLength = false;
        let i = 0;
        for (; i < text.length && text[i] !== ';'; i++) {
            const character = text[i];
            if (character === '(') {
                if (isParent[node] || nodes.name[node] !== null) { throw new Error('the Newick tree has a "(" where a "," or ")" should be'); }
                isParent[node] = true;
                node = addTreeNode(nodes, node);
                depth += 1;
            } else if (character === ',' || character === ')') {
                if (depth === 0) { throw new Error('the Newick tree\'s parentheses do not match'); }
                expectLength = false;
                if (character === ',') {
                    node = addTreeNode(nodes, nodes.parent[node]);
                } else {
                    node = nodes.parent[node];
                    depth -= 1;
                }
            } else if (character === ':') {
                expectLength = true;
            } else if (character === '[') {
                const end = text.indexOf(']', i);
                if (end < 0) { throw new Error('the Newick tree has a comment that is never closed'); }
                readNewickComment(nodes, node, text.slice(i + 1, end));
                i = end;
            } else if (!/\s/.test(character)) {
                let value;
                if ((character === "'" || character === '"') && !expectLength) {
                    value = '';
                    let start = i + 1;
                    for (;;) {
                        const end = text.indexOf(character, start);
                        if (end < 0) { throw new Error('the Newick tree has a quoted name that is never closed'); }
                        value += text.slice(start, end);
                        i = end;
                        if (text[end + 1] !== character) { break; }
                        value += character;  // a doubled quote stands for one
                        start = end + 2;
                    }
                } else {
                    label.lastIndex = i;
                    value = label.exec(text)[0];
                    i += value.length - 1;
                    value = value.trim().replace(/\s+/g, ' ');
                }
                if (expectLength) {
                    nodes.length[node] = Number(value);
                    expectLength = false;
                } else if (nodes.name[node] !== null || nodes.length[node] !== null) {
                    throw new Error('the Newick tree has unexpected text, "' + value.slice(0, 40) + '"');
                } else {
                    nodes.name[node] = value;
                }
            }
        }
        if (depth !== 0) { throw new Error('the Newick tree\'s parentheses do not match'); }
        return {nodes, end: i + 1};
    }

    const TREE_FIRST_NOTE = 'The file has more than one tree; this is the first.';

    function parseNewick(text) {
        const {nodes, end} = readNewick(text);
        return finishTree(nodes, text.indexOf('(', end) >= 0 ? [TREE_FIRST_NOTE] : []);
    }

    // ---- NEXUS ----

    // The file's commands, each ending at a semicolon that is not in a quoted name or a comment.
    function nexusCommands(text) {
        const commands = [];
        let start = 0;
        for (let i = 0; i < text.length; i++) {
            const character = text[i];
            if (character === '[') {
                const end = text.indexOf(']', i);
                if (end < 0) { throw new Error('the NEXUS file has a comment that is never closed'); }
                i = end;
            } else if (character === "'" && /[\s(,=]/.test(text[i - 1] ?? ' ')) {
                do {
                    const end = text.indexOf("'", i + 1);
                    if (end < 0) { throw new Error('the NEXUS file has a quoted name that is never closed'); }
                    i = end + 1;
                } while (text[i] === "'");
                i -= 1;
            } else if (character === ';') {
                commands.push(text.slice(start, i).replace(/^\s*(\[[^\]]*\]\s*)*/, ''));
                start = i + 1;
            }
        }
        return commands;
    }

    // Words, quoted names (without their quotes) and commas.
    function nexusTokens(text) {
        return Array.from(text.matchAll(/'((?:[^']|'')*)'|"([^"]*)"|,|[^\s,]+/g),
            match => match[1] !== undefined ? match[1].replace(/''/g, "'") : match[2] ?? match[0]);
    }

    // {tree, alignment}: the first tree of the TREES block and the first DATA or CHARACTERS
    // matrix, each only if the file has one.
    function parseNexus(text) {
        const translate = new Map();
        let block = '';
        let treeText = null;
        let trees = 0;
        let characters = {dimensions: '', format: '', matrix: null};
        for (const command of nexusCommands(text.replace(/^#NEXUS/i, ''))) {
            const word = (command.match(/^\w+/) || [''])[0].toLowerCase();
            if (word === 'begin') {
                block = (command.match(/^begin\s+(\w+)/i) || ['', ''])[1].toLowerCase();
            } else if (word === 'end' || word === 'endblock') {
                block = '';
            } else if (block === 'trees' && word === 'translate') {
                let entry = [];
                [...nexusTokens(command.replace(/\[[^\]]*\]/g, '')).slice(1), ','].forEach(token => {
                    if (token !== ',') {
                        entry.push(token);
                    } else {
                        if (entry.length > 1) { translate.set(entry[0], entry.slice(1).join(' ')); }
                        entry = [];
                    }
                });
            } else if (block === 'trees' && (word === 'tree' || word === 'utree')) {
                trees += 1;
                treeText ??= command.replace(/^u?tree\s+(\*\s*)?('(?:[^']|'')*'|[^\s=[]+)\s*(\[[^\]]*\]\s*)*=/i, '');
            } else if ((block === 'data' || block === 'characters') && characters.matrix === null &&
                    ['dimensions', 'format', 'matrix'].includes(word)) {
                characters[word] = command.slice(word.length).replace(/\[[^\]]*\]/g, '');
            }
        }

        const result = {};
        if (treeText !== null) {
            const {nodes} = readNewick(treeText);
            const parents = new Set(nodes.parent);
            nodes.name.forEach((name, node) => {
                if (!parents.has(node) && translate.has(name)) { nodes.name[node] = translate.get(name); }
            });
            result.tree = finishTree(nodes, trees > 1 ? [TREE_FIRST_NOTE] : []);
        }
        if (characters.matrix !== null && !/datatype\s*=\s*continuous/i.test(characters.format)) {
            result.alignment = nexusAlignment(characters);
        }
        if (!result.tree && !result.alignment) {
            throw new Error('the NEXUS file has no tree and no sequence matrix');
        }
        return result;
    }

    // ---- phyloXML and NeXML ----

    function xmlChildren(element, name) {
        return Array.from(element.children).filter(child => child.localName === name);
    }

    // The text of the first `path` ("taxonomy/id") under `element`, or ''.
    function xmlText(element, path) {
        let current = element;
        for (const name of path.split('/')) {
            current = xmlChildren(current, name)[0];
            if (!current) { return ''; }
        }
        return current.textContent.trim();
    }

    function parseTreeXml(text) {
        const root = new DOMParser().parseFromString(text, 'application/xml').documentElement;
        if (root.localName === 'parsererror' || root.getElementsByTagName('parsererror').length > 0) {
            throw new Error('the file is not well-formed XML');
        }
        if (root.localName === 'phyloxml') { return phyloXmlTree(root); }
        if (root.localName === 'nexml') { return neXmlTree(root); }
        throw new Error('the XML is neither phyloXML nor NeXML');
    }

    const PHYLOXML_COLUMNS = [
        ['taxonomy/scientific_name', 'scientific_name'], ['taxonomy/common_name', 'common_name'], ['taxonomy/code', 'taxonomy_code'],
        ['taxonomy/id', 'taxonomy_id'], ['sequence/name', 'sequence_name'], ['sequence/symbol', 'symbol'],
        ['sequence/accession', 'accession'],
    ];

    function phyloXmlTree(root) {
        const phylogenies = xmlChildren(root, 'phylogeny');
        const top = phylogenies.length > 0 ? xmlChildren(phylogenies[0], 'clade')[0] : undefined;
        if (!top) { throw new Error('the phyloXML file has no tree'); }
        const nodes = newTreeNodes();
        const stack = [[top, -1]];
        while (stack.length > 0) {
            const [clade, parent] = stack.pop();
            const node = addTreeNode(nodes, parent);
            const length = clade.getAttribute('branch_length') || xmlText(clade, 'branch_length');
            if (length !== '') { nodes.length[node] = Number(length); }
            const confidence = xmlText(clade, 'confidence');
            if (TABLE_NUMBER.test(confidence)) { nodes.support[node] = Number(confidence); }
            PHYLOXML_COLUMNS.forEach(([path, column]) => {
                const value = xmlText(clade, path);
                if (value !== '') { nodes.annotations[node].set(column, value); }
            });
            xmlChildren(clade, 'property').forEach(property => {
                nodes.annotations[node].set(property.getAttribute('ref') || 'property', property.textContent.trim());
            });
            const children = xmlChildren(clade, 'clade');
            nodes.name[node] = xmlText(clade, 'name') || null;
            if (nodes.name[node] === null && children.length === 0) {
                // Many phyloXML files name a leaf only by its species or sequence.
                const column = ['scientific_name', 'taxonomy_code', 'sequence_name', 'symbol', 'accession', 'taxonomy_id']
                    .find(key => nodes.annotations[node].has(key));
                nodes.name[node] = nodes.annotations[node].get(column) ?? null;
            }
            for (let i = children.length - 1; i >= 0; i--) { stack.push([children[i], node]); }
        }
        return finishTree(nodes, phylogenies.length > 1 ? [TREE_FIRST_NOTE] : []);
    }

    function neXmlTree(root) {
        const trees = xmlChildren(root, 'trees').flatMap(block => xmlChildren(block, 'tree'));
        if (trees.length === 0) { throw new Error('the NeXML file has no tree'); }
        const taxa = new Map(xmlChildren(root, 'otus').flatMap(block => xmlChildren(block, 'otu'))
            .map(otu => [otu.getAttribute('id'), otu.getAttribute('label') || otu.getAttribute('id')]));
        const elements = new Map(xmlChildren(trees[0], 'node').map(element => [element.getAttribute('id'), element]));
        // An unrooted tree's edges need not point away from one node, so they are followed from
        // the root (or, without one, any node) whichever way they are written.
        const edges = new Map(Array.from(elements.keys(), id => [id, []]));
        const targets = new Set();
        xmlChildren(trees[0], 'edge').forEach(edge => {
            const source = edge.getAttribute('source');
            const target = edge.getAttribute('target');
            if (!edges.has(source) || !edges.has(target)) { throw new Error('a NeXML edge joins a node that is not in the tree'); }
            const length = edge.getAttribute('length');
            edges.get(source).push([target, length]);
            edges.get(target).push([source, length]);
            targets.add(target);
        });
        const ids = Array.from(elements.keys());
        const top = ids.find(id => elements.get(id).getAttribute('root') === 'true') ?? ids.find(id => !targets.has(id)) ?? ids[0];
        if (top === undefined) { throw new Error('the NeXML tree has no nodes'); }
        const nodes = newTreeNodes();
        const visited = new Set([top]);
        const stack = [[top, -1, null]];
        while (stack.length > 0) {
            const [id, parent, length] = stack.pop();
            const node = addTreeNode(nodes, parent);
            if (length !== null) { nodes.length[node] = Number(length); }
            const element = elements.get(id);
            nodes.name[node] = taxa.get(element.getAttribute('otu')) || element.getAttribute('label') || null;
            edges.get(id).slice().reverse().forEach(([other, otherLength]) => {
                if (visited.has(other)) { return; }
                visited.add(other);
                stack.push([other, node, otherLength]);
            });
        }
        if (visited.size !== ids.length) { throw new Error('the NeXML tree is not connected'); }
        return finishTree(nodes, trees.length > 1 ? [TREE_FIRST_NOTE] : []);
    }
