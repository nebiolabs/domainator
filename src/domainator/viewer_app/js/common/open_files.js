    // ---- Opening files ----
    //
    // The file picker and drag and drop take any file the viewer reads, several at once, and
    // tell what each is from its contents: a bundle or a tree replaces what is open, and an
    // alignment or an annotation table is added to it.

    // Extensions whose files are tables whatever their first line looks like.
    const TABLE_EXTENSIONS = new Set(['tsv', 'csv', 'tab']);
    const NEWICK_EXTENSIONS = new Set(['nwk', 'newick', 'tree', 'tre', 'treefile', 'contree', 'nhx', 'nh']);

    // The file's text, decompressed if it is gzipped (recognized by its first bytes).
    async function readFileText(file) {
        const start = new Uint8Array(await file.slice(0, 4).arrayBuffer());
        const startsWith = (...bytes) => bytes.every((byte, i) => start[i] === byte);
        if (startsWith(0x1f, 0x8b)) {
            if (!browserSupportsBundleLoading()) {
                throw new Error('this browser cannot decompress gzipped files');
            }
            return new Response(file.stream().pipeThrough(new DecompressionStream('gzip'))).text();
        }
        if (startsWith(0x89, 0x48, 0x44, 0x46)) {
            throw new Error('this is an hdf5 file; make a page from a matrix with domainator build_ssn, build_tree or build_projection');
        }
        if (startsWith(0x50, 0x4b, 0x03, 0x04)) {
            throw new Error('this is a zip archive or an Excel workbook; save a workbook\'s sheet as CSV or tab-separated text');
        }
        // Excel's "Unicode Text" is UTF-16.
        if (startsWith(0xff, 0xfe)) {
            return new TextDecoder('utf-16le').decode(await file.arrayBuffer());
        }
        return file.text();
    }

    // A file name in parts: "x.nwk.gz" is {base: 'x', extension: 'nwk'}.
    function splitFileName(fileName) {
        const name = fileName.replace(/\.gz$/i, '');
        const dot = name.lastIndexOf('.');
        return dot > 0
            ? {base: name.slice(0, dot), extension: name.slice(dot + 1).toLowerCase()}
            : {base: name, extension: ''};
    }

    // What a file holds: {bundle} or {tree, alignment} to open, or {alignment} or {table} to
    // add to what is open.
    function parseDataText(text, fileName) {
        const {extension} = splitFileName(fileName);
        text = text.replace(/^\ufeff/, '');
        const body = text.trimStart();
        if (body === '') {
            throw new Error('the file is empty');
        }
        if (!TABLE_EXTENSIONS.has(extension)) {
            if (body.startsWith('{')) { return {bundle: JSON.parse(body)}; }
            if (/^#NEXUS/i.test(body)) { return parseNexus(body); }
            if (body.startsWith('<')) { return {tree: parseTreeXml(body)}; }
            const alignment = parseAlignment(body);
            if (alignment) { return {alignment}; }
            if (/^[([]/.test(body) || NEWICK_EXTENSIONS.has(extension)) { return {tree: parseNewick(body)}; }
        }
        const table = parseTable(text);
        if (table) { return {table}; }
        throw new Error('not a kind of file the viewer reads');
    }

    // Opens `files`. Every file is read before anything changes, so one that cannot be read
    // leaves the page as it was.
    async function openFiles(files) {
        files = Array.from(files);
        if (files.length === 0) { return; }
        finishMetadataCellEdit(true);
        setStatus('Reading ' + files.map(file => file.name).join(', ') + '...');
        try {
            const opened = [];
            for (const file of files) {
                try {
                    opened.push({name: file.name, ...parseDataText(await readFileText(file), file.name)});
                } catch (error) {
                    throw new Error(file.name + ': ' + error.message);
                }
            }
            const documents = opened.filter(item => item.bundle || item.tree);
            const alignments = opened.filter(item => item.alignment && !item.tree);
            if (documents.length > 1) {
                throw new Error('choose one tree or bundle at a time, not ' + documents.map(item => item.name).join(' and '));
            }
            if (alignments.length > 1) {
                throw new Error('choose one alignment at a time, not ' + alignments.map(item => item.name).join(' and '));
            }
            const notes = [];
            if (documents.length === 1) {
                const item = documents[0];
                try {
                    installBundle(item.bundle || treeBundle(item.tree, splitFileName(item.name).base));
                } catch (error) {
                    throw new Error(item.name + ': ' + error.message);
                }
                notes.push(document.getElementById('bundle-status').textContent, ...(item.tree ? item.tree.notes : []));
                // A NEXUS file's own alignment, unless one was chosen along with it.
                if (item.tree && item.alignment && alignments.length === 0) { alignments.push(item); }
            }
            const add = (item, action) => {
                try {
                    notes.push(action());
                } catch (error) {
                    console.error(error);
                    notes.push('Could not add ' + item.name + ': ' + error.message);
                }
            };
            alignments.forEach(item => add(item, () => attachAlignment(item.alignment, item.name)));
            opened.filter(item => item.table).forEach(item => add(item, () => attachTable(item.table, item.name)));
            setStatus(notes.join(' '));
        } catch (error) {
            console.error(error);
            setStatus('Could not open ' + error.message);
        }
    }

    function setupFileOpening() {
        const input = document.getElementById('bundle-file');
        // Cleared first, so choosing the same file again (after editing it) opens it again.
        input.addEventListener('click', () => { input.value = ''; });
        input.addEventListener('change', () => openFiles(input.files));

        const holdsFiles = event => Array.from(event.dataTransfer?.types || []).includes('Files');
        const highlight = on => document.body.classList.toggle('dropping-files', on);
        window.addEventListener('dragover', event => {
            if (!holdsFiles(event)) { return; }
            event.preventDefault();
            highlight(true);
        });
        window.addEventListener('dragleave', event => {
            if (event.relatedTarget === null) { highlight(false); }
        });
        window.addEventListener('drop', event => {
            if (!holdsFiles(event)) { return; }
            event.preventDefault();
            highlight(false);
            openFiles(event.dataTransfer.files);
        });
    }

    // ---- Matching a file's names to the nodes ----

    // Tree programs replace characters in names, so names that differ only in which
    // non-alphanumeric characters they have can be the same one.
    function looseName(name) {
        return name.replace(/[^\p{L}\p{N}]/gu, '_');
    }

    // The node each entry names, where an entry is the names it may go by, best first. Exact
    // matches come first; what is left is matched by looseName where that is unambiguous.
    // Returns {nodes: a node index or -1 for each entry, loose: how many matched loosely,
    // repeated: entries that name a node an earlier entry has}.
    function matchNodeNames(entries, ids) {
        const nodes = new Array(entries.length).fill(-1);
        const repeated = [];
        const indexById = new Map(ids.map((id, index) => [String(id), index]));
        const taken = new Set();
        entries.forEach((names, entry) => {
            const name = names.find(candidate => indexById.has(candidate));
            if (name === undefined) { return; }
            const node = indexById.get(name);
            if (taken.has(node)) {
                repeated.push(entry);
                return;
            }
            taken.add(node);
            nodes[entry] = node;
        });

        // key -> what has it, or -1 when several do.
        const collect = (map, key, value) => map.set(key, map.has(key) && map.get(key) !== value ? -1 : value);
        const nodeByKey = new Map();
        ids.forEach((id, node) => { if (!taken.has(node)) { collect(nodeByKey, looseName(String(id)), node); } });
        const skipped = new Set(repeated);
        const entryByKey = new Map();
        entries.forEach((names, entry) => {
            if (nodes[entry] < 0 && !skipped.has(entry)) {
                names.forEach(name => collect(entryByKey, looseName(name), entry));
            }
        });
        let loose = 0;
        entryByKey.forEach((entry, key) => {
            const node = nodeByKey.get(key) ?? -1;
            if (entry < 0 || node < 0 || nodes[entry] >= 0 || taken.has(node)) { return; }
            taken.add(node);
            nodes[entry] = node;
            loose += 1;
        });
        return {nodes, loose, repeated};
    }

    function looseMatchNote(count) {
        return count > 0 ? ' Matched ' + count.toLocaleString() + ' name(s) that differ only in punctuation.' : '';
    }
