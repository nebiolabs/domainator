    // ---- Annotation tables ----
    //
    // A table's columns become metadata columns of the nodes its first column names, with the
    // types build_ssn, build_tree and build_projection --metadata would give them
    // (viewer_bundle.py).

    // The spellings of a missing value that pandas reads as one.
    const TABLE_MISSING = new Set(['', '#N/A', '#N/A N/A', '#NA', '-NaN', '-nan', '<NA>', 'N/A', 'NA', 'NULL', 'NaN', 'None',
        'n/a', 'nan', 'null']);
    const TABLE_NUMBER = /^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/;

    // Delimited text as rows of cells. A cell may be quoted with double quotes, and then hold
    // delimiters, line breaks and doubled quotes.
    function parseDelimited(text, delimiter) {
        const rows = [];
        let row = [];
        let i = 0;
        while (i < text.length) {
            let cell = '';
            if (text[i] === '"') {
                i += 1;
                for (;;) {
                    const end = text.indexOf('"', i);
                    if (end < 0) { throw new Error('a quoted cell is never closed'); }
                    cell += text.slice(i, end);
                    i = end + 1;
                    if (text[i] !== '"') { break; }
                    cell += '"';
                    i += 1;
                }
            }
            const start = i;
            while (i < text.length && text[i] !== delimiter && text[i] !== '\n' && text[i] !== '\r') { i += 1; }
            row.push((cell + text.slice(start, i)).trim());
            if (text[i] === delimiter) {
                i += 1;
                if (i < text.length) { continue; }
                row.push('');
            }
            if (text[i] === '\r' && text[i + 1] === '\n') { i += 1; }
            i += 1;
            if (row.length > 1 || row[0] !== '') { rows.push(row); }
            row = [];
        }
        return rows;
    }

    // {header, rows} of a tab-, comma- or semicolon-separated table, or null for text that is
    // not one.
    function parseTable(text) {
        const firstLine = text.trimStart().split(/[\r\n]/, 1)[0];
        const count = delimiter => firstLine.split(delimiter).length - 1;
        const delimiter = count('\t') > 0 ? '\t' : count(';') > count(',') ? ';' : ',';
        if (count(delimiter) === 0) { return null; }
        const rows = parseDelimited(text, delimiter);
        const header = rows.shift();
        // R's write.table leaves the row names' column out of the header.
        if (rows.length > 0 && rows.every(row => row.length === header.length + 1) && rows.some(row => row[header.length] !== '')) {
            header.unshift('');
        }
        rows.forEach(row => { while (row.length > header.length && row[row.length - 1] === '') { row.pop(); } });
        const widest = rows.reduce((width, row) => Math.max(width, row.length), 0);
        if (widest > header.length) {
            throw new Error('a row has ' + widest + ' cells, but the header has ' + header.length);
        }
        rows.forEach(row => { while (row.length < header.length) { row.push(''); } });
        return {header, rows};
    }

    // {type, values} of a column's cells: int or float when every value is a number, else str.
    function typedColumn(cells) {
        const values = cells.map(cell => TABLE_MISSING.has(cell) ? null : cell);
        const present = values.filter(value => value !== null);
        // An integer a double cannot hold is an identifier, and stays text.
        const numeric = present.length > 0 && present.every(value => TABLE_NUMBER.test(value) && Number.isFinite(Number(value)) &&
            (Number.isSafeInteger(Number(value)) || !/^[+-]?\d+$/.test(value)));
        if (!numeric) { return {type: 'str', values}; }
        return {
            type: present.every(value => Number.isInteger(Number(value))) ? 'int' : 'float',
            values: values.map(value => value === null ? null : Number(value)),
        };
    }

    // Which node each row is about: the first column's names, or if none of them is a node's,
    // those of the column naming the most nodes.
    function tableKeyColumn(table, ids) {
        const matchColumn = column => {
            const match = matchNodeNames(table.rows.map(row => [row[column]]), ids);
            return {column, ...match, matched: match.nodes.filter(node => node >= 0).length};
        };
        let best = matchColumn(0);
        if (best.matched === 0) {
            for (let column = 1; column < table.header.length; column++) {
                const other = matchColumn(column);
                if (other.matched > best.matched) { best = other; }
            }
        }
        return best;
    }

    // Names for the table's columns: blank ones get their number, and repeated ones a suffix.
    // `node_id` is the metadata table's own first column.
    function tableColumnNames(header, keyColumn) {
        const used = new Set(['node_id']);
        return header.map((name, column) => {
            if (column === keyColumn) { return null; }
            const base = name || 'column_' + (column + 1);
            let unique = base;
            for (let n = 2; used.has(unique); n++) { unique = base + '_' + n; }
            used.add(unique);
            return unique;
        });
    }

    // Adds the table to the open nodes' metadata and returns a note on what it did. A column
    // the metadata already has takes the table's values for the nodes the table lists, and
    // keeps its values for the others.
    function attachTable(table, fileName) {
        if (!state.bundle) {
            throw new Error('an annotation table describes what is open, so open a tree or a bundle first, or choose both together');
        }
        const ids = viewerNodeIds();
        const noun = state.activeViewName === 'tree' ? 'leaves' : 'nodes';
        // Without a header, the first row is one of the nodes.
        if (table.rows.length === 0 || ids.some(id => String(id) === table.header[0])) {
            table = {header: table.header.map(() => ''), rows: [table.header, ...table.rows]};
        }
        const key = tableKeyColumn(table, ids);
        if (key.matched === 0) {
            throw new Error('none of its names is one of the ' + noun + ' (they are like "' + ids[0] +
                '", and its first column has "' + table.rows[0][0] + '")');
        }
        const names = tableColumnNames(table.header, key.column);
        const columns = [];
        names.forEach((name, column) => {
            if (name === null) { return; }
            const typed = typedColumn(table.rows.map(row => row[column]));
            const incoming = new Map();
            key.nodes.forEach((node, row) => { if (node >= 0) { incoming.set(node, typed.values[row]); } });
            columns.push({name, incoming, type: typed.type});
        });

        const replaced = columns.filter(({name, incoming}) => metadataColumn(name) && Array.from(incoming).some(([node, value]) => {
            const current = metadataValue(node, name);
            return current !== null && current !== '' && String(current) !== String(value ?? '');
        }));
        if (replaced.length > 0 && !window.confirm('Replace values in ' + replaced.map(({name}) => '"' + name + '"').join(', ') +
                ' with those in ' + fileName + '?\n\nThe metadata table already has columns with these names, and the values they ' +
                'have now for the ' + noun + ' in the file will be lost.')) {
            throw new Error('canceled, so nothing in the table changed');
        }

        let added = 0;
        columns.forEach(({name, incoming, type}) => {
            let index = state.metadataColumnIndexByName.get(name);
            if (index === undefined) {
                index = state.metadataColumns.length;
                state.metadataColumns.push({name, type, origin: 'viewer'});
                state.metadataByNodeIndex.forEach(row => { row.push(null); });
                added += 1;
            }
            incoming.forEach((value, node) => { state.metadataByNodeIndex[node][index] = value; });
            // A column that now mixes text and numbers holds text.
            const values = state.metadataByNodeIndex.map(row => row[index]).filter(value => value !== null);
            const numeric = values.length > 0 && values.every(value => typeof value === 'number');
            state.metadataColumns[index].type = !numeric ? 'str' : values.every(Number.isInteger) ? 'int' : 'float';
            if (!numeric) {
                state.metadataByNodeIndex.forEach(row => { row[index] = row[index] === null ? null : String(row[index]); });
            }
        });
        refreshAfterMetadataEdit({columnsChanged: true});

        const updated = columns.length - added;
        const unmatched = key.nodes.filter(node => node < 0).length - key.repeated.length;
        return 'Annotated ' + key.matched.toLocaleString() + ' of ' + ids.length.toLocaleString() + ' ' + noun + ' from ' + fileName +
            ': ' + [added > 0 ? added + ' column(s) added' : '', updated > 0 ? updated + ' updated' : ''].filter(Boolean).join(', ') + '.' +
            (key.column > 0 ? ' Names are from its column "' + (table.header[key.column] || key.column + 1) + '".' : '') +
            looseMatchNote(key.loose) +
            (unmatched > 0 ? ' Left out ' + unmatched.toLocaleString() + ' row(s) for other names.' : '') +
            (key.repeated.length > 0 ? ' Kept the first row of names listed more than once.' : '');
    }
