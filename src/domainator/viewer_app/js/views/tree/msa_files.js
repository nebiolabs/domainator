    // ---- Tree view: alignment files ----
    //
    // Aligned FASTA (also A2M and A3M), Clustal, Stockholm, PHYLIP and NEXUS alignments, read as
    // {entries, sequences, length, alphabet, notes}, where an entry is the names a sequence may go
    // by (see matchNodeNames), and then put beside the open tree.

    const ALIGNMENT_FIRST_NOTE = 'The file has more than one alignment; this is the first.';

    // `text` as an alignment, or null if it is not in one of the formats (NEXUS aside, which
    // can also hold a tree; see parseNexus).
    function parseAlignment(text) {
        const firstLine = text.split(/[\r\n]/, 1)[0];
        if (text.startsWith('>')) { return fastaAlignment(text); }
        if (/^# STOCKHOLM/i.test(firstLine)) { return stockholmAlignment(text); }
        if (/^CLUSTAL/i.test(firstLine) || /multiple sequence alignment/i.test(firstLine)) { return clustalAlignment(text); }
        if (/^\d+[ \t]+\d+([ \t]+[a-z]+)?\s*$/i.test(firstLine)) { return phylipAlignment(text); }
        return null;
    }

    function finishAlignment(entries, sequences, alphabet = null, notes = []) {
        if (sequences.length === 0) { throw new Error('the alignment has no sequences'); }
        sequences = sequences.map(sequence => sequence.replace(/[~_]/g, '-'));
        const lengths = sequences.map(sequence => sequence.length);
        const shortest = lengths.reduce((least, length) => Math.min(least, length));
        const longest = lengths.reduce((most, length) => Math.max(most, length));
        if (shortest !== longest) {
            throw new Error('its sequences are not all the same length (' + shortest.toLocaleString() + ' to ' +
                longest.toLocaleString() + '), so they are not an alignment');
        }
        if (longest === 0) { throw new Error('the alignment\'s sequences are empty'); }
        return {entries, sequences, length: longest, alphabet: alphabet || guessAlphabet(sequences), notes};
    }

    // As build_tree's: nucleotide when at least 90% of the residues are A, C, G, T, U or N.
    function guessAlphabet(sequences) {
        let residues = 0;
        let nucleotides = 0;
        sequences.forEach(sequence => {
            residues += sequence.length - (sequence.match(/[-.?]/g) || []).length;
            nucleotides += (sequence.match(/[ACGTUN]/gi) || []).length;
        });
        return residues > 0 && nucleotides >= 0.9 * residues ? 'nucleotide' : 'protein';
    }

    function fastaAlignment(text) {
        const entries = [];
        let sequences = [];
        text.slice(1).split(/[\r\n]+>/).forEach(record => {
            const lineEnd = record.search(/[\r\n]/);
            const header = (lineEnd < 0 ? record : record.slice(0, lineEnd)).trim();
            entries.push([header, header.split(/\s/, 1)[0]]);
            sequences.push(lineEnd < 0 ? '' : record.slice(lineEnd).replace(/\s+/g, ''));
        });
        const sameLength = list => list.every(sequence => sequence.length === list[0].length);
        const notes = [];
        if (!sameLength(sequences)) {
            // A3M, and A2M without its padding, write insertions in lowercase and only in the
            // sequences that have them; without them the match columns line up.
            const matches = sequences.map(sequence => sequence.replace(/[a-z.]/g, ''));
            if (sameLength(matches) && matches[0].length > 0) {
                sequences = matches;
                notes.push('Left out its insertions (the lowercase residues of an A2M or A3M file).');
            }
        }
        return finishAlignment(entries, sequences, null, notes);
    }

    // Lines of a name and part of its sequence, in blocks: {entries, sequences}.
    function blockSequences(lines) {
        const parts = new Map();
        lines.forEach(line => {
            const [name, ...residues] = line.trim().split(/\s+/);
            if (!parts.has(name)) { parts.set(name, []); }
            parts.get(name).push(...residues);
        });
        return {entries: Array.from(parts.keys(), name => [name]), sequences: Array.from(parts.values(), list => list.join(''))};
    }

    function stockholmAlignment(text) {
        const end = text.search(/^\/\//m);
        const body = end < 0 ? text : text.slice(0, end);
        const {entries, sequences} = blockSequences(body.split(/[\r\n]+/).filter(line => line.trim() !== '' && !line.startsWith('#')));
        const more = end >= 0 && /^# STOCKHOLM/im.test(text.slice(end));
        return finishAlignment(entries, sequences, null, more ? [ALIGNMENT_FIRST_NOTE] : []);
    }

    function clustalAlignment(text) {
        // Conservation lines start with a space, and a line may end with a residue count.
        const lines = text.split(/[\r\n]+/).slice(1).filter(line => /^\S/.test(line)).map(line => line.replace(/\s+\d+\s*$/, ''));
        const {entries, sequences} = blockSequences(lines);
        return finishAlignment(entries, sequences);
    }

    // PHYLIP does not say whether names end at a space or after ten characters, nor whether the
    // sequences are interleaved, so the reading that fits the header's counts is used.
    function phylipAlignment(text) {
        const lines = text.split(/[\r\n]+/).filter(line => line.trim() !== '');
        const [count, length] = lines.shift().trim().split(/\s+/).map(Number);
        const residues = part => part.replace(/\s+/g, '');
        const splitters = [
            line => {
                const match = line.match(/^\s*(\S+)(.*)$/);
                return [match[1], residues(match[2])];
            },
            line => [line.slice(0, 10).trim(), residues(line.slice(10))],
        ];
        const layouts = [
            split => {  // sequential: each sequence runs on until it is complete
                const names = [];
                const sequences = [];
                lines.forEach(line => {
                    const last = sequences.length - 1;
                    if (last >= 0 && sequences[last].length < length) {
                        sequences[last] += residues(line);
                    } else {
                        const [name, sequence] = split(line);
                        names.push(name);
                        sequences.push(sequence);
                    }
                });
                return {names, sequences};
            },
            split => {  // interleaved: names in the first block only
                const names = [];
                const parts = [];
                lines.forEach((line, i) => {
                    if (i < count) {
                        const [name, sequence] = split(line);
                        names.push(name);
                        parts.push([sequence]);
                    } else {
                        parts[i % count].push(residues(line));
                    }
                });
                return {names, sequences: parts.map(list => list.join(''))};
            },
        ];
        for (const split of splitters) {
            for (const layout of layouts) {
                const {names, sequences} = layout(split);
                if (sequences.length === count && sequences.every(sequence => sequence.length === length)) {
                    return finishAlignment(names.map(name => [name]), sequences);
                }
            }
        }
        throw new Error('it does not hold ' + count.toLocaleString() + ' sequences of length ' + length.toLocaleString() +
            ', as its first line says (only one alignment per PHYLIP file is read)');
    }

    // The alignment in a NEXUS block's DIMENSIONS, FORMAT and MATRIX commands.
    function nexusAlignment({dimensions, format, matrix}) {
        const setting = (text, name) => {
            const match = text.match(new RegExp('\\b' + name + '\\s*=\\s*(\\S+)', 'i'));
            return match ? match[1].replace(/^["']|["']$/g, '') : null;
        };
        const nchar = Number(setting(dimensions, 'nchar')) || 0;
        const interleaved = /\binterleave\b(?!\s*=\s*no)/i.test(format);
        // Ambiguous sites, {AG} or (AG), take one column.
        const text = matrix.replace(/\{[^}]*\}|\([^)]*\)/g, '?');
        const parts = new Map();
        const append = (name, residues) => { parts.set(name, (parts.get(name) || '') + residues); };
        if (interleaved || nchar === 0) {
            text.split(/[\r\n]+/).forEach(line => {
                const [name, ...residues] = nexusTokens(line);
                if (name !== undefined) { append(name, residues.join('')); }
            });
        } else {
            let name = null;
            nexusTokens(text).forEach(token => {
                if (name === null) {
                    name = token;
                    append(name, '');
                } else {
                    append(name, token);
                    if (parts.get(name).length >= nchar) { name = null; }
                }
            });
        }
        let sequences = Array.from(parts.values());
        const gap = setting(format, 'gap');
        const match = setting(format, 'matchchar');
        if (match) {
            const first = sequences[0];
            sequences = sequences.map((sequence, i) => i === 0 ? sequence
                : Array.from(sequence, (letter, column) => letter === match ? first[column] : letter).join(''));
        }
        if (gap && gap !== '-') { sequences = sequences.map(sequence => sequence.replaceAll(gap, '-')); }
        const type = (setting(format, 'datatype') || '').toLowerCase();
        const alphabet = ['dna', 'rna', 'nucleotide'].includes(type) ? 'nucleotide' : type === 'protein' ? 'protein' : null;
        return finishAlignment(Array.from(parts.keys(), name => [name]), sequences, alphabet);
    }

    // Puts the alignment beside the open tree, in place of any it has, and returns a note on what
    // it did.
    function attachAlignment(alignment, fileName) {
        if (!state.bundle || state.activeViewName !== 'tree') {
            throw new Error('an alignment is shown beside a tree, so open its tree first, or choose both together');
        }
        const ids = state.bundle.nodes;
        const {nodes, loose, repeated} = matchNodeNames(alignment.entries, ids);
        const matched = nodes.filter(node => node >= 0).length;
        if (matched === 0) {
            throw new Error('none of its sequences has the name of a leaf (the leaves are like "' + ids[0] +
                '", and its first sequence is "' + alignment.entries[0][0] + '")');
        }
        if (repeated.length > 0) {
            throw new Error('it has more than one sequence named ' + alignment.entries[repeated[0]][0]);
        }
        const sequences = new Array(ids.length).fill(null);
        nodes.forEach((node, entry) => { if (node >= 0) { sequences[node] = alignment.sequences[entry]; } });

        const tree = state.tree;
        tree.msa = {alphabet: alignment.alphabet, length: alignment.length, sequences};
        tree.view.msa = tree.msa;  // the bundle's view, which a session saves
        tree.msaConsensus = null;
        tree.cladeConsensus = new Map();
        tree.msaScrollX = 0;
        updateTreeShapeControls();
        renderTreeView();

        const missing = ids.length - matched;
        const extra = alignment.entries.length - matched;
        return 'Aligned ' + matched.toLocaleString() + ' of ' + ids.length.toLocaleString() + ' leaves from ' + fileName + ' (' +
            alignment.length.toLocaleString() + ' columns).' + looseMatchNote(loose) +
            (missing > 0 ? ' Leaves with no sequence: ' + missing.toLocaleString() + ', for example ' + ids[sequences.indexOf(null)] + '.' : '') +
            (extra > 0 ? ' Left out ' + extra.toLocaleString() + ' sequence(s) that are not leaves, for example ' +
                alignment.entries[nodes.indexOf(-1)][0] + '.' : '') +
            alignment.notes.map(note => ' ' + note).join('') +
            (treeShape() === 'rectangular' ? '' : ' It shows in the rectangular tree layout.');
    }
