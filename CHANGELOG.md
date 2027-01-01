# Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). From 1.0 on,
Domainator follows [Semantic Versioning](https://semver.org/): what stays stable is listed in
[docs/stability.md](docs/stability.md).

## Unreleased

### Added
- The Domainator Viewer draws trees in circular and unrooted layouts as well as rectangular
  (**Tree layout** in View Settings), with an equal-daylight option for unrooted trees.
  Selection, collapsing, coloring, color bars, rerooting, the cut, sessions and PNG/SVG
  exports work in all three; the alignment is shown beside rectangular trees only. See
  [Tree layouts](docs/ssn_viewer.md#tree-layouts). Older viewers open sessions saved with
  these layouts as rectangular trees, and report the settings they skip.
- The Domainator Viewer opens tree files (Newick, NEXUS, phyloXML, NeXML) directly, and adds
  alignments (FASTA, A2M/A3M, Clustal, Stockholm, PHYLIP, NEXUS) to an open tree and annotation
  tables (tab-separated, CSV) to an open tree, network or projection. Choose the files in the
  file picker or drop them on the page. See
  [Opening trees, alignments and tables](docs/ssn_viewer.md#opening-trees-alignments-and-tables).
- Right-clicking a network, tree, alignment or projection in the Domainator Viewer opens a menu
  that clears, inverts or focuses the selection, acts on the node, cluster, leaf, clade or point
  under the pointer, changes common view settings, and resets or exports the view. See
  [The right-click menu](docs/ssn_viewer.md#the-right-click-menu).

### Changed
- Rerooting a tree in the Domainator Viewer keeps the order of the branches around every node,
  so leaves keep their order around the tree, and manual child orders survive. An unrooted
  tree's drawing does not change at all when it is rerooted; only its root marker moves.
  Sessions of trees rerooted in earlier versions still open. Earlier versions open sessions of
  trees rerooted in this one as they were saved, but may not be able to restore the original
  root.

### Fixed
- Pressing the right mouse button on a network in the Domainator Viewer no longer starts a pan.
- `domainate` and `domain_search` no longer annotate a nucleotide (nhmmer) hit twice on a
  target longer than one nhmmer window (262,144 residues). nhmmer searches such a target in
  overlapping windows, so a hit across a window boundary is also found cut short at the
  boundary; pyhmmer keeps that copy, flagged as a duplicate that nhmmer never reports, and it
  was annotated as a second, truncated hit. Duplicates are now skipped, as they already were
  for Infernal hits.

## v1.0.0-rc.4 (2026-12-17)

### Changed
- `matrix_report`, and `build_ssn` when it builds a maximum spanning tree (`--mst`,
  `--mark_mst`, `--html_out`, `--dvb_out`), are much faster on large networks: 94 s → 5 s
  for `matrix_report` on a 10,000-node, 33.5M-edge matrix. Outputs are unchanged. The spanning
  tree scan is compiled with numba, edges are sorted by a typed radix sort instead of a
  structured-array sort, and a matrix stored as an upper triangle is no longer mirrored into
  a full matrix unless a tool needs one.

## v1.0.0-rc.3 (2026-11-04)

### Changed
- `domainate --foldseek` with several databases predicts the queries' 3Di sequences once per
  batch instead of once per database, so a ProstT5 (or ESM-2 3Di) run against N databases no
  longer repeats the prediction N times. Results are unchanged. `foldseek.QueryDb` is the
  library form: build it once, then `search` it against each database.

### Fixed
- Annotations that `domainate` and `find_features` place on a partial CDS have exact ends. The
  release candidates copied a plus-strand CDS's `<` onto both ends of every domain on it (for
  example `<744..<911` on a `<1..917` CDS). See [MIGRATION.md](MIGRATION.md).
- `db_download` succeeds with empty outputs when its filters select no NCBI assemblies, for
  example an incremental update whose selection is all in `--exclude_accessions_file`. It used
  to fail after retrying `datasets` with an empty accession list.

## v1.0.0-rc.1 (2026-11-02)

The 1.0rc1 release: one `domainator` command, consistent options, a documented Python API and
documented, versioned file formats. Many options were renamed; [MIGRATION.md](MIGRATION.md)
lists every change from 0.x.

Extraction options and matching Python keywords now use `keep_parent_id` instead
of `keep_name` on all three extract tools. `extract_unannotated` also renames
`min_length` to `min_region_length` and `min_score` to `min_annotation_score`.
Defaults and extraction behavior are unchanged; old names are not aliases.

### Added
- domainate `--prostt5_weights` (and `--prostt5_device`): `--foldseek` searches can predict
  their query 3Di sequences with foldseek's built-in ProstT5 instead of ESM-2 3B 3Di, which
  needs only the foldseek binary and its weights (`foldseek databases ProstT5`), not PyTorch
  or esmologs. `--foldseek` now needs exactly one of `--esm2_3di_weights` and
  `--prostt5_weights`.
- db_download `--uniprot_dir` reads the UniProt release files from a local mirror instead of
  downloading them, and an `--ncbi_summary` whose `ftp_path` is a local directory (relative to
  the summary) is read from a local mirror of the NCBI genomes server. The tests now run
  offline against small mirrors under `test/data/db_download/`.
- Shared additive contig/domain list and file argument setup for extract tools,
  `select_by_cds`, and `select_by_contig`. Help now documents supported file formats,
  normalization, empty-file behavior, and record selectors versus input restrictions;
  existing defaults and selection behavior are unchanged.
- `extract_peptides --domain_expr` for Boolean domain selection and
  `select_by_cds --name_field` for explicit CDS name resolution, with matching
  keyword-only library parameters. Existing default name precedence is preserved.
- Shared taxonomy filters on extract_domains, extract_peptides, extract_unannotated,
  and select_by_cds, consistent with select_by_contig and domain_search. CDS/domain
  extraction filters original anchors, not expanded neighborhoods.
- `--taxonomy_unknown {exclude,include,evaluate,error}` on these selection, extraction,
  and sequence-search tools. The default excludes unresolved taxonomy even for
  negated criteria such as `~2`; empty-lineage evaluation is an explicit opt-in.
- `--has_search_hit` on select_by_cds, select_by_contig, extract_peptides, extract_domains,
  and rotate_contigs: an independent search-hit selection criterion that bypasses domain
  names, expressions, and database restrictions, honors quality cutoffs, and participates
  in `--invert` where available. `--annotation_type {domainator,domain_search,all}` now
  consistently selects annotation sources rather than implicitly adding search hits.
- The `domainator <command>` dispatcher, with `domainator --help`, `domainator completion
  {bash,zsh,tcsh}` (shell tab completion) and `domainator doctor` (which optional programs
  and packages are installed, and whether PyTorch can use the GPU).
- `-v/--verbose` and `-q/--quiet` on every command; errors you can fix are one-line messages.
- `--fasta_out` on every command that writes GenBank, alongside `-o/--genbank_out`.
- `docs/stability.md`, and a reference for every GenBank qualifier Domainator writes in
  `docs/file_formats.md`.
- A `schema_version` key in the `--json_out` of summary_report, matrix_report and ssn_navigator.
- hmmer_compare `--alignments_out`.
- The Domainator Viewer: build_ssn, build_tree and build_projection now write one HTML page
  (`--html_out`) and one bundle format (`--dvb_out`, `.dvb`, docs/file_formats.md) for networks,
  trees and projections alike, with the same selection-driven metadata table, editing, colors,
  presets, column charts and saved sessions for all three. `domainator viewer` writes the page
  empty, or opening a bundle (`-i`).
- build_ssn `--html_out`, `--dvb_out`, `--merge_impact_metric`, `--label_by`, `--categorical` and
  `--name`, replacing build_ssn_viewer; `--xgmml_out` is no longer required.
- build_tree `--html_out` and `--dvb_out`: the tree in the Domainator Viewer, with a multiple
  sequence alignment beside it (`--msa`, aligned FASTA); clade selection, collapsing,
  ladderizing, a cut slider that numbers the clades below it, and Newick and FASTA exports of
  the selection. `--newick` reads a tree built elsewhere instead of a matrix. Also
  `--color_by`, `--color_table`, `--color_table_out`, `--palette_offset`, `--max_color_groups`,
  `--label_by`, `--categorical`, `--name`, `--subset`, `--subset_file` and `--max_output_gb`.
- build_projection `--dvb_out`, `--label_by`, `--categorical` and `--name`.
- `--palette_offset` on build_ssn, build_projection and plot_contigs, and a matching start
  offset in the SSN viewer's color picker,
  for coloring a second column without reusing the palette colors a first one used.
- A Zoom box in the SSN viewer's View Settings that shows and sets the zoom, so a zoom can
  be copied from one viewer into another.
- `domainator describe`: a JSON description of every command and its options (the tool
  manifest, docs/tool_manifest.md), for GUIs and workflow systems.
- A command-line reference generated from the parsers (docs/cli/), and a documentation site
  with the Python API reference, published at https://nebiolabs.github.io/domainator/.
- Python extras: `projection` (UMAP), `structure` (torch and fair-esm), `dev`.
- `scripts/bench/bench.py`, a benchmark of common steps.
- The `domain_search` function searches SeqRecords as well as file partitions, reading a stream
  of records only a few batches ahead of the search; it has a `batch_size` parameter.
- On free-threaded Python with the GIL off, parallel work runs in threads instead of processes
  (`DOMAINATOR_MP_START_METHOD` overrides this). Domainator builds on free-threaded Python.

### Changed
- Taxonomy follows NCBI's rank changes: `superkingdom` is gone from current taxdumps, so
  enum_report's `taxid:`/`taxname:` examples use `domain` (Bacteria, Archaea, Eukaryota;
  use `realm` for viruses). summary_report's taxonomy tree keeps the new `cellular root`
  ("cellular organisms") and `acellular root` ("Viruses") ranks as nodes, as it does
  domains, realms and kingdoms.
- Peptide and CDS-neighborhood selection now invert only the combined OR selectors,
  never strand or other independent restrictions. With no selectors, both library
  and CLI calls select all eligible CDSs; inversion warns and is ignored.
- domain_search and select_by_cds replace deduplication switches with the single-choice
  `--dedup {none,id,sequence,sequence_rc}` policy. Their defaults remain
  none and id, respectively. Ranked searches retain the top `--max_hits` winners
  incrementally in each worker and the global merge, replacing weaker copies
  without buffering all candidates. Deduplication relies on Domainator's
  invariant that the same record ID identifies the same sequence.
  The pre-release multi-value syntax is removed; configuration and library APIs
  also use one policy string.
- Commands run as `domainator <command>`; the `<command>.py` scripts are gone.
- build_projection `--html_out` writes the Domainator Viewer, which selects points into a metadata
  table; its on-screen legend is now the viewer's legend export.
- build_tree's xgmml output is laid out as a rectangular tree, colored with `--color_by`; its
  internal nodes are named by their place in the tree in preorder.
- The SSN viewer is now the Domainator Viewer, and its sources moved from `ssn_viewer/` to
  `viewer_app/` (`ssn_viewer_html.py` is now `viewer_html.py`).
- Networks for the viewer are `.dvb` bundles, and the viewer saves sessions and extractions as
  `.dvb`. The viewer, `domainator viewer -i` and ssn_navigator still read `.dsnv` bundles.
- Every output is an explicit `--<content>_out` option, and nothing reads standard input or
  writes standard output unless given `-`.
- Options with the same meaning have the same name everywhere (see MIGRATION.md).
- enum_report and hmmer_report choose their columns with one ordered `--columns` list
  (`--columns domains length taxid:genus`) instead of one flag per column.
- Domainator uses upstream Biopython (1.85 to 1.88) instead of a bundled fork.
- Python 3.12 or newer is required; wheels use the stable ABI, so one wheel serves every
  Python from 3.12 on (free-threaded Python builds its own).
- Matrix files are version 2.0 (symmetric matrices are stored as their upper triangle).
- The conda environment no longer installs TMbed and PyTorch; the README's "Optional: TMbed"
  section says how to add them for `find_features --tmbed`.
- The command functions take only their main input positionally and are importable as
  `from domainator.<command> import <command>`; their keyword parameters are named like the
  command's options and default like them (domainate's e-value 0.001, not 10; `cpu=0`, all
  cores). Every one has a docstring and type hints.
- Faster: neighborhood extraction (select_by_cds, domain_search) and extract_domains look only
  at nearby features; HMM databases are prepared once per search, not once per batch.
- enum_report and hmmer_report `--html_out` pages work offline: the table (sort, per-column
  filters, paging with first/last and go-to-page, movable and resizable columns, a right-click
  "Copy cell value", CSV/TSV/JSON downloads) is Domainator's own JavaScript
  instead of Tabulator from a CDN. The page carries the same rows as `--json_out`, so the
  downloads keep full precision; the table still shows floats to one decimal place.
- summary_report's `--html_out` page works offline and no longer needs matplotlib or seaborn:
  the contig length histogram (with hover counts, wheel zoom and drag to pan, a bin width box,
  and SVG/PNG downloads) and the zoomable
  taxonomy icicle are drawn by Domainator's own JavaScript instead of a seaborn PNG and d3
  from a CDN, and the domain frequency and co-occurrence tables are sortable, filterable
  tables like enum_report's. The page carries the `--json_out` document, so it shows the
  same numbers. The taxonomy tree's children are now in a fixed order (most contigs first).
- summary_report's text report (`-o`) lays out its tables as plain aligned columns instead of
  pandas' `to_string`, so the layout no longer changes with the pandas version: numbers are
  right-aligned, `avg score` has one decimal place, and the co-occurrence and taxonomy tables
  lose pandas' row numbers.
- matrix_report's `--html_out` page works offline: its charts are Domainator's own JavaScript
  instead of Plotly and d3 from a CDN. The clusters-by-threshold and clusters-by-edges charts
  zoom by dragging across them; the split chart lines up with the threshold slider under it,
  and clicking it moves the threshold there; the arrow keys step the slider from stop to stop;
  and each chart, the 100-largest-clusters bubble chart included, downloads as SVG or PNG. The
  page carries the `--json_out` document, so its summary shows the same numbers, in a compact
  block of figures beside each other. Dragging across a chart never selects the page's text.
- plot_contigs works offline: the plot is Domainator's own JavaScript instead of d3 from a CDN,
  with zoom buttons, SVG/PNG downloads and a details box that lists every value in full. Each
  part of a multi-part feature is now drawn where it is, not all at the feature's start. A
  contig's details list a fixed set of record annotations (references and structured comments
  are left out), and its metadata as the text in the file. `--color_by` needs `--metadata`
  and must name one of its columns; a contig with no value is drawn gray instead of failing.
- build_projection `--html_out` replaces `--png_out`: an offline, interactive plot of the
  projection, colored as the xgmml is, with each point's metadata on hover, legend entries that
  hide and show their group, zoom and pan, a search by name, X/Y, X/Z and Y/Z views of a 3D
  projection, and SVG/PNG downloads of the current view. A value missing from `--color_table`
  is gray instead of failing.

### Removed
- Taxonomy filters, `--hits_only`, and `--no_annotations` from domainate;
  structure_domainate also drops the latter two. Their public Python functions
  drop the corresponding keywords. Annotation tools retain every input record
  and annotate hits; use the search tools for hit selection.
- `partition_seqfile` and `partition_seqids` (domainate and domain_search partition their
  input themselves), and `--offset`/`--recs_to_read` (index the database with
  `domainator format_db --index` instead).
- The `bashplotlib` dependency; `umap-learn` is now an optional extra.
- The matplotlib and seaborn dependencies: no command needs them. `build_projection
  --png_out` is gone; its `--html_out` page downloads the plot as PNG or SVG.
- The bundled web GUI (`domainator_server`) and its Flask dependency; a separate GUI project is
  being built on `domainator describe`.
- build_ssn_viewer: build_ssn `--html_out` and `--dvb_out` write the viewer and its bundle, and
  `domainator viewer` writes the page on its own (see MIGRATION.md).

### Fixed
- hmmer_build reads its input MSA by path, as hmmbuild does. Read through an open file, an
  input whose format could not be guessed (including a blank one) crashed the interpreter with
  a segmentation fault, a SELEX alignment failed with "illegal residue(s)", and the A2M,
  sequential PHYLIP and PSI-BLAST formats were unreachable, since only a file's suffix tells
  them apart (`.a2m`, `.phys`, `.pb`). Standard input is read from a temporary copy, with its
  format guessed from the content.
- Strand-independent exact deduplication no longer collapses complement-only or
  reverse-only nucleotide sequences; only reverse-complement copies are equivalent.
- A taxid missing from the NCBI taxonomy database (one newer than the database) crashed
  summary_report and enum_report's taxonomy columns. It is now treated as unknown, with
  blank names and ranks and one warning per taxid suggesting `--taxonomy_update`.
- summary_report listed domains with equal counts in an arbitrary order once there were more
  than 16 domains; they are now in the order they were first seen.
- Many bugs found in the 1.0 review, including: `-e` cutoffs that dropped hits equal to the
  cutoff; XGMML values escaped twice; Newick branch lengths rounded to two decimals;
  build_tree crashing on deep trees; extract_peptides `-e` parsed as text; compressed output
  ignored by some commands; a missing-qualifier error that printed a record to standard output;
  matrix_report's kNN edge counts with long neighbor lists; build_projection with
  `--color_table_out` and no colors, and `--pca_args` on sparse matrices.
- seq_dist's hmmer modes read the target profiles again for every query profile, and
  hmmer_search and hmmer_compare sent every reference profile with every query; each worker
  now gets them once.
- domain_search's `--batch_size` set the partition size but not how many CDSs were searched at
  once.
- Output files were created readable only by their owner (mode 0600); they now get the usual
  permissions from the umask.
- format_db `--shards` failed on compressed (gzip or BGZF) input, and format_db left an empty
  temporary file next to the output whenever its input was compressed.
- db_download `--db uniprot` and `--db uniprot_gb` wrote only TrEMBL: the TrEMBL download
  overwrote the SwissProt records already written. `--max_records` now caps the total across
  both rather than each.
- db_download wrote NCBI genomes in the order their downloads finished, so the output, and
  which genomes `--max_records` kept, depended on timing. Genomes are now appended in
  assembly-summary order (rehydrated-file order for the datasets backend), by the parent
  process, so a worker that fails partway never leaves part of a genome in the database.
- db_download `--append` was ignored for the UniProt databases, which overwrote the file.
- db_download `--db ncbi_nonredundant_all` failed unless a taxonomy filter was given, because
  the taxonomy it needs to keep one genome per taxid was not loaded.
- db_download `--db ncbi_representative_all` kept genomes whose `refseq_category` is `na`,
  the same set as `ncbi_all`; like `ncbi_representative_proks`, it now keeps only
  representative and reference genomes.
