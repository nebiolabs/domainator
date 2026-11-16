# Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). From 1.0 on,
Domainator follows [Semantic Versioning](https://semver.org/): what stays stable is listed in
[docs/stability.md](docs/stability.md).

## Unreleased

### Added
- `domain_search_batch`: search a database for many references in one pass. Each reference
  (each HMM, covariance model, or reference sequence) is a query that gets the hits
  `domain_search` would find for it alone, with its own `--max_hits`, but the database is read
  and parsed only once. `--genbank_dir_out`/`--fasta_dir_out` write a file per query;
  `-o`/`--fasta_out` write the hits of every query to one file.
- The tool manifest marks an output that is a directory with `"directory": true`.
- Systems: sets of domains found together in one neighborhood, such as defense systems,
  operons and toxin/antitoxin pairs. `find_systems` finds them in domain-annotated records and
  writes `Domain_System` features. Models come from a system model file (a new YAML format,
  `domainator_systems: 1`) or from the command line (`--domain_expr "X & Y & (Q | R)"
  --window_cds 10`), with `span`, `chain` and `anchor` windows, quorums, conditions with an
  order operator (`a < b`), forbidden components, competing references and superiors. See
  [docs/file_formats.md](docs/file_formats.md).
- `domainate --system_models` searches the profiles that system models name, along with `-r`,
  and annotates the systems it finds in the same pass. Model profiles are searched with their
  own thresholds and are exempt from `--max_hits_per_cds` and `--max_overlap`.
- `color_genbank --target systems` and `systems_and_cdss`, with `--system_color_by`.
- `enum_report --by system` reports one row per system region, and the columns `systems`,
  `system_categories`, `system_components`, `system_count:NAME` and `system_search` describe
  the systems of each row.
- `summary_report` reports system frequency, co-occurrence and, with `--taxonomy`, systems by
  taxon, in the text and JSON reports, when the input has systems.
- `select_by_contig --systems`, `--system_expr`, `--system_categories` and `--min_system_score`
  select records by the systems they contain.
- `extract_peptides --systems` and `--system_expr` select the members of systems, and the CDS
  feature of a protein from a system member gets a `system_membership` qualifier.
- `plot_contigs` draws `Domain_System` and `System_Search` features by default.
- `select_by_system`: extract regions around annotated systems, padded by CDSs or kb from a
  system's outermost members (`--cds_range`, `--kb_range`, or each model's own neighborhood
  with `--model_neighborhood`). `--min_context_cds` and `--min_context_kb` (and their `_up`
  and `_down` forms) skip systems without enough context, such as systems cut by a contig end.
- `format_systems`: write system models as a model file (`--yaml_out`, which also turns a
  `--domain_expr` model into a file), as a table of their components and thresholds
  (`--tsv_out`), or as the HMM profiles they name (`--hmm_out`).
- `system_db_download --source padloc` downloads PADLOC's padloc-db (or converts a local
  copy) into a directory for `--system_models`, with the profiles the models use and a
  `conversion.tsv` of what the conversion approximated or dropped. CRISPR arrays become
  feature components filled by `repeat_region` features with `/rpt_family="CRISPR"`.
- `system_db_download --source defensefinder` downloads DefenseFinder's defense-finder-models
  (or converts a local copy), and `--source macsyfinder` converts any other MacSyFinder model
  package. `--coverage_profile` sets their minimum profile coverage.
- `import_systems --source antismash` turns antiSMASH's protoclusters (or candidate clusters,
  or regions) into `Domain_System` features. `--source defensefinder` and `--source padloc`
  do the same for the systems in DefenseFinder's and PADLOC's output tables (`--calls`).
- `system_search`: search a sequence database for systems and extract the regions around
  them, in parallel like `domain_search`. Models come from `--system_models` or a
  `--domain_expr` with a window; `--system_expr "gabija & ~thoeris_I"` selects Gabija systems
  on contigs without Thoeris I. It takes `select_by_system`'s padding and `--min_context_*`
  options, and `--translate` outputs the members' proteins.
- System options for more commands: `select_by_cds --systems/--system_expr` select system
  members; `extract_domains --systems` extracts only the hits that are members' evidence;
  `trim_contigs --systems` trims each end back to the outermost selected system;
  `rotate_contigs --systems` rotates on a system; `sort_contigs --system_type` sorts by system
  score; `split_by_cluster --pad_on_search_hits` also centers on `System_Search` systems.
- System model references take structural thresholds, `min_tmscore`, `min_lddt` and
  `min_prob`, for hits from `domainate --foldseek`.
- `select_by_contig --window_cds/--window_kb` make `--domain_expr` hold within one window of
  a contig (`--window_mode`, `--same_strand`), and allow `<` in it.
- The `SYSTEM_FEATURE_NAME` and `SYSTEM_SEARCH_BEST_HIT_NAME` constants.
- System model format 1.1 (`domainator_systems: "1.1"`): the condition functions `cds()`,
  `minimum()`, `repeatable()` and `minscore()`, with `cds(a < b)` for domain order within a
  protein; `define` aliases; `extenders`, which grow a system over neighboring CDSs that meet
  them; `related`; and feature components, which match record features such as CRISPR arrays
  (`{feature: repeat_region, qualifiers: {rpt_family: CRISPR}}`). The same functions work in
  `--domain_expr`.
- `system_db_download --source antismash` converts antiSMASH's cluster rules from a local copy
  of antiSMASH (`--antismash_strictness`, and `--substitutes_file` for its code-based dynamic
  profiles).
- `find_systems`, `domainate` and `system_search --truncated_systems include` also report
  systems that a linear contig end may have cut short, flagged with `/system_partial`.
- `domainate` and `system_search --bit_cutoffs {gathering,trusted,noise}` search profiles with
  their own score cutoffs, like `hmmsearch --cut_ga`.
- `compare_contigs --sji` weighs the Jaccard index of the contigs' systems.
- `format_systems --check_examples_out` downloads each model's examples from NCBI and reports
  whether the model still finds them.

### Changed
- Slicing tools drop `Domain_System` and `System_Search` features that a slice cuts through,
  as they drop cut domain hits.
- PyYAML is an explicit dependency.

### Fixed
- `domain_search` keeps the whole-contig hits of a nucleotide contig that also has CDS hits.
  Hits on the contig's CDSs replaced them, so regions were cut only around the CDS hits.

## v.1.0.0-rc.3 (2026-11-04)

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

## v.1.0.0-rc.1 (2026-11-02)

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
