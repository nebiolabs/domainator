[CLI reference](README.md)
# domainator domain_search_batch

Search a database for many references in one pass, keeping each reference's hits apart.

```
Search a database for many references in one pass, keeping each reference's hits apart.

Each profile of the -r/--reference files is a query: each HMM, covariance model, or reference
sequence. Each query gets the hits that domain_search would find for it alone, but the database
is read and parsed only once for all of them, which is much faster than running domain_search
once per query when, as for large databases, parsing is the slow step:

    domainator domain_search_batch -i uniprot.fasta -r Pfam-A.hmm --max_hits 1000 --genbank_dir_out pfam_hits

Queries don't compete with each other: a protein that several queries hit is a hit of each of
them, with that query's Domain_Search best-hit annotation. The references named by --decoys or
--decoys_file are not queries, but compete with every query, as in domain_search: a CDS or
protein whose best hit is a decoy is not a hit of any query. So each query's hits are the hits of
domain_search with the same options and only that query and the decoys as references. Every
reference must have a different name, because queries are named after their references.

--max_hits applies to each query: each keeps its best-scoring --max_hits hits. --dedup applies to
each query's hits, and --pad aligns each query's hits with each other.

--genbank_dir_out and --fasta_dir_out write a file for each query into a directory: <query>.gb or
<query>.fasta, where characters other than letters, digits, '.', '_' and '-' in the query name
become '_'. A query without hits gets an empty file. -o/--genbank_out and --fasta_out write the
hits of every query to one file, where a record that several queries hit appears once for each.

Without --max_hits or --pad, hits are written as they are found, in input order, and the one-file
outputs interleave the queries. Otherwise they are written after the search completes: query by
query, in the order of the references, and best first.

Writing the per-query files as hits are found (without --max_hits or --pad) keeps a file open for
each query and per-query output, so many queries can exceed the system's limit on open files; give
--max_hits, which writes the files one at a time, if it does. With --max_hits, the search holds
up to --max_hits hits per query in memory.
```

Give at least one of these outputs: `--genbank_out`, `--fasta_out`, `--genbank_dir_out`, `--fasta_dir_out`. `-` as an input or output means standard input or output, where the option says it is allowed.

| Option | Value | Default | Description |
|---|---|---|---|
| `-v`, `--verbose` |  |  | show debug output, and a traceback for errors. |
| `-q`, `--quiet` |  |  | show errors only: no progress messages or warnings. |
| `-i`, `--input` | FILE ... | required | the genbank or fasta files to search. Genbank files can be nucleotide (with CDS annotations) or peptide. Fasta files can be protein or nucleotide; use --alphabet to specify which. |
| `--alphabet` | {nucleotide,protein} | protein | Whether the sequences in FASTA inputs are protein or nucleotide. GenBank records declare their own molecule type. |
| `-r`, `--reference` | FILE ... | required | References to search for in the --input records. Supported types are protein HMMs, protein FASTA, nucleotide FASTA, nucleotide HMMs, and infernal CM files. |
| `-o`, `--genbank_out` | FILE |  | Write the hits of every query to this GenBank file. A .gz/.bgz name writes BGZF (block-gzip), which later domainator steps can read and partition directly. Use - for standard output. |
| `--fasta_out` | FILE |  | Write the hits of every query to this FASTA file. Use - for standard output. |
| `--genbank_dir_out` | FILE |  | Write the hits of each query to its own GenBank file, <query>.gb, in this directory, which is created if needed. |
| `--fasta_dir_out` | FILE |  | Write the hits of each query to its own FASTA file, <query>.fasta, in this directory, which is created if needed. |
| `-Z` | INTEGER | 1000 | Passed as the -Z parameter to hmmsearch: Assert that the total number of targets in your searches is <x>, for the purposes of per-sequence E-value calculations, rather than the actual number of targets seen.  Set to 0 to use the number of target sequences in the input, counted before any taxonomy filter, so filtering does not change E-values. Supplying -Z is recommended for most use cases of domainate, as it will speed up the search and make comparisons between searches more meaningful. |
| `-e`, `--evalue` | NUMBER | 0.001 | threshold E value for the domain hit. Must be <=10. |
| `--min_evalue` | NUMBER | 0.0 | hits with E value lower than this will be filtered out. Not frequently used. Use only if you want to eliminate close matches. Must be >=0. \[default 0\] |
| `--max_mode` |  |  | Run hmmsearch, phmmer, or nhmmer in maximum sensitivity mode, which is much slower, but more sensitive. |
| `--max_hits` | INTEGER |  | the maximum number of CDSs returned for each query, keeping the best-scoring ones by the bitscore of the query. If not supplied, return all hits passing the evalue threshold. |
| `--max_hits_per_contig` | INTEGER |  | the maximum number of independent hits per contig. For nucleotide contig-level hits, each non-overlapping hit region is treated as an independent hit. \[default: unlimited\] |
| `--include_taxids` | INTEGER ... |  | Include these NCBI taxids and their descendants (OR). |
| `--exclude_taxids` | INTEGER ... |  | Exclude these NCBI taxids and their descendants; exclusions take precedence. |
| `--taxonomy_expr` | STRING |  | Boolean expression over taxid lineages using &, \|, ~, and parentheses, e.g. "2 & ~1224". Mutually exclusive with include/exclude_taxids. |
| `--taxonomy_unknown` | {exclude,include,evaluate,error} | exclude | Unresolved taxonomy: exclude (default), include, evaluate against an empty lineage, or error. With ~2, exclude rejects unlabeled candidates; evaluate and include allow them. Only active with taxonomy criteria. Not inverted. |
| `--ncbi_taxonomy_path` | DIR | /tmp/ncbi_taxonomy_sean | NCBI taxonomy database directory; downloaded if missing and filtering is active. |
| `--taxonomy_update` |  |  | Check for an updated taxonomy database when filtering is active. |
| `--partial` | {include,exclude,only} | include | Which CDSs/proteins to search, by fragment status. include: all. exclude: skip fragments. only: only fragments. A CDS is a fragment if its location has '<' or '>', or it has a /partial qualifier. A protein record is a fragment if it has a UniProt ' (Fragment)' or MGnify 'FL=0' header, a 'Flags: Fragment' definition or NON_TER features (UniProt text entries), or a CDS/Protein feature with '<' or '>' spanning it. |
| `--decoys` | STRING ... |  | Names of decoy domains. A decoy domain is a domain that is not expected to be found in the input sequences. If the best hit for a CDS/protein is a domain from the decoys list, it will be not be returned as a hit. |
| `--decoys_file` | FILE |  | text file containing names of decoy domains. |
| `--cpu` | INTEGER | 0 | the number of cores of the cpu which are used at a time to run the search (0: one thread per physical core) |
| `--max_overlap` | NUMBER | 1 | the maximum fractional overlap between domains to be included in the annotated genbank. If >= 1, then no overlap filtering will be done. |
| `--add_annotations` |  |  | Add domain annotations (Domainator features) for retained hits, in addition to the search best-hit annotations (Domain_Search features) already present. |
| `--dedup` | {none,id,sequence,sequence_rc} | none | Output uniqueness policy: none keeps all records; id drops repeated output IDs; sequence drops identical output sequences (ignoring case and terminal '*'); sequence_rc also collapses nucleotide reverse complements. The same ID must identify the same sequence, so sequence uniqueness also ensures unique IDs. Deduplication happens before padding. |
| `--max_region_overlap` | NUMBER | 1.0 | the maximum fractional of overlap between any two output regions. If >= 1, then no overlap filtering will be done. Regions are output in a greedy fashion based on CDS start site. New regions are output if less than this fraction of them overlaps with any previously output region. |
| `--translate` |  |  | by default, nucleotide inputs return nucleotide regions. When --translate is set, CDS hits are translated before writing. Whole-contig nucleic-acid hits are not translated. Note that --translate is incompatble with neighborhood extraction. |
| `--kb_range` | NUMBER |  | How many kb upstream and downstream of the selected CDS to extract. Starting from the ends of the CDS. |
| `--kb_up` | NUMBER |  | How many kb upstream of the selected CDS to extract. Starting from the end of the CDS. |
| `--kb_down` | NUMBER |  | How many kb downstream of the selected CDS to extract. Starting from the end of the CDS. |
| `--cds_range` | INTEGER |  | How many CDSs upstream and downstream of the selected CDS to extract. Example, 1 would mean to return contigs including the selected CDSs and the immediate upstream and downstream CDSs. Only protein-coding CDSs are counted, never hits on a nucleotide reference. |
| `--cds_up` | INTEGER |  | How many CDSs upstream of the selected CDS to extract. Example, 1 would mean to return contigs including the selected CDSs and the immediate upstream CDS. |
| `--cds_down` | INTEGER |  | How many CDSs downstream of the selected CDS to extract. Example, 1 would mean to return contigs including the selected CDSs and the immediate downstream CDS. |
| `--whole_contig` |  |  | If set, then return the entire matching contigs. Circular contigs stay circular, and are rotated so that the hit is in the center. |
| `--strand` | {f,r} |  | Only extract regions around CDSs on the specified strand. |
| `--pad` |  |  | If set, then ends of sequences will be padded so that the focus CDS aligns. See --anchor. |
| `--anchor` | {start,end,center} | start | Where to align the focus CDSs when --pad is set, relative to the focus CDS in its own orientation. start: align the first base of the focus CDSs. end: align their last base. center: align their midpoints. |
| `--keep_direction` |  |  | by default extracted regions will be flipped so that the focus cds is on the forward strand. Setting this option will keep the focus cds on whatever strand it started on. |
| `--batch_size` | INTEGER | 10000 | Approximately how many target sequences to search at one time in a batch. This also controls partition size: each parallel task processes about this many CDSs/sequences. Larger values mean fewer, bigger partitions (lower per-task overhead, but coarser load balancing); smaller values give finer parallelism at the cost of more tasks. The input is scanned once to find partition boundaries regardless of this value. |
| `--gene_call` | {all,unannotated} |  | When activated, new CDS annotations will be added with Prodigal in Metagenomic mode. If 'all', then any existing CDS annotations will be deleted and all contigs will be re-annotated. If 'unannotated', then only contigs without CDS annotations will be annotated. -Z 0 can't be used with gene calling, because the number of target sequences isn't known until the genes are called. |
| `--max_output_gb` | NUMBER | 25.0 | Fail if a projected output file would exceed this many GB. Set to 0 to disable the guardrail. |

Every command also takes `--config FILE` (options from a JSON or YAML file, keyed by option name) and `--print_config`.
