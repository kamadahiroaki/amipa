# Commands and options

[日本語](../../ja/reference/cli.md)

The `amipa` command and the options of each `amipa prep` subcommand, organised from `amipa prep <subcommand> --help` (whose text is in Japanese). For the workflow, see [Preparing your data](../setup/03-your-data.md) and [Large graphs](../setup/04-large-graphs.md).

## amipa (container entry point)

Both images use `amipa` as the entry point. With Docker call `docker run ... <image> <subcommand>`; with Apptainer `apptainer exec --cleanenv ... <sif> amipa <subcommand>`.

| Subcommand | Image | Purpose |
|---|---|---|
| `amipa prep ...` | amipa-prep | Preprocessing (GFA → DB), below |
| `amipa serve` | amipa-viewer | Start the viewer (the viewer image's default). Settings in [Viewer server settings](viewer-config.md) |
| `amipa check [DB]` | amipa-viewer | Check DBs: all DBs in `DB_DIR`, or the one given (a name, or a path containing `/`). Does not scan whole files, so it takes seconds even for large DBs. Prints `RESULT: OK` and exits 0, or `RESULT: FAIL` and exits 1 |
| `amipa version` | both | Version stamp (`version`, `commit`, `runtime`) as JSON |
| `amipa licenses` | both | The list of bundled components (NOTICE) and the full AMIPA license text |
| `amipa help` | both | List of subcommands |

Without containers, call `python3 prep/amipa_prep/cli.py` instead of `amipa prep` (same arguments).

## amipa prep subcommands

| Subcommand | Purpose | Steps run |
|---|---|---|
| `run` | Build a DB from a GFA; finished steps are skipped | all (a subset with `--from` / `--only`) |
| `status --out DIR` | Show state, seconds, finish time and peak memory per step | — |
| `plan` | Estimate slots, memory and time per step. Writes nothing. Requires `--gfa`; `--json` for JSON (stdout carries only the JSON; logs go to stderr) | — |
| `add-annot` | Add `--band`, `--gene` or `--region` to an existing DB (at least one required) | annot, bundle |
| `add-reads` | Add reads to an existing DB (`--reads` required). Rebuilds the tile index, which uses read counts for edge widths | reads, tiled, bundle |
| `add-read-labels` | Label reads (`--read-labels` required). Alignments are not rebuilt | rlabel, bundle |
| `add-tiled` | Rebuild the tile index for drawing (the main DB is not rebuilt) | tiled, bundle |
| `relabel --out DIR` | Change only the display name and provenance (`label` and `provenance` in `manifest.json`). The DB and sidecars are not touched. `--show` prints the current values | — |
| `rename --out DIR --name NEW` | Rename a DB (see below) | — |
| `upgrade --out DIR` | Add only the precomputations that make the viewer faster to an existing DB: the per-atom counts in `.travx` (used when Linear opens), index statistics for `.genes` (`ANALYZE`), the level-of-detail pyramid `.linlod` for wide Linear windows, and the gene density pyramid `.gdens`. `--only atoms,analyze,linlod,gdens` runs the listed ones, `--force` redoes them. `.linlod` is rebuilt if it no longer matches `.trav` and `.travx`. `--only restamp` re-stamps `.genex` and `.gsearch` when they are reported as not matching `.genes` and are therefore not used. `--only genes6` converts a format 5 `.genes` to format 6 (same content, about a sixth of the size; `--tmp DIR` is a fast work area, `--threads N` the compression threads; not part of the default set). The viewer works without any of them (it computes them on the fly). `--only homol` builds `<db>.homol` (the `homol` step; not part of the default set) with `--threads`, `--homol-rmult` and `--homol-min-score`, records it in `state.json` and rewrites `manifest.json`. `--only nodescale` measures the default node length (the `nodescale` step; not part of the default set) and rewrites only `display.node_scale` in `manifest.json`. `--only reads3` rebuilds the reads in the current layout (stored reads sorted by position on the Linear horizontal axis and the format 3 index; see [DB format](db-format.md#read-index)). The input is the stored reads in the DB, so the original GAF is not needed. The new files replace the old ones only after the number of alignments per sample is confirmed to be unchanged; `.rlabel` (from the label tables recorded in `state.json`) and `.reads.aln`, which hold alignment numbers, are rebuilt as well. The read depth and the tile index stay valid. Uses `--threads` and `--tmp`; not part of the default set. `--only gfunc` builds gene full names and functional classes `<db>.gfunc` (the `gfunc` step; not part of the default set) from `--gene-func-taxon`, `--gene-info`, `--gene2go`, `--go-obo` and `--goslim`, and rewrites `manifest.json`. `--only cnvar` builds `<db>.tiledcn`, the data for Graph › Copy number › Color by variation (the `cnvar` step; not part of the default set). `--only cnv` builds `<db>.cnv`, the data for the Linear copy-number bands (also rebuilt when it no longer matches `.trav`; not part of the default set). `--only genevar` rebuilds the sequence-difference effects (the loss-of-function calls and where their events are placed) and `<db>.genex` with the current rules (only `genevar_build.py` and `genex_build.py` of the `genes` step; the annotation files are not needed, everything is read from `.genes`; uses `--threads` and `--tmp`; not part of the default set) | homol (with `--only homol`), nodescale (with `--only nodescale`), gfunc (with `--only gfunc`), cnvar (with `--only cnvar`) |

All subcommands except `status`, `relabel`, `rename` and `upgrade` accept the same set of options; options unrelated to the steps a subcommand runs have no effect. The steps are described in [Preprocessing steps](pipeline.md).

## Options

### Input and output

| Option | Default | Meaning |
|---|---|---|
| `--out DIR` | (required) | Output directory (the DB). An existing one is resumed |
| `--gfa FILE` | — | Input GFA (`.gz`, `.zst` accepted). Needed for the first `run` and for `plan` |
| `--name NAME` | GFA file name, or the existing DB name | Name of the main DB file (`<NAME>.db`) |
| `--ref-key SAMPLE` | automatic | Sample of the reference path. Automatic: GFA header `RS:Z` (GRCh38, then CHM13 if several) → `GRCh38` → `CHM13` → first path; case-insensitive ([How the reference is chosen](../setup/03-your-data.md#how-the-reference-is-chosen)) |
| `--collapse` | off | Collapse chains of trivial bubbles (runs of single-base branches such as SNPs) into single nodes before building. Recorded reversibly; differences and the mapping to original nodes go to `<db>.collapse`. 4–6 fold fewer nodes. Not available with non-integer segment ids |

### Annotations

| Option | Default | Meaning |
|---|---|---|
| `--gff-dir DIR` | — | Per-strain GFF directory. File names `<sample>.{gff,gff3,gtf}[.gz,.zst]`, or `<sample>.<hap>[.<word>...].gff3.gz` for one haplotype. Builds `<db>.genes` and related files (genes in Linear) |
| `--gff-index FILE` | — | Index of annotation files (HPRC index as distributed; columns sample, haplotype, reference, file_location, ...). Files are looked up by name in `--gff-dir`, then next to the index |
| `--gff-index-ref NAME` | — | Use only index rows whose reference column is NAME. With several files for one haplotype in `--gff-dir`, choose by this word in the file name |
| `--gff-attrs {full,compact}` | `full` | `compact`: drop attributes equal to the parent's on child lines (smaller DB; the GFF written back differs from the input) |
| `--gff-skip-types LIST` | — | GFF feature types to skip (comma-separated, e.g. `intron,start_codon,stop_codon`) |
| `--gene-sets {annot,annot,proj}` | `annot` | `annot`: each haplotype's own annotation; haplotypes without one get the reference annotation mapped onto the nodes they traverse (projection). `annot,proj`: also make projections for annotated haplotypes (the viewer's Genes Source can then show Annotation, Projection or Both, so the two can be compared) |
| `--genes-format {5,6}` | 6 | Layout of `<db>.genes`. 6 stores the per-line numbers of the GFF in compressed column blocks ordered by gene (about a sixth of the size of 5); 5 is the earlier SQLite tables. The content and the viewer's results are the same. An existing 5 can be converted with `upgrade --only genes6` |
| `--genes-keep-gcol` | off | Keep the genes-step working file `work/genes.gcol` (gene columns, used only within the step) instead of deleting it at the end of the step (for debugging) |
| `--band FILE` | — | Chromosome bands (UCSC cytoBand, reference coordinates) |
| `--gene FILE` | — | Reference genes (GTF/GFF3, reference coordinates; gene lines required) |
| `--gene-ref-path SAMPLE` | the reference | Sample of the path followed when mapping `--gene` |
| `--region FILE` | — | BED of regions (centromeres, ...) |
| `--region-ref SAMPLE` | `chm13` | Sample whose coordinates `--region` uses |
| `--gene-func-taxon N` | — | NCBI Taxonomy id of the organism for gene full names and functional classes `<db>.gfunc` (for example 9606). Use with `--gene-info` ([Gene full names and functional classes](../setup/03-your-data.md#gene-full-names-and-functional-classes-optional)) |
| `--gene-info FILE` | — | NCBI Gene `gene_info` (`.gz` allowed; all-organism or per-organism file) |
| `--gene2go FILE` | — | NCBI Gene `gene2go` (`.gz` allowed). Adds functional classes too (needs `--go-obo`) |
| `--go-obo FILE` | — | GO `go-basic.obo` |
| `--goslim FILE` | — | GO slim generic (`goslim_generic.obo`, optional; checks the class terms and records the version) |
| `--ann-rmsk FILE` | — | RepeatMasker table (UCSC `rmsk.txt`, reference coordinates); goes to `<db>.ann` |
| `--ann-vcf SAMPLE=VCF` | — | A sample's variants (reference coordinates). Repeatable |
| `--ann-bed SAMPLE=BED` | — | A sample's benchmark regions (variants outside were not assessed). Repeatable |
| `--insann-lib FASTA` | — | Repeat library for classifying strain-side insertions (built from curated Dfam with `insann_lib.py`). `<db>.insann` is built only when given. Needs RepeatMasker and minimap2 on PATH |
| `--insann-rm-chunks N` | 0 | Number of RepeatMasker chunks. 0 picks it from the input size (one chunk per 2 Mbp, between 2 and 8 times `--insann-rm-procs`); 1 does not split. A new chunk starts as soon as any running one finishes. The result does not depend on the number (chunks are cut at RepeatMasker's batch boundaries) |
| `--insann-min-bp N` | 50 | Minimum insertion length to classify |
| `--insann-ref-fasta FASTA` | graph reference path | Reference for minimap2 |

### Reads

| Option | Default | Meaning |
|---|---|---|
| `--reads SAMPLE=GAF[,GAF…]` | — | Read alignments. Repeatable. Several GAFs of one sample can be joined with commas or given by repeating the sample name; they become one sample |
| `--reads-append` | off | With `add-reads`, append samples to the existing index (list only the new samples in `--reads`). Without it `add-reads` rebuilds from the listed samples. Not allowed with `run` |
| `--reads-level N` | 9 | zstd level for read records. Higher is smaller and slower to build (viewing speed unchanged) |
| `--reads-keep-tags` | off | Keep all GAF tags (by default `bq:Z`, unused for display, is dropped) |
| `--reads-chunk-visits N` | 500 million | Node visits per index chunk. Lower means less build memory and more chunks |
| `--reads-no-names` | off | Do not store read names or their search index. Display is unchanged; only search by read name is unavailable |
| `--reads-force-mismatch` | off | Continue even if the pre-import check (match rate between GAF node names and the DB) is low |
| `--read-labels SAMPLE=TSV` | — | Read labels (`read name<TAB>label`). Repeatable |

### Step control

| Option | Meaning |
|---|---|
| `--from STEP` | Redo that step and everything after it (their records are cleared first) |
| `--redo STEP` | Clear only that step's record, then run (repeatable). Use it to rebuild for a reason the step key does not capture. If the step's output changes, only the steps that depend on it run again |
| `--only STEP` | Run only that step (followed by `bundle`) |
| `--force` | Redo all steps |
| `--dry-run` | Print the commands only |
| `--no-trav` | Do not build the Linear index (`<db>.trav` and related files); the gene step is skipped too |
| `--no-tiled` | Do not build the tile index. The viewer cannot open the DB without it; use only for testing |
| `--homol` | Build `<db>.homol`, the pairs of homologous nodes near each other in the layout (the viewer's Homology lines). Off by default |
| `--homol-rmult X` | Distance limit for `homol`, as a multiple of each layer's typical node spacing (default 300) |
| `--homol-min-score X` | Minimum score (−log10 p) for `homol` (default 10) |

Valid `STEP` names: `distill`, `collapse`, `decompose`, `lod`, `layout`, `emit`, `trav`, `genes`, `gfunc`, `ann`, `annot`, `reads`, `rlabel`, `xdepth`, `tiled`, `cnvar`, `homol`, `nodescale`, `bundle` ([Preprocessing steps](pipeline.md)).

### Display name and provenance

Accepted by `run`, `add-*` and `relabel`. The values are kept in `state.json` and written to `label` and `provenance` in `manifest.json`. They are not part of the step keys, so changing them never reruns a step. Pass `""` to remove a value.

| Option | Meaning |
|---|---|
| `--label TEXT` | Name shown in the viewer's DB list (e.g. `HPRC v1.0 · Minigraph-Cactus · GRCh38 · 90 haplotypes`). URLs keep using the file name (`db=`). Without a label the list shows the file name |
| `--source-url URL` | Where the input GFA came from (distribution URL or release page) |
| `--source-note TEXT` | Free text about the input (e.g. `full graph, not clip`) |
| `--source-md5 HEX` | md5 (or sha256) of the file at `--source-url`. If the GFA was converted from the distributed file (e.g. a GBZ with `vg convert`), give the value of the distributed file and describe the conversion in `--source-note`. prep does not compute it |
| `--variant TEXT` | Graph variant (e.g. `full`, `clip`, `d9`) |
| `--builder TEXT` | How the graph was built (e.g. `Minigraph-Cactus`, `PGGB`, `Minigraph`). If omitted, guessed from the file name (GFA headers do not record it) |
| `--node-scale X` | Node length factor used when the DB is opened (`display.node_scale` in `manifest.json`, 0.1 to 6). Without it the `nodescale` step chooses one from the density. `auto` returns to the measured value |
| `--credits FILE` | Sources and citations of the data (JSON), shown in the viewer under Sources & citation. Entries prep can derive (the input graph, the graph builder, the tools and library used to classify insertions) are added automatically; entries in the file with the same `key` override them. A new file replaces the previous one as a whole. Format: [Sources and citation](db-format.md#sources-and-citation-credits) |

The name, size and modification time of the input GFA are recorded automatically when `--gfa` is given to `run` (no content hash is computed). For older DBs without this record, `relabel --gfa FILE` adds it afterwards.

Options of `relabel` only: `--gfa FILE` (above) and `--show` (print without changing anything).

### Renaming (rename)

```bash
amipa prep rename --out mc-grch38-v1.amipa --name hprc-v1.0-mc-grch38 [--new-out DIR] [--dry-run]
```

Renames `<old>.db*` (including directories such as `.distill`) to `<new>.db*`, moves the DB directory to `--new-out` (default: `<new>.amipa` if the current directory is named `<old>.amipa`, otherwise unchanged), and rewrites every place that records the name or absolute paths:

- `db_meta` of the main DB (the build command line and inputs), `read_src.path` (location of the read files) and `read_meta` in `.reads`, and the meta tables of `.tiled`, `.trav` and other sidecars
- `state.json` (step outputs and command lines) and `manifest.json` (name, file names, size and sha256 of rewritten files)
- the pairing check of `.rlabel` (`reads_size`) when the size of `.reads` changed

After renaming, `run` and `add-*` do not rerun any step (keys are matched against the keys from before the rename; the record is `renames` in `state.json`). Applying `rename` to a DB copied as a whole to another place also updates the old location in these records (to keep the name, pass the current location to `--new-out`).

Do not use it while a viewer has the DB open. After renaming, the URL parameter `db=` uses the new file name; if a serving directory holds links to the DB files, recreate them. `--dry-run` lists the tables and files that would change.

### Resources and temporary space

| Option | Default | Meaning |
|---|---|---|
| `--threads N` | visible CPUs | Parallelism; affects bubble decomposition and layout. The hierarchy step always uses one thread for reproducibility |
| `--par-workers N` | 0 | Child processes for lod hap weights and the emit ribbon scan together (0 = lod min(--threads, 4), emit min(--threads, 8)) |
| `--hapw-workers N`, `--ribbon-workers N`, `--cascade-workers N`, `--trav-workers N`, `--genes-readers N`, `--insann-rm-procs N` | 0 (step default) | Per-step child processes or threads. They do not change the output and are not part of the step keys. When one job runs every step, lower the parallelism of short steps so that the largest step's virtual memory fits the job limit (s_vmem × slots on AGE). The genes step's default number of annotation readers is `--threads`, reduced to fit 60% of the job's virtual memory limit (15 GB per process, `AMIPA_GENES_READER_VMEM_GB`) or, without such a limit, 80% of the available memory (10 GB per process, `AMIPA_GENES_READER_RSS_GB`) |
| `--tmp DIR` | env `AMIPA_TMP`, else the first of `$TMPDIR` → `/tmp` → `<out>/work/tmp` with enough space | Where the main DB is assembled. A fast node-local disk is best. The genes step also builds and uses `.genes` here and copies it to the output once at the end, when this directory is on a different filesystem from the output and has room for it |
| `--spill DIR` | env `AMIPA_SPILL`, else same as `--tmp` | Where haplotype ribbons and similar data spill to disk. Sequential writes, so a shared filesystem is fine, but it can need far more space than the DB |
| `--mem-gib N` | 60% of available memory | Memory budget for layout |
| `--ribbon-disk` | off | Compute haplotype ribbons on disk, keeping memory roughly proportional to the node count (large graphs) |
| `--hash-limit-gb N` | 2 | Files larger than this get no sha256 in `manifest.json` |

### Bubble decomposition and hierarchy

| Option | Default | Meaning |
|---|---|---|
| `--decomposer {bubblefinder,billi}` | env `AMIPA_DECOMPOSER`, else `bubblefinder` | Tool that finds bubbles (regions that branch and merge again). See [Preprocessing steps](pipeline.md#finding-bubbles) |
| `--bubblefinder PATH` | env `AMIPA_BUBBLEFINDER`, else `BubbleFinder` on PATH | BubbleFinder executable |
| `--billi PATH` | env `AMIPA_BILLI`, else `billi` on PATH | Billi executable (not in the distributed image) |
| `--flood {through,legacy}` | `through` | How nodes inside bubbles are assigned when building the hierarchy. `legacy` is the old behaviour (misses the interior of an outer bubble beyond an inner one); use it only to reproduce old DBs |
| `--min-comp N` | 1000 | Connected components with fewer nodes are treated together as small fragments in the hierarchy and layout |

Changing the decomposer reruns bubble decomposition and everything after it. The decomposer used is recorded under `lod` in `manifest.json`.

### Layout tuning

Normally leave these at their defaults.

| Option | Default | Meaning |
|---|---|---|
| `--layout-init {pmds,path,random}` | `pmds` | Initial placement: `pmds` is PivotMDS, `path` lays nodes out in 1D by their position in the paths |
| `--epochs N` | 30 | Layout iterations |
| `--seed N` | 1 | Random seed |
| `--pivots N` | 400 | Number of layout pivots per component. Where a component does not fit in `--mem-gib`, fewer are placed and balls of several sizes fill in |
| `--ball-coverage K` | 170 | Number of balls (pivots that constrain only nearby nodes), given as the average number of balls covering a node. 0 turns balls off |
| `--ball-levels N` | 0 | Number of ball sizes. 0 is automatic (one size where all pivots fit; as many as needed to cover the missing pivots otherwise). 1 always uses one size |
| `--ball-level-ratio X` | 4 | Ratio of ball radii between sizes |
| `--ball-level-coverage K` | 42 | Number of balls covering a node, for the second size and up |
| `--ball-mem-gib N` | 8 | Memory limit for balls, per component. 0 means no limit. When the limit applies, fewer balls are made and the log shows the actual number |
| `--ball-mem-frac F` | 0.4 | Where `--mem-gib` reduced the pivots of a component, the ball limit is raised to this fraction of `--mem-gib` |
| `--layout-edge-len {off,pathmed,framemed,both}` | `off` | How target edge lengths are set. `pathmed` uses the median distance along the paths between the edge's ends (keeps shortcut edges from overlapping distant regions). `framemed` does the same between pairs of nodes that each path passes only once. `both` combines them |
| `--layout-edge-len-cap X` | 1000 | Upper bound of `pathmed` target lengths |
| `--layout-edge-len-frame-cap X` | 100000 | Upper bound of `framemed` / `both` target lengths |
| `--layout-path-only` | off | Lay out using distances along paths only |
| `--layout-path-term {hop,bp}` | `hop` | Distance unit for `--layout-path-only` (steps or bases) |
| `--layout-path-pairs N` | 0 | Pairs per iteration with `--layout-path-only` (0: steps within the component) |
| `--layout-node-coord TSV` | — | Table of a coordinate (bp) per node; layout distances become coordinate differences (experimental) |
| `--layout-coord-circular L` | 0 | Length (bp) if the `--layout-node-coord` coordinates are circular |
| `--layout-coord-smooth λ` | 1 | Strength of smoothing the `--layout-node-coord` coordinates to agree with neighbouring nodes (0 disables) |
| `--layout-coord-gap-min BP` | 20000 | Minimum gap for edges whose target length is taken from `--layout-node-coord` differences |

### Other

| Option | Default | Meaning |
|---|---|---|
| `--python PATH` | the Python running `amipa prep` | Python used to run the steps |
| `--template FILE` | the bundled empty template (env `AMIPA_TEMPLATE_DB`) | Empty DB that supplies the table definitions |
| `--json` | off | JSON output for `plan` |
