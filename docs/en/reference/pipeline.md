# Preprocessing steps

[日本語](../../ja/reference/pipeline.md)

`amipa prep run` turns a GFA into a multi-resolution DB through a series of steps. Each step's output stays in the DB directory (intermediate files in `work/`), so a run can be resumed ([Resuming](../setup/04-large-graphs.md#resuming)). Step names are the ones passed to `--from` and `--only` ([Commands and options](cli.md#step-control)).

```
GFA ─ distill ─▶ array intermediate ─ decompose ─▶ bubble tree
                     │                                   │
                     └──────────── lod ◀─────────────────┘
                                    │
                        resolution hierarchy ─ layout ─▶ coordinates ─ emit ─▶ multi-layer SQLite (main DB)
                                                                                    │
                     trav (Linear), genes, gfunc, ann, annot, reads, rlabel, xdepth ◀─┤
                                                                                    │
                                tiled (tile index) ─ cnvar (copy-number variation) ─ nodescale (node length) ─ bundle (inventory)
```

| Step | What it does | When it runs |
|---|---|---|
| `distill` | Load the GFA | always |
| `collapse` | Collapse trivial bubbles | `--collapse` |
| `decompose` | Find bubbles | always |
| `lod` | Build the resolution hierarchy | always |
| `layout` | Lay out in 2D | always |
| `emit` | Write the multi-layer DB | always |
| `trav` | Build the Linear index | when the graph has paths (off with `--no-trav`) |
| `genes` | Map per-strain genes onto the nodes each strain traverses | `--gff-dir` |
| `gfunc` | Add full names and functional classes to genes | `--gene-func-taxon` and `--gene-info` (or `prep upgrade --only gfunc` on an existing DB) |
| `ann` | Store reference annotations | `--ann-rmsk`, `--ann-vcf`, `--ann-bed` |
| `annot` | Map reference annotations onto nodes | `--band`, `--gene`, `--region` (graphs with paths) |
| `reads` | Import reads | `--reads` |
| `rlabel` | Label reads | `--read-labels` |
| `xdepth` | Count read depth | when reads and the Linear index exist |
| `tiled` | Build the tile index for drawing | always (without it, via `--no-tiled`, the DB cannot be viewed) |
| `cnvar` | Summarise copy-number variation among haplotypes for each layer | when the tile index exists (or `prep upgrade --only cnvar` on an existing DB) |
| `homol` | Find homologous pairs near each other in the layout | `--homol` (or `prep upgrade --only homol` on an existing DB) |
| `nodescale` | Choose the default node length | when the tile index exists (or `prep upgrade --only nodescale` on an existing DB) |
| `bundle` | Write the inventory | always (rebuilt last) |

## Loading the GFA

Step: `distill`

Parses the GFA once and turns nodes, edges, paths and sequences into arrays indexed by dense integer numbers. Later steps never open the GFA again; at whole-genome scale this is the only full pass over it.

- Reads `.gz` and `.zst` directly.
- Stops with an example if any L line overlaps (CIGAR other than `0M` or `*`).
- Records the GFA header `RS:Z` (reference samples) for choosing the reference ([How the reference is chosen](../setup/03-your-data.md#how-the-reference-is-chosen)).
- If some segment ids are not integers, numbers the segments internally in S-line order and writes the original names to `<db>.segnames`.

## Collapsing trivial bubbles

Step: `collapse` (only with `--collapse`)

Writes a GFA in which runs of single-base branches such as SNPs (chains of trivial bubbles) are collapsed into single nodes, and loads it again. Later steps see only the collapsed graph. Allele differences and the mapping to the original nodes go to `<db>.collapse`.

## Finding bubbles

Step: `decompose`

Finds the nested bubbles of the graph (regions that branch and merge again) and writes them as a tree, using one external tool (`--decomposer`).

| Decomposer | Characteristics |
|---|---|
| `bubblefinder` (default) | Ultrabubbles from [BubbleFinder](https://github.com/algbio/BubbleFinder). Fastest and lightest (minutes and tens of GB at whole-genome scale). By definition it does not report bubbles containing cycles (tandem repeats, parts of circular genomes), so those regions become a fragmented hierarchy in the next step |
| `billi` | Panbubbles from [Billi](https://github.com/at-cg/billi). Also finds bubbles with cycles and reports nesting more accurately. Several times slower and heavier than BubbleFinder; single-threaded |

Both outputs are converted to the same format, which is all the next step uses. Paths (P and W lines) are removed before decomposition. The decomposers stop on connected components without ends (pure cycles); only then each such component is opened at one unbranched node, the run is repeated, and the result is mapped back to the original nodes.

The distributed image does not include Billi (its repository has no license statement, so it cannot be redistributed). To use Billi, obtain and build it yourself and pass its location with `--billi` (or the environment variable `AMIPA_BILLI`).

The tools name bubbles differently (BubbleFinder: ultrabubble; Billi: panbubble); AMIPA calls both "bubbles".

## Building the resolution hierarchy

Step: `lod`

Merges the bubble tree and the graph's community structure (Infomap) into one tree that decides which nodes are shown at which resolution. Each level of this tree is called a layer. In coarser layers, one node on screen stands for more of the original nodes.

Each node is assigned to the deepest bubble that contains it (bubbles are processed from the deepest, walking the interior from entrance to exit; when walking an outer bubble, parts already assigned to inner bubbles are passed through). Bubble nesting alone gives uneven granularity, and communities alone do not follow biological structure, so both are combined.

This step is fixed to one thread for reproducibility (running it in parallel changes the result).

## Laying out in 2D

Step: `layout`

Computes 2D coordinates from the graph's connectivity alone (stochastic gradient descent initialised with PivotMDS). The layout is not forced into the genome's one-dimensional order, so the nesting of bubbles stays visible. This step and bubble decomposition are the only ones that use many cores. Tuning options: [Layout tuning](cli.md#layout-tuning).

Two kinds of pivots shape the layout. Global pivots (`--pivots`, 400 per component) hold the graph distance to every node and set the large-scale shape. Balls hold distances only to nearby nodes and set the fine shape between pivots. The number of balls is given as the average number of balls covering a node (`--ball-coverage`).

The distance table of the global pivots has size "pivots × nodes". In a giant component that does not fit in the memory budget (`--mem-gib`), fewer pivots are placed. Such a component gets balls of several sizes, which cover the scales the missing pivots would have handled. Graphs whose components are single chromosomes normally keep all 400 pivots and one ball size. Graphs where several chromosomes are joined into one component (180 million nodes in the T2T ape graph) are the case this handles.

## Writing the multi-layer DB

Step: `emit`

Writes the nodes and edges of each layer to SQLite, together with search indexes, reference coordinates, sequences, and haplotype coverage (which haplotypes pass which nodes). The spatial index is not stored in the main DB; the later `tiled` step writes it to a separate file.

This step is dominated by random writes, so pointing `--tmp` to a fast local disk speeds it up considerably (building directly on a shared filesystem waits on the network).

## Building the Linear index

Step: `trav`

Builds the data for the Linear panel at the bottom of the page, which compares order, orientation, deletions and duplications across haplotypes row by row.

- Anchor: a node that a haplotype passes exactly once and that most haplotypes pass in the same order. Anchors are the landmarks that align the haplotypes.
- Shared axis: the horizontal axis shared by all haplotypes, obtained by ordering anchors as most haplotypes pass them. The horizontal axis of Linear is this axis.
- Traversal: a stretch where one contig moves monotonically along the shared axis. A contig passing the same stretch twice has two traversals (a duplication).

The reference path's order determines the orientation of the shared axis and the order of chromosomes. Along with `<db>.trav`, range indexes (`.travx`, `.xtiles`, `.anc`, `.refx`) and a level-of-detail pyramid (`.linlod`, so that wide Linear windows are drawn with disk access proportional to the number of screen columns) and per-haplotype copy number (`.cnv`, counting excluded contigs too) are built ([DB format](db-format.md)).

## Mapping per-strain genes onto nodes

Step: `genes`

Streams the per-strain GFFs (GFF3/GTF) and maps lines whose seqid is a contig of a graph path onto the nodes that path traverses (memory depends on the number of lines in the graph, not on the GFF size). When there are several annotation files, `--threads` processes load one file each in parallel and a single writer writes `<db>.genes` once. Memory is needed for each file loaded at the same time (about 10 GB per file for HPRC whole-genome per-haplotype annotations); lower `--threads` if it does not fit. For paths without annotation, genes of annotated paths are mapped onto the nodes those paths traverse, using shared nodes (projection). Then the gene search index and, for each projected gene, a loss-of-function indication (from assembling and translating the CDS) are precomputed ([DB format](db-format.md#genes)). This precomputation also uses `--threads`: CDS assembly and alignment to the reference run in parallel per path.

## Adding full names and functional classes to genes

Step: `gfunc`

Only with `--gene-func-taxon` and `--gene-info`. Matches the genes of the reference annotation to NCBI Gene genes and writes their full names and a coarse functional class derived from GO annotations to `<db>.gfunc` (the Description and Class columns of the Genes list in the viewer). It reads only the reference-annotation gene rows of `<db>.genes` and their GFF attributes, and the local `gene_info`, `gene2go` and `go-basic.obo`; nothing is queried externally. The matching order and the classes are described in [Gene full names and functional classes](../setup/03-your-data.md#gene-full-names-and-functional-classes-optional).

The viewer looks genes up by name and locus (lower case, also without the version suffix), so the file stays usable when `.genes` is rebuilt.

Measured on HPRC v2.0 (GRCh38 GENCODE plus per-haplotype CAT, 260,000 reference-annotation genes): about 7 minutes (mostly reading GFF attributes from `.genes`), 0.8 GB of memory, 5 to 6 MB of output.

## Storing reference annotations

Step: `ann`

Keeps the RepeatMasker table and the samples' VCF and BED files in reference coordinates (`<db>.ann`). The viewer matches them against the reference position of each column in the Bases level of Linear. Lines on contigs not on the reference path are skipped.

## Classifying strain-side insertions

Only with `--insann-lib`. Spells out the sequence that Linear passes have and the reference lacks (and reference-only sequence) from `.distill`, runs RepeatMasker (curated Dfam library) and minimap2 (against the spelled reference path) locally, and writes labels, hits, sequences and sources to `<db>.insann`. Nothing is sent to outside services. On a whole genome, RepeatMasker takes most of the time.

## Mapping reference annotations onto nodes

Step: `annot`

Loads chromosome band tables, GTF/GFF3 and BED, and maps them onto nodes by following the reference path (not built for graphs without paths). No external tools are used. The main DB is not modified; the result goes to `<db>.annot`.

## Importing reads

Step: `reads`

Repacks the GAF as seekable zstd (independent compressed blocks of 256 KiB plus a table of their positions) and stores only the index in `<db>.reads`. For display, only the needed block is decompressed to extract a line. Tags not used for display (`bq:Z` by default) are not stored, so the same content fits in 1/8 of BGZF. Before importing, the match rate between GAF node names and the DB is checked.

Samples (GAF files) are processed in parallel within `--threads`. Within a sample, gzip decompression, parsing and zstd compression also run side by side. The number of samples processed at the same time is chosen from the available memory (about 4 GB per sample for a human whole-genome graph). The temporary directory (`--tmp`) holds intermediate files about the size of the index (if they do not fit, they are placed next to the output). When the Linear index exists, the material for the read depth (`xdepth`) is produced in the same pass, so the `xdepth` step opens neither the GAF nor the index again.

The lines of the stored reads are sorted by position on the Linear horizontal axis (the smallest position among the nodes the line passes that have a position on the axis; by node number when there is no Linear index). Alignment numbers are assigned in the same order, so lines and index entries of reads passing the same region sit close together, which also improves compression. Sorting is done per sample by writing fixed-size memory blocks to the temporary directory and merging them (an external sort), so memory does not depend on the size of the GAF. `--tmp` additionally holds intermediate files of about a third of the decompressed GAF.

## Labelling reads

Step: `rlabel`

Maps a `read name<TAB>label` table onto the alignment numbers of the read index and writes `<db>.rlabel`. Alignments and the tile index are not rebuilt.

## Counting read depth

Step: `xdepth`

For each position on the shared axis, counts the alignments spanning it per sample, and stores coarse levels (averages over 1, 64 and 4,096 positions). Read coverage over wide ranges can then be drawn from these values alone.

## Building the tile index

Step: `tiled`

Writes a separate file (`<db>.tiled`) in which nodes and edges of each layer are reordered by tile (Z-order). Fetching the visible range, estimating counts, haplotype filtering and edge widths (haplotype and read counts) all come from here. A rectangle on screen becomes a contiguous range of the file, so fetching the visible range stays fast even for large DBs on network filesystems. It is the viewer's only spatial index; without it the DB cannot be opened. It is rebuilt when reads are added.

## Finding homologous pairs

Step: `homol`

Only with `--homol`. Finds pairs of nodes that share sequence and lie near each other in the layout, layer by layer, and writes them to `<db>.homol` for the viewer's Homology lines. It uses only the graph: node sequences from `.distill`, the resolution hierarchy and the layout coordinates (`<db>.ncol`), and the tile grid of `<db>.tiled`. Annotations and paths are not used, so it also works on graphs without paths, and its cost depends on the amount of node sequence, not on the number of strains.

1. k is chosen from the graph (11 to 31): the k that maximises the fraction of node sequence covered by k-mers that are not expected to occur elsewhere by chance. k-mers are taken within single nodes only.
2. For each k-mer, d is the number of distinct nodes containing it. k-mers with d from 2 to 32 are used, each with weight 1/(d−1); more frequent k-mers (high-copy repeats) are ignored.
3. In each layer, nodes are mapped to the layer's node, and each k-mer counts once for each pair of distinct nodes containing it. Pairs farther apart in the layout than R = 300 × the typical node spacing of that layer (median nearest-neighbour distance) are not formed at all (`--homol-rmult`).
4. The summed weight of a pair is compared with the value expected by chance from the sizes of the two nodes (Poisson upper tail, as −log10 p). A pair is kept if it shares at least 4 k-mers and its score is at least 10, or if a pair of nodes below it in a finer layer has a score of at least 100 (evidence is carried up the hierarchy, column `best`) (`--homol-min-score`). Only pairs within the distance limit are used: the step looks for homology between routes that are relatively close in the layout.

The step is not run by default. Built-in Rust code does the counting in parallel (`--threads`); without it, an equivalent Python implementation gives the same output, more slowly. The prep container always uses the Rust code.

Measured on HPRC v1.0 Minigraph-Cactus (GRCh38): chr20–22 (4.8 million nodes) took 61 s and 9.5 GB of memory with 16 threads; the whole genome (81 million nodes) took 7 to 12 minutes and 18 GB. Compared with the known segmental duplications of GRCh38 (used for evaluation only), with the default settings 95% of the duplicated pairs less than 1 Mb apart and 97% of those farther apart on the same chromosome were linked in some layer. Pairs on different chromosomes are laid out far apart and are mostly not linked (32%).

## Summarising copy-number variation

Step: `cnvar`

Builds the data for Graph › Copy number › Color by variation. It reads `node_hap_mult` from the main DB (per-haplotype copy number, only values of 2 or more), `<db>.ncov` (number of haplotypes passing each node), `<db>.ncol` (layers and parents) and `.distill` (leaf lengths), and writes the sidecar `<db>.tiledcn` with the same key as `.tiled`. Path tokens are not read. The copy number of a haplotype is the sum over all its contigs, including the redundant contigs hidden in Linear.

1. For each leaf node, the distribution of copy numbers among haplotypes (×0, ×1, ×2, …) is taken. Only haplotypes passing the smallest ancestor of 1 Mb or more that contains the leaf are counted, so haplotypes lacking the whole region are not counted as ×0.
2. The mode is chosen (ties prefer ×1, then ×0, then values of 2 or more). The shares of haplotypes above and below the mode, multiplied by the leaf length, are summed up to the parents.
3. The value of each node is the largest length-normalised value among the nodes of 5 kb or more down to 2 layers below it (itself included), so CNVs are not lost in coarse layers. Looking deeper would let small changes colour the whole zoomed-out view. Nodes shorter than 5 kb take the value of their smallest ancestor of 5 kb or more. Rows below 1% for both directions are not written.

The tile key of each node is computed from its coordinates with the same formula as the tile index; only the list of large nodes is read from the tile index. For DBs without copy numbers (e.g. no paths), an empty sidecar recording the reason is written.

Measured on HPRC v2.0 Minigraph-Cactus (GRCh38, 464 haplotypes, 245 million nodes): 9 min 33 s with 1 thread, 39 GB peak resident memory, 2.6 GB output (43.6 million rows). Known CNVs (AMY1, LPA, SMN1 and SMN2, UGT2B17) rank in the top 4% (mostly the top 1%) of node values in every layer from 4 to 14.

## Choosing the default node length

Step: `nodescale`

The viewer draws each node as a bar along the node's direction. In dense graphs the bars overlap and cannot be told apart, so this step chooses the length factor used when the DB is opened (the default of "node length" in the settings). For each layer it picks 12 square windows the size of one screen where nodes are, reads them from the tile index, and for each factor 1, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.15 and 0.1 computes the fraction of bars in the window that cross another bar. The default is the largest factor for which the median of this fraction over all windows is at most 0.05. It is written to `display.node_scale` in `manifest.json` (nothing is written when it is 1).

Only one row of statistics from the main DB and the windows of the tile index are read, never the whole DB: 30 seconds on a whole genome (HPRC v2.0, tile index 108 GB). After 15 minutes the windows measured so far decide. A value given with `--node-scale`, or one written by hand into `manifest.json` (without the `node_scale_basis` field), is kept.

## Writing the inventory

Step: `bundle`

Writes `manifest.json` (version, contents, size and sha256 of each file). It is rebuilt last whichever steps ran.
