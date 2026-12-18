# DB format

[日本語](../../ja/reference/db-format.md)

An AMIPA DB is one directory: the main DB (multi-layer SQLite) and companion files placed next to it (sidecars). Copy the whole directory and it opens on another machine as is. The step that writes each file is in [Preprocessing steps](pipeline.md).

## Directory contents

```
graph.amipa/
  manifest.json        inventory (version, contents, size and sha256 of each file, display name, provenance)
  graph.db             main DB (multi-layer SQLite)
  graph.db.tiled       required: tile index for drawing (the viewer's only spatial index)
  graph.db.ncov        coverage: which haplotypes and contigs pass each node (DBs with cov_format=hapcov1; below)
  graph.db.ecov        coverage: haplotypes passing edges that cannot be derived from the end nodes (same)
  graph.db.distill/    optional: path walks and sequences (input for the Bases level of Linear)
  graph.db.annot       optional: reference annotations mapped onto nodes (bands, genes, regions)
  graph.db.reads       optional: read alignment index (append-only chunks; samples can be added later)
  graph.db.trav        optional: Linear index (anchors, shared axis, traversals, boundaries); built by default when there are paths
  graph.db.travx       optional, built with .trav: range index over the shared axis (plus the array file .travx.arr) and per-atom counts (atom_stats)
  graph.db.linlod      optional, built with .travx: level-of-detail pyramid for wide Linear windows (per-haplotype summaries over bins of the shared axis, each level twice as coarse)
  graph.db.xtiles      optional, built with .trav: traversals grouped by tiles of the shared axis
  graph.db.anc         optional, built with .trav: original node → ancestors on each layer
  graph.db.refx        optional, built with .trav: anchor points between path coordinates and positions on the shared axis (coordinate jumps, BED export)
  graph.db.excl        optional, built with .trav: intervals on the shared axis of excluded (redundant) contigs (drawn as overlaps in the dot plot panel)
  graph.db.cnv         optional, built with .trav: copy number per haplotype and segment (Linear copy-number bands) and traversals of excluded contigs
  graph.db.tiledx      optional: positions of nodes on the shared axis, in the same order as .tiled (when Linear exists)
  graph.db.tiledcn     optional: copy-number variation among haplotypes, in the same order as .tiled (Graph › Copy number › Color by variation)
  graph.db.xdepth      optional: read depth per position on the shared axis (with reads and .trav)
  graph.db.genes       optional: per-strain genes; keeps the input GFF complete (below)
  graph.db.genex       optional, built with .genes: gene model index and loss-of-function indications
  graph.db.gdens       optional, built with .genes: gene density (the gene band of the Linear overview)
  graph.db.gsearch     optional, built with .genes: gene search index (one entry per reference gene; haplotype genes
                       without a reference counterpart are grouped by the gene they were annotated from, CAT source_gene)
  graph.db.gfunc       optional: gene full names and functional classes (from NCBI Gene and GO; with --gene-func-taxon; Genes list in the viewer)
  graph.db.insann      optional: classification of strain-side insertions (RepeatMasker + Dfam, minimap2, with sources)
  graph.db.ann         optional: annotations in reference coordinates (RepeatMasker repeats, sample variants and benchmark regions)
  graph.db.homol       optional: homologous node pairs near each other in the layout, per layer (with --homol; the viewer's Homology lines)
  graph.db.segnames    optional: internal node names ↔ original segment names (only for non-integer ids)
  graph.db.rlabel      optional: read labels (e.g. paternal / maternal)
  graph.db.collapse    optional: differences of collapsed bubbles and mapping to original nodes (with --collapse)
  graph.db.ncol        optional: some columns of the main DB's nodes as plain arrays in row order (used by later preprocessing steps; not used by the viewer)
  reads/               optional: read records (seekable zstd GAF)
  work/                intermediate files and logs (used for resuming; can be removed before distribution)
  state.json           which steps have finished
```

Terms:

- Layer: a resolution level. In coarser layers, one node stands for more of the original nodes. Nodes of the finest layer (leaves) correspond to the segments of the original graph.
- Anchor, shared axis, traversal: the concepts behind the horizontal axis of Linear ([Preprocessing steps](pipeline.md#building-the-linear-index)).

## Rules

- Sidecars belong to one main DB and are matched by file name, `<main DB file name>.<kind>`. Mixing files from different builds makes indexes point to the wrong places and break silently. Move the whole DB directory. When renaming, rename the sidecars to match.
- `manifest.json` records the sha256 of each file, so mix-ups can be detected (files larger than `--hash-limit-gb` are skipped).
- Rename a DB with `amipa prep rename` (renaming only the files leaves the locations recorded in `.reads` and elsewhere out of date).
- `.distill` must be a real directory, not a symbolic link; a link breaks as soon as the DB is moved to another machine.
- Read records (`reads/`) are located relative to the index, so they follow when the DB is moved.
- Read records are not the input GAF as is. They are repacked into independent zstd blocks so that single lines can be extracted, and tags not used for display (base qualities `bq:Z` by default) are dropped. Dropped tags are recorded in the index as `read_meta.dropped_tags`. `zstd -d` decompresses them directly (the trailing position table is skipped). Lines are not in GAF order but sorted by position on the Linear horizontal axis (see [Read index](#read-index)).
- `.tiled` is required. If it is missing, older than v4 or empty, the DB cannot be viewed (rebuild with `amipa prep add-tiled`).
- The main DB is named `<name>.db`. Older DBs named `<name>.layered.db` are still supported.

## Display name and provenance in manifest.json

`label` is the name shown in the viewer's DB list (`null` if unset; the list then shows the file name). `provenance` records which graph the DB was built from, what was added and with which version; the viewer shows it in the DB info (the ⓘ next to the list). Change it with `amipa prep relabel` (the DB is not rebuilt).

| Field | Content | Source |
|---|---|---|
| `source.gfa`, `bytes`, `mtime` | File name, size and modification time of the input GFA (no absolute path) | Automatic with `run --gfa`; for older DBs from the record in `.distill/meta.json` |
| `source.url`, `md5`, `note`, `variant` | Where it came from, md5, free text, graph variant (full, clip, ...) | `--source-url`, `--source-md5`, `--source-note`, `--variant` |
| `source.header` | H lines of the GFA (first few lines) | Automatic |
| `graph.builder`, `builder_basis` | How the graph was built and on what basis (`given` = specified, `file name` = guessed from the file name) | `--builder` or guessed |
| `graph.reference` | Sample of the reference path | Step command lines |
| `graph.n_haplotypes`, `n_samples`, `n_paths` | Number of haplotypes (PanSN sample and hap pairs), samples and paths | Path names in `.distill` |
| `graph.n_segments`, `n_links` | Number of segments and links | `.distill/meta.json` |
| `prep.emitter_rev`, `stage_revs`, `manifest_rev` | prep version that built the main DB, that ran each step, and that wrote the manifest | Automatic |
| `built_at`, `updated_at` | When the main DB was built; when the last step finished | Automatic |
| `annotations` | File names of annotation inputs (`gene`, `band`, `region`, `gff_index`, `rmsk`, `vcf`, `bed`, `insann_lib`) and the tools and versions used to classify insertions (`insann_sources`) | Step command lines, `sources` table of `.insann` |
| `reads` | Read samples, number of alignments, file names of the input GAFs | `.reads`, step command lines |
| `renamed_from` | Names before renaming (oldest first) | `amipa prep rename` |
| `credits` | Sources and citations of the data (below) | Derived by prep, then `--credits` |
| `credit_line` | One line shown at the corner of the graph view (e.g. `Data: HPRC, GENCODE, UCSC`) | `--credits`, or built from the `provider` of entries other than software |
| `credits_file` | File name and sha256 of the `--credits` file | `--credits` |

### Sources and citation (credits)

The viewer shows `credits` in the DB info under Sources & citation, with links, license or terms, citations (with a copy button) and acknowledgement texts. When `credit_line` is set, a one-line credit appears at the lower right of the graph view; clicking it opens that section. Settings → About the data lists the sources of all DBs on the server together with a short disclaimer.

prep adds the entries it can derive: `graph` (input GFA and `--source-url`), `tool:<builder>` (Minigraph-Cactus, PGGB or Minigraph, with the paper), and for DBs with `.insann` `tool:repeatmasker`, `repeat-library:dfam` and `tool:minimap2`. Everything else (annotation files, variant calls, reads, assemblies, terms of use) is supplied with `--credits`:

```json
{
  "credit_line": "Data: HPRC, GENCODE",
  "credits": [
    {"key": "graph", "role": "graph", "name": "HPRC Release 1 Minigraph-Cactus graph (v1.0)", "provider": "HPRC",
     "url": "https://...", "license": "Public domain (HPRC data use statement)", "terms_url": "https://humanpangenome.org/data-use/",
     "citation": [{"text": "Liao WW, et al. A draft human pangenome reference. Nature 617, 312-324 (2023).", "doi": "10.1038/s41586-023-05896-x"}],
     "acknowledgement": "We would like to acknowledge the Human Pangenome Reference Consortium ..."},
    {"role": "annotation", "name": "GENCODE release 46", "provider": "GENCODE", "version": "46", "url": "https://..."},
    {"key": "tool:minimap2", "omit": true}
  ]
}
```

| Field | Meaning |
|---|---|
| `role` | One of `graph`, `assembly`, `annotation`, `reads`, `variants`, `repeat-library`, `tool`, `other` (required). The viewer groups entries by role |
| `name` | What the entry is (required) |
| `key` | Identifier used for merging. An entry whose key matches one derived by prep overrides its fields; `"omit": true` removes it. Default: `<role>:<name>` in lower case |
| `provider`, `version`, `url`, `accession` | Who distributes it, release, where to get it, accession numbers |
| `license`, `license_url`, `terms_url` | License or terms of use, and links to them |
| `citation` | Text, an object `{"text", "doi"}`, or a list of them. A `https://doi.org/` prefix is removed |
| `acknowledgement` | Acknowledgement text requested by the provider, verbatim |
| `notes` | Anything else (e.g. how the file was converted) |

Top level: `credit_line` (optional), `credits` (list; a bare list is also accepted), `replace_defaults` (`true` to drop the entries derived by prep). Unknown fields are reported and ignored. `amipa prep relabel --out DIR --credits FILE` updates an existing DB without rebuilding it; `--credits ""` removes the supplied entries. Examples for public pangenomes are in `examples/credits/`.

Check the terms of each source before serving data publicly; the entries record what the providers state, and the viewer only displays them.

The viewer returns these through `GET /api/dbinfo` (display names for the list) and `GET /api/dbinfo?db=<file name>` (provenance). When the serving directory holds links to each DB's files, the `manifest.json` in the directory the links point to is used (only if its `db` field matches). When only the main DB is copied elsewhere for serving, place `<db file name>.manifest.json` (a link to or copy of the DB's `manifest.json`) next to it; it takes precedence.

## Main DB

Multi-layer SQLite.

| Table | Content |
|---|---|
| `nodes` / `edges` | Nodes and edges of each layer (coordinates, radius, orientation, size, coverage) |
| `stats` | Node count per layer and the calibration of which layer to show at which zoom |
| `contig_dict` / `contigcov_meta` | The list of contigs (numbered in sample, haplotype, contig order) |
| `ref_contigs` / `nodes.ref_bp` | Reference coordinates (coordinate search and display) |
| `leaf_seq` | Sequences of leaf nodes |
| `db_meta` | Version, build time, list of features (`features`) |

In `nodes`, the row order (rowid) is by layer and, within a layer, in tree order; `(layer_index, node_name)` is unique (index `idx_nodes_pk`). In `edges`, `(layer_index, source, target)` is unique (`idx_edges_pk`). DBs built before 2026-11 had these as the tables' primary keys (implicit indexes); the contents and the way to query them are the same.

`node_hap_mult` (per-haplotype copy number) holds only haplotypes with cn ≥ 2 when `db_meta.hap_mult_min_cn` is 2. For leaf and flubble nodes (`nodes.kind` 0 and 2), a haplotype that passes the node (in the coverage haplotype set below) but has no entry has cn 1. Older DBs without `hap_mult_min_cn` hold every passing haplotype (cn ≥ 1).

## Coverage (which haplotypes and contigs pass nodes and edges)

Used by ribbons, filtering, the list of paths through a node, and copy-number display. The layout is given by `db_meta.cov_format`.

- `hapcov1` (default from 2026-11): two sidecars.
  - `graph.db.ncov`: `ncov(node_rowid, hb, hs, q, x)` holds, per node, the set of passing haplotypes `hs` (the shortest of: ascending array, its complement, a bitset, or "all"; the first byte gives the form), its size `hb`, and the per-haplotype coverage fraction `q` (NULL if all are 255; otherwise the most common value plus the haplotypes that differ). The passing contigs are looked up from `nctg(hap, lo, contig)` (for each haplotype, where its contig changes along the node row order) and the row's `x` (the second and later contigs of the same haplotype, as 4-byte ids).
  - `graph.db.ecov`: `ecov(edge_rowid, hs)` holds only edges whose haplotype set differs from the intersection of the two end nodes' sets. For all other edges the set is that intersection.
- `f0` (older DBs): `node_contig_cov` and `edge_contig_cov` in the main DB, one row per node or edge listing the passing contig ids and coverage fractions. The viewer still supports these.

The viewer offers only the features that `features` and the files present allow. Missing parts do not break the whole; only that feature is disabled.

The old spatial index (`nodes_rtree`) and haplotype-filter index (`.hapidx`) are not used. If an older DB has them, the viewer ignores them; the spatial index is in `.tiled`.

## Tile index

`graph.db.tiled`. Nodes and edges of each layer reordered by tile (Z-order), with masks for haplotype filtering. Edge rows also carry haplotype counts and read support, so edge widths can be drawn without looking up the main DB or `.reads` per edge. `schema` in `meta` is the format version.


### Copy-number variation

`graph.db.tiledcn` (step `cnvar`). Table `cn(layer, mkey, id, g, l, v, h)` has the same key as `nodes_t` in `.tiled` (rows of `nodes_big` have `mkey` −1); the viewer reads the same ranges only when `/nodes` is called with `nx=cn`.

- `g`, `l`: the color values, the share of sequence with more or fewer copies than the mode (per mille). For nodes of 5 kb or more, the maximum over their parts of 5 kb or more down to 2 layers below (`meta.peak_depth`); shorter nodes take the value of the nearest ancestor of 5 kb or more
- `v`: bp per haplotype differing from the mode in the node itself (gain plus loss)
- `h`: the most variable leaf below, `n<id>|E|mode|counts of ×0,×1,×2,×3,×4+|max` (E is the number of haplotypes counted)
- Nodes whose `g` and `l` are both below `meta.store_min` (default 10‰) have no row
- If `meta.tiled_size` does not match the size of `.tiled`, the viewer does not use it. A file with `meta.skipped` (DB without copy numbers) is empty and the viewer does not offer the coloring

## Genes

`graph.db.genes`. Keeps each strain's GFF3 as is, with tables the viewer uses to place genes, CDS and exons on each row. Of the input GFF, every line whose seqid is on a graph path and every `#` line is kept, and `GET /api/trav/gff?db=&acc=` writes it back unchanged (`acc` is the annotation file name, i.e. the path sample, or `sample#hap` for a per-haplotype file). Lines with seqids not in the graph are skipped. When built with `--gff-attrs compact` (`meta.gff_attrs`), lines with a parent have fewer attributes than the input, and lines of the types in `--gff-skip-types` (`meta.gff_skip_types`) are absent.

| Table | Content |
|---|---|
| `feature` | Every GFF data line: the 9 columns as is (`attrs` is column 9 verbatim), `id`, `parent` (row of the first Parent), `gid` (owning gene), `lineno` |
| `feature_tok` | Path range of each line (only lines whose seqid is on a graph path) |
| `gff_header` | Lines starting with `#` (`##gff-version`, `##sequence-region`, ...) |
| `gene` / `gene_tok` | Units the viewer draws (gene, pseudogene, RNA, ...; CDS merged into gene) and their path ranges. Genes projected to unannotated paths through shared nodes carry `proj` (source) and `frac` (match fraction). A haplotype's own gene linked to a reference gene through `source_gene` carries `orth` (the reference gene's `gid`) |
| `path_gff` | Paths with an annotation file (`pid`, annotation name `src`, file name `file`). Only other paths receive projected genes |

`meta.format` 2 or higher means `feature` and the tables after it exist; 4 or higher adds `orth` and `path_gff`. With format 1, gene-level display still works.

Sidecars with `meta.format` 5 (from 2026-12) keep the text of the GFF lines in zstd blocks and only numbers in the per-line table. The viewer reads 4, 5 and 6.

| Table | Content (format 5) |
|---|---|
| `gffblk` | Each strain's export lines (including `#` lines, in the order of `GET /api/trav/gff`), zstd-compressed about every 4 MiB (`txt`), and the `fid` of each line (`fids`: int32 numbers within the annotation file, 0 for `#` lines; add `fo` to get the `fid`). `f0`, `f1`, `l0` and `l1` are the smallest and largest `fid` and line number in the block. A strain's export is the concatenation of its blocks; one line's attributes come from decompressing the block that holds its line number (`feat.lineno`; two blocks when equal line numbers straddle a boundary) |
| `facc` | For each annotation file (`acc`): the `fid` range `f0`–`f1`, line count `nfeat` and block range `b0`–`b1` |
| `feat` | Per-line numbers: `pid`, `start`, `end`, `parent`, `gid`, `lineno`, and codes of the text columns (`src`, `ty`, `sc`, `st`, `ph`, `sq`; values in `fdict(col, code, val)`, 0 is empty). Empty `sq` means the seqid is the path contig (`pcontig`). `sup` holds the CAT `rna_support` and `reference_support` (sum of 1 rna True, 2 rna False, 4 reference True, 8 reference False) |
| `feature` | A VIEW giving `feat` the column names of format 4 (`fid, pid, seqid, source, type, start, end, score, strand, phase, parent, gid, lineno`); no `attrs`, `id` or `acc` |
| `feat_id` | `id` values that differ from the `ID=` attribute (IDs filled in from GTF, for example). Other lines' `id` is the last `ID=` attribute |


Format 6 (the default from 2026-12) keeps the same values as format 5 in a smaller form. `gffblk`, `facc`, `fdict`, `pcontig` and `feat_id` are as in format 5, except that `gffblk.fids` is delta-coded (0 for `#` lines; otherwise the zigzag of the difference from the previous non-zero `fid`, plus 1). `feat`, `feature_tok`, the `feature` VIEW and the `feat` indexes are replaced by:

| Table | Content (format 6) |
|---|---|
| `fcol` | The rows of `feat` and `feature_tok` sorted by (`gid`, `fid`) and cut into blocks of about 2,048 rows at gene boundaries (`b`, smallest and largest `gid` `g0` and `g1`, row count `n`). `z` is one zstd frame holding the columns of the block (differences for `fid`, `gid`, `pid`, `start`, `lineno` and `s0`; `end` and `e0` as lengths; NULLs in a flag column). Rows without a gene come last, in `fid` order, with `g0` and `g1` empty. The rows of gene `g` are in the blocks from the first block with `g1 >= g` (index `idx_fcol_g1`) while `g0 <= g`, so fetching one gene touches one index lookup and one or two blocks |
| `flno` | Line number of each `fid` (`lineno` of format 5), one zstd frame per 65,536 `fid`s (`b` = `fid` >> 16), used to find a line's `gffblk` block when only its `fid` is known |

`meta.max_fid`, `meta.fcol_rows` and `meta.fcol_blocks` describe the blocks. `amipa prep upgrade --only genes6` converts an existing format 5 sidecar in place (the genes step is not rerun; `.genex`, `.gsearch` and `.gdens` stay valid). The block layout is described in `prep/amipa_prep/featcols.py`.

Projected genes have `gene_qc(gid, unanch)` (number of CDS ends that could not be aligned to the source; if 1 or more, no loss-of-function call is made).

### Gene density

`graph.db.gdens`. The shared axis in bp (atom bp summed) is cut into bins of width `W0` (`meta.W0`: a power of two near 1/200,000 of the total length, at least 1,024) at level 0, and each level above doubles the width (`meta.nlev` levels). Each row of `gd(L, b, na, va, np, vp)` is bin `b` of level `L` (`[b·W0·2^L, (b+1)·W0·2^L)`).

- `na` and `np` are genes per haplotype: the number of genes positioned in the bin (summed over haplotypes), divided by the number of haplotypes that cover the bin (a traversal with at least `meta.minanch` anchors overlaps the bin, and the haplotype has genes in that set). The division is done at level 0; higher levels are sums of their children
- `na` is the Annotation set (each haplotype's own annotation, plus projections onto haplotypes without one); `np` is the Projection set (the reference haplotype's annotation and projections; a haplotype's own annotation is not included, even genes without a reference counterpart). Each gene is counted once in each set
- `va` and `vp` count genes whose presence or copy number differs between haplotypes, on the same scale
- If `meta.genes_size` or `meta.trav_size` does not match `.genes` or `.trav`, the viewer does not use the file (it counts only the reference haplotype's annotation and says so)

### Gene model index and loss-of-function indications

`graph.db.genex`. Each row of `g_b` is one gene (including projections). `lof_st` is the loss-of-function indication; its values follow `meta.lof_states` (`ok,fs,trunc,nostart,nocds,partial,refdiff`; older indexes have only 0–4).

Newer indexes also have these columns. `gs` holds gene-set bits (1 = Annotation, 2 = Projection). `va` is the sequence-effect call against the reference transcript (low 4 bits: 1 no loss of function, 2 loss of function, 3 not judged, 4 loss of function shared by most haplotypes, 5 not aligned, 6 not judged because the annotation transcript was projected from a transcript absent from the reference annotation (events are still stored); high bits: type of the loss-of-function event). `vb` is the check of the haplotype's own annotation (1 ok, 2 CDS boundaries differ from the projection, 3 internal stop, 4 no start, 5 no stop, 6 length not a multiple of 3, 8 not judged). `vcnt` counts events per type (synonymous, missense, stop gained, stop lost, start lost, insertion, deletion, frameshift). `vev` lists the events (zlib-compressed int32, 6 columns: type, reference amino-acid position, reference, alternative, token on the haplotype path, flag). `pair` links a haplotype's own gene to the projection on the same path.

| Value | Name | Meaning |
|---|---|---|
| 0 | `ok` | Unchanged |
| 1 | `fs` | CDS length difference not a multiple of 3 (frameshift) |
| 2 | `trunc` | First stop codon comes before 90% of the source length |
| 3 | `nostart` | The source's start codon is missing |
| 4 | `nocds` | No CDS, or it cannot be assembled |
| 5 | `partial` | Not assessed: the projection is partial (fewer CDS pieces than the source), CDS ends cannot be aligned to the source, or the source annotation is a pseudogene or partial gene (`partial=true`, `cds_start_NF`, ...) |
| 6 | `refdiff` | Differs from the source (one of 1–3), but at least 90% (and at least 5) of assessable projections share the same difference; the source (reference) is likely the outlier |

A projection is compared with the same transcript of the source gene. Transcripts are chosen by `MANE_Select`, then `Ensembl_canonical`, then CDS length; `protein_coding_LoF`, `nonsense_mediated_decay` and `cds_start_NF` / `cds_end_NF` transcripts are avoided when others exist. Transcripts with Sec in `transl_except` or a `stop_codon_redefined_as_selenocysteine` line do not treat TGA as a stop. Genes with `transl_table=11` also accept CTG, ATT, ATC and ATA as start codons.

### Gene full names and functional classes

`graph.db.gfunc` (the `gfunc` step). Reference-annotation genes matched to NCBI Gene genes. A few MB for a whole human genome.

| Table | Columns |
|---|---|
| `info` | `geneid` (NCBI Gene id, primary key), `symbol`, `full_name` (full name; NCBI Gene description if absent; empty if that equals the symbol), `cat` (index of the displayed class in `meta.categories`; NULL without GO annotations), `cats` (bit set of all matching classes), `nterm` (number of GO terms annotated) |
| `gname` | `key` (lower-case name or locus of a reference-annotation gene; the locus also without its version suffix) → `geneid`. Keys that hit two or more genes are left out |
| `meta` | `format` (`gfunc-1`), `taxon`, `categories` (JSON: class key, label, GO terms), `not_in_slim`, `relations` (GO relations followed), `sources` (JSON: names, sizes, dates, versions and licenses of the files used), `stats` (JSON: matched counts, by method, by type, class breakdown), `built`, `genes_size` |

## Linear index

`graph.db.trav`. Data for the Linear panel (the Blocks, Anchors, Nodes and Bases levels), built from `.distill` (path walks).

- Anchor: a node that a haplotype passes exactly once and that most haplotypes pass in the same order. The order of anchors is the horizontal axis of Linear (the axis shared by all haplotypes).
- Traversal: a contig passing a monotonic stretch of the shared axis. Passing the same stretch twice gives two traversals (a duplication).
- Boundary: the ends of traversals and the places where the number of haplotypes passing changes. The smallest intervals between boundaries are called atoms.

| Table | Content |
|---|---|
| `haps` / `paths` | Haplotypes and paths (contigs). Contigs entirely contained in another contig of the same strain are `excluded` |
| `trav` | Traversals: path, path range (`i0`–`i1`), range on the shared axis (`x0`–`x1`), orientation, copy number, anchor count, bp |
| `copies` / `reps` | Overlaps between traversals of the same contig (duplications), and runs of nodes occurring twice or more within a haplotype (repeats) |
| `bounds` / `atoms` | Boundaries (supporting haplotype count, persistence) and atoms |
| `super` | Positions of upper-layer nodes on the shared axis (majority of descendant leaves) |
| `arrays` | Node → position on the shared axis (`x_of_dense`; `x_fill` for non-anchors), position → node (`dense_of_x`), position → allele column (`xcol`; consecutive positions of equal length and the same flanks that no path visits together share one column), cumulative bp per coordinate (`xbp`; per column, so positions in one column share a value), ... |

The orientation and order of the shared axis follow the reference path ([How the reference is chosen](../setup/03-your-data.md#how-the-reference-is-chosen)); multiple chromosomes are ordered as in the reference.

### Level-of-detail pyramid for wide windows

`graph.db.linlod`. When a Linear window is so wide that most traversals are narrower than a screen pixel, the viewer draws a per-haplotype summary per screen column instead of every traversal. This file holds that summary precomputed at several resolutions, so a wide window reads data in proportion to (haplotypes × screen columns) rather than to the number of traversals in the window. It is built at the end of `.travx` (and again whenever `.trav` is rebuilt); for existing DBs, `amipa prep upgrade --only linlod` adds it.

The horizontal axis is the shared axis in bp (the same as the screen axis). Level 0 cuts it into bins of `W0` bp (a power of two giving about 200,000 bins, at least 1,024 bp); each next level doubles the bin width, up to a single bin. The viewer uses the level with 4–8 bins per screen column (`--sub 2`) and only the bins inside the window. Pieces narrower than 3 screen pixels are folded into the column summary exactly as in the on-the-fly summary, so the same pieces are drawn individually.

| Table | Content |
|---|---|
| `lod` | Per level and bin: cumulative counts of traversals and copies before the bin (window counts are the difference of two values) and, for haplotypes with narrow traversals in the bin, the fill opacity, marks (inversion, unplaced, translocation, common misplacement, copy, repeat), the layer drawn before wider pieces, and the position and width of sub-pixel pieces |
| `det` / `detc` / `detr` | Traversals, copies and repeats that are drawn individually at a level (at least `det` bins wide, and repeat runs), keyed by the coarsest such level. Translocation and common-misplacement judgements are computed once over all traversals |
| `root` | A copy of the small `.trav` tables the viewer loads when opening Linear (haplotypes, paths, atoms, boundaries), stored as one compressed block so it loads in one read even when not cached. Used only while the size and build stamp of `.trav` match |
| `bst` | Per-haplotype orientation state between the 2^k most persistent boundaries, for ordering haplotypes by block |
| `meta` | `W0`, number of levels, anchor floor (50, the viewer default), and the size of `.trav` and build time of `.travx` it was built from. The viewer ignores the file if these do not match |

With a different Min anchors setting, the hidden-copies overlay, or a window narrower than level 0, the viewer computes the summary on the fly.

### Copy number

`graph.db.cnv`. Data for the Linear copy-number bands ([Viewing Linear](../guide/03-linear.md#copy-number)). Built at the end of the trav stage. Add it to an existing output with `amipa prep upgrade --only cnv` (also after rebuilding `.trav`; the viewer ignores the file if `meta.trav_size` does not match the size of `.trav`).

For each haplotype, the number of times all its contigs (including excluded contigs) pass each position of the shared axis (one position = one node) is counted, and positions are grouped `W0` at a time (a power of two, the smallest giving at most 2^20 segments) into level-0 segments. Each next level merges two segments, up to a single segment.

Deletion and no data at level 0: let P be the bp a haplotype passes (once or more) in a segment. A haplotype is in range when the shared-axis range of one of its traversals overlaps the segment (rows of `.trav` and traversals of excluded contigs; also between two consecutive traversals of the same contig, up to R·0.001 positions). With M the median of P over haplotypes in range, P < M/2 is a deletion if the haplotype is in range and no data if not. Segments with M = 0 are neither.

Each haplotype and segment takes 2 bytes:

- Byte 1: top 2 bits = fraction of level-0 segments that are deletions (4 steps, floor), middle 3 bits = fraction of bp passed 2 or more times (7 steps, ceiling), low 3 bits = fraction passed 3 or more times (same). Fractions of bp are weighted by the bp of each position
- Byte 2: top bit = this segment contains a segment 7 levels down (not below level 0) whose missing bp (the sum of M − P over its level-0 deletion segments) is at least half the sum of M over it and at least 1/128 of this segment's axis bp. Next 3 bits = fraction of level-0 segments with no data (8 steps, floor). Low 4 bits = the largest k such that at least a quarter of the segment's bp is passed k or more times (0 to 15; 15 means 15 or more)

Coarser levels take the mean over level-0 segments for the deletion and no-data fractions, and the maximum of the children for the others.

| Table | Content |
|---|---|
| `lv` | `id` = level·2^32 + chunk number. `z` = zlib of (haplotypes × 256 segments × 2 bytes, haplotype outermost) |
| `xpass` | Traversals of excluded contigs (path, haplotype, token range `i0`–`i1`, range on the shared axis, orientation, anchor count, bp, position on the contig), cut the same way as `.excl`. Drawn as rows by Expand copies |
| `meta` | `format` (2), `W0`, number of levels, `B` (axis length in bp), number of haplotypes, `R`, `chunk`, threshold `T`, `dlag` (7), `trav_size`, build time |

## Insertion classification

`graph.db.insann`. SQLite, built by the prep `insann` step (`insann_build.py`). `meta.trav_size` is the size of `graph.db.trav` when it was built; the viewer ignores the file if it does not match.

| Table | Contents |
|---|---|
| `ins` | One insertion = one stretch of one pass: positions of the flanking nodes on the shared axis (`x0`–`x1`), haplotype, path, token range, position on the contig (`cs`–`ce`), allele, strand, `side` (`alt` = absent from the reference, `ref` = reference-only), 0-based half-open reference interval (`ref_contig`, `ref_s`–`ref_e`), length, orientation relative to the reference (`rdir`) |
| `allele` | Identical node runs merged: length, GC, number of passes carrying it, label (`kind`, `label`), RepeatMasker summary (family covering most, divergence, covered fraction), best minimap2 hit (chromosome, position, identity, coverage, number of similar hits), sources used (`src`), representative allele whose labels it inherits (`rep`; alleles at the same locus within 10% in length are classified once) |
| `rmhit` | RepeatMasker hits (0-based half-open on the allele, family, divergence, score) |
| `seq` | Allele sequence (zlib), used by the viewer's FASTA export |
| `refseq` | Sequence of the replaced reference interval (up to 10 kb, reference orientation), sent by the viewer to VEP as REF/ALT |
| `sources` | Tools, library and reference used: name, version, details (options, library md5 and lineage), date, licence, URL, citation |

## Homologous pairs

`graph.db.homol`. SQLite, built by the prep `homol` step (`homol.py`; [Preprocessing steps](pipeline.md#finding-homologous-pairs)). `format` in `meta` is `homol-v4` (values in `meta` are JSON). `meta.tiled_size` is the size of `graph.db.tiled` when it was built; the viewer ignores the file if it does not match.

| Table | Contents |
|---|---|
| `links_t` | One pair = two rows, one under the tile of each end (`side` 0 and 1), clustered by `(layer, mkey, lid, side)`. `mkey` is the Morton key of that end on the layer's grid of `.tiled`. `id`/`oid`: main-DB rowid of this end and of the other end; `x`, `y`, `ox`, `oy`: their layout coordinates; `name`, `oname`: node names; `ori`: 0 same orientation, 1 reverse complement; `score`: −log10 p of the pair in this layer; `best`: the largest score of this pair or of pairs below it in finer layers, `best_up`: how many layers below it came from; `m`: shared k-mers; `frac`: `m` divided by the smaller node's k-mer count; `dist`: layout distance |
| `links` | View with one row per pair (the `side` 0 rows) |
| `layers` | Per layer: node spacing, distance limit, pair counts and degree statistics |
| `kstats` / `dstats` | The k-selection table and the distribution of node counts per k-mer |

## Segment names

`graph.db.segnames`. SQLite. `segs(id, name)` maps the internal number (the digits of the leaf name `n<id>`) to the original segment name, with an index on `name`. Not built when all segment ids are integers (then the original id is the internal name `n<id>` without the `n`). The viewer uses it only for display, search and export.

## Read index

`graph.db.reads`. SQLite. The index used to fetch lines of the stored reads (`reads/<sample>.gaf.zst`); it does not hold the reads themselves.

| Table | Contents |
|---|---|
| `read_src(sample_no, sample_id, path, container, …)` | Samples and their stored read files |
| `read_chunk(chunk_no, sample_no, base_aln_id, n_aln, n_visits)` | Chunks (the memory unit while building; a chunk never spans samples). Alignment numbers of a chunk run from `base_aln_id + 1` to `base_aln_id + n_aln` |
| `read_aln(aln_id, sample_no, voff, read_name)` | Alignment → position of its line in the stored reads. `read_name` is for name search (absent with `--reads-no-names`) |
| `node_reads_blk(k INTEGER PRIMARY KEY, data BLOB)` | Node → alignments passing the node (format 3, below) |
| `edge_reads(a, b, support)`, `leaf_cov(gfa_id, depth, cov_bases)` | Read support per edge, depth per node |
| `read_meta(key, value)` | Format and build record |

Alignment numbers follow the sample order and, within a sample, position on the Linear horizontal axis (`read_meta.sorted` is `linear`; `leaf` = node number order when there is no Linear index; the older layout is `input` = the order of lines in the GAF). The lines of the stored reads are in the same order.

`read_meta.node_reads_format` gives the layout of the node → alignment table.

- Format 3 (`node_blk` = B): one row per block of B consecutive node numbers × chunk. `k` = block × 2^20 + chunk number, block = node number ÷ B (rounded down). `data` lists, in ascending node number within the block, [node number − block × B, byte length of the entry, entry] as variable-length integers (LEB128). An entry is the alignment numbers (relative to `base_aln_id`) of the chunk that pass the node, ascending and delta-encoded as variable-length integers. B is chosen so that a row holds about a sixteenth of the page size (`read_meta.blk_bytes`). A range of nodes is read with one range of `k`.
- Format 2 (older layout): `node_reads(gfa_id, chunk_no, postings)` with its index `idx_node_reads`, one row per node × chunk; `postings` is the same as a format 3 entry. The viewer reads both. `amipa prep upgrade --only reads3` rebuilds an index in format 3.

## Read labels

`graph.db.rlabel`. SQLite. `label(lid, sample_no, label)` is the per-sample label dictionary and `aln_label(aln_id, lid)` maps alignments to labels. `reads_size` in `meta` is the size of `graph.db.reads` when the labels were made; if it no longer matches (the read index was rebuilt), the viewer ignores this file. Alignments not in the table are unlabelled and are shown as "no label" within labelled samples.

## Node column file

`graph.db.ncol`. The columns of the main DB's `nodes` table that the annotation step (annotate) and the Linear index step use for every row, stored as plain arrays in row (rowid) order.
Loading it is faster than scanning the whole table through SQLite (in large DBs the table's pages are scattered through the file). The emit step writes it together with the main DB.
The viewer does not use it, so it is not listed in the manifest and can be removed before distribution. For an existing DB, build it with `python3 prep/amipa_prep/ncol.py build graph.db` (one pass over the main DB).
If it does not match the main DB (different row count or different values in sampled rows), it is ignored and the steps use the main DB.

Format (version 1):

- An 11-byte magic `AMIPA-NCOL\n`, the header length (u32, little-endian) and the header as JSON (UTF-8), zero-padded to a multiple of 4096 bytes.
- Then each column starting at a 4096-byte boundary, one value per row (little-endian). Row i (from 0) is rowid i + 1.
- Header: `nrows`, `layers` (`[layer, first rowid, row count]` per layer), `columns` (`name`, `dtype`, `offset`, `null` per column), `source` (what wrote it).
  With numpy, `np.fromfile(path, dtype, count=nrows, offset=offset)` loads one column.

| Column | Type | Content |
|---|---|---|
| `layer_index` | int16 | layer |
| `node_name`, `parent_name` | int64 | the name as an integer: kind × 2^40 + number (kind 0 for leaves `n`, 1 for `G`, 2 for `S`; `n123` is 123, `G45` is 2^40 + 45) |
| `ref_contig_id` | int32 | reference contig |
| `ref_bp`, `ref_bp_end` | int64 | reference coordinates |
| `ref_multi` | int8 | 1 if the reference path passes the node more than once (or the node spans several reference contigs) |
| `xCoord`, `yCoord` | float64 | coordinates |

Missing values are -1 in integer columns and NaN in real columns. Not written for DBs with node names outside this form (`n`, `G` or `S` followed by an integer).

## Checking

```bash
amipa check                 # all DBs in DB_DIR
amipa check graph.db
```

Checks required tables, layers, the tile index, and the annotation, read and segment-name sidecars without scanning whole files (seconds even for large DBs).

Changes to the DB format are described in the release notes of each release.
