# Preparing your data

[日本語](../../ja/setup/03-your-data.md)

Requirements for each input, what happens if they are not met, and how to fix it. Running [Your first DB (chrY)](02-first-db.md) once first makes problems easier to locate.

The basic command is a single line; annotations and reads are added to the same command.

```bash
amipa prep run --gfa graph.gfa.gz --out graph.amipa --threads 16
```

From a container, use `docker run ... ghcr.io/kamadahiroaki/amipa-prep prep run ...` or `apptainer exec --cleanenv ... amipa-prep.sif amipa prep run ...` ([Install](01-install.md)). All options are listed in [Commands and options](../reference/cli.md).

## Graph (GFA)

| Requirement | If not met |
|---|---|
| GFA 1.0 / 1.1 (S, L, P, W lines) | Other lines are ignored |
| `.gz` or `.zst` compressed is fine | No need to decompress |
| Blunt graph (no overlaps): L-line CIGAR is `0M` or `*` | A single overlapping L line stops the first step with "重なりのある L 行が N 本ある" (N overlapping L lines) and an example |
| Paths (P, W lines) are optional | Without paths, the Linear (the bottom panel that compares haplotypes row by row), gene and reference-annotation steps are skipped; the DB shows the graph only |
| Segment ids need not be integers | See "Segment names" below |

Overlaps are rejected because ignoring them would duplicate the overlapping bases at every junction of a path sequence. Convert de Bruijn graphs (Bifrost, Cuttlefish, BCALM, ...) to a GFA without overlaps first.

The `SN`/`SO` tags of minigraph rGFA (reference coordinates) are not used. A path-less rGFA gets no reference coordinates or annotations.

### Path names

AMIPA takes the sample (strain), haplotype and contig from each path name. The sample is used to choose the reference, to find `--gff-dir` files and to label haplotype rows; the contig is matched against GFF seqids and shown in coordinates.

| Example path name | Interpretation |
|---|---|
| `HG002#1#chr20` | PanSN (`sample#hap#contig`). W lines are interpreted in this form |
| `HG00438#2#MT#0` | Fourth PanSN field (phase block number); dropped, same as `HG00438#2#MT` |
| `GRCh38#chr20` | Two fields (`sample#contig`), no haplotype |
| `GRCh38.chr1` | Reference shorthand without `#` (whole-genome Minigraph-Cactus graphs). Split at `.` only when the part after it starts with `chr`; versioned names such as `NC_000913.3` are not split |
| `CHM13#chrM[0-15992]` | A trailing subrange `[a-b]` or `[a:b]` is dropped |
| `CASBIT01`, `Reference:1_Sequence:1` | Names without separators are used as both sample and contig |

### Segment names

Segment ids need not be integers (minigraph `s1`, hifiasm or verkko `utg000001l`, ...). If any id is not an integer, preprocessing numbers the segments internally in S-line order and keeps the original names in `<db>.segnames`. Node names on screen, node search and GFA/BED export always use the original names. Give read GAFs with the original names as well; they are translated on import.

Collapsing trivial bubbles (`--collapse`, below) cannot be used on graphs with non-integer ids.

## How the reference is chosen

One reference (the sample part of a path name) is used for reference coordinates, jumping to a coordinate, the orientation and chromosome order in Linear, and as the target for `--band`, `--gene` and `--ann-*`. By default the first match in this order is used; sample names are compared case-insensitively (`grch38` equals `GRCh38`).

1. The sample given with `--ref-key`
2. The `RS:Z` tag in the GFA header (written by Minigraph-Cactus). If it lists several, as in `RS:Z:CHM13 GRCh38`, prefer GRCh38, then CHM13, then the first listed
3. `GRCh38`, then `CHM13`
4. The sample of the first path

The chosen reference and the reason are logged once:

```
[amipa ..:..:..] 参照: GRCh38（GFA ヘッダの RS:Z（CHM13 GRCh38）のうち GRCh38）
```

If no path matches `--ref-key`, the rule above is applied instead and the log says so. If reference coordinates or coordinate jumps are missing on screen, check this line first; if it is wrong, run the same `run` again with `--ref-key <sample>`. Only the steps that use the reference and those after them are rerun ([Resuming](04-large-graphs.md#resuming)).

## Genes (GFF/GTF)

There are two ways to add genes.

| Option | Input | On screen |
|---|---|---|
| `--gff-dir <directory>` | GFF3/GTF per strain or per haplotype | Under each haplotype row in Linear, that haplotype's genes. Haplotypes without annotation get genes projected from the reference |
| `--gene <file>` | GTF/GFF3 for the reference only | Gene colouring and labels on the graph, jump to a gene by name |

You can use both.

### Per-strain GFF (`--gff-dir`)

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 --gff-dir gff/
```

Files in the directory are named after the sample of the path names (the part before `#`) with the extension `.gff`, `.gff3` or `.gtf`, optionally compressed with `.gz` or `.zst`.

| Path name | File looked for (any one) |
|---|---|
| `GRCh38#chr20` | `GRCh38.gff3.gz`, `GRCh38.gtf`, ... |
| `GCF_000148365.1#1#NC_017631.1` | `GCF_000148365.1.gff`, ... |
| `CASBIT01` (no `#`) | `CASBIT01.gff`, ... |
| `HG00438#1#JAHBCB010000023.1` | `HG00438.1.gff3.gz` (this haplotype only), or `HG00438.gff3.gz` (all haplotypes of the sample) |

A file can be for one haplotype: put the haplotype number after the sample, `<sample>.<hap>.gff3.gz`. Further dot-separated words before the extension are allowed, so the HPRC files `HG00438.1.hg38.gff3.gz` and `CHM13.hg38.gff3.gz` can be used without renaming. A haplotype file is used for that haplotype only; a sample file (`<sample>.gff3.gz` or `<sample>.<word>.gff3.gz`) is used for the haplotypes of that sample that have no file of their own. Genes are matched by sample, haplotype and seqid, so both haplotypes may use the same contig names (`HG002#1#chr1` and `HG002#2#chr1`).

If two files fit the same haplotype (for example `HG00438.1.hg38.gff3.gz` and `HG00438.1.chm13.gff3.gz`), the run stops and lists them. Choose with `--gff-index-ref hg38` (keeps the files whose name contains the word `hg38`) or with an index file (below).

The GFF seqid (column 1) must equal the contig of the path name (`chr20` for `GRCh38#chr20`, `MT` for `HG00438#2#MT#0`).

| Situation | What happens |
|---|---|
| No file found for any sample | Stops and prints the expected file names. Rename to match |
| Files missing for some samples or haplotypes | Logs their names and continues. Those haplotypes get genes projected through shared nodes from the reference (from all annotated paths if the reference has no annotation) |
| Seqids differ from the path contigs (e.g. GFF `NC_001133.9`, path `S288C#0#chrI`) | Put `<sample>.chromAlias.txt` next to the GFF (one line per sequence, its names separated by tabs; a UCSC `*.chromAlias.txt` or an NCBI `*_assembly_report.txt` can be used as is). When a line contains a path contig, the other names on that line are treated as that contig; the GFF is not rewritten. Names that differ from a path contig only by a `chr` prefix or leading zeros (`1` in the table, `chr01` in the path) also match if they occur on a single line of the table. Without a table that strain gets no genes and the log says "グラフの seqid の行が 1 行も無い" (no lines for the graph's seqids) |
| A path covers only part of a contig (clipped minigraph-cactus graphs drop contig ends) | Lines starting outside the covered range are dropped (the log gives the count) |
| GFF has seqids not in the graph | Those lines are skipped. You can pass a whole-genome annotation to a one-chromosome graph; memory follows only the lines that are used |
| GTF without gene lines (UCSC `ncbiRefSeq.gtf`, `refGene.gtf`: only transcript, exon, CDS) | Genes are reconstructed from the transcripts sharing a gene_id |
| Graph without paths, or `--no-trav` | The gene step is skipped (the log says why) |

Every line of the input GFF for the graph's seqids, and every `#` line, is kept in the DB ([DB format](../reference/db-format.md#genes)).

### Index file (`--gff-index`)

Annotation collections such as the Human Pangenome Reference Consortium (HPRC) gene annotations come with an index that lists one file per haplotype. Give the index unchanged:

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 \
    --gff-dir gff/ --gff-index gff/Year1_assemblies_v2_genbank_CAT_genes.index --gff-index-ref hg38
```

The index may be tab- or comma-separated. Columns are found by their header:

| Column | Header names | Values |
|---|---|---|
| sample | `sample`, `sample_id` | sample of the path names |
| haplotype | `haplotype`, `hap` | `1`, `2`, `paternal`, `maternal`, `pat`, `mat`; `-` or empty means all haplotypes of the sample |
| reference (optional) | `reference`, `ref` | used with `--gff-index-ref` to keep one set of files |
| file | `file_location`, `location`, `path`, `file` | a URL (`s3://...`, `https://...`) or a path |

Each file is looked up by its file name in `--gff-dir`, then next to the index file. Download the files first and keep their names. Rows whose file is not found are listed in the log; those haplotypes get projected genes. Rows for samples that are not in the graph are skipped. If the index lists more than one reference and `--gff-index-ref` is not given, the run stops and lists them. An index entry takes priority over a file found by its name in `--gff-dir`, so the reference annotation (for example `GRCh38.gff3.gz`) can sit in `--gff-dir` while the haplotype files come from the index.

### Annotations for every haplotype

When a haplotype has its own annotation, Linear shows that annotation and no projected copy. When a gene line carries a `source_gene` attribute (the HPRC CAT annotations do: the GENCODE gene it was transferred from) and that gene is in the reference annotation, the two are linked. Version suffixes are ignored (`ENSG00000181404.17` matches `ENSG00000181404.14`). Linked genes are grouped with the reference gene in Linear as projected copies are: presence, copy number, and the loss-of-function check compare them with the reference gene. In the gene tooltip, projected copies are marked as projected; a haplotype's own annotation is not.

Projected copies are made only for haplotypes without an annotation file, and only from the reference (if the reference has an annotation file; otherwise from all annotated paths).

Annotations transferred to many haplotypes repeat the transcript attributes on every exon and CDS line. Two options keep the DB small:

| Option | Effect |
|---|---|
| `--gff-attrs compact` | On lines with a parent, drop attributes equal to the parent's (the attributes used for transcript choice, such as `tag` and `transcript_type`, are kept). HPRC CAT, chr20–22: 190 MB to 45 MB of attributes per haplotype. The GFF written back from the DB then differs from the input on those lines |
| `--gff-skip-types intron,start_codon,stop_codon` | Skip these feature types |

### Reference genes (`--gene`)

`--gene` takes a GTF (GENCODE, ...) or GFF3 (Ensembl, NCBI, SGD, ...) in the coordinates of the reference chosen [above](#how-the-reference-is-chosen). Its seqids must match the reference contig names (`chr20` for `GRCh38#chr20`). If no gene line matches, it stops and shows example reference contig names.

`--gene` needs gene lines (gene or pseudogene in GFF3). Pass UCSC GTFs without gene lines through `--gff-dir`.

Give annotation files as they are; there is no need to project them onto the graph with another tool. AMIPA follows the reference path and maps them onto nodes.

## Reference annotations

Annotations in reference coordinates. All of them follow the reference path, so they are skipped for graphs without paths (and the log says so).

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 \
    --band   cytoBand.txt.gz \
    --gene   gencode.gtf.gz \
    --region regions.bed --region-ref chm13 \
    --ann-rmsk rmsk.txt.gz \
    --ann-vcf HG002=HG002.vcf.gz --ann-bed HG002=HG002.bed
```

| Option | Format | Coordinates | On screen |
|---|---|---|---|
| `--band` | UCSC cytoBand | reference | colouring and labels on the graph |
| `--gene` | GTF/GFF3 (above) | reference | colouring and labels on the graph, jump to gene |
| `--region` | BED (centromeres and other regions) | sample given by `--region-ref` (default `chm13`) | colouring and labels on the graph |
| `--ann-rmsk` | UCSC `rmsk.txt` (RepeatMasker) | reference | repeats in the Linear header |
| `--ann-vcf SAMPLE=VCF` | VCF (e.g. GIAB benchmarks); repeatable | reference | the sample's variants in the Linear header |
| `--ann-bed SAMPLE=BED` | BED (benchmark regions; variants outside were not assessed); repeatable | reference | Linear header |

All may stay `.gz` or `.zst`. If the reference is not GRCh38, `--band` is interpreted in that reference's coordinates too. Lines of `--ann-*` on contigs that are not on the graph's reference path are skipped.

If `--band`, `--gene` or `--region` seems to have no effect, check that the graph has paths and that the seqids match the reference contig names.

## Classifying strain-side insertions (optional)

Labels each stretch of sequence that a Linear row has and the reference lacks (an insertion, including ones that replace part of the reference), and each stretch only the reference has, with its repeat family and where it maps on the reference. The classification runs on your own machine during preprocessing; nothing is sent to outside services. It is off by default.

Tools and resources:

- RepeatMasker (rmblast) with a library built from the curated Dfam release (`Dfam_curatedonly.embl.gz`, CC0 1.0). RepBase is not used, because it requires a licence.
- minimap2 (`-x asm20`). The reference is the graph's reference path spelled out (`--insann-ref-fasta` takes another FASTA).

The image built from the Apptainer definition (`docker/amipa-prep.def`) contains RepeatMasker 4.1.6 (rmblast, TRF), minimap2 and the curated Dfam 3.8 release (`/opt/dfam/Dfam_curatedonly.embl.gz`); it does not contain famdb partitions. The Docker image (`Dockerfile.prep`) contains none of these; put both tools on PATH (or point `AMIPA_REPEATMASKER` and `AMIPA_MINIMAP2` at them). Build the library for your species' lineage:

```bash
curl -O https://www.dfam.org/releases/Dfam_3.8/families/Dfam_curatedonly.embl.gz
python3 prep/amipa_prep/insann_lib.py --embl Dfam_curatedonly.embl.gz \
    --lineage "root;cellular organisms;Eukaryota;...;Homo;Homo sapiens" --out dfam_human.fa
amipa prep run --out graph.amipa --only insann --insann-lib dfam_human.fa --threads 32
```

`--lineage` lists the species' ancestors separated by `;` (the output of `famdb.py lineage -a -f semicolon '<species>'`, shipped with RepeatMasker, can be pasted as is; `--lineage-famdb '<species>'` looks it up). Only Dfam families assigned to one of those clades are kept. The library's provenance (release, md5, family count, lineage) is written to `dfam_human.fa.json` and copied into the DB's sources table.

For species other than human, the curated release may have few families (213 families for the Drosophila melanogaster lineage in Dfam 3.8 curated). Then fetch the famdb partition that covers your organism from the Dfam release (https://www.dfam.org/releases/Dfam_3.8/families/FamDB/), extract a FASTA with `famdb.py` (shipped with RepeatMasker) and pass it with `--insann-lib`, for example `famdb.py -i <famdb directory> families -f fasta_name -ad --include-class-in-name Diptera > diptera.fa`. Partitions are several to tens of GB, so fetch only the one you need. Dfam holds eukaryotic repeats only, so for bacteria the library has no families; RepeatMasker is then skipped and labels come from the minimap2 mappings alone (copy of the reference, tandem duplication, no copy).

| Option | Default | Meaning |
|---|---|---|
| `--insann-lib FASTA` | — | Repeat library. `<db>.insann` is built only when this is given |
| `--insann-min-bp N` | 50 | Minimum insertion length to classify |
| `--insann-ref-fasta FASTA` | graph reference path | Reference for minimap2. Chromosome names must match the path names' contigs |

What counts as an insertion: on a non-reference path (contigs dropped as redundant are skipped), a run of nodes the reference path does not visit, flanked on both sides by nodes the reference visits, at least `--insann-min-bp` long. On the reference path, a run of nodes that non-reference paths visit at most as many times as one tenth of the non-reference haplotypes (reference-only sequence). Identical node runs are merged into one allele and classified once.

Labels (per allele):

| Label | Condition |
|---|---|
| Family name and identity (e.g. `L1HS 98%`) | One RepeatMasker family covers at least half of the allele. Identity is 100 minus RepeatMasker's percent divergence |
| `copy of chr9:40.30M` (`chr9:40.30M の写し`) | minimap2 hits the reference elsewhere over at least 80% of the length at 90% identity or more |
| tandem duplication (`隣の直列重複`) | That hit lies right next to the insertion site |
| `N copies in the reference` | Four or more such hits |
| no copy in the reference (`参照に写しなし`) | 200 bp or longer and none of the above |
| no label | Shorter than 200 bp with no hit (minimap2 rarely reports hits for short sequences, so this is not called "no copy") |

## Gene full names and functional classes (optional)

Adds two columns to the Genes list in Linear: each gene's full name (for example MAPT → microtubule associated protein tau) and a coarse functional class (olfactory receptor, immune, transcription regulator and about ten others). GFF files such as GENCODE have no description field, so otherwise only gene symbols are shown. The step uses only local files and queries no external service. It is off by default.

Resources (download them beforehand):

| File | Content | Source | License |
|---|---|---|---|
| `gene_info` | NCBI Gene symbols, full names, synonyms and external ids | https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/ (per organism) or https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_info.gz (all organisms) | public domain (NCBI) |
| `gene2go` | GO annotations of NCBI Gene genes (all organisms, about 1.4 GB) | https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz | CC BY 4.0 (GO annotations) |
| `go-basic.obo` | GO terms and their relations | https://current.geneontology.org/ontology/go-basic.obo | CC BY 4.0 |
| `goslim_generic.obo` (optional) | GO slim generic (checks the class terms and records the version) | https://current.geneontology.org/ontology/subsets/goslim_generic.obo | CC BY 4.0 |

```bash
curl -O https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz
curl -O https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
curl -O https://current.geneontology.org/ontology/go-basic.obo
curl -O https://current.geneontology.org/ontology/subsets/goslim_generic.obo
amipa prep upgrade --out graph.amipa --only gfunc --gene-func-taxon 9606 \
    --gene-info Homo_sapiens.gene_info.gz --gene2go gene2go.gz --go-obo go-basic.obo --goslim goslim_generic.obo
```

Passing the same options to `run` builds it as the `gfunc` step after `genes`. The organism is given with `--gene-func-taxon` (an NCBI Taxonomy id: 9606 human, 7227 Drosophila melanogaster, 511145 E. coli K-12 MG1655, and so on); it is never guessed from chromosome names or the like. `gene_info` may be the all-organism file or a per-organism one; only rows for `--gene-func-taxon` are used. Without `--gene2go`, only full names are added.

Genes of the reference annotation (the original genes, not projections of a haplotype annotation) are matched to NCBI Gene genes in this order. The first rule that gives exactly one gene wins; symbols or synonyms that match two or more genes are not used.

1. `GeneID:` in the GFF `Dbxref` (RefSeq GFF)
2. HGNC id (GENCODE `hgnc_id`)
3. External gene id (`gene_id`, `ID`, without the version suffix) against the external ids in `gene_info` (Ensembl, FlyBase and others)
4. `locus_tag`
5. Gene symbol (`Name`, `gene_name`, `gene`) against `gene_info` symbols (case-sensitive)
6. Gene symbol against `gene_info` synonyms

The counts and rates are kept in `meta.stats` of `<db>.gfunc` and printed in the step log. For HPRC v2.0 (GRCh38 GENCODE annotation plus per-haplotype CAT), 97% of protein-coding reference genes were matched. Genes found only in a haplotype's own annotation (such as `unknown_likely_coding`) are not in NCBI Gene and get neither a name nor a class.

The functional class follows each GO annotation of the gene (annotations with `NOT` are ignored) up the GO relations (is_a, part_of, regulates) and checks which of the terms below it reaches. A gene can fall into several classes. The list shows one: Olfactory receptor if it matches, otherwise the class reached by the most GO terms (ties go to the class higher in the table). Genes whose GO annotations reach none of them are Other; genes without GO annotations have no class.

| Class | GO terms (* = not in GO slim generic) |
|---|---|
| Olfactory receptor | olfactory receptor activity* |
| Immune / defense | immune system process, defense response to other organism, inflammatory response, antigen binding* |
| Transcription regulator | transcription regulator activity, regulation of DNA-templated transcription, general transcription initiation factor activity |
| Chromatin / DNA | chromatin organization, histone binding, DNA replication, DNA repair, DNA recombination, catalytic activity, acting on DNA, telomere organization |
| RNA processing / translation | mRNA metabolic process, tRNA metabolic process, snRNA metabolic process, ribosome biogenesis, cytoplasmic translation, translation regulator activity, catalytic activity, acting on RNA, mitochondrial gene expression |
| Cell cycle / division | mitotic cell cycle, chromosome segregation, meiotic nuclear division, mitotic nuclear division, cytokinesis |
| Signaling / receptor | molecular transducer activity, receptor ligand activity, signaling |
| Transport / channel | transporter activity, transmembrane transport, vesicle-mediated transport, intracellular protein transport, nucleocytoplasmic transport, molecular carrier activity |
| Enzyme / metabolism | catalytic activity, carbohydrate, lipid and amino acid metabolic process, generation of precursor metabolites and energy, nucleobase-containing small molecule metabolic process |
| Cytoskeleton / adhesion | cytoskeleton organization, structural molecule activity, cytoskeletal protein binding, cell adhesion, cell adhesion mediator activity, extracellular matrix organization, cell junction organization, cytoskeletal motor activity |
| Nervous system | nervous system process |
| Development | anatomical structure development, cell differentiation, reproductive process |
| Protein folding / turnover | protein folding, protein catabolic process, protein maturation, protein folding chaperone, autophagy |
| Other | only GO annotations that reach none of the above |

The terms were picked from GO slim generic (GO's own subset for summarizing annotations) at a size where the classes are distinguishable at a glance, and grouped. Only two terms are not in GO slim generic; they were added so that the several hundred human olfactory receptors and the immunoglobulin and T cell receptor segments each form one class. The order (used for ties) puts narrow, distinctive classes first and broad ones (Enzyme / metabolism and so on) last. Olfactory receptor wins regardless of counts because these genes have few GO terms and would otherwise lose to other classes.

## Reads (GAF) and labels

### Reads

```bash
amipa prep run --gfa graph.gfa --out graph.amipa --threads 16 \
    --reads HG002=HG002.gaf.gz --reads HG003=HG003.gaf.gz
```

`--reads` takes `sample=GAF` and can be repeated. Node IDs in the GAF path column must match the segments of the GFA the DB was built from (for example the output of `vg giraffe --named-coordinates`). Align to the same graph the DB was built from.

| Situation | What happens |
|---|---|
| Node IDs do not match the DB | The match rate of the first 10,000 lines is checked before import; if it is low the import fails at once with the cause and the fix. It never silently drops reads and finishes |
| You want to continue anyway | `--reads-force-mismatch` |
| Graph with non-integer segment ids | Give the GAF with the original names |

Reads are repacked into `graph.amipa/reads/<sample>.gaf.zst`, cut into independent zstd blocks so that single lines can be extracted; `zstd -d` decompresses it normally. Tags not used for display are not kept: by default the base qualities `bq:Z` are dropped, which alone removes 70% of a HiFi GAF.

| Option | Meaning |
|---|---|
| `--reads-keep-tags` | Keep all tags |
| `--reads-level 12`–`19` | Smaller files (slower to build, no effect on viewing speed; default 9) |
| `--reads-no-names` | Do not build the read-name search index. Display is unchanged; only search by read name is unavailable. With billions of short reads the name index alone reaches hundreds of GB, so use this for short-read cohorts |
| `--reads-chunk-visits` | Lower the memory used to build the index (below) |

The read index is built in chunks, so build memory stays constant regardless of the number of reads (peak 17 GB for a whole genome with trio HiFi). Lowering `--reads-chunk-visits` reduces it further.

Samples can be appended later:

```bash
amipa prep add-reads --out graph.amipa --reads-append --reads HG005=HG005.gaf.gz
```

`--reads-append` adds samples without touching the existing index and records. `add-reads` without it rebuilds the index from the listed samples only. `add-reads` also rebuilds the tile index (edge widths use read counts). To update the read depth for Linear (`<db>.xdepth`), follow with `amipa prep run --out graph.amipa --only xdepth`.

### Read labels

Use labels to group reads within a sample, for example a trio child's reads by paternal and maternal origin.

```bash
amipa prep add-read-labels --out graph.amipa --read-labels HG002=HG002.labels.tsv
```

The table has one read per line: `read name<TAB>label`. Further columns and lines starting with `#` are ignored. Write read names as in column 1 of the GAF.

Labels are decided outside this step, for example from trio binning (columns 1 and 2 of `yak triobin`) or by converting the output of `whatshap haplotag --output-haplotag-list`. The result goes to `<db>.rlabel`; alignments and the tile index are not rebuilt (to replace labels, rerun only this step). In the Bases level of Linear, reads within a sample are grouped by label ("HG002 · pat", "HG002 · mat", ...). Passing `--read-labels` to `run` runs the same step.

After rebuilding the reads, run the labels again (the viewer ignores labels made for an older read index).

## Adding things later

These do not rebuild the DB.

```bash
amipa prep add-annot --out graph.amipa --gene gencode.gtf.gz        # --band / --gene / --region
amipa prep add-reads --out graph.amipa --reads HG002=HG002.gaf.gz
amipa prep add-read-labels --out graph.amipa --read-labels HG002=HG002.labels.tsv
amipa prep run --out graph.amipa --only genes --gff-dir gff/        # per-strain genes
amipa prep run --out graph.amipa --only genes --gff-dir gff/ --gff-index gff/index.tsv --gff-index-ref hg38   # per-haplotype genes from an index
amipa prep upgrade --out graph.amipa --only gfunc --gene-func-taxon 9606 --gene-info Homo_sapiens.gene_info.gz \
    --gene2go gene2go.gz --go-obo go-basic.obo                      # gene full names and functional classes
amipa prep run --out graph.amipa --only ann --ann-rmsk rmsk.txt.gz  # reference annotations
amipa prep run --out graph.amipa --only trav                        # Linear index
amipa prep run --out graph.amipa --only xdepth                      # read depth
amipa prep add-tiled --out graph.amipa                              # rebuild the tile index
```

## Graphs with many small variants (`--collapse`)

Collapses runs of single-base branches such as SNPs (chains of trivial bubbles) into single nodes before building the DB. The number of nodes drops 4–6 fold, and small branches no longer take up space on screen. The collapse is recorded reversibly; allele differences and the mapping to the original nodes go to `<db>.collapse`. Not available for graphs with non-integer segment ids.
