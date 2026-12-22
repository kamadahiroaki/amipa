# Genes and variants

[日本語](../../ja/guide/04-genes-variants.md)

In Linear, see each haplotype's gene models, loss-of-function frames, differences in gene presence, and variants with their effects at the Bases level.

## Genes per haplotype

When the database has genes, each haplotype's genes are drawn as [gene models](glossary.md#gene-model) below its row. The band in the header (gene groups, 遺伝子群) summarizes the genes in range.

![APOBEC3B. Two haplotypes have red frames](../../images/guide/genes-lof.png)

- Tall boxes are CDS and lines are introns; non-coding exon parts and UTRs are lower boxes. The color shows the type: green for protein-coding genes, purple for RNA, grey for pseudogenes. Chevrons (`>`, `<`) along the line and the arrow tip show the direction on the screen. Narrow genes are drawn as a single box.
- The reference shows all isoforms; other haplotypes show one.
- Header gene groups: dark teal = carried by 90% or more of haplotypes, purple = RNA, grey = pseudogene.
- A gene group joins genes of the same kind that share nodes. A gene with at least 90% of its length inside another gene (a gene in an intron, such as STH inside MAPT) is kept in a group separate from the outer gene. Groups carried by a single haplotype are collected in the bottom lane.
- Hover to see the name and product, and how many haplotypes carry it (counts and names of haplotypes lacking it, with two or more copies, or with only part of it).

## What the frames mean

| Frame | Meaning |
|---|---|
| Red solid | Loss-of-function flag. The sequence difference is expected to cause loss of function, and the haplotype's own annotation is broken or absent |
| Red dotted | Loss of function by sequence difference, but the haplotype's own annotation keeps the reading frame (the annotation moved an exon boundary) |
| Orange dotted | Differs from the reference, but most haplotypes share the difference (the reference is likely the minority) |
| Red long dashes | Part of the CDS is missing although the contig continues: likely a partial deletion. Counted as loss of function |
| Gray long dashes | Part of the CDS is missing where the contig ends or where there is an assembly gap (a run of N). Not counted as loss of function |
| None | Not assessed (partial projection, CDS ends that do not match, pseudogene or partial annotation, and so on; hover for the reason) |

Hovering over a long-dashed frame shows the reason and, among the haplotypes shown, how many have the same gene cut by a gap, a contig end or a partial deletion. When only a few haplotypes are cut by a gap or a contig end there, a structural variant may have broken the assembly; compare with the reads, the copy-number band and the other haplotypes.

The loss-of-function flag uses two measures.

- Sequence difference: the reference transcript (MANE Select and the like) is mapped onto the nodes the haplotype traverses and aligned with the reference CDS codon by codon (synonymous, missense, stop gained, stop lost, start lost, in-frame insertion or deletion, frameshift). Start lost, a stop gained that shortens the protein below 90% of the reference, and a frameshift that does not recover within 20 codons count as loss of function.
- The haplotype's own annotation (when per-haplotype annotation such as HPRC CAT is present): its transcript is translated and checked for start, stop, premature stops, and length.

Vertical ticks inside a gene mark the differences.

| Color | Difference |
|---|---|
| Orange | missense |
| Blue | in-frame insertion or deletion |
| Red | stop gained, frameshift, start lost |
| Purple | stop lost |
| Grey dot | synonymous (only when one codon is at least 2 pixels wide) |

Faint ticks are differences carried by most haplotypes (the reference is the minority). Hover to see counts by kind and the first few positions (such as `p.R267*`).

## List the genes in range (Genes)

Press Genes in the bar to open a list of the genes in the displayed range on the right. It helps where genes are too dense to make out the names on the gene models, and where the range is too wide for gene models in a database with many haplotypes (several Mb, hundreds of genes). Each row is one gene: the projections and annotations of all haplotypes are grouped by the reference gene they correspond to.

![The gene list](../../images/guide/gene-list.png)

| Column | Content |
|---|---|
| ⓘ | Opens details of the gene below the list (see below) |
| Gene | Gene name. Bold for protein-coding genes, grey for pseudogenes |
| Description | Full name (NCBI Gene), or the GFF product name. Not shown when the DB has neither |
| Class | Coarse functional class (decided from GO annotations during preprocessing). Not shown when the DB has no classes |
| Type | Kind (GFF type or biotype; coding means protein-coding) |
| Position | Start of the reference annotation (contig:position). For a gene absent from the reference, the position on the contig of a haplotype that has it |
| Str | Strand of the reference annotation |
| Haps | Haplotypes with the gene / haplotypes spanning the gene's range |
| Diff | Haplotypes that span the range but lack the gene (red −), carry two or more copies (blue ×), or carry only part of it (orange ~; under 80% identity to the reference) |
| LoF | Haplotypes with a loss-of-function flag (the same call as the red and dotted frames on gene models) |

Counts use the haplotypes shown in Linear: narrowing the rows with 選んだ株だけ (selected only) or Only haplotypes in table under Haplotypes recounts them. The set of genes counted follows Source under Tracks › Genes (the annotation set when Source is Both).

- Click a column header to sort; click again to reverse.
- Filter with the boxes at the top: part of the name, locus, full name or product; the type; Show (All, With differences = with Diff or LoF, Loss of function); and the class.
- When the DB has classes, a line below the filters gives the class breakdown of the genes in the range (for example `Olfactory receptor 12 · Immune / defense 8 · Other 5`). Click a class to show only that class; click it again to clear. The breakdown counts rows after the other filters.
- Annotations found on a single haplotype with no match to other haplotypes or to the reference (such as new genes in a haplotype's own annotation) are hidden by default. Tick the box below the filters to show them.
- Hover a row to overlay the gene's range on Linear in yellow (in Consensus). Rest on it for details, including the names of the haplotypes counted.
- Click a row to go to the gene. Moving the range rebuilds the list.
- TSV saves the table with the current filters and order, with columns naming the haplotypes that lack the gene, carry two or more copies, carry part of it, or have a loss-of-function flag. When the DB has classes, the full name, class, all matching classes and NCBI Gene id are added.

Full names and classes come from local NCBI Gene and GO files during preprocessing ([Gene full names and functional classes](../setup/03-your-data.md#gene-full-names-and-functional-classes-optional)). A class is a coarse grouping of GO annotations into about a dozen groups; when a gene falls into several, the one reached by the most GO terms is shown (the others appear in the tooltip and details). Genes without GO annotations have no class (No GO annotation in the breakdown).

### Gene details

Click the ⓘ at the left of a row to show details of the gene below the list (unlike clicking elsewhere on the row, it does not move). The details are queried directly from your browser; the AMIPA server does not relay them. A query is sent only when you click ⓘ, and the results stay in that browser's memory.

| Service | What is sent | What is shown |
|---|---|---|
| MyGene.info (mygene.info) | NCBI Gene id (or the gene symbol and the organism's taxon id; for a DB without an organism, that is without full names and classes, a symbol alone is not sent) | Full name, function summary (NCBI Gene RefSeq summary), main GO terms (biological process, molecular function, cellular location; terms with experimental evidence first) |
| UniProt (rest.uniprot.org) | The Swiss-Prot accession returned by MyGene.info | Function text (when there is no RefSeq summary) and associated diseases (UniProt disease notes with OMIM numbers) |

Without network access, or when a service does not answer, the panel just says the details could not be retrieved; the full names and classes in the list still work. External resources used and their citations can be saved with External resources + citations under Export ([Exporting figures and data](07-export.md)).

When the range holds too many projections (over 800,000), no list is made and you are asked to narrow the range. The list opens in the same place on the right as the dot plot, so opening one closes the other.

## Switch between annotation and projection

Tracks › Genes › Source chooses which gene set to show.

| Source | Shown |
|---|---|
| Annotation | Each haplotype's own annotation; haplotypes without one get the projected reference annotation |
| GFF only | Only haplotypes' own annotations (no projection) |
| Projection | The reference annotation mapped onto the nodes of every haplotype |
| Both | Two lines per row: annotation (top) and projection (bottom). The projection line appears only for annotated haplotypes |

Projections onto annotated haplotypes exist only when the database was built with `--gene-sets annot,proj` ([Preparing your data](../setup/03-your-data.md#genes-gffgtf)).

## See variants at the Bases level

Narrow the range and open the Bases level to see the base-level alignment. Bases in the bar zooms in until letters are legible.

![The Bases level](../../images/guide/linear-bases.png)

- Ref: the baseline for comparison, Majority (most common base per column) or Reference (the reference row).
- Diff only: replace bases equal to the baseline with `·` and color only the differences.
- Effects: translate CDS differences in every row into codons in the locus's reading frame and compare with the baseline. Top edge of each cell: grey synonymous, orange non-synonymous, red stop gained, stop lost, start lost or frameshift, yellow in-frame insertion or deletion, pale red a frame-shifted stretch. Hover for the `p.Ala123Thr` form and a per-gene summary.
- Repeats · GIAB: when the database has reference annotations, RepeatMasker repeats and GIAB benchmark variants (HG002, HG003, HG004) appear under the header.
- Click a column header to sort rows by the base in that column.
- Drag the grid or use Shift+wheel to scroll sideways; Ctrl+wheel zooms.

Shift+drag over a row at the Bases level to make a haplotype interval; 外部で調べる ▾ in the Inspector's sequence section can then send its differences from the reference to VEP ([Look things up in external services](03-linear.md#look-things-up-in-external-services)).
