# Genes and variants

[日本語](../../ja/guide/04-genes-variants.md)

In Linear, see each haplotype's gene models, loss-of-function frames, differences in gene presence, and variants with their effects at the Bases level.

## Genes per haplotype

When the database has genes, each haplotype's genes are drawn as [gene models](glossary.md#gene-model) below its row. The band in the header (gene groups, 遺伝子群) summarizes the genes in range.

![APOBEC3B. Two haplotypes have red frames](../../images/guide/genes-lof.png)

- Tall boxes are CDS and lines are introns; non-coding exon parts and UTRs are lower boxes. Green is + relative to the direction of the shared axis, orange is −, purple is RNA, grey is a pseudogene.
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
| None | Not assessed (partial projection, CDS ends that do not match, pseudogene or partial annotation, and so on; hover for the reason) |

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

## List genes that differ in presence (Gene PAV)

Press Gene PAV in the bar to list genes in range whose presence or copy number differs between haplotypes. Columns: haplotypes spanning the range, haplotypes lacking the gene, with two or more copies, with only part of it, and with a loss-of-function flag. Click a haplotype name at the right to go to that gene.

![The Gene PAV table](../../images/guide/gene-pav.png)

This list always counts the reference annotation mapped onto the nodes each haplotype traverses (the projection).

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
