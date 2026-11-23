# Exploring Linear

[日本語](../../ja/guide/03-linear.md)

Compare order, orientation, deletions and duplications, one row per haplotype.

## Four levels

Blocks › Anchors › Nodes › Bases. Narrow the range to go finer.
Levels that cannot be opened at the current range are greyed out and cannot be clicked. Narrowing the range below about 25 kb (600 nodes) opens the Nodes level automatically. Hover to see how far to narrow the range.

## Colours and marks

A one-line key above the rows explains the colours and marks of the current level.

- Blocks: the colour is the block (same colour = same place across haplotypes). A purple frame with a left-pointing arrow marks a piece that runs against the main orientation of its contig (an inversion). Only reversed pieces carry an arrow. White gaps are deletions; black dashed frames are translocations
- Anchors: an allele is the sequence of nodes a haplotype passes within a column. The allele carried by most haplotypes is the majority allele (pale block colour); all others are minority alleles, including those found in one haplotype only. In narrow ranges minority alleles are orange, blue, green, purple and so on (same colour = same sequence). In wide ranges, an allele found only in that haplotype is grey, and a shared one is orange to red (redder = shared by more haplotypes). White means no anchors (a deletion). A black top edge is an insertion: non-anchor sequence longer than in the majority allele, independent of which allele it is
- Arrows on graph ribbons depend on the unit. A contig ribbon shows the direction of the contig along its whole route, forward or reverse. Sample and haplotype ribbons show arrows only where they run against the reference (inversions). Clicking a piece in Linear shows that contig's ribbon; clicking again removes it. Where several ribbons pass the same node, they are drawn side by side, whatever the unit; elsewhere they are not shifted
- Hovering shows, on the first line, what happens in that haplotype at that position (inversion, deletion, insertion, minority allele, or a SNP at the Bases level)

## Contig route

Clicking a piece in Linear shows that contig's ribbon on the graph and its route in a side panel. Clicking again closes both.

- Plot: contig position across, reference position down. Blue is forward, red is reverse. Yellow bands mark reference intervals passed twice
- Intervals passed twice: the two pieces that pass the interval, drawn as arrows on the reference axis. Excluded (redundant) contigs of the same haplotype that overlap are added in purple (databases with `.excl`)
- Partner: choose the reference, the consensus coordinate or another haplotype in the panel header. Interval ends are placed at the same node in the partner, to the base (ends without a matching node are filled from the nearest one)
- Unit: choosing a haplotype shows all of its contigs that pass the current Linear range (contigs stacked in the plot)
- With the consensus as the diff partner, the comparison is against the "majority sequence" built from the most common character in each column (not a real sequence)
- URL parameters `route=<contig>`, `rax=ref|cons|hap:<haplotype>` and `rhap=<haplotype>` open the panel directly
- Table: intervals merged across reference jumps under 50 kb. "Details" splits it at reference jumps of 3 kb or more; "Go" moves Linear and the graph there; "Diff" lists SNPs, insertions and deletions against the reference (ranges up to 50 kb)

## Row order and the tree

The tree on the left is built from differences in the visible range. Click a branch to select its haplotypes.

## Pin rows

Right-click a row label. Reference haplotypes are pinned by default.

## Group and filter with a sample table

Load a TSV/CSV of sample attributes to group rows or show only listed samples.

## Link with the graph

Link: colour, follow or filter the graph by the Linear range.
