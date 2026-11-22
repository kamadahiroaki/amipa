# Exploring Linear

[日本語](../../ja/guide/03-linear.md)

Compare order, orientation, deletions and duplications, one row per haplotype.

## Four levels

Blocks › Anchors › Nodes › Bases. Narrow the range to go finer.
Levels that cannot be opened at the current range are greyed out and cannot be clicked. Hover to see how far to narrow the range.

## Colours and marks

A one-line key above the rows explains the colours and marks of the current level.

- Blocks: the colour is the block (same colour = same place across haplotypes). A purple frame with a left-pointing arrow marks a piece that runs against the main orientation of its contig (an inversion). Only reversed pieces carry an arrow. White gaps are deletions; black dashed frames are translocations
- Anchors: the pale block colour means the same sequence as the majority. In narrow ranges, orange, blue, green, purple and so on are minority alleles (same colour = same sequence). In wide ranges, grey is sequence found only in that haplotype, and orange to red shows how many haplotypes share a minority allele. White means no anchors (a deletion); a black top edge is an insertion
- Hovering shows, on the first line, what happens in that haplotype at that position (inversion, deletion, insertion, minority allele, or a SNP at the Bases level)

## Row order and the tree

The tree on the left is built from differences in the visible range. Click a branch to select its haplotypes.

## Pin rows

Right-click a row label. Reference haplotypes are pinned by default.

## Group and filter with a sample table

Load a TSV/CSV of sample attributes to group rows or show only listed samples.

## Link with the graph

Link: colour, follow or filter the graph by the Linear range.
