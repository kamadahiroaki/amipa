# Glossary

[日本語](../../ja/guide/glossary.md)

Words that appear on screen and in this documentation.

## Allele

At the Anchors level of Linear, the sequence of nodes a haplotype passes within one column. The one carried by most haplotypes is the majority allele; the others are minority alleles, whether unique to one haplotype or shared.

## Haplotype, sample, contig

Units of paths in the graph. A sample is one individual (for example `HG00438`), a haplotype is one of its sets (for example `HG00438#1`), and a contig is one assembled sequence of a haplotype. Each Linear row is one haplotype. The Japanese labels call haplotypes 株.

## Selected haplotypes

The set of haplotypes selected in the Paths list, on Linear row names, or in the Inspector's 通る株. Wherever you select, it is the same set, shown as chips in the top bar. It drives the ribbons in the graph and the marks and ordering of Linear rows. The Japanese labels call it 選んだ株.

## What you are inspecting

The one thing whose details the Inspector on the right shows: a node, a haplotype interval, or a read. × in the Inspector heading, Esc, or a click on empty space in the graph or Linear clears it; the selected haplotypes stay.

## Edge

A line joining two nodes in the graph: a place where a haplotype's path passes the two nodes one after the other. An upper-layer edge stands for the leaf edges between the leaves its two end nodes merge. Click an edge to inspect it.

## Haplotype interval

A range on one contig, given by haplotype, contig and range. Made by clicking a piece or an insertion box in Linear, Shift+dragging over a row in Linear, Shift+clicking a second node in the graph, or entering contig or reference coordinates. Ranges on screen are 1-based with both ends included. The Japanese labels call it 株の区間.

## Layer

A level of detail for drawing the graph. The finest layer is the nodes of the original graph; coarser layers merge more nodes into one circle. Zooming in switches to finer layers automatically, and Detail at the top left steps one layer at a time.

## Shared axis

The horizontal axis of Linear, shared by all haplotypes and built from the graph: the landmarks shared by all haplotypes (anchors), ordered as most haplotypes pass them. It is not the coordinate of any one reference genome, so sequence absent from the reference and haplotypes ordered differently from the reference sit on the same axis. Linear puts one row per haplotype on this axis, so differences between haplotypes are visible and each place is linked to nodes of the graph. The bar shows where the current range falls on the reference.

On-screen hover texts and legends sometimes call it 合意座標 (consensus coordinate). The Consensus layout button lines all haplotypes up on this axis.

## Level (Linear)

The level of detail in Linear: Blocks, Anchors, Nodes and Bases, from coarse to fine. The narrower the range, the finer the level you can open ([Viewing Linear](03-linear.md#levels-blocks--anchors--nodes--bases)).

## Anchor

A landmark node used to build the shared axis (錨): one that each haplotype passes only once and most haplotypes pass in the same order. Anchors align positions across haplotypes. The Anchors level of Linear shows columns of anchors.

## Traversal

A stretch where one contig moves continuously along the shared axis. A contig that passes the same stretch twice (a duplication) has two traversals. `(n)` after a row name is the number of traversals in range.

## Block

At the Blocks level of Linear, a segment of the current range. The same color means the same place across haplotypes. The number of blocks is set under settings (gear) › Linear › ブロックの数.

## Redundant contig (冗長)

A contig at least 90% contained in another contig of the same haplotype. It is not shown as a row. When one overlaps the current range, a small purple mark follows the row name (hover over it for details). Turn on Hidden copies under Tracks to draw its spans as purple dashed lines under the row. The route panel adds it in purple where it overlaps.

## Misplacement on the shared axis (置き違い（全株共通）)

The grey dotted frame at the Blocks level: at least 80% of the haplotypes through the range carry the same piece displaced to the same place. It only looks displaced because of how the shared axis is ordered; on the haplotypes' contigs it is continuous with its neighbors, so it is not counted as a translocation.

## Contig discontinuity (コンティグ内の不連続)

The brown double line in Per row: a place where two stretches of the same contig that lie far apart on the reference are placed next to each other.

In the route panel, ≈ on an axis marks where part of the same contig is omitted (the contig leaves the window and comes back), and // marks a change to another fragment of the same contig (the sequence in between is not in the graph).

## Duplicate copy (重複の写し)

In the route panel, a correspondence overlapping the main one horizontally or vertically, such as a copy of a segmental duplication. Not counted as an inversion.

## Projection (genes)

The reference gene annotation mapped onto the nodes each haplotype traverses, using the nodes it shares with the reference (Projection on screen), as opposed to the haplotype's own annotation (Annotation).

## Gene model

The shape of one transcript drawn under a haplotype's row in Linear: tall boxes are CDS and lines are introns. Non-coding exon parts and UTRs are drawn as lower boxes.

## Ribbon

A band over the graph showing the route of a selected path. Chosen in Paths.

## Bands between rows

In the Per row layout of Linear, the colored bands joining the same place in neighboring rows. They cross at inversions. Turned on and off with Links under Tracks.

## Display budget

The maximum number of nodes drawn on one screen of the graph. Where it would be exceeded, a coarser layer is drawn. Set under settings (gear) › Graph › 表示予算.

## Loss-of-function flag

A gene that, translated from the haplotype's sequence, loses its start codon, stops before 90% of the reference protein length, or has a frameshift that does not recover. Shown with a red frame. See [Genes and variants](04-genes-variants.md#what-the-frames-mean).
