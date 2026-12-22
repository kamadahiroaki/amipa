# Viewing Linear

[日本語](../../ja/guide/03-linear.md)

Linear lays all haplotypes, one row each, on [the horizontal axis shared by all haplotypes](glossary.md#shared-axis) and lets you compare order, orientation, deletions, duplications and insertions. The axis is built from the graph, so differences between haplotypes are seen together with the graph nodes they involve. Open it with Linear in the top bar.

![The whole of chr22 in hprc-v2.0-mc-grch38 at the Blocks level (similar rows merged with Collapse similar)](../../images/guide/linear-blocks.png)

- Left: tree and row names. If two or more contigs of a haplotype pass through the range, the number follows the name, as in `2 contigs` (nothing is shown for one). Turn on Contigs under Tracks to see which contigs make up each row, in a strip under the row. Each piece is painted in the color of its contig; the colors cycle through 4 in order of appearance from the left, so neighboring contigs differ. Where another contig overlaps the same place, it is drawn in the lower half of the strip. Black ticks are contig ends, and names appear in the strip where there is room. Hover over the strip to see the contig name and position. Point at the name to see contig names and positions. A small purple mark after a name means that the current range overlaps a contig of that haplotype that is not shown as a row, because it follows nearly the same path as another contig of the same haplotype. Hover over the mark to see the contig names and positions. Turn on Hidden copies under Tracks to draw those spans as purple dashed lines under the row. Drag the border between the name column and the body to change the column width; double-click it to fit the names in view. The width is saved in the browser.
- Top: the scale of the shared axis and the strip of blocks (the overview). The strip's height is the fraction of haplotypes passing; red marks show where some haplotype passes twice or more. The label at the top left of the strip gives the reference position and length of the whole view and the number of blocks; hover over a block for its length and the number of haplotypes passing.
- Tracks at the right edge chooses the bands drawn under each row (genes, reads, insertion classes and so on).
- ? at the right end of the bar shows or hides the full legend.
- The line below the bar is the color key. ▾ at its right end hides it; Legend ▸, at the same right end, brings it back.

## Move the range

- Drag along the scale (top) to zoom to that range.
- Double-click a block in the top strip to go to it; double-click elsewhere to see everything.
- Fit shows everything, Back returns to the previous range and level, Zoom out widens 3× around the center.
- Type a gene name in the Gene box and press Enter to go to it. The chosen gene is highlighted with a pale band behind it and a colored name (the gene itself keeps the color of its type), and its copy number in each haplotype appears after the row name (`0`: not in the annotation of this haplotype; `外`: outside the range). Separate names with commas, as in `SMN1, SMN2`, to highlight several. ＋強調 in the candidate list adds a gene to the highlight without moving. Only hides the other genes. A gene on sequence with too few markers to be drawn as blocks is placed by its position on the contig.
- Genes opens a list of the genes in the displayed range; click a row to go to that gene ([Genes and variants](04-genes-variants.md)).
- From graph marks, as peaks on the overview, where the nodes currently visible in the graph fall on the shared axis. With a single peak it moves there.

## Levels (Blocks › Anchors › Nodes › Bases)

The narrower the range, the finer the level you can open. Click a level name in the bar, or use ↑ and ↓. Levels that cannot be opened for the current range are grey; hover to see how far to narrow. When you narrow below about 25 kb (600 nodes), Linear steps down to Nodes automatically.

| Level | What you see |
|---|---|
| Blocks | The range cut into [blocks](glossary.md#block); which blocks each haplotype passes, in what order and orientation |
| Anchors | Columns of [anchors](glossary.md#anchor) cut to screen width; the [allele](glossary.md#allele) of each column (majority or minority), deletions and insertions |
| Nodes | The nodes in range as columns. Opens when the range has at most 15,000 nodes and haplotypes × bp is at most 25 million |
| Bases | Base-level alignment. Same limits as Nodes |

In the Nodes and Bases columns, nodes traversed by many haplotypes form the frame. Where routes split between them, each route's nodes are kept together (the route taken by more haplotypes first). Substitutions of equal length (SNPs and the like) share one column.

### Open Nodes or Bases over a wider range

The limit on haplotypes × bp counts only the haplotypes shown as rows. With all 464 haplotypes of the HPRC release 2 graph, Bases opens up to about 54 kb; with 50 haplotypes, haplotypes × bp allows about 500 kb. The range must also have at most 15,000 nodes, which in the HPRC release 2 graph is reached at about 300 kb. Narrowing the haplotypes does not reduce the number of nodes. To see the whole of a long gene at the Bases level, narrow the haplotypes or collapse similar ones first.

To collapse similar haplotypes, set Order to Tree in Haplotypes ▾ and move the Collapse similar slider to the left. Only the representative of each collapsed group is read, and the limit counts only those. For example, the whole of MAPT in the HPRC release 2 graph (about 140 kb) does not open with all 464 haplotypes, but with the slider at 75 about 105 haplotypes remain and it opens. Collapsed rows are drawn as their representative at Nodes and Bases too, with `+n` before the name. If you move the slider after opening and a haplotype that was not read has to be shown, Linear reopens the level (or, if that would exceed the limit, keeps the current rows and says why).

To narrow by selection:

1. Select the haplotypes you want to compare: click row names, right-click a branch of the tree to take a whole group, or select haplotypes in the Paths panel of the graph (see [Select and order rows](#select-and-order-rows)).
2. In Haplotypes ▾, turn on 選んだ株だけ (selected only). Linear now shows only the selected haplotypes.
3. Alternatively, load an attribute table with Load… and turn on Only haplotypes in table to keep, for example, one population.
4. Open Nodes or Bases again. The grey level names and their hover text show the current limit for the haplotypes left.

Turn 選んだ株だけ off to return to all haplotypes.

The line above the panel explains the colors and marks of the current level. The labels there are in Japanese; this page gives their meaning.

### Blocks: colors and marks

- Color: block. The same color means the same place across haplotypes.
- Purple frame with a left arrow (逆向き（逆位）): a piece traversed opposite to the contig's main direction, i.e. an inversion. Only reversed pieces get arrows.
- White gap: deletion. Black dashed frame (転座): translocation.
- Hatching with `×k` (同じ場所を複数回): the same place is traversed k times (duplication).
- Pale fill with an orange top edge (位置の定まらない片): a piece without a settled position (shared by few haplotypes; its anchors scatter over a wide stretch of the shared axis). Not counted as a translocation.
- Grey dotted frame (置き違い（全株共通）): a misplacement on the shared axis. At least 80% of the haplotypes through the range carry the same piece displaced to the same place. On their own contigs it is continuous with its neighbors, so it is not counted as a translocation. Hover to see how many haplotypes out of how many.

![Blocks for ecoli50. Purple frames and arrows are inversions](../../images/guide/linear-inversion.png)

### Anchors: colors and marks

![CYP2D6 at the Anchors level](../../images/guide/linear-anchors.png)

- An allele is the sequence of nodes a haplotype passes in a column. The one carried by most haplotypes is the majority allele (pale block color); the rest are minority alleles.
- In narrow ranges minority alleles are colored orange, blue, green, purple and so on (same color = same sequence). In wide ranges, alleles unique to one haplotype are grey and shared ones run from orange to red (redder = shared by more haplotypes).
- White: no anchor (deletion). Black top edge: insertion (non-anchor sequence longer than the majority allele).

### The hover text

Hover over a piece to see an explanation. The first line says what happens in that haplotype at that place (inversion, deletion, insertion, minority allele, or SNPs at the Bases level). Ctrl+C (⌘C on a Mac) copies the text.

At the Blocks and Anchors levels the text ends with the span length (表示範囲の長さ): how many bp lie between the two ends of the current range on that haplotype's contig, the length of the same range on the reference haplotype, and the difference. Differences in the number of repeat units (the KIV-2 repeat of LPA, the AMY1 duplications) usually do not show up as repeated traversals in a graph; they show up as this difference in length. Divide the difference by the length of the repeat unit to estimate the difference in the number of units (choose the unit length yourself). For a haplotype whose contig ends inside the range, the text says which end it does not reach. Put both ends of the range outside the repeat, where all haplotypes share the sequence.

## One row at a time (Per row)

Consensus and Per row in the bar switch how rows are laid out.

- Consensus: all haplotypes lined up on the shared axis, so the same place lines up vertically.
- Per row: each haplotype in its own order (the order along its contigs). Colored bands ([bands between rows](glossary.md#bands-between-rows)) join the same place in neighboring rows, so rearrangements and inversions appear as crossings. When both rows have two or more copies of a block, the copies are joined one to one, matching similar order and direction. Between rows with different copy numbers, an extra copy is joined to the most similar one, so a crossing can appear where a copy in the opposite direction is gained.

![ecoli50 in Per row](../../images/guide/linear-perrow.png)

In Per row, a brown double line (コンティグ内の不連続, contig discontinuity) marks where stretches lying far apart on the reference are placed next to each other within the same contig: a different stretch placed next to it on the shared axis, not a translocation. Hover to see the contig name and the positions on either side.

![chr15:20–30 Mb of hprc-v2.0-mc-grch38 in Per row. Under the cursor is a brown double line (contig discontinuity)](../../images/guide/wg-chr15-jump.png)

### Example: the 8p23.1 inversion

Open hprc-v2.0-mc-grch38 (on the demo) and go to 8p23.1 by adding `trav=1&go=chr8:6,900,000-12,700,000` to the URL, or by pasting `chr8:6,900,000-12,700,000` into the box in List ▾. At the Blocks level, the middle of the rows of CHM13 and of the haplotypes carrying the region in the opposite orientation to GRCh38 gets purple frames and arrows (an inversion of about 4 Mb relative to GRCh38). In the two figures below, similar rows are merged with Collapse similar in Haplotypes ▾, reducing 464 rows to 32 (the CHM13 row is inside one of the merged rows). For the same inversion together with the graph ribbons and the dot plot, see [A tour of the demo › Example A](01-first-look.md#6-example-a-the-8p231-inversion).

![8p23.1 at the Blocks level](../../images/guide/wg-8p23-blocks.png)

In Per row, the bands joining neighboring rows cross at the haplotypes carrying the inversion.

![8p23.1 in Per row](../../images/guide/wg-8p23-perrow.png)

### Example: the MAPT (17q21.31) inversion

Open the region around MAPT with `go=chr17:45,300,000-46,700,000`. At 17q21.31 there are H2 haplotypes in which a region of about 1 Mb containing MAPT is inverted. In Per row, the pieces of the haplotypes that traverse it in the opposite orientation get purple frames and arrows, and the bands joining them to neighboring rows cross. Hovering shows 逆位（逆向きに通る） (inversion, traversed in reverse) with the contig range and length of that traversal.

![Around MAPT in Per row (similar rows merged with Collapse similar). Under the cursor is a piece traversed in reverse](../../images/guide/wg-mapt-perrow.png)

## Make a haplotype interval

A haplotype interval is a range on one contig ([glossary](glossary.md#haplotype-interval)). There are three ways to make one, and they all give the same Inspector contents.

- Shift+drag over a haplotype's row in Linear. The same gesture works at every level (Blocks, Anchors, Nodes, Bases). An orange band marks the row while you drag. A plain drag keeps its usual meaning at each level (at the Bases level it scrolls sideways). At the Blocks and Anchors levels the interval comes from the range on the shared axis; at the Nodes and Bases levels from the nodes at the two end columns.
- While inspecting node P in the graph, Shift+click another node Q. The Inspector lists the haplotypes that pass through both P and Q on the same contig; pick one (haplotypes that pass both but on different contigs are listed under 除いた株 (excluded) with the reason). If the haplotype passes through both in two or more places, pick which pass. Esc cancels and returns to P.
- 区間を入力… (enter an interval) in the Inspector. Choose a haplotype and enter contig coordinates (for example `JAHKSE010000012.1:1,203,401-1,251,880`) or reference coordinates (for example `chr8:8.21M-8.26M`). Reference coordinates are first mapped onto the nodes the haplotype traverses, and the result (end positions and length) is shown; press この区間にする (use this interval) to confirm. Coordinates are 1-based with both ends included.

The Inspector for an interval:

| Section | Contents |
|---|---|
| 概要 (overview) | How it was made, haplotype, contig, range, length (with the difference from the reference length when the reference position is a single place), range on the shared axis, position on the reference (the same range of the shared axis on the reference haplotype), genes (this haplotype's annotation). Linear で見る and ドットプロットを見る |
| 経路 (path) | Draws the order in which the contig traverses the interval as a line on the graph (see [Draw an interval's path on the graph](#draw-an-intervals-path-on-the-graph)) |
| 配列 (sequence) | The interval's sequence (up to 1 Mb; fetched on opening up to 100 kb, longer ones with 配列を取る). Copy, save FASTA, 外部で調べる ▾ |

The interval is stored in the URL as `focus=i:<path name>:<start>-<end>` (0-based, end excluded).

### Draw an interval's path on the graph

When a haplotype interval is in the Inspector, the graph shows a line that joins the nodes in the order the contig traverses them. A ribbon only colors the nodes a haplotype passes through; the path also shows their order and direction.

- The color runs from light to dark. Where the path only bends, the shade is continuous; where it crosses itself, lines of different shades meet. The shade follows the order within the part that is in view.
- Arrowheads show the direction, and the numbers along the line are contig coordinates.
- Where the contig passes the same node twice or more, the line splits into parallel lines.
- End marks: a filled dot is an end of the interval, an open circle is the end of a contig fragment (the sequence beyond it is not in the graph), and a black bar is the start of the contig.
- 前後 5 Mb も描く (also draw 5 Mb on each side): draws the same contig on both sides, to see where the interval comes from and where it continues.
- この経路を残す (keep this path): keeps the path on the graph when you select another interval (up to four). Next to the same range of the reference, the arrowheads of an inversion point the opposite way. × removes it.
- For a selected haplotype, its ribbon is left out on the nodes where its path is drawn.
- The path is not drawn when the graph view is too wide; zoom in to see it. Clear グラフに経路を描く (draw the path on the graph) to hide it. The setting is kept in the browser.

## A contig's dot plot (pairwise correspondence)

Click a piece in a row to inspect that pass (a haplotype interval) in the Inspector on the right: haplotype, contig, range (1-based, both ends included) and range on the shared axis. Black lines mark the piece above and below. ドットプロットを見る (show dot plot) in the Inspector opens the dot plot panel to the right of Linear.

![The dot plot panel](../../images/guide/route-panel.png)

The panel shows, as a dot plot and a table, how two sequences (X and Y) correspond through the nodes they share, at bp resolution.

- X axis: the haplotype laid out horizontally. Consensus uses the columns of the shared axis in the window themselves.
- Y axis: what to compare against: Reference, Consensus (the shared axis), or another haplotype.
- Range: In window uses only the part through the nodes of the Linear range; Whole contigs uses the whole contigs.
- Merge gaps ≤: insertions and deletions up to this length stay inside one segment (500 bp, 2 kb, 10 kb, 100 kb).
- Show copies: draw duplicate copies in the plot.

How to interpret the plot:

- Blue (同じ向き): same orientation. Red (逆向き): opposite. Contigs on both axes are oriented to the shared axis (contigs drawn as reverse complements for this are listed above the plot).
- Faint lines (重複の写し): duplicate copies, i.e. other correspondences overlapping the main one horizontally or vertically (segmental duplications and the like). Not counted as inversions.
- Axis labels: the row next to the frame holds tick values and the row outside it holds contig names. Tick values mark both ends of each segment; the ends of the plot and every break always get a value (values that collide move to a second row, and any that still do not fit appear on hover). Each axis uses one unit, given in its title. Segments drawn as reverse complements run from the larger value.
- Grey solid lines mark a change to another contig. ≈ on an axis marks where the same contig leaves the window and comes back (the range in between does not pass through the window's nodes, so it is not on the axis). // on an axis marks a change to another fragment of the same contig (the sequence in between is not in the graph; it was removed at construction).
- Grey bars on the bottom and left edges (対応なし): ranges present on one side only.
- Yellow band: the contig you clicked.

The table below the plot lists segments in horizontal order.

![The segment table](../../images/guide/route-table.png)

- 対象 (target) and 相手 (partner): coordinates on each side. The arrow gives the orientation.
- Chips: 逆位 (inversion; the same contig also has same-direction segments), 向き逆（コンティグ全体）(whole contig reversed; cannot tell from here whether it is an inversion), 入れ子の逆位 (nested inversion), 重複の写し（順・逆）(duplicate copy, same or opposite direction).
- 写し n ▸ opens the duplicate copies overlapping this segment.
- 移動 (go) moves Linear and the graph to the segment.
- 比べる (compare) aligns the target and partner sequences of the segment with minimap2 and opens the comparison window (each side up to 1 Mb; see [Compare two sequences](#compare-two-sequences)). For a reversed segment the partner is reverse-complemented first.
- 縦だけにある範囲 below the table lists ranges of 10 kb or more present only on the Y side.

URL parameters `route=<contig>`, `rhap=<haplotype>`, `rax=ref|cons|hap:<haplotype>`, `rwin=0` (whole contigs) and `rgap=<bp>` let you share a view with this panel open.

## Compare two sequences

The 比較 (comparison) section of the Inspector aligns two sequences. Each side can be a node (leaf), a haplotype interval or a pasted sequence.

![The comparison window: 100 kb of reference chr22 against about the same range in HG01433#2](../../images/guide/compare.png)

1. Show the first item (a node or a haplotype interval) in the Inspector and press A に置く (put in A).
2. Show the other item and press B に置く (put in B). To compare with your own sequence, press 配列を貼る (paste sequence), paste FASTA or plain bases, choose the slot and press 置く (put).
3. Choose the orientation. 自動 (auto): align B as it is and say so if the main hit is reversed. 順 (forward): as it is. B を逆相補 (reverse-complement B): reverse-complement B before aligning.
4. Press 比べる（minimap2）(compare).

The server runs minimap2 (`-x asm20 -c --cs`, plus `-k 13 -w 5` when both sequences are under 10 kb), with A as the query and B as the target. Each sequence may be up to 1 Mb, and up to 2 Mb in total when a pasted sequence is involved. A run is stopped after 60 seconds. The server runs at most 2 comparisons at a time and answers "busy" beyond that.

The result window:

- 一致 (identity): the fraction of aligned columns with the same base (PAF column 10 divided by column 11, so insertion and deletion columns count in the denominator), with the aligned bp and the lengths of A and B.
- Counts of differences: SNP (single-base substitution), 挿入 (insertion: in A, not in B), 欠失 (deletion: in B, not in A), 逆向き (reversed: a block aligned opposite to the main hit, a candidate inversion), A だけ and B だけ (A only, B only: ranges of 50 bp or more that align nowhere).
- Dot plot: A horizontally, B vertically. Blue is the same direction, red the opposite, drawn the same way as the dot plot panel next to Linear. With 共有するノードを重ねる (overlay shared nodes) checked, and both sides haplotype intervals of the same DB, the ranges where the two pass through the same nodes are drawn as faint orange bands. This is an annotation of the graph's correspondence, not part of the alignment.
- List of differences: kind, position in A, position in B, length and bases. Positions are 1-based; for a haplotype interval they are contig coordinates, otherwise positions within the sequence. Positions in B are counted in B's original direction even when B was reverse-complemented. Clicking a row moves the graph to the node at that position and Linear to the surrounding range. The list can be filtered by kind. TSV を保存 (save TSV) writes all rows, headed by A, B and the minimap2 version and arguments.

- BLAST で 2 配列（新しいタブ）(BLAST two sequences, new tab) opens the NCBI BLAST two-sequence form (blastn) with A and B filled in (each up to 100 kb). Press run in that tab. The results do not come back to this page.
- The slots are kept in the URL as `cmpA=` and `cmpB=` (same syntax as `focus=`), and the orientation as `cmpo=fwd|rcB`. Pasted sequences are not put in the URL.
- 比べる (compare) in the dot plot panel's table puts the segment's target and partner in A and B and opens the same window.

## Copy number

Copy number under Tracks (on by default) shows, for each haplotype, how many times that haplotype passes each segment of the shared axis. All contigs of the haplotype are counted, including contigs that are not shown as rows because they follow nearly the same path as another contig of the same haplotype (excluded contigs).

- A thin band under each row: grey = deletion (most haplotypes pass but this one does not), light grey = no contig of this haplotype reaches the segment (an assembly break; copy number unknown), no color = 1, blue = 2, dark blue = 3 or more (darker for more). Hover over the band to see "copy number ×N" and the contigs whose traversals overlap that segment (with positions, and whether a contig is excluded).
- The summary band under the header (copy number): for each screen column, the fraction of shown haplotypes with a deletion, 2 passes, or 3+ passes, stacked (grey, blue, dark blue). The bar height is the square root of the fraction, so small peaks stay visible. Even in the Fit view, places where copy number differs between haplotypes show up as peaks. Click the band to go to the peak containing that column.
- The segment size depends on the width of the range. The finest segments are about 128 nodes (whole human genome; finer in small graphs), and wider ranges merge segments. A merged segment keeps the highest count inside it (where it is 2 or more), so small duplications do not disappear in the whole view. Deletions are kept only when larger than 1/128 of the merged segment's bp (every haplotype has small deletions, and keeping all of them would fill the whole view with grey).
- A segment counts as 2 or more when at least a quarter of its bp is passed 2 or more times. Repeats (satellites and so on) also count. A finest segment is a deletion when the bp this haplotype passes is less than half the median of the haplotypes whose traversals overlap the segment. Where the reference has the segment and at least 20% of haplotypes have it, the median of the haplotypes that have it is used instead, so deletions carried by most haplotypes (GSTM1, for example) are shown too; a haplotype that becomes a deletion only because of this higher baseline must lack at least 500 bp (so the absent side of a small insertion polymorphism is not counted). If the same contig passes on both sides of the segment, a jump over it (a large deletion) also counts.

Some copy-number differences do not show in the band. In minigraph-cactus graphs a gained copy usually does not pass the same nodes twice; it is placed in a separate segment that only a few haplotypes pass (AMY1, FCGR3B and others), so the band stays at 1. With Copy number on, Linear therefore measures for each haplotype the length between the two ends of the shown range (the locus length) and shows the difference from the reference before the row name.

- `+188.2kb`, `−94.3kb` before the name: the locus length minus the reference's (not shown when the difference is under 1 kb and under 2% of the reference). When there are three or more length groups that differ by the same step (about 94 kb at AMY1), the step is estimated and the number of steps is added, as in `(+2)`. Check the annotation for how many genes one step contains.
- `N 540.7kb` (orange): the haplotype's contig is split within the range by a gap of N (the N are not in the graph). If the length is close to the reference's, the gap was sized to the reference and the region was not assembled; it is not a deletion.
- `⇄` (purple): compared with the other haplotype of the same person, one is shorter and the other is longer by about the same amount. Shown only when both lengths are rare (1% of haplotypes or fewer) or one of them has an N gap. It suggests an assembly error that placed one haplotype's sequence in the other (scaffolding or phasing). A real copy-number polymorphism can look the same, so check with read depth or similar evidence.
- Hovering over a row shows the length, the difference from the reference, the number of steps, the gap and the other haplotype of the same person. Hovering over the summary band under the header shows the length groups (length and number of haplotypes).
- Set Order in Haplotypes ▾ to Locus length to sort haplotypes by locus length.
- The ends of the locus are the anchors nearest to the ends of the range. Groups separate clearly when the range covers the whole region that differs and both ends fall in shared sequence. Not shown when the reference length exceeds 5 Mb.

Expand copies under Tracks (off by default) draws overlapping traversals of the same haplotype (second and later ones) and the traversals of excluded contigs in lanes under that haplotype's row. Lanes are packed in order of start on the shared axis (the number of lanes is the largest number of overlapping traversals in the range), and named like "haplotype copy 2/3". Pieces of excluded contigs have a dashed purple outline. In Blocks and Anchors they are split into lanes; in Nodes and Bases each traversal is a row (rows for excluded contigs are included). Up to 8 lanes per haplotype and 400 lanes in total. Narrow traversals that are not drawn individually in wide ranges are not split into lanes.

Copy number comes from `.cnv`, built by the trav stage. Add it to an older output with `amipa prep upgrade --out <output> --only cnv`. Without `.cnv`, Copy number is greyed out and no band is drawn.

## Insertion classes

When the database includes insertion classification ([how to build it](../setup/03-your-data.md#classifying-strain-side-insertions-optional)), Tracks › Insertions draws boxes and labels under the pieces of each row (for example `LTR12C 83%`, or `chr22:42.14M の写し` = a copy of chr22:42.14M).

![Insertion labels around CYP2D6: HERVIP10F-int (LTR) insertions and adjacent tandem duplications](../../images/guide/insertions.png)

- Covered: sequences of 50 bp or more absent from the reference, and sequences present only in the reference (black dotted frame).
- Colors: repeat class (LINE, SINE, LTR, DNA, simple repeat/satellite), copy of the reference, adjacent tandem duplication, no copy in the reference, unclassified (short). The legend is on the line above the panel.
- Hover to see the RepeatMasker (public Dfam library) and minimap2 (copies in the reference) results, with the tool and library versions.
- These were computed locally when the database was built. Nothing is sent outside while viewing.

## Look things up in external services

Sequences are looked up from the 配列 (sequence) section of the Inspector on the right. Clicking an insertion box shows that insertion as a haplotype interval in the Inspector (its description and RepeatMasker hits go into the overview). To look up one visible row, Shift+drag over that row to make a haplotype interval ([Make a haplotype interval](#make-a-haplotype-interval)).

![An insertion clicked, with Dfam chosen from 外部で調べる ▾ in the sequence section. A confirmation appears before sending](../../images/guide/inspector-interval.png)

The sequence section has the sequence (only the start is shown on screen for long ones), コピー (copy), FASTA を保存 (save FASTA) and 外部で調べる ▾ (look up externally). The items of 外部で調べる ▾:

Queries go directly from your browser; the AMIPA server does not relay them. Each button first shows a confirmation such as "1,634 bp を Dfam（dfam.org）へ送る" (send 1,634 bp to Dfam); choose 送る (send) or やめる (cancel). Results stay only in this browser's memory and are appended to the label.

| Item | Destination | What is sent | Limit |
|---|---|---|---|
| Dfam | dfam.org sequence search | the sequence | 50,000 bp |
| VEP（GRCh38） | rest.ensembl.org (Ensembl VEP) | variant lines: for an interval made from an insertion box, the reference position and inserted sequence; for an interval made by Shift+drag at the Bases level, the differences from the reference as VCF lines (offered only in these two cases) | 200 per request, 5,000 bp each |
| BLAST（新しいタブ） | blast.ncbi.nlm.nih.gov in a new tab | the sequence (filled into the form; you press run in that tab) | 100,000 bp |
| BLAT（新しいタブ） | genome.ucsc.edu in a new tab (hg38, dm6) | the sequence | 25,000 bp |
| BLAST の結果を読む (load BLAST result) | none | loads a local file (tabular `-outfmt 6` or `7`, or NCBI JSON) | none |

- BLAST and BLAT results do not come back to this page. Save the BLAST result to a file and load it with "BLAST の結果を読む" to add it to the label.
- Dfam can take a long time when busy (the window gives up after 30 minutes).
- Gene function details (summary, GO, associated diseases) are queried from MyGene.info and UniProt with the ⓘ on a row of the Genes list ([Gene details](04-genes-variants.md#gene-details)).
- Export › External resources + citations writes out the external resources used and how to cite them ([Exporting figures and data](07-export.md)).

## Select and order rows

![The Haplotypes menu](../../images/guide/menu-haplotypes.png)

Use Haplotypes ▾ in the Linear bar, together with the row names and the tree.

- Click a row name (right-click does the same) to select or clear one haplotype; right-click a tree branch (vertical line) and use the menu to select or clear everything below it (the menu shows the number of haplotypes). This is the same set as the [selected haplotypes](02-graph.md#selected-haplotypes) in the top bar. Clear removes all.
- 選んだ株だけ (selected only): limit the Linear rows to the selected haplotypes. Off by default, so Linear shows all haplotypes. While it is on, the bar button reads Haplotypes: 選んだ株だけ.
- 選んだ株を上に写す (copy selected haplotypes to the top): put a copy of each selected haplotype's row just below the header (the row also stays in place). Off by default.
- 参照の株を上に写す (copy reference haplotypes to the top): always copy the reference haplotypes (GRCh38, CHM13 and the haplotype used as the seed of the shared axis) just below the header, whether selected or not. On by default.
- Load…: load an attribute table (TSV or CSV; first column is the sample or haplotype name). The file is not sent to the server. Its columns then appear under Group by to group rows. Only haplotypes in table shows only haplotypes listed in the table.
- Group by: Selected first (selected haplotypes first), Emphasized first (haplotypes outlined by the Inspector's Linear で表示), a column of the attribute table, or gene presence.
- Order: Tree, Name, or Locus length (see Copy number above).
- Collapse similar: merge close branches of the tree and show one representative (`+n` before the name). Useful with many rows. Works only when Order is Tree. At Nodes and Bases only the representatives are read, so the haplotypes × bp limit is reached later.
- Rows at most: set a number of rows, and the Collapse similar threshold is chosen to stay within it. It is chosen again when the range changes, and dropped when you move the slider.
- Keep apart: when haplotypes in a collapsed branch differ in the chosen property, show one row per value. The default is the copy number of the highlighted genes. Possible loss of function and the columns of a loaded attribute table can also be chosen.
- 選んだ株・固定した株は畳まない (never collapse selected and pinned haplotypes): on by default. A branch can still be collapsed when all of its haplotypes are selected.
- Keep tree: while on, the current tree and its open and collapsed branches are kept when the range or level changes. Use it to view a neighboring region with the grouping of the current one.
- Reset: undo branches opened or collapsed by hand and haplotypes pulled out of a group.

### Collapse and open branches

- Point at a branch (vertical line) of the tree: its range is shaded. Click to collapse the branch. Clicking inside the tree never changes the selected haplotypes.
- A collapsed branch is a red triangle. Click the triangle or the `+n` after the name to open one level; hold Shift to open everything below. Opening a branch right after collapsing it restores the previous state, including branches opened or collapsed inside it.
- Right-click a branch, a triangle or `+n` for a menu: collapse, open one level, open everything below, select or clear the haplotypes of the branch, or select only those haplotypes.
- Branches opened or collapsed by hand take priority over the Collapse similar slider. If the range changes while Keep tree is off, the tree is rebuilt, and the haplotypes you collapsed stay collapsed wherever they still form a branch.
- At Nodes and Bases, opening a branch reads the missing haplotypes. If that would exceed the limit, the branch stays collapsed and the reason is shown.

### Find a haplotype

Type part of a name in Find haplotype above the row names. With the pointer over Linear, Ctrl+F (⌘F) also goes to this box; press it again in the box for the browser's search. Separate several names with commas or line breaks. If an attribute table is loaded, attribute values such as `AFR` also match.

The list includes haplotypes hidden in collapsed branches or by filters, and shows where each one is. Enter, ↑ and ↓ move through the matches. Choosing a hidden haplotype pulls only that haplotype out into its own row; the rest of its group stays collapsed. Click × after the name to put it back. A collapsed row that contains matches shows their number in yellow, and its triangle turns orange.

The tree is a UPGMA tree built from the differences between haplotypes within the current range (not a phylogenetic inference). At the Anchors and Bases levels a deletion (gray in the copy-number band, or a gap inside a row) counts as a difference, so haplotypes sharing a deletion group together; places the contig does not reach are not counted. The tree is rebuilt when the range changes (unless Keep tree is on).

## Link with the graph

![The Link menu](../../images/guide/menu-link.png)

Choose with Link ▾ in the Linear bar.

- Color: color graph nodes on screen by block color if they fall in the Linear range, pale grey otherwise. While ribbons are shown, this coloring is off and the graph keeps its usual colors.
- Follow: move the graph to the Linear range whenever you change it.
- Filter: draw only the graph nodes that belong to the Linear range. Use it in crowded regions where the display budget is exceeded. The graph shows Filtered to Linear range; press 解除 (clear) there to go back.

## Choose tracks (Tracks)

Press Tracks at the right edge to open the list of bands drawn under the rows.

![Tracks](../../images/guide/menu-tracks.png)

| Item | Contents |
|---|---|
| Genes | Genes of each haplotype. Source chooses annotation or projection ([Genes and variants](04-genes-variants.md)) |
| Reads | Aligned reads. Samples chooses which samples ([Viewing reads](05-reads.md)) |
| Links | Bands between rows (colored bands joining the same place in neighboring rows in Per row) |
| Contigs | A contig strip under each row (contigs told apart by color, black ticks = contig ends, names), and arcs joining continuations |
| Clips | Where contigs were cut during graph construction (grey dashed lines) |
| Insertions | Insertion classes (above) |
| Hidden copies | Second traversals not shown as rows (purple under the row) |
| Copy number | Per-haplotype copy-number band and the summary band under the header (above) |
| Expand copies | Second and later traversals and excluded contigs in lanes under the haplotype (above) |
| Copies | Red bands for haplotypes passing twice or more |
| Repeats | Marks for repeat bodies and revisits |
| Boundaries | Vertical lines at block boundaries |
