# Viewing the graph

[日本語](../../ja/guide/02-graph.md)

Change how the graph is drawn, overlay haplotype routes, color by annotations, find places, and inspect nodes.

## Change the level of detail

Zooming in switches automatically to finer [layers](glossary.md#layer). In coarse layers one circle stands for many nodes. Detail at the top left lets you step coarser (−) or finer (+) than the automatic choice. Click the label to return to Auto. Max means there is no finer layer.

![After going to chrY:20,500,000 with Locus. Detail is at the top left](../../images/guide/graph-detail.png)

The number of nodes drawn on screen is capped (the [display budget](glossary.md#display-budget)). In crowded places where the finest layer cannot be shown, the screen says so. Then select paths and use Selected only, or narrow the range with Linear's Link › Filter (below).

## Choose how to draw (Graph ▾)

![The Graph menu](../../images/guide/graph-menu.png)

- Edge width: Fixed, Haplotypes (number of haplotypes using the edge), or Reads (number of reads spanning the edge)
- Node labels: Node ID, Length (bp), Bases (bases of short nodes), Ref position (approximate position on the reference), Read depth
- Copy number:
  - Color by variation: colors nodes by how much the copy number varies among all haplotypes, without selecting paths (below)
  - Numbers: per-node copy number of the selected haplotypes, written as numbers. All shows all; Differences shows only nodes where the selected haplotypes differ
  - Ribbon width = copy number: draws the ribbons of the selected haplotypes with a width proportional to the copy number at each node (twice as wide where a haplotype passes twice, up to 8 times; leaf and bubble nodes only, cluster nodes of coarse layers stay at 1)
- Dim unselected: draw nodes not used by the selected haplotypes faintly
- 表示を初期値に戻す (reset view): restore coloring and overlays to the defaults. The selected haplotypes stay

Length (bp) makes deep zooms of large graphs slow. A Slow view chip appears in the top bar; press its Off to go back.


### Coloring by copy-number variation

Copy number › Color by variation shows, for each node, the share of its sequence where haplotypes have a copy number different from that of most haplotypes (the mode). Red means more copies than the mode, blue fewer (including haplotypes that lack the sequence), purple both in similar amounts. Grey is below 1%. It cannot be combined with the annotation colors (Annotations › Color): choosing one turns the other off.

- Only haplotypes that have sequence in the surrounding region of about 1 Mb are counted. Haplotypes missing the whole region, such as on sex chromosomes or at assembly gaps, are not counted as "fewer".
- Sequence length is used as the weight, so single-base SNP alleles have almost no effect; long presence/absence differences and different numbers of repeat copies stand out.
- So that CNVs are not lost when zoomed out, a node of a coarse layer takes the color of its densest part of 5 kb or more in slightly finer layers (down to 2 layers below). Nodes shorter than 5 kb take the color of the region of 5 kb or more that contains them.
- Hovering over a node shows the shares of more and fewer copies, how many bp per haplotype differ from the mode on average, and the copy-number distribution of the most variable leaf node below it (how many haplotypes have ×0, ×1, …; the mode in bold).

This needs the sidecar `<db>.tiledcn` written by the `cnvar` preprocessing step. Without it the item is not shown (add it to an existing DB with `amipa prep upgrade --only cnvar`).

## Overlay haplotype routes (ribbons)

Press Paths to show the list of haplotypes on the left. Samples with two or more haplotypes are grouped under a sample heading. Click a row to overlay that haplotype's route on the graph as a colored band (a [ribbon](glossary.md#ribbon)). Click a sample heading to select all of its haplotypes (click again to clear them).

![Three haplotypes selected](../../images/guide/ribbons.png)

- Selected haplotypes are pinned at the top of the list. All, Invert and Clear select all, invert, and clear. Filter narrows by name.
- Hide ribbons hides the ribbons but keeps the selection.
- Selected only draws only the nodes used by the selected haplotypes. This lets you reach deeper layers where the display budget would otherwise be exceeded.
- Arrows on ribbons mark only stretches traversed opposite to the reference (inversions). To see the order of traversal, use the [path of an interval](03-linear.md#draw-an-intervals-path-on-the-graph).
- Where several ribbons share a node, they are drawn side by side.

## Selected haplotypes

Whether you select in the Paths list, on a Linear row name, or in the Inspector's 通る株 (haplotypes through the node), it goes into one set: the selected haplotypes. They appear as chips in the top bar.

![Selected haplotypes in the top bar, with the full list opened by +3](../../images/guide/chips.png)

- × on a chip removes that haplotype. すべて解除 (clear all) removes all.
- Click a chip's name to jump to that haplotype's row in Linear.
- When the bar is narrow, only the first few chips are shown; +k opens the full list.
- The selected haplotypes drive the ribbons in the graph, the colored dots before Linear row names, Linear's 選んだ株だけ (selected only) and Selected first, and Copy number's Numbers and Ribbon width.
- They are stored in the URL as `haps=`, so a shared link selects the same haplotypes.

## Color by annotations (Annotations ▾)

For each annotation, choose a fill (Color, one at a time) and names (Label, any number). Only annotations present in the database are listed (Bands = cytogenetic bands, Regions = CHM13 centromere and satellite regions, Genes = gene density and names).

![Colored by Bands with band names. The legend is at the bottom left](../../images/guide/annotations.png)

## Show related sequence nearby (Homology)

Homology in the top bar (off by default) draws faint lines between pairs of nodes that share sequence. A line joins two nodes of the layer currently drawn whose sequences share more k-mers (short substrings) than expected by chance, and that are placed near each other in the layout. Typical causes are segmental duplications, repeat copies and inversions that the graph keeps as separate nodes. Only pairs with at least one end in the current view are drawn. The lines are computed when the database is built; databases built without them show the button with a dashed outline, and its tooltip gives the reason.

- Strength: darker lines are stronger. Strength is the larger of the pair's own score (the significance of the shared k-mers, as −log10 of a p-value) and the best score among the finer-layer pairs it contains, so a coarse pair whose parts match strongly is also drawn dark.
- Hover over a line to see the two node names, the strength (best), the pair's own score, the number of shared k-mers and their fraction of the smaller node. When the strength comes from a finer layer, the number of layers below is shown.
- Click a line to move the view to its far end. The level of detail stays the same.
- Thinning: at most 2,000 lines are drawn per view, keeping the strongest. When lines were left out, the label at the top of the graph says so (for example "thinned: the 2,000 strongest of 15,342"). Zoom in to see the weaker ones. The limit can be changed with `homolcap=<number>` in the URL (up to 20,000).

The button is unavailable when the database has no homology index, when the index is in an older format, or when the spatial index was rebuilt after the homology index was made. In the last two cases, rebuild the homology index (see [Commands](../reference/cli.md)).

## Find a place

Choose the kind in the top Find, type, and press Enter.

| Kind | What to type | Example |
|---|---|---|
| Node | Segment name in the original GFA | `80957609` |
| Locus | Reference position | `chrY:12,300,000` |
| Gene | Gene name (only databases with gene annotations on the graph) | `MAPT` |
| Read | Read name (only databases with reads) | |

The view moves there and marks the node with an orange circle. Kinds the database does not support are not offered.

## Inspect a node (Inspector)

Click a node to show its details in the Inspector on the right. What the Inspector shows is called "what you are inspecting". Sections come in a fixed order, and sections that do not apply are left out. Click a section heading to fold or unfold it (the browser remembers this).

![Inspecting a node, with two of the haplotypes through it selected](../../images/guide/node-panel.png)

| Section | Contents |
|---|---|
| 概要 (overview) | Length, type, position on the reference (reference name and exact, inferred or multiple), annotations (bands, regions, genes; click a gene name to outline that gene). グラフで寄せる (center the graph) and Linear で見る (move Linear to this node, keeping the Nodes or Bases level if you are in one) |
| 通る株 (haplotypes through the node) | Each haplotype through the node, how many times it passes, and the direction of each pass (→ forward, ← reverse). ⚠ marks haplotypes that pass twice or more, or in both directions. A checkbox adds or removes the haplotype from the selected haplotypes. すべて選ぶ (select all) adds every haplotype in the list; Paths で表示 makes the list the selection and opens Paths; Linear で表示 moves Linear to this node and outlines the rows of the listed haplotypes in orange, without changing the selected haplotypes, the ribbons or the Linear rows |
| リード (reads) | Number of reads aligned to the node, per sample (databases with reads only) |
| 配列 (sequence) | The bases (long nodes show the first 100 kb, Load all loads the rest). Copy, save FASTA, 外部で調べる ▾ ([Look things up in external services](03-linear.md#look-things-up-in-external-services)) |
| 比較 (comparison) | Put this node in slot A or B and align it with minimap2 against another node, a haplotype interval or a pasted sequence ([Compare two sequences](03-linear.md#compare-two-sequences)) |

- For a circle in a coarse layer (several nodes merged), the direction in 通る株 is the direction in which the haplotype passes this place, not a node orientation. Reads are not counted. To see sequence, zoom in and pick a single node.
- × in the Inspector heading, Esc, or a click on empty space in the graph or Linear stops inspecting. The selected haplotypes stay. If a menu is open, Esc closes the menu first. While text is selected, Esc does nothing.
- Text in the Inspector can be selected and copied (Ctrl+C or ⌘C). The ⧉ next to names, coordinates and reference positions copies that value. The ⧉ in the Paths list copies the names of the selected haplotypes (or of the listed ones if none is selected), one per line.
- Open and close the Inspector with Inspector in the top bar. Drag its left edge to resize it.
- What you are inspecting is stored in the URL as `focus=` (for example `focus=n:80957609`).
- While inspecting a node, Shift+click another node to make a haplotype interval between the two ([Make a haplotype interval](03-linear.md#make-a-haplotype-interval)).

## Inspect an edge

Click an edge (a line joining nodes) where there is no node, and the Inspector shows that edge. Clicking near the line is enough (4 px on screen, or half the drawn width plus 2 px for thick edges). A node under the pointer takes priority.

![Inspecting an edge. The selected edge is drawn thick in orange](../../images/guide/inspector-edge.png)

| Section | Contents |
|---|---|
| 概要 (overview) | Layer, the two end nodes (click to inspect one) and their lengths. For leaf edges, the orientation pairs of the passes (for example `n80957657+ → n80957658+`) and their counts. For upper-layer edges, the number of leaf edges it stands for, with examples. Cycle hints (a haplotype passes twice or more, in both directions, or returns to the same edge nearby). Linear で見る (show in Linear) moves Linear to the edge and outlines the rows of the haplotypes through it |
| 通る株 (haplotypes through the edge) | The haplotypes that pass through this edge (exact; haplotypes that reach the two ends from elsewhere are excluded). For leaf edges, per-haplotype counts and directions (→ from the first end to the second, ← the reverse). A checkbox adds the haplotype to the selected haplotypes. 座標を見る (show coordinates) fetches the contig position of each pass only when pressed (up to 200 passes or 3 seconds) |
| リード (reads) | The number of reads spanning the edge, per sample (leaf edges in databases with reads) |

- Counts and directions cover the passes near the edge's position on the shared axis. Passes through distant copies are not counted, so a haplotype may show "? 回" or a smaller count (the set of haplotypes is exact).
- The edge being inspected is stored in the URL as `focus=e:<end 1>,<end 2>@<layer>`.

## Link with Linear

While Linear is open, the graph nodes on screen are colored by where they fall in the Linear range (Link › Color), and the graph follows when you move the Linear range (Link › Follow). See [Viewing Linear](03-linear.md#link-with-the-graph).
