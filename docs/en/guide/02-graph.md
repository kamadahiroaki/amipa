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
- Copy number: per-node copy number of the paths selected in Paths. All shows all; Differences shows only nodes where the selected paths differ
- Dim unselected: draw nodes not used by the selected paths faintly
- 表示を初期値に戻す (reset view): restore coloring, overlays and path selection to the defaults

Length (bp) makes deep zooms of large graphs slow. A Slow view chip appears in the top bar; press its Off to go back.

## Overlay haplotype routes (ribbons)

Press Paths to show the path list on the left, and choose the level (Sample, Haplotype, Contig) in the selector at its top right. Click a row to overlay that path's route on the graph as a colored band (a [ribbon](glossary.md#ribbon)).

![Three samples selected](../../images/guide/ribbons.png)

- Selected rows are pinned at the top of the list. All, Invert and Clear select all, invert, and clear. Filter narrows by name.
- Hide ribbons hides the bands but keeps the selection.
- Selected only draws only the nodes used by the selected paths. This lets you reach deeper layers where the display budget would otherwise be exceeded.
- Arrows on ribbons mean different things by level. For samples and haplotypes they mark only stretches traversed opposite to the reference (inversions). For contigs they show the contig's direction everywhere. A line above the list states the current meaning.
- Where several ribbons share a node, they are drawn side by side.

## Color by annotations (Annotations ▾)

For each annotation, choose a fill (Color, one at a time) and names (Label, any number). Only annotations present in the database are listed (Bands = cytogenetic bands, Regions = CHM13 centromere and satellite regions, Genes = gene density and names).

![Colored by Bands with band names. The legend is at the bottom left](../../images/guide/annotations.png)

## Find a place

Choose the kind in the top Find, type, and press Enter.

| Kind | What to type | Example |
|---|---|---|
| Node | Segment name in the original GFA | `80957609` |
| Locus | Reference position | `chrY:12,300,000` |
| Gene | Gene name (only databases with gene annotations on the graph) | `MAPT` |
| Read | Read name (only databases with reads) | |

The view moves there and marks the node with an orange circle. Kinds the database does not support are not offered.

## Node details

Click a node to open the panel on the right: length, position on the reference (Ref position), the paths through the node (haplotypes and contigs), and the sequence (Copy copies it). Drag the panel's left edge to resize it; × closes it.

![Node details](../../images/guide/node-panel.png)

Clicking a circle in a coarse layer (several nodes merged) shows the total length of what it covers. To see sequence, zoom in and pick a single node.

## Link with Linear

While Linear is open, the graph nodes on screen are colored by where they fall in the Linear range (Link › Color), and the graph follows when you move the Linear range (Link › Follow). See [Viewing Linear](03-linear.md#link-with-the-graph).
