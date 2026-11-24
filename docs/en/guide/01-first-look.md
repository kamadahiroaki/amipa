# The first five minutes

[日本語](../../ja/guide/01-first-look.md)

Open the demo and try the graph and Linear once each. This page uses the small databases (chrY and chr202122v2) as examples.

## Open the demo

Open the demo URL in a browser. Choose the database in the selector at the top left.

<!-- TODO(demo server): add the Azure demo URL here once it is up -->

Databases in the demo:

| Database | Contents |
|---|---|
| chrY | Human chromosome Y (19 samples). A good place to start |
| chr202122v2 | Human chromosomes 20, 21 and 22 (90 haplotypes), with per-haplotype genes, repeats and reads (HG002, HG003, HG004) |
| ecoli50 | 50 E. coli strains, with many inversions and rearrangements |

<!-- TODO(whole genome): add mc-grch38-v1 and hprc-v2-grch38 to the table when they are ready -->

## Parts of the screen

![Parts of the screen](../../images/guide/first-screen.png)

1. Database selector
2. Search (Find). The selector on the left chooses what to search for (Node, Locus, Gene, Read)
3. Menus: Graph (how the graph is drawn), Annotations (coloring and labels from annotations), Export
4. Panel switches: Paths (path list on the left), Linear (the Linear panel at the bottom), Edit (move nodes). At the right end: settings (gear) and a link to this documentation (?)
5. The Paths panel. Selecting samples or haplotypes overlays their routes on the graph as bands (ribbons)
6. The graph: the pangenome graph laid out in 2D. Click a node to see its details on the right
7. The Linear panel: all haplotypes on one shared horizontal axis, one row each, to compare order and orientation

## Move around the graph

- Drag to pan, scroll to zoom, double-click to zoom 2× at that point.
- Zooming in switches automatically to finer [layers](glossary.md#layer). From far away, one circle stands for many nodes.
- The Minimap at the top right shows where you are.

## Open Linear

Press Linear in the top bar to open the Linear panel at the bottom. Each haplotype is one row, and the horizontal axis is the [consensus coordinate](glossary.md#consensus-coordinate) shared by all haplotypes. Drag the border between the graph and the panel to resize it.

## Go to a gene

Type a gene name in the Gene box of the Linear bar and press Enter. Suggestions appear as you type.

![Going to CYP2D6 from the Gene box in Linear](../../images/guide/find-gene.png)

Linear and the graph move to the gene together. Below each row, that haplotype's genes are drawn as bands.

- In databases whose graph carries gene annotations, you can also choose Gene in the top Find.
- To go to a position, choose Locus in the top Find and type e.g. `chr22:42,126,000`.

<!-- TODO(whole genome): add a screenshot of top Find › Gene (e.g. MAPT) on a whole-genome database -->

## What to read next

- Drawing options, ribbons, annotations, node details: [Viewing the graph](02-graph.md)
- Comparing order, orientation and duplications across haplotypes: [Viewing Linear](03-linear.md)
- Per-haplotype genes and loss-of-function flags: [Genes and variants](04-genes-variants.md)
- Reads: [Viewing reads](05-reads.md)
- Going through a list of candidates: [Working through a list of sites](06-worklist.md)
- Exporting figures and data: [Exporting figures and data](07-export.md)
- Working faster: [Tips and shortcuts](tips.md)
- Words on the screen: [Glossary](glossary.md)
