# The first five minutes

[日本語](../../ja/guide/01-first-look.md)

Open the demo and try the graph and Linear once each. This page uses the small databases (hprc-v1.1-mc-grch38-chrY and hprc-v1.0-mc-grch38-chr20-22) as examples.

## Open the demo

Open the demo URL in a browser. Choose the database in the selector at the top left.

<!-- TODO(demo server): add the Azure demo URL here once it is up -->

Databases in the demo:

| Database | Contents |
|---|---|
| hprc-v1.1-mc-grch38-chrY | Human chromosome Y (19 samples). A good place to start |
| hprc-v1.0-mc-grch38-chr20-22 | Human chromosomes 20, 21 and 22 (90 haplotypes), with per-haplotype genes, repeats and reads (HG002, HG003, HG004) |
| ecoli50 | 50 E. coli strains, with many inversions and rearrangements |
| hprc-v1.0-mc-grch38 | Human whole genome (HPRC release 1 Minigraph-Cactus graph, GRCh38-based, 90 haplotypes), with genes (GENCODE v46), repeats and reads |
| hprc-v2.0-mc-grch38 | Human whole genome (HPRC release 2, 464 haplotypes). Being prepared |


## Parts of the screen

![Parts of the screen](../../images/guide/first-screen.png)

1. Database selector. The list shows each DB's display name (e.g. HPRC v1.0 · Minigraph-Cactus · GRCh38 · 90 haplotypes); the URL parameter `db=` uses the file name. The ⓘ next to it shows which graph the DB was built from (name, size and origin of the input GFA, builder, reference, number of haplotypes, annotation and read inputs, prep version). It can also be opened from About in the settings (gear). Its Sources & citation section lists where the data came from, their terms and how to cite them; the one-line credit at the lower right of the graph view opens the same section, and About the data in the settings lists the sources of all DBs
2. Search (Find). The selector on the left chooses what to search for (Node, Locus, Gene, Read)
3. Menus: Graph (how the graph is drawn), Homology (lines between nodes that share sequence, see [Viewing the graph](02-graph.md#show-related-sequence-nearby-homology)), Annotations (coloring and labels from annotations), Export
4. Selected haplotypes (選んだ株). Haplotypes selected in Paths, Linear or the panel on the right appear here as colored chips. × removes one; すべて解除 (clear all) removes all
5. Panel switches: Paths (haplotype list on the left), Inspector (the panel on the right), Linear (the Linear panel at the bottom), Edit (move nodes). At the right end: settings (gear) and a link to this documentation (?)
6. The Paths panel. Selecting haplotypes overlays their routes on the graph as bands (ribbons)
7. The graph: the pangenome graph laid out in 2D. Click a node to inspect it in the Inspector on the right
8. The Inspector: details of what you clicked (a node, a piece in Linear, or a read)
9. The Linear panel: all haplotypes on one shared horizontal axis, one row each, to compare order and orientation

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

- To go to a position, choose Locus in the top Find and type e.g. `chr22:42,126,000`.

In databases whose graph carries gene annotations (hprc-v1.0-mc-grch38 in the demo), you can also choose Gene in the top Find. The graph moves to the gene and outlines it (the legend at the bottom left gives the exon and intron colors; × removes it).

![Top Find › Gene with MAPT on hprc-v1.0-mc-grch38](../../images/guide/find-gene-graph.png)

## What to read next

- Drawing options, ribbons, annotations, node details: [Viewing the graph](02-graph.md)
- Comparing order, orientation and duplications across haplotypes: [Viewing Linear](03-linear.md)
- Per-haplotype genes and loss-of-function flags: [Genes and variants](04-genes-variants.md)
- Reads: [Viewing reads](05-reads.md)
- Going through a list of candidates: [Working through a list of sites](06-worklist.md)
- Exporting figures and data: [Exporting figures and data](07-export.md)
- Working faster: [Tips and shortcuts](tips.md)
- Words on the screen: [Glossary](glossary.md)
