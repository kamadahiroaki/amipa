# A tour of the demo

[日本語](../../ja/guide/01-first-look.md)

This tour goes through the AMIPA viewer on the public demo with real examples. On the human graph (HPRC release 2) you will look at the 8p23.1 inversion, a stop gain in ACTN3 (R577X), and that single-base difference together with sequencing reads. Before that, you will check the parts of the screen, moving around and narrowing the haplotypes; at the end, you will load your own list of sites. Nothing needs to be installed; a web browser is enough.

The "Open in the demo" link of each example opens that view on the demo directly.

## 1. Open the demo and choose a database

Open the demo, <https://amipa-demo.japaneast.cloudapp.azure.com>, and choose a database in the selector at the top left. This tour uses HPRC v2.0 · Minigraph-Cactus · GRCh38 (file name hprc-v2.0-mc-grch38.db). To open it directly: <https://amipa-demo.japaneast.cloudapp.azure.com/?db=hprc-v2.0-mc-grch38.db>.

Databases in the demo:

| Database | Contents |
|---|---|
| hprc-v2.0-mc-grch38 | Human whole genome: the HPRC release 2 Minigraph-Cactus graph (GRCh38-based, 464 haplotypes), with per-haplotype gene annotation (CAT), repeats, and HiFi reads of 10 samples (including HG002, HG003, HG004, HG00235 and HG03369) |
| 17-soybean-mc-2022-09-26 | 17 soybean strains |
| fly16 | 16 Drosophila strains |
| 10-t2t-apes-mc-2023v2 | Minigraph-Cactus graph of 10 telomere-to-telomere ape assemblies (human CHM13, GRCh38 and both HG002 haplotypes; chimpanzee, bonobo and gorilla, two haplotypes each), based on CHM13, with CHM13 gene (RefSeq) and repeat annotation |
| ecoli50 | 50 E. coli strains, with many inversions and rearrangements, and reads of MG1655 |

Notes on each database:

- hprc-v2.0-mc-grch38: with 464 haplotypes, laying out all of them in Linear takes time to fetch and draw. Narrow down to the haplotypes you want before going to finer levels ([5. Narrow the haplotypes](#5-narrow-the-haplotypes)). Minigraph-Cactus graphs leave out long stretches that align nowhere (roughly over 10 kb) from the contigs (clipping), so near centromeres and segmental duplications a haplotype's route can appear interrupted (see also the note on `//` in example A). Reads are HiFi from 10 samples (HG002 to HG007, HG00235, HG01167, HG03369, HG04187). HPRC release 2 data are released before publication and follow the HPRC publication policy.
- 17-soybean-mc-2022-09-26: about 34 million nodes, each with short sequence. Per-haplotype gene annotation is available only for the 8 strains that NCBI has annotated. There is no repeat annotation of the reference (Glycine_max_v4.0) and no reads.
- fly16: the reference is dm6. A contig that follows nearly the same route as another contig of the same haplotype ([redundant](glossary.md#redundant-contig-冗長)) is not shown as a Linear row, so a duplication that appears as two routes in the graph becomes one row in Linear. The small purple mark after the row name and Tracks › Hidden copies show it. No reads.
- 10-t2t-apes-mc-2023v2: the reference is CHM13 (hs1). Because the haplotypes include different species, differences between them are large and more stretches are clipped (centromeres, satellites and similar). Genes are RefSeq on CHM13 and GENCODE on the GRCh38 haplotype. No reads.
- ecoli50: a PGGB graph. The genomes are circular, with many inversions and rearrangements between strains. PGGB also merges repeats and similar sequences from different places into the same nodes, so the graph has many edges joining distant places and the layout is crowded. Rather than exploring in the graph alone, first narrow the range in Linear (gene name, reference coordinates or dragging the scale), then turn on Filter under Link ▾ in the Linear bar so the graph draws only the nodes of that range ([Linear › Link with the graph](03-linear.md#link-with-the-graph)). Reads are MG1655 HiFi (the first 30,000 reads).

The ⓘ next to the selector shows which graph the database was built from (input GFA, builder, reference, number of haplotypes, annotations and reads), and where the data came from, their terms and how to cite them.

## 2. Parts of the screen

![Parts of the screen, with the ACTN3 region open and HG03369 typed in the Filter of Paths](../../images/guide/tour-screen-parts.png)

1. Database selector and ⓘ (information on the database)
2. Search (Find). The selector on the left chooses what to search for (Node, Locus, Gene, Read)
3. Menus: Graph (how the graph is drawn), Annotations (coloring and labels from annotations), Export (figures and data)
4. Selected haplotypes. When you select haplotypes, they appear here as colored chips. × removes one; すべて解除 (clear all) removes all
5. Panel switches: Paths (haplotype list on the left), Inspector (the panel on the right), Linear (the Linear panel at the bottom), Edit (move nodes). At the right end: settings (gear) and a link to this documentation (?)
6. The Paths panel. Selecting haplotypes overlays their routes on the graph as colored bands ([ribbons](glossary.md#ribbon))
7. The graph: the pangenome graph laid out in 2D. The blue tick labels (such as 66.55 Mb) are positions on the reference (GRCh38). Click a node to inspect it in the Inspector
8. Detail (level of detail of the graph) and the Minimap (where you are in the whole graph)
9. The Linear bar: moving the range, row layout (Consensus, Per row), levels (Blocks › Anchors › Nodes › Bases), going to a gene, menus
10. The Linear panel: one row per haplotype on [the horizontal axis shared by all haplotypes](glossary.md#shared-axis). On the left, a UPGMA tree that places similar haplotypes next to each other

## 3. Look over the graph

Right after the database opens, you see the graph of the whole genome. Each chromosome is laid out as one line; the blue labels give the chromosome name and the reference position.

![The graph right after opening hprc-v2.0-mc-grch38](../../images/guide/tour-overview.png)

- Drag to pan, scroll to zoom, double-click to zoom 2× at that point.
- From far away, one circle stands for many nodes. Zooming in switches automatically to finer [layers](glossary.md#layer). Detail at the top left makes the graph one step coarser (−) or finer (+).
- In the Minimap at the top right, Overview shows the whole graph and Context the surroundings; the red frame and dashed lines mark where you are.
- In crowded places, a notice at the top left (Over budget) says that the number of nodes to draw exceeds the [display budget](glossary.md#display-budget). Zoom in further, or use one of the options in the notice, such as Filter to range (limit the graph to the Linear range).

## 4. Go to a place

Choose a kind in the top Find, type the term and press Enter. In this database the kinds are:

| Kind | What to type | Example |
|---|---|---|
| Locus | position on the reference (GRCh38) | `chr11:66,560,624` |
| Node | segment name in the input GFA | |
| Read | read name | |

![Top Find with Locus selected and chr11:66,560,624 (the position of R577X in ACTN3) entered. The Inspector on the right shows that node](../../images/guide/tour-find-locus.png)

The graph moves to the place and the node gets an orange ring. The Inspector on the right shows the node's length and sequence, the haplotypes that pass through it, and the number of reads on it per sample. The figure is at the position of R577X (rs1815739): this 1 bp node carries C, as the reference does, and 271 haplotypes pass through it. Haplotypes carrying T pass through another node.

To go to a gene, type its name in the Gene box of the Linear bar and press Enter (suggestions appear as you type). Linear and the graph move to the gene together. In databases whose graph carries gene annotations, the top Find also offers Gene.

Adding `trav=1&go=…` to the URL opens Linear at that place, and the graph moves with it (for example `go=ACTN3` or `go=chr8:6,900,000-12,700,000`).

## 5. Narrow the haplotypes

With all 464 haplotypes, Linear takes time to fetch and draw the rows, and the samples you want are hard to find. Narrowing to the haplotypes you care about makes the view lighter and lets the finer levels (Nodes, Bases) open over wider ranges. Narrowing is done from Haplotypes ▾ in the Linear bar.

![After loading examples/demo/haplotype-groups.tsv, with Only haplotypes in table on and group chosen in Group by. The rows drop to 14 (the haplotypes in the table) and are grouped by the group column](../../images/guide/tour-haplotypes-table.png)

Narrow to selected haplotypes:

1. Select haplotypes: in the Paths list, by clicking row names in Linear, or by right-clicking a branch (vertical line) of the UPGMA tree and choosing to select all haplotypes under it. Selected haplotypes appear as chips in the top bar.
2. Turn on 選んだ株だけ (selected haplotypes only) in Haplotypes ▾. Linear shows only the rows of the selected haplotypes, and the reads only of their samples. Turn it off to see all haplotypes again.

Narrow or group with a table:

1. Load… in Haplotypes ▾ reads an attribute table (TSV or CSV; the first column is a sample or haplotype name, the first line holds the column names). The file is read in your browser and is not sent to the server.
2. Only haplotypes in table shows only the haplotypes in the table.
3. Group by with a column of the table groups the rows by its values.

A table to try: [examples/demo/haplotype-groups.tsv](../../../examples/demo/haplotype-groups.tsv) (the samples with HiFi reads on the demo and the two references, with the columns `group` and `used_in_tour`; it contains no population labels). With a table of populations or phenotypes for your own samples, you can group and compare the rows in the same way.

Find haplotype (search by part of the name) and Collapse similar (merge haplotypes that are close in the tree into one row) also reduce the rows. See [Viewing Linear › Select and order rows](03-linear.md#select-and-order-rows).

## 6. Example A: the 8p23.1 inversion

8p23.1 carries a polymorphic inversion of about 4 Mb, formed by non-allelic homologous recombination (NAHR) between the flanking segmental duplications REPD and REPP. Haplotypes in the same orientation as GRCh38 and in the opposite orientation are both found in the population.

[Open in the demo](https://amipa-demo.japaneast.cloudapp.azure.com/?db=hprc-v2.0-mc-grch38.db&go=chr8:6,900,000-12,700,000&trav=1&haps=GRCh38%230,HG00235%232&rhap=HG00235%232&rax=ref) (GRCh38#0 and HG00235#2 selected, with the dot plot of HG00235#2 open. Linear opens in Consensus; press Per row in the bar to get the view below)

![8p23.1: the graph with two ribbons (top), Linear in Per row (bottom left), and the dot plot of HG00235#2 against GRCh38 (bottom right)](../../images/guide/tour-8p23-inversion.png)

Steps:

1. Press Linear in the top bar to open Linear, type `chr8:6,900,000-12,700,000` in the paste box of List ▾ and press Use (or use the "Open in the demo" link above).
2. In Paths, select GRCh38#0 and HG00235#2 (typing part of the name in Filter at the top helps).
3. Press Per row in the Linear bar.
4. Click a piece in the HG00235#2 row and press ドットプロットを見る (show dot plot) in the Inspector on the right. The dot plot opens to the right of Linear. Choose Reference (GRCh38#0) as the Y axis.

What you see:

- Graph: the red (GRCh38#0) and green (HG00235#2) ribbons run through the same large loop. Arrows on a ribbon appear only where it runs opposite to the reference. Arrows line the green ribbon along the loop, so HG00235#2 carries this segment in the orientation opposite to GRCh38.
- Linear at the Blocks level: the range is split into [blocks](glossary.md#block); the same color means the same place across haplotypes. A purple frame with left-pointing arrows (◁) marks a piece that runs opposite to the main orientation of its row (an inversion).
- Per row: each row is laid out in the order of its own contig, and the same places in neighboring rows are joined by [bands between rows](glossary.md#bands-between-rows). The bands cross between rows with and without the inversion. In the figure, Collapse similar in Haplotypes ▾ merges similar rows (`+n` after a row name is the number of merged rows).
- Dot plot: HG00235#2 on the horizontal axis, GRCh38 on the vertical axis. Blue is the same orientation, red the opposite. The red diagonal in the middle is the inversion.
- `//` on an axis marks a change to another fragment of the same contig; the sequence in between is not in the graph. The `//` marks at both ends of the inversion, and the stretch on the right side of the loop where the green ribbon is missing, are not deletions. When Minigraph-Cactus builds the graph, it removes from the contigs long stretches (roughly over 10 kb) that align nowhere (clipping). This tends to happen near breakpoints in segmental duplications.

More: [Viewing Linear › One row at a time (Per row)](03-linear.md#one-row-at-a-time-per-row), [A contig's dot plot](03-linear.md#a-contigs-dot-plot-pairwise-correspondence), [Viewing the graph › ribbons](02-graph.md#overlay-haplotype-routes-ribbons)

## 7. Example B: ACTN3 gene models and predicted loss of function

R577X in ACTN3 (p.Arg577Ter, rs1815739, C>T) creates a premature stop codon.

[Open in the demo](https://amipa-demo.japaneast.cloudapp.azure.com/?db=hprc-v2.0-mc-grch38.db&go=ACTN3&trav=1&haps=HG03369%231,HG03369%232) (the ACTN3 range with the two HG03369 haplotypes selected; to get the view below, do step 3 and press Per row in the bar)

![ACTN3 at the Anchors level. Gene models under each row; the top two rows are the two haplotypes of HG03369](../../images/guide/tour-actn3-anchors.png)

Steps:

1. Type `ACTN3` in the Gene box of the Linear bar and press Enter. The range becomes about 30 kb and opens at the Anchors level.
2. Type `HG03369` in the Filter of Paths and select HG03369#1 and HG03369#2.
3. Turn on 選んだ株を上に写す (copy selected haplotypes to the top) in Haplotypes ▾ of the Linear bar. The rows of the selected haplotypes are copied right below the header (they also stay in their own places).

What you see:

- Anchors level: the columns of [anchors](glossary.md#anchor) are cut to the width of the screen, and each column is colored by [allele](glossary.md#allele). The pale background of a row is the majority allele; short marks in orange and other colors are minority alleles.
- Under each row are the [gene models](glossary.md#gene-model) from that haplotype's own annotation (CAT). Tall boxes are CDS, lines are introns. The color is the type (green: protein-coding); chevrons along the line and the arrow tip show the direction. The 遺伝子群 (gene groups) strip in the header summarizes the genes in the range.
- A solid red frame marks a gene with predicted loss of function. The ACTN3 of HG03369#2 has a red frame and that of HG03369#1 does not: this sample carries the predicted loss-of-function ACTN3 on one haplotype only.
- Vertical marks inside a gene are positions of differences; red is stop gain, frameshift or start loss. Hovering shows the counts by kind and the positions.

More: [Genes and variants](04-genes-variants.md) ([What the frames mean](04-genes-variants.md#what-the-frames-mean))

## 8. Example C: single bases and reads at the Bases level

Fourteen codons before R577X there is a synonymous change, T563T (p.Thr563=, A>G). Here you look at both in the haplotype sequences and in the sequencing reads of HG03369.

[Open in the demo](https://amipa-demo.japaneast.cloudapp.azure.com/?db=hprc-v2.0-mc-grch38.db&go=chr11:66,560,560-66,560,680&trav=1&base=1&haps=HG03369%231,HG03369%232) (opens about 13 kb including R577X at the Nodes level; press Bases in the bar to make the bases readable)

![The Bases level. The top two rows are the two haplotypes of HG03369, then the rows of all haplotypes, and below them the reads of HG03369](../../images/guide/tour-actn3-bases.png)

Steps:

1. In the view of Example B, drag along the Linear scale (top) around R577X to narrow the range. When Linear goes down to the Nodes level, press Bases in the bar.
2. In the Bases bar, check that Diff only, Effects and Reads are on.
3. Select the two haplotypes of HG03369 as in Example B, and choose HG03369 in Samples under Tracks › Reads (turning on 選んだ株だけ in Haplotypes ▾ also limits the reads to the samples of the selected haplotypes). The reads of HG03369 appear under the rows.
4. A red `!` mark left of a row name marks a row with a predicted loss of function. Click the mark to move to the change that causes it.

What you see:

- Diff only: bases equal to the baseline (Ref: Majority, the most common base in each column) are shown as `·`, and only differing bases are colored.
- HG03369#1 carries G (T563T) and HG03369#2 carries T (R577X). Effects translates differences inside the CDS in the reading frame and draws the top edge of a stop-gain cell in red. HG03369#2 has a red `!` mark left of its name.
- Each read of HG03369 carries either G or T, and none carries both. The reads support that the two changes are on different haplotypes.

The range in which Bases can open depends on the number of haplotypes shown times the length of the range. With all 464 haplotypes the limit is about 54 kb, so the whole of ACTN3 (about 30 kb with the margins on both sides) opens as it is. To see the whole of a long gene such as BRCA1, narrow the haplotypes first ([5. Narrow the haplotypes](#5-narrow-the-haplotypes)) or collapse similar ones with Collapse similar in Haplotypes ▾; the range must also contain no more than 15,000 nodes. Hovering over a greyed-out level name shows the limit for the current number of haplotypes. Details: [Viewing Linear › Open Nodes or Bases over a wider range](03-linear.md#open-nodes-or-bases-over-a-wider-range).

More: [Genes and variants › See variants at the Bases level](04-genes-variants.md#see-variants-at-the-bases-level), [Viewing reads](05-reads.md)

## 9. Go through your own list of sites

If you have candidate structural variants found in your own samples, or a list of genes to check, you can load it and visit the sites one by one.

1. Open List ▾ in the Linear bar.
2. Load… reads a file; or write one item per line in the paste box and press Use. The file is read in your browser and is not sent to the server.
3. A list row appears under the Linear bar and the view moves to the first site. ▶ (key N) goes to the next and ◀ (P) to the previous. Later (L), Skip (S) and Done (D) mark the site and move on; the Note box holds a note. Marks and notes are kept in your browser per database, and Export in List ▾ saves them as JSON Lines.

Accepted formats: BED (0-based intervals), VCF (.gz allowed; with genotypes, groups of carrier haplotypes are also made), JSON Lines exported from this menu, and one item per line (gene names, reference coordinates such as `chr8:6,900,000-12,700,000`, and others). Lines starting with `#` are skipped.

Files to try:

- [examples/demo/sites.bed](../../../examples/demo/sites.bed): the sites of Examples A and C, and the 17q21.31 (MAPT) and CYP2D6 regions
- [examples/demo/genes.txt](../../../examples/demo/genes.txt): four gene names (ACTN3, MAPT, CYP2D6, APOBEC3B)

A list can also be given in the URL: `list=` with items separated by `;` ([example](https://amipa-demo.japaneast.cloudapp.azure.com/?db=hprc-v2.0-mc-grch38.db&trav=1&list=ACTN3;MAPT;CYP2D6;APOBEC3B)).

More: [Working through a list of sites](06-worklist.md)

## Where to go next

- Drawing options, ribbons, annotations, node details: [Viewing the graph](02-graph.md)
- Comparing order, orientation and duplications across haplotypes: [Viewing Linear](03-linear.md)
- Per-haplotype genes and predicted loss of function: [Genes and variants](04-genes-variants.md)
- Reads: [Viewing reads](05-reads.md)
- Going through a list of candidates: [Working through a list of sites](06-worklist.md)
- Exporting figures and data: [Exporting figures and data](07-export.md)
- Working faster: [Tips and shortcuts](tips.md)
- Words on the screen: [Glossary](glossary.md)
- Using your own graph: [Install](../setup/01-install.md), [Your first database](../setup/02-first-db.md)
