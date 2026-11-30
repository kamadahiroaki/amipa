# Viewing reads

[日本語](../../ja/guide/05-reads.md)

When the database includes reads, Linear shows them per sample below the haplotype rows. In the demo, hprc-v2.0-mc-grch38 and ecoli50 (MG1655) have reads.

## Show reads in Linear

With Tracks › Reads on, each sample gets a depth line (top) and its reads (below) under the haplotype rows. Blocks and Anchors show depth and bars; Bases shows bases.

![Reads at the Bases level, with rows merged by Collapse similar](../../images/guide/reads.png)

- Where there are too many reads (more than 4,000 reads or 40 packed lines), only depth is shown. Narrow the range to see reads.
- Reads appear only in the Consensus layout (not in Per row).
- With many haplotype rows the reads are far down. Reduce rows with 選んだ株だけ (selected only) or Collapse similar in Haplotypes ▾.

The bar at the Bases level offers more:

- Reads: show or hide reads.
- Layout: Auto, Expand (one read per line, with names), Pack (non-overlapping reads share a line), Summary (only depth and the fraction of bases differing from the baseline). Auto packs if that saves 30% of lines, and summarizes when even the packed layout exceeds 120 lines. In Auto, the chosen layout shows in the selector (for example Auto: Summary), and hovering it gives the read and line counts and the reason. Choose Expand or Pack to see reads one by one. The same guidance appears when you hover a summary row.
- Number box: reads per sample (default 40).
- Row names: in Pack, the first line of each sample (or sample and label) shows the name and the number of reads in the range, for example HG002 · 40 reads. Following lines carry no name; a shaded background in the label column marks the group. Summary rows show the name followed by depth; hover for the read count.

## Choose samples

Samples (All samples ▾) under Tracks › Reads chooses which samples to show. Selecting one or more shows only those. When there are 9 or more samples and all are shown, a single combined depth line and mixed, packed reads are shown.

## Group by label

In databases whose reads carry labels (such as origin), reads within a sample are grouped by label. In the figure above, HG002 reads are split into HP1 and HP2. Labels are attached when the database is built, from a table of read names ([Preparing your data](../setup/03-your-data.md#read-labels)).

## Find a read

Choose Read in the top Find, type the read name, and press Enter. The read's route lights up in the graph, its line is framed in Linear, and its details appear in the right panel. Esc clears it.

## Read amounts in the graph

- Graph › Edge width › Reads: edge width is the number of reads spanning the edge.
- Graph › Node labels › Read depth: when zoomed in, write the read count above nodes.

## Graphs without paths

In graphs without paths (no P or W lines) the usual Linear view is unavailable. Select a node in the graph and open Linear: it builds a local walk from the reads through that node and shows them at the Bases level. The older Alignment view (nodes laid out as columns with reads) is also available from Alignment in the top bar. In graphs with paths, the same older view opens from Graph ▾ › Alignment board (legacy).
