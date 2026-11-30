# Exporting figures and data

[日本語](../../ja/guide/07-export.md)

Make figures for papers, take data out for analysis, and hand your current view to someone else.

## Graph figure and subgraph (top Export ▾)

![The top Export menu](../../images/guide/menu-export-graph.png)

Current view:

| Item | Contents |
|---|---|
| Figure (SVG) | The graph figure, in layers (nodes, edges, ribbons, annotations and so on), 180 mm wide. Editable in Illustrator or Inkscape |
| Subgraph (GFA) | The individual nodes, edges and sequences in view |
| Node coordinates (BED) | Reference coordinates of the nodes in view |

Session:

| Item | Contents |
|---|---|
| Share link | Save the state on the server and get a short URL |
| Copy standalone link | Embed the state in the URL. Opens on another server too, if it has the same database |
| Save session (JSON) / Open session… | Save the state to a file, or load it |

The view position and settings are also kept in the URL.

## Linear figures and data (Linear Export ▾)

![The Linear Export menu](../../images/guide/menu-export-linear.png)

| Group | Item | Contents |
|---|---|---|
| Figure | SVG (vector, all rows) | Current level, range, layout and pins, including rows scrolled out of view |
| Figure | PNG (3×, all rows) | The same as the SVG at 3× resolution |
| Tree | Newick (.nwk) | The tree for the current range and level (all haplotypes, before collapsing). Opens in FigTree, iTOL, ape and others |
| Data | Row order + groups (TSV) | The current row order: haplotype, sample, group, pin, collapse, attribute-table columns |
| Data | Traversals (BED, contig coords) | [Traversals](glossary.md#traversal) in range, in each haplotype's contig coordinates (0-based), with the range on the shared axis, orientation and copy number |
| Data | Blocks × haplotypes (TSV) | Block × haplotype table: `+` forward, `-` reverse, `±` both, `.` absent, a number = times traversed |
| Data | External resources + citations (text) | External resources used in this view and how to cite them (below) |
| Data | Alignment (FASTA, bases stage) | At the Bases level, the visible alignment as FASTA |

The overview strip and hover highlights are not included in figures.

### Sequences at the Bases level

Export… in the Bases-level bar saves sequences as FASTA.

- Alignment (as shown): the alignment as displayed
- Alignment (own strand): each haplotype on its own strand
- Sequences (unaligned): sequences without gaps

The selector next to it chooses rows: All rows, Visible rows, Selected haplotypes.

The sequence section of the Inspector saves or copies the FASTA of a haplotype interval or a node (clicking an insertion box makes that insertion a haplotype interval).

## External resources and citations

External resources + citations saves a text listing the external resources used in the current view with name, version, how they were used, date, license, URL and citation. It covers two kinds:

- Resources used locally when the database was built (for example RepeatMasker, the Dfam library and minimap2 for insertion classes). Listed once the Insertions track has been shown.
- Services queried from this browser (Dfam, Ensembl VEP, NCBI BLAST, UCSC BLAT, and BLAST result files you loaded). Listed once used.

Linear's SVG figures carry the same text in a `desc` element. When you use a figure in a paper, check this text and add the citations. To cite AMIPA itself, see [Citation](../reference/citation.md).
