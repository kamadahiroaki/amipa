# Working through a list of sites

[日本語](../../ja/guide/06-worklist.md)

Load a list of structural-variant candidates or genes, visit each site in Linear, and mark it with a status and a note.

## Load a list

Open List ▾ in the Linear bar.

![The List menu](../../images/guide/menu-list.png)

- Load… loads a file. The file is processed inside the browser and not sent to the server.
- Or paste one item per line into the box and press Use.

Accepted formats:

| Format | Contents |
|---|---|
| BED | 0-based intervals |
| VCF (.gz allowed) | Positions. Reads `END`, `SVLEN` and BND (the other end). With genotypes, also builds the group of carrier haplotypes |
| JSON Lines | A list written by this menu's Export (with marks and notes) |
| One item per line | gene name (`BRCA2`), reference coordinates (`chr22:36,253,964-36,266,033`), haplotype coordinates (`CHM13#chr22:…`), nodes (`node:123,456`), positions on the shared axis (`x:1000-2000`) |

- Open: the level to open at each site (Auto, Nodes, Bases). Auto opens Nodes when the range has few nodes.
- Show: which items the list shows (To do, Later, Skipped, Done, All).

## Visit sites one by one

After loading, a list bar appears below the Linear bar and the first site opens.

![The list bar (site 1 of 3)](../../images/guide/worklist.png)

| Control | Key | Meaning |
|---|---|---|
| ▶ | N | next (status unchanged) |
| ◀ | P | previous |
| Later | L | mark for later and go next |
| Skip | S | mark skipped and go next |
| Done | D | mark done and go next |
| End 2 | E | go to the other end (BND in VCF and the like) |

- Keys work when no text box has focus.
- Write notes in the Note box.
- When a gene has copies in separate places, choose the place in the candidate selector.
- Marks and notes are kept in this browser, per database.

URL parameters `?go=chr22:1-2000` and `?list=CYP2D6;APOBEC3B` (separated by `;`) do the same.

## Export

Export in List ▾ saves the list with marks and notes as JSON Lines, which Load can load again. Unload removes the list (its marks and notes are also removed from this browser, so Export first if you want to keep them).
