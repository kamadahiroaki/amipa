# Tips and shortcuts

[日本語](../../ja/guide/tips.md)

Things that make the viewer faster to use.

## Mouse and keys

Graph:

| Action | Effect |
|---|---|
| Drag | pan |
| Wheel | zoom |
| Double-click | zoom 2× at that point |
| Click a node | node details on the right |
| Click empty space | clear the selection and read highlight |

With Edit on: click to select, Shift+click to add or remove, drag on empty space to select a region, drag a node to move it, the yellow circle to rotate, Space+drag to pan, Esc to clear.

Linear:

| Action | Effect |
|---|---|
| Drag along the scale (top) | zoom to that range |
| Double-click a block in the top strip | go to that block |
| Double-click elsewhere | show everything |
| Click a piece | that contig's ribbon and route panel (click again to close) |
| Click an insertion box | window to save the sequence and look it up externally |
| Click a row name | select that haplotype (same as Paths in the graph) |
| Click a tree branch | select everything below it |
| Right-click a row name | pin the row at the top |
| Ctrl+C (⌘C) | copy the hover text |
| Ctrl+wheel at the Bases stage | zoom |
| Shift+wheel or drag the grid at the Bases stage | scroll sideways |
| Click a column header at the Bases stage | sort rows by the base in that column |
| Esc | clear read highlight, close windows |

List of sites: N next, P previous, L later, S skip, D done, E other end ([Working through a list of sites](06-worklist.md)).

## When the display is slow

- Lower settings (gear) › Graph › 表示予算 (display budget). Fewer nodes are drawn per screen.
- Graph › Node labels › Length (bp) is slow on deep zooms of large graphs. If Slow view appears in the top bar, press Off.
- A slow first view is mostly random disk reads. Opening the same place a second time is faster.
- With many Linear rows, reduce them with Collapse similar or Selected only in Haplotypes ▾.

## Use more of the screen

- The arrow button in the top bar auto-hides the bar (move the mouse to the top edge to show it).
- Drag the borders between graph and Linear, Paths and graph, and graph and the right panel.
- Settings (gear) › Labels changes text size, color and distance from nodes.

## Share

- The view position and settings are kept in the URL; send it as is to open the same place.
- Top Export › Share link makes a short URL; Copy standalone link embeds the state in the URL ([Exporting figures and data](07-export.md)).
- The Linear location can also be given with `go=` in the URL (for example `go=CYP2D6` or `go=chr22:42,120,000-42,140,000`). Add `trav=1` to open Linear.

## Servers that do not save edits

On public servers such as the demo, moving nodes is not saved to the database (the Edit row shows Read-only server). Moving nodes to check connections works as usual, and the moved state is included in share URLs.
