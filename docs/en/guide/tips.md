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
| Click a node | inspect it in the Inspector on the right |
| Click an edge (a line, away from nodes) | inspect it in the Inspector on the right |
| Shift+click another node while inspecting a node | make a haplotype interval between the two (pick a haplotype) |
| Click empty space | stop inspecting and clear the read highlight (the selected haplotypes stay) |
| Esc | close an open menu; otherwise stop inspecting |

With Edit on: click to select, Shift+click to add or remove, drag on empty space to select a region, drag a node to move it, the yellow circle to rotate, Space+drag to pan, Esc to clear.

Linear:

| Action | Effect |
|---|---|
| Drag along the scale (top) | zoom to that range |
| Double-click a block in the top strip | go to that block |
| Double-click elsewhere | show everything |
| Click a piece | inspect that pass (a haplotype interval) in the Inspector and draw its path on the graph; the dot plot panel opens from ドットプロットを見る there |
| Click an insertion box | inspect that insertion as a haplotype interval (save the sequence, look it up externally) |
| Shift+drag over a haplotype's row (any level) | inspect that range as a haplotype interval |
| Click (or right-click) a row name | select or clear that haplotype (same as the selected haplotypes in the top bar) |
| Click a tree branch | collapse it (click the triangle to open) |
| Right-click a tree branch | menu (select or clear everything below it, and more) |
| Ctrl+C (⌘C) | copy the hover text |
| Ctrl+wheel at the Bases level | zoom |
| Shift+wheel or drag the grid at the Bases level | scroll sideways |
| Click a column header at the Bases level | sort rows by the base in that column |
| Click empty space below the rows | stop inspecting and clear the read highlight |
| Esc | close open menus and windows; otherwise stop inspecting and clear the read highlight |

List of sites: N next, P previous, L later, S skip, D done, E other end ([Working through a list of sites](06-worklist.md)).

## When the display is slow

- Lower settings (gear) › Graph › 表示予算 (display budget). Fewer nodes are drawn per screen.
- Graph › Node labels › Length (bp) is slow on deep zooms of large graphs. If Slow view appears in the top bar, press Off.
- A slow first view is mostly random disk reads. Opening the same place a second time is faster.
- With many Linear rows, reduce them with Collapse similar or 選んだ株だけ (selected only) in Haplotypes ▾.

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
