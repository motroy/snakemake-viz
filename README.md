# snakemake-viz
Visualize any Snakemake workflow in the browser (Pyodide/WebAssembly, see `docs/`)
or from the command line (`snakemake_viz.py`).

## Web app styles

- **Interactive editor** (default) – an editable diagram:
  - drag rules to reposition them (snaps to a grid); pan by dragging the canvas, zoom with the wheel
  - select with click / Shift+click / Shift+drag box; click a lane title to select a whole group
  - drag from a rule's ○ handle onto another rule to add a connection (drop on empty canvas to create a new downstream rule)
  - double-click a rule to rename it, double-click empty canvas to add a rule
  - side panel to edit name, group, colour, inputs, outputs and shell; align/distribute multiple rules
  - delete, duplicate (Ctrl+D), undo/redo (Ctrl+Z / Ctrl+Shift+Z), auto-layout, LR/TB toggle, curved edges
  - export SVG, PNG, JSON (re-loadable), a Snakefile skeleton generated from the edited graph,
    or a self-contained HTML that keeps all edits
- **Static SVG** – the original nf-core-style diagram
- **Mermaid** – Excalidraw-styled Mermaid diagram
