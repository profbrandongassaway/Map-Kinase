# CST diagram editor

From the Map-Kinase repository root, use a Python environment with the app requirements installed and run:

```powershell
python -B cst_diagram_editor/app.py
```

On Windows you can also double-click **Start CST Editor.cmd**. The editor opens in your browser on the local machine. Use `--port` to change the default port of 8765.

Choose a pathway and click a diagram node or select it from the searchable list. Edit the display label, human UniProt accessions or complex member assignments, exclusion status, note, and evidence URL. **Mark reviewed** records a node whose assignments are already correct. **Save** commits the selected node, while **Save all pathway edits** writes all staged nodes for the selected pathway to the local review file. Switching pathways retains drafts in the current browser session.

The default input is the repository’s `stored_pathways/cst` directory. Local reviews are stored separately in `cst_diagram_editor/reviews.json`. **Export human reviews** downloads the saved review records. To work with another diagram collection or review file, use `--cst-root` or `--reviews`.
