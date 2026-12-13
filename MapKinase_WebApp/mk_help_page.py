"""Static, dataset-independent Help page for the Map-Kinase application."""

from __future__ import annotations

from urllib.parse import quote

from shiny import ui

from MapKinase_WebApp.mk_example_citations import example_citation


def _edge_type_icon(kind: str) -> str:
    """Small drawing of a Map-Kinase interaction type, as shown in the viewer."""
    dashed = kind.startswith("dashed_")
    base = kind.removeprefix("dashed_")
    dash = ' stroke-dasharray="5,3"' if dashed else ""
    stroke = 'stroke="#222" stroke-width="1.5"'
    if base == "compound":
        body = (f'<line x1="2" y1="9" x2="20" y2="9" {stroke}/><polygon points="25,9 18,5.5 18,12.5" fill="#222"/>'
                f'<ellipse cx="33" cy="9" rx="7" ry="5" fill="#fff" {stroke}/>'
                f'<line x1="40" y1="9" x2="56" y2="9" {stroke}/><polygon points="62,9 55,5.5 55,12.5" fill="#222"/>')
    else:
        end = {"arrow": 54, "binding": 54, "circle": 52, "cleavage": 60, "inhibition": 58, "line": 60}[base]
        heads = {
            "arrow": '<polygon points="61,9 53,4.5 53,13.5" fill="#222"/>',
            "binding": '<polygon points="61,9 52,4.5 56,9 52,13.5" fill="#222"/>',
            "circle": f'<circle cx="56" cy="9" r="4" fill="#fff" {stroke}/>',
            "cleavage": f'<polyline points="53,9 53,2 61,16" fill="none" {stroke}/>',
            "inhibition": f'<line x1="58" y1="3" x2="58" y2="15" stroke="#222" stroke-width="2"/>',
            "line": "",
        }
        body = f'<line x1="3" y1="9" x2="{end}" y2="9" {stroke}{dash}/>' + heads[base]
    label = {"compound": "Two edges through the compound"}.get(base, base.replace("inhibition", "inhibitor").title())
    if dashed:
        label = "Dashed " + label
    return (f'<svg class="mk-help-edge-icon" width="64" height="18" viewBox="0 0 64 18" role="img" '
            f'aria-label="{label}"><title>{label}</title>{body}</svg>')


# IDs are stable so a topic can be linked directly. Body HTML is authored here,
# never derived from an uploaded table or browser input.
HELP_GROUPS = [
    (
        "start", "Start here", "A short route through the app and what to keep when you finish.", [
            ("what-mapkinase-does", "What Map-Kinase does", """
                <p>Map-Kinase displays protein, post-translational modification (PTM), and metabolite measurements on pathway diagrams. You can use each type of dataset individually or combine them. Use <strong>Web Pathways</strong> to explore KEGG, WikiPathways, and CST maps; <strong>Figure Creation</strong> to build a diagram from a blank canvas; or <strong>Kinase-Substrate</strong> to inspect annotated kinase relationships for measured phosphorylation sites.</p>
                <p>Pathway enrichment scores help rank KEGG, WikiPathways, and CST entries for follow-up. They do not establish pathway activation or statistical significance.</p>
            """),
            ("first-run", "Run Analysis with Example Dataset", """
                <p>To explore the results, open <strong>Web Pathways</strong>, select a pathway, and click <strong>Load Pathway</strong>.</p>
            """),
            ("example-data-information", "Example Data Information", "".join(
                str(example_citation(study)) for study in ("gassaway", "udeshi", "awasthi", "aldehoff")
            )),
            ("what-is-saved", "What is saved and what is not", """
                <p>Input settings JSON saves species, PTM type, column roles, and comparison alignment. It does <strong>not</strong> contain your data tables. Figure/layout exports capture the diagram, not a complete backup of uploaded data or pathway calculations.</p>
                <p>Viewer edits are retained during the current session and when moving between tabs. Download the figure or custom layout before closing or restarting Map-Kinase; keep the original input files separately.</p>
            """),
            ("data-resources", "Data use and bundled resources", """
                <p>Use the hosted Map-Kinase app for non-sensitive research data. Do not upload regulated, confidential, identifiable, clinical, FERPA, HIPAA, or export-controlled data. If your data falls into one of these categories, download the Map-Kinase offline version from the project’s GitHub repository and run it on a computer you control.</p>
                <p>Home reports missing sample files, the HMDB reference, or licensed PhosphoSitePlus resources. Missing PhosphoSitePlus files remove relevant regulatory-site and kinase-substrate annotations. Missing HMDB reference data limits metabolite matching. These warnings describe resource availability, not a result from your dataset.</p>
            """),
        ],
    ),
    (
        "input", "Input and validation", "Prepare tables, assign columns, align comparisons, and run analysis.", [
            ("accepted-tables", "Accepted files and required identifiers", """
                <p>Upload CSV, TSV, or tab-delimited TXT with headers on the first row. Excel workbooks are not accepted. A protein file needs a UniProt ID and gene symbol; a PTM file needs a UniProt ID and site-position column; a metabolite file needs an HMDB ID. Comparison measurements must be numeric when present.</p>
                <p>You can submit protein, PTM, or metabolite data on their own or together. Files can be added in any order, and columns do not have to appear in a fixed order.</p>
                <p>For a protein-only run, map a <strong>UniProt ID</strong>, a <strong>Gene Name</strong>, and at least one comparison. Matched proteins show their measured values on pathway nodes, and the Pathway Catalogue can rank pathways using Protein NES.</p>
                <p>For a PTM-only run, map a <strong>Gene Name</strong> column in each PTM file. PTMs with the same UniProt ID belong to the same protein, even when their gene names differ. Map-Kinase uses the first gene name alphabetically across all PTM files as the protein's display label, ignoring letter case. All protein boxes are white because protein abundance was not measured. Pathway nodes without matching PTMs use their pathway labels.</p>
                <p>For a metabolite-only run, map an <strong>HMDB ID</strong> column and at least one comparison. Matched compounds show the selected metabolite measurements. Protein nodes are white and use their pathway labels. A pathway needs compound IDs that map to your HMDB accessions to display your measurements, and some CST maps may require manual metabolite placement.</p>
            """),
            ("multiple-ptms", "Multiple PTM datasets", """
                <p>Add up to three PTM files. For each file, select the modification type that matches its measurements. This tells Map-Kinase which PhosphoSitePlus (PSP) annotations to use when identifying regulatory sites and, for phosphorylation data, kinase-substrate relationships. Choosing the right type ensures that PSP annotations are checked against the appropriate kind of PTM site.</p>
                <p>Choose <strong>Other</strong> for modifications that do not have a matching PSP annotation set. Other does not use PSP annotations, but the PTM measurements can still be displayed in pathways. For example, cysteine oxidation can be selected as Other so its sites remain visible without being treated as PSP-annotated regulatory sites.</p>
                <p>Display shapes include circle, diamond, and square. Each upload keeps its own identity, comparison coverage, PTM inventory, and NES column. The same protein site in two uploads remains two observations.</p>
            """),
            ("ptm-without-protein", "PTMs whose protein is not in the protein file", """
                <p>When you upload a protein file and PTM files together, a PTM is shown even if its protein has no protein value: either the protein is missing from the protein file, or every comparison for it is NA. The protein node then has a grey fill (no protein value), and its PTMs are drawn as usual. Pathway scores are not affected: they only use the measurements you uploaded.</p>
                <p><strong>Optional PTM Gene Name column.</strong> With a protein file, each PTM file can also map a <strong>Gene Name</strong> column. It does not have to match the protein file. It is used for one thing only: the label of a protein that is <em>missing from the protein file</em> but has PTMs. The same rules as PTM-only mode apply:</p>
                <ul>
                <li>PTMs belong to a protein by <strong>UniProt ID</strong> alone, even when their gene names disagree.</li>
                <li>When the gene names disagree, the label is the name that comes <strong>first alphabetically</strong> (ignoring letter case), across all PTM files.</li>
                <li>Blank or NA gene names are ignored. If no PTM file gives a gene name for that UniProt ID, or no PTM file maps a Gene Name column, the label is the <strong>UniProt ID</strong>.</li>
                <li>A protein that <em>is</em> in the protein file keeps the protein file's gene name, even when its values are NA.</li>
                <li>This label replaces the pathway's own name for the node, so the node always names the exact protein whose PTMs it shows. A pathway name can be broader (a protein family) or point to a different protein. For example, a CST node drawn as <em>Glut4</em> reads <em>P14672</em> when that protein is not in the protein file and no PTM file maps a gene name.</li>
                <li>The node's tooltip says <em>Not in the protein file: shown because it has PTMs</em>.</li>
                </ul>
                <p><strong>Example.</strong> The protein file lists P27361 (MAPK3) and Q13153 (PAK1, NA in every comparison). The PTM files contain:</p>
                <div class="mk-help-table-wrap"><table><thead><tr><th>PTM file</th><th>UniProt ID</th><th>Site</th><th>Gene Name column</th></tr></thead><tbody>
                <tr><td>Phospho</td><td>P27361</td><td>T202</td><td>ERK1</td></tr>
                <tr><td>Phospho</td><td>P28482</td><td>T185</td><td>MAPK1</td></tr>
                <tr><td>Phospho</td><td>P28482</td><td>Y187</td><td>erk2</td></tr>
                <tr><td>Acetyl</td><td>P28482</td><td>K30</td><td>(not mapped)</td></tr>
                <tr><td>Phospho</td><td>Q13153</td><td>S144</td><td>PAK1</td></tr>
                <tr><td>Phospho</td><td>O15530</td><td>S241</td><td>NA</td></tr>
                </tbody></table></div>
                <div class="mk-help-table-wrap"><table><thead><tr><th>Protein</th><th>In the protein file?</th><th>Node label</th><th>Fill</th><th>PTMs shown</th><th>Why</th></tr></thead><tbody>
                <tr><td>P27361</td><td>Yes, measured</td><td>MAPK3</td><td>Protein value</td><td>T202</td><td>Protein file name; the PTM's ERK1 is not used.</td></tr>
                <tr><td>Q13153</td><td>Yes, all NA</td><td>PAK1</td><td>Grey</td><td>S144</td><td>Protein file name; shown because it has a PTM.</td></tr>
                <tr><td>P28482</td><td>No</td><td>erk2</td><td>Grey</td><td>T185, Y187, K30</td><td>MAPK1 and erk2 disagree; erk2 comes first alphabetically.</td></tr>
                <tr><td>O15530</td><td>No</td><td>O15530</td><td>Grey</td><td>S241</td><td>No usable gene name, so the UniProt ID is the label.</td></tr>
                </tbody></table></div>
                <p>If none of the PTM files had a Gene Name column, P28482 would also be labelled with its UniProt ID.</p>
                <p><strong>Several proteins in one node.</strong> A node that matches several proteins shows one of them. Proteins with a protein value always come first (largest absolute change). Proteins without one come next, ranked by their top PTM (regulatory sites first, then the largest absolute PTM change, then the lowest site position). A protein with neither a protein value nor PTMs is never chosen.</p>
                <div class="mk-help-table-wrap"><table><thead><tr><th>Candidate in one node</th><th>Protein value</th><th>Top PTM</th><th>Result</th></tr></thead><tbody>
                <tr><td>P11111</td><td>+0.4</td><td>none</td><td><strong>Shown</strong>: it is the only candidate with a protein value.</td></tr>
                <tr><td>Q22222</td><td>none (not in the protein file)</td><td>regulatory S10, +2.5</td><td>Used only if P11111 were absent.</td></tr>
                <tr><td>R33333</td><td>NA</td><td>none</td><td>Never chosen.</td></tr>
                </tbody></table></div>
            """),
            ("ptm-sites", "PTM site notation and identity", """
                <p>Enter a site as a positive position, optionally with its amino-acid letter, such as <code>S125</code>. A row explicitly listing <code>S125;T127</code> creates one multi-site PTM shape. Separate <code>S125</code> and <code>T127</code> rows remain separate shapes.</p>
                <p>Letters stay in displayed labels; numeric positions are used to look up site annotations. Avoid site-level rows when localization is uncertain. Accessions and positions do not by themselves establish isoform-specific or unique peptide-event identity.</p>
            """),
            ("input-layout", "Choose a display layout", """
                <ul><li><strong>Basic:</strong> fold-change fill with a neutral outline.</li><li><strong>Two-Dimensions:</strong> one mapped value controls fill and a separate mapped value controls outline.</li><li><strong>Outline Significance:</strong> fold-change fill and a colored outline for significant observations.</li><li><strong>Static Significance:</strong> significant observations use endpoint colors; others remain neutral.</li></ul>
                <p>Multi-Comparison Mode shows available comparisons as segments within nodes and PTMs. The data and comparison mapping determine which segments exist. It works the same for example datasets and your own files. Choosing an example sets the mode saved with that example (Aldehoff starts on; the others start off), and you can change it afterwards in Global Settings. Switching the data source or clearing the input leaves it as it is. A change takes effect when a pathway is loaded or Run.</p>
            """),
            ("assign-columns", "Assign source columns", """
                <p>Map identifier columns first, then comparison values, optional outline values, significance values, and tooltip fields. Suggested matches are a starting point; review them before applying. Each source column has one role, and unused columns can be ignored.</p>
                <p>Older files may have <code>C:</code>, <code>O:</code>, and <code>T:</code> headers. Those prefixes are accepted, but the Input page still requires you to assign their roles; new files do not need the prefixes.</p>
            """),
            ("align-comparisons", "Align comparisons across files", """
                <p>Build the shared comparison list from protein and PTM measurements when available and align metabolite measurements to it. Metabolite columns define the comparisons in a metabolite-only run. Confirm the suggested matches and display names. Protein columns define the rows and are shown locked. If a dataset lacks a comparison, leave it on <strong>Not measured in this dataset</strong> (the default); Map-Kinase keeps it missing rather than treating it as zero. Every comparison column you assigned must be used in some row.</p>
                <p>Check contrast direction, time point, dose, and measurement scale yourself. Similar names do not prove equivalent measurements, and Map-Kinase does not invert or transform them automatically.</p>
            """),
            ("significance-inputs", "Node significance inputs", """
                <p>Significance layouts accept p/q values between 0 and 1 or a <code>+</code> flag, using one method across the loaded files. A p/q value at or below the selected threshold (0.05 by default) is significant; a blank value is unknown. With <code>+</code>, present means significant and blank means not significant. Optional fold-change cutoffs can further control display.</p>
                <p>These imported values style individual nodes and PTMs. They are <strong>not</strong> pathway-enrichment p-values, q-values, or FDR.</p>
            """),
            ("validate-run", "Validate mappings and run", """
                <p>To start over, click <strong>Clear All Input</strong> in the <strong>Data files</strong> card. This clears the current session's inputs and analysis state.</p>
                <p>Use <strong>Apply mappings and validate</strong> to review source-row and column errors. Fix invalid identifiers, nonnumeric selected measurements, duplicate role assignments, or missing alignment decisions, then validate again. File or mapping changes require renewed validation.</p>
                <p>Click <strong>Run analysis</strong> after validation. Analysis tabs can remain locked until a successful run. A species-reference warning means many uploaded UniProt IDs were not found in the chosen organism's local mapping; verify the species and IDs. It does not estimate proteome coverage.</p>
            """),
            ("input-profiles", "Input settings and sample files", """
                <p><strong>Download input settings</strong> saves the current mapping choices as JSON, without data rows or file paths. Restore that file after uploading the corresponding tables. Under <strong>Your files</strong>, you can download individual sample protein, PTM, and metabolite tables. <strong>Example datasets</strong> loads bundled tables together with their saved mappings.</p>
                <p>Switching between <strong>Example datasets</strong> and <strong>Your files</strong> resets the active input mapping. Keep your original tables alongside any exported settings profile.</p>
            """),
        ],
    ),
    (
        "pathways", "Web Pathways and scores", "Find a map, understand its NES, and read the plotted measurements.", [
            ("pathway-sources", "Pathway sources and missing entries", """
                <p>The catalogue contains KEGG, WikiPathways, and CST entries for the selected context. A pathway may be unavailable if its source file cannot be loaded. A blank score can indicate missing species mappings or insufficient measured overlap.</p>
            """),
            ("pathway-catalogue", "Use the Pathway Catalogue", """
                <p>Search by pathway name or ID with a regular expression, filter sources, sort a column, and move through pages of results. Click a row to select a pathway; then use the pathway Load/Run control to apply it to the viewer. The catalogue title shows the displayed comparison or Multi-Comparison mode. Use the catalogue CSV download to keep the displayed score metadata.</p>
                <p>When a row is selected, check its source and ID as well as its name; identical or similar names can come from different catalogues.</p>
            """),
            ("read-nes", "Read Protein and PTM NES", """
                <p><strong>Protein NES</strong> uses protein-abundance measurements. Every uploaded PTM dataset has its own <strong>NES</strong> column and independent scoring background. A signed NES is a normalized enrichment score; the table ranks by <em>absolute magnitude</em>. For example, <code>-4</code> ranks above <code>+0.4</code> by magnitude. The sign does not mean pathway inhibition or activation.</p>
                <p>Hover a score for its source comparison, measured gene/PTM coverage, and availability status. A blank cell means no available score, not zero enrichment. Scores from separate PTM uploads are not pooled.</p>
            """),
            ("scoring-method", "How the enrichment score is made", """
                <p>The current backend uses ssGSEA3.0 area-under-enrichment-curve scoring with weight 0.75 and 1,000 resampling iterations. A pathway needs at least ten distinct measured genes. Protein measurements use one representative value per gene (GC-max); PTM scoring preserves all measured PTM sites belonging to a gene (GCR). The app displays the original ssGSEA3.0 native NES.</p>
                <p>The Pathway Catalogue shows <strong>Protein NES</strong> when a protein dataset is included and an NES column for each PTM dataset. Metabolite-only runs provide a browsable catalogue with no NES columns. Hover over an empty score cell to see why the score is unavailable for that pathway or comparison.</p>
                <p>Normalization makes scores more useful for ranking pathways with different measured sizes. It is not a test of statistical significance.</p>
            """),
            ("multi-score", "Multi-Comparison scores", """
                <p>In Multi-Comparison Mode, each Protein/PTM column independently displays the individual comparison with the largest absolute NES for that pathway. Its sign and source comparison are retained. It is a summary of individual scores, not a pooled or combined analysis.</p>
                <p>The table can switch among completed comparison scores without rerunning enrichment. A loaded pathway keeps its applied comparison and colors until the next successful pathway Run.</p>
            """),
            ("score-limits", "What NES can and cannot tell you", """
                <p>Use NES for exploratory pathway ranking and follow-up. The current catalogue does <strong>not</strong> report pathway p-values, q-values, FDR control, activation/inhibition labels, or a combined protein/PTM statistic. Measured overlap, absent data, and resampling can affect availability and rank.</p>
                <p>A strong score does not prove that every member changed, that the pathway is active, or that the result is statistically significant.</p>
            """),
            ("read-map", "Read the loaded pathway", """
                <p>Node fill represents the mapped comparison value; outlines follow the selected layout. Check <strong>Show Protein Number Badges</strong> (under the Data Analysis Mode checkbox) to show badges on CST, KEGG, and WikiPathways nodes with multiple candidate proteins. Badges start hidden and appear immediately when switched on. The number is the candidate count (9+ means ten or more); the node displays one representative. If protein abundance is available, the viewer selects the candidate with the largest absolute finite protein change across the displayed comparisons, with accession order breaking ties; candidates without a protein value but with PTMs come after those, ranked by their top PTM (see <em>PTMs whose protein is not in the protein file</em>). In PTM-only mode, it uses the protein with the top-ranked PTM. The label, fill, outline, PTMs, and all comparison segments use that same protein. A missing value for the selected protein stays missing; another candidate does not fill it in.</p>
                <p>PTMs are initially prioritized by regulatory annotation, change magnitude, and site position. <strong>PTM Max Display</strong> limits visible sites; an asterisk in a protbox means more PTMs are available than are currently shown. PTM values do not replace missing protein values. Node significance styling is separate from pathway NES.</p>
            """),
            ("cst-maps", "CST maps", """
                <p>CST pathways use static source artwork with an editable overlay. Mapped protein measurements can color supported overlay nodes; added proteins and metabolites may need manual placement. Export the edited view to retain your work. If CST save is enabled in the deployment, its save action stores supported overlay edits.</p>
                <p>CST enrichment uses saved human UniProt assignments and the stored mouse or rat orthologs. The next CST append run will replace older ortholog records with UniProt IDs selected from DIOPT target genes. Pathways need at least 10 distinct measured genes for a score.</p>
            """),
        ],
    ),
]

HELP_GROUPS.extend([
    (
        "display-decisions", "How Map-Kinase chooses what to show",
        "Worked examples of matching, protein and PTM selection, comparisons, and PTM placement.", [
            ("pathway-edge-types", "How pathway files set interaction types", """
                <p>When a KEGG or WikiPathways pathway loads, each interaction's type comes from a keyword in the original pathway file. The tables list those keywords and the Map-Kinase interaction they become. Every type can be changed afterwards with the interactor-type button or the interaction's right-click menu.</p>
                <p><strong>KEGG</strong> (the <code>value</code> of each relation's <code>subtype</code> in the KGML file)</p>
                <div class="mk-help-table-wrap"><table><thead><tr><th>KEGG keyword</th><th>KEGG meaning</th><th>Edge type</th></tr></thead><tbody>
                <tr><td><code>--&gt;</code></td><td>activation, expression</td><td>[[edge:arrow]]</td></tr>
                <tr><td><code>--|</code></td><td>inhibition, repression</td><td>[[edge:inhibition]]</td></tr>
                <tr><td><code>..&gt;</code> (also <code>.&gt;</code>, <code>...&gt;</code>)</td><td>indirect effect</td><td>[[edge:dashed_arrow]]</td></tr>
                <tr><td><code>---</code></td><td>binding/association</td><td>[[edge:line]]</td></tr>
                <tr><td><code>-/-</code></td><td>missing interaction</td><td>[[edge:dashed_line]]</td></tr>
                <tr><td><code>-o</code></td><td>(rare)</td><td>[[edge:line]]</td></tr>
                <tr><td>Compound ID (for example <code>C00076</code>)</td><td>the relation passes through a compound: one edge into it and one out of it, each with the type set by the other subtype</td><td>[[edge:compound]]</td></tr>
                <tr><td><code>+p</code>, <code>-p</code>, <code>+g</code>, <code>+u</code>, <code>+m</code>, <code>-+-</code>, <code>...</code>, other values, or no subtype</td><td>phosphorylation and other modifications, dissociation, state change (another subtype on the same relation sets the type instead, if present)</td><td>[[edge:arrow]]</td></tr>
                </tbody></table></div>
                <p><strong>WikiPathways</strong> (the <code>ArrowHead</code> on the interaction's end point in the GPML file)</p>
                <div class="mk-help-table-wrap"><table><thead><tr><th>WikiPathways keyword</th><th>WikiPathways meaning</th><th>Edge type</th></tr></thead><tbody>
                <tr><td><code>Arrow</code></td><td>basic arrow</td><td>[[edge:arrow]]</td></tr>
                <tr><td><code>TBar</code>, <code>mim-inhibition</code></td><td>inhibition</td><td>[[edge:inhibition]]</td></tr>
                <tr><td><code>mim-catalysis</code></td><td>catalysis</td><td>[[edge:circle]]</td></tr>
                <tr><td><code>mim-binding</code></td><td>binding</td><td>[[edge:binding]]</td></tr>
                <tr><td><code>mim-cleavage</code></td><td>cleavage</td><td>[[edge:cleavage]]</td></tr>
                <tr><td><code>mim-conversion</code>, <code>mim-stimulation</code>, <code>mim-necessary-stimulation</code>, <code>mim-transcription-translation</code>, <code>mim-modification</code>, <code>mim-branching-left</code>/<code>-right</code>, <code>ReceptorRound</code>, <code>LigandRound</code>, other values, or no arrowhead</td><td>conversion, stimulation, transcription/translation, and other notations</td><td>[[edge:arrow]]</td></tr>
                </tbody></table></div>
                <p>In WikiPathways, an interaction drawn with a broken line (<code>LineStyle="Broken"</code>) becomes the dashed version of its type, for example [[edge:dashed_inhibition]]. An elbow-shaped interaction is split into a plain line segment and a segment carrying the arrowhead type.</p>
                <p><strong>Edge-type legend.</strong> The <strong>Pathway edge types</strong> sticker in the Legend menu lists every keyword used by the loaded pathway next to the edge drawn for it, for example "Indirect effect" beside [[edge:dashed_arrow]]. KEGG rows use the relation's subtype name. One exception: a relation that passes through a compound, which KEGG's file only calls <code>compound</code>, is listed as "Compound (Catalysis)". This wording is used only in the sticker. WikiPathways rows use the arrowhead name; <code>Arrow</code> and interactions without an arrowhead are listed as "Interaction". Each edge type gets one row, with all of its keywords stacked one per line and separated by commas. A keyword drawn with two edge types appears in both rows. Changing an interaction's type updates the list the next time the Legend menu opens. CST pathways have no keywords. Their solid arrows are listed as "Activation, Interaction" and dashed arrows as "Translocation"; other CST edges are named by edge type. Interactions you add yourself, and pathway interactions with no keyword, are listed the same way. Each row's text can be edited before you add the sticker; type commas between keywords to put them on separate lines. The sticker is offered whether Data Analysis Mode is on or off. With it on, the pathway's own image draws the interactions, and the sticker lists the keywords and edge types they would have in the editable view.</p>
            """),
            ("matching-before-display", "Match pathway nodes to uploaded data", """
                <p>A pathway node may name several proteins. Map-Kinase matches pathway identifiers to uploaded protein rows using its UniProt-based matching. PTMs are attached to the <em>selected protein accession</em>. If that representative changes, its available PTMs can change too.</p>
                <p>A matched node with no finite value in the active comparison is not the same as a measured zero. Missing measurements are kept missing. Figure Creation can request specific PTM sites when adding a protbox; that explicit request is different from automatic site selection on a pathway.</p>
            """),
            ("protein-representative", "Choose one protein for a multi-protein node", """
                <p>When a protein file is included, Map-Kinase chooses the protein row with the largest <strong>absolute finite fold change</strong> in the active single comparison. The sign does not affect this choice. If values tie, accession order breaks the tie. In Multi-Comparison Mode, it uses the largest absolute value across the displayed comparisons and keeps <strong>one representative protein</strong> for all of that node's segments.</p>
                <p><strong>Isoforms in CST pathways.</strong> How a CST node matches your data depends on how its mapping names each protein:</p>
                <ul>
                <li><strong>Plain accession (for example P12345):</strong> every isoform of that protein in your data matches the node: P12345, P12345-1, P12345-2, and so on. Each one is listed in the node's protein menu and can be chosen, and each counts toward the protein number badge when there is more than one.</li>
                <li><strong>Specific isoform (for example P12345-1):</strong> only that exact isoform in your data matches. Other isoforms such as P12345-2 are not used for that node.</li>
                </ul>
                <p>The automatic choice then follows the rule above: among all matching rows, including isoforms, the one with the largest absolute fold change is shown. KEGG and WikiPathways match proteins by the genes listed in the pathway file and are not affected by this rule.</p>
                <p>In <strong>PTM-only mode</strong>, the protein with the highest-ranked PTM becomes the representative. The viewer ranks regulatory sites first, then the largest absolute PTM fold change across available comparisons, then the lowest site position. It considers all matching PTMs across uploads, including sites beyond the display limit. The same PTM ranking is used with a protein file, for candidates that have PTMs but no protein value; measured candidates always come first.</p>
                <div class="mk-help-table-wrap"><table><thead><tr><th>Protein in one pathway node</th><th>Comparison A</th><th>Comparison B</th><th>Largest absolute value across A/B</th></tr></thead><tbody>
                <tr><td>P11111</td><td>+3.0</td><td>+0.2</td><td>3.0</td></tr>
                <tr><td>Q22222</td><td>+1.0</td><td>−4.0</td><td>4.0</td></tr>
                <tr><td>R33333</td><td>missing</td><td>missing</td><td>none</td></tr>
                </tbody></table></div>
                <div class="mk-help-table-wrap"><table><thead><tr><th>Mode used to load the pathway</th><th>Representative</th><th>What is colored</th></tr></thead><tbody>
                <tr><td>Single comparison A</td><td>P11111</td><td>P11111's +3.0 value</td></tr>
                <tr><td>Single comparison B</td><td>Q22222</td><td>Q22222's −4.0 value</td></tr>
                <tr><td>Multi-Comparison Mode</td><td>Q22222</td><td>Q22222's +1.0 and −4.0 values, in separate A/B segments</td></tr>
                </tbody></table></div>
                <p>These are illustrative values. The <strong>Show Protein Number Badges</strong> checkbox under the Data Analysis Mode checkbox instantly shows or hides candidate-count badges in CST, KEGG, and WikiPathways; badges start hidden (9+ means ten or more candidates). The displayed name, fill, outline, PTMs, and every comparison segment come from the same selected protein. Missing measurements remain missing for that protein. Changing a selector does not silently replace a node in an already loaded pathway; load or Run the pathway with the intended comparison or mode to apply the selection.</p>
            """),
            ("protein-number-badges", "Protein number badges", """
                <p>A blue number on a pathway protein node means that more than one protein could map to that node. The number gives the candidate count; <strong>9+</strong> means ten or more. Map-Kinase displays one selected protein, and its label, fill, outline, PTMs, and comparison segments all refer to that protein. Open the node's protein menu to see or choose another candidate.</p>
                <p><strong>What the number counts:</strong> the badge counts every protein the <em>pathway itself</em> assigns to that node, not only the proteins found in your uploaded dataset. For KEGG and WikiPathways, this is the number of genes listed for the node in the pathway file. For CST, it starts from the number of proteins in the node's CST mapping. If the mapping lists a protein without an isoform (for example P12345) and your data contains more than one isoform of it (for example P12345-1 and P12345-2), each of those isoforms counts as its own option. A single isoform in your data does not add to the count. See <em>Choose one protein for a multi-protein node</em> for how CST matches isoforms. As a result, a node can show a <strong>3</strong> even if only one of those proteins (or none) was measured in your data. When the node is colored, the color comes from a protein measured in your data.</p>
                <p><strong>The protein menu lists every candidate.</strong> Right-click the node and open <strong>Protein</strong> to see all the proteins the badge counts. Proteins measured in your data have a color swatch and can be chosen. Proteins the pathway assigns to the node but that are not in your data are shown in gray, marked <em>(not in your data)</em>, and cannot be chosen, because there are no values to display for them. For KEGG pathways these are shown by their KEGG gene ID (for example hsa:5594); for WikiPathways and CST they are shown by UniProt accession.</p>
                <p>Check or uncheck <strong>Show Protein Number Badges</strong>, directly under the Data Analysis Mode checkbox, to show or hide these badges. It works whether Data Analysis Mode is on or off. They start hidden, update without reloading the pathway, and appear above other pathway objects. The adjacent information bubble gives a quick explanation.</p>
                <figure class="mk-help-protein-badge-figure"><img src="/viewer-help-assets/info/protein_number_badge.png" alt="Example pathway node marked with a blue 2 badge and a protein menu listing MDH1 and MDH2." loading="eager"/><figcaption>The blue 2 badge marks two candidate proteins for this node.</figcaption></figure>
            """),
            ("ptm-selection", "Choose which PTMs appear", """
                <p>For the selected protein, Map-Kinase combines matching observations from the uploaded PTM datasets. It ranks regulatory sites first, then larger absolute measured changes, then site position and stable tie-breakers. The change used for PTM priority is the <strong>largest absolute value across the available comparisons</strong>, so a small value in the current comparison can still be displayed. The PTM Max Display setting caps how many automatically appear; it does not discard the other observations.</p>
                <div class="mk-help-table-wrap"><table><thead><tr><th>PTM on selected protein</th><th>Regulatory?</th><th>A</th><th>B</th><th>Priority</th><th>Shown if max = 2?</th></tr></thead><tbody>
                <tr><td>S10</td><td>Yes</td><td>+0.2</td><td>+0.1</td><td>1: regulatory</td><td>Yes</td></tr>
                <tr><td>S30</td><td>No</td><td>+1.0</td><td>−4.0</td><td>2: |change| = 4.0</td><td>Yes</td></tr>
                <tr><td>T20</td><td>No</td><td>+3.0</td><td>+0.2</td><td>3: |change| = 3.0</td><td>No</td></tr>
                </tbody></table></div>
                <p>Provided the representative protein stays the same, S10 and S30 appear in either single comparison and in Multi-Comparison Mode; their colors change with the displayed values. If the pathway node switches to another representative protein, its PTM inventory is ranked instead. Separate uploads keep separate observation identities and shapes. An asterisk on a protbox indicates additional PTMs beyond the visible set.</p>
            """),
            ("multi-comparison-display", "What Multi-Comparison Mode changes", """
                <p>Multi-Comparison Mode divides protein and PTM shapes into segments for the aligned comparison names. With a protein file, the representative is chosen once across the displayed comparisons and each segment shows that protein's value. In PTM-only mode, both the representative and its visible PTMs use the PTM ranking across available comparisons. A PTM upload that lacks one comparison stays missing for that comparison; Map-Kinase does not turn it into zero.</p>
                <p><strong>PTM labels and icons outside.</strong> By default, a PTM with three or more comparisons shows its site label and icon inside the PTM: the label on the left and the icon on the right, centred together in the PTM at any PTM size. Turn on <strong>Multi-Comparison: PTM labels and icons outside</strong> in Global Settings (under Multi-Comparison Mode) to draw every PTM's site label outside the PTM instead, with its icon just to the right of the label, in Web Pathways (KEGG, WikiPathways and CST), Kinase-Substrate and Figure Creation. The label and icon move together: drag the label and the icon follows.</p>
                <p>With this option on, Map-Kinase places each PTM where its label and icon cover no more than 10% of other objects (protein boxes and nodes, metabolites, text, and other PTMs) and never touch another PTM's label. It tries the PTM's usual position first, then other sides of the same position, then the next free positions. If nowhere is clear, the PTM goes to the least crowded spot. Pathway arrows and text in a pathway's background picture are not checked. PTMs you moved yourself stay where you put them. The option applies when a pathway is loaded or Run.</p>
                <p>Segments describe measurements, not separate proteins or separate PTM-site selections. Protein and PTM pathway NES columns are independent of how many PTM shapes are visible in the viewer.</p>
            """),
            ("ptm-placement-rules", "Where automatically placed PTMs go", """
                <p>PTMs use named positions around their protbox: north (N), south (S), west (W), and east (E). The figure shows their approximate geometry; <strong>S1 is lower left</strong> and <strong>S3 is lower right</strong>. Map-Kinase assigns available slots to the displayed PTMs, taking occupied positions, nearby objects, and pathway-specific layout rules into account. Multi-Comparison Mode avoids the middle N2 and S2 slots. Kinase-Substrate uses a different position preference.</p>
                <p><strong>Protein number badges and placement:</strong> if <strong>Show Protein Number Badges</strong> is checked when a pathway loads, PTMs are placed so they do not cover the badge on nodes that have one. On KEGG and WikiPathways protboxes the badge sits on the top-left corner, so W1 is left empty for automatic PTMs; on CST nodes, automatic PTMs avoid the spot where the badge is drawn. If no other place is free, the PTM goes where it normally would rather than being hidden. This applies only while the pathway loads. Turning the badges on or off afterwards does not move PTMs that are already placed, and PTMs you add or move later can use any position. Nodes without a badge are not affected.</p>
                <figure class="mk-help-placement-figure"><svg viewBox="0 0 480 270" role="img" aria-label="Protbox with N1 N2 N3 above, S1 S2 S3 below, W1 W2 left, and E1 E2 right. N2 and S2 are avoided in Multi-Comparison Mode.">
                  <rect x="150" y="100" width="180" height="70" rx="7" fill="#eaf4fc" stroke="#1e4e70" stroke-width="2"/>
                  <text x="240" y="141" text-anchor="middle" font-size="18" fill="#163b56">Protein</text>
                  <g fill="#d6eff0" stroke="#0f766e" stroke-width="2"><circle cx="185" cy="74" r="12"/><circle cx="295" cy="74" r="12"/><circle cx="185" cy="196" r="12"/><circle cx="295" cy="196" r="12"/><circle cx="121" cy="120" r="12"/><circle cx="121" cy="151" r="12"/><circle cx="359" cy="120" r="12"/><circle cx="359" cy="151" r="12"/></g>
                  <g fill="#f8fafc" stroke="#94a3b8" stroke-width="2" stroke-dasharray="4 3"><circle cx="240" cy="74" r="12"/><circle cx="240" cy="196" r="12"/></g>
                  <g fill="#163b56" font-size="13" text-anchor="middle"><text x="185" y="51">N1</text><text x="240" y="51">N2</text><text x="295" y="51">N3</text><text x="185" y="226">S1</text><text x="240" y="226">S2</text><text x="295" y="226">S3</text><text x="86" y="124">W1</text><text x="86" y="155">W2</text><text x="394" y="124">E1</text><text x="394" y="155">E2</text></g>
                </svg><figcaption>Illustrative slot map. Dashed center positions are avoided in Multi-Comparison Mode; actual spacing and occupied positions vary by pathway.</figcaption></figure>
                <p>Automatic placement is a starting point. You can move a PTM shape, its label, and its symbol separately. A pinned manual placement is preserved when the viewer is redrawn. Site label distance and connection-handle spacing can be changed in More.</p>
            """),
            ("display-versus-analysis", "Display choices versus analysis", """
                <p>Hiding a node, limiting PTM Max Display, or moving a label changes the figure, not the uploaded table. PTM enrichment uses measured sites from the dataset rather than only the sites currently drawn. A pathway's NES is an exploratory ranking score; it is not a pathway p-value, q-value, or activation call.</p>
                <p>Other useful display decisions are covered in <a href="#help-read-map">Read the loaded pathway</a> and <a href="#help-global-settings">Global Settings</a>: missing measurements, multi-comparison segments, outlines, and matching mode all affect what you see.</p>
            """),
        ],
    ),
    (
        "build", "Figure Creation and Kinase–Substrate", "Build your own diagram or inspect known phosphorylation relationships.", [
            ("blank-figure", "Build from a blank canvas", """
                <p>Figure Creation starts with a blank canvas. Enter one or more UniProt IDs under <strong>Add Protboxes</strong>. Separate entries with commas or new lines. To request specific sites, append an underscore: <code>P35579_1369;1370</code>. Alternative accessions can be separated by semicolons, for example <code>A0A0R4J2E8;P43243_132</code>.</p>
                <p>Choose grid or concentric placement, spacing, ring radius, and optional center arrows before adding boxes. A site suffix draws matching PTMs from every applicable upload; without it, normal automatic PTM limits apply. <strong>Clear Canvas</strong> starts the figure again.</p>
            """),
            ("custom-layouts", "Import and export a custom layout", """
                <p><strong>Import Custom Pathway</strong> opens a compatible custom pathway file for editing. <strong>Export as Custom Pathway</strong>, in the Download Diagram window, saves a layout JSON. A layout carries diagram objects and placements; it does not contain all uploaded measurements or reproduce a whole analysis session by itself.</p>
                <p>Check the downloaded file and keep the source data before closing the session.</p>
            """),
            ("ks-evidence", "Kinase–Substrate data and evidence", """
                <p>This view uses uploaded phosphorylation PTM data and the PhosphoSitePlus kinase-substrate resource. <strong>Substrates (&amp; Upstream Kinases)</strong> starts from a measured site and shows annotated kinases. <strong>Kinases (&amp; Downstream Substrates)</strong> starts from a kinase and shows its annotated substrate sites.</p>
                <p>Select <strong>in vivo</strong> and/or <strong>in vitro</strong> evidence types. These describe the annotation source; an edge is not proof that the interaction occurred in your sample.</p>
            """),
            ("ks-filters-layout", "Filter and arrange kinase relationships", """
                <p>The table can filter by regex, known regulatory sites, and fold-change comparison/value. <strong>Refresh</strong> reapplies filters. A settings option limits the table and viewer to kinases represented in your data. Click a row to draw its relationship graph.</p>
                <p>Choose a two-column or concentric protbox layout. Two-column settings control the single-node side, multi-node columns, and gaps. Concentric settings control ring spacing/radius and optional arrows. The comparison selector controls displayed fold-change colors.</p>
            """),
        ],
    ),
    (
        "viewer", "Viewer tools", "Find a toolbar button, see what it does, and compare the before-and-after examples.", [
            ("viewer-navigation", "Navigate and select", """
                <p>Use the viewer controls to zoom, pan, reset the view, or enter Full Screen. A protbox containing alternative proteins can display a selected representative; hover its tooltip to identify it. <code>Ctrl+Alt+T</code> pins an open tooltip for a figure download.</p>
            """),
            ("viewer-objects", "Objects, shapes, and symbols", """
                <p><strong>Protboxes</strong> represent proteins. PTM circles, diamonds, or squares represent dataset-specific modification observations; nearby text is the site label, and an internal mark can show a regulatory symbol. Metabolite nodes, arrows, inhibitors, circle, binding, and cleavage interactions, lines, free shapes, text boxes, groups, and legends are other editable objects.</p>
                <p>Color comes from mapped measurements or an explicit appearance override. The PTM shape is chosen for its input dataset; the shape alone is not a significance mark.</p>
            """),
            ("viewer-edit", "Edit and arrange objects", """
                <p>Use Add Objects to create elements, then drag or resize them in the viewer. A PTM shape, its site label, and its symbol can be positioned separately; the context menu exposes object-specific actions. Select several objects to group or connect them. Switching tabs keeps the current editor state, but export your work before ending the session.</p>
            """),
            ("viewer-edges", "Draw and edit interactions", """
                <p>Interactions can be placed manually or created between selected protboxes. Shortest auto-connect chooses a shorter side-to-side path. Attachment handles and snapping keep endpoints aligned as connected nodes move. Arrow direction is a diagram property, not an inferred direction of pathway activity.</p>
            """),
            ("viewer-snapping", "Snapping and PTM placement", """
                <p>Each snapping button has its own off and on icon; the cards below show what changes in the diagram. PTMs use positions around a protbox (north, south, east, west). A manually moved shape or label keeps its placement; move labels independently when sites crowd a protein box.</p>
                <p>Arrow handle distance sets where connection guides sit relative to a protbox. More offers side-specific distances, including different spacing when a PTM occupies that side.</p>
            """),
            ("viewer-visibility", "Visibility versus deletion", """
                <p><strong>Hide Objects</strong> controls background art, protboxes, PTM shapes, site labels, PTM symbols, interactions, compounds and their labels, groups, and tooltips. Hiding changes what is shown; it does not remove the underlying object or its measurements. Delete removes a selected editable object from the current diagram.</p>
            """),
            ("global-settings", "Display and pathway settings", """
                <p><strong>Multi-Comparison Mode</strong> switches between one comparison and segmented display. Web Pathways uses UniProt-based protein matching, and automatic PTM placement uses each pathway's original protbox size.</p>
                <p>Global Settings also controls PTM Max Display, PhosphoSitePlus tooltips, group visibility, and the significant-outline color. Use the viewer's <strong>More</strong> popup for protein label size and protein/PTM outline widths. These settings change how a view is drawn, not its measured values or NES.</p>
            """),
            ("viewer-appearance", "More: appearance controls", """
                <p>Appearance controls include size, opacity, outlines, fonts, label/icon sizes, site label distance, and edge width, color, and line trim. Fixed-color options replace data-driven or default colors where enabled. These controls change presentation, not measurements or pathway NES. Protein handle distances can differ by side and by whether a PTM occupies that side.</p>
                <p>Labels and PTM icons can have a stroke drawn behind them so they stay readable over lines and colored nodes. Set a stroke size above 0 to turn it on, then choose its opacity and color: <strong>Label stroke</strong> on the Protein and Metabolite tabs, and <strong>Site label stroke</strong> and <strong>Icon stroke</strong> (the arrow, cross, or plus drawn on a PTM) on the PTM tab. All strokes are off by default and appear in downloads.</p>
            """),
            ("viewer-legends", "Legends, gradients, and comparison segments", """
                <p>Global Settings defines node-gradient color stops and, optionally, a separate outline gradient. Apply each gradient to save it. Negative, zero, and positive values map across these stops; significance outlines follow the selected Input layout instead. In Multi-Comparison Mode, colored segments represent different named comparisons.</p>
                <p><strong>Label colors</strong>, under the node gradient, change a label's color when its fold change passes a threshold, so labels stay readable on dark fills. Drag a tag along the scale or type its value. A threshold below 0 applies at that value and below; above 0, at that value and above. When several match, the most extreme one wins. They apply to protein labels (including Kinase-Substrate pathways) and to WikiPathways metabolite labels inside their node. In Static Significance, only significant nodes change. Turning on <strong>Fixed color</strong> for a label in a pathway's More options overrides them for that node type. Click <strong>Apply label colors</strong> to save them.</p>
                <p><strong>Label colors in Multi-Comparison Mode.</strong> A label follows the thresholds only when its node is drawn in one color. This depends on your data, not on the node type:</p>
                <ul><li>If a dataset has <strong>several comparisons</strong>, its nodes are split into one slice per comparison, so their labels keep their usual color. That type's checkbox under <strong>Applies to</strong> is locked while the mode is on (hover over it to see why), and your choice comes back when the mode is turned off.</li><li>If a dataset has <strong>one comparison</strong>, its nodes are still drawn in one color, so their labels keep following the thresholds.</li><li>For example, with a protein dataset that has several comparisons and a metabolite dataset that has one, protein labels keep their usual color and <strong>Protein labels</strong> is locked, while metabolite labels still change. If the protein data had one comparison and the metabolite data several, it would be the other way around. When both have several comparisons, both are locked.</li></ul>
                <p>Click the Legend button in Add Objects to open the sticker gallery. Choose a gradient or another available legend, edit its text beneath the preview, then click <strong>Add to pathway</strong>. The gallery shows stickers relevant to the loaded pathway and input datasets; gradient colors and values follow the current settings. For a gradient, choose Node fill or Outline when a separate outline gradient is configured. Text 1 and Text 2 start blank; Text 3 starts as <code>log2(fold-change)</code>. All three can be edited.</p>
                <p>PTM, significance, and multi-comparison stickers start with labels from the current analysis, which you can change. Drag a placed legend to position it, or drag a corner handle to resize it proportionally. Right-click a legend for <strong>Size</strong> and <strong>Delete</strong>; Size lets you enter a percentage of its original size and apply it with <strong>Change Size</strong>.</p>
                <p><strong>Legend card.</strong> The blue <strong>Add Legend</strong> button, on the same row as Show Protein Number Badges, adds one card holding every sticker the Legend gallery offers for the open pathway. The gradient appears once, in its horizontal version. The stickers are read top to bottom in columns and share one size, so their text matches. Stickers cannot be resized one at a time. Drag the small bar on any side of the card to reshape it: making it narrower moves stickers into fewer, taller columns, and making it shorter spreads them across more columns. The card always shrinks to fit its stickers, with no extra white space. Drag a round corner handle to scale the whole card, stickers included, without changing its layout. Reshaping afterwards keeps that scale. Right-click the card for <strong>Show Settings</strong> and <strong>Delete</strong>. Show Settings opens the Legend popup with only the card's stickers. Choose one, edit its text, or for the gradient choose Node fill or Outline, then click <strong>Apply to card</strong>. Only the values you change are stored. Everything else keeps following the pathway and your settings, and the card keeps its columns and size.</p>
            """),
            ("viewer-shortcuts", "Shortcut reference", """
                <div class="mk-help-table-wrap"><table><thead><tr><th>Shortcut</th><th>Action</th></tr></thead><tbody>
                <tr><td><code>Ctrl+A</code></td><td>Auto-connect selected protboxes</td></tr>
                <tr><td><code>Ctrl+Shift+A</code></td><td>Shortest auto-connect</td></tr>
                <tr><td><code>Ctrl+S</code></td><td>Cycle selected interactor type</td></tr>
                <tr><td><code>Ctrl+D</code></td><td>Toggle solid/dashed interaction</td></tr>
                <tr><td><code>Ctrl+F</code></td><td>Flip selected interaction direction; in Kinase-Substrate it also opens the filter search, so use the visible controls if both actions could apply</td></tr>
                <tr><td><code>Ctrl+Z</code> / <code>Ctrl+Y</code></td><td>Undo / redo</td></tr>
                <tr><td><code>Ctrl+Alt+T</code></td><td>Pin or clear tooltips</td></tr>
                <tr><td><code>Delete</code> / <code>Backspace</code></td><td>Delete selected object</td></tr>
                <tr><td><code>Escape</code></td><td>Clear selection or leave group editing</td></tr>
                </tbody></table></div>
                <p>Shortcuts depend on the active viewer and selection. Browser or operating-system shortcuts may take precedence.</p>
            """),
        ],
    ),
    (
        "reference", "Outputs and reference", "Choose a useful export, troubleshoot a missing result, and look up terms.", [
            ("downloads", "Downloads and what they contain", """
                <p><strong>Download Help as Word</strong>, at the top of this Help page, saves this whole guide as a Word document (.docx) with its screenshots, tables and a linked contents list. It is made from the Help page at the moment you click, so it always matches what you see here. Pictures saved as SVG need Word 2016 or later.</p>
                <p><strong>Download Diagram</strong> (in each bookmark's settings card, and beside Exit Full Screen in full screen) opens a full-screen export window. The left card shows the citations and permissions for the pathway source and Map-Kinase, with a <strong>Copy citations</strong> button. The right side shows the whole diagram with the export area outlined in blue and the original diagram page dashed.</p>
                <p>By default the export area is the diagram page, grown to include anything placed outside it plus 20 units of padding. Drag the small rectangles on the sides to move one edge, drag the round corners to move two, or drag inside the area to move it. Edges snap to the page and to the objects; hold <strong>Shift</strong> to keep the shape and <strong>Alt</strong> to turn off snapping. You can also type a width and height, choose a preset (<strong>Diagram + objects</strong>, <strong>Diagram page only</strong>, <strong>Objects only</strong>, <strong>Current view</strong>), lock an aspect ratio such as 16:9 or A4, and change the padding. The area is remembered for the pathway until a different pathway is loaded.</p>
                <p><strong>Show version &amp; settings code</strong>, in the bar above the preview (on by default), adds small grey text to the lower-left corner of the export area: the Map-Kinase version and the settings code of the appearance currently applied to the pathway. Paste that code into <strong>More &gt; Settings code</strong> to reuse the same look later. The text moves with the export area in the preview, long codes wrap onto a second line, and the presets leave a thin strip at the bottom for it so it does not cover the diagram. Untick the box to leave it out of the preview and the downloads.</p>
                <div class="mk-help-stamp-figures">
                <figure class="mk-help-stamp-figure mk-help-stamp-checkbox"><a href="/viewer-help-assets/download_diagram_screenshots/download_diagram_stamp_checkbox.png" target="_blank" rel="noopener" aria-label="Open full-size screenshot: The Show version &amp; settings code checkbox in the bar above the preview."><img src="/viewer-help-assets/download_diagram_screenshots/download_diagram_stamp_checkbox.png" alt="Download Diagram preview bar with zoom buttons and a ticked Show version &amp; settings code checkbox." loading="lazy" decoding="async"/></a><figcaption>The Show version &amp; settings code checkbox in the bar above the preview.</figcaption></figure>
                <figure class="mk-help-stamp-figure "><a href="/viewer-help-assets/download_diagram_screenshots/download_diagram_stamp_preview.png" target="_blank" rel="noopener" aria-label="Open full-size screenshot: In the preview the text sits inside the blue export area and moves with it."><img src="/viewer-help-assets/download_diagram_screenshots/download_diagram_stamp_preview.png" alt="Zoomed preview of the export area's lower-left corner: grey text reading Map-Kinase v1.1.0, Settings, and a code starting MK3, in a strip below the KEGG credit line." loading="lazy" decoding="async"/></a><figcaption>In the preview the text sits inside the blue export area and moves with it.</figcaption></figure>
                <figure class="mk-help-stamp-figure "><a href="/viewer-help-assets/download_diagram_screenshots/download_diagram_stamp_export.png" target="_blank" rel="noopener" aria-label="Open full-size screenshot: The same text in a downloaded PNG."><img src="/viewer-help-assets/download_diagram_screenshots/download_diagram_stamp_export.png" alt="Lower-left corner of a downloaded PNG with the grey version and settings code text below the diagram border." loading="lazy" decoding="async"/></a><figcaption>The same text in a downloaded PNG.</figcaption></figure>
                </div>
                <p>Formats are <strong>SVG</strong> (editable vector), <strong>SVG Print</strong> (text turned into outlines for printing and journals), <strong>PDF</strong>, <strong>PNG</strong>, and <strong>JPEG</strong>. Under Output you can set the file name, the resolution for PNG, JPEG and PDF (the final pixel size is shown, and very large images are lowered to stay under the size limit), a transparent PNG background, and whether pinned tooltips are included. Selection handles and other editing marks are never exported. Check the downloaded result at its intended size. In Web Pathways and Figure Creation, <strong>Export as Custom Pathway</strong> sits under the format buttons; it saves the whole diagram as an editable layout file that Import Custom Pathway in Figure Creation can open.</p>
                <p>The Web Pathways table can download a CSV with signed NES, source comparisons, coverage, and status. Input settings JSON preserves mappings, while custom pathway JSON preserves an editable diagram. Exact download controls vary by viewer; none replaces the original uploaded tables.</p>
            """),
            ("troubleshooting", "Common Problems", """
                <div class="mk-help-table-wrap"><table><thead><tr><th>Symptom</th><th>Likely cause and next step</th></tr></thead><tbody>
                <tr><td>Run disabled or tabs locked</td><td>Finish column mapping, comparison alignment, and validation; then Run analysis.</td></tr>
                <tr><td>Protein/PTM missing on a map</td><td>Check UniProt ID, site notation, species, selected comparison, and PTM display limit.</td></tr>
                <tr><td>Blank NES cell</td><td>Check the score tooltip for mapping and measurement coverage.</td></tr>
                <tr><td>No kinase annotation</td><td>Check phosphorylation type, evidence filter, species, and PhosphoSitePlus resource warning.</td></tr>
                <tr><td>Metabolite not matched</td><td>Check HMDB ID, comparison alignment, and the Home HMDB resource warning.</td></tr>
                <tr><td>Object seems missing</td><td>Check Hide Objects, viewport/zoom, and whether the object was deleted.</td></tr>
                <tr><td>PTM label overlaps</td><td>Move/pin its label independently, adjust site label distance, or reduce visible PTMs.</td></tr>
                <tr><td>Work missing after restart</td><td>Session data are not a durable project file; reopen saved exports and reupload original data.</td></tr>
                </tbody></table></div>
                <p>Map-Kinase works in current Chrome, Edge, and Firefox. When reporting a rendering problem, include the browser, app version, dataset type, pathway/row ID, and steps that reproduce it. Do not send sensitive data.</p>
            """),
        ],
    ),
])


def _insert_edge_icons(groups):
    import re
    token = re.compile(r"\[\[edge:([a-z_]+)\]\]")
    for group in groups:
        group[3][:] = [(tid, title, token.sub(lambda m: _edge_type_icon(m.group(1)), body))
                       for tid, title, body in group[3]]


_insert_edge_icons(HELP_GROUPS)


VIEWER_SUBSECTIONS = (
    ("viewer-settings-bar", "Viewer Settings Bar", (
        "viewer-navigation", "viewer-objects", "viewer-edit", "viewer-edges",
        "viewer-snapping", "viewer-appearance", "viewer-legends",
    )),
    ("viewer-hide-objects", "Hide Objects", ("viewer-visibility",)),
    ("viewer-global-settings", "Global Settings", ("global-settings",)),
    ("viewer-keyboard-shortcuts", "Keyboard Shortcuts", ("viewer-shortcuts",)),
)


# The images are bundled with the viewer and served from /viewer-help-images.
# Keep each crop next to the action it illustrates so the guide remains useful
# even when an individual toolbar icon is hard to recognize.
HELP_SCREENSHOTS = {
    "viewer-navigation": [
        ("viewer_bar_editcontrols_dragmodebutton.png", "Drag Mode: the hand button."),
        ("viewer_bar_editcontrols_selectionmodebutton.png", "Selection Mode: the boxed pointer button."),
        ("viewer_bar_editcontrols_selectionmode_example_dragboxoverboxes.png", "Drag a selection rectangle across the protboxes."),
        ("viewer_bar_editcontrols_selectionmode_example_boxesselected.png", "The protboxes selected by the rectangle."),
    ],
    "viewer-edit": [
        ("viewer_bar_addobjects.png", "Add Objects toolbar: search, interactions, shapes, text, and legends."),
        ("viewer_bar_addobjects_addobjectmenu.png", "The shape menu offers square, rounded, circle, and bracket objects."),
        ("viewer_bar_addobjects_addingtextbox.png", "A text box with resize handles while editing."),
        ("viewer_bar_editcontrols.png", "Edit Controls toolbar: Undo, Redo, Delete, Drag Mode, and Selection Mode."),
        ("viewer_bar_editcontrols_undobutton.png", "Undo button."),
        ("viewer_bar_editcontrols_redobutton.png", "Redo button."),
        ("viewer_bar_editcontrols_deleteobjectbutton.png", "Delete selected object button."),
    ],
    "viewer-edges": [
        ("viewer_bar_addobjects_addarrowmenu.png", "Add Objects interaction menu: arrows, inhibitors, circles, binding, cleavage, lines, and dashed variants."),
        ("viewer_bar_interactions.png", "Interactions toolbar for a selected edge."),
        ("viewer_bar_interactions_changeinteractortype_button.png", "Change the selected interaction type."),
        ("viewer_bar_interactions_changeinteractortype_arrow.png", "Arrow interaction example."),
        ("viewer_bar_interactions_changeinteractortype_inhibitor.png", "Inhibitor interaction example."),
        ("viewer_bar_interactions_dashedtosolidline_button.png", "Toggle the selected interaction between dashed and solid."),
        ("viewer_bar_interactions_dashedtosolidline_dashedarrow.png", "Dashed arrow before changing the line style."),
        ("viewer_bar_interactions_dashedtosolidline_solidarrow.png", "The same arrow with a solid line style."),
        ("viewer_bar_interactions_flipdirection_button.png", "Flip the selected interaction direction."),
        ("viewer_bar_interactions_flipdirection_arrowlefttoright.png", "Arrow pointing left to right."),
        ("viewer_bar_interactions_flipdirection_arrowrighttoleft.png", "Arrow after its direction is flipped."),
    ],
    "viewer-snapping": [
        ("viewer_bar_snapping.png", "Snapping toolbar: protbox snapping, alignment, and arrow snapping."),
        ("viewer_bar_snapping_protboxsnappingbutton_off.png", "Protbox snapping off."),
        ("viewer_bar_snapping_protboxsnappingbutton_on.png", "Protbox snapping on."),
        ("viewer_bar_snapping_protboxsnapping_ex_protboxesnear.png", "Nearby protboxes before snapping."),
        ("viewer_bar_snapping_protboxsnapping_ex_protboxessnapped.png", "Protboxes after snapping together."),
        ("viewer_bar_snapping_protboxalignmentbutton_off.png", "Protbox alignment off."),
        ("viewer_bar_snapping_protboxalignmentbutton_on.png", "Protbox alignment on."),
        ("viewer_bar_snapping_protboxalignmenton_ex_protboxesaligned.png", "Protboxes aligned with the visible guide."),
        ("viewer_bar_snapping_arrowsnappingbutton_off.png", "Arrow snapping off."),
        ("viewer_bar_snapping_arrowsnappingbutton_on.png", "Arrow snapping on."),
        ("viewer_bar_snapping_arrowsnapping_exon_arrownearedge.png", "Arrow endpoint near a protbox connection handle."),
        ("viewer_bar_snapping_arrowsnapping_exon_arrowsnapped.png", "Arrow endpoint snapped to the connection handle."),
    ],
    "viewer-appearance": [
        ("viewer_bar_more.png", "More button in the viewer toolbar."),
        ("viewer_bar_more_popupmenu_whatitlookslike.png", "Appearance preview and the Protein, PTM, Metabolite, and Edge tabs."),
        ("viewer_bar_more_popupmenu_downloaduploadsettingsbuttons.png", "Settings code box with Copy code and Load code, plus the Reset all and Apply to viewer controls."),
    ],
    "viewer-legends": [
        ("add_key_button.png", "Legend button in Add Objects."),
        ("add_key_and_legends_popup.png", "Legend gallery, preview, editable text, and Add to pathway button."),
    ],
}

# Each Viewer tools card explains one control beside its screenshot. Related
# before/after crops stay inside that card, directly below the instruction.
VIEWER_TOOL_CARDS = {
    "viewer-navigation": [
        ("Drag Mode", "Select the hand to drag the canvas or reposition an object. Click Selection Mode when you need to select several objects together.",
         ["viewer_bar_editcontrols_dragmodebutton.png"], []),
        ("Selection Mode", "Select the boxed pointer, then drag a rectangle around the objects you want to edit together. The examples show the rectangle during the drag and the protboxes selected afterward. Press Escape to clear the selection.",
         ["viewer_bar_editcontrols_selectionmodebutton.png"],
         ["viewer_bar_editcontrols_selectionmode_example_dragboxoverboxes.png", "viewer_bar_editcontrols_selectionmode_example_boxesselected.png"]),
    ],
    "viewer-edit": [
        ("Find and add objects", "The Add Objects toolbar starts with a regex search for UniProt IDs, gene symbols, HMDB IDs, or Wiki IDs. Its remaining controls add interactions, shapes, text, and legends to the canvas.",
         ["viewer_bar_addobjects.png"], []),
        ("Add a shape", "Open the shapes control and choose Square, Rounded, Circle, or Bracket. Place the new shape in the viewer, then drag or resize it as needed.",
         ["viewer_bar_addobjects_addobjectmenu.png"], []),
        ("Add a text box", "Use the text-box button in Add Objects, then type in the new box. The black handles in the example let you resize it while editing.",
         ["viewer_bar_addobjects.png#text"], ["viewer_bar_addobjects_addingtextbox.png"]),
        ("Edit Controls toolbar", "These five controls are Undo, Redo, Delete, Drag Mode, and Selection Mode. The hand and boxed pointer select different editing modes; the other three act on the current edit history or selection.",
         ["viewer_bar_editcontrols.png"], []),
        ("Undo", "Revert the most recent editable viewer change. A pale button indicates there is no available action to undo.",
         ["viewer_bar_editcontrols_undobutton.png"], []),
        ("Redo", "Reapply an edit that you just undid. The button is unavailable until there is an undone edit to restore.",
         ["viewer_bar_editcontrols_redobutton.png"], []),
        ("Delete selected object", "Select an editable object, then click the red X to remove it from the current diagram. Use Undo if you delete it accidentally.",
         ["viewer_bar_editcontrols_deleteobjectbutton.png"], []),
    ],
    "viewer-edges": [
        ("Add an interaction", "Open the arrow control in Add Objects and choose Arrow, Inhibitor, Circle (a line ending in an open circle), Binding (a notched arrowhead), Cleavage (a tick-and-slash cut mark), Line, or one of their dashed variants. These follow the WikiPathways MIM notation, and WikiPathways pathways load their catalysis, inhibition, binding, and cleavage edges with the matching type. Place its endpoints in the viewer, or select protboxes and use an auto-connect command.",
         ["viewer_bar_addobjects_addarrowmenu.png"], []),
        ("Interactions toolbar", "Select protboxes to auto-connect them along a short path, or select an existing edge to change its type, line style, or direction. A pale button is unavailable for the current selection.",
         ["viewer_bar_interactions.png"], []),
        ("Shortest auto-connect", "Select protboxes and click the first Interactions button to add arrows using the shortest side-to-side path. Shortcut: Ctrl+Shift+A.",
         ["viewer_bar_interactions.png#shortest"], []),
        ("Change interaction type", "Select an interaction and click this button to cycle its endpoint type: arrow head, inhibitor bar, open circle, binding head, cleavage mark, then plain line. The examples show an arrow head and an inhibitor bar. This changes the drawing, not the measured data.",
         ["viewer_bar_interactions_changeinteractortype_button.png"],
         ["viewer_bar_interactions_changeinteractortype_arrow.png", "viewer_bar_interactions_changeinteractortype_inhibitor.png"]),
        ("Toggle dashed or solid", "Select an interaction and click this button to change its stroke between dashed and solid. The arrow stays attached to the same objects.",
         ["viewer_bar_interactions_dashedtosolidline_button.png"],
         ["viewer_bar_interactions_dashedtosolidline_dashedarrow.png", "viewer_bar_interactions_dashedtosolidline_solidarrow.png"]),
        ("Flip direction", "Select a directional interaction and click this button to point it the opposite way. The examples show the arrow before and after the flip.",
         ["viewer_bar_interactions_flipdirection_button.png"],
         ["viewer_bar_interactions_flipdirection_arrowlefttoright.png", "viewer_bar_interactions_flipdirection_arrowrighttoleft.png"]),
    ],
    "viewer-snapping": [
        ("Snapping toolbar", "The left button controls protbox snapping, the middle button controls protbox alignment, and the right button controls arrow snapping. They can be switched independently.",
         ["viewer_bar_snapping.png"], []),
        ("Protbox snapping", "Toggle this button to make nearby protboxes meet edge to edge while you move them. The two button images show its off and on icons; the examples show nearby boxes before and after snapping.",
         ["viewer_bar_snapping_protboxsnappingbutton_off.png", "viewer_bar_snapping_protboxsnappingbutton_on.png"],
         ["viewer_bar_snapping_protboxsnapping_ex_protboxesnear.png", "viewer_bar_snapping_protboxsnapping_ex_protboxessnapped.png"]),
        ("Protbox alignment", "Toggle this button to show alignment guidance while arranging protboxes. The example shows a guide lining up two boxes; this is separate from snapping their edges together.",
         ["viewer_bar_snapping_protboxalignmentbutton_off.png", "viewer_bar_snapping_protboxalignmentbutton_on.png"],
         ["viewer_bar_snapping_protboxalignmenton_ex_protboxesaligned.png"]),
        ("Arrow snapping", "Toggle this button to bring an arrow endpoint onto a nearby protbox connection handle. The examples show the endpoint near a handle and then snapped into place.",
         ["viewer_bar_snapping_arrowsnappingbutton_off.png", "viewer_bar_snapping_arrowsnappingbutton_on.png"],
         ["viewer_bar_snapping_arrowsnapping_exon_arrownearedge.png", "viewer_bar_snapping_arrowsnapping_exon_arrowsnapped.png"]),
    ],
    "viewer-appearance": [
        ("More: preview and apply", "Click More to open appearance settings. Use the Protein, PTM, Metabolite, and Edge tabs, then inspect the preview. Apply to viewer commits the draft; Reset this tab and Reset all restore controls. Copy code turns your appearance choices into a short settings code (it starts with MK3) that you can save or share; the same choices always give the same code. Paste a code into the Settings code box and choose Load code to bring those choices back into the preview. Codes keep working after updates: settings added since a code was made keep their defaults, and a mistyped code is reported as damaged instead of loading the wrong settings.",
         ["viewer_bar_more.png"],
         ["viewer_bar_more_popupmenu_whatitlookslike.png", "viewer_bar_more_popupmenu_downloaduploadsettingsbuttons.png"]),
    ],
    "viewer-legends": [
        ("Add a legend", "Click the Legend button in Add Objects. The stickers shown depend on the data you uploaded and the type of pathway currently displayed, so your gallery may differ from this example (for example, the Statistically significant sticker appears only with the Outline Significance layout, and the Two-Dimensions stickers only with the Two-Dimensions layout). Choose a sticker, edit its labels beneath the preview, and click Add to pathway. Gradient stickers use the current color stops; choose Node fill or Outline when both gradients are available. Drag the placed legend to position it and use its corner handles to resize it.",
         ["add_key_button.png"],
         ["add_key_and_legends_popup.png"]),
    ],
}

VIEWER_BAR_SECTIONS = (
    ("viewer-edit", "Add Objects", "Find and add objects",
     ("Add a shape", "Add a text box", "Add an interaction", "Add a legend"),
     "Protboxes represent proteins. PTM circles, diamonds, and squares represent observations from their input datasets; the shape alone does not mark significance. You can move a PTM shape, site label, and symbol separately. Gradient legends use the colors configured for the figure.",
     ("viewer-objects", "viewer-legends")),
    ("viewer-navigation", "Edit Controls", "Edit Controls toolbar",
     ("Drag Mode", "Selection Mode", "Undo", "Redo", "Delete selected object"),
     "Use the viewer to zoom, pan, reset the view, or enter Full Screen. Hover objects to read annotations; Ctrl+Alt+T pins a tooltip for a figure download. Switching tabs keeps the current editor state, but export the figure before ending the session.",
     ()),
    ("viewer-edges", "Interactions", "Interactions toolbar",
     ("Shortest auto-connect", "Change interaction type", "Toggle dashed or solid", "Flip direction"),
     "Place an edge manually from Add Objects or connect selected protboxes. Attachment handles and snapping keep endpoints aligned as nodes move. Arrow direction is a diagram property, not an inferred direction of pathway activity.",
     ()),
    ("viewer-snapping", "Snapping and PTM placement", "Snapping toolbar",
     ("Protbox snapping", "Protbox alignment", "Arrow snapping"),
     "PTMs start at automatically chosen positions around a protbox. A manually moved or pinned shape or label keeps its placement; move labels independently when sites crowd a box. More controls the connection-handle distance, including spacing for sides occupied by PTMs.",
     ()),
    ("viewer-appearance", "More", "More: preview and apply", (),
     "Appearance settings change presentation, not input measurements or pathway NES. Fixed-color options replace data-driven or default colors where enabled.",
     ()),
)

HIDE_OBJECT_BUTTONS = (
    ("background", "Background image", "media-image.svg",
     "Show or hide the pathway background artwork when one is present. Overlay objects remain available."),
    ("protboxes", "Protboxes", "xmark-square.svg",
     "Show or hide protein boxes, their labels, and PTM overflow marks. PTM visibility has its own control."),
    ("ptms", "PTM shapes", "xmark-circle.svg",
     "Show or hide PTM shapes. Hiding PTMs also hides their site labels and internal symbols."),
    ("ptm-labels", "PTM site labels", "phoscircle_label.svg",
     "Show or hide site-position text beside PTMs while keeping the PTM shapes visible."),
    ("ptm-symbols", "PTM symbols", "phoscircle_symbol.svg",
     "Show or hide symbols drawn inside PTMs while keeping the shapes and site labels visible."),
    ("interactions", "Interactions", "arrow-right.svg",
     "Show or hide arrows, inhibitors, and other interaction lines in the viewer."),
    ("compounds", "Metabolites", "select-point3d.svg",
     "Show or hide compound and metabolite nodes, including their labels."),
    ("compound-labels", "Metabolite Labels", "metabolite_label.svg",
     "Show or hide metabolite labels while leaving the compound nodes visible."),
    ("groups", "Groups", "combine.svg",
     "Show or hide group backgrounds and outlines without changing the grouped objects."),
    ("tooltips", "Tooltips", "edit-pencil.svg",
     "Turn viewer hover tooltips on or off. Turning them off closes an open tooltip."),
)

WIDE_TOOL_CONTROLS = {
    "viewer_bar_addobjects.png",
    "viewer_bar_editcontrols.png",
    "viewer_bar_interactions.png",
    "viewer_bar_snapping.png",
}
WIDE_TOOL_IMAGES = WIDE_TOOL_CONTROLS | {
    "viewer_bar_snapping_arrowsnapping_exon_arrownearedge.png",
    "viewer_bar_snapping_arrowsnapping_exon_arrowsnapped.png",
}
SMALL_TOOL_BUTTON_WIDTHS = {
    "viewer_bar_editcontrols_undobutton.png": 79,
    "viewer_bar_editcontrols_redobutton.png": 75,
    "viewer_bar_editcontrols_deleteobjectbutton.png": 74,
}


def _tool_image(filename: str, caption: str, *, directory: str = "/viewer-help-images", loading: str = "eager"):
    image_name, _, crop = filename.partition("#")
    src = f"{directory}/{quote(image_name)}"
    image = ui.tags.img(
        src=src, alt=caption, loading=loading, decoding="async",
        **({"style": f"width:{SMALL_TOOL_BUTTON_WIDTHS[image_name]}px"} if image_name in SMALL_TOOL_BUTTON_WIDTHS else {}),
    )
    if crop in {"shortest", "text"}:
        image = ui.div(image, class_=f"mk-help-tool-crop mk-help-tool-crop-{crop}")
    figure_class = (
        "mk-help-legend-gallery-image" if image_name == "add_key_and_legends_popup.png"
        else "mk-help-tool-wide-image" if image_name in WIDE_TOOL_IMAGES and not crop
        else None
    )
    return ui.tags.figure(
        ui.tags.a(
            image,
            href=src, target="_blank", rel="noopener",
            **{"aria-label": f"Open full-size screenshot: {caption}"},
        ),
        ui.tags.figcaption(caption) if image_name not in SMALL_TOOL_BUTTON_WIDTHS else None,
        class_=figure_class,
    )


def _example_dataset_walkthrough():
    steps = [
        (ui.p("Open ", ui.strong("Input"), " and select ", ui.strong("Example datasets"), "."),
         "1_howtoexdatasets_ExampleDatasetsButton.png", "Example datasets button on the Input page."),
        (ui.p("Choose a study from the ", ui.strong("Example Dataset"), " dropdown. Its files and settings load automatically."),
         "2_howtoexdatasets_chooseexampledataset.png", "Example Dataset dropdown showing the available studies."),
        (ui.p("When the example is ready, click ", ui.strong("Run Analysis"), "."),
         "3_howtoexdatasets_runanalysisbutton.png", "Run Analysis button for the selected example."),
        (ui.p("After analysis finishes, open ", ui.strong("Web Pathways"), "."),
         "4_howtoexdatasets_clickonwebpathwaysbookmark.png", "Web Pathways tab in the application navigation."),
        (ui.p("Select a pathway in the catalogue, then click ", ui.strong("Load Pathway"), "."),
         "5_howtoexdatasets_chooseapathway_andclickLoadPathway.png", "Selecting a pathway and loading it into the viewer."),
        (ui.p("The selected pathway appears in the viewer, where you can explore the example measurements."),
         "6_howtoexdatasets_pathwayloadedinviewer.png", "Example pathway loaded in the viewer."),
    ]
    return ui.tags.ol(
        *(ui.tags.li(instruction, _tool_image(filename, caption, directory="/viewer-help-assets/howto_screenshots", loading="lazy"))
          for instruction, filename, caption in steps),
        class_="mk-help-problem-images mk-help-problem-steps",
    )


def _common_problem_walkthroughs():
    def screenshot(filename: str, caption: str):
        return _tool_image(filename, caption, directory="/viewer-help-assets/common_problems", loading="lazy")

    return ui.div(
        ui.tags.article(
            ui.tags.h3("Metabolite labels overlap KEGG or WikiPathways artwork"),
            ui.p("Open ", ui.strong("Hide Objects"), " and turn off ", ui.strong("Metabolite Labels"),
                 ". The metabolite node and the pathway artwork stay visible."),
            ui.div(
                screenshot("before_hiding_metabolite_labels_screenshotpathway.png", "Before hiding metabolite labels."),
                screenshot("after_hiding_metabolite_labels_screenshotpathway.png", "After hiding metabolite labels."),
                class_="mk-help-problem-images",
            ),
            class_="mk-help-tool-card",
        ),
        ui.tags.article(
            ui.tags.h3("PTM symbols make fold-change colors hard to see"),
            ui.p("Open ", ui.strong("Hide Objects"), " and turn off ", ui.strong("PTM symbols"),
                 " to expose more of the fold-change color. To keep the symbols visible, open ",
                 ui.strong("More → PTM"), ", reduce ", ui.strong("Icon size"), ", and click ",
                 ui.strong("Apply to viewer"), "."),
            ui.div(
                screenshot("before_hiding_PTM_icons_screenshotpathway.png", "Before hiding PTM symbols."),
                screenshot("after_hiding_PTM_icons_screenshotpathway.png", "After hiding PTM symbols."),
                class_="mk-help-problem-images",
            ),
            class_="mk-help-tool-card",
        ),
        ui.tags.article(
            ui.tags.h3("PTM information is hard to read in a figure"),
            ui.p("For a more readable figure, enlarge the PTM nodes and their site labels. Increase the label distance to give the text more room."),
            ui.tags.ol(
                ui.tags.li(screenshot("1_PTMlabelsize_pressMoreSettingsbutton.png", "Open More in the pathway viewer.")),
                ui.tags.li(screenshot("2_PTMlabelsize_clickonPTMsettings.png", "Select the PTM tab.")),
                ui.tags.li(
                    ui.p("Increase ", ui.strong("Shape size"), ", ", ui.strong("Site label text size"), ", and ", ui.strong("Site label distance"),
                         ", then click ", ui.strong("Apply to viewer"), "."),
                    ui.div(
                        screenshot("3.1_PTMlabelsize_editsetings_before.png", "Before changing the PTM settings."),
                        screenshot("3.2_PTMlabelsize_editsetings_after.png", "After enlarging the PTM nodes and site labels and increasing label distance."),
                        class_="mk-help-problem-images",
                    ),
                ),
                class_="mk-help-problem-images mk-help-problem-steps",
            ),
            ui.div(
                ui.div(
                    ui.tags.h4("BEFORE:"),
                    screenshot("5.1_PTMlabelsize_expathway_beforechanges.svg",
                               "100% shape size, 6 px site labels, and 0 px added distance."),
                ),
                ui.div(
                    ui.tags.h4("AFTER:"),
                    screenshot("5.2_PTMlabelsize_expathway_afterchanges.svg",
                               "130% shape size, 10 px site labels, and 2 px added distance."),
                ),
                class_="mk-help-problem-images mk-help-pathway-comparison",
            ),
            class_="mk-help-tool-card",
        ),
        ui.tags.article(
            ui.tags.h3("Red significance outlines are hard to see in a figure"),
            ui.p("When statistical significance is shown, the red outline can be hard to see at the default width of 1 px. "
                 "Open ", ui.strong("More"), " in the pathway viewer to make protein and PTM outlines thicker."),
            ui.tags.ol(
                ui.tags.li(
                    ui.p("On the ", ui.strong("Protein"), " tab, increase ", ui.strong("Node outline width"), " to 2 px."),
                    ui.div(
                        screenshot("1.1_outline_proteinoutlinesettings_1px.png", "Protein outline width at 1 px."),
                        screenshot("1.2_outline_proteinoutlinesettings_2px.png", "Protein outline width at 2 px."),
                        class_="mk-help-problem-images",
                    ),
                ),
                ui.tags.li(
                    ui.p("On the ", ui.strong("PTM"), " tab, increase ", ui.strong("Shape outline width"),
                         " to 2 px, then click ", ui.strong("Apply to viewer"), "."),
                    ui.div(
                        screenshot("2.1_outline_ptmoutlinesettings_1px.png", "PTM outline width at 1 px."),
                        screenshot("2.2_outline_ptmoutlinesettings_2px.png", "PTM outline width at 2 px."),
                        class_="mk-help-problem-images",
                    ),
                ),
                class_="mk-help-problem-images mk-help-problem-steps",
            ),
            ui.div(
                ui.div(
                    ui.tags.h4("BEFORE:"),
                    screenshot("3.1_outline_expathway_BEFORE.svg", "Protein and PTM outlines at 1 px."),
                ),
                ui.div(
                    ui.tags.h4("AFTER:"),
                    screenshot("3.2_outline_expathway_AFTER.svg", "Protein and PTM outlines at 2 px."),
                ),
                class_="mk-help-problem-images mk-help-pathway-comparison",
            ),
            class_="mk-help-tool-card",
        ),
        class_="mk-help-tool-list mk-help-problems",
    )


def _viewer_bar_cards():
    cards = {
        title: (explanation, controls, examples)
        for topic_cards in VIEWER_TOOL_CARDS.values()
        for title, explanation, controls, examples in topic_cards
    }
    captions = {
        name: caption for shots in HELP_SCREENSHOTS.values() for name, caption in shots
    }
    captions["viewer_bar_interactions.png#shortest"] = "Shortest auto-connect button, cropped from the Interactions toolbar."
    captions["viewer_bar_addobjects.png#text"] = "Add Textbox button, cropped from the Add Objects toolbar."

    def button_card(title):
        explanation, controls, examples = cards[title]
        return ui.tags.section(
            ui.div(
                ui.div(*[_tool_image(name, captions[name]) for name in controls], class_="mk-help-tool-controls"),
                ui.div(ui.tags.h4(title), ui.p(explanation), class_="mk-help-tool-copy"),
                class_="mk-help-tool-main",
            ),
            ui.div(*[_tool_image(name, captions[name]) for name in examples], class_="mk-help-tool-examples")
            if examples else None,
            ui.tags.figure(
                ui.tags.img(
                    src="/viewer-help-assets/gif_arrows_add.gif",
                    alt="Viewer demo showing arrows added between protboxes",
                    loading="lazy",
                ),
                ui.tags.figcaption("Viewer demo: arrows added between protboxes."),
                class_="mk-help-auto-demo",
            ) if title == "Shortest auto-connect" else None,
            class_="mk-help-tool-card",
        )

    return ui.div(
        *[
            ui.tags.article(
                *(ui.tags.span(id=f"help-{alias}", class_="mk-help-anchor") for alias in aliases),
                ui.tags.h3(section_title),
                ui.div(
                    *[_tool_image(name, captions[name]) for name in cards[overview_title][1]],
                    class_="mk-help-bar-overview",
                ),
                ui.p(cards[overview_title][0], class_="mk-help-bar-intro"),
                ui.div(*[button_card(title) for title in button_titles], class_="mk-help-tool-list")
                if button_titles else None,
                ui.div(*[_tool_image(name, captions[name]) for name in cards[overview_title][2]], class_="mk-help-tool-examples")
                if cards[overview_title][2] else None,
                ui.p(note, class_="mk-help-bar-note"),
                id=f"help-{section_id}", class_="mk-help-topic mk-help-bar-card",
            )
            for section_id, section_title, overview_title, button_titles, note, aliases in VIEWER_BAR_SECTIONS
        ],
        class_="mk-help-bar-list",
    )


def _hide_object_cards():
    return ui.div(
        ui.p(
            "Open Hide Objects in the viewer and click an icon to toggle that part of the diagram. "
            "A dark button means its object is hidden. These controls change visibility; they do not delete objects or measurements.",
            class_="mk-help-hide-intro",
            id="help-viewer-visibility",
        ),
        ui.div(
            *[
                ui.tags.article(
                    ui.div(
                        ui.tags.img(
                            src=f"/viewer-help-assets/{quote(icon)}",
                            alt="",
                            loading="eager",
                            **{"aria-hidden": "true"},
                        ),
                        class_="mk-help-hide-icon",
                    ),
                    ui.tags.h3(title),
                    ui.p(description),
                    id=f"help-hide-{slug}",
                    class_="mk-help-topic mk-help-hide-card",
                )
                for slug, title, icon, description in HIDE_OBJECT_BUTTONS
            ],
            class_="mk-help-hide-grid",
        ),
    )


HELP_STYLES = ui.tags.style("""
  .mk-help-page { min-height: 100vh; padding: 28px 20px 56px; color: #172033;
    font-family: system-ui, -apple-system, "Segoe UI", sans-serif;
    background: radial-gradient(circle at 8% 0%, rgba(14,116,144,.12), transparent 30%),
      linear-gradient(180deg, #f7fbff, #eef4fb); }
  .mk-help-inner { max-width: 1320px; margin: 0 auto; }
  .mk-help-hero { padding: 26px 30px; border: 1px solid #d9e5f0; border-radius: 22px;
    background: #fff; box-shadow: 0 16px 38px rgba(15,35,65,.07); }
  .mk-help-eyebrow { margin: 0 0 7px; color: #0f766e; font-size: 12px; font-weight: 800;
    letter-spacing: .12em; text-transform: uppercase; }
  .mk-help-hero h1 { margin: 0 0 8px; font-size: clamp(28px, 3vw, 40px); font-weight: 800; color: #0f2741; }
  .mk-help-hero > p { max-width: 760px; margin: 0 0 20px; color: #475569; line-height: 1.6; }
  .mk-help-quickpath { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr));
    gap: 8px; margin: 0 0 22px; padding: 0; list-style: none; counter-reset: help-step; }
  .mk-help-quickpath li { counter-increment: help-step; padding: 10px 12px; border: 1px solid #d8e7f1;
    border-radius: 10px; background: #f5faff; color: #24455f; font-size: 13px; font-weight: 680; }
  .mk-help-quickpath li::before { content: counter(help-step) ". "; color: #0f766e; font-weight: 850; }
  .mk-help-search-row { display: flex; align-items: end; gap: 16px; flex-wrap: wrap; }
  .mk-help-search-field { flex: 1 1 360px; max-width: 620px; }
  .mk-help-search-field label { display: block; margin-bottom: 6px; font-weight: 700; color: #18334c; }
  .mk-help-search-field input { width: 100%; min-height: 44px; padding: 10px 13px;
    border: 1px solid #b9cadb; border-radius: 10px; background: #fff; color: #172033; }
  .mk-help-search-status { margin: 0 0 10px; color: #52647a; font-size: 14px; }
  .mk-help-download { margin: 0 0 6px auto; border: 1px solid #bfd3ea; border-radius: 12px; background: #fff;
    color: #1d4ed8; font-weight: 700; padding: 9px 14px; white-space: nowrap; }
  .mk-help-download:hover, .mk-help-download:focus-visible { background: #eff6ff; color: #1e40af; border-color: #93b4dc; }
  .mk-help-grid { display: grid; grid-template-columns: minmax(210px, 250px) minmax(0, 1fr);
    gap: 24px; align-items: start; margin-top: 24px; }
  .mk-help-contents { position: sticky; top: 16px; padding: 18px; border: 1px solid #dbe5ef;
    border-radius: 18px; background: #fff; box-shadow: 0 12px 26px rgba(15,35,65,.05); }
  .mk-help-contents h2 { margin: 0 0 12px; font-size: 15px; font-weight: 800; color: #0f2741; }
  .mk-help-contents nav { display: grid; gap: 5px; }
  .mk-help-contents a { display: block; padding: 8px 9px; border-radius: 8px; color: #205179;
    font-weight: 650; text-decoration: none; line-height: 1.35; }
  .mk-help-contents a:hover, .mk-help-contents a:focus-visible { background: #eaf4fc; color: #0f4c81; }
  .mk-help-contents .mk-help-contents-sub { padding-left: 22px; font-size: 13px; font-weight: 550; }
  .mk-help-content { min-width: 0; }
  .mk-help-group { margin-bottom: 24px; scroll-margin-top: 16px; }
  .mk-help-group-head { margin-bottom: 12px; }
  .mk-help-group-head h2 { margin: 0 0 4px; font-size: 24px; font-weight: 800; color: #0f2741; }
  .mk-help-group-head p { margin: 0; color: #53677d; line-height: 1.5; }
  .mk-help-subsection { margin: 22px 0 28px; scroll-margin-top: 16px; }
  .mk-help-subsection h2 { margin: 0 0 12px; padding-bottom: 8px; border-bottom: 2px solid #c8dce9;
    color: #0f2741; font-size: 21px; font-weight: 780; }
  .mk-help-subsection[hidden] { display: none !important; }
  .mk-help-topic { margin: 0 0 9px; border: 1px solid #dbe5ef; border-radius: 13px;
    background: #fff; box-shadow: 0 4px 14px rgba(15,35,65,.035); scroll-margin-top: 16px; }
  .mk-help-topic[hidden], .mk-help-group[hidden], .mk-help-contents a[hidden], .mk-help-empty[hidden] { display: none !important; }
  .mk-help-topic[open] { border-color: #a9c6dc; box-shadow: 0 10px 28px rgba(15,35,65,.07); }
  .mk-help-topic summary { cursor: pointer; padding: 15px 18px; color: #153b5d; font-weight: 760;
    line-height: 1.45; list-style-position: inside; }
  .mk-help-topic summary:hover { color: #0b6b88; }
  .mk-help-topic-body { padding: 0 18px 18px; color: #334155; line-height: 1.68; }
  .mk-help-topic-body p { margin: 0 0 12px; }
  .mk-help-topic-body p:last-child, .mk-help-topic-body ul:last-child,
  .mk-help-topic-body ol:last-child { margin-bottom: 0; }
  .mk-help-bar-list { display: grid; grid-template-columns: minmax(0, 1fr); gap: 20px; }
  .mk-help-bar-card { min-width: 0; padding: 20px; margin: 0; }
  .mk-help-bar-card > h3 { margin: 0 0 14px; color: #0f2741; font-size: 20px; font-weight: 780; }
  .mk-help-bar-overview { display: flex; min-width: 0; justify-content: center; padding: 12px;
    border: 1px solid #dbe5ef; border-radius: 11px; background: #f8fbfd; }
  .mk-help-bar-overview figure { margin: 0; max-width: 100%; }
  .mk-help-bar-overview img { display: block; max-width: 100%; width: auto; height: auto; max-height: 230px; margin: 0 auto; }
  .mk-help-bar-overview figcaption { margin-top: 7px; color: #52647a; font-size: 12px; }
  .mk-help-bar-intro { margin: 14px 0 0; color: #334155; line-height: 1.6; }
  .mk-help-bar-note { margin: 15px 0 0; padding: 11px 13px; border-left: 3px solid #9cc9d5;
    border-radius: 0 8px 8px 0; background: #f2f9fb; color: #405568; line-height: 1.55; }
  .mk-help-anchor { display: block; position: relative; top: -16px; visibility: hidden; }
  .mk-help-tool-list { display: grid; grid-template-columns: minmax(0, 1fr); gap: 14px; margin-top: 18px; }
  .mk-help-tool-card { min-width: 0; padding: 16px; border: 1px solid #dbe5ef; border-radius: 12px; background: #f8fbfd; }
  .mk-help-tool-main { display: grid; grid-template-columns: minmax(210px, 380px) minmax(0, 1fr); gap: 18px; align-items: center; }
  .mk-help-tool-controls, .mk-help-tool-examples { display: flex; flex-wrap: wrap; gap: 10px; }
  .mk-help-tool-controls { align-items: center; justify-content: center; }
  .mk-help-tool-controls figure { flex: 0 1 auto; max-width: 100%; }
  .mk-help-tool-controls .mk-help-tool-wide-image { flex-basis: 100%; }
  .mk-help-tool-card figure { min-width: 0; margin: 0; padding: 8px; border: 1px solid #dbe5ef; border-radius: 9px; background: #fff; }
  .mk-help-tool-card img { display: block; max-width: 100%; max-height: 150px; width: auto; height: auto; margin: 0 auto; object-fit: contain; }
  .mk-help-tool-controls img { max-height: 230px; }
  .mk-help-tool-card figcaption { margin-top: 7px; color: #52647a; font-size: 12px; line-height: 1.35; }
  .mk-help-tool-copy h4 { margin: 0 0 7px; color: #143753; font-size: 17px; }
  .mk-help-tool-copy p { margin: 0; }
  .mk-help-tool-examples { margin-top: 14px; padding-top: 13px; border-top: 1px solid #dbe5ef; }
  .mk-help-tool-examples figure { flex: 1 1 230px; max-width: 100%; }
  .mk-help-tool-examples .mk-help-tool-wide-image { flex-basis: 100%; }
  .mk-help-tool-examples img { max-height: 260px; }
  .mk-help-tool-examples .mk-help-legend-gallery-image { flex: 1 1 100%; }
  .mk-help-tool-examples .mk-help-legend-gallery-image img { width: 100%; max-width: 619px; max-height: none; }
  .mk-help-problems { margin: 0 0 20px; }
  .mk-help-problem-images { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 12px; margin-top: 12px; }
  .mk-help-problem-steps { grid-template-columns: minmax(0, 1fr); padding-inline-start: 22px; }
  .mk-help-problem-steps li { min-width: 0; }
  .mk-help-pathway-comparison { grid-template-columns: minmax(0, 1fr); }
  .mk-help-pathway-comparison h4 { margin: 0 0 8px; font-size: 1.5rem; font-weight: 700; }
  .mk-help-problem-images img { width: 100%; max-height: none; }
  .mk-help-bar-card .mk-help-tool-examples a { display: block; max-width: 100%; }
  .mk-help-bar-card .mk-help-tool-examples img { display: block; max-width: 100%; width: auto; height: auto; margin: 0 auto; }
  .mk-help-auto-demo { max-width: 760px; margin: 14px auto 0; padding-top: 14px; border-top: 1px solid #dbe5ef; }
  .mk-help-auto-demo img { display: block; width: 100%; max-width: 100%; height: auto; max-height: none; border-radius: 8px; }
  .mk-help-auto-demo figcaption { margin-top: 8px; color: #52647a; font-size: 13px; }
  .mk-help-hide-intro { margin: 0 0 16px; color: #405568; line-height: 1.6; scroll-margin-top: 16px; }
  .mk-help-hide-grid { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 12px; }
  .mk-help-hide-card { min-width: 0; margin: 0; padding: 16px; }
  .mk-help-hide-icon { display: flex; align-items: center; justify-content: center; width: 54px; height: 54px;
    margin-bottom: 11px; border: 1px solid #cad5e2; border-radius: 11px; background: #f5f8fc; }
  .mk-help-hide-icon img { display: block; width: 30px; height: 30px; object-fit: contain; }
  .mk-help-hide-card h3 { margin: 0 0 6px; color: #143753; font-size: 16px; }
  .mk-help-hide-card p { margin: 0; color: #405568; line-height: 1.55; }
  .mk-help-tool-crop { position: relative; width: 100px; height: 80px; overflow: hidden; margin: 0 auto; }
  .mk-help-tool-crop img { position: absolute;
    max-width: none !important; max-height: none !important; }
  .mk-help-tool-crop-shortest img { left: -35px; top: -65px;
    width: 488px !important; height: 164px !important; max-width: none !important; max-height: none !important; }
  .mk-help-tool-crop-text img { left: -690px; top: -76px; width: 945px !important; height: 190px !important; }
  .mk-help-topic-body ul, .mk-help-topic-body ol { padding-left: 22px; margin: 0 0 12px; }
  .mk-help-topic-body li + li { margin-top: 6px; }
  .mk-help-topic-body code { padding: 1px 4px; border-radius: 4px; background: #edf4f9;
    color: #124b70; font-size: .94em; }
  .mk-help-table-wrap { max-width: 100%; overflow-x: auto; margin: 8px 0 12px; }
  .mk-help-edge-icon { display: inline-block; vertical-align: middle; }
  .mk-help-topic-body table { width: 100%; border-collapse: collapse; min-width: 450px; font-size: 14px; }
  .mk-help-topic-body th, .mk-help-topic-body td { padding: 8px 10px; text-align: left;
    vertical-align: top; border-bottom: 1px solid #e1e9f1; }
  .mk-help-topic-body th { color: #143753; background: #f1f7fb; }
  .mk-help-placement-figure { max-width: 600px; margin: 16px auto; padding: 10px 14px;
    border: 1px solid #dbe5ef; border-radius: 12px; background: #f8fbfd; }
  .mk-help-placement-figure svg { display: block; width: 100%; height: auto; }
  .mk-help-placement-figure figcaption { color: #52647a; font-size: 13px; line-height: 1.45; }
  .mk-help-protein-badge-figure { display: inline-block; max-width: 100%; margin: 12px 0 16px; padding: 12px;
    border: 1px solid #dbe5ef; border-radius: 12px; background: #fff; }
  .mk-help-protein-badge-figure img { display: block; width: 337px; max-width: 100%; height: auto; }
  .mk-help-protein-badge-figure figcaption { margin-top: 8px; color: #52647a; font-size: 13px; }
  .mk-help-stamp-figures { display: flex; flex-direction: column; gap: 14px; margin: 12px 0 18px; }
  .mk-help-stamp-figure { margin: 0; padding: 10px; border: 1px solid #dbe3ee; border-radius: 10px; background: #fff; max-width: 680px; }
  .mk-help-stamp-figure img { display: block; width: 100%; height: auto; border-radius: 4px; }
  .mk-help-stamp-figure.mk-help-stamp-checkbox { max-width: 470px; }
  .mk-help-stamp-figure figcaption { margin-top: 8px; color: #52647a; font-size: 13px; }
  .mk-help-glossary { display: grid; grid-template-columns: max-content minmax(0, 1fr); gap: 6px 14px; margin: 0; }
  .mk-help-glossary dt { color: #143753; font-weight: 750; }
  .mk-help-glossary dd { margin: 0; }
  .mk-help-empty { padding: 28px; border: 1px dashed #9db8cc; border-radius: 14px;
    background: #fff; color: #475569; }
  .mk-help-page a:focus-visible, .mk-help-page summary:focus-visible,
  .mk-help-page input:focus-visible { outline: 3px solid #0e7490; outline-offset: 3px; }
  @media (max-width: 900px) {
    .mk-help-page { padding: 18px 12px 36px; }
    .mk-help-hero { padding: 20px; }
    .mk-help-grid { grid-template-columns: 1fr; gap: 20px; }
    .mk-help-contents { position: static; }
    .mk-help-contents nav { display: flex; flex-wrap: wrap; gap: 4px; }
    .mk-help-contents a { flex: 0 1 auto; }
    .mk-help-quickpath { grid-template-columns: repeat(2, minmax(0, 1fr)); }
  }
  @media (max-width: 560px) {
    .mk-help-topic summary { padding: 13px 14px; }
    .mk-help-topic-body { padding: 0 14px 15px; }
    .mk-help-bar-card { padding: 14px; }
    .mk-help-hide-grid { grid-template-columns: minmax(0, 1fr); }
    .mk-help-tool-main { grid-template-columns: minmax(0, 1fr); gap: 12px; }
    .mk-help-tool-examples figure { flex-basis: 100%; }
    .mk-help-problem-images { grid-template-columns: minmax(0, 1fr); }
    .mk-help-glossary { grid-template-columns: 1fr; gap: 2px; }
    .mk-help-glossary dd { margin-bottom: 7px; }
    .mk-help-quickpath { grid-template-columns: 1fr; }
  }
  @media (prefers-reduced-motion: reduce) {
    .mk-help-page * { scroll-behavior: auto !important; }
  }
""")


HELP_SCRIPT = ui.tags.script("""
  (function () {
    const root = document.getElementById('mk-help-page');
    if (!root || root.dataset.helpBound === '1') return;
    root.dataset.helpBound = '1';
    const search = root.querySelector('#mk-help-search');
    const status = root.querySelector('#mk-help-search-status');
    const empty = root.querySelector('#mk-help-empty');
    const groups = Array.from(root.querySelectorAll('.mk-help-group'));
    const allTopics = Array.from(root.querySelectorAll('.mk-help-topic'));
    let searching = false;
    const update = () => {
      const query = (search.value || '').trim().toLocaleLowerCase();
      if (query && !searching) {
        allTopics.forEach(topic => {
          if (topic.tagName === 'DETAILS') topic.dataset.beforeSearchOpen = topic.open ? '1' : '0';
        });
        searching = true;
      }
      let shown = 0;
      groups.forEach(group => {
        let inGroup = 0;
        group.querySelectorAll('.mk-help-topic').forEach(topic => {
          const match = !query || topic.textContent.toLocaleLowerCase().includes(query);
          topic.hidden = !match;
          const topicLink = root.querySelector('.mk-help-contents a[href="#' + topic.id + '"]');
          if (topicLink) topicLink.hidden = !match;
          if (match) {
            inGroup += 1;
            shown += 1;
            if (query && topic.tagName === 'DETAILS') topic.open = true;
          }
        });
        group.querySelectorAll('.mk-help-subsection').forEach(section => {
          section.hidden = !Array.from(section.querySelectorAll('.mk-help-topic')).some(topic => !topic.hidden);
          const sectionLink = root.querySelector('.mk-help-contents a[href="#' + section.id + '"]');
          if (sectionLink) sectionLink.hidden = section.hidden;
        });
        group.hidden = inGroup === 0;
        const link = root.querySelector('.mk-help-contents a[href="#' + group.id + '"]');
        if (link) link.hidden = inGroup === 0;
      });
      if (!query && searching) {
        allTopics.forEach(topic => {
          if (topic.tagName === 'DETAILS') {
            topic.open = topic.dataset.beforeSearchOpen === '1';
            delete topic.dataset.beforeSearchOpen;
          }
        });
        searching = false;
      }
      status.textContent = query ? shown + (shown === 1 ? ' topic found' : ' topics found')
        : allTopics.length + ' topics across ' + groups.length + ' groups';
      empty.hidden = shown !== 0;
    };
    search.addEventListener('input', update);
    search.addEventListener('keydown', event => {
      if (event.key === 'Escape') { search.value = ''; update(); search.blur(); }
    });
    const openHashTopic = () => {
      const id = decodeURIComponent(location.hash.slice(1));
      if (!id) return;
      const target = document.getElementById(id);
      if (!target || !root.contains(target)) return;
      const helpTab = document.querySelector('#bookmark_selector a.nav-link[data-value="help"]');
      if (helpTab && !helpTab.classList.contains('active') && window.bootstrap?.Tab) {
        window.bootstrap.Tab.getOrCreateInstance(helpTab).show();
      }
      const topic = target.closest('.mk-help-topic');
      if (topic) {
        topic.hidden = false;
        if (topic.tagName === 'DETAILS') topic.open = true;
      }
      const subsection = target.closest('.mk-help-subsection');
      if (subsection) subsection.hidden = false;
      const group = target.closest('.mk-help-group');
      if (group) group.hidden = false;
      window.setTimeout(() => target.scrollIntoView({block: 'start'}), 120);
    };
    window.addEventListener('hashchange', openHashTopic);
    update();
    openHashTopic();
  })();
""")


def build_help_page():
    """Return the accessible, static Help page; no reactive server output is used."""
    contents = []
    topic_count = (sum(len(group[3]) for group in HELP_GROUPS)
                   - len(VIEWER_SUBSECTIONS[0][2]) + len(VIEWER_BAR_SECTIONS)
                   - 1 + len(HIDE_OBJECT_BUTTONS))
    group_nodes = []
    for group_id, group_title, group_intro, topics in HELP_GROUPS:
        group_dom_id = f"help-{group_id}"
        contents.append(ui.tags.a(group_title, href=f"#{group_dom_id}"))
        topic_nodes = []
        topic_nodes_by_id = {}
        for topic_id, title, body in topics:
            attrs = {"class": "mk-help-topic", "id": f"help-{topic_id}"}
            if topic_id == "what-mapkinase-does":
                attrs["open"] = True
            walkthroughs = None
            if topic_id == "first-run":
                contents.append(ui.tags.a(title, href="#help-first-run", class_="mk-help-contents-sub"))
                walkthroughs = _example_dataset_walkthrough()
            elif topic_id == "troubleshooting":
                contents.append(ui.tags.a(title, href="#help-troubleshooting", class_="mk-help-contents-sub"))
                walkthroughs = _common_problem_walkthroughs()
            topic_node = ui.tags.details(
                attrs,
                ui.tags.summary(title),
                ui.div(walkthroughs, ui.HTML(body), class_="mk-help-topic-body"),
            )
            topic_nodes.append(topic_node)
            topic_nodes_by_id[topic_id] = topic_node
        if group_id == "viewer":
            topic_nodes = [
                ui.tags.section(
                    {"class": "mk-help-subsection", "id": f"help-{subsection_id}"},
                    ui.tags.h2(subsection_title),
                    _viewer_bar_cards() if subsection_id == "viewer-settings-bar" else
                    _hide_object_cards() if subsection_id == "viewer-hide-objects" else
                    ui.div(*(topic_nodes_by_id[topic_id] for topic_id in topic_ids)),
                )
                for subsection_id, subsection_title, topic_ids in VIEWER_SUBSECTIONS
            ]
            contents.extend(
                ui.tags.a(subsection_title, href=f"#help-{subsection_id}", class_="mk-help-contents-sub")
                for subsection_id, subsection_title, _ in VIEWER_SUBSECTIONS
            )
        group_nodes.append(
            ui.tags.section(
                {"class": "mk-help-group", "id": group_dom_id},
                ui.div(ui.tags.h2(group_title), ui.tags.p(group_intro), class_="mk-help-group-head"),
                *topic_nodes,
            )
        )
    return ui.div(
        {"id": "mk-help-page", "class": "mk-help-page"},
        HELP_STYLES,
        ui.div(
            ui.div(
                ui.p("MAP-KINASE / GUIDE", class_="mk-help-eyebrow"),
                ui.tags.h1("Help"),
                ui.p("Find the steps and interpretation rules for your data, pathway scores, and figure tools."),
                ui.tags.ol(
                    ui.tags.li("Choose an example or upload your tables"),
                    ui.tags.li("Run analysis"),
                    ui.tags.li("Open a pathway or relationship"),
                    ui.tags.li("Edit and export"),
                    class_="mk-help-quickpath",
                    **{"aria-label": "Quick start"},
                ),
                ui.div(
                    ui.div(
                        ui.tags.label("Search Help", **{"for": "mk-help-search"}),
                        ui.tags.input({"id": "mk-help-search", "type": "search", "placeholder": "Try “NES”, “PTM label”, or “export”", "autocomplete": "off"}),
                        class_="mk-help-search-field",
                    ),
                    ui.p(f"{topic_count} topics across {len(HELP_GROUPS)} groups", id="mk-help-search-status", class_="mk-help-search-status", **{"aria-live": "polite"}),
                    # Built from this page at click time (mk_help_docx.py), so it always matches the Help tab.
                    ui.download_button(
                        "help_download_docx",
                        "Download Help as Word",
                        class_="mk-help-download",
                    ),
                    class_="mk-help-search-row",
                ),
                class_="mk-help-hero",
            ),
            ui.div(
                ui.tags.aside(
                    ui.tags.h2("Contents"),
                    ui.tags.nav(*contents, **{"aria-label": "Help contents"}),
                    class_="mk-help-contents",
                ),
                ui.tags.main(
                    *group_nodes,
                    ui.div("No topics match this search. Try a different term.", id="mk-help-empty", class_="mk-help-empty", hidden=True),
                    class_="mk-help-content",
                ),
                class_="mk-help-grid",
            ),
            class_="mk-help-inner",
        ),
        HELP_SCRIPT,
    )
