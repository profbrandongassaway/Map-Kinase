"""Sources for the example datasets shown on Input and in Help."""

from shiny import ui


_EXAMPLE_CITATIONS = {
    "gassaway": (
        "Gassaway", "protein and phosphorylation", "Gassaway BM et al.",
        "Mol Cell Proteomics", "2024;23(7):100801", "10.1016/j.mcpro.2024.100801",
    ),
    "udeshi": (
        "Udeshi", "protein, ubiquitylation, and acetylation", "Udeshi ND et al.",
        "Nat Commun", "2020;11(1):359", "10.1038/s41467-019-14175-1",
    ),
    "awasthi": (
        "Awasthi", "protein and phosphorylation", "Awasthi BW et al.",
        "iScience", "2025;28(4):112146", "10.1016/j.isci.2025.112146",
    ),
    "aldehoff": (
        "Aldehoff", "protein, phosphorylation, acetylation, and metabolomic", "Aldehoff AS et al.",
        "iScience", "2024;27(6):109711", "10.1016/j.isci.2024.109711",
    ),
}


def example_citation(study):
    name, measurements, authors, journal, reference, doi = _EXAMPLE_CITATIONS[study]
    pubmed_link = (
        ui.a("PubMed", href="https://pubmed.ncbi.nlm.nih.gov/31953384/",
             target="_blank", rel="noopener noreferrer")
        if study == "udeshi" else None
    )
    return ui.p(
        f"The {name} example uses {measurements} data from {authors}, ",
        ui.em(journal),
        f" {reference}, doi:",
        ui.a(doi, href=f"https://doi.org/{doi}", target="_blank", rel="noopener noreferrer"),
        ". ", pubmed_link,
    )
