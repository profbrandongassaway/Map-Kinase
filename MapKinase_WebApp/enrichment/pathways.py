"""Read local pathway memberships, ignoring coordinates and display labels."""
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from MapKinase_WebApp.mk_cst_curation import (
    CST_ORTHOLOG_FIELDS, EXCLUDED_FROM_MAPPING, LEGACY_CST_ORTHOLOGS, saved_accessions, saved_cst_orthologs,
)
from ._human_mapping import sha256


@dataclass
class Pathway:
    pathway_id: str
    name: str
    source: str
    genes: set
    organism: str = 'hsa'
    proteins: set = None

    def record(self):
        result = asdict(self)
        result['genes'] = sorted(self.genes)
        result['proteins'] = sorted(self.proteins or set())
        result['mapped_genes'] = len(self.genes)
        return result


def _load_cst_pathways(repo, mapper, organism):
    from MapKinase_WebApp.m7_cst_viewer import (
        CST_ORTHOLOG_SPECIES, _cst_overlay_state_path, _cst_species_candidates,
        get_cst_pathway_catalog, load_cst_overlay_state,
    )

    root = repo / 'stored_pathways/cst'
    if not root.is_dir() or (organism != 'hsa' and organism not in CST_ORTHOLOG_SPECIES):
        return [], [], []
    ortholog_field = CST_ORTHOLOG_FIELDS.get(CST_ORTHOLOG_SPECIES.get(organism))
    pathways, audit, sidecars = [], [], []
    for entry in get_cst_pathway_catalog(root):
        artwork = Path(entry['file_path'])
        state = load_cst_overlay_state(artwork)
        if not isinstance(state, dict) or not state.get('nodes'):
            continue
        proteins = set()
        for node in state['nodes']:
            if not isinstance(node, dict) or node.get(EXCLUDED_FROM_MAPPING) or node.get('isCompoundNode'):
                continue
            shape = str(node.get('shapeType') or node.get('shape_type') or '').lower()
            mapping_type = str(node.get('mappingType') or node.get('mapping_type') or '').lower()
            if shape in {'text', 'legend', 'bracket'} or mapping_type in {'text', 'excluded'} or node.get('isDrawingShape'):
                continue
            if ortholog_field:
                records = saved_cst_orthologs(node, state.get(LEGACY_CST_ORTHOLOGS))[ortholog_field]
                proteins.update(accession for ids in _cst_species_candidates(records).values() for accession in ids)
            else:
                proteins.update(saved_accessions(node))
                for component in node.get('complex_components') or ():
                    for group in component.get('member_groups') or ():
                        proteins.update(str(accession).strip().upper() for accession in group.get('candidate_uniprot_ids') or () if accession)
        if not proteins:
            continue
        genes = set()
        for accession in sorted(proteins):
            mapped = mapper.accession_genes(accession)
            if not mapped:
                audit.append(dict(source='cst', pathway_id=entry['id'], identifier=accession, reason='unmapped_uniprot'))
            genes.update(mapped)
        pathways.append(Pathway(entry['id'], entry['name'], 'cst', genes, organism, proteins))
        sidecar = _cst_overlay_state_path(artwork)
        sidecars.append(dict(path=str(sidecar.relative_to(repo)), sha256=sha256(sidecar)))

    nonempty = sum(bool(pathway.genes) for pathway in pathways)
    summary = dict(source='cst', organism=organism, sidecars=sidecars,
                   pathways_total=len(pathways), pathways_nonempty=nonempty, empty_pathways=len(pathways) - nonempty,
                   unique_mapped_genes=len(set().union(*(p.genes for p in pathways))),
                   unique_annotated_uniprot=len(set().union(*(p.proteins for p in pathways))))
    return pathways, [summary], audit


def load_pathways(repo, mapper, sources=('kegg', 'wikipathways'), organism='hsa'):
    pathways, summaries, node_audit = [], [], []
    for source in sources:
        if source == 'cst':
            cst_pathways, cst_summaries, cst_audit = _load_cst_pathways(repo, mapper, organism)
            pathways.extend(cst_pathways)
            summaries.extend(cst_summaries)
            node_audit.extend(cst_audit)
            continue
        path = repo / f'MapKinase_WebApp/index_files/{source}_index_{organism}.json'
        data = json.loads(path.read_text(encoding='utf-8'))
        if data['meta']['org'] != organism:
            raise ValueError(f'Organism mismatch: {path}')
        all_genes, all_proteins, no_mapping, empty, ambiguous = set(), set(), 0, 0, 0
        for entry in data['pathways']:
            genes, proteins = set(), set()
            for node_id in entry['nodes']:
                node = data['nodes'][node_id]
                if node['type'] not in {'gene', 'group', 'protein', 'geneproduct', 'rna', 'unknown', 'complex'}:
                    if node.get('candidates', {}).get('uniprot'):
                        node_audit.append(dict(source=source,pathway_id=entry['pathway_id'],node_id=node_id,
                            identifier=';'.join(node['candidates']['uniprot']),reason='excluded_node_type:'+node['type']))
                    continue
                candidates = node.get('candidates', {})
                accessions = set(candidates.get('uniprot', []))
                mapped = set()
                for accession in accessions:
                    up_genes = mapper.accession_genes(accession)
                    mapped.update(up_genes)
                    if len(up_genes) > 1:
                        ambiguous += 1
                    if not up_genes:
                        node_audit.append(dict(source=source, pathway_id=entry['pathway_id'],
                                               node_id=node_id, identifier=accession, reason='unmapped_uniprot'))
                for native in candidates.get('kegg_genes', []):
                    if native.startswith(organism + ':'):
                        mapped.add(mapper.kegg_gene(native))
                xref = node.get('xref', {})
                mapped.update(mapper.native_genes(xref.get('database', ''), xref.get('id', '')))
                # candidates.symbols is a graphical label in the WikiPathways index; never use it.
                if not mapped:
                    no_mapping += 1
                    node_audit.append(dict(source=source, pathway_id=entry['pathway_id'], node_id=node_id,
                                           identifier=json.dumps(xref), reason='unresolved_biological_node'))
                genes.update(mapped)
                proteins.update(accessions)
            all_genes.update(genes)
            all_proteins.update(proteins)
            empty += not bool(genes)
            pathways.append(Pathway(entry['pathway_id'], entry['name'], source, genes, organism, proteins))
        summaries.append(dict(source=source, organism=organism, index=str(path.relative_to(repo)),
                              sha256=sha256(path), pathways_total=len(data['pathways']),
                              pathways_nonempty=len(data['pathways'])-empty, empty_pathways=empty,
                              unique_mapped_genes=len(all_genes), unique_annotated_uniprot=len(all_proteins),
                              unresolved_biological_nodes=no_mapping, ambiguous_uniprot_links=ambiguous))
    return pathways, summaries, node_audit
