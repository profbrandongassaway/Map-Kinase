"""Organism-scoped mapping using the app's local mapping files, never labels."""
import csv
from collections import defaultdict
from ._human_mapping import HumanMapper,tokens
from MapKinase_WebApp.mk_species_filter import find_species_mapping_file


class Mapper(HumanMapper):
    def accession_genes(self, accession):
        return super().accession_genes(str(accession).strip().upper())

    def resolve(self, accession='', symbol=''):
        normalized=';'.join(sorted(a.upper() for a in tokens(accession)))
        return super().resolve(normalized,symbol)

    def __init__(self, repo, organism):
        self.organism=organism
        if organism=='hsa':
            super().__init__(repo)
            return
        if organism not in {'mmu','rno','dme','sce'}:
            raise ValueError('Unsupported organism')
        path=find_species_mapping_file(organism,repo/'MapKinase_WebApp/annotation_files')
        self.files=[path];self.up=defaultdict(set);self.symbols=defaultdict(set);self.native=defaultdict(set)
        self.primary=defaultdict(set);self.gene_symbols=defaultdict(set);self.kegg_alias={}
        with path.open(encoding='utf-8-sig',newline='') as handle:
            for row in csv.DictReader(handle,delimiter='\t'):
                genes={'ENTREZ:'+g for g in tokens(row.get('Entrez Gene')) if g.isdigit()}
                # Match the validated mouse rule: use the primary gene field,
                # not expanded KEGG cross-links that can include paralogs.
                primary=row.get('KEGG_Gene_ID') or row.get('KEGG_'+organism) or row.get('KEGG_sce')
                native={g for g in tokens(primary) if g.startswith(organism+':')}
                if not native and not genes:
                    native={g for g in tokens(row.get('KEGG Genes')) if g.startswith(organism+':')}
                genes.update('ENTREZ:'+g.split(':')[-1] for g in native if g.split(':')[-1].isdigit())
                if not genes:genes={'KEGG:'+g for g in native}
                self.up[row['Uniprot_ID']].update(genes)
                for g in native:self.kegg_alias.setdefault(g,set()).update(genes)
                for g in tokens(row.get('Ensembl_Gene')):self.native[('Ensembl_Gene',g.split('.')[0])].update(genes)
        self._compact()

    def kegg_gene(self, identifier):
        if not identifier.startswith(self.organism+':'):raise ValueError('Organism mismatch')
        aliases=getattr(self,'kegg_alias',{}).get(identifier,set())
        if len(aliases)==1:return next(iter(aliases))
        suffix=identifier.split(':',1)[1]
        return 'ENTREZ:'+suffix if suffix.isdigit() else 'KEGG:'+identifier

    def native_genes(self,database,identifier):
        if str(database).lower() in {'kegg','kegg genes'}:
            return {self.kegg_gene(identifier)} if str(identifier).startswith(self.organism+':') else set()
        return super().native_genes(database,identifier)
