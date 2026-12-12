"""Read local identifiers only. One input feature never expands to many rows."""
import csv
import hashlib
import re
from collections import defaultdict


def tokens(value):
    return {x for x in re.split(r"[,;\s]+", str(value or '').strip())
            if x and x.upper() not in {'NA', 'NAN', 'NONE', '-'}}


def sha256(path):
    with open(path, 'rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


class HumanMapper:
    def __init__(self, repo, organism='hsa'):
        if organism != 'hsa':
            raise ValueError('This prototype currently validates human mapping only; no cross-species mixing.')
        directory = repo / 'MapKinase_WebApp/annotation_files'
        self.files = [directory / 'hsa_id_mapping_table.txt',
                      directory / 'hsa_uniprot_map_ortholog_map_long.tsv',
                      directory / 'uniprot_human_function_annotations.tsv']
        self.up = defaultdict(set)
        self.symbols = defaultdict(set)
        self.primary = defaultdict(set)
        self.native = defaultdict(set)
        self.gene_symbols = defaultdict(set)
        with self.files[0].open(encoding='utf-8-sig', newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                accession = row['Uniprot_ID'].strip()
                genes = {'ENTREZ:' + x for x in tokens(row.get('Entrez Gene')) if x.isdigit()}
                genes.update('ENTREZ:' + x.split(':')[-1]
                             for x in tokens(row.get('KEGG_Gene_ID'))
                             if x.startswith('hsa:') and x.split(':')[-1].isdigit())
                self.up[accession].update(genes)
                for column in ['Ensembl_Gene', 'HGNC', 'HGNC Accession number', 'Entrez Gene']:
                    for native in tokens(row.get(column)):
                        self.native[(column, native.split('.')[0])].update(genes)
        with self.files[1].open(encoding='utf-8-sig', newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                symbol = row['Human gene'].strip()
                if symbol and len(tokens(symbol)) == 1:
                    for accession in [row['Human UniProt (input)'], row['Human UniProt (resolved)']]:
                        self.primary[accession].add(symbol)
        with self.files[2].open(encoding='utf-8-sig', newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                names = row['Gene Names'].strip().split()
                if names and not self.primary[row['Entry']]:
                    self.primary[row['Entry']].add(names[0])
        # A primary symbol can rescue an accession lacking an Entrez mapping.
        for accession, names in self.primary.items():
            for name in names:
                self.symbols[name].update(self.up[accession])
        for accession, names in self.primary.items():
            if not self.up[accession] and len(names) == 1:
                name = next(iter(names))
                self.up[accession].update(self.symbols[name] or {'SYMBOL:' + name})
            for name in names:
                self.symbols[name].update(self.up[accession])
        # primary only feeds up/symbols above, and gene_symbols was never read; keeping them cost ~30 MB.
        self.primary = defaultdict(set)
        self._compact()

    def _compact(self):
        """Store each distinct gene set and gene ID once. The tables are rebuilt for every
        enrichment run, and as separate set objects they took ~90 MB for human; every
        lookup only reads them."""
        strings, shared = {}, {}
        def share(values):
            frozen = frozenset(strings.setdefault(value, value) for value in values)
            return shared.setdefault(frozen, frozen)
        for name in ('up', 'symbols', 'native', 'kegg_alias'):
            table = getattr(self, name, None)
            if table is not None:
                setattr(self, name, {key: share(values) for key, values in table.items()})

    def accession_genes(self, accession):
        found = self.up.get(accession, set())
        if not found and re.search(r'-\d+$', accession):
            return self.up.get(accession.rsplit('-', 1)[0], set())
        return found

    def resolve(self, accession='', symbol=''):
        accessions, symbols = tokens(accession), tokens(symbol)
        candidates = set().union(*(self.accession_genes(x) for x in accessions)) if accessions else set()
        symbol_genes = set().union(*(self.symbols.get(x, set()) for x in symbols)) if symbols else set()
        if len(accessions) > 1 or len(symbols) > 1:
            return None, 'ambiguous_identifier_group', sorted(candidates | symbol_genes)
        if candidates and symbol_genes and candidates != symbol_genes:
            return None, 'conflicting_accession_symbol', sorted(candidates | symbol_genes)
        genes = candidates or symbol_genes
        if len(genes) != 1:
            return None, 'ambiguous_mapping' if genes else 'unmapped', sorted(genes)
        status = 'mapped' if candidates else 'symbol_rescue_unmapped_accession' if accessions else 'mapped_symbol'
        if accessions and not self.up.get(next(iter(accessions))) and candidates:
            status = 'isoform_base_fallback'
        return next(iter(genes)), status, sorted(genes)

    def native_genes(self, database, identifier):
        database = database.lower().replace(' ', '')
        if database in {'ncbigene', 'entrezgene', 'entrez', 'locuslink'}:
            return {'ENTREZ:' + x for x in tokens(identifier) if x.isdigit()}
        if database in {'hgnc', 'hgncsymbol', 'genesymbol'}:
            return set().union(*(self.symbols.get(x, set()) for x in tokens(identifier)))
        if database in {'uniprot', 'uniprotkb', 'swiss-prot'}:
            return set().union(*(self.accession_genes(x) for x in tokens(identifier)))
        if database == 'ensembl':
            return set().union(*(self.native.get(('Ensembl_Gene', x.split('.')[0]), set())
                                 for x in tokens(identifier)))
        return set()
