"""Disk-backed HMDB metabolite lookups.

The HMDB reference CSV is ~350 MB. Holding it and its name indexes in memory
needs well over 1 GB, so the lookups live in an SQLite file built next to the
CSV instead. A lookup reads only the rows it needs.

Build the file ahead of time (the Docker image does this) with
``python -m MapKinase_WebApp.hmdb_lookup``. If it is missing or was built from
a different CSV, it is rebuilt on first use, reading the CSV in chunks.
"""

from __future__ import annotations

import os
import sqlite3
import sys
import tempfile
import threading
from pathlib import Path

import pandas as pd

FORMAT_VERSION = "1"
FIELDS = (
    "accession", "name", "wikipedia_id", "kegg_id", "synonyms", "chebi_id",
    "pubchem_compound_id", "drugbank_id", "foodb_id", "secondary_accessions",
)
# Bit flags saying which pathway sources a name key applies to.
GENERAL, KEGG, WIKIPATHWAYS = 1, 2, 4
SOURCE_MASKS = {"kegg": GENERAL | KEGG, "wikipathways": GENERAL | WIKIPATHWAYS}

_build_lock = threading.Lock()


def _helpers():
    from MapKinase_WebApp.m4_json import _display_metabolite_name, _normalize_metabolite_token, _split_metabolite_values
    return _normalize_metabolite_token, _split_metabolite_values, _display_metabolite_name


def _csv_signature(csv_path: Path) -> str:
    return f"{FORMAT_VERSION}:{csv_path.stat().st_size}"


def _db_candidates(csv_path: Path):
    yield csv_path.with_name(csv_path.stem + ".lookup.sqlite")
    yield Path(tempfile.gettempdir()) / "mapkinase" / (csv_path.stem + ".lookup.sqlite")


def _is_current(db_path: Path, signature: str) -> bool:
    if not db_path.exists():
        return False
    try:
        with sqlite3.connect(f"file:{db_path.as_posix()}?mode=ro", uri=True) as conn:
            row = conn.execute("SELECT value FROM meta WHERE name = 'signature'").fetchone()
    except sqlite3.Error:
        return False
    return bool(row) and row[0] == signature


def build(csv_path: Path, db_path: Path) -> None:
    """Write the lookup database for ``csv_path`` to ``db_path``."""
    normalize, split, display_name = _helpers()
    db_path.parent.mkdir(parents=True, exist_ok=True)
    partial = db_path.with_name(f"{db_path.name}.{os.getpid()}.partial")
    partial.unlink(missing_ok=True)
    conn = sqlite3.connect(partial)
    try:
        conn.executescript(f"""
            PRAGMA journal_mode = OFF;
            PRAGMA synchronous = OFF;
            CREATE TABLE meta (name TEXT PRIMARY KEY, value TEXT);
            CREATE TABLE refs (id INTEGER PRIMARY KEY, {", ".join(FIELDS)}, display_label TEXT);
            CREATE TABLE accessions (key TEXT PRIMARY KEY, ref_id INTEGER) WITHOUT ROWID;
            CREATE TABLE names (key TEXT, ref_id INTEGER, flags INTEGER, PRIMARY KEY (key, ref_id)) WITHOUT ROWID;
        """)
        ref_id = 0
        for chunk in pd.read_csv(csv_path, dtype=str, usecols=lambda c: c in FIELDS, chunksize=20000):
            chunk = chunk.reindex(columns=list(FIELDS)).fillna("")
            refs, accessions, names = [], [], {}
            for record in chunk.itertuples(index=False, name=None):
                ref_id += 1
                ref = dict(zip(FIELDS, record))
                accession = ref["accession"].strip()
                refs.append((ref_id, *record, display_name(ref["wikipedia_id"] or ref["name"] or accession)))
                for candidate in [accession, *split(ref["secondary_accessions"])]:
                    key = normalize(candidate)
                    if key:
                        accessions.append((key, ref_id))
                keyed = {}
                general = [ref["name"], ref["wikipedia_id"], *split(ref["synonyms"]),
                           ref["chebi_id"], ref["pubchem_compound_id"], ref["drugbank_id"], ref["foodb_id"]]
                for flag, values in ((GENERAL, general), (KEGG, split(ref["kegg_id"])), (WIKIPATHWAYS, split(ref["wikipedia_id"]))):
                    for value in values:
                        key = normalize(value)
                        if key:
                            keyed[key] = keyed.get(key, 0) | flag
                for key, flags in keyed.items():
                    names[(key, ref_id)] = flags
            conn.executemany(f"INSERT INTO refs VALUES ({', '.join('?' * (len(FIELDS) + 2))})", refs)
            # The first row to claim an accession keeps it, as the in-memory map did.
            conn.executemany("INSERT OR IGNORE INTO accessions VALUES (?, ?)", accessions)
            conn.executemany("INSERT INTO names VALUES (?, ?, ?)", [(k, r, f) for (k, r), f in names.items()])
        conn.execute("INSERT INTO meta VALUES ('signature', ?)", (_csv_signature(csv_path),))
        conn.commit()
        conn.execute("VACUUM")
    finally:
        conn.close()
    os.replace(partial, db_path)


class HmdbStore:
    """Read-only lookups against one built database."""

    def __init__(self, db_path: Path):
        self._conn = sqlite3.connect(f"file:{db_path.as_posix()}?mode=ro", uri=True, check_same_thread=False)
        self._lock = threading.Lock()

    def _ref(self, row):
        return dict(zip(FIELDS, row[1:-1])), row[-1]

    def reference(self, key):
        with self._lock:
            row = self._conn.execute(
                "SELECT refs.* FROM accessions JOIN refs ON refs.id = accessions.ref_id WHERE accessions.key = ?", (key,)
            ).fetchone()
        return self._ref(row)[0] if row else None

    def match(self, key, mask):
        # Earliest row wins, except that a row with a display label beats an earlier one without.
        with self._lock:
            row = self._conn.execute(
                "SELECT refs.* FROM names JOIN refs ON refs.id = names.ref_id "
                "WHERE names.key = ? AND (names.flags & ?) != 0 "
                "ORDER BY refs.display_label = '', refs.id LIMIT 1", (key, mask)
            ).fetchone()
        if not row:
            return None
        ref, display_label = self._ref(row)
        return {"hmdb_id": ref["accession"].strip(), "display_label": display_label, "reference": ref, "row_map": {}}


class AccessionLookup:
    """HMDB accession (or secondary accession) -> reference fields."""

    def __init__(self, store: HmdbStore):
        self._store = store

    def get(self, key, default=None):
        found = self._store.reference(key) if key else None
        return found if found is not None else default

    def __contains__(self, key):
        return self.get(key) is not None


class NameIndex:
    """Normalized metabolite name or ID -> match payload, for one pathway source."""

    def __init__(self, store: HmdbStore, source: str):
        self._store = store
        self._mask = SOURCE_MASKS.get(source, GENERAL)

    def get(self, key, default=None):
        found = self._store.match(key, self._mask) if key else None
        return found if found is not None else default

    def __contains__(self, key):
        return self.get(key) is not None


def open_store(csv_path: Path) -> HmdbStore:
    """Open the lookup database for ``csv_path``, building it first if needed."""
    signature = _csv_signature(csv_path)
    with _build_lock:
        candidates = list(_db_candidates(csv_path))
        for db_path in candidates:
            if _is_current(db_path, signature):
                return HmdbStore(db_path)
        error = None
        for db_path in candidates:
            try:
                build(csv_path, db_path)
                return HmdbStore(db_path)
            except OSError as exc:
                error = exc
        raise error


if __name__ == "__main__":
    from MapKinase_WebApp.m4_json import HMDB_METABOLITES_PARSED_FILE
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else HMDB_METABOLITES_PARSED_FILE
    open_store(target)
    print(f"HMDB lookup ready for {target}")
