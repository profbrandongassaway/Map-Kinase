import os
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict

ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.m1_file_processor import validate_protein_file, validate_ptm_file, validate_uploaded_file


def _make_upload_file(content: bytes, suffix: str, name: str) -> Dict[str, Any]:
    tmp = tempfile.NamedTemporaryFile(delete=False, suffix=suffix)
    try:
        tmp.write(content)
        tmp.flush()
    finally:
        tmp.close()
    return {"name": name, "datapath": tmp.name}


def _cleanup(upload: Dict[str, Any]) -> None:
    path = str(upload.get("datapath") or "")
    if path and os.path.exists(path):
        os.remove(path)


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def main() -> None:
    uploads = []
    try:
        uploads.append(
            (
                "valid .csv accepted",
                _make_upload_file(
                    b"Uniprot Id,Gene Symbol,C: A\nP12345,GENE1,1.2\n",
                    ".csv",
                    "protein.csv",
                ),
                "protein",
                True,
            )
        )
        uploads.append(
            (
                "valid .tsv accepted",
                _make_upload_file(
                    b"Uniprot Id\tSite Position\tC: A\nP12345\t120\t2.3\n",
                    ".tsv",
                    "ptm.tsv",
                ),
                "ptm",
                True,
            )
        )
        uploads.append(
            (
                "valid tab-delimited .txt accepted",
                _make_upload_file(
                    b"HMDB_ID\tC: A\nHMDB00001\t3.1\n",
                    ".txt",
                    "metabolite.txt",
                ),
                "metabolite",
                True,
            )
        )
        uploads.append(
            (
                "protein arbitrary identifier headers accepted",
                _make_upload_file(
                    b"Protein Key,Display Name,C: A\nP12345,GENE1,1.2\n",
                    ".csv",
                    "protein_custom_headers.csv",
                ),
                "protein",
                True,
            )
        )
        uploads.append(
            (
                "ptm arbitrary identifier headers accepted",
                _make_upload_file(
                    b"Protein Key\tResidue\tC: A\nP12345\t120\t2.3\n",
                    ".tsv",
                    "ptm_custom_headers.tsv",
                ),
                "ptm",
                True,
            )
        )
        uploads.append(
            (
                "metabolite arbitrary identifier header accepted",
                _make_upload_file(
                    b"Metabolite Key\tC: A\nHMDB00001\t3.1\n",
                    ".txt",
                    "metabolite_custom_header.txt",
                ),
                "metabolite",
                True,
            )
        )
        uploads.append(
            (
                ".exe rejected",
                _make_upload_file(
                    b"Uniprot Id,Gene Symbol,C: A\nP12345,GENE1,1.2\n",
                    ".exe",
                    "payload.exe",
                ),
                "protein",
                False,
            )
        )
        uploads.append(
            (
                ".csv.exe rejected",
                _make_upload_file(
                    b"Uniprot Id,Gene Symbol,C: A\nP12345,GENE1,1.2\n",
                    ".exe",
                    "data.csv.exe",
                ),
                "protein",
                False,
            )
        )
        uploads.append(
            (
                "file with null bytes rejected",
                _make_upload_file(
                    b"Uniprot Id,Gene Symbol,C: A\nP12345,GENE1,1.2\x00\x01\n",
                    ".csv",
                    "nullbytes.csv",
                ),
                "protein",
                False,
            )
        )
        uploads.append(
            (
                "binary file renamed to .csv rejected",
                _make_upload_file(
                    bytes([120, 3, 255, 0, 76, 12, 150, 44, 33]),
                    ".csv",
                    "binary.csv",
                ),
                "protein",
                False,
            )
        )
        uploads.append(
            (
                "path traversal filename rejected",
                _make_upload_file(
                    b"Uniprot Id,Gene Symbol,C: A\nP12345,GENE1,1.2\n",
                    ".csv",
                    "../escape.csv",
                ),
                "protein",
                False,
            )
        )
        uploads.append(
            (
                "malformed/non-tabular text rejected",
                _make_upload_file(
                    b"This is plain text and not a delimited table.\nJust another sentence.\n",
                    ".txt",
                    "notes.txt",
                ),
                "protein",
                False,
            )
        )
        uploads.append(
            (
                ".json rejected for analysis dataset upload",
                _make_upload_file(
                    b"{\"schema_version\":1}",
                    ".json",
                    "protein.json",
                ),
                "protein",
                False,
            )
        )
        uploads.append(
            (
                ".json accepted for custom pathway import gate",
                _make_upload_file(
                    b"{\"schema_version\":1,\"pathway_id\":\"Custom\",\"pathway_source\":\"custom\"}",
                    ".json",
                    "custom_pathway.json",
                ),
                "custom_pathway",
                True,
            )
        )

        for case_name, file_info, role, should_pass in uploads:
            result = validate_uploaded_file(file_info, expected_role=role)
            _assert_case(case_name, bool(result.valid) == should_pass)

        formula_upload = _make_upload_file(
            b"Uniprot Id,Gene Symbol,C: A,T: Notes\nP12345,GENE1,=2+2,@SUM(A1:A2)\n",
            ".csv",
            "formula_like.csv",
        )
        uploads.append(("formula-like data parsed as plain text", formula_upload, "protein", True))
        formula_gate = validate_uploaded_file(formula_upload, expected_role="protein")
        _assert_case("formula-like data passes upload gate", formula_gate.valid)
        formula_parse = validate_protein_file(formula_gate.datapath)
        _assert_case("formula-like comparison is treated as data (not evaluated)", not formula_parse.valid)
        _assert_case(
            "formula-like comparison remains literal text in validation error",
            any("=2+2" in str(err) for err in (formula_parse.errors or [])),
        )

        scriptish_upload = _make_upload_file(
            b"Uniprot Id,Gene Symbol,C: A,T: Notes\nP67890,GENE2,1.0,__import__('os').system('echo bad')\n",
            ".csv",
            "script_like.csv",
        )
        uploads.append(("python-like cell parsed as data", scriptish_upload, "protein", True))
        scriptish_gate = validate_uploaded_file(scriptish_upload, expected_role="protein")
        _assert_case("python-like data passes upload gate", scriptish_gate.valid)
        scriptish_parse = validate_protein_file(scriptish_gate.datapath)
        _assert_case("python-like tooltip data parses without execution", scriptish_parse.valid)

        custom_protein_upload = _make_upload_file(
            b"Protein Key,Display Name,C: A\nP24680,MAPK1,1.0\n",
            ".csv",
            "protein_parse_custom_headers.csv",
        )
        uploads.append(("protein parser accepts arbitrary identifier headers", custom_protein_upload, "protein", True))
        custom_protein_parse = validate_protein_file(custom_protein_upload["datapath"])
        _assert_case("protein parser accepts arbitrary identifier headers", custom_protein_parse.valid)

        custom_ptm_upload = _make_upload_file(
            b"Protein Key\tResidue\tC: A\nP24680\t185\t1.0\n",
            ".tsv",
            "ptm_parse_custom_headers.tsv",
        )
        uploads.append(("ptm parser accepts arbitrary identifier headers", custom_ptm_upload, "ptm", True))
        custom_ptm_parse = validate_ptm_file(custom_ptm_upload["datapath"], ["C: A"])
        _assert_case("ptm parser accepts arbitrary identifier headers", custom_ptm_parse.valid)
    finally:
        for _case_name, file_info, _role, _should_pass in uploads:
            _cleanup(file_info)


if __name__ == "__main__":
    main()
