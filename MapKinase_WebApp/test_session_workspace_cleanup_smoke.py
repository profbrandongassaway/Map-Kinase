import os
import re
import shutil
import sys
import tempfile
import time
import uuid
from pathlib import Path
from typing import Any, Dict

ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.m1_file_processor import validate_uploaded_file
from MapKinase_WebApp.mk_session_workspace import (
    SESSION_TMP_ROOT,
    cleanup_old_session_workspaces,
    cleanup_session_workspace,
    get_session_workspace,
    safe_session_path,
    safely_delete_temp_file,
)


class _DummySession:
    def __init__(self, session_id: str) -> None:
        self.id = session_id


def _make_upload_file(content: bytes, suffix: str, name: str) -> Dict[str, Any]:
    tmp = tempfile.NamedTemporaryFile(delete=False, suffix=suffix)
    try:
        tmp.write(content)
        tmp.flush()
    finally:
        tmp.close()
    return {"name": name, "datapath": tmp.name}


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def _cleanup_upload(upload: Dict[str, Any]) -> None:
    path = str(upload.get("datapath") or "").strip()
    if path and os.path.exists(path):
        os.remove(path)


def main() -> None:
    forbidden_tokens = {"www", "static", "public", "jsonfiles", "cache", "stored_pathways", "output"}
    upload_refs: list[Dict[str, Any]] = []
    external_tmp_dir: Path | None = None

    session = _DummySession(f"cleanup-smoke-{uuid.uuid4().hex}")
    workspace = get_session_workspace(session)
    try:
        workspace_parts = {part.lower() for part in workspace.parts}

        _assert_case("session workspace created", workspace.exists() and workspace.is_dir())
        _assert_case("session workspace is outside public/static/cache-like directories", not bool(workspace_parts & forbidden_tokens))

        preview_path = safe_session_path(session, "latest_preview.json")
        preview_path.write_text("{}", encoding="utf-8")
        _assert_case("session preview path stays inside session workspace", preview_path.exists() and workspace in preview_path.parents)
        _assert_case("session preview path is not JSONfiles/latest_preview.json", "jsonfiles" not in str(preview_path).lower())

        valid_upload = _make_upload_file(
            b"Uniprot Id,Gene Symbol,C: A\nP12345,GENE1,1.0\n",
            ".csv",
            "protein.csv",
        )
        upload_refs.append(valid_upload)
        valid_result = validate_uploaded_file(valid_upload, expected_role="protein", session_id="smoke-session")
        _assert_case("valid upload passes validation", valid_result.valid)
        with open(valid_result.datapath, "r", encoding="utf-8", errors="replace") as fh:
            _ = fh.read()
        deleted_valid = safely_delete_temp_file(valid_result.datapath, reason="smoke parsed")
        _assert_case("uploaded temp file deleted after parse", deleted_valid and (not Path(valid_result.datapath).exists()))

        invalid_upload = _make_upload_file(
            b"print('not a dataset')\n",
            ".exe",
            "payload.exe",
        )
        upload_refs.append(invalid_upload)
        invalid_result = validate_uploaded_file(invalid_upload, expected_role="protein", session_id="smoke-session")
        _assert_case("invalid upload rejected", not invalid_result.valid)
        deleted_invalid = safely_delete_temp_file(invalid_result.datapath, reason="smoke rejected")
        _assert_case("invalid upload temp file deleted after rejection", deleted_invalid and (not Path(invalid_result.datapath).exists()))

        m5_source = (ROOT_DIR / "MapKinase_WebApp" / "m5_main_ui.py").read_text(encoding="utf-8")
        m7_source = (ROOT_DIR / "MapKinase_WebApp" / "m7_cst_viewer.py").read_text(encoding="utf-8")
        _assert_case(
            "latest preview is session-scoped (no shared JSONfiles path write)",
            "safe_session_path(session, SESSION_PREVIEW_FILENAME)" in m5_source and "JSONfiles/latest_preview.json" not in m5_source,
        )
        _assert_case(
            "user-derived global catalog uses in-memory/session flow",
            (
                "build_global_protein_catalog(" in m5_source
                or re.search(r"asyncio\.to_thread\(\s*build_global_protein_catalog\s*,", m5_source) is not None
            ) and "ensure_global_protein_catalog(force=True" not in m5_source,
        )

        debug_file = safe_session_path(session, "debug/user_protein_dataset_debug.txt")
        debug_file.write_text("{}", encoding="utf-8")
        cleanup_ok = cleanup_session_workspace(session)
        _assert_case("cleanup_session_workspace deletes the full session workspace", cleanup_ok and (not workspace.exists()))

        stale_workspace = SESSION_TMP_ROOT / f"stale_{uuid.uuid4().hex}"
        stale_workspace.mkdir(parents=True, exist_ok=False)
        (stale_workspace / "marker.txt").write_text("old", encoding="utf-8")
        old_ts = time.time() - (3 * 3600)
        os.utime(stale_workspace, (old_ts, old_ts))
        os.utime(stale_workspace / "marker.txt", (old_ts, old_ts))
        _ = cleanup_old_session_workspaces(max_age_hours=1)
        _assert_case("TTL cleanup removes old session workspaces", not stale_workspace.exists())

        external_tmp_dir = Path(tempfile.mkdtemp(prefix="mk_reference_cache_"))
        sentinel = external_tmp_dir / "reference_cache.json"
        sentinel.write_text("{}", encoding="utf-8")
        session_two = _DummySession(f"cleanup-smoke-two-{uuid.uuid4().hex}")
        _ = get_session_workspace(session_two)
        _ = cleanup_session_workspace(session_two)
        _assert_case("session cleanup does not delete reference/cache files outside session root", sentinel.exists())

        _assert_case(
            "debug file output is disabled by default and session-scoped when enabled",
            'DEBUG_FILE_OUTPUT_ENABLED = _env_var_truthy("MAPKINASE_DEBUG_FILE_OUTPUT", False)' in m5_source
            and 'safe_session_path(session, f"debug/{Path(filename).name}")' in m5_source,
        )
        _assert_case(
            "persistent CST sidecar save is disabled by default",
            'PERSISTENT_CST_SAVE_ENABLED = _env_var_truthy("MAPKINASE_ENABLE_PERSISTENT_CST_SAVE", False)' in m5_source
            and 'if not PERSISTENT_CST_SAVE_ENABLED:' in m5_source,
        )
        _assert_case(
            "CST save sidecar path is session-scoped when enabled",
            "cst_overlay_state/" in m5_source
            and "state_file_path=session_state_path" in m5_source
            and "overlay_state_path=session_state_path" in m5_source,
        )
        _assert_case(
            "CST save input does not trust client file_path values",
            'payload.get("file_path")' not in m5_source
            and "_resolve_cst_catalog_entry(pathway_id)" in m5_source,
        )
        _assert_case(
            "CST payload/JS do not expose internal CST file paths to the browser",
            'file_path: {json.dumps(str(info.get("file_path") or ""))}' not in m7_source
            and m7_source.count('"file_path": str(file_path),') == 1,
        )
        _assert_case(
            "custom pathway export does not depend on shared JSONfiles export files",
            "custom_pathway_export.json" not in m5_source,
        )
        _assert_case(
            "download endpoints use controlled handlers instead of arbitrary server file responses",
            "FileResponse" not in m5_source
            and "send_file" not in m5_source
            and "@render.download(filename=f\"{prefix}_pathway.json\")" in m5_source
            and "@render.download(filename=f\"{prefix}_custom_pathway.json\")" in m5_source,
        )
    finally:
        _ = cleanup_session_workspace(session)
        if external_tmp_dir is not None and external_tmp_dir.exists():
            shutil.rmtree(external_tmp_dir, ignore_errors=True)
        for upload in upload_refs:
            _cleanup_upload(upload)


if __name__ == "__main__":
    main()
