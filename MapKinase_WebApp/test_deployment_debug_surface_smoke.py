import os
import sys
from contextlib import contextmanager
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


def _assert_case(name: str, condition: bool) -> None:
    if condition:
        print(f"PASS: {name}")
        return
    print(f"FAIL: {name}")
    raise SystemExit(1)


@contextmanager
def _temp_env(overrides: dict[str, str | None]):
    old_values = {key: os.environ.get(key) for key in overrides}
    try:
        for key, value in overrides.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        yield
    finally:
        for key, old_value in old_values.items():
            if old_value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = old_value


def main() -> None:
    m5_source = (SCRIPT_DIR / "m5_main_ui.py").read_text(encoding="utf-8")
    auth_source = (SCRIPT_DIR / "auth_gate.py").read_text(encoding="utf-8")
    readme_source = (REPO_ROOT / "README.md").read_text(encoding="utf-8")

    _assert_case(
        "hardcoded login credentials are removed",
        "DEFAULT_LOGIN_USERNAME" not in auth_source
        and "DEFAULT_LOGIN_PASSWORD" not in auth_source
        and "gassawaylab" not in readme_source
        and "Qs1xULa5XCrB" not in readme_source,
    )

    from MapKinase_WebApp.auth_gate import login_enabled

    with _temp_env({"MAPKINASE_ENABLE_LOGIN": None}):
        _assert_case("login gate defaults to disabled", login_enabled() is False)
    with _temp_env({"MAPKINASE_ENABLE_LOGIN": "1"}):
        _assert_case("login gate can be explicitly enabled", login_enabled() is True)

    _assert_case(
        "debug UI is gated by production mode-aware environment flag",
        'DEBUG_UI_ENABLED = env_truthy("MAPKINASE_ENABLE_DEBUG_UI", default=not IS_PRODUCTION_MODE)' in m5_source,
    )
    _assert_case(
        "debug export is blocked unless explicitly enabled",
        "window.MAPKINASE_DEBUG_EXPORTS !== true" in m5_source
        and "MAPKINASE_ENABLE_DEBUG_EXPORT" in m5_source,
    )
    _assert_case(
        "debug mode is forced off when debug UI is disabled",
        "if DEBUG_UI_ENABLED:" in m5_source and 'overrides["debug_mode"] = False' in m5_source,
    )
    _assert_case(
        "app debug mode is not enabled by default in production",
        'debug=(not IS_PRODUCTION_MODE and env_truthy("MAPKINASE_APP_DEBUG", False))' in m5_source,
    )
    _assert_case(
        "no direct arbitrary file serving helpers are used",
        "FileResponse" not in m5_source and "send_file" not in m5_source,
    )
    _assert_case(
        "download handlers are limited to controlled JSON/sample outputs",
        "@render.download(filename=f\"{prefix}_pathway.json\")" in m5_source
        and "@render.download(filename=f\"{prefix}_custom_pathway.json\")" in m5_source
        and "@render.download(filename=TERMINAL_LOG_FILE)" not in m5_source
        and "@render.download(filename='m5_terminal_output.txt')" not in m5_source,
    )

    print("PASS: deployment debug/admin surface smoke checks passed")


if __name__ == "__main__":
    main()
