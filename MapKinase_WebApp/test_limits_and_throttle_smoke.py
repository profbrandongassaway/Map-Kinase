import os
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple

ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from MapKinase_WebApp.m1_file_processor import validate_uploaded_file
from MapKinase_WebApp.mk_security_limits import (
    MAX_RUNS_PER_MINUTE,
    MAX_TOTAL_UPLOAD_SIZE_BYTES,
    MAX_TOTAL_UPLOAD_SIZE_MB,
    MAX_UPLOAD_SIZE_BYTES,
    MAX_UPLOAD_SIZE_MB,
    MIN_SECONDS_BETWEEN_RUNS,
    evaluate_run_throttle,
    validate_total_upload_size,
)


def _make_upload_file(content: bytes, suffix: str, name: str) -> Dict[str, Any]:
    tmp = tempfile.NamedTemporaryFile(delete=False, suffix=suffix)
    try:
        tmp.write(content)
        tmp.flush()
    finally:
        tmp.close()
    return {"name": name, "datapath": tmp.name}


def _cleanup(paths: Iterable[str]) -> None:
    for p in paths:
        cleaned = str(p or "").strip()
        if cleaned and os.path.exists(cleaned):
            os.remove(cleaned)


def _assert_case(name: str, passed: bool) -> None:
    if not passed:
        raise AssertionError(f"FAILED: {name}")
    print(f"PASS: {name}")


def _guarded_run_writes_output(
    *,
    output_path: Path,
    total_size_ok: bool,
    throttle_ok: bool,
) -> bool:
    if not total_size_ok:
        return False
    if not throttle_ok:
        return False
    output_path.write_text("generated", encoding="utf-8")
    return True


def main() -> None:
    temp_paths: List[str] = []
    try:
        # 1) file below per-file max accepted
        small_upload = _make_upload_file(
            b"Uniprot Id,Gene Symbol,C: A\nP12345,GENE1,1.0\n",
            ".csv",
            "small.csv",
        )
        temp_paths.append(small_upload["datapath"])
        small_result = validate_uploaded_file(small_upload, expected_role="protein", session_id="test-session")
        _assert_case("file below per-file max is accepted", small_result.valid)

        # 2) file above per-file max rejected before parsing gate
        oversized_payload = b"A" * (MAX_UPLOAD_SIZE_BYTES + 1)
        oversized_upload = _make_upload_file(oversized_payload, ".csv", "too_big.csv")
        temp_paths.append(oversized_upload["datapath"])
        oversized_result = validate_uploaded_file(oversized_upload, expected_role="protein", session_id="test-session")
        _assert_case("file above per-file max is rejected", not oversized_result.valid)
        _assert_case(
            "oversized rejection message references configured per-file max",
            f"{MAX_UPLOAD_SIZE_MB} MB" in oversized_result.user_message,
        )

        # 3) combined upload size validation below/above total max
        one = _make_upload_file(b"x" * (MAX_TOTAL_UPLOAD_SIZE_BYTES // 3), ".csv", "one.csv")
        two = _make_upload_file(b"y" * (MAX_TOTAL_UPLOAD_SIZE_BYTES // 3), ".csv", "two.csv")
        temp_paths.extend([one["datapath"], two["datapath"]])
        ok_total, total_bytes = validate_total_upload_size([one["datapath"], two["datapath"]])
        _assert_case("combined upload size below total max is accepted", bool(ok_total) and total_bytes is not None)

        three = _make_upload_file(b"z" * (MAX_TOTAL_UPLOAD_SIZE_BYTES + 1), ".csv", "three.csv")
        temp_paths.append(three["datapath"])
        bad_total, bad_total_bytes = validate_total_upload_size([three["datapath"]])
        _assert_case("combined upload size above total max is rejected", (not bad_total) and bad_total_bytes is not None)

        # 4) repeated runs within minimum interval rejected
        attempts: List[float] = []
        allow1, msg1, attempts = evaluate_run_throttle(
            now_monotonic=1000.0,
            last_accepted_run_monotonic=None,
            prior_attempt_times_monotonic=attempts,
            min_seconds_between_runs=MIN_SECONDS_BETWEEN_RUNS,
            max_runs_per_minute=MAX_RUNS_PER_MINUTE,
        )
        _assert_case("first run attempt is allowed", allow1 and msg1 == "")
        last_accepted = 1000.0
        allow2, msg2, attempts = evaluate_run_throttle(
            now_monotonic=1000.0 + max(MIN_SECONDS_BETWEEN_RUNS - 1, 0),
            last_accepted_run_monotonic=last_accepted,
            prior_attempt_times_monotonic=attempts,
            min_seconds_between_runs=MIN_SECONDS_BETWEEN_RUNS,
            max_runs_per_minute=MAX_RUNS_PER_MINUTE,
        )
        _assert_case("repeated run within minimum interval is rejected", (not allow2) and ("Please wait" in msg2))

        # 5) more than max runs per minute rejected (using synthetic 1s spacing)
        rolling_attempts: List[float] = []
        last_accept = None
        allowed_until_limit = True
        for idx in range(MAX_RUNS_PER_MINUTE):
            now = 2000.0 + float(idx)
            allowed, _msg, rolling_attempts = evaluate_run_throttle(
                now_monotonic=now,
                last_accepted_run_monotonic=last_accept,
                prior_attempt_times_monotonic=rolling_attempts,
                min_seconds_between_runs=1,
                max_runs_per_minute=MAX_RUNS_PER_MINUTE,
            )
            allowed_until_limit = allowed_until_limit and allowed
            if allowed:
                last_accept = now
        _assert_case("runs up to max per minute are allowed", allowed_until_limit)
        allowed_over, msg_over, rolling_attempts = evaluate_run_throttle(
            now_monotonic=2000.0 + float(MAX_RUNS_PER_MINUTE),
            last_accepted_run_monotonic=last_accept,
            prior_attempt_times_monotonic=rolling_attempts,
            min_seconds_between_runs=1,
            max_runs_per_minute=MAX_RUNS_PER_MINUTE,
        )
        _assert_case("more than max runs per minute is rejected", (not allowed_over) and ("Too many analysis runs" in msg_over))

        # 6) run allowed again after throttle window passes
        allowed_after_window, msg_after_window, rolling_attempts = evaluate_run_throttle(
            now_monotonic=2101.0,
            last_accepted_run_monotonic=last_accept,
            prior_attempt_times_monotonic=rolling_attempts,
            min_seconds_between_runs=1,
            max_runs_per_minute=MAX_RUNS_PER_MINUTE,
        )
        _assert_case("run allowed again after throttle window passes", allowed_after_window and msg_after_window == "")

        # 7) rejected runs do not generate JSON/cache outputs (guard simulation)
        temp_dir = Path(tempfile.mkdtemp(prefix="mk_guard_test_"))
        output_json = temp_dir / "preview.json"
        ran = _guarded_run_writes_output(output_path=output_json, total_size_ok=False, throttle_ok=True)
        _assert_case("rejected total-size run does not generate JSON/cache output", (not ran) and (not output_json.exists()))
        ran = _guarded_run_writes_output(output_path=output_json, total_size_ok=True, throttle_ok=False)
        _assert_case("throttled run does not generate JSON/cache output", (not ran) and (not output_json.exists()))
        _cleanup([str(output_json)])
        try:
            temp_dir.rmdir()
        except OSError:
            pass

        print(
            f"Configured defaults: per-file={MAX_UPLOAD_SIZE_MB} MB, "
            f"per-run-total={MAX_TOTAL_UPLOAD_SIZE_MB} MB, "
            f"min-seconds-between-runs={MIN_SECONDS_BETWEEN_RUNS}, "
            f"max-runs-per-minute={MAX_RUNS_PER_MINUTE}"
        )
    finally:
        _cleanup(temp_paths)


if __name__ == "__main__":
    main()
