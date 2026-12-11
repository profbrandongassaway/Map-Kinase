"""Give memory the app has freed back to the system (Linux only).

The server allows 512 MB. After a big job (enrichment, sending a large pathway page)
Python frees the memory but the C allocator keeps it, so the container still counts
it. The Docker image runs with PYTHONMALLOC=malloc, which sends Python's own small
objects through that allocator too, and glibc's malloc_trim then returns the free
pages. Elsewhere (Windows, macOS, tests) every call here does nothing.
"""

from __future__ import annotations

import ctypes
import ctypes.util
import gc
import sys
import threading

_INTERVAL_SECONDS = 10.0
_started = False
_start_lock = threading.Lock()


def _load_trim():
    if not sys.platform.startswith("linux"):
        return None
    try:
        libc = ctypes.CDLL(ctypes.util.find_library("c") or "libc.so.6")
        trim = libc.malloc_trim
    except (OSError, AttributeError):
        return None
    trim.argtypes = [ctypes.c_size_t]
    trim.restype = ctypes.c_int
    return trim


_malloc_trim = _load_trim()


def release(collect: bool = False) -> None:
    """Return freed memory to the system; with collect, run the garbage collector first."""
    if _malloc_trim is None:
        return
    if collect:
        gc.collect()
    try:
        _malloc_trim(0)
    except Exception:
        pass


def _loop() -> None:
    stop = threading.Event()
    while not stop.wait(_INTERVAL_SECONDS):
        release()


def start() -> None:
    """Start the background thread that releases memory every few seconds (once)."""
    global _started
    if _malloc_trim is None:
        return
    with _start_lock:
        if _started:
            return
        _started = True
    threading.Thread(target=_loop, name="memory-release", daemon=True).start()
