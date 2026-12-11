"""TEMPORARY server diagnostics: live memory and recent errors at an unlisted address.

Added to find why the BYU dev server crashes on Aldehoff / Web Pathways, where
nobody on the team can read the pod's logs or status. Remove this module and
its two routes in m5_main_ui.py once the cause is known; do not ship it to
production.

Every second it records the container's memory as Linux reports it (the cgroup
the 512 Mi limit applies to) and this process's memory, keeping 10 minutes.
It also keeps recent output lines that mention warnings or errors, and any
uncaught exception. The page polls once a second and keeps its own copy of
the readings, so after a crash it still shows memory up to the last second
and then reports the restart (uptime reset).
"""

from __future__ import annotations

import html
import io
import logging
import os
import re
import sys
import threading
import time
import traceback
from collections import deque
from pathlib import Path

from starlette.requests import Request
from starlette.responses import HTMLResponse, JSONResponse
from starlette.routing import Route

PATH = "/diag-75f61b589a4e0931"
SAMPLE_SECONDS = 1.0
HISTORY = 600

_started = time.time()
_samples: deque = deque(maxlen=HISTORY)
_messages: deque = deque(maxlen=200)
_lock = threading.Lock()
_running = False
_INTERESTING = re.compile(r"warn|error|traceback|exception|killed|failed|memory", re.IGNORECASE)


def _read(path: str) -> str | None:
    try:
        return Path(path).read_text().strip()
    except OSError:
        return None


def _int(value: str | None) -> int | None:
    try:
        return int(value) if value not in (None, "", "max") else None
    except ValueError:
        return None


def _keyed(text: str | None) -> dict:
    out = {}
    for line in (text or "").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].isdigit():
            out[parts[0]] = int(parts[1])
    return out


def _container_memory() -> dict:
    """The cgroup's view: what the 512 Mi limit is enforced against."""
    if Path("/sys/fs/cgroup/memory.current").exists():  # cgroup v2
        stat = _keyed(_read("/sys/fs/cgroup/memory.stat"))
        events = _keyed(_read("/sys/fs/cgroup/memory.events"))
        return {
            "cgroup": "v2",
            "current": _int(_read("/sys/fs/cgroup/memory.current")),
            "limit": _int(_read("/sys/fs/cgroup/memory.max")),
            "peak": _int(_read("/sys/fs/cgroup/memory.peak")),
            "anon": stat.get("anon"),
            "file_cache": stat.get("file"),
            "oom_events": events.get("oom"),
            "oom_kills": events.get("oom_kill"),
        }
    base = "/sys/fs/cgroup/memory/"
    if Path(base + "memory.usage_in_bytes").exists():  # cgroup v1
        stat = _keyed(_read(base + "memory.stat"))
        oom = _keyed(_read(base + "memory.oom_control"))
        return {
            "cgroup": "v1",
            "current": _int(_read(base + "memory.usage_in_bytes")),
            "limit": _int(_read(base + "memory.limit_in_bytes")),
            "peak": _int(_read(base + "memory.max_usage_in_bytes")),
            "anon": stat.get("rss"),
            "file_cache": stat.get("cache"),
            "oom_events": _int(_read(base + "memory.failcnt")),
            "oom_kills": oom.get("oom_kill"),
        }
    return {"cgroup": None}


def _process_memory() -> dict:
    status = _read("/proc/self/status")
    if status:
        fields = {}
        for line in status.splitlines():
            name, _, rest = line.partition(":")
            if name in ("VmRSS", "VmHWM") and rest.split():
                fields[name] = int(rest.split()[0]) * 1024
        return {"rss": fields.get("VmRSS"), "rss_peak": fields.get("VmHWM")}
    if os.name == "nt":  # local testing on Windows
        import ctypes
        import ctypes.wintypes as w

        class Counters(ctypes.Structure):
            _fields_ = [("cb", w.DWORD), ("faults", w.DWORD)] + [
                (name, ctypes.c_size_t) for name in ("peak", "ws", "a", "b", "c", "d", "pagefile", "peak_pagefile")]

        counters = Counters()
        counters.cb = ctypes.sizeof(counters)
        kernel32 = ctypes.WinDLL("kernel32")
        kernel32.GetCurrentProcess.restype = w.HANDLE
        psapi = ctypes.WinDLL("psapi")
        psapi.GetProcessMemoryInfo.argtypes = [w.HANDLE, ctypes.POINTER(Counters), w.DWORD]
        psapi.GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb)
        return {"rss": counters.ws, "rss_peak": counters.peak}
    return {}


def _sample() -> dict:
    return {"t": time.time(), **_container_memory(), **_process_memory(), "threads": threading.active_count()}


def _note(kind: str, text: str) -> None:
    text = text.rstrip()
    if text:
        with _lock:
            _messages.append({"t": time.time(), "kind": kind, "text": text[-2000:]})


class _Tee(io.TextIOBase):
    """Pass output through unchanged, keeping lines that look like warnings or errors."""

    def __init__(self, stream, kind: str):
        self._stream = stream
        self._kind = kind
        self._partial = ""

    def write(self, text):
        written = self._stream.write(text)
        try:
            self._partial += text
            *lines, self._partial = self._partial.split("\n")
            for line in lines:
                if _INTERESTING.search(line):
                    _note(self._kind, line)
            self._partial = self._partial[-4000:]
        except Exception:
            pass
        return written

    def flush(self):
        return self._stream.flush()

    # TextIOBase defines these itself, so __getattr__ would never forward them.
    @property
    def encoding(self):
        return getattr(self._stream, "encoding", None)

    @property
    def errors(self):
        return getattr(self._stream, "errors", None)

    def isatty(self):
        return self._stream.isatty()

    def fileno(self):
        return self._stream.fileno()

    def __getattr__(self, name):
        return getattr(self._stream, name)


class _Handler(logging.Handler):
    def emit(self, record):
        try:
            text = self.format(record)
            if record.exc_info:
                text += "\n" + "".join(traceback.format_exception(*record.exc_info))
            _note("log " + record.levelname.lower(), text)
        except Exception:
            pass


def _sampler() -> None:
    while True:
        try:
            sample = _sample()
            with _lock:
                _samples.append(sample)
        except Exception as exc:
            _note("diagnostics", f"sampling failed: {exc}")
        time.sleep(SAMPLE_SECONDS)


def start() -> None:
    """Begin sampling and capturing errors (idempotent)."""
    global _running
    if _running:
        return
    _running = True
    sys.stdout = _Tee(sys.stdout, "stdout")
    sys.stderr = _Tee(sys.stderr, "stderr")
    handler = _Handler(level=logging.WARNING)
    handler.setFormatter(logging.Formatter("%(name)s: %(message)s"))
    for name in ("", "uvicorn", "uvicorn.error", "shiny"):
        logging.getLogger(name).addHandler(handler)
    previous_hook = threading.excepthook

    def thread_hook(args):
        _note("uncaught (thread)", "".join(traceback.format_exception(args.exc_type, args.exc_value, args.exc_traceback)))
        previous_hook(args)

    threading.excepthook = thread_hook
    threading.Thread(target=_sampler, name="server-diagnostics", daemon=True).start()


async def _data(request: Request):
    with _lock:
        samples = list(_samples)
        messages = list(_messages)
    return JSONResponse({
        "pid": os.getpid(),
        "started": _started,
        "uptime": time.time() - _started,
        "now": time.time(),
        "latest": samples[-1] if samples else _sample(),
        "history": samples,
        "messages": messages,
    }, headers={"cache-control": "no-store"})


async def _page(request: Request):
    return HTMLResponse(_PAGE.replace("__DATA__", html.escape(PATH + "/data")), headers={"cache-control": "no-store"})


routes = [Route(PATH, _page), Route(PATH + "/", _page), Route(PATH + "/data", _data)]


_PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>Map-Kinase server diagnostics (temporary)</title>
<style>
 body { font: 14px/1.45 system-ui, sans-serif; margin: 24px; color: #1f2933; max-width: 1100px; }
 h1 { font-size: 20px; margin: 0 0 4px; } .muted { color: #616e7c; }
 .tiles { display: grid; grid-template-columns: repeat(auto-fill, minmax(170px, 1fr)); gap: 10px; margin: 16px 0; }
 .tile { border: 1px solid #d9e2ec; border-radius: 8px; padding: 10px 12px; }
 .tile b { display: block; font-size: 22px; } .tile span { color: #616e7c; font-size: 12px; }
 #status { padding: 10px 12px; border-radius: 8px; margin: 12px 0; font-weight: 600; }
 .ok { background: #e3f9e5; color: #0e5a1a; } .lost { background: #ffe3e3; color: #8a1c1c; } .restart { background: #fff3c4; color: #6b4e00; }
 svg { width: 100%; height: 260px; border: 1px solid #d9e2ec; border-radius: 8px; }
 #events div, #messages div { border-bottom: 1px solid #eef2f6; padding: 6px 0; white-space: pre-wrap; font-family: ui-monospace, monospace; font-size: 12px; }
 h2 { font-size: 16px; margin: 20px 0 6px; }
</style></head><body>
<h1>Map-Kinase server diagnostics</h1>
<div class="muted">Temporary page. Keep it open in one tab while reproducing the problem in another. Readings every second; this page keeps its own copy, so a crash still leaves the history on screen.</div>
<div id="status" class="ok">Connecting...</div>
<div class="tiles">
 <div class="tile"><span>Container memory now</span><b id="cur">-</b></div>
 <div class="tile"><span>Container limit</span><b id="lim">-</b></div>
 <div class="tile"><span>Highest seen by this page</span><b id="seen">-</b></div>
 <div class="tile"><span>Container peak (since start)</span><b id="peak">-</b></div>
 <div class="tile"><span>App process memory</span><b id="rss">-</b></div>
 <div class="tile"><span>Out-of-memory kills</span><b id="oom">-</b></div>
 <div class="tile"><span>App uptime</span><b id="up">-</b></div>
</div>
<svg id="chart" viewBox="0 0 1000 260" preserveAspectRatio="none" role="img" aria-label="Container memory over time"></svg>
<div class="muted">Blue: container memory. Red line: the limit. Grey bands: times the server did not answer.</div>
<h2>Events seen by this page</h2><div id="events" class="muted">None yet.</div>
<h2>Recent warnings and errors from the server</h2><div id="messages" class="muted">None yet.</div>
<script>
const URL_DATA = "__DATA__";
const MB = 1048576, points = [], events = [];
let lastStarted = null, lastOk = null, lost = false, seen = 0, limit = null;
const fmt = b => b == null ? "-" : (b / MB).toFixed(0) + " MB";
const clock = t => new Date(t * 1000).toLocaleTimeString();
function addEvent(text) { events.unshift(clock(Date.now() / 1000) + "  " + text); document.getElementById("events").innerHTML = events.map(e => "<div>" + e.replace(/</g, "&lt;") + "</div>").join(""); }
function draw() {
  const svg = document.getElementById("chart"); if (!points.length) return;
  const t0 = points[0].t, t1 = Math.max(points[points.length - 1].t, t0 + 60);
  const top = Math.max(limit || 0, ...points.map(p => p.v || 0)) * 1.1 || 1;
  const x = t => (t - t0) / (t1 - t0) * 1000, y = v => 250 - v / top * 240;
  let out = "";
  points.forEach((p, i) => { if (p.gap && i) out += `<rect x="${x(points[i-1].t)}" y="0" width="${Math.max(2, x(p.t) - x(points[i-1].t))}" height="260" fill="#e4e7eb"/>`; });
  if (limit) out += `<line x1="0" x2="1000" y1="${y(limit)}" y2="${y(limit)}" stroke="#d64545" stroke-width="2" stroke-dasharray="6 4"/>`;
  let segment = [];
  const flush = () => { if (segment.length) out += `<polyline fill="none" stroke="#2f6fde" stroke-width="2" points="${segment.join(" ")}"/>`; segment = []; };
  points.forEach(p => { if (p.gap) flush(); if (p.v != null) segment.push(x(p.t) + "," + y(p.v)); });
  flush();
  svg.innerHTML = out;
}
async function poll() {
  try {
    const r = await fetch(URL_DATA, {cache: "no-store"}); if (!r.ok) throw new Error("HTTP " + r.status);
    const d = await r.json(), s = d.latest;
    if (lastStarted !== null && d.started !== lastStarted) addEvent("Server RESTARTED (new process " + d.pid + "). Before that, the last reading was " + fmt(points.length ? points[points.length - 1].v : null) + ".");
    if (lost) addEvent("Server answering again after " + ((Date.now() / 1000) - lastOk).toFixed(0) + " s.");
    if (!points.length) (d.history || []).forEach(h => points.push({t: h.t, v: h.current ?? h.rss}));
    const v = s.current ?? s.rss; points.push({t: s.t, v, gap: lost});
    if (points.length > 3600) points.splice(0, points.length - 3600);
    lastStarted = d.started; lastOk = Date.now() / 1000; lost = false; limit = s.limit; seen = Math.max(seen, v || 0);
    document.getElementById("status").className = "ok";
    document.getElementById("status").textContent = "Connected. Process " + d.pid + ", " + (s.cgroup ? "cgroup " + s.cgroup : "no cgroup (local run)") + ", " + s.threads + " threads.";
    document.getElementById("cur").textContent = fmt(s.current ?? null);
    document.getElementById("lim").textContent = s.limit ? fmt(s.limit) : "none";
    document.getElementById("seen").textContent = fmt(seen);
    document.getElementById("peak").textContent = fmt(s.peak);
    document.getElementById("rss").textContent = fmt(s.rss) + (s.rss_peak ? " (peak " + fmt(s.rss_peak) + ")" : "");
    document.getElementById("oom").textContent = s.oom_kills ?? "-";
    document.getElementById("up").textContent = (d.uptime / 60).toFixed(1) + " min";
    document.getElementById("messages").innerHTML = d.messages.length ? d.messages.slice().reverse().map(m => "<div>" + clock(m.t) + "  [" + m.kind + "]  " + m.text.replace(/</g, "&lt;") + "</div>").join("") : "None yet.";
    draw();
  } catch (err) {
    if (!lost) addEvent("Server STOPPED answering (" + err.message + "). Last reading " + fmt(points.length ? points[points.length - 1].v : null) + ".");
    lost = true;
    document.getElementById("status").className = "lost";
    document.getElementById("status").textContent = "No answer from the server since " + (lastOk ? clock(lastOk) : "the start") + ". The history above is kept.";
  }
}
poll(); setInterval(poll, 1000);
</script></body></html>
"""
