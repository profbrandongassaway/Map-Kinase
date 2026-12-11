"""Validated GCR ssGSEA area kernel and native centered bootstrap NES.

Ported from experiments/gcr_ssgsea3/native_nes_benchmark/native_engine.py.
Broad ssGSEA3.0 f44a964f2ca495739a206dbecaf9854e79338aa4; license in LICENSE.ssGSEA3.
No experimental modules are imported at runtime. No significance inference.
"""
import time
import numpy as np
from scipy.sparse import csr_matrix

def rankdata(values):
    """Average ranks of finite values, as scipy.stats.rankdata(method="average").

    Computed with numpy because importing scipy.stats costs the server ~40 MB.
    """
    arr = np.ravel(np.asarray(values))
    sorter = np.argsort(arr, kind="mergesort")
    inverse = np.empty(sorter.size, dtype=np.intp)
    inverse[sorter] = np.arange(sorter.size, dtype=np.intp)
    arr = arr[sorter]
    first = np.r_[True, arr[1:] != arr[:-1]]
    dense = first.cumsum()[inverse]
    bounds = np.r_[np.nonzero(first)[0], len(first)]
    return .5 * (bounds[dense] + bounds[dense - 1] + 1)

def normalize(values):
    return 10000 * rankdata(values) / len(values)

def expression_scores(x, gids, matrix, weight=.75, correl='z.score'):
    """Correctly align weights with ordered hits; input is already normalized."""
    x = np.asarray(x, float); gids = np.asarray(gids, int)
    n = len(x); G = matrix.shape[1]
    order = np.argsort(-x, kind='stable')
    pos = np.empty(n); pos[order] = np.arange(n, 0, -1)
    if correl == 'z.score':
        sd=x.std(ddof=1) if n>1 else np.nan
        w=abs((x-x.mean())/sd)**weight if np.isfinite(sd) and sd>0 else np.full(n,np.nan)
    else:w=abs(x)**weight
    count = np.bincount(gids, minlength=G)
    total = np.bincount(gids, weights=pos, minlength=G)
    numerator = np.bincount(gids, weights=pos*w, minlength=G)
    denominator = np.bincount(gids, weights=w, minlength=G)
    hits = np.asarray(matrix @ count).ravel()
    with np.errstate(divide='ignore', invalid='ignore'):
        es = (matrix @ numerator)/(matrix @ denominator) - (n*(n+1)/2-matrix @ total)/(n-hits)
    es[(hits == 0) | (hits >= n) | ((matrix @ denominator) <= 0)] = np.nan
    return es, hits, (count, total, numerator, denominator)

class Context:
    def __init__(self, values, gids, matrix, correl='z.score'):
        v = np.asarray(values, float); g = np.asarray(gids, int)
        keep = np.isfinite(v)
        self.values = v[keep]; self.gid = g[keep]; self.M = csr_matrix(matrix,dtype=float)
        self.x = normalize(self.values); self.correl = correl
        self.raw, self.ptms, self.stats = expression_scores(self.x, self.gid, self.M, correl=correl)
        self.measured = self.stats[0]
        self.genes = np.asarray(self.M @ (self.measured > 0)).ravel().astype(int)
        self.n = len(self.x); self.G = int(np.sum(self.measured > 0))
        # Preserve raw scores even for pathways excluded by the 10-gene filter.
        self.eligible = (self.genes >= 10) & np.isfinite(self.raw)

def native_formula(observed, bootstrap):
    """Exact bootstrap_es_pvalue() NES branch, including NA/fallback/zero rules."""
    observed = np.atleast_1d(np.asarray(observed, float))
    boot = np.atleast_2d(np.asarray(bootstrap, float))
    if boot.shape[1] == 0:
        return observed.copy(), np.ones(len(observed))
    scores = []; scales = []
    for es, row in zip(observed, boot):
        # Upstream does not na.rm; any failed replicate propagates to NES.
        if np.isnan(row).any() or np.isnan(es):
            scores.append(np.nan); scales.append(np.nan); continue
        centered = row-row.mean()
        same = centered[centered >= 0] if es >= 0 else centered[centered < 0]
        scale = abs(same.mean()) if len(same) else .5
        with np.errstate(divide='ignore', invalid='ignore'):
            scores.append(float(np.divide(es, scale)))
        scales.append(scale)
    return np.asarray(scores), np.asarray(scales)

def native_bootstrap(c, draws=1000, seed=1, batch=32, cancelled=None):
    """Same accepted row-resample law/retry bound as original R.

    Batched common first attempts, followed by per-pathway retries on rejected
    attempts. Each replicate still has at most 200 attempts for its pathway.
    """
    rng = np.random.default_rng(seed)
    active = np.flatnonzero(c.eligible); matrix = c.M[active]
    boot = np.empty((len(active), draws))
    if not len(active):
        empty = np.full(len(c.raw), np.nan)
        return empty, empty.copy(), boot, dict(seconds=0., rejected_first_attempts=0, exhausted_replicates=0, nonfinite_replicates=0, draws=draws, seed=seed)
    rejected = 0; failed = 0; start = time.perf_counter()
    for first in range(0, draws, batch):
        if cancelled and cancelled():
            raise InterruptedError("Enrichment cancelled")
        count = min(batch, draws-first)
        samples = rng.integers(0, c.n, size=(count, c.n))
        for j, ix in enumerate(samples):
            score, hits, _ = expression_scores(c.x[ix], c.gid[ix], matrix, correl=c.correl)
            for row in np.flatnonzero(hits < 10):
                rejected += 1
                score[row] = np.nan
                for attempt in range(199):
                    if cancelled and cancelled():
                        raise InterruptedError("Enrichment cancelled")
                    retry = rng.integers(0, c.n, c.n)
                    rs, rh, _ = expression_scores(c.x[retry], c.gid[retry], matrix[row], correl=c.correl)
                    if rh[0] >= 10:
                        score[row] = rs[0]; break
                else:
                    failed += 1
            boot[:, first+j] = score
    nes, scale = native_formula(c.raw[active], boot)
    out = np.full(len(c.raw), np.nan); denom = out.copy()
    out[active] = nes; denom[active] = scale
    diagnostics = dict(seconds=time.perf_counter()-start, rejected_first_attempts=rejected, exhausted_replicates=failed, nonfinite_replicates=int((~np.isfinite(boot)).sum()), draws=draws, seed=seed)
    return out, denom, boot, diagnostics
