"""Per-stream reads shared by every layer.

Contents:
  - Baseline: a station/channel's locked baseline constants,
    certified by the Z0 honesty gate (design section 5,
    criterion 3). Constants are computed once, from the
    baseline segment only, and applied unchanged to every
    scored window and every null copy (binding v2 section
    2.2). A baseline recomputed from scored data voids the
    read; nothing in this package recomputes one.
  - Residence banding (binding v2 section 2.2):
        rho(t) = |x(t) - Z0| / sigma0
        n(t)   = floor( sqrt( 1 + rho(t) ) )
    Band edges at rho = 3, 8, 15, 24, ... are a declared
    convention (binding v2 component B); no spacing law is
    claimed for their placement.
  - Flux sign (binding v2 section 2.4): sign of the
    successive difference; a zero difference carries the
    previous nonzero sign; leading zeros take the first
    nonzero sign.
  - The within-stream pair [R_Z0, V_sys] (design section
    2.1), reported as a pair, never summed or collapsed.
  - Run / dwell helpers used by the binding.
"""

import math
from dataclasses import dataclass, field

import numpy as np

MAD_TO_SIGMA = 1.4826  # sigma0 = 1.4826 * MAD (binding v2 section 2.2)


@dataclass
class Baseline:
    station: str
    channel: str
    median: float          # Z0_i of binding v2 section 2.2 (baseline median)
    sigma0: float          # 1.4826 * MAD of the baseline segment
    operator_z0: float     # Z0 constant of the [R_Z0, V_sys] pair (design 2.1)
    eligible: bool = False  # Z0 honesty gate: certified outside scored windows
    source: str = ""        # "archive" | "live-period" | other declared source
    segment_start: str = ""
    segment_end: str = ""
    n_samples: int = 0
    span_days: float = 0.0
    occupied_levels: int = 0  # residence levels occupied by the baseline segment
    notes: str = ""

    @property
    def key(self):
        return (self.station, self.channel)


def baseline_from_segment(station, channel, values, operator_z0,
                          eligible=False, source="", segment_start="",
                          segment_end="", span_days=0.0, notes=""):
    """Compute locked constants from a baseline segment.

    Used by the baseline builder (design section 7, step 3)
    and by test fixtures. The segment must lie outside every
    window the channel will ever score; this function cannot
    check that -- the caller's declaration is the record.
    """
    arr = np.array([v for v in values if v is not None and not math.isnan(v)],
                   dtype=float)
    if arr.size == 0:
        raise ValueError("baseline segment has no valid samples")
    median = float(np.median(arr))
    mad = float(np.median(np.abs(arr - median)))
    sigma0 = MAD_TO_SIGMA * mad
    base = Baseline(station=station, channel=channel, median=median,
                    sigma0=sigma0, operator_z0=float(operator_z0),
                    eligible=eligible, source=source,
                    segment_start=segment_start, segment_end=segment_end,
                    n_samples=int(arr.size), span_days=float(span_days),
                    notes=notes)
    levels = residence_levels(arr, base)
    base.occupied_levels = len({n for n in levels if n is not None})
    return base


def load_baselines(doc):
    """Build {(station, channel): Baseline} from baselines.json content."""
    out = {}
    for entry in doc.get("entries", []):
        base = Baseline(
            station=entry["station"], channel=entry["channel"],
            median=float(entry["median"]), sigma0=float(entry["sigma0"]),
            operator_z0=float(entry["operator_z0"]),
            eligible=bool(entry.get("eligible", False)),
            source=entry.get("source", ""),
            segment_start=entry.get("segment_start", ""),
            segment_end=entry.get("segment_end", ""),
            n_samples=int(entry.get("n_samples", 0)),
            span_days=float(entry.get("span_days", 0.0)),
            occupied_levels=int(entry.get("occupied_levels", 0)),
            notes=entry.get("notes", ""))
        out[base.key] = base
    return out


def residence_levels(values, baseline):
    """n(t) per binding v2 section 2.2. Gaps (None/NaN) stay gaps."""
    out = []
    for v in values:
        if v is None or (isinstance(v, float) and math.isnan(v)):
            out.append(None)
            continue
        if baseline.sigma0 <= 0:
            out.append(None)
            continue
        rho = abs(float(v) - baseline.median) / baseline.sigma0
        out.append(int(math.floor(math.sqrt(1.0 + rho))))
    return out


def flux_signs(values):
    """s(t) per binding v2 section 2.4.

    s(t) is the sign of the successive difference
    x(t) - x(t-1). A zero difference carries the previous
    nonzero sign; leading zeros take the first nonzero sign.
    A gap (None/NaN) makes the difference at that tick and
    the next tick undefined: both are None. If the whole
    window has no nonzero difference, signs are 0.
    """
    n = len(values)
    raw = [None] * n
    for t in range(1, n):
        a, b = values[t - 1], values[t]
        if a is None or b is None:
            continue
        d = float(b) - float(a)
        raw[t] = 0 if d == 0 else (1 if d > 0 else -1)
    # first tick: no predecessor; it takes the first nonzero sign (below)
    first_nonzero = next((s for s in raw if s not in (None, 0)), None)
    out = []
    prev = first_nonzero if first_nonzero is not None else 0
    for t in range(n):
        s = raw[t]
        if s is None:
            out.append(None)
        elif s == 0:
            out.append(prev)
        else:
            out.append(s)
            prev = s
    if n > 0 and out[0] is None:
        out[0] = first_nonzero if first_nonzero is not None else 0
    return out


def bnbi_pair(values, operator_z0):
    """The pair [R_Z0, V_sys] over one window (design 2.1).

    P+ / P- are the summed positive / negative successive
    differences inside the window, held co-present until the
    read resolves them:
        V_sys = (P+ - P-) / (P+ + P- + Z0)
        R_Z0  = (P+ + P-) / Z0
    Returns None when the window holds fewer than two valid
    consecutive samples. The pair is reported as a pair.
    """
    diffs = []
    for t in range(1, len(values)):
        a, b = values[t - 1], values[t]
        if a is None or b is None:
            continue
        diffs.append(float(b) - float(a))
    if not diffs:
        return None
    p_plus = sum(d for d in diffs if d > 0)
    p_minus = sum(-d for d in diffs if d < 0)
    z0 = float(operator_z0) if operator_z0 and operator_z0 > 0 else 1e-9
    v_sys = (p_plus - p_minus) / (p_plus + p_minus + z0)
    r_z0 = (p_plus + p_minus) / z0
    return {"R_Z0": r_z0, "V_sys": v_sys, "P_plus": p_plus, "P_minus": p_minus}


def balance_trace(values, window_ticks, operator_z0):
    """u(t): V_sys on a rolling window ending at t (design 2.1)."""
    out = []
    for t in range(len(values)):
        lo = max(0, t - window_ticks + 1)
        pair = bnbi_pair(values[lo:t + 1], operator_z0)
        out.append(pair["V_sys"] if pair else None)
    return out


def run_lengths(seq):
    """Lengths of runs of equal values. None breaks a run and
    is not itself a run."""
    runs = []
    cur_val = None
    cur_len = 0
    for v in seq:
        if v is None:
            if cur_len:
                runs.append(cur_len)
            cur_val, cur_len = None, 0
            continue
        if cur_len and v == cur_val:
            cur_len += 1
        else:
            if cur_len:
                runs.append(cur_len)
            cur_val, cur_len = v, 1
    if cur_len:
        runs.append(cur_len)
    return runs


def dwell_sd(seq, ddof=0):
    """Standard deviation of run lengths. None if no runs."""
    runs = run_lengths(seq)
    if not runs:
        return None
    if len(runs) == 1:
        return 0.0
    return float(np.std(np.array(runs, dtype=float), ddof=ddof))
