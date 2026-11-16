"""The v2 binding construction (binding candidate v2,
2026-11-16, accepted by Tod 2026-11-16).

Per-pair verdicts over a frozen pair list. No net scalar,
no pooled mesh verdict, no component of the reported
vector B_ij summed into another (v2 sections 2.4, 3.5).

Construction, per pair and window:
  - each station banded into residence levels against its
    own locked baseline (bnbi.residence_levels, v2 2.2);
  - joint state (n_i(t), n_j(t)); flux-sign pair
    (s_i(t), s_j(t)) alongside (v2 2.4);
  - primary statistic: dwell_sd of joint-state runs
    (v2 3.1);
  - earning test, all three required (v2 section 3):
      Null A -- phase-randomized surrogates (IAAFT) of both
                series, full construction recomputed;
      Null B -- decoupling: both real residence sequences
                kept exactly, one circularly shifted against
                the other, offsets excluding the +-5%
                near-identity zone;
      Null C -- wrong-region partner-switch: the true
                pair's joint dwell must beat the switched
                pairs' decoupling-null distribution by the
                declared rule (percentile form, v2 3.4).
  - verdicts: TIED / MARGINALS ONLY / NO JOINT SEPARATION /
    NOT SCORED (with reason), per pair, per window (v2 3.5).

Sampling discipline (v2 2.5): shared native grid only; no
interpolation, no gap-filling, no resampling-to-fit;
cross-cadence pairs are NOT SCORED; windows containing a
gap in either series are excluded and counted; guards
>= 30 runs and >= 2 occupied joint states, and the
anchor-adequacy refusal (a single-level baseline cannot
carry a residence read).

Ground-radar pairs are refused here under the ODQ-4 gate
(see radar.ODQ4_REASON): they are declared in the pair
list and reported NOT SCORED, never silently omitted.
"""

import hashlib
from datetime import timedelta

import numpy as np

from . import bnbi
from .radar import ODQ4_REASON

VERDICT_TIED = "TIED"
VERDICT_MARGINALS = "MARGINALS ONLY"
VERDICT_NO_SEP = "NO JOINT SEPARATION"
VERDICT_NOT_SCORED = "NOT SCORED"


def _pair_seed(seed_base, pair_id):
    digest = hashlib.sha256(pair_id.encode("utf-8")).digest()
    return int(seed_base) + (int.from_bytes(digest[:4], "big") % 100000)


def iaaft(values, rng, iterations=100):
    """IAAFT surrogate: spectrum and amplitude distribution
    preserved, phase alignment destroyed (v2 Null A)."""
    x = np.array(values, dtype=float)
    n = x.size
    if n < 4:
        return x.copy()
    sorted_x = np.sort(x)
    spectrum = np.abs(np.fft.rfft(x))
    y = rng.permutation(x)
    for _ in range(iterations):
        Y = np.fft.rfft(y)
        phases = np.exp(1j * np.angle(Y))
        y = np.fft.irfft(spectrum * phases, n=n)
        ranks = np.argsort(np.argsort(y))
        y = sorted_x[ranks]
    return y


def _percentile(dist, q):
    return float(np.percentile(np.array(dist, dtype=float), q))


def _window_ticks(start, end, grid_min):
    ticks = []
    t = start
    step = timedelta(minutes=grid_min)
    while t <= end:
        ticks.append(t)
        t += step
    return ticks


def _series_window(series, ticks):
    """Values of a series on the window's grid ticks, from
    its own native records only. Missing tick -> None."""
    index = {t: v for t, v in zip(series.times, series.values)}
    return [index.get(t) for t in ticks]


def _joint_seq(n_i, n_j):
    return list(zip(n_i, n_j))


def _dwell_of_levels(n_i, n_j):
    return bnbi.dwell_sd(_joint_seq(n_i, n_j))


def evaluate_pair(spec, series_map, baselines, stations_idx, cfg,
                  window_start=None, window_end=None):
    """Evaluate one declared pair. Returns a result dict
    with a per-window verdict list and an overall verdict
    (the verdict of the single evaluated window when the
    caller passes an explicit window; otherwise the list
    carries every window and 'verdict' is None -- verdicts
    are per window and are never pooled, v2 3.5)."""
    result = {"pair_id": spec["id"], "class": spec["class"],
              "verdict": None, "reason": "", "windows": [],
              "B_ij": None}

    # Ground-radar pairs: ODQ-4 gate, refused before any data check.
    if spec["class"] == "ground_radar":
        result["verdict"] = VERDICT_NOT_SCORED
        result["reason"] = ODQ4_REASON
        return result

    side_i = spec["i"]
    side_j = spec["j"]
    key_i = (side_i["station"], side_i["channel"])
    key_j = (side_j["station"], side_j["channel"])

    # Cadence discipline (v2 2.5): cross-cadence pairs are
    # not scored under this construction.
    cad_i = stations_idx.get(side_i["station"], {}).get("cadence_min")
    cad_j = stations_idx.get(side_j["station"], {}).get("cadence_min")
    if cad_i is None or cad_j is None:
        result["verdict"] = VERDICT_NOT_SCORED
        result["reason"] = "UNKNOWN_STATION"
        return result
    if cad_i != cad_j:
        result["verdict"] = VERDICT_NOT_SCORED
        result["reason"] = "CROSS_CADENCE"
        return result

    # Z0 honesty gate + anchor adequacy (v2 2.2, 2.5).
    for key in (key_i, key_j):
        base = baselines.get(key)
        if base is None or not base.eligible:
            result["verdict"] = VERDICT_NOT_SCORED
            result["reason"] = "NO_ELIGIBLE_BASELINE"
            result["detail"] = f"{key[0]}/{key[1]}"
            return result
        if base.occupied_levels < 2:
            result["verdict"] = VERDICT_NOT_SCORED
            result["reason"] = "ANCHOR_INADEQUATE"
            result["detail"] = f"{key[0]}/{key[1]}"
            return result

    ser_i = series_map.get(key_i)
    ser_j = series_map.get(key_j)
    if ser_i is None or ser_j is None:
        result["verdict"] = VERDICT_NOT_SCORED
        result["reason"] = "NO_SERIES"
        return result

    # Common span and window layout: consecutive
    # non-overlapping windows of the declared length,
    # aligned to the first common tick.
    grid_min = int(cfg["grid_min"])
    starts = [max(ser_i.times[0], ser_j.times[0])] if ser_i.times and ser_j.times else []
    if not starts:
        result["verdict"] = VERDICT_NOT_SCORED
        result["reason"] = "NO_SERIES"
        return result
    span_end = min(ser_i.times[-1], ser_j.times[-1])
    win_len = timedelta(hours=float(cfg["window_hours"]))
    windows = []
    if window_start is not None and window_end is not None:
        windows = [(window_start, window_end)]
    else:
        t = starts[0]
        while t + win_len - timedelta(minutes=grid_min) <= span_end:
            windows.append((t, t + win_len - timedelta(minutes=grid_min)))
            t += win_len
    if not windows:
        result["verdict"] = VERDICT_NOT_SCORED
        result["reason"] = "WINDOW_TOO_SHORT"
        return result

    rng = np.random.default_rng(_pair_seed(cfg["seed_base"], spec["id"]))
    scored = []
    excluded = 0
    for (w0, w1) in windows:
        ticks = _window_ticks(w0, w1, grid_min)
        vals_i = _series_window(ser_i, ticks)
        vals_j = _series_window(ser_j, ticks)
        if any(v is None for v in vals_i) or any(v is None for v in vals_j):
            excluded += 1
            continue
        scored.append(_evaluate_window(
            spec, vals_i, vals_j, baselines[key_i], baselines[key_j],
            series_map, baselines, cfg, rng, w0, w1))
    result["windows"] = scored
    result["windows_excluded_gap"] = excluded
    if not scored:
        result["verdict"] = VERDICT_NOT_SCORED
        result["reason"] = "GAP_EXCLUDED"
        return result
    if len(scored) == 1:
        result["verdict"] = scored[0]["verdict"]
        result["reason"] = scored[0].get("reason", "")
        result["B_ij"] = scored[0].get("B_ij")
    return result


def _evaluate_window(spec, vals_i, vals_j, base_i, base_j,
                     series_map, baselines, cfg, rng, w0, w1):
    out = {"window_start": w0.isoformat(), "window_end": w1.isoformat()}
    n_i = bnbi.residence_levels(vals_i, base_i)
    n_j = bnbi.residence_levels(vals_j, base_j)
    joint = _joint_seq(n_i, n_j)

    # Guards (v2 2.5).
    runs = bnbi.run_lengths(joint)
    occupied = len(set(joint))
    out["joint_runs"] = len(runs)
    out["joint_states_occupied"] = occupied
    if len(runs) < int(cfg["min_runs"]) or occupied < int(cfg["min_occupied_joint_states"]):
        out["verdict"] = VERDICT_NOT_SCORED
        out["reason"] = "DEGENERATE"
        return out

    real_joint = bnbi.dwell_sd(joint, ddof=int(cfg["dwell_sd_ddof"]))
    lens_i = bnbi.dwell_sd(n_i, ddof=int(cfg["dwell_sd_ddof"]))
    lens_j = bnbi.dwell_sd(n_j, ddof=int(cfg["dwell_sd_ddof"]))
    s_i = bnbi.flux_signs(vals_i)
    s_j = bnbi.flux_signs(vals_j)
    flux_dwell = bnbi.dwell_sd(list(zip(s_i, s_j)), ddof=int(cfg["dwell_sd_ddof"]))

    draws = int(cfg["surrogate_draws"])
    bar = float(cfg["bar_percentile"])

    # Null A: IAAFT both series, full construction recomputed.
    null_a_joint, null_a_flux = [], []
    for _ in range(draws):
        sur_i = iaaft(vals_i, rng, iterations=int(cfg["iaaft_iterations"]))
        sur_j = iaaft(vals_j, rng, iterations=int(cfg["iaaft_iterations"]))
        sn_i = bnbi.residence_levels(sur_i, base_i)
        sn_j = bnbi.residence_levels(sur_j, base_j)
        null_a_joint.append(_dwell_of_levels(sn_i, sn_j))
        ss_i = bnbi.flux_signs(sur_i)
        ss_j = bnbi.flux_signs(sur_j)
        null_a_flux.append(bnbi.dwell_sd(list(zip(ss_i, ss_j)),
                                         ddof=int(cfg["dwell_sd_ddof"])))
    null_a_joint = [d for d in null_a_joint if d is not None]
    a_bar = _percentile(null_a_joint, bar)
    a_pass = real_joint >= a_bar

    # Null B: decoupling -- real residence sequences kept
    # exactly, j circularly shifted, +-5% zone excluded.
    n_ticks = len(n_i)
    lo = int(np.ceil(cfg["decoupling_exclusion_frac"] * n_ticks))
    hi = int(np.floor((1.0 - cfg["decoupling_exclusion_frac"]) * n_ticks))
    null_b = []
    for _ in range(draws):
        offset = int(rng.integers(lo, hi + 1)) if hi >= lo else 0
        shifted = [n_j[(t - offset) % n_ticks] for t in range(n_ticks)]
        d = _dwell_of_levels(n_i, shifted)
        if d is not None:
            null_b.append(d)
    b_bar = _percentile(null_b, bar)
    b_pass = real_joint >= b_bar

    # Null C: wrong-region partner-switch (declared list).
    c_pass, c_detail = _null_c(spec, vals_i, base_i, series_map,
                               baselines, cfg, rng, w0, w1, real_joint)
    out["null_c"] = c_detail

    if not a_pass:
        verdict = VERDICT_NO_SEP
    elif b_pass and c_pass:
        verdict = VERDICT_TIED
    else:
        verdict = VERDICT_MARGINALS
    out["verdict"] = verdict
    out["B_ij"] = {
        "joint_dwell_sd": real_joint,
        "null_a_p95": a_bar, "null_a_pass": bool(a_pass),
        "null_b_p95": b_bar, "null_b_pass": bool(b_pass),
        "null_c_pass": bool(c_pass),
        "LENS_i": lens_i, "LENS_j": lens_j,
        "flux_pair_dwell_sd": flux_dwell,
        "flux_null_a_distribution_p95": _percentile(
            [d for d in null_a_flux if d is not None], bar),
    }
    return out


def _null_c(spec, vals_i, base_i, series_map, baselines, cfg, rng,
            w0, w1, real_joint):
    """Null C (v2 3.4): the true pair's joint dwell must sit
    at or above the 95th percentile of the pooled
    decoupling-null distributions of the switched pairs
    (station i re-paired with each declared wrong-region
    partner, same window). If no switched pair can be
    computed, Null C cannot pass: a tie may not be claimed
    on an unrun guard."""
    partners = spec.get("switch_partners", [])
    if not partners:
        return False, {"status": "NO_SWITCH_PARTNERS_DECLARED"}
    pooled = []
    used = []
    grid_min = int(cfg["grid_min"])
    ticks = _window_ticks(w0, w1, grid_min)
    for partner in partners:
        # The switch replaces side j's station, keeping side
        # j's channel (v2 3.4: station i is re-paired with a
        # station from a different region).
        key_k = (partner, spec["j"]["channel"])
        base_k = baselines.get(key_k)
        ser_k = series_map.get(key_k)
        if base_k is None or not base_k.eligible or ser_k is None:
            continue
        vals_k = _series_window(ser_k, ticks)
        if any(v is None for v in vals_k):
            continue
        n_i = bnbi.residence_levels(vals_i, base_i)
        n_k = bnbi.residence_levels(vals_k, base_k)
        n_ticks = len(n_i)
        lo = int(np.ceil(cfg["decoupling_exclusion_frac"] * n_ticks))
        hi = int(np.floor((1.0 - cfg["decoupling_exclusion_frac"]) * n_ticks))
        for _ in range(int(cfg["surrogate_draws"])):
            offset = int(rng.integers(lo, hi + 1)) if hi >= lo else 0
            shifted = [n_k[(t - offset) % n_ticks] for t in range(n_ticks)]
            d = _dwell_of_levels(n_i, shifted)
            if d is not None:
                pooled.append(d)
        used.append(partner)
    if not pooled:
        return False, {"status": "SWITCH_DATA_UNAVAILABLE", "partners": partners}
    bar = _percentile(pooled, float(cfg["bar_percentile"]))
    return real_joint >= bar, {"status": "COMPUTED", "partners_used": used,
                               "pooled_p95": bar, "pooled_draws": len(pooled)}
