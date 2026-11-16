"""Binding machinery on synthetic data constructed locally.

Fixtures are built from declared band sequences (values sit
at band centres, so the residence sequence each fixture
produces is known exactly). Baselines are fixture objects
with locked constants -- no fixture baselines any scored
data.

Covered:
  - an aligned pair earns TIED (all three nulls beaten)
  - a pair with textured marginals but destroyed alignment
    does not earn TIED (Null B does its work)
  - an independent pair does not earn TIED
  - refusals: CROSS_CADENCE (twin pair), NO_ELIGIBLE_BASELINE
    (honesty gate), ANCHOR_INADEQUATE (single-level
    baseline), DEGENERATE (constant window), GAP_EXCLUDED
    (a missing native tick), ODQ-4 (ground-radar pair)
  - the inherited-window guard interaction: the same tied
    fixture inside a 2-hour window (24 ticks at 5-min
    cadence) cannot reach the >= 30-run guard and is
    NOT SCORED -- DEGENERATE (build-log finding)
  - level-invariance probe (v2 5.4, small-offset form): an
    offset too small to cross any band edge in the shifted
    station's own marginal leaves the joint dwell read
    bit-identical

Run: python tests/test_binding_synthetic.py
"""

import os
import sys
from datetime import datetime, timedelta, timezone

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from weatherbot_net import binding, bnbi, config  # noqa: E402
from weatherbot_net.bnbi import Baseline  # noqa: E402
from weatherbot_net.mesonet import Series  # noqa: E402

FAILURES = []
T0 = datetime(2025, 1, 1, tzinfo=timezone.utc)
CFG = dict(config.load_binding())
CFG["seed_base"] = 424242  # fixture seed: null draws are reproducible


def check(name, cond, detail=""):
    print(f"{'PASS' if cond else 'FAIL'}: {name} {detail}")
    if not cond:
        FAILURES.append(name)


def rho_mid(n):
    return n * n + n - 0.5


def values_from_runs(runs, median, sigma0):
    """runs: list of (band, length). Values at band centres."""
    vals = []
    for band, length in runs:
        vals.extend([median + sigma0 * rho_mid(band)] * length)
    return vals


def make_series(station, channel, values, start=T0):
    times = [start + timedelta(minutes=5 * i) for i in range(len(values))]
    return Series(station, channel, times, values)


def make_baseline(station, channel="pressure", occupied=3, eligible=True):
    return Baseline(station=station, channel=channel, median=1000.0,
                    sigma0=2.0, operator_z0=0.75, eligible=eligible,
                    source="synthetic-test", occupied_levels=occupied)


# Band-run fixture: 30 runs over 64 ticks, run lengths mixed
# (many short, a few long) so dwell_sd has texture to read.
RUNS = [(1, 1), (3, 1)] * 10 + [(1, 2), (3, 2)] * 3 + [(1, 2)] + \
       [(3, 10), (1, 16), (3, 4)]
# tick count: 20*1 + 6*2 + 2 + 10 + 16 + 4 = 64; runs: 20+6+1+3 = 30
N_TICKS = sum(length for _b, length in RUNS)


def tied_fixture():
    vals = values_from_runs(RUNS, 1000.0, 2.0)
    series = {}
    baselines = {}
    for st in ("AWST2", "LMST2"):
        series[(st, "pressure")] = make_series(st, "pressure", list(vals))
        baselines[(st, "pressure")] = make_baseline(st)
    # switch partners for GP-1: independent blocky series
    indep_runs = [(2, 3), (4, 1), (2, 2), (4, 5), (2, 1), (4, 2)] * 5 + [(2, 4)]
    indep_vals = values_from_runs(indep_runs, 1000.0, 2.0)[:N_TICKS]
    while len(indep_vals) < N_TICKS:
        indep_vals.append(indep_vals[-1])
    for st in ("PVST2", "DORN5"):
        series[(st, "pressure")] = make_series(st, "pressure", list(indep_vals))
        baselines[(st, "pressure")] = make_baseline(st)
    return series, baselines, vals


def spec_of(pair_id):
    doc = config.load_pairs()
    return next(p for p in doc["pairs"] if p["id"] == pair_id)


def main():
    stations_idx = config.station_index(config.load_stations())
    w_end = T0 + timedelta(minutes=5 * (N_TICKS - 1))

    # ---- TIED
    series, baselines, vals = tied_fixture()
    res = binding.evaluate_pair(spec_of("GP-1"), series, baselines,
                                stations_idx, CFG, T0, w_end)
    check("aligned pair earns TIED", res["verdict"] == "TIED",
          f"(got {res['verdict']} {res.get('reason', '')})")
    if res.get("B_ij"):
        b = res["B_ij"]
        check("TIED vector: all three nulls passed",
              b["null_a_pass"] and b["null_b_pass"] and b["null_c_pass"])
        check("TIED vector: marginals printed (never summed)",
              b["LENS_i"] is not None and b["LENS_j"] is not None)
        check("TIED vector: flux-pair dwell reported alongside",
              b["flux_pair_dwell_sd"] is not None)

    # ---- MARGINALS ONLY shape: same marginals, alignment destroyed
    shifted = vals[N_TICKS // 2:] + vals[:N_TICKS // 2]
    series2 = dict(series)
    series2[("LMST2", "pressure")] = make_series("LMST2", "pressure", shifted)
    res2 = binding.evaluate_pair(spec_of("GP-1"), series2, baselines,
                                 stations_idx, CFG, T0, w_end)
    check("shifted pair does not earn TIED",
          res2["verdict"] in ("MARGINALS ONLY", "NO JOINT SEPARATION"),
          f"(got {res2['verdict']})")
    if res2.get("B_ij"):
        check("shifted pair fails the decoupling null (Null B)",
              res2["B_ij"]["null_b_pass"] is False)

    # ---- independent pair: not TIED
    indep_runs = [(4, 2), (2, 4), (4, 1), (2, 3), (4, 6), (2, 2)] * 4
    indep_vals = values_from_runs(indep_runs, 1000.0, 2.0)[:N_TICKS]
    series3 = dict(series)
    series3[("LMST2", "pressure")] = make_series("LMST2", "pressure", indep_vals)
    res3 = binding.evaluate_pair(spec_of("GP-1"), series3, baselines,
                                 stations_idx, CFG, T0, w_end)
    check("independent pair does not earn TIED",
          res3["verdict"] in ("MARGINALS ONLY", "NO JOINT SEPARATION"),
          f"(got {res3['verdict']})")

    # ---- CROSS_CADENCE refusal (twin pair, all data present)
    series4 = dict(series)
    baselines4 = dict(baselines)
    series4[("HCYN5", "pressure")] = make_series("HCYN5", "pressure", list(vals))
    series4[("KHOB", "pressure")] = make_series("KHOB", "pressure", list(vals))
    baselines4[("HCYN5", "pressure")] = make_baseline("HCYN5")
    baselines4[("KHOB", "pressure")] = make_baseline("KHOB")
    res4 = binding.evaluate_pair(spec_of("GP-T1"), series4, baselines4,
                                 stations_idx, CFG, T0, w_end)
    check("twin pair refused CROSS_CADENCE",
          res4["verdict"] == "NOT SCORED" and res4["reason"] == "CROSS_CADENCE",
          f"(got {res4['verdict']} {res4.get('reason')})")

    # ---- NO_ELIGIBLE_BASELINE refusal (honesty gate)
    baselines5 = {k: v for k, v in baselines.items() if k[0] != "LMST2"}
    res5 = binding.evaluate_pair(spec_of("GP-1"), series, baselines5,
                                 stations_idx, CFG, T0, w_end)
    check("missing baseline refused NO_ELIGIBLE_BASELINE",
          res5["verdict"] == "NOT SCORED" and res5["reason"] == "NO_ELIGIBLE_BASELINE")

    # ---- ANCHOR_INADEQUATE refusal
    baselines6 = dict(baselines)
    baselines6[("LMST2", "pressure")] = make_baseline("LMST2", occupied=1)
    res6 = binding.evaluate_pair(spec_of("GP-1"), series, baselines6,
                                 stations_idx, CFG, T0, w_end)
    check("single-level baseline refused ANCHOR_INADEQUATE",
          res6["verdict"] == "NOT SCORED" and res6["reason"] == "ANCHOR_INADEQUATE")

    # ---- DEGENERATE refusal (constant window)
    flat = [1000.0 + 2.0 * rho_mid(1)] * N_TICKS
    series7 = dict(series)
    series7[("AWST2", "pressure")] = make_series("AWST2", "pressure", list(flat))
    series7[("LMST2", "pressure")] = make_series("LMST2", "pressure", list(flat))
    res7 = binding.evaluate_pair(spec_of("GP-1"), series7, baselines,
                                 stations_idx, CFG, T0, w_end)
    check("constant window refused DEGENERATE",
          res7["verdict"] == "NOT SCORED" and res7["reason"] == "DEGENERATE",
          f"(got {res7['verdict']} {res7.get('reason')})")

    # ---- GAP_EXCLUDED refusal (one native tick missing)
    gapped = make_series("LMST2", "pressure", list(vals))
    del gapped.times[10]
    del gapped.values[10]
    series8 = dict(series)
    series8[("LMST2", "pressure")] = gapped
    res8 = binding.evaluate_pair(spec_of("GP-1"), series8, baselines,
                                 stations_idx, CFG, T0, w_end)
    check("gapped window refused GAP_EXCLUDED",
          res8["verdict"] == "NOT SCORED" and res8["reason"] == "GAP_EXCLUDED",
          f"(got {res8['verdict']} {res8.get('reason')})")

    # ---- ODQ-4 refusal (ground-radar pair)
    res9 = binding.evaluate_pair(spec_of("GR-01"), {}, {}, stations_idx, CFG)
    check("ground-radar pair refused under ODQ-4",
          res9["verdict"] == "NOT SCORED" and "ODQ-4" in res9["reason"])

    # ---- inherited-window guard interaction (build-log finding)
    short_end = T0 + timedelta(minutes=5 * 23)  # 24 ticks = 2 h at 5-min
    res10 = binding.evaluate_pair(spec_of("GP-1"), series, baselines,
                                  stations_idx, CFG, T0, short_end)
    check("2-hour window (24 ticks) cannot pass the >=30-run guard",
          res10["verdict"] == "NOT SCORED" and res10["reason"] == "DEGENERATE",
          f"(got {res10['verdict']} {res10.get('reason')})")

    # ---- level-invariance probe (small offset, no band crossings)
    base_i = baselines[("AWST2", "pressure")]
    base_j = baselines[("LMST2", "pressure")]
    n_i = bnbi.residence_levels(vals, base_i)
    n_j = bnbi.residence_levels(vals, base_j)
    offset_vals = [v + 0.1 * base_j.sigma0 for v in vals]
    n_j_off = bnbi.residence_levels(offset_vals, base_j)
    check("small offset crosses no band edge in the marginal",
          n_j_off == n_j)
    check("joint dwell bit-identical under the small offset",
          bnbi.dwell_sd(list(zip(n_i, n_j_off))) ==
          bnbi.dwell_sd(list(zip(n_i, n_j))))

    print(f"\n{'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
    return 0 if not FAILURES else 1


if __name__ == "__main__":
    sys.exit(main())
