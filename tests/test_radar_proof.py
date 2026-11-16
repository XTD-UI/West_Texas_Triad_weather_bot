"""Radar module vs the held sampling-proof volume.

The generalised radar code must reproduce the proof's
numbers exactly (proof log, completion addendum A3-A5):

  - Component C selects sweep 1
  - sector B-1 census: 4,600 gates total, 3,113 valid
  - c_sigma = 44.00 m/s at range 55.125 km between
    azimuths 8.240 and 8.748 deg (gate values -24.50 and
    +19.50 m/s as delivered)

z_sigma was not computed by the proof (its definition was
then open); it is defined now (Amendment E), so this test
checks its shape, not a proof value: sector-max reflectivity
present, centroid inside the declared wedge and band.

Run: python tests/test_radar_proof.py
Volume: $WEATHERBOT_TEST_VOLUME or the held proof volume.
"""

import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from weatherbot_net import config, radar  # noqa: E402

DEFAULT_VOLUME = os.path.expanduser(
    "~/workspace/goals/kilauea-runner-and-bnbi-weatherbot-outage/"
    "hidden_files/nexrad-proof/KLBB20250607_000159_V06.ar2v")

FAILURES = []


def check(name, cond, detail=""):
    print(f"{'PASS' if cond else 'FAIL'}: {name} {detail}")
    if not cond:
        FAILURES.append(name)


def main():
    volume = os.environ.get("WEATHERBOT_TEST_VOLUME", DEFAULT_VOLUME)
    if not os.path.exists(volume):
        print(f"SKIP: proof volume not found at {volume}")
        return 1
    sectors = config.load_sectors()["sectors"]
    b1 = next(s for s in sectors if s["id"] == "B-1")

    f = radar._load(volume)
    cen = radar.census(f)
    check("census: 21 sweeps", len(cen) == 21, f"(got {len(cen)})")
    check("census: VCP split-cut lowest tilts carry SAILS repeats",
          radar.distinct_elevations(cen)[0] == 0.483)

    ex = radar.extract_sector(f, b1)
    check("Component C selects sweep 1", ex["selected_sweep"] == 1,
          f"(got {ex['selected_sweep']})")
    check("Component C full Doppler Nyquist 26.66 m/s",
          abs(ex["component_c"]["full_doppler_nyquist_ms"] - 26.66) < 0.01)

    gc = ex["gate_census"]
    check("B-1 census: 20 wedge rays", gc["wedge_rays"] == 20,
          f"(got {gc['wedge_rays']})")
    check("B-1 census: 230 gates per ray in band",
          gc["gates_per_ray_in_band"] == 230,
          f"(got {gc['gates_per_ray_in_band']})")
    check("B-1 census: 4,600 total gates", gc["total_gates"] == 4600,
          f"(got {gc['total_gates']})")
    check("B-1 census: 3,113 valid velocity gates",
          gc["valid_vel_gates"] == 3113, f"(got {gc['valid_vel_gates']})")

    c = ex["c_sigma"]
    check("c_sigma == 44.00 m/s", c is not None and abs(c["value_ms"] - 44.00) < 1e-9,
          f"(got {c['value_ms'] if c else None})")
    check("c_sigma at range 55.125 km", abs(c["range_km"] - 55.125) < 1e-9)
    check("c_sigma azimuth pair 8.240 -> 8.748 deg",
          abs(c["az1_deg"] - 8.240) < 0.01 and abs(c["az2_deg"] - 8.748) < 0.01,
          f"(got {c['az1_deg']:.3f} -> {c['az2_deg']:.3f})")
    check("c_sigma gate values -24.50 / +19.50 m/s",
          abs(c["v1_ms"] + 24.50) < 1e-9 and abs(c["v2_ms"] - 19.50) < 1e-9)
    check("c_sigma ray pairs evaluated == 19", c["ray_pairs_evaluated"] == 19)
    check("c_sigma valid gate pairs == 2,382", c["gate_pairs_valid"] == 2382)

    z = ex["z_sigma"]
    check("z_sigma emitted for this scan", z is not None)
    if z:
        cen = z["centroid"]
        check("z_sigma centroid inside declared wedge",
              b1["az_lo"] <= cen["azimuth_deg"] <= b1["az_hi"],
              f"(az {cen['azimuth_deg']:.2f})")
        check("z_sigma centroid inside declared band",
              0.0 <= cen["range_km"] <= b1["range_km"],
              f"(range {cen['range_km']:.2f} km)")
        check("z_sigma sector max reflectivity is a dBZ value in range",
              -10.0 <= z["sector_max_ref_dbz"] <= 90.0,
              f"(got {z['sector_max_ref_dbz']:.1f})")

    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "subset.npz")
        radar.write_subset_npz(ex, path)
        check("subset npz written and non-trivial",
              os.path.getsize(path) > 1000, f"({os.path.getsize(path)} B)")

    refusal = radar.score_radar_stream()
    check("ODQ-4 gate: stream scoring refused",
          refusal["verdict"] == "NOT SCORED" and "ODQ-4" in refusal["reason"])
    refusal2 = radar.radar_pair_verdict()
    check("ODQ-4 gate: pair scoring refused",
          refusal2["verdict"] == "NOT SCORED" and "ODQ-4" in refusal2["reason"])

    print(f"\n{'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
    return 0 if not FAILURES else 1


if __name__ == "__main__":
    sys.exit(main())
