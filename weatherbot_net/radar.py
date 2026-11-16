"""Layer (c): the radar layer (design section 4).

Generalises the sampling proof's extraction
(hidden_files/nexrad-proof/extract_proof.py, proof log
addendum sections A2-A6) from sector B-1 to the declared
sector table. The conversion is design section 4.3 as
amended 2026-11-16:

  - Component C sweep rule: among the sweeps at the lowest
    distinct elevation, the first in file order carrying
    the radial-velocity moment at full Doppler Nyquist
    (in a split-cut volume, the Doppler sweep, not the
    surveillance sweep).
  - Component D couplet: c_sigma(t) = max over adjacent-
    azimuth gate pairs at matched range inside the sector
    of |V(r, theta_next) - V(r, theta)|, on that one sweep.
  - Component E structure stream: z_sigma(t) = sector-
    maximum reflectivity and the reflectivity centroid,
    computed on the same sweep; centroid weights are
    linear reflectivity Z = 10^(dBZ/10) gate by gate; the
    position is reported in sector-local polar coordinates
    (azimuth degrees, range km, relative to the radar).
    No valid reflectivity gates inside the sector -> the
    stream is not emitted for that scan; the absence is
    the record.
  - Component F units: file-native, unconverted --
    velocity in m/s, reflectivity in dBZ, distances in km,
    angles in degrees.

ODQ-4 GATE (hard, in code): no folding disposition exists
for the velocity field. Until one is declared, no radar
value is compared against any Z0 and no radar pair is
scored. This module emits streams and censuses only; the
scoring entry points below refuse unconditionally.

Ingest: the NCEI Archive Access System route (Amendment
A) delivers an order directory of Level II volumes; the
ingest path is that directory (or a single volume file).
The AWS Open Data bucket is the named alternate source,
behind the radar.json config flag, defaulting off.
"""

import math
import os
from datetime import datetime, timezone

import numpy as np

ODQ4_REASON = ("ODQ-4: no folding disposition declared -- radar values "
               "are not compared against any Z0 and radar pairs are "
               "not scored")


class SourceUnavailable(Exception):
    """A named radar source cannot be used in this environment."""


# ---------------------------------------------------------------- ingest

def find_volumes(path):
    """All Level II volume files under an HAS order directory
    (the delivered layout nests them one level down, e.g.
    <order>/0001/*.ar2v) or a single volume file path."""
    if os.path.isfile(path):
        return [path]
    found = []
    for root, _dirs, files in os.walk(path):
        for name in sorted(files):
            if name.endswith(".ar2v"):
                found.append(os.path.join(root, name))
    return sorted(found)


def fetch_volume(source_cfg, site, when):
    """Resolve one volume from the configured source.

    The default source is the NCEI route: volumes arrive as
    files in an order directory (see find_volumes) -- there
    is no anonymous direct-file door in that route (proof
    log section 1), so this function takes the local path
    the caller already holds. The AWS alternate is named in
    the design and gated by the config flag; anonymous
    access to it returned 403 from the build environment
    during the first proof attempt, so with the flag off
    this refuses cleanly rather than guessing.
    """
    source = source_cfg.get("source", "ncei_has")
    if source == "ncei_has":
        raise SourceUnavailable(
            "NCEI route delivers order directories, not single-file "
            "fetches; pass the order directory or volume path to "
            "find_volumes()/extract_volume()")
    if source == "aws":
        aws = source_cfg.get("aws", {})
        if not aws.get("enabled", False):
            raise SourceUnavailable(
                "AWS alternate is named but its config flag is off "
                "(radar.json); anonymous posture unverified in this "
                "environment")
        raise SourceUnavailable(
            "AWS alternate enabled but no verified anonymous route "
            "exists from this environment (403 recorded 2026-11-16); "
            "refusing rather than substituting an unnamed source")
    raise SourceUnavailable(f"unknown radar source: {source}")


# ---------------------------------------------------------------- parsing

def _load(path):
    from metpy.io import Level2File  # lazy: only the radar layer needs it
    return Level2File(path)


def census(f):
    """Per-sweep census of a parsed volume (proof addendum A2)."""
    out = []
    for i, sweep in enumerate(f.sweeps):
        els = np.array([ray[0].el_angle for ray in sweep])
        moments = sorted(k.decode() for k in sweep[0][4].keys())
        out.append({
            "sweep": i,
            "el_num": int(sweep[0][0].el_num),
            "el_median": float(np.median(els)),
            "rays": len(sweep),
            "moments": moments,
            "nyq_vel": float(sweep[0][3].nyq_vel),
            "unamb_range_km": float(sweep[0][3].unamb_range),
            "t_first_s": float(sweep[0][0].time_ms) / 1000.0,
            "t_last_s": float(sweep[-1][0].time_ms) / 1000.0,
        })
    return out


def distinct_elevations(cen):
    return sorted({round(c["el_median"], 3) for c in cen})


def select_sweep(cen):
    """Component C: among sweeps at the lowest distinct
    elevation, the first in file order carrying VEL at the
    full Doppler Nyquist (the maximum Nyquist among those
    VEL sweeps). Returns (sweep_index, detail dict)."""
    lowest = distinct_elevations(cen)[0]
    at_lowest = [c for c in cen if round(c["el_median"], 3) == lowest]
    vel = [c for c in at_lowest if "VEL" in c["moments"]]
    if not vel:
        raise ValueError("no sweep at the lowest elevation carries VEL")
    full_nyq = max(c["nyq_vel"] for c in vel)
    selected = min(c["sweep"] for c in vel if c["nyq_vel"] == full_nyq)
    detail = {
        "lowest_elevation_deg": lowest,
        "candidates": [{"sweep": c["sweep"], "has_vel": "VEL" in c["moments"],
                        "nyq_vel": c["nyq_vel"]} for c in at_lowest],
        "full_doppler_nyquist_ms": full_nyq,
        "selected_sweep": selected,
    }
    return selected, detail


def _moment_grid(sweep, moment):
    hdr = sweep[0][4][moment][0]
    ranges = hdr.first_gate + np.arange(hdr.num_gates) * hdr.gate_width
    return hdr, ranges


def extract_sector(f, sector):
    """Extract one sector's streams from a parsed volume.

    sector: {id, az_lo, az_hi, range_km} from sectors.json.
    Returns a dict with the sweep census reference, the
    Component C detail, the sector gate census, c_sigma
    (Component D), z_sigma (Component E) and the subset
    arrays for the two-lowest-tilts envelope (section 4.3
    preamble: the subset-at-ingest envelope, not a
    combination rule).
    """
    cen = census(f)
    selected, c_detail = select_sweep(cen)
    sweep = f.sweeps[selected]
    az = np.array([ray[0].az_angle for ray in sweep])
    wedge_idx = np.where((az >= sector["az_lo"]) & (az <= sector["az_hi"]))[0]

    vel_hdr, gate_ranges = _moment_grid(sweep, b"VEL")
    n_band = int(np.sum(gate_ranges <= sector["range_km"]))
    band_ranges = gate_ranges[:n_band]

    vel = np.array([sweep[i][4][b"VEL"][1][:n_band] for i in wedge_idx])
    valid = ~np.isnan(vel)

    # Component D: couplet strength on the selected sweep.
    best, best_info, pairs_eval, gate_pairs_valid = -1.0, None, 0, 0
    for k in range(len(wedge_idx) - 1):
        v1 = vel[k]
        v2 = vel[k + 1]
        both = ~np.isnan(v1) & ~np.isnan(v2)
        pairs_eval += 1
        gate_pairs_valid += int(both.sum())
        if both.any():
            d = np.abs(v2[both] - v1[both])
            j = int(np.argmax(d))
            if d[j] > best:
                gate_idx = int(np.where(both)[0][j])
                best = float(d[j])
                best_info = {
                    "az1_deg": float(az[wedge_idx[k]]),
                    "az2_deg": float(az[wedge_idx[k + 1]]),
                    "range_km": float(band_ranges[gate_idx]),
                    "v1_ms": float(v1[gate_idx]),
                    "v2_ms": float(v2[gate_idx]),
                }
    c_sigma = None
    if best_info is not None:
        c_sigma = {"value_ms": best, **best_info,
                   "ray_pairs_evaluated": pairs_eval,
                   "gate_pairs_valid": gate_pairs_valid}

    # Component E: structure stream on the same sweep.
    z_sigma = None
    if b"REF" in sweep[0][4]:
        _rhdr, ref_ranges_all = _moment_grid(sweep, b"REF")
        n_ref_band = int(np.sum(ref_ranges_all <= sector["range_km"]))
        ref = np.array([sweep[i][4][b"REF"][1][:n_ref_band] for i in wedge_idx],
                       dtype=float)
        ref_ranges = ref_ranges_all[:n_ref_band]
        valid_ref = ~np.isnan(ref)
        if valid_ref.any():
            weights = np.power(10.0, ref / 10.0)
            weights = np.where(valid_ref, weights, 0.0)
            az_rad = np.deg2rad(az[wedge_idx])[:, None]
            xs = ref_ranges[None, :] * np.sin(az_rad)
            ys = ref_ranges[None, :] * np.cos(az_rad)
            wsum = float(weights.sum())
            cx = float((weights * xs).sum() / wsum)
            cy = float((weights * ys).sum() / wsum)
            z_sigma = {
                "sector_max_ref_dbz": float(np.nanmax(ref)),
                "centroid": {
                    "azimuth_deg": float(np.degrees(math.atan2(cx, cy)) % 360.0),
                    "range_km": float(math.hypot(cx, cy)),
                },
                "valid_ref_gates": int(valid_ref.sum()),
            }
    if z_sigma is None:
        z_note = ("z_sigma not emitted for this scan: no valid "
                  "reflectivity gates inside the sector on the "
                  "selected sweep (the absence is the record)")
    else:
        z_note = ""

    subset = _subset(f, cen, sector)
    return {
        "sector_id": sector["id"],
        "site": sector["site"],
        "volume_start_utc": f.dt.isoformat() if getattr(f, "dt", None) else None,
        "component_c": c_detail,
        "selected_sweep": selected,
        "gate_census": {
            "wedge_rays": int(len(wedge_idx)),
            "gates_per_ray_in_band": n_band,
            "total_gates": int(vel.size),
            "valid_vel_gates": int(valid.sum()),
        },
        "c_sigma": c_sigma,
        "z_sigma": z_sigma,
        "z_sigma_note": z_note,
        "subset": subset,
    }


def _subset(f, cen, sector):
    """Subset-at-ingest envelope: every sweep at the two
    lowest distinct elevations, wedge rays, REF+VEL inside
    the range band (design section 4.4 discipline)."""
    els = distinct_elevations(cen)
    keep_els = set(els[:2])
    subset = {}
    for c in cen:
        if round(c["el_median"], 3) not in keep_els:
            continue
        sw = f.sweeps[c["sweep"]]
        saz = np.array([ray[0].az_angle for ray in sw])
        widx = np.where((saz >= sector["az_lo"]) & (saz <= sector["az_hi"]))[0]
        entry = {
            "azimuth": saz[widx].astype(np.float32),
            "time_ms": np.array([sw[i][0].time_ms for i in widx], dtype=np.int64),
            "el_median": np.float32(c["el_median"]),
        }
        for mom in (b"REF", b"VEL"):
            if mom in sw[0][4]:
                mh = sw[0][4][mom][0]
                gr = mh.first_gate + np.arange(mh.num_gates) * mh.gate_width
                ng = int(np.sum(gr <= sector["range_km"]))
                entry[mom.decode() + "_range_km"] = gr[:ng].astype(np.float32)
                entry[mom.decode()] = np.array(
                    [sw[i][4][mom][1][:ng] for i in widx], dtype=np.float32)
        subset[f"sweep{c['sweep']:02d}"] = entry
    return subset


def write_subset_npz(extract, path):
    np.savez_compressed(path, **extract["subset"])
    return path


def extract_volume(path, sectors):
    """Full extraction of one volume file over the sector
    table entries for its site. Site is read from the
    volume header; sectors for other sites are skipped."""
    f = _load(path)
    # Site identity: NEXRAD volume filenames begin with the
    # four-character site ID (the delivered object's own
    # property, as the proof recorded). Fall back to a
    # header attribute if one exists; otherwise UNKNOWN and
    # no sector matches.
    base = os.path.basename(path)
    prefix = base[:4].upper()
    site = prefix if prefix.isalpha() else "UNKNOWN"
    if site == "UNKNOWN":
        hdr = f.sweeps[0][0][1]
        raw = getattr(hdr, "site", None)
        if raw:
            site = raw.decode() if isinstance(raw, bytes) else str(raw)
    out = {"file": os.path.basename(path), "site": site,
           "volume_start_utc": f.dt.isoformat() if getattr(f, "dt", None) else None,
           "sectors": {}}
    for sector in sectors:
        if sector["site"] != site:
            continue
        out["sectors"][sector["id"]] = extract_sector(f, sector)
    return out


# ---------------------------------------------------------------- ODQ-4 gate

def score_radar_stream(*_args, **_kwargs):
    """Refused unconditionally. See ODQ4_REASON."""
    return {"verdict": "NOT SCORED", "reason": ODQ4_REASON}


def radar_pair_verdict(*_args, **_kwargs):
    """Refused unconditionally. See ODQ4_REASON."""
    return {"verdict": "NOT SCORED", "reason": ODQ4_REASON}
