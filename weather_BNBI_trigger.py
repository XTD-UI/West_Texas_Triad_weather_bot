"""
==============================================================================
BNBI ATMOSPHERIC EXTENSION: TRIADIC WEATHER TRIGGER & MESOSCALE STRAIN MONITOR
Target System: NOAA National Weather Service (NWS) Automated Surface Observations
Author: Tod Kizer
Mathematical Framework: Baseline-Normalized Balance Index (BNBI)
==============================================================================
Formalizes atmospheric state transitions via the Triadic Operator (P+, P-, Z0):
  - Primary Variable: Barometric Pressure Tendency (hPa / mb)
  - Secondary Multiplier: Wind Gust Kinematics (m/s)
  - States:
      * State W-P0 (Acute Precursor Compression / Severe Strain): R_Z0 >= 4.0x, |V| < 0.20
      * State W-P1 (Precursor Strain Watch / Bottleneck Alert):   R_Z0 >= 2.2x, |V| < 0.18
      * State W-D1 (Severe Cyclogenesis / Convective Drop Alert): V <= -0.20, M >= 3.0
      * State W-I1 (High-Velocity Frontal Surge / Wake Jump):     V >= +0.20, M >= 3.0
      * State W-A  (Active Dynamic Circulation):                 M >= 1.5, |V| < 0.20
      * State W-B  (Barometric Baseline / Quiescent High):       M < 1.0, |V| < 0.15, R_Z0 < 1.8
      * State W-T  (Transitional / Diurnal Tidal Drift):         Ambient Solar Tide
==============================================================================
"""

import os
import sys
import json
import re
import argparse
import csv
import io
import shutil
import time
from datetime import datetime, timedelta, timezone
import urllib.request
import urllib.parse
import urllib.error
import numpy as np

DEFAULT_TRIAD = ["KROW", "KLBB", "KMAF"]
STALE_OBS_MINUTES = 45  # observation older than this flags the station STALE

# Discord rejects message content over 2,000 characters. The card is built
# to a hard 1,900-char budget (margin under the limit); format_discord_message
# enforces it with a trim guard so an over-limit payload can never be sent.
DISCORD_CONTENT_BUDGET = 1900

# IEM ASOS mirror fallback (2026-12-09): when api.weather.gov's newest
# served observation for a station is older than MIRROR_TRIGGER_MINUTES,
# fetch_nws_station_data asks the IEM ASOS mirror of the same METAR stream
# for the same station and adopts the mirror read only if its newest
# observation is strictly newer (see _fetch_iem_mirror_read). Trigger
# justification (STALE-SOURCE-CHARACTERIZATION-2026-12-09): 20 minutes is
# less than half the 45-minute stale fence, so the mirror gets two of the
# bot's 15-minute wakes to cure a lagging station before the fence can
# cross; the API trailed the stream by ~20-47 minutes all evening on
# 2026-12-09 (median mirror lead 40 minutes), so a >20-minute API age is
# already inside the lag band, while a promptly served observation is
# normally younger than 20 minutes at fetch and never triggers a request.
MIRROR_TRIGGER_MINUTES = 20
# Reliability revision (2026-12-10): v1 fetched the mirror one station
# at a time — up to 19 sequential requests, 8-second timeout, no retry,
# every failure swallowed silently. Live in GitHub Actions roughly
# three quarters of those fetches failed invisibly, so the stale count
# barely moved (STALE-RESIDUAL-CHARACTERIZATION-2026-12-10). The fetch
# is now ONE multi-station bulk request for every triggered station,
# retried once with backoff, and every failure prints a log line
# naming the affected stations. Timeout: the full 19-station, 26-hour
# bulk response measured 1.48 s / 188 KB, so 20 s is >13x headroom for
# a slower egress; worst case (two timeouts + backoff) adds ~43 s to a
# run on a 15-minute cadence. Window: 26 hours covers the newest 24
# reports even for the slowest (hourly) stations — 24 hourly reports
# span 24 hours — matching what v1's per-station request asked for.
MIRROR_TIMEOUT_SECONDS = 20
MIRROR_RETRY_BACKOFF_SECONDS = 3
MIRROR_MAX_OBS = 24          # series cap, matching the API fetch limit=24
MIRROR_WINDOW_HOURS = 26     # IEM request window; newest 24 reports used

# Hex-approximating mesoscale mesh: Roswell NM -> Lubbock TX -> Midland TX.
# ~60-110 mi spacing. Stale stations are reported per-station but do not vote
# in the mesh network aggregates (same rule as the Kilauea tri-modality bot).
STATION_META = {
    "KROW": {"lon": -104.51, "lat": 33.31, "city": "Roswell",   "dx": -0.48, "dy":  0.00},
    "KCVS": {"lon": -103.32, "lat": 34.38, "city": "Clovis",    "dx":  0.00, "dy":  0.30},
    "KPPA": {"lon": -101.00, "lat": 35.61, "city": "Pampa",     "dx":  0.00, "dy":  0.30},
    "KAMA": {"lon": -101.72, "lat": 35.22, "city": "Amarillo",  "dx": -0.48, "dy":  0.00},
    "KCNM": {"lon": -104.26, "lat": 32.34, "city": "Carlsbad",  "dx":  0.00, "dy": -0.36},
    "KHOB": {"lon": -103.22, "lat": 32.68, "city": "Hobbs",     "dx":  0.00, "dy": -0.42},
    "KINK": {"lon": -103.20, "lat": 31.78, "city": "Wink",      "dx":  0.00, "dy": -0.34},
    "KPVW": {"lon": -101.72, "lat": 34.17, "city": "Plainview", "dx":  0.00, "dy":  0.30},
    "KCDS": {"lon": -100.28, "lat": 34.43, "city": "Childress", "dx":  0.44, "dy":  0.00},
    "KLBB": {"lon": -101.82, "lat": 33.67, "city": "Lubbock",   "dx":  0.00, "dy":  0.32},
    "KLLN": {"lon": -102.37, "lat": 33.55, "city": "Levelland", "dx":  0.00, "dy": -0.36},
    "KLUV": {"lon": -101.92, "lat": 32.76, "city": "Lamesa",    "dx": -0.44, "dy":  0.00},
    "KSNK": {"lon": -100.95, "lat": 32.69, "city": "Snyder",    "dx":  0.44, "dy":  0.00},
    "KBPG": {"lon": -101.52, "lat": 32.20, "city": "Big Spring", "dx":  0.00, "dy": -0.34},
    "KDYS": {"lon": -99.86,  "lat": 32.42, "city": "Abilene",   "dx":  0.44, "dy":  0.00},
    "KSJT": {"lon": -100.49, "lat": 31.35, "city": "San Angelo", "dx":  0.00, "dy": -0.36},
    "KMAF": {"lon": -102.21, "lat": 31.95, "city": "Midland",   "dx":  0.00, "dy": -0.34},
    "KPEQ": {"lon": -103.51, "lat": 31.38, "city": "Pecos",     "dx": -0.44, "dy":  0.00},
    "KFST": {"lon": -102.92, "lat": 30.91, "city": "Fort Stockton", "dx":  0.00, "dy": -0.36},
}
MESH_EDGES = [
    ("KROW", "KCVS"), ("KROW", "KHOB"), ("KROW", "KCNM"),
    ("KCNM", "KHOB"), ("KCVS", "KPVW"),
    ("KHOB", "KINK"), ("KHOB", "KLBB"),
    ("KINK", "KMAF"), ("KPVW", "KLBB"),
    ("KLBB", "KLUV"), ("KLBB", "KSNK"),
    ("KLLN", "KLBB"), ("KLLN", "KPVW"), ("KLLN", "KLUV"),
    ("KLUV", "KMAF"), ("KLUV", "KSNK"),
    ("KPPA", "KAMA"), ("KPPA", "KCDS"), ("KAMA", "KPVW"),
    ("KCDS", "KPVW"), ("KDYS", "KSNK"), ("KDYS", "KBPG"),
    ("KDYS", "KSJT"), ("KBPG", "KLUV"), ("KBPG", "KMAF"),
    ("KSJT", "KBPG"), ("KPEQ", "KINK"), ("KPEQ", "KFST"),
    ("KPEQ", "KMAF"), ("KFST", "KMAF"),
]
MESH_DEFAULT_STATIONS = "KROW,KCVS,KCNM,KHOB,KINK,KPVW,KLBB,KLLN,KLUV,KSNK,KMAF,KAMA,KPPA,KCDS,KDYS,KBPG,KSJT,KPEQ,KFST"
MESH_PALETTE = ["#00e676", "#ba68c8", "#ffb74d", "#4fc3f7", "#f06292",
                "#aed581", "#ff8a65", "#7986cb", "#4db6ac", "#e57373",
                "#ffd54f", "#81d4fa", "#f48fb1", "#a1887f", "#90a4ae",
                "#dce775", "#ffcc80", "#b39ddb", "#64ffda"]


class WeatherBNBITrigger:
    def __init__(self, z0_baseline=0.75, window_samples=12, alert_threshold_m=3.0):
        self.z0_baseline = float(z0_baseline)
        self.window_samples = int(window_samples)
        self.alert_threshold_m = float(alert_threshold_m)

    def compute_triadic_metrics(self, pressure_hpa_list, z0_override=None):
        p_arr = np.array(pressure_hpa_list, dtype=float)
        p_arr = p_arr[~np.isnan(p_arr)]
        n = len(p_arr)
        
        if n < 2:
            return {
                "p_current": p_arr[-1] if n > 0 else 1013.25,
                "p_plus": 0.0,
                "p_minus": 0.0,
                "z0_dynamic": 0.0,
                "ratio_z0": 1.0,
                "v_sys": 0.0,
                "m_sys": 0.0,
                "v_dot": 0.0,
                "delta_total": 0.0,
                "sample_count": n
            }

        win = p_arr[-self.window_samples:] if n > self.window_samples else p_arr
        deltas = np.diff(win)

        p_plus = float(np.sum(np.maximum(deltas, 0.0)))
        p_minus = float(np.sum(np.abs(np.minimum(deltas, 0.0))))
        z0_dyn = float(p_plus + p_minus)

        z0_ref = z0_override if z0_override is not None else self.z0_baseline
        if z0_ref <= 0:
            z0_ref = 1e-4

        denom = p_plus + p_minus + z0_ref
        v_sys = (p_plus - p_minus) / denom if denom != 0 else 0.0
        m_sys = abs(p_plus - p_minus) / z0_ref
        ratio_z0 = z0_dyn / z0_ref

        # Compute prior sub-window (2 steps back) to determine phase trajectory (V_dot)
        v_dot = 0.0
        if n >= self.window_samples + 2:
            win_prev = p_arr[-self.window_samples - 2 : -2]
            deltas_prev = np.diff(win_prev)
            p_plus_prev = float(np.sum(np.maximum(deltas_prev, 0.0)))
            p_minus_prev = float(np.sum(np.abs(np.minimum(deltas_prev, 0.0))))
            denom_prev = p_plus_prev + p_minus_prev + z0_ref
            v_prev = (p_plus_prev - p_minus_prev) / denom_prev if denom_prev != 0 else 0.0
            v_dot = v_sys - v_prev

        return {
            "p_current": float(p_arr[-1]),
            "p_plus": round(p_plus, 4),
            "p_minus": round(p_minus, 4),
            "z0_dynamic": round(z0_dyn, 4),
            "ratio_z0": round(float(ratio_z0), 2),
            "v_sys": round(float(np.clip(v_sys, -1.0, 1.0)), 4),
            "m_sys": round(float(m_sys), 4),
            "v_dot": round(float(v_dot), 4),
            "delta_total": round(float(p_arr[-1] - win[0]), 4),
            "sample_count": len(win)
        }

    def evaluate_state(self, metrics, gust_speed_ms=0.0):
        v = metrics["v_sys"]
        m = metrics["m_sys"]
        ratio_z0 = metrics.get("ratio_z0", 1.0)
        v_dot = metrics.get("v_dot", 0.0)
        
        gust_amplified = False
        effective_m = m
        if gust_speed_ms >= 20.0:
            gust_factor = 1.0 + ((gust_speed_ms - 20.0) / 10.0)
            effective_m = m * gust_factor
            gust_amplified = True

        # 1. State W-P0: Acute Atmospheric Kinetic Compression (Precursor Surge Spike)
        if ratio_z0 >= 4.0 and abs(v) < 0.20:
            return {
                "state_code": "State W-P0",
                "verdict": "Acute Kinetic Precursor Alert",
                "flag": "ACUTE_PRECURSOR_COMPRESSION",
                "severity": "CRITICAL",
                "color": 0xFF00FF,  # Magenta
                "phase": f"Extreme micro-pressure fluctuation ({ratio_z0:.1f}x Z0 floor, V={v:+.3f})",
                "outlook": "Severe atmospheric kinetic strain accumulating under confinement; rapid cyclogenesis or gust front breakout imminent.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

        # 2. State W-P1: Precursor Confinement Watch (Early Warning Bottleneck)
        elif ratio_z0 >= 2.2 and abs(v) < 0.18:
            return {
                "state_code": "State W-P1",
                "verdict": "Precursor Atmospheric Strain Watch",
                "flag": "PRECURSOR_STRAIN_WATCH",
                "severity": "WARNING",
                "color": 0xFFFF00,  # Yellow
                "phase": f"Precursor noise amplification ({ratio_z0:.1f}x Z0 floor, V={v:+.3f}, V_dot={v_dot:+.3f})",
                "outlook": "Elevated kinetic micro-fluctuation outpacing net displacement; monitor for directional pressure breakout.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

        # 3. State W-D1: Severe Cyclogenesis / Convective Drop Alert
        elif v <= -0.20 and effective_m >= self.alert_threshold_m:
            return {
                "state_code": "State W-D1",
                "verdict": "Severe Cyclogenesis / Convective Drop Alert",
                "flag": "CONVECTIVE_DEEPENING",
                "severity": "CRITICAL",
                "color": 0xFF0000,  # Red
                "phase": f"Acute barometric evacuation (V={v:+.3f}, M={effective_m:.2f}, V_dot={v_dot:+.3f})",
                "outlook": "Approaching squall line, mesolow inflow, or rapid cyclogenesis; severe turbulence/wind shift likely.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

        # 4. State W-I1: High-Velocity Frontal Surge / Wake Jump
        elif v >= 0.20 and effective_m >= self.alert_threshold_m:
            return {
                "state_code": "State W-I1",
                "verdict": "High-Velocity Frontal Surge / Wake Jump",
                "flag": "FRONTAL_SURGE",
                "severity": "CRITICAL",
                "color": 0x0055FF,  # Deep Blue
                "phase": f"Sharp density current / pressure jump (V={v:+.3f}, M={effective_m:.2f}, V_dot={v_dot:+.3f})",
                "outlook": "Cold front boundary, thunderstorm outflow gust front, or wake high passage.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

        # 5. State W-A: Active Dynamic Circulation
        elif effective_m >= 1.5:
            return {
                "state_code": "State W-A",
                "verdict": "Active Dynamic Circulation",
                "flag": "DYNAMIC_CIRCULATION",
                "severity": "ELEVATED",
                "color": 0xFFA500,  # Orange
                "phase": f"Sustained mesoscale momentum (V={v:+.3f}, M={effective_m:.2f})",
                "outlook": "Active synoptic gradient winds, frontal mixing, or passing trough.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

        # 6. State W-B: Barometric Baseline / Quiescent High
        elif effective_m < 1.0 and abs(v) < 0.15 and ratio_z0 < 1.8:
            return {
                "state_code": "State W-B",
                "verdict": "Barometric Baseline / Quiescent High",
                "flag": "QUIESCENT_EQUILIBRIUM",
                "severity": "NOMINAL",
                "color": 0x00FF00,  # Green
                "phase": f"Atmospheric isobaric equilibrium (V={v:+.3f}, M={effective_m:.2f}, R_Z0={ratio_z0:.1f}x)",
                "outlook": "Stable high pressure ridge or calm ambient airmass.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

        # 7. State W-T: Transitional Diurnal Tidal Drift
        else:
            return {
                "state_code": "State W-T",
                "verdict": "Transitional / Diurnal Tidal Drift",
                "flag": "TRANSITIONAL_DRIFT",
                "severity": "LOW",
                "color": 0x808080,  # Gray
                "phase": f"Diurnal tidal fluctuation (V={v:+.3f}, M={effective_m:.2f}, R_Z0={ratio_z0:.1f}x)",
                "outlook": "Ambient thermal solar tide oscillation within baseline bounds.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

    def evaluate_triad(self, station_data_map):
        station_evals = {}
        v_list = []
        m_list = []
        r_list = []
        v_dot_list = []
        p_latest = []

        for station_id, data in station_data_map.items():
            metrics = self.compute_triadic_metrics(data["pressures"])
            gust = data.get("gust", 0.0)
            state = self.evaluate_state(metrics, gust_speed_ms=gust)
            obs_age = data.get("obs_age_min")
            stale = obs_age is not None and obs_age > STALE_OBS_MINUTES
            station_evals[station_id] = {
                "metrics": metrics,
                "state": state,
                "gust_ms": gust,
                "latest_obs": data.get("latest", {}),
                "obs_age_min": obs_age,
                "stale": stale
            }
            if not stale:
                # Stale stations are reported per-station but excluded from the mesh vote
                v_list.append(metrics["v_sys"])
                m_list.append(metrics["m_sys"])
                r_list.append(metrics["ratio_z0"])
                v_dot_list.append(metrics["v_dot"])
                p_latest.append(metrics["p_current"])

        v_net = float(np.mean(v_list)) if v_list else 0.0
        m_net = float(np.mean(m_list)) if m_list else 0.0
        peak_ratio = float(np.max(r_list)) if r_list else 1.0
        v_dot_net = float(np.mean(v_dot_list)) if v_dot_list else 0.0
        p_gradient = float(np.max(p_latest) - np.min(p_latest)) if p_latest else 0.0
        v_divergence = float(np.max(v_list) - np.min(v_list)) if v_list else 0.0

        live_sev = [s["state"]["severity"] for s in station_evals.values() if not s.get("stale")]
        n_live = len(live_sev)
        n_total = len(station_evals)
        # Headline recalibration (Tod's ruling, 2026-12-27): the old
        # any-of-19 rule headlined CRITICAL on 87% of runs — one station
        # clearing a routine pressure-trend bar saturated the word. The
        # headline now needs 3+ live stations at or above the tier
        # (cumulative: CRITICAL stations count toward WARNING/ELEVATED),
        # and the count rides in the status line. Below-bar CRITICAL/
        # WARNING stations floor the headline at ELEVATED so a 1-2 station
        # signal is never hidden as NOMINAL. Per-station thresholds
        # and the archive schema are untouched.
        n_crit = sum(1 for s in live_sev if s == "CRITICAL")
        n_warn_up = n_crit + sum(1 for s in live_sev if s == "WARNING")
        n_elev_up = n_warn_up + sum(1 for s in live_sev if s == "ELEVATED")
        severity_counts = {"CRITICAL": n_crit, "WARNING_OR_ABOVE": n_warn_up,
                           "ELEVATED_OR_ABOVE": n_elev_up}
        if n_live == 0:
            triad_status = "STALE (All Station Feeds Stale — No Live Vote)"
            triad_color = 0x808080
            headline_count = 0
        elif n_crit >= 3:
            triad_status = (f"CRITICAL (Mesoscale Disruption Detected — "
                            f"{n_crit}/{n_total} stations critical)")
            triad_color = 0xFF0000
            headline_count = n_crit
        elif n_warn_up >= 3:
            triad_status = (f"WARNING (Precursor Atmospheric Strain Detected — "
                            f"{n_warn_up}/{n_total} stations at WARNING or above)")
            triad_color = 0xFFFF00
            headline_count = n_warn_up
        elif n_elev_up >= 3 or n_warn_up >= 1:
            triad_status = (f"ELEVATED (Mesoscale Gradient Active — "
                            f"{n_elev_up}/{n_total} stations at ELEVATED or above)")
            triad_color = 0xFFA500
            headline_count = n_elev_up
        else:
            triad_status = "NOMINAL (Regional Isobaric Equilibrium)"
            triad_color = 0x00FF00
            headline_count = n_elev_up

        return {
            "stations": station_evals,
            "v_net": round(v_net, 4),
            "m_net": round(m_net, 4),
            "peak_ratio": round(peak_ratio, 2),
            "v_dot_net": round(v_dot_net, 4),
            "p_gradient_hpa": round(p_gradient, 2),
            "v_divergence": round(v_divergence, 4),
            "triad_status": triad_status,
            "triad_color": triad_color,
            "n_live": n_live,
            "n_total": n_total,
            "severity_counts": severity_counts,
            "headline_count": headline_count,
            "timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S")
        }

    def format_discord_message(self, triad_result, field_sentence=None, field_tendency=None):
        t_str = triad_result["timestamp"]
        status = triad_result["triad_status"]
        v_net = triad_result["v_net"]
        m_net = triad_result["m_net"]
        r_peak = triad_result.get("peak_ratio", 1.0)
        v_dot = triad_result.get("v_dot_net", 0.0)
        grad = triad_result["p_gradient_hpa"]
        div = triad_result["v_divergence"]

        # Compact card (Discord length fix, 2026-12-09): Discord rejects
        # content over 2,000 chars, and the 19-station mesh pushed the old
        # layout past it (workflow runs #1632/#1633, HTTP 400). Same read,
        # tighter lines — state/severity first, one compact line per
        # station, count-only Feed Health — plus the hard budget guard at
        # the bottom so an over-limit card can never be built again.
        head = [f"**AUTOMATED ATMOSPHERIC BNBI TRIAD MONITOR ({t_str} UTC)**"]
        if field_sentence:
            head.append(f"**{field_sentence}** (triad median ΔP {field_tendency:+.1f} hPa / 3 h)")
        head.extend([
            "```text",
            f"Status: {status}",
            f"V_net {v_net:+.4f} | M_net {m_net:.4f} | V_dot {v_dot:+.4f}",
            f"R_Z0 peak {r_peak:.2f}x (alert floor 2.2x) | ΔP spread {grad:.2f} hPa | V div {div:.4f}",
            "STATION BREAKDOWN:"
        ])

        station_lines = []
        for st_id, info in triad_result["stations"].items():
            m = info["metrics"]
            st = info["state"]
            code = st["state_code"].replace("State ", "")
            gust_str = f" G:{info['gust_ms']:.1f}" if info["gust_ms"] > 0 else ""
            age = info.get("obs_age_min")
            if info.get("stale"):
                age_str = f" STALE {age:.0f}m"
            elif age is not None:
                age_str = f" {age:.0f}m"
            else:
                age_str = ""
            station_lines.append(
                f"[{st_id}] {code} P:{m['p_current']:.1f} V:{m['v_sys']:+.3f} "
                f"M:{m['m_sys']:.2f} R:{m['ratio_z0']:.1f}x{gust_str}{age_str}"
            )

        tail = []
        stale_ids = [s for s, i in triad_result["stations"].items() if i.get("stale")]
        if stale_ids:
            # Count only, never the ID list: stale stations are already
            # marked STALE on their own lines above. (Tod's settled rule:
            # the card is the alert — real reads, STALE tags, count-only
            # Feed Health; estimates stay on the Uniserve page only.)
            tail.append(
                f"Feed Health: {len(stale_ids)} stations STALE "
                f"(>{STALE_OBS_MINUTES}m; not voting)"
            )
        tail.extend([
            f"Mesh Vote: {triad_result.get('n_live', '?')}/{triad_result.get('n_total', '?')} live (stale excluded from vote)",
            f"Baseline Z0: {self.z0_baseline:.2f} hPa (Diurnal Tide Floor)",
            "Data Feed: Live NOAA NWS api.weather.gov (GitHub Actions)",
            "```"
        ])

        def assemble(kept_lines, omitted):
            lines = head + list(kept_lines)
            if omitted:
                lines.append(f"+{omitted} more stations (full breakdown: Uniserve page)")
            return "\n".join(lines + tail)

        # Hard budget guard: if the full card still exceeds the budget,
        # drop station lines from the END of the station section — the
        # state header and the tail never give — and replace them with an
        # explicit count line. A card that already fits is returned
        # exactly as built; the guard never alters a fitting card.
        message = assemble(station_lines, 0)
        kept = len(station_lines)
        while len(message) > DISCORD_CONTENT_BUDGET and kept > 0:
            kept -= 1
            message = assemble(station_lines[:kept], len(station_lines) - kept)
        return message


def _iem_float(row, key):
    """Parse one IEM ASOS CSV field; 'M', '', and absent all mean missing."""
    try:
        v = row.get(key)
        if v is None:
            return None
        v = str(v).strip()
        if v in ("", "M"):
            return None
        return float(v)
    except Exception:
        return None


def _iem_pressure_hpa(row):
    """The bot's pressure derivation mapped onto IEM fields, same chain as
    the api.weather.gov path: altimeter first — IEM `alti` (inHg) x 33.8639,
    the established identity — then sea-level pressure (IEM `mslp`, already
    in hPa; the API path's seaLevelPressure arrives in Pa and is divided by
    100). The API path's third fallback (station barometricPressure) has no
    IEM equivalent in this field set: a row with neither alti nor mslp
    yields no pressure."""
    p_val = None
    alti = _iem_float(row, "alti")
    if alti is not None:
        p_val = alti * 33.8639
    else:
        p_val = _iem_float(row, "mslp")
    if p_val is not None and not np.isnan(p_val) and 970.0 <= p_val <= 1050.0:
        return float(p_val)
    return None


def _iem_latest_props(row, obs_dt):
    """Synthesize an api.weather.gov-shaped properties dict for one IEM
    observation, so every downstream consumer (the archiver's per-station
    fields) reads a mirror read exactly as it reads an API read. All values
    come from this single observation. IEM serves imperial units: tmpf/dwpf
    in degF (converted to degC here, matching the API's degC values),
    sknt/gust in knots (converted to m/s), relh in percent, drct in
    degrees."""
    def q(value, unit):
        return {"value": value, "unitCode": unit}

    tmpf = _iem_float(row, "tmpf")
    dwpf = _iem_float(row, "dwpf")
    relh = _iem_float(row, "relh")
    drct = _iem_float(row, "drct")
    sknt = _iem_float(row, "sknt")
    return {
        "timestamp": obs_dt.strftime("%Y-%m-%dT%H:%M:%S+00:00"),
        "temperature": q(None if tmpf is None else (tmpf - 32.0) * 5.0 / 9.0,
                         "wmoUnit:degC"),
        "dewpoint": q(None if dwpf is None else (dwpf - 32.0) * 5.0 / 9.0,
                      "wmoUnit:degC"),
        "relativeHumidity": q(relh, "wmoUnit:percent"),
        "windSpeed": q(None if sknt is None else sknt * 0.514444,
                       "wmoUnit:m_s-1"),
        "windDirection": q(drct, "wmoUnit:degree_(angle)"),
    }


def _build_iem_mirror_read(by_dt, now_utc):
    """Build one station's mirror read from its parsed IEM rows
    ({obs_dt: row}), shaped exactly like the api.weather.gov read.
    Returns ((read_dict, newest_obs_dt), None) on success or
    (None, reason) when no usable read exists — the caller logs the
    reason, so a missing mirror read is never invisible."""
    if not by_dt:
        return None, "no mirror rows in the request window"
    times = sorted(by_dt)[-MIRROR_MAX_OBS:]
    rows = [by_dt[t] for t in times]
    newest_dt = times[-1]
    if _iem_pressure_hpa(rows[-1]) is None:
        # The newest mirror observation's pressure — the bot's primary
        # variable — has no IEM equivalent. Degrade the whole station
        # to the API read rather than mixing sources or times.
        return None, ("newest mirror observation "
                      f"{newest_dt.strftime('%Y-%m-%dT%H:%M:%SZ')} has no "
                      "pressure equivalent (alti/mslp missing)")
    pressures = []
    max_gust = 0.0
    for row in rows:
        p_val = _iem_pressure_hpa(row)
        if p_val is not None:
            pressures.append(p_val)
        gust_kt = _iem_float(row, "gust")
        if gust_kt is not None:
            gust_ms = gust_kt * 0.514444
            if gust_ms > max_gust:
                max_gust = gust_ms
    if not pressures:
        return None, "no usable pressure values in mirror rows"
    obs_age_min = (now_utc - newest_dt).total_seconds() / 60.0
    read = {"pressures": pressures, "gust": max_gust,
            "latest": _iem_latest_props(rows[-1], newest_dt),
            "obs_age_min": obs_age_min}
    return (read, newest_dt), None


def _fetch_iem_mirror_reads(station_ids, now_utc):
    """Mirror reads for every station in station_ids from ONE
    multi-station IEM ASOS request (2026-12-10 reliability revision).

    v1 issued one sequential request per triggered station with an
    8-second timeout, no retry, and every failure swallowed silently;
    live in GitHub Actions roughly three quarters of those fetches
    failed invisibly, while the identical code succeeded 57/57 from a
    quiet network (STALE-RESIDUAL-CHARACTERIZATION-2026-12-10). One
    bulk request removes the sequential burst, one retry with backoff
    absorbs a dropped response, and every failure prints a log line
    naming the affected stations and the exception — "no mirror
    errors" is never again true merely by construction.

    Returns {station_id: (read_dict, newest_obs_dt) or None}. Never
    raises: a None entry degrades that station to its api.weather.gov
    read, so a mirror problem can never make a run worse than the
    unpatched bot — but it is no longer silent about it."""
    station_ids = list(station_ids)
    if not station_ids:
        return {}
    start = now_utc - timedelta(hours=MIRROR_WINDOW_HOURS)
    params = [("station", sid) for sid in station_ids]
    params += [("data", "valid"), ("data", "tmpf"), ("data", "dwpf"),
               ("data", "relh"), ("data", "drct"), ("data", "sknt"),
               ("data", "gust"), ("data", "alti"), ("data", "mslp"),
               ("year1", str(start.year)), ("month1", str(start.month)),
               ("day1", str(start.day)), ("hour1", str(start.hour)),
               ("minute1", str(start.minute)),
               ("year2", str(now_utc.year)), ("month2", str(now_utc.month)),
               ("day2", str(now_utc.day)), ("hour2", str(now_utc.hour)),
               ("minute2", str(now_utc.minute)),
               ("tz", "Etc/UTC"), ("format", "onlycomma"),
               ("latlon", "no"), ("elev", "no"), ("missing", "M"),
               ("trace", "T"), ("direct", "no"),
               ("report_type", "1"), ("report_type", "2")]
    url = ("https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py?"
           + urllib.parse.urlencode(params))
    # IEM may label rows with or without the leading K (KMAF vs MAF);
    # map either form back to the requested station id.
    key_for = {}
    for sid in station_ids:
        key_for[sid] = sid
        if sid.startswith("K") and len(sid) == 4:
            key_for.setdefault(sid[1:], sid)
    text = None
    for attempt in (1, 2):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "(WeatherBNBITriadMonitor/1.0, research-telemetry@bnbi.org)"})
            with urllib.request.urlopen(req, timeout=MIRROR_TIMEOUT_SECONDS) as resp:
                text = resp.read().decode("utf-8", errors="replace")
            lines = text.splitlines()
            header = lines[0] if lines else ""
            if "station" not in header or "valid" not in header:
                raise ValueError(
                    f"malformed IEM response (header: {header[:80]!r})")
            break
        except Exception as e:
            text = None
            detail = f"{type(e).__name__}: {e}"
            if attempt == 1:
                print(f"[!] IEM ASOS mirror bulk fetch failed for "
                      f"{', '.join(station_ids)} (attempt 1/2): {detail} — "
                      f"retrying in {MIRROR_RETRY_BACKOFF_SECONDS}s")
                time.sleep(MIRROR_RETRY_BACKOFF_SECONDS)
            else:
                print(f"[!] IEM ASOS mirror bulk fetch failed for "
                      f"{', '.join(station_ids)} (attempt 2/2): {detail} — "
                      f"keeping api.weather.gov reads for these stations")
    if text is None:
        return {sid: None for sid in station_ids}
    rows_by_station = {sid: {} for sid in station_ids}
    for row in csv.DictReader(io.StringIO(text)):
        sid = key_for.get((row.get("station") or "").strip().upper())
        if sid is None:
            continue
        try:
            obs_dt = datetime.strptime((row.get("valid") or "").strip(),
                                       "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc)
        except Exception:
            continue
        if obs_dt > now_utc + timedelta(minutes=2):
            continue  # not yet real; cannot be the latest read
        by_dt = rows_by_station[sid]
        # Duplicate timestamps (report types 1+2 can overlap): keep
        # the row that carries a pressure.
        if obs_dt not in by_dt or (
                _iem_pressure_hpa(by_dt[obs_dt]) is None
                and _iem_pressure_hpa(row) is not None):
            by_dt[obs_dt] = row
    reads = {}
    for sid in station_ids:
        entry, reason = _build_iem_mirror_read(rows_by_station[sid], now_utc)
        if entry is None:
            print(f"[!] {sid}: IEM ASOS mirror returned no usable read "
                  f"({reason}); keeping api.weather.gov read")
        reads[sid] = entry
    usable = sum(1 for entry in reads.values() if entry is not None)
    print(f"[+] IEM ASOS mirror: one bulk request for "
          f"{len(station_ids)} station(s), {usable} usable read(s)")
    return reads


def _adopt_mirror_read(station_id, api_result, api_obs_dt, mirror):
    """Strictly-newer, whole-read adoption — unchanged from v1: a
    mirror read replaces the API read whole, never field-by-field,
    and only when its newest observation is strictly newer. The
    provenance line is v1's, verbatim; a checked-but-not-newer mirror
    now also leaves a line, so a future residual can tell fetch
    failure from mirror lag in the log alone."""
    if mirror is None:
        return api_result
    mirror_read, mirror_obs_dt = mirror
    api_str = (api_obs_dt.strftime("%Y-%m-%dT%H:%M:%SZ")
               if api_obs_dt is not None else "none")
    if api_obs_dt is None or mirror_obs_dt > api_obs_dt:
        print(f"[+] {station_id}: IEM ASOS mirror supplied the read "
              f"(mirror obs {mirror_obs_dt.strftime('%Y-%m-%dT%H:%M:%SZ')} "
              f"newer than api.weather.gov obs {api_str})")
        return mirror_read
    print(f"[+] {station_id}: IEM ASOS mirror checked — newest mirror obs "
          f"{mirror_obs_dt.strftime('%Y-%m-%dT%H:%M:%SZ')} not newer than "
          f"api.weather.gov obs {api_str}; keeping api.weather.gov read")
    return api_result


def _mirror_triggered(api_obs_dt, now_utc):
    """Trigger rule, unchanged from v1: consult the mirror when the
    API's newest served observation is older than
    MIRROR_TRIGGER_MINUTES, or the API served nothing at all."""
    if api_obs_dt is None:
        return True
    return (now_utc - api_obs_dt).total_seconds() / 60.0 > MIRROR_TRIGGER_MINUTES


def _fetch_api_station_data(station_id, limit=24):
    """One station's read from api.weather.gov (the bot's primary
    source), exactly as the unpatched bot fetched it. Returns
    (result, api_obs_dt): api_obs_dt is the newest served
    observation's timestamp, or None if the API served nothing
    usable."""
    url = f"https://api.weather.gov/stations/{station_id}/observations?limit={limit}"
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "(WeatherBNBITriadMonitor/1.0, research-telemetry@bnbi.org)"}
    )
    result = {"pressures": [], "gust": 0.0, "latest": {}}
    api_obs_dt = None
    try:
        with urllib.request.urlopen(req, timeout=12) as response:
            data = json.loads(response.read().decode("utf-8"))
            features = data.get("features", [])
            pressures = []
            max_gust = 0.0
            latest_obs = {}

            for f in reversed(features):
                props = f.get("properties") or {}

                baro = (props.get("barometricPressure") or {}).get("value")
                slp = (props.get("seaLevelPressure") or {}).get("value")

                p_val = None
                raw_msg = str(props.get("rawMessage") or "")
                m_alt = re.search(r'\bA(\d{4})\b', raw_msg)
                if m_alt:
                    inhg = float(m_alt.group(1)) / 100.0
                    p_val = inhg * 33.8639
                elif slp is not None:
                    p_val = slp / 100.0
                elif baro is not None and (baro / 100.0) > 980.0:
                    p_val = baro / 100.0

                if p_val is not None and not np.isnan(p_val) and 970.0 <= p_val <= 1050.0:
                    pressures.append(p_val)

                gust = (props.get("windGust") or {}).get("value")
                if gust is not None:
                    unit = (props.get("windGust") or {}).get("unitCode", "")
                    gust_ms = gust / 3.6 if "km_h" in unit else gust
                    if gust_ms > max_gust:
                        max_gust = gust_ms

            if features:
                latest_obs = features[0].get("properties", {})

            # Observation age (minutes) — guards against silently re-reporting a stalled feed
            obs_age_min = None
            try:
                ts = latest_obs.get("timestamp")
                if ts:
                    api_obs_dt = datetime.fromisoformat(str(ts).replace("Z", "+00:00"))
                    obs_age_min = (datetime.now(timezone.utc) - api_obs_dt).total_seconds() / 60.0
            except Exception:
                api_obs_dt = None
                obs_age_min = None

            result = {"pressures": pressures, "gust": max_gust, "latest": latest_obs,
                      "obs_age_min": obs_age_min}
    except Exception as e:
        print(f"[!] Warning: Failed fetching NOAA observations for {station_id}: {e}")
        result = {"pressures": [], "gust": 0.0, "latest": {}}
        api_obs_dt = None
    return result, api_obs_dt


def fetch_nws_station_data(station_id, limit=24):
    """One station's read: api.weather.gov first, IEM ASOS mirror
    fallback when the API copy is older than MIRROR_TRIGGER_MINUTES
    (or absent), adopted only if strictly newer. Any mirror failure
    degrades to the API read — logged, never silent, never fatal."""
    result, api_obs_dt = _fetch_api_station_data(station_id, limit=limit)
    try:
        now_utc = datetime.now(timezone.utc)
        if _mirror_triggered(api_obs_dt, now_utc):
            mirror = _fetch_iem_mirror_reads([station_id], now_utc).get(station_id)
            result = _adopt_mirror_read(station_id, result, api_obs_dt, mirror)
    except Exception as e:
        # The fallback can never break the run — but after the
        # 2026-12-10 reliability revision it is never silent either.
        print(f"[!] {station_id}: IEM ASOS mirror fallback failed "
              f"({type(e).__name__}: {e}); keeping api.weather.gov read")
    return result


def fetch_all_station_data(station_list):
    """Every station's read for one run. API reads are fetched per
    station as before; then ONE bulk IEM ASOS mirror request covers
    every station whose API copy triggered the fallback (none
    triggered, no request at all), and adoption is strictly-newer,
    whole-read, per station — the v1 rule, on a reliable fetch."""
    station_data = {}
    api_obs_dts = {}
    for st in station_list:
        print(f"[+] Fetching NOAA telemetry for {st}...")
        station_data[st], api_obs_dts[st] = _fetch_api_station_data(st)
    try:
        now_utc = datetime.now(timezone.utc)
        triggered = [st for st in station_list
                     if _mirror_triggered(api_obs_dts[st], now_utc)]
        if triggered:
            mirrors = _fetch_iem_mirror_reads(triggered, now_utc)
            for st in triggered:
                station_data[st] = _adopt_mirror_read(
                    st, station_data[st], api_obs_dts[st], mirrors.get(st))
    except Exception as e:
        print(f"[!] IEM ASOS mirror fallback failed "
              f"({type(e).__name__}: {e}); keeping api.weather.gov reads")
    return station_data


# ---------------------------------------------------------------------------
# Field dashboard (redesign, 2026-11-26): state sentence + deviation map +
# north-to-south deviation strip. RENDERING ONLY — the BNBI metrics, alert
# thresholds and state machine above are untouched, and the data source is
# the same api.weather.gov endpoint. Any failure in this lane is caught in
# main() and falls back to render_triad_dashboard, so a render bug can never
# silence the bot.
# ---------------------------------------------------------------------------

FIELD_MAP_LON = (-107.0, -99.0)
FIELD_MAP_LAT = (30.5, 36.0)
FIELD_FRESH_MINUTES = 45  # obs older than this = station has no current reading
FIELD_OUTLINE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                  "data", "tx_nm_outline.json")


def _nws_pressure(props):
    """Bot's pressure derivation (same logic as fetch_nws_station_data)."""
    baro = (props.get("barometricPressure") or {}).get("value")
    slp = (props.get("seaLevelPressure") or {}).get("value")
    p_val = None
    raw_msg = str(props.get("rawMessage") or "")
    m_alt = re.search(r"\bA(\d{4})\b", raw_msg)
    if m_alt:
        inhg = float(m_alt.group(1)) / 100.0
        p_val = inhg * 33.8639
    elif slp is not None:
        p_val = slp / 100.0
    elif baro is not None and (baro / 100.0) > 980.0:
        p_val = baro / 100.0
    if p_val is not None and not np.isnan(p_val) and 970.0 <= p_val <= 1050.0:
        return float(p_val)
    return None


def _nws_wind_ms(props, field):
    w = props.get(field) or {}
    v = w.get("value")
    if v is None:
        return None
    unit = w.get("unitCode", "")
    return v / 3.6 if "km_h" in unit else v


def fetch_nws_history(station_id, hours=4):
    """Timestamped observations for the last `hours` hours, from the same
    api.weather.gov observations endpoint (start/end window form).
    Returns a time-sorted list of (datetime, pressure_hpa, gust_ms,
    sustained_ms); any value may be None per observation."""
    end = datetime.now(timezone.utc)
    start = end - timedelta(hours=hours)
    url = (f"https://api.weather.gov/stations/{station_id}/observations"
           f"?start={start.strftime('%Y-%m-%dT%H:%M:%SZ')}"
           f"&end={end.strftime('%Y-%m-%dT%H:%M:%SZ')}&limit=500")
    obs = []
    pages = 0
    while url and pages < 10:
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "(WeatherBNBITriadMonitor/1.0, research-telemetry@bnbi.org)"}
        )
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        for f in data.get("features", []):
            props = f.get("properties") or {}
            ts = props.get("timestamp")
            if not ts:
                continue
            try:
                dt = datetime.fromisoformat(str(ts).replace("Z", "+00:00"))
            except Exception:
                continue
            obs.append((dt, _nws_pressure(props),
                        _nws_wind_ms(props, "windGust"),
                        _nws_wind_ms(props, "windSpeed")))
        url = (data.get("pagination") or {}).get("next")
        pages += 1
    obs.sort(key=lambda r: r[0])
    return obs


def _field_ns_order(station_ids):
    """North-to-south strip order from STATION_META; stations within 0.05 deg
    latitude of each other are ordered west before east."""
    ids = [s for s in station_ids if s in STATION_META]
    by_lat = sorted(ids, key=lambda s: -STATION_META[s]["lat"])
    ordered, i = [], 0
    while i < len(by_lat):
        j = i
        while (j + 1 < len(by_lat)
               and abs(STATION_META[by_lat[j + 1]]["lat"]
                       - STATION_META[by_lat[i]]["lat"]) <= 0.05):
            j += 1
        ordered.extend(sorted(by_lat[i:j + 1], key=lambda s: STATION_META[s]["lon"]))
        i = j + 1
    return ordered


def compute_field_summary(history, station_ids):
    """State sentence + latest deviations from timestamped history.

    Tendency: triad median pressure now vs 3 hours earlier (obs nearest each
    reference time, within 45 min). Wind: median across stations of each
    station's strongest gust in the last 3 hours; if no station reported a
    gust, sustained wind is used instead and the subtitle says so. A station
    with no observation within 45 min of the latest mesh reading has NO
    CURRENT READING: it is excluded from the median and the field."""
    all_ts = [dt for obs in history.values() for dt, *_ in obs]
    if not all_ts:
        raise ValueError("no observations in history window")
    t_ref = max(all_ts)

    def nearest(sid, target):
        best, best_d = None, None
        for dt, p, _g, _s in history.get(sid, []):
            if p is None:
                continue
            d = abs((dt - target).total_seconds()) / 60.0
            if d <= FIELD_FRESH_MINUTES and (best_d is None or d < best_d):
                best, best_d = p, d
        return best

    p_now, p_then = {}, {}
    for sid in station_ids:
        p_now[sid] = nearest(sid, t_ref)
        p_then[sid] = nearest(sid, t_ref - timedelta(hours=3))
    reporting = [s for s in station_ids if p_now[s] is not None]
    down = [s for s in station_ids if p_now[s] is None]
    if len(reporting) < 3:
        raise ValueError(f"too few stations reporting ({len(reporting)}) for a field read")

    med_now = float(np.median([p_now[s] for s in reporting]))
    devs = {s: (float(p_now[s] - med_now) if p_now[s] is not None else float("nan"))
            for s in station_ids}

    both = [s for s in reporting if p_then[s] is not None]
    if both:
        tendency = float(np.median([p_now[s] for s in both])
                         - np.median([p_then[s] for s in both]))
    else:
        tendency = 0.0

    recent = t_ref - timedelta(hours=3)
    gust_peaks, sust_peaks = [], []
    for sid in station_ids:
        gs = [g for dt, _p, g, _s in history.get(sid, []) if dt > recent and g is not None]
        ss = [s for dt, _p, _g, s in history.get(sid, []) if dt > recent and s is not None]
        if gs:
            gust_peaks.append(max(gs))
        if ss:
            sust_peaks.append(max(ss))
    if gust_peaks:
        wind_val = float(np.median(gust_peaks))
        wind_phrase = f"strongest gusts lately {wind_val:.0f} m/s"
    else:
        wind_val = float(np.median(sust_peaks)) if sust_peaks else 0.0
        wind_phrase = f"typical wind lately (no gusts reported) {wind_val:.0f} m/s"

    # State sentence — first matching rule wins (design frozen in the mock).
    if tendency <= -2.0:
        sentence = "FRONT PASSAGE — pressure dropping fast across the triad"
    elif tendency >= 2.0:
        sentence = "PRESSURE CLIMBING — high pressure building in across the triad"
    elif wind_val >= 15.0:
        sentence = "WINDY AND UNSETTLED — gusts up across the mesh"
    elif abs(tendency) <= 1.0:
        sentence = "CALM AND STEADY — pressure holding level across the triad"
    else:
        direction = "up" if tendency > 0 else "down"
        sentence = f"QUIET DRIFT — pressure easing {direction} slowly"
    subtitle = (f"Triad median pressure changed {tendency:+.1f} hPa in the last 3 hours · "
                f"{wind_phrase} · {t_ref - timedelta(hours=3):%Y-%m-%d %H:%M} "
                f"to {t_ref:%Y-%m-%d %H:%M} (UTC)")

    return {
        "sentence": sentence,
        "subtitle": subtitle,
        "tendency": tendency,
        "wind_ms": wind_val,
        "t_ref": t_ref,
        "devs": devs,
        "reporting": reporting,
        "down": down,
        "order": _field_ns_order(station_ids),
    }


# ---------------------------------------------------------------------------
# Adaptive posting cadence (2026-11-26): the workflow wakes the bot every
# 15 minutes, but the routine Discord card posts on the hour when quiet and
# at the full 15-minute cadence while escalated — never faster. Escalation
# is recomputed from scratch each run off the triad-median pressure series
# rebuilt from the same fetched history: NO state file, no memory between
# runs. The 2-hour lookback in rule (a) is the de-escalation hysteresis —
# escalation persists until the drastic move is more than 2 hours past and
# rules (b)/(c) are clear. The gate wraps ONLY the routine card dispatch in
# main(); it never changes what is computed or rendered, and any failure
# inside the gate defaults to POST (fail-open).
# ---------------------------------------------------------------------------

CADENCE_1H_THRESHOLD_HPA = 1.5    # rule (a): |dP| over a 1 h span ending in the last 2 h
CADENCE_3H_THRESHOLD_HPA = 3.0    # rule (b): |dP| over the 3 h ending now
CADENCE_LOOKBACK_HOURS = 2        # rule (a) ends window = de-escalation hysteresis
CADENCE_SERIES_HOURS = 5          # median-series window rebuilt each run
CADENCE_STEP_MINUTES = 10         # median-series grid step
# Rule (c): the bot's own network alert verdicts from evaluate_triad — the
# W-state severities CRITICAL (W-P0/W-D1/W-I1) and WARNING (W-P1). ELEVATED
# (W-A) does not by itself escalate; the pressure rules catch real moves.
CADENCE_ALERT_PREFIXES = ("CRITICAL", "WARNING")


def build_median_pressure_series(history, station_ids,
                                 hours=CADENCE_SERIES_HOURS,
                                 step_minutes=CADENCE_STEP_MINUTES):
    """Triad-median pressure series on a regular grid ending at the newest
    observation in `history`. Each grid point uses the same freshness rule
    as compute_field_summary (per-station observation nearest the grid time
    within FIELD_FRESH_MINUTES; median across reporting stations); grid
    points with fewer than 3 reporting stations are omitted. Returns a
    time-sorted list of (datetime, pressure_hpa)."""
    all_ts = [dt for obs in history.values() for dt, *_ in obs]
    if not all_ts:
        raise ValueError("no observations in history window")
    t_end = max(all_ts)
    t_start = t_end - timedelta(hours=hours)

    def median_at(target):
        vals = []
        for sid in station_ids:
            best, best_d = None, None
            for dt, p, _g, _s in history.get(sid, []):
                if p is None:
                    continue
                d = abs((dt - target).total_seconds()) / 60.0
                if d <= FIELD_FRESH_MINUTES and (best_d is None or d < best_d):
                    best, best_d = p, d
            if best is not None:
                vals.append(best)
        if len(vals) < 3:
            return None
        return float(np.median(vals))

    series = []
    t = t_start
    while t <= t_end:
        v = median_at(t)
        if v is not None:
            series.append((t, v))
        t += timedelta(minutes=step_minutes)
    if not series or series[-1][0] != t_end:
        v = median_at(t_end)
        if v is not None:
            series.append((t_end, v))
    series.sort(key=lambda r: r[0])
    return series


def cadence_decision(series, alert_active, t_eval):
    """Pure cadence decision on a triad-median pressure series.
    Returns (escalated, rule) with rule in {"alert-state", "3h-change",
    "1h-change", None}. Raises ValueError when the series cannot support
    the pressure checks — the caller treats that as POST (fail-open)."""
    if alert_active:
        return True, "alert-state"
    if not series:
        raise ValueError("empty median series")

    def value_at(target, tol_minutes=15):
        best, best_d = None, None
        for dt, p in series:
            d = abs((dt - target).total_seconds()) / 60.0
            if d <= tol_minutes and (best_d is None or d < best_d):
                best, best_d = p, d
        return best

    # Rule (b): |dP| over the 3 hours ending now.
    p_now = value_at(t_eval)
    p_3h = value_at(t_eval - timedelta(hours=3))
    if p_now is None or p_3h is None:
        raise ValueError("median series does not span the 3-hour cadence window")
    if abs(p_now - p_3h) >= CADENCE_3H_THRESHOLD_HPA:
        return True, "3h-change"

    # Rule (a): any 1-hour change whose end falls within the last 2 hours.
    window_start = t_eval - timedelta(hours=CADENCE_LOOKBACK_HOURS)
    checked = False
    for t_end, p_end in series:
        if window_start <= t_end <= t_eval:
            p_start = value_at(t_end - timedelta(hours=1))
            if p_start is None:
                continue
            checked = True
            if abs(p_end - p_start) >= CADENCE_1H_THRESHOLD_HPA:
                return True, "1h-change"
    if not checked:
        raise ValueError("no evaluable 1-hour change ends within the last 2 hours")
    return False, None


def evaluate_cadence_gate(history, station_ids, triad_result, run_start):
    """Decide whether this run posts its routine Discord card.
    Returns (should_post, note). FAIL-OPEN: a held post requires positive
    evidence of quiet AND an off-hour slot; any problem in the cadence
    computation returns (True, ...). The on-hour slot is minute < 15 of
    `run_start` in UTC — the workflow cron ('*/15 * * * *', GitHub Actions)
    and every timestamp in this bot are UTC."""
    try:
        status = (triad_result or {}).get("triad_status", "")
        alert_active = status.startswith(CADENCE_ALERT_PREFIXES)
        series = build_median_pressure_series(history, station_ids)
        if not series:
            raise ValueError("empty median series")
        t_eval = series[-1][0]
        escalated, rule = cadence_decision(series, alert_active, t_eval)
        if escalated:
            return True, f"escalated ({rule}) — posting at 15-minute cadence"
        if run_start.minute < 15:
            return True, "quiet, on-hour slot — posting routine hourly card"
        return False, "quiet and off-hour"
    except Exception as e:
        return True, f"cadence check unavailable ({e}) — posting (fail-open)"


def _load_tx_nm_rings():
    """TX/NM outline rings from data/tx_nm_outline.json. Graceful fallback:
    any problem returns [] and the map renders without state borders."""
    try:
        with open(FIELD_OUTLINE_PATH) as fh:
            gj = json.load(fh)
        rings = []
        for feat in gj.get("features", []):
            geom = feat.get("geometry") or {}
            if geom.get("type") == "Polygon":
                rings.append(geom["coordinates"][0])
            elif geom.get("type") == "MultiPolygon":
                rings.extend(p[0] for p in geom["coordinates"])
        return [np.asarray(r, dtype=float) for r in rings]
    except Exception as e:
        print(f"[!] TX/NM outline unavailable ({e}); map renders without state borders.")
        return []


def _gaussian_blur(field, sigma_cells):
    """Separable gaussian blur (numpy only), edge-padded."""
    radius = max(1, int(3 * sigma_cells))
    x = np.arange(-radius, radius + 1)
    kern = np.exp(-(x ** 2) / (2 * sigma_cells ** 2))
    kern /= kern.sum()
    out = field
    for axis in (0, 1):
        padded = np.pad(out, [(radius, radius) if a == axis else (0, 0)
                              for a in range(2)], mode="edge")
        out = np.apply_along_axis(
            lambda m: np.convolve(m, kern, mode="valid"), axis, padded)
    return out


def render_field_dashboard(field, station_ids, output_filename="field_dashboard.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Polygon as MplPolygon

    devs = field["devs"]
    down = set(field["down"])
    reporting = [s for s in field["reporting"] if s in STATION_META]
    ordered = field["order"]
    t_ref = field["t_ref"]
    time_label = t_ref.strftime("%H:%M")
    if len(reporting) < 3:
        raise ValueError("too few reporting stations with coordinates to map")

    # ---- interpolate the deviation field (IDW power 2 + smoothing) --------
    gx = np.linspace(FIELD_MAP_LON[0], FIELD_MAP_LON[1], 220)
    gy = np.linspace(FIELD_MAP_LAT[0], FIELD_MAP_LAT[1], 150)
    GX, GY = np.meshgrid(gx, gy)
    coslat = np.cos(np.radians(33.3))
    sx = np.array([STATION_META[s]["lon"] for s in reporting])
    sy = np.array([STATION_META[s]["lat"] for s in reporting])
    sv = np.array([devs[s] for s in reporting])
    dx = (GX[:, :, None] - sx[None, None, :]) * coslat
    dy = GY[:, :, None] - sy[None, None, :]
    dist = np.sqrt(dx ** 2 + dy ** 2)
    w = 1.0 / np.maximum(dist, 1e-6) ** 2
    ffield = (w * sv[None, None, :]).sum(axis=2) / w.sum(axis=2)
    ffield = _gaussian_blur(ffield, sigma_cells=4.0)
    nearest_d = dist.min(axis=2)
    field_disp = np.where(nearest_d <= 2.6, ffield, np.nan)

    # ---- figure ------------------------------------------------------------
    BG, PANEL, BLUE, TEXT, MUTED = "#12151c", "#1a1f2c", "#64b5f6", "#cfd8dc", "#90a4ae"
    fig = plt.figure(figsize=(13, 11), facecolor=BG)
    gs = fig.add_gridspec(2, 1, height_ratios=[3.6, 1.7], hspace=0.42,
                          left=0.085, right=0.885, top=0.86, bottom=0.098)
    fig.suptitle(field["sentence"], color="white", fontsize=17, weight="bold", y=0.978)
    fig.text(0.5, 0.945, field["subtitle"], color=MUTED, fontsize=10.5, ha="center")

    # ===== MAIN PANEL — THE MAP =====
    axm = fig.add_subplot(gs[0], facecolor=PANEL)
    state_rings = _load_tx_nm_rings()
    for ring in state_rings:
        axm.add_patch(MplPolygon(ring, closed=True, facecolor="#202635",
                                 edgecolor="none", zorder=1))
    if state_rings:
        state_label_kw = dict(color="#b0bec5", fontsize=10.5, weight="bold",
                              ha="center", va="center", zorder=7,
                              bbox=dict(facecolor=BG, alpha=0.55,
                                        edgecolor="none", pad=1.6))
        axm.text(-105.9, 35.35, "NEW\nMEXICO", **state_label_kw)
        axm.text(-99.7, 33.9, "TEXAS", **state_label_kw)

    # the bubble: soft filled contours of the deviation field
    div_cmap = LinearSegmentedColormap.from_list(
        "dev", ["#b71c1c", "#ef5350", "#5b2a30", "#232a3a",
                "#2c4a6b", "#42a5f5", "#90caf9"])
    vmax = max(1.8, float(np.max(np.abs(sv))))
    base_levels = [-1.8, -1.2, -0.8, -0.5, -0.25, -0.08,
                   0.08, 0.25, 0.5, 0.8, 1.2, 1.8]
    levels = [l for l in base_levels if abs(l) < vmax]
    if vmax > 1.8:
        levels = [-vmax] + levels + [vmax]
    axm.contourf(GX, GY, field_disp, levels=levels, cmap=div_cmap,
                 alpha=0.88, zorder=3, antialiased=True)
    # the boundary: zero line of the field, dashed white on the bubble's edge
    zero = axm.contour(GX, GY, field_disp, levels=[0.0], colors="white",
                       linestyles="--", linewidths=1.7, zorder=4)
    try:
        axm.clabel(zero, fmt={0.0: "indicative boundary"}, fontsize=8.5,
                   inline=True, inline_spacing=6)
    except Exception:
        pass

    # state borders on top of the field, so the map reads as a map
    for ring in state_rings:
        axm.plot(ring[:, 0], ring[:, 1], color="#90a4ae", lw=1.2,
                 alpha=0.9, zorder=5)

    # stations: SOLID dots in flat colors (blue above median, red below,
    # light grey on it). No current reading = HOLLOW white ring, the only
    # hollow marker on the map.
    for sid in ordered:
        m = STATION_META[sid]
        if sid in down:
            axm.scatter([m["lon"]], [m["lat"]], s=150, zorder=6,
                        facecolors="none", edgecolor="white", linewidth=1.8)
            continue
        d = devs[sid]
        if abs(d) < 0.05:
            d = 0.0
        dot_color = "#42a5f5" if d > 0 else ("#ef5350" if d < 0 else "#b0bec5")
        axm.scatter([m["lon"]], [m["lat"]], s=120, zorder=6,
                    c=[dot_color], edgecolor="white", linewidth=1.3)
    label_off = {  # (dx, dy, ha) in degrees
        "KCVS": (-0.12, 0.16, "right"),
        "KPVW": (0.12, 0.14, "left"),
        "KLBB": (0.13, -0.05, "left"),
        "KROW": (-0.12, 0.22, "right"),
        "KLUV": (0.10, -0.30, "left"),
        "KSNK": (0.12, 0.10, "left"),
        "KHOB": (0.0, 0.27, "center"),
        "KCNM": (-0.12, 0.02, "right"),
        "KMAF": (0.12, -0.10, "left"),
        "KINK": (-0.12, -0.10, "right"),
    }
    for sid in ordered:
        m = STATION_META[sid]
        dxl, dyl, ha = label_off.get(sid, (0.12, 0.14, "left"))
        axm.text(m["lon"] + dxl, m["lat"] + dyl, f"{sid} · {m['city']}",
                 color="white", fontsize=8.8, weight="bold", ha=ha,
                 va="center", zorder=7,
                 bbox=dict(facecolor=BG, alpha=0.55, edgecolor="none", pad=1.2))

    axm.set_xlim(*FIELD_MAP_LON)
    axm.set_ylim(*FIELD_MAP_LAT)
    axm.set_aspect(1.0 / coslat, adjustable="box")
    axm.set_title(f"THE MESH ON THE MAP — latest pressure vs the triad median "
                  f"({time_label} UTC)", color=BLUE, fontsize=11.5, weight="bold", pad=10)
    axm.set_xticks([-106, -104, -102, -100])
    axm.set_xticklabels(["106°W", "104°W", "102°W", "100°W"],
                        color=MUTED, fontsize=9)
    axm.set_yticks([31, 32, 33, 34, 35, 36])
    axm.set_yticklabels(["31°N", "32°N", "33°N", "34°N", "35°N", "36°N"],
                        color=MUTED, fontsize=9)
    axm.tick_params(colors=MUTED)
    axm.grid(True, color="#ffffff", alpha=0.05, ls=":")
    for sp in axm.spines.values():
        sp.set_color("#37474f")
    legend = axm.legend(handles=[
        Patch(facecolor="#42a5f5", alpha=0.85,
              label="Above the triad median — the bubble"),
        Patch(facecolor="#ef5350", alpha=0.85,
              label="Below the triad median"),
        Line2D([0], [0], color="white", lw=1.7, ls="--",
               label="Indicative boundary — where readings flip from above "
                     "to below the triad median (coarse: 19 stations)"),
        Line2D([0], [0], color="white", lw=0, marker="o", markersize=9,
               markerfacecolor="none", markeredgewidth=1.6,
               label="Hollow = station has no current reading"),
    ], loc="lower left", facecolor=PANEL, edgecolor="#37474f",
        labelcolor=TEXT, fontsize=8.8)
    legend.get_frame().set_alpha(0.92)
    legend.set_zorder(8)

    # ===== BOTTOM — north-to-south deviation strip =====
    ax2 = fig.add_subplot(gs[1], facecolor=PANEL)
    pos2 = ax2.get_position()
    ax2.set_position([0.125, pos2.y0, 0.885 - 0.125, pos2.height])
    xmax = max(1.75, float(np.ceil(np.max(np.abs(sv)) * 1.3 * 4) / 4))
    ypos = np.arange(len(ordered))[::-1]
    for y, sid in zip(ypos, ordered):
        d = devs[sid]
        if sid in down or np.isnan(d):  # station down: no bar, say so
            ax2.text(0.08, y, "no current reading", color=MUTED, fontsize=9.5,
                     style="italic", va="center")
            continue
        if abs(d) < 0.05:
            d = 0.0
        color = "#42a5f5" if d >= 0 else "#ef5350"
        ax2.barh(y, d, color=color, height=0.55, edgecolor=TEXT, lw=0.8)
        label = f"{d:+.1f}"
        if d >= 0:
            ax2.text(d + 0.06, y, label, color=TEXT, fontsize=10, weight="bold", va="center")
        else:
            ax2.text(d - 0.06, y, label, color=TEXT, fontsize=10, weight="bold",
                     va="center", ha="right")
    ax2.axvline(0, color="white", lw=1.0, ls=(0, (4, 3)))
    ax2.set_yticks(list(ypos))
    ax2.set_yticklabels([f"{sid} · {STATION_META[sid]['city']}" for sid in ordered],
                        color=TEXT, fontsize=9.5, weight="bold")
    ax2.set_xlim(-xmax, xmax)
    ax2.set_title("STATION PRESSURE DEVIATION (hPa vs triad median) — stations ordered north to south "
                  "(a front sweeps down this list)",
                  color=BLUE, fontsize=11, weight="bold", pad=10)
    ax2.set_xlabel(f"+ above the median · − below the median · latest reading {time_label} UTC",
                   color=MUTED, fontsize=9.5)
    ax2.tick_params(axis="x", colors=MUTED, labelsize=9)
    ax2.tick_params(axis="y", length=0)
    ax2.grid(True, axis="x", color="#ffffff", alpha=0.07, ls=":")
    for sp in ax2.spines.values():
        sp.set_color("#37474f")
    ytrans = ax2.get_yaxis_transform()
    ax2.text(1.012, ypos[0], "NORTH ▲", transform=ytrans, color=BLUE,
             fontsize=9.5, weight="bold", va="center", ha="left", clip_on=False)
    ax2.text(1.012, ypos[-1], "SOUTH ▼", transform=ytrans, color=BLUE,
             fontsize=9.5, weight="bold", va="center", ha="left", clip_on=False)

    # caption under the map: the gap-filling convention, in plain words
    fig.canvas.draw()
    mpos = axm.get_position()
    fig.text((mpos.x0 + mpos.x1) / 2, mpos.y0 - 0.040,
             "Boundary is read from the pattern across stations — a station with "
             "no current reading shows hollow and the field fills across it.",
             color=MUTED, fontsize=9.3, style="italic", ha="center")

    fig.text(0.5, 0.050,
             f"Data: NOAA NWS api.weather.gov · {len(station_ids)}-station "
             "West Texas / SE New Mexico mesh",
             color="#78909c", fontsize=9, weight="bold", ha="center")
    fig.text(0.5, 0.028,
             "Map boundary: the zero line of the station pressure deviations, interpolated "
             "(inverse-distance weighting, smoothed) across the mesh,",
             color="#78909c", fontsize=8.2, ha="center")
    fig.text(0.5, 0.007,
             "blanked far from any station — indicative only; with 19 stations the true "
             "frontal position can sit well away from this line.",
             color="#78909c", fontsize=8.2, ha="center")

    fig.savefig(output_filename, dpi=150, facecolor=BG)
    plt.close(fig)
    return output_filename


def render_triad_dashboard(station_data, triad_result, output_filename="triad_dashboard.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    result_ids = list(triad_result["stations"].keys())
    map_ids = [s for s in STATION_META if s in triad_result["stations"]]

    fig = plt.figure(figsize=(14, 8.2), facecolor='#12151c')
    gs = fig.add_gridspec(2, 2, width_ratios=(1.35, 1.0), height_ratios=(1.2, 1.0))

    # 1. Panel 1 (Left, full height): Spatial Mesh Map
    ax_map = fig.add_subplot(gs[:, 0], facecolor='#1a1f2c')

    def node_color_for(st_id):
        st_info = triad_result["stations"].get(st_id, {})
        if st_info.get("stale"):
            return '#616161'  # gray: stale feed
        st_code = st_info.get("state", {}).get("state_code", "")
        v_val = st_info.get("metrics", {}).get("v_sys", 0.0)
        if "W-P0" in st_code:
            return '#e040fb'
        if "W-P1" in st_code:
            return '#ffd700'
        if "W-D1" in st_code:
            return '#ff5252'
        if "W-I1" in st_code:
            return '#29b6f6'
        return '#00e676' if abs(v_val) < 0.15 else ('#29b6f6' if v_val > 0 else '#ff5252')

    # Draw mesh edges
    for a, b in MESH_EDGES:
        if a in map_ids and b in map_ids:
            ma, mb = STATION_META[a], STATION_META[b]
            ax_map.plot((ma["lon"], mb["lon"]), (ma["lat"], mb["lat"]),
                        color='#455a64', linestyle='--', lw=1.2, zorder=1)

    for st_id in map_ids:
        meta = STATION_META[st_id]
        st_info = triad_result["stations"].get(st_id, {})
        v_val = st_info.get("metrics", {}).get("v_sys", 0.0)
        p_val = st_info.get("metrics", {}).get("p_current", 1013.0)
        color = node_color_for(st_id)
        stale_tag = "\nSTALE" if st_info.get("stale") else ""
        ax_map.scatter(meta["lon"], meta["lat"], color=color, s=200,
                       edgecolors='white', lw=1.2, zorder=3)
        label_text = f"{meta['city']}\n({st_id}){stale_tag}\n{p_val:.1f} hPa\nV: {v_val:+.2f}"
        ax_map.text(meta["lon"] + meta["dx"], meta["lat"] + meta["dy"], label_text,
                    color='#cfd8dc', fontsize=8, weight='bold', ha='center', va='center',
                    bbox=dict(boxstyle='round,pad=0.25', facecolor='#12151c',
                              edgecolor='#37474f', alpha=0.85))

    ax_map.set_title("SPATIAL MESH ATMOSPHERIC TENSOR", color='#64b5f6', fontsize=11, weight='bold', pad=10)
    ax_map.set_xlim(-105.5, -99.2)
    ax_map.set_ylim(30.4, 36.2)
    ax_map.set_xlabel("Longitude (°W)", color='#90a4ae', fontsize=9)
    ax_map.set_ylabel("Latitude (°N)", color='#90a4ae', fontsize=9)
    ax_map.tick_params(colors='#90a4ae')
    for s in ax_map.spines.values():
        s.set_color('#37474f')
    ax_map.grid(True, linestyle=':', color='#37474f', alpha=0.5)

    # 2. Panel 2 (Top Right): Bounded Balance Bars (all stations)
    ax_bars = fig.add_subplot(gs[0, 1], facecolor='#1a1f2c')
    v_vals = [triad_result["stations"].get(s, {}).get("metrics", {}).get("v_sys", 0.0) for s in result_ids]
    bar_colors = ['#29b6f6' if v >= 0 else '#ff5252' for v in v_vals]
    y_pos = list(range(len(result_ids)))
    ax_bars.barh(y_pos, v_vals, color=bar_colors, height=0.55, edgecolor='#cfd8dc', lw=1)
    ax_bars.axvline(0, color='#90a4ae', linestyle='--', lw=1)
    ax_bars.set_yticks(y_pos)
    ax_bars.set_yticklabels(
        [f"{s} ({STATION_META[s]['city']})" if s in STATION_META else s for s in result_ids],
        color='#cfd8dc', fontsize=8.5, weight='bold')
    ax_bars.set_xlim(-1.05, 1.05)
    ax_bars.set_title(f"DIRECTIONAL BALANCE INDEX V ∈ [-1, +1] | Net: {triad_result['v_net']:+.3f}",
                      color='#64b5f6', fontsize=11, weight='bold', pad=8)
    ax_bars.tick_params(colors='#90a4ae')
    for s in ax_bars.spines.values():
        s.set_color('#37474f')
    ax_bars.grid(True, linestyle=':', color='#37474f', alpha=0.4)

    # 3. Panel 3 (Bottom Right): Waveforms — alert stations bold, quiet dimmed
    ax_lines = fig.add_subplot(gs[1, 1], facecolor='#1a1f2c')
    ALERT_CODES = ("W-P0", "W-P1", "W-D1", "W-I1", "W-A")
    def is_alert(st_id):
        code = triad_result["stations"].get(st_id, {}).get("state", {}).get("state_code", "")
        return any(a in code for a in ALERT_CODES)
    # quiet stations first (barely-there context, no legend entries)
    for i, st_id in enumerate(result_ids):
        pressures = station_data.get(st_id, {}).get("pressures", [])
        if pressures and not is_alert(st_id):
            ax_lines.plot(range(len(pressures)), pressures,
                          color=MESH_PALETTE[i % len(MESH_PALETTE)], lw=0.8, alpha=0.15)
    # alert stations on top (bold, these carry the legend)
    for i, st_id in enumerate(result_ids):
        pressures = station_data.get(st_id, {}).get("pressures", [])
        if pressures and is_alert(st_id):
            ax_lines.plot(range(len(pressures)), pressures, label=st_id,
                          color=MESH_PALETTE[i % len(MESH_PALETTE)], lw=2.6, alpha=1.0)

    ax_lines.set_title(f"{len(result_ids)}-STATION PRESSURE TRAJECTORIES (ΔP: {triad_result['p_gradient_hpa']:.2f} hPa)",
                       color='#64b5f6', fontsize=11, weight='bold', pad=8)
    ax_lines.set_ylabel("Pressure (hPa)", color='#90a4ae', fontsize=9)
    ax_lines.set_xlabel("Observation Steps", color='#90a4ae', fontsize=9)
    ax_lines.tick_params(colors='#90a4ae')
    for s in ax_lines.spines.values():
        s.set_color('#37474f')
    ax_lines.grid(True, linestyle=':', color='#37474f', alpha=0.4)
    import matplotlib.lines as mlines
    quiet_proxy = mlines.Line2D([], [], color='#9aa5b1', lw=0.8, alpha=0.5, label='quiet stations')
    handles, labels = ax_lines.get_legend_handles_labels()
    if handles:
        handles.append(quiet_proxy); labels.append('quiet stations')
        legend = ax_lines.legend(handles, labels, facecolor='#12151c', edgecolor='#37474f', fontsize=8)
        for text in legend.get_texts():
            text.set_color('#cfd8dc')

    # Overall Footer Disclaimer
    fig.text(0.5, 0.015,
             f"STATUS: {triad_result['triad_status']}  |  M_net: {triad_result['m_net']:.4f}  |  "
             f"R_Z0: {triad_result.get('peak_ratio', 1.0):.1f}x  |  "
             f"VOTE: {triad_result.get('n_live', '?')}/{triad_result.get('n_total', '?')} live  |  NOAA NWS",
             ha='center', fontsize=9, color='#90a4ae', weight='bold')

    layout_rect = (0.0, 0.03, 1.0, 0.98)
    plt.tight_layout(rect=layout_rect)
    plt.savefig(output_filename, dpi=160, facecolor=fig.get_facecolor(), bbox_inches='tight')
    plt.close()
    return output_filename


def send_discord_alert(webhook_url, content, image_path=None):
    if not webhook_url or not str(webhook_url).strip():
        print("[!] DISCORD_WEBHOOK_URL is empty or not set. Printing to console:")
        print(content)
        return False

    import requests
    try:
        if image_path and os.path.exists(image_path):
            with open(image_path, "rb") as f:
                data = {"payload_json": json.dumps({"content": content})}
                files = {"file": ("triad_dashboard.png", f, "image/png")}
                res = requests.post(webhook_url, data=data, files=files, timeout=15)
        else:
            res = requests.post(webhook_url, json={"content": content}, timeout=10)

        if res.status_code in [200, 204]:
            print(f"[+] Discord dispatch successful (Status {res.status_code}).")
            return True
        else:
            print(f"[!] Discord dispatch failed (Status {res.status_code}): {res.text}")
            return False
    except Exception as e:
        print(f"[!] Discord dispatch error: {e}")
        return False


# ---------------------------------------------------------------------------
# Run archiver (2026-12-03, YouTube build step 1): after each run's read and
# render, append one CSV row per station and save a copy of the rendered
# card. Purely additive — every part is failure-isolated, so an archive
# error can never break, delay, or alter the Discord post or the cadence
# gate. No math, threshold, cadence, gate, or render code is touched.
#
# Staleness is preserved per station (observation timestamp, age in
# minutes, stale flag). A stale station is a HOLE in the field — the honest
# read of where the mesh was blind — and the archive keeps it a hole:
# future re-renders and animation must NOT interpolate across stale
# stations to fill it. A station whose fetch returned no observation at
# all is archived as stale with its observation-derived fields blank (the
# metrics defaults for an empty series are code fallbacks, not readings).
# ---------------------------------------------------------------------------

_ARCHIVE_BASE = os.path.dirname(os.path.abspath(__file__))
ARCHIVE_CSV_PATH = os.path.join(_ARCHIVE_BASE, "data", "station_reads.csv")
ARCHIVE_CARDS_DIR = os.path.join(_ARCHIVE_BASE, "cards")

ARCHIVE_CSV_COLUMNS = [
    "run_ts_utc", "station_id", "obs_ts_utc", "obs_age_min", "stale",
    "pressure_hpa", "temperature_c", "temperature_f", "dewpoint_c",
    "relative_humidity_pct", "wind_speed_ms", "wind_dir_deg",
    "wind_gust_ms", "pressure_samples", "v_sys", "ratio_z0",
    "severity", "state_code", "field_dev_hpa",
]


def _obs_prop(props, field):
    """Numeric value of an api.weather.gov observation property, or None."""
    try:
        v = (props.get(field) or {}).get("value")
        return None if v is None else float(v)
    except Exception:
        return None


def _obs_temp_c(props):
    """Latest temperature in degC (the API serves wmoUnit:degC; a degF
    unitCode is converted defensively), or None."""
    try:
        w = props.get("temperature") or {}
        v = w.get("value")
        if v is None:
            return None
        v = float(v)
        if "degF" in str(w.get("unitCode") or ""):
            return (v - 32.0) * 5.0 / 9.0
        return v
    except Exception:
        return None


def _blank_if_no_obs(value, has_obs):
    return value if has_obs else ""


def archive_run(run_start, station_ids, triad_result, image_file, field=None):
    """Archive this run: one CSV row per station + a copy of the card PNG.
    The CSV half and the PNG half are isolated from each other, and neither
    can raise into main()."""
    run_ts = run_start.strftime("%Y-%m-%dT%H:%M:%SZ")
    devs = {}
    if field is not None:
        try:
            devs = field.get("devs") or {}
        except Exception:
            devs = {}

    # --- per-station CSV rows -------------------------------------------
    try:
        rows = []
        for sid in station_ids:
            info = (triad_result.get("stations") or {}).get(sid) or {}
            metrics = info.get("metrics") or {}
            state = info.get("state") or {}
            props = info.get("latest_obs") or {}
            obs_ts = props.get("timestamp") or ""
            has_obs = bool(obs_ts)
            stale = bool(info.get("stale")) or not has_obs
            temp_c = _obs_temp_c(props) if has_obs else None
            dew_c = _obs_prop(props, "dewpoint") if has_obs else None
            rh = _obs_prop(props, "relativeHumidity") if has_obs else None
            wind_ms = _nws_wind_ms(props, "windSpeed") if has_obs else None
            wind_dir = _obs_prop(props, "windDirection") if has_obs else None
            dev = devs.get(sid)
            if dev is not None and isinstance(dev, float) and np.isnan(dev):
                dev = None  # no current reading: the hole stays blank
            pressure = metrics.get("p_current", "")
            if has_obs and pressure != "":
                pressure = round(float(pressure), 2)
            gust = info.get("gust_ms", "")
            if has_obs and gust != "":
                gust = round(float(gust), 1)
            rows.append({
                "run_ts_utc": run_ts,
                "station_id": sid,
                "obs_ts_utc": obs_ts,
                "obs_age_min": ("" if info.get("obs_age_min") is None
                                else round(float(info["obs_age_min"]), 1)),
                "stale": stale,
                "pressure_hpa": _blank_if_no_obs(pressure, has_obs),
                "temperature_c": "" if temp_c is None else round(temp_c, 1),
                "temperature_f": ("" if temp_c is None
                                  else round(temp_c * 9.0 / 5.0 + 32.0, 1)),
                "dewpoint_c": "" if dew_c is None else round(dew_c, 1),
                "relative_humidity_pct": "" if rh is None else round(rh, 1),
                "wind_speed_ms": "" if wind_ms is None else round(wind_ms, 1),
                "wind_dir_deg": "" if wind_dir is None else wind_dir,
                "wind_gust_ms": _blank_if_no_obs(gust, has_obs),
                "pressure_samples": metrics.get("sample_count", ""),
                "v_sys": metrics.get("v_sys", ""),
                "ratio_z0": metrics.get("ratio_z0", ""),
                "severity": state.get("severity", ""),
                "state_code": state.get("state_code", ""),
                "field_dev_hpa": "" if dev is None else round(float(dev), 2),
            })
        os.makedirs(os.path.dirname(ARCHIVE_CSV_PATH), exist_ok=True)
        write_header = (not os.path.exists(ARCHIVE_CSV_PATH)
                        or os.path.getsize(ARCHIVE_CSV_PATH) == 0)
        with open(ARCHIVE_CSV_PATH, "a", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=ARCHIVE_CSV_COLUMNS)
            if write_header:
                writer.writeheader()
            writer.writerows(rows)
        print(f"[+] Archived {len(rows)} station rows to "
              f"{os.path.relpath(ARCHIVE_CSV_PATH)}")
    except Exception as e:
        print(f"[!] Archiver: CSV append failed ({e}); continuing.")

    # --- rendered card PNG ------------------------------------------------
    try:
        if image_file and os.path.exists(image_file):
            day_dir = os.path.join(ARCHIVE_CARDS_DIR,
                                   run_start.strftime("%Y-%m-%d"))
            os.makedirs(day_dir, exist_ok=True)
            dest = os.path.join(day_dir,
                                run_start.strftime("%H%M%SZ") + ".png")
            shutil.copyfile(image_file, dest)
            print(f"[+] Archived card image to {os.path.relpath(dest)}")
        else:
            print("[!] Archiver: no rendered card image to archive.")
    except Exception as e:
        print(f"[!] Archiver: card save failed ({e}); continuing.")


def main():
    run_start = datetime.now(timezone.utc)
    parser = argparse.ArgumentParser(description="Atmospheric BNBI Triad Monitor")
    parser.add_argument("--stations", default=MESH_DEFAULT_STATIONS, help="Comma-separated station IDs")
    parser.add_argument("--webhook-url", default=None, help="Discord Webhook URL")
    args = parser.parse_args()

    webhook_url = args.webhook_url or os.environ.get("DISCORD_WEBHOOK_URL") or os.environ.get("DISCORD_WEBHOOK_URL_2")

    station_list = [s.strip().upper() for s in args.stations.split(",") if s.strip()]
    print(f"[+] Initializing BNBI Triad Monitor across: {', '.join(station_list)}")

    station_data = fetch_all_station_data(station_list)

    monitor = WeatherBNBITrigger()
    triad_result = monitor.evaluate_triad(station_data)

    # Field summary for the redesigned dashboard (state sentence + latest
    # deviations). Rendering support only; any failure leaves the legacy
    # flow untouched.
    field = None
    history = {}
    try:
        for st in station_list:
            print(f"[+] Fetching 5-hour history for {st}...")
            history[st] = fetch_nws_history(st, hours=5)
        field = compute_field_summary(history, station_list)
        print(f"[+] Field read: {field['sentence']}")
    except Exception as e:
        print(f"[!] Field summary unavailable ({e}); legacy dashboard will be used.")
        field = None

    message = monitor.format_discord_message(
        triad_result,
        field_sentence=field["sentence"] if field else None,
        field_tendency=field["tendency"] if field else None)

    print("\n--- FORMATTED DISCORD PAYLOAD ---")
    print(message)
    print("---------------------------------\n")

    # Render the redesigned field dashboard; on ANY render failure fall back
    # to the legacy dashboard so a figure bug can never silence the bot.
    image_file = None
    if field is not None:
        try:
            print("[+] Rendering field dashboard (map + deviation strip)...")
            image_file = render_field_dashboard(field, station_list)
        except Exception as e:
            print(f"[!] Field dashboard render failed ({e}); falling back to legacy dashboard.")
            image_file = None
    if image_file is None:
        print("[+] Rendering Atmospheric Triad Dashboard Image...")
        image_file = render_triad_dashboard(station_data, triad_result)

    # Run archiver (2026-12-03, additive + failure-isolated): record this
    # run's per-station reads and rendered card for the YouTube timelapse
    # build. Runs on EVERY run, whatever the cadence gate decides below,
    # and can never affect the gate or the post.
    try:
        archive_run(run_start, station_list, triad_result, image_file,
                    field=field)
    except Exception as e:
        print(f"[!] Archiver failed ({e}); continuing.")

    # Adaptive cadence gate: the workflow wakes the bot every 15 minutes,
    # but the routine card posts hourly when quiet and every run while
    # escalated. The gate wraps ONLY this routine dispatch — there is no
    # separate alert post in this bot (card and alerts are one post, and an
    # active alert state escalates via cadence rule (c), so nothing is ever
    # suppressed during an alert). On any doubt the gate posts (fail-open).
    should_post, cadence_note = evaluate_cadence_gate(
        history, station_list, triad_result, run_start)
    if should_post:
        print(f"CADENCE: {cadence_note}.")
        # Dispatch Text + Image Embed to Discord
        send_discord_alert(webhook_url, message, image_path=image_file)
    else:
        print("CADENCE: quiet/off-hour — routine post held "
              "(cadence: hourly while quiet, 15-minute while escalated).")


if __name__ == "__main__":
    main()
