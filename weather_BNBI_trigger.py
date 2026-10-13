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
from datetime import datetime, timezone
import urllib.request
import urllib.error
import numpy as np

DEFAULT_TRIAD = ["KROW", "KLBB", "KMAF"]
STALE_OBS_MINUTES = 45  # observation older than this flags the station STALE

# Hex-approximating mesoscale mesh: Roswell NM -> Lubbock TX -> Midland TX.
# ~60-110 mi spacing. Stale stations are reported per-station but do not vote
# in the mesh network aggregates (same rule as the Kilauea tri-modality bot).
STATION_META = {
    "KROW": {"lon": -104.51, "lat": 33.31, "city": "Roswell",   "dx": -0.48, "dy":  0.00},
    "KCVS": {"lon": -103.32, "lat": 34.38, "city": "Clovis",    "dx":  0.00, "dy":  0.30},
    "KCNM": {"lon": -104.26, "lat": 32.34, "city": "Carlsbad",  "dx":  0.00, "dy": -0.36},
    "KHOB": {"lon": -103.22, "lat": 32.68, "city": "Hobbs",     "dx":  0.00, "dy": -0.42},
    "KINK": {"lon": -103.20, "lat": 31.78, "city": "Wink",      "dx":  0.00, "dy": -0.34},
    "KPVW": {"lon": -101.72, "lat": 34.17, "city": "Plainview", "dx":  0.00, "dy":  0.30},
    "KLBB": {"lon": -101.82, "lat": 33.67, "city": "Lubbock",   "dx":  0.00, "dy":  0.32},
    "KLUV": {"lon": -101.92, "lat": 32.76, "city": "Lamesa",    "dx": -0.44, "dy":  0.00},
    "KSNK": {"lon": -100.95, "lat": 32.69, "city": "Snyder",    "dx":  0.44, "dy":  0.00},
    "KMAF": {"lon": -102.21, "lat": 31.95, "city": "Midland",   "dx":  0.00, "dy": -0.34},
}
MESH_EDGES = [
    ("KROW", "KCVS"), ("KROW", "KHOB"), ("KROW", "KCNM"),
    ("KCNM", "KHOB"), ("KCVS", "KPVW"),
    ("KHOB", "KINK"), ("KHOB", "KLBB"),
    ("KINK", "KMAF"), ("KPVW", "KLBB"),
    ("KLBB", "KLUV"), ("KLBB", "KSNK"),
    ("KLUV", "KMAF"), ("KLUV", "KSNK"),
]
MESH_DEFAULT_STATIONS = "KROW,KCVS,KCNM,KHOB,KINK,KPVW,KLBB,KLUV,KSNK,KMAF"
MESH_PALETTE = ["#00e676", "#ba68c8", "#ffb74d", "#4fc3f7", "#f06292",
                "#aed581", "#ff8a65", "#7986cb", "#4db6ac", "#e57373"]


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
        if n_live == 0:
            triad_status = "STALE (All Station Feeds Stale — No Live Vote)"
            triad_color = 0x808080
        elif any(s == "CRITICAL" for s in live_sev):
            triad_status = "CRITICAL (Mesoscale Disruption Detected)"
            triad_color = 0xFF0000
        elif any(s == "WARNING" for s in live_sev):
            triad_status = "WARNING (Precursor Atmospheric Strain Detected)"
            triad_color = 0xFFFF00
        elif any(s == "ELEVATED" for s in live_sev):
            triad_status = "ELEVATED (Mesoscale Gradient Active)"
            triad_color = 0xFFA500
        else:
            triad_status = "NOMINAL (Regional Isobaric Equilibrium)"
            triad_color = 0x00FF00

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
            "timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S")
        }

    def format_discord_message(self, triad_result):
        t_str = triad_result["timestamp"]
        status = triad_result["triad_status"]
        v_net = triad_result["v_net"]
        m_net = triad_result["m_net"]
        r_peak = triad_result.get("peak_ratio", 1.0)
        v_dot = triad_result.get("v_dot_net", 0.0)
        grad = triad_result["p_gradient_hpa"]
        div = triad_result["v_divergence"]

        lines = [
            f"**AUTOMATED ATMOSPHERIC BNBI TRIAD MONITOR ({t_str} UTC)**",
            "```text",
            f"Regional Status     : {status}",
            f"Triad Network V_net : {v_net:+.4f} (Bounded [-1, +1]) | V_dot: {v_dot:+.4f}",
            f"Triad Network M_net : {m_net:.4f}",
            f"Precursor Ratio R_Z0: {r_peak:.2f}x Baseline (Alert Floor: 2.2x)",
            f"Spatial Gradient ΔP : {grad:.2f} hPa (Max Triad Delta)",
            f"Directional Spread  : {div:.4f} (V Divergence)",
            "-------------------------------------------------------------",
            "STATION BREAKDOWN:"
        ]

        for st_id, info in triad_result["stations"].items():
            m = info["metrics"]
            st = info["state"]
            code = st["state_code"].replace("State ", "")
            gust_str = f" G:{info['gust_ms']:.1f}" if info["gust_ms"] > 0 else ""
            age = info.get("obs_age_min")
            if info.get("stale"):
                age_str = f" | STALE {age:.0f}m"
            elif age is not None:
                age_str = f" | {age:.0f}m"
            else:
                age_str = ""
            # single-line per station: 10-station mesh must stay under Discord's 2000-char limit
            lines.append(
                f"[{st_id}] {code} | P:{m['p_current']:.1f} V:{m['v_sys']:+.3f} "
                f"M:{m['m_sys']:.2f} R:{m['ratio_z0']:.1f}x{gust_str}{age_str}"
            )
        stale_ids = [s for s, i in triad_result["stations"].items() if i.get("stale")]
        if stale_ids:
            lines.append(
                f"Feed Health       : STALE — {', '.join(stale_ids)} obs older than "
                f"{STALE_OBS_MINUTES}m; alerts on stale stations are not live"
            )

        lines.append(
            f"Mesh Vote         : {triad_result.get('n_live', '?')}/{triad_result.get('n_total', '?')} stations live (stale excluded from network vote)"
        )
        lines.extend([
            "-------------------------------------------------------------",
            f"Baseline Noise (Z0) : {self.z0_baseline:.2f} hPa (Diurnal Tide Floor)",
            "Data Feed           : Live NOAA NWS api.weather.gov",
            "Host Platform       : GitHub Actions (Continuous Cron 24/7)",
            "```"
        ])
        return "\n".join(lines)


def fetch_nws_station_data(station_id, limit=24):
    url = f"https://api.weather.gov/stations/{station_id}/observations?limit={limit}"
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "(WeatherBNBITriadMonitor/1.0, research-telemetry@bnbi.org)"}
    )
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
                    obs_dt = datetime.fromisoformat(str(ts).replace("Z", "+00:00"))
                    obs_age_min = (datetime.now(timezone.utc) - obs_dt).total_seconds() / 60.0
            except Exception:
                obs_age_min = None

            return {"pressures": pressures, "gust": max_gust, "latest": latest_obs,
                    "obs_age_min": obs_age_min}
    except Exception as e:
        print(f"[!] Warning: Failed fetching NOAA observations for {station_id}: {e}")
        return {"pressures": [], "gust": 0.0, "latest": {}}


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
    ax_map.set_xlim(-105.4, -100.1)
    ax_map.set_ylim(31.2, 35.0)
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

def main():
    parser = argparse.ArgumentParser(description="Atmospheric BNBI Triad Monitor")
    parser.add_argument("--stations", default=MESH_DEFAULT_STATIONS, help="Comma-separated station IDs")
    parser.add_argument("--webhook-url", default=None, help="Discord Webhook URL")
    args = parser.parse_args()

    webhook_url = args.webhook_url or os.environ.get("DISCORD_WEBHOOK_URL") or os.environ.get("DISCORD_WEBHOOK_URL_2")

    station_list = [s.strip().upper() for s in args.stations.split(",") if s.strip()]
    print(f"[+] Initializing BNBI Triad Monitor across: {', '.join(station_list)}")

    station_data = {}
    for st in station_list:
        print(f"[+] Fetching NOAA telemetry for {st}...")
        station_data[st] = fetch_nws_station_data(st)

    monitor = WeatherBNBITrigger()
    triad_result = monitor.evaluate_triad(station_data)
    message = monitor.format_discord_message(triad_result)

    print("\n--- FORMATTED DISCORD PAYLOAD ---")
    print(message)
    print("---------------------------------\n")

    # Render Visual Dashboard Image Card
    print("[+] Rendering Atmospheric Triad Dashboard Image...")
    image_file = render_triad_dashboard(station_data, triad_result)

    # Dispatch Text + Image Embed to Discord
    send_discord_alert(webhook_url, message, image_path=image_file)


if __name__ == "__main__":
    main()
