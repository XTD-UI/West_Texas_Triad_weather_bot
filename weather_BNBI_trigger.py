"""
==============================================================================
BNBI ATMOSPHERIC EXTENSION: TRIADIC WEATHER TRIGGER & MESOSCALE STRAIN MONITOR
Target System: NOAA National Weather Service (NWS) Automated Surface Observations
Author: Tod Kizer
==============================================================================
Formalizes atmospheric state transitions via the Triadic Operator (P+, P-, Z0):
  - Primary Variable: Barometric Pressure Tendency (hPa / mb)
  - Secondary Multiplier: Wind Gust Kinematics (m/s)
  - States:
      * State W-D1 (Severe Cyclogenesis / Convective Drop Alert): V <= -0.20, M >= 3.0
      * State W-I1 (High-Velocity Frontal Surge / Wake Jump):     V >= +0.20, M >= 3.0
      * State W-A  (Active Dynamic Circulation):                M >= 1.5, |V| < 0.20
      * State W-B  (Barometric Baseline / Quiescent High):       M < 1.0, |V| < 0.15
==============================================================================
"""

import os
import sys
import json
import argparse
from datetime import datetime, timezone
import urllib.request
import urllib.error
import numpy as np

DEFAULT_TRIAD = ["KROW", "KLBB", "KMAF"]

class WeatherBNBITrigger:
    def __init__(self, z0_baseline=0.75, window_samples=12, alert_threshold_m=3.0):
        """
        z0_baseline: Baseline atmospheric diurnal tide oscillation in hPa (~0.5 - 1.0 hPa).
        window_samples: Number of rolling observation steps (e.g. 12 steps = ~1-2 hours of data).
        alert_threshold_m: Kinetic momentum threshold for alert state transitions.
        """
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
                "v_sys": 0.0,
                "m_sys": 0.0,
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

        return {
            "p_current": float(p_arr[-1]),
            "p_plus": round(p_plus, 4),
            "p_minus": round(p_minus, 4),
            "z0_dynamic": round(z0_dyn, 4),
            "v_sys": round(float(np.clip(v_sys, -1.0, 1.0)), 4),
            "m_sys": round(float(m_sys), 4),
            "delta_total": round(float(p_arr[-1] - win[0]), 4),
            "sample_count": len(win)
        }

    def evaluate_state(self, metrics, gust_speed_ms=0.0):
        v = metrics["v_sys"]
        m = metrics["m_sys"]
        
        gust_amplified = False
        effective_m = m
        if gust_speed_ms >= 20.0:
            gust_factor = 1.0 + ((gust_speed_ms - 20.0) / 10.0)
            effective_m = m * gust_factor
            gust_amplified = True

        if v <= -0.20 and effective_m >= self.alert_threshold_m:
            return {
                "state_code": "State W-D1",
                "verdict": "Severe Cyclogenesis / Convective Drop Alert",
                "flag": "CONVECTIVE_DEEPENING",
                "severity": "CRITICAL",
                "color": 0xFF0000,
                "phase": f"Acute barometric evacuation (V={v:+.3f}, M={effective_m:.2f})",
                "outlook": "Approaching squall line, mesolow inflow, or rapid cyclogenesis.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }
        elif v >= 0.20 and effective_m >= self.alert_threshold_m:
            return {
                "state_code": "State W-I1",
                "verdict": "High-Velocity Frontal Surge / Wake Jump",
                "flag": "FRONTAL_SURGE",
                "severity": "CRITICAL",
                "color": 0x0055FF,
                "phase": f"Sharp density current / pressure jump (V={v:+.3f}, M={effective_m:.2f})",
                "outlook": "Cold front boundary, thunderstorm outflow gust front, or wake high passage.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }
        elif effective_m >= 1.5:
            return {
                "state_code": "State W-A",
                "verdict": "Active Dynamic Circulation",
                "flag": "DYNAMIC_CIRCULATION",
                "severity": "ELEVATED",
                "color": 0xFFA500,
                "phase": f"Sustained mesoscale momentum (V={v:+.3f}, M={effective_m:.2f})",
                "outlook": "Active synoptic gradient winds, frontal mixing, or passing trough.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }
        elif effective_m < 1.0 and abs(v) < 0.15:
            return {
                "state_code": "State W-B",
                "verdict": "Barometric Baseline / Quiescent High",
                "flag": "QUIESCENT_EQUILIBRIUM",
                "severity": "NOMINAL",
                "color": 0x00FF00,
                "phase": f"Atmospheric isobaric equilibrium (V={v:+.3f}, M={effective_m:.2f})",
                "outlook": "Stable high pressure ridge or calm ambient airmass.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }
        else:
            return {
                "state_code": "State W-T",
                "verdict": "Transitional / Diurnal Tidal Drift",
                "flag": "TRANSITIONAL_DRIFT",
                "severity": "LOW",
                "color": 0x808080,
                "phase": f"Diurnal tidal fluctuation (V={v:+.3f}, M={effective_m:.2f})",
                "outlook": "Ambient thermal solar tide oscillation within baseline bounds.",
                "effective_m": round(effective_m, 2),
                "gust_amplified": gust_amplified
            }

    def evaluate_triad(self, station_data_map):
        station_evals = {}
        v_list = []
        m_list = []
        p_latest = []

        for station_id, data in station_data_map.items():
            metrics = self.compute_triadic_metrics(data["pressures"])
            gust = data.get("gust", 0.0)
            state = self.evaluate_state(metrics, gust_speed_ms=gust)
            station_evals[station_id] = {
                "metrics": metrics,
                "state": state,
                "gust_ms": gust,
                "latest_obs": data.get("latest", {})
            }
            v_list.append(metrics["v_sys"])
            m_list.append(metrics["m_sys"])
            p_latest.append(metrics["p_current"])

        v_net = float(np.mean(v_list)) if v_list else 0.0
        m_net = float(np.mean(m_list)) if m_list else 0.0
        p_gradient = float(np.max(p_latest) - np.min(p_latest)) if p_latest else 0.0
        v_divergence = float(np.max(v_list) - np.min(v_list)) if v_list else 0.0

        if any(s["state"]["severity"] == "CRITICAL" for s in station_evals.values()):
            triad_status = "CRITICAL (Mesoscale Disruption Detected)"
            triad_color = 0xFF0000
        elif any(s["state"]["severity"] == "ELEVATED" for s in station_evals.values()):
            triad_status = "ELEVATED (Mesoscale Gradient Active)"
            triad_color = 0xFFA500
        else:
            triad_status = "NOMINAL (Regional Isobaric Equilibrium)"
            triad_color = 0x00FF00

        return {
            "stations": station_evals,
            "v_net": round(v_net, 4),
            "m_net": round(m_net, 4),
            "p_gradient_hpa": round(p_gradient, 2),
            "v_divergence": round(v_divergence, 4),
            "triad_status": triad_status,
            "triad_color": triad_color,
            "timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S")
        }

    def format_discord_message(self, triad_result):
        t_str = triad_result["timestamp"]
        status = triad_result["triad_status"]
        v_net = triad_result["v_net"]
        m_net = triad_result["m_net"]
        grad = triad_result["p_gradient_hpa"]
        div = triad_result["v_divergence"]

        lines = [
            f"**AUTOMATED ATMOSPHERIC BNBI TRIAD MONITOR ({t_str} UTC)**",
            "```text",
            f"Regional Status     : {status}",
            f"Triad Network V_net : {v_net:+.4f} (Bounded [-1, +1])",
            f"Triad Network M_net : {m_net:.4f}",
            f"Spatial Gradient ΔP : {grad:.2f} hPa (Max Triad Delta)",
            f"Directional Spread  : {div:.4f} (V Divergence)",
            "-------------------------------------------------------------",
            "STATION BREAKDOWN:"
        ]

        for st_id, info in triad_result["stations"].items():
            m = info["metrics"]
            st = info["state"]
            gust_str = f" | Gust: {info['gust_ms']:.1f} m/s" if info["gust_ms"] > 0 else ""
            lines.append(
                f"[{st_id}] {st['state_code']} ({st['verdict']})\n"
                f"  P: {m['p_current']:.1f} hPa | V: {m['v_sys']:+.3f} | M: {m['m_sys']:.2f}{gust_str}\n"
                f"  Phase: {st['phase']}"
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
                props = f.get("properties", {})
                baro = props.get("barometricPressure", {}).get("value")
                slp = props.get("seaLevelPressure", {}).get("value")
                
                p_val = None
                if baro is not None:
                    p_val = baro / 100.0
                elif slp is not None:
                    p_val = slp / 100.0
                    
                if p_val is not None and not np.isnan(p_val):
                    pressures.append(p_val)
                    
                gust = props.get("windGust", {}).get("value")
                if gust is not None:
                    gust_ms = gust / 3.6 if props.get("windGust", {}).get("unitCode") == "wmoUnit:km_h-1" else gust
                    if gust_ms > max_gust:
                        max_gust = gust_ms
                        
            if features:
                latest_obs = features[0].get("properties", {})

            return {"pressures": pressures, "gust": max_gust, "latest": latest_obs}
    except Exception as e:
        print(f"[!] Warning: Failed fetching NOAA observations for {station_id}: {e}")
        return {"pressures": [], "gust": 0.0, "latest": {}}
      def send_discord_alert(webhook_url, content):
    if not webhook_url:
        print("[!] No Discord webhook URL provided. Printing to console:")
        print(content)
        return False

    payload = json.dumps({"content": content}).encode("utf-8")
    req = urllib.request.Request(
        webhook_url,
        data=payload,
        headers={
            "Content-Type": "application/json",
            "User-Agent": "WeatherBNBITriadMonitor/1.0"
        }
    )
    try:
        with urllib.request.urlopen(req, timeout=10) as response:
            print(f"[+] Discord dispatch successful (Status {response.status}).")
            return True
    except Exception as e:
        print(f"[!] Discord dispatch error: {e}")
        return False

def main():
    parser = argparse.ArgumentParser(description="Atmospheric BNBI Triad Monitor")
    parser.add_argument("--stations", default="KROW,KLBB,KMAF", help="Comma-separated station IDs")
    parser.add_argument("--webhook-url", default=None, help="Discord Webhook URL")
    args = parser.parse_args()

    # Look for the webhook URL from CLI or environment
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

    send_discord_alert(webhook_url, message)

if __name__ == "__main__":
    main()
