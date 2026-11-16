"""Discord poster for the net.

Mechanism: exactly the live bot's -- a Discord webhook,
URL taken from the environment in the same fallback order
the existing script uses (DISCORD_WEBHOOK_URL, then
DISCORD_WEBHOOK_URL_2). The value itself is a repository
secret; it is never stored in this repository and never
printed.

DRY-RUN IS THE DEFAULT AND THE BRANCH'S ONLY MODE unless
a human explicitly enables live sending: send() raises
unless the poster was constructed with live_enabled=True,
which run_net grants only when --send is passed AND the
WEATHERBOT_NET_DRY_RUN environment variable is "0".

Output register (design section 6.3): descriptive
bookkeeping only; the rendered text stays inside that
section's permitted register in full.
"""

import json
import os
import urllib.request

WEBHOOK_ENVS = ("DISCORD_WEBHOOK_URL", "DISCORD_WEBHOOK_URL_2")


class Poster:
    def __init__(self, live_enabled=False, webhook_url=None):
        self.live_enabled = bool(live_enabled)
        if webhook_url is None:
            for name in WEBHOOK_ENVS:
                if os.environ.get(name):
                    webhook_url = os.environ[name]
                    break
        self._webhook_url = webhook_url or ""

    def send(self, content):
        if not self.live_enabled:
            raise RuntimeError(
                "poster is in dry-run mode; send() refused. Live "
                "sending requires --send and WEATHERBOT_NET_DRY_RUN=0.")
        if not self._webhook_url:
            raise RuntimeError("no Discord webhook URL in environment")
        data = json.dumps({"content": content}).encode("utf-8")
        req = urllib.request.Request(
            self._webhook_url, data=data,
            headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=15) as resp:
            return resp.status


def render_post(report):
    """Render the net's run report as descriptive text."""
    lines = []
    mode = "DRY-RUN" if report.get("dry_run", True) else "LIVE"
    lines.append(f"WEATHERBOT NET -- RUN LOG ({mode}) "
                 f"{report.get('generated_utc', '')} UTC")
    meso = report.get("layers", {}).get("mesonet", {})
    lines.append(f"Mesonet layer: {meso.get('status', 'UNKNOWN')}"
                 + (f" ({meso.get('reason')})" if meso.get("reason") else ""))
    radar = report.get("layers", {}).get("radar", {})
    lines.append(f"Radar layer: {radar.get('status', 'UNKNOWN')} "
                 f"-- {radar.get('volumes_processed', 0)} volume(s) processed")
    for vol in radar.get("volumes", []):
        for sector_id, ex in sorted(vol.get("sectors", {}).items()):
            c = ex.get("c_sigma")
            z = ex.get("z_sigma")
            parts = [f"  sector {sector_id} ({vol.get('site', '')} "
                     f"{vol.get('volume_start_utc', '')})"]
            if c:
                parts.append(f"couplet read {c['value_ms']:.2f} m/s")
            if z:
                cen = z["centroid"]
                parts.append(
                    f"reflectivity max {z['sector_max_ref_dbz']:.1f} dBZ, "
                    f"centroid {cen['azimuth_deg']:.1f} deg / "
                    f"{cen['range_km']:.1f} km")
            elif ex.get("z_sigma_note"):
                parts.append("reflectivity stream not emitted for this scan")
            lines.append("; ".join(parts))
    lines.append("Pair verdicts (per pair, never pooled):")
    for pair in report.get("pairs", []):
        verdict = pair.get("verdict")
        if verdict is None:
            verdict = "; ".join(
                f"{w.get('verdict')}" for w in pair.get("windows", [])) or "NOT SCORED"
        reason = pair.get("reason", "")
        lines.append(f"  {pair['pair_id']} [{pair['class']}]: {verdict}"
                     + (f" -- {reason}" if reason else ""))
    book = report.get("mesh_bookkeeping", {})
    if book.get("status") == "COMPUTED":
        lines.append(
            f"Mesh bookkeeping: dispersion of balance traces "
            f"{book['dispersion_mean_std']:.4f} (mean cross-station std); "
            f"field share not computed (see build log)")
    else:
        lines.append(f"Mesh bookkeeping: {book.get('status', 'NOT COMPUTED')}")
    return "\n".join(lines)
