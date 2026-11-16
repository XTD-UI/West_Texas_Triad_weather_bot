"""WeatherBot Net runner.

Orchestrates layer (b) mesonet, layer (c) radar, and the
v2 binding into one run report, rendered through the
poster. Dry-run is the default and the branch's mode:
nothing is sent to Discord unless --send is passed AND
WEATHERBOT_NET_DRY_RUN=0 in the environment.

A run in the build's current state is expected to report:
mesonet DORMANT (no token yet), every pair NOT SCORED with
its reason (no eligible baselines yet -- design section 7
steps 1-3 are Tod's and come first), and radar streams for
any volumes handed to it. Those are reported outcomes,
not failures.
"""

import argparse
import json
import os
import sys
from datetime import datetime, timedelta, timezone

from . import binding, config, mesonet, radar
from .bnbi import balance_trace, load_baselines
from .poster import Poster, render_post
from .synoptic import SynopticClient


def log(msg):
    print(f"[net] {msg}", flush=True)


def mesh_bookkeeping(series_map, baselines, stations_idx):
    """Design section 2.2 aggregates, honestly scoped.

    Dispersion Delta: spread of node balance traces across
    the mesh -- computed here as the mean over ticks of the
    cross-station standard deviation of u(t), over stations
    with an eligible baseline and a series in hand.

    Field share Phi is NOT computed by this build: Phi is a
    share over joint-state regime classes, and the label
    table those classes come from is referenced by the
    design but not restated in it. The build reports the
    omission rather than inventing label rules (build log).
    """
    traces = {}
    for (stid, ch), series in series_map.items():
        if ch != "pressure":
            continue
        base = baselines.get((stid, ch))
        if base is None or not base.eligible:
            continue
        traces[stid] = (series, balance_trace(series.values, 6, base.operator_z0))
    if len(traces) < 2:
        return {"status": "NOT COMPUTED",
                "reason": "fewer than two eligible stations with series"}
    import numpy as np
    common = None
    for stid, (series, _u) in traces.items():
        ticks = set(series.times)
        common = ticks if common is None else (common & ticks)
    if not common:
        return {"status": "NOT COMPUTED", "reason": "no common ticks"}
    stds = []
    for t in sorted(common):
        vals = []
        for stid, (series, u) in traces.items():
            i = series.times.index(t)
            if u[i] is not None:
                vals.append(u[i])
        if len(vals) >= 2:
            stds.append(float(np.std(vals)))
    if not stds:
        return {"status": "NOT COMPUTED", "reason": "no overlapping traces"}
    return {"status": "COMPUTED",
            "dispersion_mean_std": float(np.mean(stds)),
            "stations": sorted(traces.keys())}


def run(args):
    cfg_dir = args.config_dir
    stations_doc = config.load_stations(cfg_dir)
    stations_idx = config.station_index(stations_doc)
    pairs_doc = config.load_pairs(cfg_dir)
    sectors_doc = config.load_sectors(cfg_dir)
    binding_cfg = config.load_binding(cfg_dir)
    radar_cfg = config.load_radar_config(cfg_dir)
    with open(os.path.join(cfg_dir, "baselines.json"), encoding="utf-8") as fh:
        baselines = load_baselines(json.load(fh))

    dry_run = not (args.send and os.environ.get("WEATHERBOT_NET_DRY_RUN") == "0")
    report = {"generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S"),
              "dry_run": dry_run, "layers": {}, "pairs": []}

    # ---- layer (c): radar over any volumes handed to the run
    volume_paths = list(args.volume or [])
    for has_dir in args.has_dir or []:
        volume_paths.extend(radar.find_volumes(has_dir))
    radar_status = {"status": "NO VOLUMES", "volumes_processed": 0, "volumes": []}
    sectors = sectors_doc["sectors"]
    for path in volume_paths:
        try:
            extracted = radar.extract_volume(path, sectors)
        except Exception as exc:  # a bad volume must not kill the run
            log(f"radar: volume {path} failed to parse: {exc}")
            continue
        for sector_id, ex in extracted["sectors"].items():
            subset_path = os.path.join(
                args.out_dir, f"subset_{sector_id}_{extracted['site']}.npz")
            os.makedirs(args.out_dir, exist_ok=True)
            radar.write_subset_npz(ex, subset_path)
        radar_status["volumes"].append(extracted)
        radar_status["volumes_processed"] += 1
        log(f"radar: processed {path} "
            f"({len(extracted['sectors'])} sector(s))")
    if volume_paths:
        radar_status["status"] = "PROCESSED"
    report["layers"]["radar"] = radar_status

    # ---- layer (b): mesonet (dormant without the token)
    mesonet_cfgs = stations_doc["layers"]["mesonet"]
    channels = ["pressure", "wind_speed", "air_temp"]
    client = SynopticClient()
    end = datetime.now(timezone.utc)
    start = end - timedelta(hours=float(binding_cfg["window_hours"]))
    series_map, meso_status = mesonet.assemble_series(
        client, mesonet_cfgs, channels, start, end, log)
    report["layers"]["mesonet"] = meso_status

    # ---- binding: every declared pair, verdicts per pair
    for spec in pairs_doc["pairs"]:
        res = binding.evaluate_pair(spec, series_map, baselines,
                                    stations_idx, binding_cfg)
        report["pairs"].append(res)
        log(f"pair {spec['id']}: {res.get('verdict')} {res.get('reason', '')}")

    report["mesh_bookkeeping"] = mesh_bookkeeping(
        series_map, baselines, stations_idx)

    # ---- poster
    text = render_post(report)
    os.makedirs(args.out_dir, exist_ok=True)
    post_path = os.path.join(args.out_dir, "post.txt")
    with open(post_path, "w", encoding="utf-8") as fh:
        fh.write(text + "\n")
    report_path = os.path.join(args.out_dir, "report.json")
    with open(report_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, default=str)
    print("\n" + text + "\n")
    if dry_run:
        log(f"dry-run: post rendered to {post_path}; nothing sent")
    else:
        poster = Poster(live_enabled=True)
        status = poster.send(text)
        log(f"live send complete (HTTP {status})")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description="WeatherBot Net runner")
    parser.add_argument("--config-dir", default=str(config.CONFIG_DIR))
    parser.add_argument("--volume", action="append",
                        help="Level II volume file to extract (repeatable)")
    parser.add_argument("--has-dir", action="append",
                        help="NCEI HAS order directory of volumes (repeatable)")
    parser.add_argument("--out-dir", default="net_out")
    parser.add_argument("--send", action="store_true",
                        help="request live sending (honoured only when "
                             "WEATHERBOT_NET_DRY_RUN=0)")
    args = parser.parse_args(argv)
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
