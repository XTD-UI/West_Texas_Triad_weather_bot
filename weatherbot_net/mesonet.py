"""Layer (b): the mesonet mesh (design section 1).

Series are assembled on each station's own native record:
one variable per station, one source per station's history,
forever (design 1(b) hard rule). Cross-station reads are
built on each station's own normalized series, never on raw
cross-station differences.

The Z0 honesty gate (design section 5, criterion 3) is
enforced here and in the binding: a station whose channel
has no eligible baseline does not vote and does not couple;
it is reported as baseline-pending, never silently
baselined on scored data.
"""

from datetime import timezone

from .synoptic import SynopticDormant

STALE_MINUTES = 45  # design 1(b): the 45-min staleness exclusion carries over


class Series:
    """One station, one channel: native timestamps and values."""

    def __init__(self, station, channel, times, values):
        self.station = station
        self.channel = channel
        self.times = list(times)
        self.values = list(values)

    def value_at(self, when):
        """The native value at an exact timestamp, or None.
        No interpolation, no nearest-neighbour substitution."""
        # series are short (a day of 5-min ticks at most in a
        # run); a dict index is built lazily by callers that
        # need repeated lookups.
        try:
            i = self.times.index(when)
        except ValueError:
            return None
        return self.values[i]

    def latest_time(self):
        return self.times[-1] if self.times else None


def honesty_gate(baselines, station, channel):
    """Returns (ok, reason). ok=True only for an eligible
    baseline entry (design section 5, criterion 3)."""
    base = baselines.get((station, channel))
    if base is None:
        return False, "NO_BASELINE_ENTRY"
    if not base.eligible:
        return False, "BASELINE_NOT_ELIGIBLE"
    return True, ""


def is_stale(series, now):
    latest = series.latest_time()
    if latest is None:
        return True
    age_min = (now - latest).total_seconds() / 60.0
    return age_min > STALE_MINUTES


def assemble_series(client, station_cfgs, channels, start, end, log):
    """Pull and assemble series for the mesonet stations.

    Returns (series_map, status) where series_map is keyed
    (station, channel) -> Series and status is a dict the
    caller reports verbatim. When the client is dormant the
    layer reports DORMANT and returns an empty map -- a
    clean exit, not a failure.
    """
    if client.dormant:
        log("mesonet: SYNOPTIC_TOKEN secret absent -- mesonet "
            "layer DORMANT (no series pulled, run continues)")
        return {}, {"layer": "mesonet", "status": "DORMANT",
                    "reason": "SYNOPTIC_TOKEN not set"}
    stids = [s["id"] for s in station_cfgs]
    try:
        raw = client.timeseries(stids, channels, start, end)
    except SynopticDormant:
        log("mesonet: SYNOPTIC_TOKEN secret absent -- mesonet "
            "layer DORMANT (no series pulled, run continues)")
        return {}, {"layer": "mesonet", "status": "DORMANT",
                    "reason": "SYNOPTIC_TOKEN not set"}
    series_map = {}
    for stid, block in raw.items():
        for ch in channels:
            series_map[(stid, ch)] = Series(
                stid, ch, block["times"], block["channels"].get(ch, []))
    missing = [s for s in stids if s not in raw]
    status = {"layer": "mesonet", "status": "OK",
              "stations_returned": sorted(raw.keys()),
              "stations_missing": missing}
    if missing:
        log(f"mesonet: stations with no data in window: {', '.join(missing)}")
    return series_map, status
