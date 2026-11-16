"""Synoptic Data API client (design section 1, layer (b)).

The token is Tod's own step (design section 7, step 1): it
lives in the repository secret named in the cutover
checklist and reaches this code only through the
SYNOPTIC_TOKEN environment variable. No token value is
stored in this repository, in code or in config.

If the secret is absent the client is DORMANT: callers log
one clear line and the mesonet layer exits cleanly. Dormancy
is a state, not an error, and it never crashes a run.
"""

import json
import os
import urllib.parse
import urllib.request
from datetime import datetime, timezone

TOKEN_ENV = "SYNOPTIC_TOKEN"
BASE_URL = "https://api.synopticdata.com/v2"

# Synoptic variable names for the channels this design reads
# (design section 2.1: pressure primary; wind speed and air
# temperature secondary, mesonet nodes only).
CHANNEL_VARS = {
    "pressure": "pressure",
    "wind_speed": "wind_speed",
    "air_temp": "air_temp",
}


class SynopticDormant(Exception):
    """Raised when a call is attempted without a token."""


class SynopticError(Exception):
    """Raised on a non-OK API response."""


class SynopticClient:
    def __init__(self, token=None, timeout=30):
        self._token = token if token is not None else os.environ.get(TOKEN_ENV, "")
        self._token = (self._token or "").strip()
        self.timeout = timeout

    @property
    def dormant(self):
        return not self._token

    def _get(self, service, params):
        if self.dormant:
            raise SynopticDormant(
                f"{TOKEN_ENV} is not set; Synoptic client is dormant")
        query = dict(params)
        query["token"] = self._token
        query["output"] = "json"
        url = f"{BASE_URL}/{service}?" + urllib.parse.urlencode(query)
        req = urllib.request.Request(
            url, headers={"User-Agent": "WeatherBotNet/0.1 (design-draft build)"})
        with urllib.request.urlopen(req, timeout=self.timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))

    def timeseries(self, stids, channels, start, end):
        """Native-cadence timeseries pull (design 1(b) plumbing).

        start/end are datetimes (UTC). Returns
        {stid: {"times": [datetime, ...],
                "channels": {channel: [float|None, ...]}}}
        aligned per station on the station's own reported
        timestamps. Values the API does not report stay None:
        a gap in the record, never a filled value.

        NOTE (build record): the response-shape parsing below
        follows the published service documentation and the
        2026-10-13 overlap map. It has NOT been verified
        against a live response -- that verification is
        design section 7, step 2, and waits on the token.
        """
        vars_ = ",".join(CHANNEL_VARS[c] for c in channels)
        data = self._get("stations/timeseries", {
            "stid": ",".join(stids),
            "vars": vars_,
            "units": "metric",
            "start": start.strftime("%Y%m%d%H%M"),
            "end": end.strftime("%Y%m%d%H%M"),
        })
        summary = data.get("SUMMARY", {})
        code = summary.get("RESPONSE_CODE")
        if code is not None and int(code) != 1:
            raise SynopticError(
                f"Synoptic timeseries RESPONSE_CODE={code}: "
                f"{summary.get('RESPONSE_MESSAGE', '')}")
        out = {}
        for st in data.get("STATION", []):
            stid = st.get("STID")
            obs = st.get("OBSERVATIONS", {})
            times = [_parse_time(s) for s in obs.get("date_time", [])]
            chans = {}
            for ch in channels:
                var = CHANNEL_VARS[ch]
                key = _value_key(obs, var)
                raw = obs.get(key, []) if key else []
                vals = []
                for i in range(len(times)):
                    v = raw[i] if i < len(raw) else None
                    vals.append(float(v) if v is not None else None)
                chans[ch] = vals
            out[stid] = {"times": times, "channels": chans}
        return out


def _value_key(obs, var):
    """The OBSERVATIONS key carrying a variable's values
    (e.g. 'pressure_value_1'). First match wins."""
    prefix = f"{var}_value_"
    for k in obs:
        if k.startswith(prefix):
            return k
    return None


def _parse_time(s):
    dt = datetime.fromisoformat(str(s).replace("Z", "+00:00"))
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)
