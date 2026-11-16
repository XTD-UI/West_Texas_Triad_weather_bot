"""Mesonet layer: dormancy, response parsing, honesty gate.

Covered:
  - no SYNOPTIC_TOKEN in the environment -> the client is
    dormant and the layer reports DORMANT and exits cleanly
    (an empty series map, no exception)
  - the timeseries parser assembles series on the station's
    own timestamps from a canned response, and a value the
    response does not report stays a gap (None), never a
    filled value -- NOTE: the canned response follows the
    published service documentation; live response shape is
    design section 7 step 2 and remains unverified until
    the token exists
  - the honesty gate: no baseline entry -> not eligible;
    an entry marked ineligible -> not eligible; an eligible
    entry -> eligible
  - staleness: a series whose latest observation is older
    than 45 minutes is stale (design 1(b))

Run: python tests/test_mesonet_dormant.py
"""

import os
import sys
from datetime import datetime, timedelta, timezone

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from weatherbot_net import mesonet  # noqa: E402
from weatherbot_net.bnbi import Baseline  # noqa: E402
from weatherbot_net.synoptic import SynopticClient  # noqa: E402

FAILURES = []


def check(name, cond, detail=""):
    print(f"{'PASS' if cond else 'FAIL'}: {name} {detail}")
    if not cond:
        FAILURES.append(name)


class FakeClient(SynopticClient):
    """A client with a canned response, for parser checks
    only. Not a live call."""

    def __init__(self, payload):
        super().__init__(token="fixture-token")
        self._payload = payload

    def _get(self, service, params):
        return self._payload


def canned_payload():
    times = ["2025-01-01T00:00:00Z", "2025-01-01T00:05:00Z",
             "2025-01-01T00:10:00Z"]
    return {
        "SUMMARY": {"RESPONSE_CODE": 1, "RESPONSE_MESSAGE": "OK"},
        "STATION": [{
            "STID": "AWST2",
            "OBSERVATIONS": {
                "date_time": times,
                "pressure_value_1": [876.2, None, 875.9],
                "wind_speed_value_1": [3.1, 3.4, 2.9],
                "air_temp_value_1": [4.0, 4.1, 3.8],
            },
        }],
    }


def main():
    # ---- dormancy
    saved = os.environ.pop("SYNOPTIC_TOKEN", None)
    try:
        client = SynopticClient()
        check("client is dormant without SYNOPTIC_TOKEN", client.dormant)
        cfgs = [{"id": "AWST2"}]
        logs = []
        series_map, status = mesonet.assemble_series(
            client, cfgs, ["pressure"],
            datetime(2025, 1, 1, tzinfo=timezone.utc),
            datetime(2025, 1, 1, 2, tzinfo=timezone.utc), logs.append)
        check("dormant layer exits cleanly with an empty map",
              series_map == {} and status["status"] == "DORMANT")
        check("dormant layer logs one clear line",
              any("DORMANT" in line for line in logs))
    finally:
        if saved is not None:
            os.environ["SYNOPTIC_TOKEN"] = saved

    # ---- parser + gap preservation
    client = FakeClient(canned_payload())
    out = client.timeseries(["AWST2"], ["pressure", "wind_speed"],
                            datetime(2025, 1, 1, tzinfo=timezone.utc),
                            datetime(2025, 1, 1, 1, tzinfo=timezone.utc))
    block = out["AWST2"]
    check("parser returns the station's own timestamps",
          len(block["times"]) == 3 and
          block["times"][1] == datetime(2025, 1, 1, 0, 5, tzinfo=timezone.utc))
    check("parser keeps a missing value as a gap (None), never filled",
          block["channels"]["pressure"] == [876.2, None, 875.9],
          f"(got {block['channels']['pressure']})")
    check("parser reads the wind channel",
          block["channels"]["wind_speed"] == [3.1, 3.4, 2.9])

    series = mesonet.Series("AWST2", "pressure", block["times"],
                            block["channels"]["pressure"])
    t_gap = datetime(2025, 1, 1, 0, 5, tzinfo=timezone.utc)
    check("value_at returns the gap as None (no substitution)",
          series.value_at(t_gap) is None)
    check("value_at at an unreported timestamp is None",
          series.value_at(datetime(2025, 1, 1, 0, 7, tzinfo=timezone.utc)) is None)

    # ---- honesty gate
    check("gate: no entry -> not eligible",
          mesonet.honesty_gate({}, "AWST2", "pressure") ==
          (False, "NO_BASELINE_ENTRY"))
    ineligible = Baseline("AWST2", "pressure", 870.0, 1.5, 0.75,
                          eligible=False, occupied_levels=3)
    check("gate: ineligible entry -> not eligible",
          mesonet.honesty_gate({("AWST2", "pressure"): ineligible},
                               "AWST2", "pressure") ==
          (False, "BASELINE_NOT_ELIGIBLE"))
    eligible = Baseline("AWST2", "pressure", 870.0, 1.5, 0.75,
                        eligible=True, occupied_levels=3)
    check("gate: eligible entry -> eligible",
          mesonet.honesty_gate({("AWST2", "pressure"): eligible},
                               "AWST2", "pressure") == (True, ""))

    # ---- staleness
    now = datetime(2025, 1, 1, 2, 0, tzinfo=timezone.utc)
    check("staleness: latest obs 50 minutes old is stale",
          mesonet.is_stale(series, now) is True)
    fresh = mesonet.Series("AWST2", "pressure",
                           [now - timedelta(minutes=10)], [876.0])
    check("staleness: latest obs 10 minutes old is not stale",
          mesonet.is_stale(fresh, now) is False)

    print(f"\n{'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
    return 0 if not FAILURES else 1


if __name__ == "__main__":
    sys.exit(main())
