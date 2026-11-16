# WeatherBot Net (branch build)

Layers (b) mesonet mesh and (c) radar, plus the v2 pair
binding, for the BNBI WeatherBot. Built under:

- `WEATHERBOT-NET-DESIGN-DRAFT-2026-11-09.md` as amended
  2026-11-16 (Amendments A–F), and
- `WEATHERBOT-NET-BINDING-CANDIDATE-V2-DRAFT-2026-11-16.md`
  (accepted by Tod 2026-11-16).

This branch changes nothing about the live bot:
`weather_BNBI_trigger.py` and
`.github/workflows/weather_BNBI_cron.yml` on `main` are
untouched, and the net's own workflow
(`weatherbot_net_dryrun.yml`) is dispatch-only with the
runner in dry-run mode — it renders posts to files and
never sends.

## Layout

- `weatherbot_net/` — the package:
  - `bnbi.py` — locked baselines, residence banding, flux
    signs, the [R_Z0, V_sys] pair, dwell helpers.
  - `synoptic.py` — Synoptic Data API client. Token comes
    from the `SYNOPTIC_TOKEN` environment variable (a
    repository secret; never stored here). Absent token =
    dormant layer, clean exit.
  - `mesonet.py` — layer (b) series assembly, staleness,
    the Z0 honesty gate.
  - `radar.py` — layer (c): generalised sector extraction
    from the sampling proof (sweep rule, couplet stream,
    reflectivity structure stream), NCEI order-directory
    ingest, AWS alternate behind a config flag. ODQ-4 gate
    in code: no radar value is compared against a Z0 and
    no radar pair is scored until a folding disposition
    exists.
  - `binding.py` — the v2 pair construction: joint dwell,
    three nulls (phase surrogates, decoupling,
    wrong-region partner-switch), per-pair verdicts
    TIED / MARGINALS ONLY / NO JOINT SEPARATION /
    NOT SCORED, never pooled.
  - `poster.py` — Discord webhook poster (same mechanism
    and secret as the live bot); dry-run by default,
    `send()` refuses unless live mode is explicitly
    enabled outside the branch's workflow.
  - `run_net.py` — the runner.
- `config/` — declared data transcribed from the design:
  stations, pairs (with pre-declared switch partners),
  sectors, binding constants, radar source flag, and
  `baselines.json` — which ships empty on purpose: until
  design §7 step 3 populates eligible baselines, the
  honesty gate reports every pair NOT SCORED.
- `tests/` — standalone check scripts (no framework
  needed): radar proof reproduction, binding machinery on
  synthetic data, mesonet dormancy and refusal paths.

## Run locally

```sh
pip install numpy metpy
python -m weatherbot_net.run_net --out-dir net_out \
    [--has-dir <NCEI order directory>] [--volume <file.ar2v>]
python tests/test_radar_proof.py
python tests/test_binding_synthetic.py
python tests/test_mesonet_dormant.py
```

Claim ceiling (design §6): MAP / CHARACTERIZE / DETECT.
Output register is descriptive bookkeeping only.
