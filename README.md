# QuakeSignal Lab

**An open, reproducible earthquake research sandbox — not an earthquake prediction or public warning system.**

QuakeSignal Lab separates three scientific questions: catalog description, detection of a signal that has already arrived, and conditional statistical modeling after a known mainshock. It also simulates the time available between idealized P- and S-wave arrivals. It never produces an alert about a future earthquake.

[Offline interactive synthetic demo](examples/demo-dashboard.html) · [Scientific method](SCIENTIFIC-METHOD.md)

## Modules

| Module | What it actually does |
|---|---|
| Catalog | Fetch a bounded historical USGS FDSN GeoJSON query; validate, deduplicate and summarize local catalog data; descriptive Gutenberg–Richter b-value with explicit completeness assumption |
| Waveform | Causal squared-energy STA/LTA, hysteresis, confirmation, CSV replay and optional MiniSEED import; reference-label precision, recall and latency |
| Aftershocks | Fit an Omori–Utsu count-intensity model on an explicit training window; conditional counts and a Poisson interval, temporal holdout and constant-rate baseline |
| Early warning | Known-source, homogeneous-wave-speed simulation with station quorum, processing/transmission delay, target lead time and modeled blind radius |
| Reproducibility | Seeded synthetic inputs, offline demo, CLI and automated unit tests |

## Quick start

Python 3.10+; core uses only the standard library.

```sh
python -m pip install .
python -m quakesignal demo -o demo-report.json
python -m unittest discover -s tests -v
```

Open `examples/demo-dashboard.html` locally in a browser. It contains **only fictional, seeded data** and does not connect to a live service. Rebuild it with `python -m examples.build_dashboard`.

### Historical catalog (network required, no live alerts)
```sh
python -m quakesignal fetch --start 2024-01-01 --end 2024-01-08 --min-magnitude 3 --bounds 34 43 25 45 -o historical.json
python -m quakesignal catalog examples/synthetic-catalog.geojson --mc 2.5
```

Bounds are min latitude, max latitude, min longitude, max longitude. Check USGS query limits, data quality and completeness before interpreting output.

### Replay and evaluate a trace
```sh
python -m quakesignal detect examples/synthetic-waveform.csv --sample-rate 100 --sta 0.15 --lta 2 --on 3.2 --off 1.3 --confirm 0.05 --labels examples/synthetic-labels.json --tolerance 0.35
```
For local MiniSEED files, install the optional extra with `pip install '.[waveform]'`. The optional adapter requires separate validation against real data.

### Conditional count model with a chronological holdout
```sh
python -m quakesignal aftershock examples/synthetic-catalog.geojson --mainshock synthetic-mainshock --radius 100 --mc 2.5 --mag-type synthetic --train-start 0.1 --cutoff 7 --horizon 7 --coverage-end 2020-01-15T00:00:00Z --holdout
```
Time windows are days relative to the known mainshock. The coverage end is a user attestation, not a completeness check. Catalog selection is radial and does not establish physical aftershock association.

### Idealized post-origin warning geometry
```sh
python -m quakesignal simulate-eew --stations 10 16 23 40 --targets 10 20 30 50 100 --quorum 3
```

## What the synthetic experiment shows

- Two injected waveform changes; both matched with zero false picks in **one 30-second synthetic trace**. Mean confirmation latency 0.05 s in that trace only.
- Training 121 generated events; held-out 17 events. Omori expected count about 20.95; constant-rate baseline about 122.75. The synthetic generator itself follows an Omori-like model, so this is a reproducibility check, not independent evidence of skill.
- The idealized source geometry produces a modeled alert time of about 7.18 s after origin and a blind radius of about 23.05 km. Those values are fictional assumptions, not expected performance anywhere.

## Scope and scientific integrity

No deterministic prediction of an earthquake's time, location or magnitude. No real-time sensor network, location inversion, shaking forecast, push notification, or emergency decision support. Real-catalog retrieval and optional MiniSEED integration are not validated against live feeds in this release; all reported experiment results are synthetic. Models lack prospective calibration, parameter uncertainty, regional velocity structure and operational validation. See [Scientific method](SCIENTIFIC-METHOD.md).

Official reading:
- USGS: https://www.usgs.gov/faqs/can-you-predict-earthquakes
- USGS: https://www.usgs.gov/programs/earthquake-hazards/earthquake-early-warning
- USGS: https://www.usgs.gov/programs/earthquake-hazards/aftershock-forecast-overview
- USGS FDSN API: https://earthquake.usgs.gov/fdsnws/event/1/

MIT license for original code. External observations retain their providers' terms and attribution. This is an independent, unaffiliated project.
