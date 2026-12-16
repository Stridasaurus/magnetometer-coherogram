# Global Magnetometer Network Coherogram

An interactive web tool, built in June 2026 as an independent project, for looking for
ultra-low-frequency (ULF) geomagnetic pulsations (Pc3–Pc5, about 2–50 mHz) across a network of
ground magnetometers.

**Live demo:** https://stridasaurus.github.io/magnetometer-coherogram/
(a user guide is on the demo's About page, [`about.html`](about.html))

**Status: working demo.** The tool runs entirely in the browser. It is an exploration tool, not a
published analysis: there is no paper or validated event catalogue behind it.

## What it computes

For each sliding time window, the app estimates the magnitude-squared coherence between every pair
of stations with Welch's method, averages over the pairs, and draws the result as a time–frequency
heatmap (the coherogram). Bright cells mean many station pairs see the same oscillation at the same
time. The app also shows the time series, per-station spectra, a station-pair coherence matrix, a
globe view, and simple event flags classified as Pc3, Pc4 or Pc5.
All signal processing (FFT, Welch coherence, significance threshold) is written from scratch in
[`dsp.js`](dsp.js).

## Data sources

- **USGS** (default): real 1-minute data from US observatories. No account needed. At 1-minute
  cadence only frequencies up to about 8.3 mHz can be resolved.
- **SuperMAG**: real data from the global network. Needs a free SuperMAG user ID.
- **NOAA SWPC** and **Synthetic**: every station is derived from one signal, so the coherence they
  show is modeled, not measured. The app labels these sources as modeled.

If a fetch fails, the app falls back to synthetic data and says so in the header badge.

## Running it locally

```bash
python3 proxy.py          # serves the app on http://localhost:8080 and relays SuperMAG requests
node tests/dsp.test.mjs   # unit tests for the signal-processing functions
```

There is no build step. The only browser dependency is Chart.js, loaded from a CDN.

## How this was built

Written with AI coding assistants (Claude Code). `CLAUDE.md` is the guidance file those tools read.
The signal-processing functions are covered by the unit tests in `tests/`.
