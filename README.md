# Barič explosion (12 Dec 2026) – pollutant dispersion simulation

An independent numerical simulation of how smoke and pollutants spread through the air, onto the ground and along the Sava and Danube rivers during the first 96 hours after the explosion and fire at the Prva Iskra plant in Barič, near Belgrade, Serbia (12 December 2026, 03:40 local time).

▶️ Video: https://youtu.be/M-d0QkymoR4

> ⚠️ **This is a model, not measurements.** The amounts of pollutants released are not public, so every result is **relative: per tonne emitted** (air) or **per tonne discharged** (river). The model shows *where and when* pollution travelled, not real concentrations. For official data and health advice, follow the Serbian authorities.

## What is in this repository

| Path | Content |
|---|---|
| `src/model.py` | Air dispersion: Lagrangian Gaussian puff model |
| `src/river.py` | River transport: numerical 1D advection–dispersion, Sava → Danube (synchronised with the air model) |
| `src/river_analytic.py` | Quick analytical river estimates for three hydraulic scenarios |
| `src/render.py`, `src/intro.py` | Animated heat-map video (English) |
| `src/met.py` | Hourly weather series at the plant (Open-Meteo), as used |
| `src/fetch_data.py` | Re-downloads the input data from Open-Meteo / GloFAS |
| `data/grid_met.npz` | Regional weather grid used in the published run |
| `results/` | Outputs of the published (central) run |
| `media/` | Published video and thumbnail |
| `make_video.sh` | Full pipeline: model → river → video |

## Method

**Air (src/model.py)**
- Lagrangian Gaussian puffs; fire puffs released every 10 min (3 sub-puffs each), explosion cloud as 21 puffs.
- **Winds vary in space and time**: Open-Meteo 0.5° grid (43–46 N, 19–23.5 E, every 3 h) at 10 m, 925 hPa and 850 hPa, with an hourly correction near the plant from the local series (10 / 80 m, 925 / 850 hPa), blended out with distance (e-folding 40 km). Boundary-layer height and rain are also taken from the grid.
- **Plume rise from the fire's heat** (Briggs): heat output Q(t) = Q0·exp(−t/τ), with central scenario Q0 = 200 MW and τ = 30 h (sensitivity runs: 50 and 800 MW). Stability comes from the measured 2 m / 925 hPa temperatures; a shallow surface inversion (BL < 150 m) is treated as stable, and calm conditions use the calm-stable formula.
- **Emission follows the heat output**; the total is normalised to 1 tonne.
- **Explosion cloud**: 25 % in the stem (100–600 m), 75 % in the cap (700–1400 m), by analogy with the Beirut 2020 explosion.
- **Boundary-layer processes**: a puff above the mixing layer is decoupled from the ground; *fumigation* happens when the local mixing layer grows above it. When the mixing layer collapses in the evening, the upper part of a mixed puff becomes an **independent residual-layer puff** that travels with the wind at its own height.
- **Dispersion**: Briggs rural σ (stability from boundary layer and day/night), with σy ≥ 0.5 m/s·t (Heffter) at long range.
- **Removal**: dry deposition (vd = 0.002 m/s) and rain washout (Λ = 8.4·10⁻⁵·P^0.79 s⁻¹).

**River (src/river.py)**
- Source: direct discharge at the plant (fire-fighting water / runoff), released in proportion to the fire's heat output, 1 tonne in total; plus atmospheric deposition onto the water surface (found negligible, ~0.2 % of the air emission).
- Hydraulics (central scenario): Sava Q = 1080 m³/s, W = 300 m, h = 6 m; Danube Q = 2700 m³/s, W = 750 m, h = 10 m. Flows from GloFAS; widths and depths are estimates. Longitudinal dispersion uses Fischer's formula.
- Distances: Barič → Sava–Danube confluence 32 km; confluence → Baziaș (Romanian border) 95 km.

## Main results (central scenario)

- **At night**, the fire lifted the smoke (~120–230 m) above a very shallow inversion (50–100 m), so it passed over the nearest towns. **In the morning**, as the mixing layer grew, it was brought down to the ground (fumigation).
- **Obrenovac** was almost untouched in every scenario, which matches the official air-quality measurements there.
- **On 13 December** the wind turned and carried the smoke toward Umka, Surčin, Belgrade and Pančevo.
- **The explosion cloud** went S–SSE. Its stem touched the ground near Barajevo and Mladenovac in the first 1–3 h; the cap came down in the morning 60–150 km away, over Šumadija.
- **A stronger fire puts less smoke on the ground nearby but spreads it farther.** The peak near the plant falls from 1.0 to 0.28 µg/m³ per tonne between 50 and 800 MW; the overall shape stays similar (correlation 0.98–0.99).
- **River**, per tonne discharged: ~6.5 µg/L at Makiš (Belgrade's water intakes) after ~12 h; ~2.4 µg/L at the confluence; ~1.1 µg/L at Baziaș after ~4 days. In reality the pollution stays along the right (Serbian) bank, where values can be ~2× the cross-section mean.

Result files in `results/`: `receptors_timeseries.csv` (ground concentration every 10 min at 14 towns, per tonne), `plume_rise.csv`, `explosion_cloud_trajectory.csv`, `mass_balance.json`, `river_analytic.csv`.

## Limitations

- The emitted masses are unknown, so all values are per tonne. They can be calibrated against hourly station data (e.g. Surčin, Barajevo): Q = (C_measured − background) / C_model.
- The weather grid is ~50 km, so local terrain (e.g. the Sava valley) is not resolved. Beyond ~250 km east and ~180 km south the model uses the winds at the grid edge, so long-range tracks are only indicative.
- Gaussian models usually underestimate stagnation in calm conditions.
- There is no particle microphysics (coagulation, hygroscopic growth, pyrocumulus) and no chemistry.
- River courses on the map are schematic; river values are cross-section means with no lateral mixing.
- Some code comments and console messages are in Romanian.

## Running it

```bash
pip install -r requirements.txt      # plus ffmpeg for the video
./make_video.sh                      # ~10 min on 2 CPU cores; outputs go to output/
```

Scenarios use environment variables, run from `output/`: `Q0` (MW, default 200), `TAU` (h, 30), `HRS` (96), `TAG` (output name), `SNAP=1` (save map snapshots for the video). For example: `cd output && Q0=800 TAG=q800 python3 ../src/model.py`.

## Data sources

- Weather: [Open-Meteo](https://open-meteo.com/) Historical Forecast API
- River discharge: [GloFAS](https://www.globalfloods.eu/) (Copernicus Emergency Management Service), via the Open-Meteo Flood API

## License

- **Code** (`src/`, `make_video.sh`): [MIT](LICENSE). Free to use, modify and share, with the copyright notice kept.
- **Input data** keeps its original terms: Open-Meteo data is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (credit "Weather data by Open-Meteo.com"); GloFAS data is from the Copernicus Emergency Management Service and is subject to Copernicus terms of use.
- **Results and media** (`results/`, `media/`) are covered by the same MIT license; please credit this repository and keep the "simulation, not measurements" notice.

In memory of the victims of this tragedy.
