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
| `src/fetch_sepa.py` | Downloads hourly air-quality data from the Serbian SEPA open-data API |
| `src/compare_stations.py` | Compares model runs with the station data (timing / pattern check, no inversion) |
| `src/compare_downwind.py` | Checks the stations that were downwind right after the explosion, plus Timișoara |
| `data/grid_met.npz` | Regional weather grid used in the published run |
| `data/sepa_hourly_full_2026-12-09_to_17.csv` | Archived hourly station data, **full precision** as served by the API (11 SEPA stations, 9–17 Dec 2026, 16,729 values incl. NOx; snapshot 20261220010611, downloaded 20 Dec 2026) |
| `data/sepa_hourly_2026-12-09_to_17.csv`, `data/sepa_stations.csv` | Same data, rounded (used by `compare_stations.py`), and station coordinates |
| `data/sepa_hourly_extra_2026-12-09_to_17.csv` | 7 more SEPA stations, archived 21 Dec 2026, values rounded to 3 decimals: Sopot, Mladenovac, Veliki Crljeni (PM10, PM2.5, CO where measured), Kostolac, Inđija, Kikinda (PM10, PM2.5), Vršac (PM10, PM2.5, NO2, SO2, O3) |
| `data/timisoara_rnmca_pm10_…csv`, `data/timisoara_rnmca_pm25_…csv` | Timișoara stations TM-1…TM-5 of the Romanian network (RNMCA, calitateaer.ro), hourly PM10 and PM2.5, 9–17 Dec 2026, read from the public report tool on 21 Dec 2026 |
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

Result files in `results/`: `receptors_timeseries.csv` (ground concentration every 10 min at the 11 SEPA stations plus Umka, Mladenovac and Timișoara, per tonne), `receptors_timeseries_v2.csv` (run `FLOW=0.1`, with Sopot, Mladenovac, Veliki Crljeni, Kostolac, Vršac, Kikinda, Inđija added), `downwind_check.csv`, `timisoara_check.csv`, `station_comparison.csv`, `plume_rise.csv`, `explosion_cloud_trajectory.csv`, `mass_balance.json`, `river_analytic.csv`.

## Station data and comparison with the model

**Data.** These are hourly, preliminary (not validated) measurements from 11 automatic stations of the Serbian Environmental Protection Agency: Surčin, Barajevo, the three Obrenovac stations, Lazarevac, Novi Beograd, Stari grad, Zemun Ugrinovačka, Pančevo and Smederevo. They cover PM10, PM2.5, CO, NO, NO2, SO2 and O3, plus benzene at some stations, from 9 to 17 December 2026. The source is the SEPA open-data API (listed on data.gov.rs), which keeps only the last 30 days, so a copy is archived in `data/`. Two copies are archived: full precision as served by the API (`sepa_hourly_full_…`, downloaded on 20 Dec 2026), and a rounded copy used by the scripts. `src/fetch_sepa.py` downloads the same data again, as long as it is within the API's 30-day window. The measurements near the plant by the Belgrade Institute of Public Health (formaldehyde, benzene, acrolein) are not published as data.

**Comparison** (`src/compare_stations.py`, results in `results/station_comparison.csv`). The observed signal is each station's hourly value minus its 25-hour running median. The test is whether the model puts the plume at a station in the hours when the station rises above its own background. This is a timing check, not an inversion.

- **Barajevo:** the model's first-morning fumigation (12 Dec, ~09:00 local) coincides with a PM2.5 and CO rise at the station (~10:00).
- **Evening peaks are mostly winter background.** Evening peaks at Surčin, Zemun and Obrenovac on 12 Dec looked like a plume, but evenings before the explosion were as polluted or worse (Zemun PM2.5 152 µg/m³ on 9 Dec). Similarly, the high values on the evening of 15 Dec appear at almost every station, including those far from the plume.
- **A cold smoke fraction helps.** Releasing part of the fire smoke low, with no buoyant rise (smouldering), improves the agreement. The mean rank correlation between model and observed anomaly rises from 0.14 to 0.28–0.29 for PM2.5 and from 0.11 to 0.24–0.26 for CO with a 10–30 % cold fraction. The agreement stays weak overall, because winter heating dominates the station signal.
- **Widening the plume does not help.** Adding a wind-direction uncertainty spread (σy ≥ 0.25 × distance) made the agreement worse.

Model options (environment variables): `FLOW` is the cold smouldering fraction released at 15 m with no plume rise (default 0, as in the published video). `SIGTH` is the extra horizontal spread as a fraction of the distance travelled (default 0).

## Downwind stations right after the explosion (`src/compare_downwind.py`)

The model (run `FLOW=0.1`, receptors at the exact station coordinates) sends the **explosion cloud** S–SSE. Its low part should touch the ground at Barajevo around 03:30 UTC (04:30 local) on 12 Dec, Sopot around 04:40 UTC and Mladenovac around 05:50 UTC; the **fire smoke** should be brought down there by the morning fumigation, 08:20–09:40 UTC. For each of these hours the observed PM2.5 and CO are compared with the same clock hour on the other days (robust z-score; ~0 = ordinary, ≥ 2 = a clear signal). Results in `results/downwind_check.csv`.

- **No station shows a clear jump at the predicted arrival of the explosion cloud** (z between −0.7 and +0.2 at Barajevo, Sopot, Mladenovac). The early morning of 12 Dec was in fact cleaner than usual there, after the front of 11 Dec. Either the cloud passed above the stations (most of its mass was in the cap, 700–1400 m) or its direction differed from the model's by more than ~10–20°.
- **The fire-smoke fumigation** gives at most a weak signal: Barajevo PM2.5 28 µg/m³ in the 09–10 UTC hour against ~13 on other mornings (z ≈ +1.1), CO 0.50 against ~0.3 mg/m³. Sopot and Mladenovac show nothing unusual; Mladenovac's morning peak on 12 Dec is the same as on other mornings (traffic / heating).
- Veliki Crljeni (next to the Kolubara lignite plants) has frequent local spikes of several hundred µg/m³ and cannot be used. Lazarevac and Veliki Crljeni are outside the modelled path anyway.
- **What this means:** the model's direction and timing are not contradicted, but the stations cannot confirm the explosion cloud either. The emitted mass is constrained only loosely: with the model's dilution (~0.5 µg/m³ per tonne at Barajevo during fumigation) the +10–15 µg/m³ seen at Barajevo would correspond to some tens of tonnes of fine smoke particles, while the absence of any signal at Sopot and Mladenovac argues for less. This is an order-of-magnitude statement, not an inversion.

## Timișoara

Modelled at Timișoara: about 0.0017 µg/m³ per tonne at ground level, around 20:30 UTC on 13 Dec (22:30 local). Observed (RNMCA stations TM-1…TM-5, evening maxima 18–24 h local, `results/timisoara_check.csv`): PM10 15–35 µg/m³ and PM2.5 13–17 µg/m³ on 13 Dec, within the range of the other evenings (PM2.5 8–38). TM-5 had high PM10 around midday on 13 Dec (64 µg/m³ at 12 h) with much lower PM2.5; the same midday pattern recurs on 15–17 Dec, so it is a local coarse-dust source. **Nothing at Timișoara can be attributed to Barič**: a visible increase of ~5 µg/m³ would need thousands of tonnes of smoke in the model. The Serbian Banat stations (Vršac, Kikinda, Inđija) were also unremarkable on 13 Dec; Vršac's large peaks on the evenings of 15 and 17 Dec are regional episodes.

## How much exploded? A seismic order of magnitude

The main blast (02:40:36 UTC, 12 Dec) was recorded as a magnitude 2.8 event at depth ~0 km, epicentre 44.657 N 20.262 E, i.e. at the plant (Serbian seismological service, reported by EMSC and the press). Comparable surface explosions:

| Event | Magnitude | Yield (TNT equivalent) |
|---|---|---|
| Beirut 2020 | Mw 3.47 | 0.5–1.1 kt (seismic, Pilger et al. 2021) |
| Tianjin 2015, second blast | M 2.9 | ~22 t from seismic energy alone (a lower bound) |
| Barič 2026 | M 2.8 | ? |

Scaling from Beirut with yield ∝ 10^(ΔM/b), b = 0.67–1, gives **roughly 50–250 t TNT equivalent** for the main blast. A difference of ±0.3 between magnitude types (local ML vs moment Mw), the soft alluvial ground of the Sava plain (weak coupling, which would mean a larger yield) and the 4–5 separate detonations make this uncertain by at least a factor of 2–3; a reasonable statement is **"tens to a few hundred tonnes, most likely around 100 t TNT equivalent"**. Military explosives such as RDX, HMX and PETN release 1.2–1.7× more energy per kg than TNT, so the mass of explosive that detonated could be somewhat smaller; material that burned instead of detonating is not seen by seismometers at all. This is consistent with the plant director's statement that hundreds of tonnes of explosives were stored on site, but it is not a measurement of the amount.

Sources: magnitude and location as reported by the Serbian seismological service via the press (e.g. Novi list, N1) and catalogued by earthquake aggregators; Beirut: Pilger et al., *Sci. Rep.* 11, 14144 (2021); Tianjin: seismic-energy equivalents as summarised in the Wikipedia article on the 2015 Tianjin explosions (official total yield ~450 t TNT, so the seismic figures are lower bounds).

## Limitations

- The emitted masses are unknown, so all values are per tonne. In principle they could be calibrated against the station data: Q = (C_measured − background) / C_model. In practice the winter heating background makes this very uncertain (see above).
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
- Air quality, Serbia: SEPA open-data API (preliminary hourly data)
- Air quality, Romania: Rețeaua Națională de Monitorizare a Calității Aerului, [calitateaer.ro](https://www.calitateaer.ro) (ANPM / APM Timiș), provisional hourly data
- River discharge: [GloFAS](https://www.globalfloods.eu/) (Copernicus Emergency Management Service), via the Open-Meteo Flood API

## License

- **Code** (`src/`, `make_video.sh`): [MIT](LICENSE). Free to use, modify and share, with the copyright notice kept.
- **Input data** keeps its original terms: SEPA station data is open data under the Serbian e-Government Act (CC BY-equivalent); Romanian RNMCA data is public information from ANPM (credit "calitateaer.ro, ANPM"), provided without guarantee; Open-Meteo data is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (credit "Weather data by Open-Meteo.com"); GloFAS data is from the Copernicus Emergency Management Service and is subject to Copernicus terms of use.
- **Results and media** (`results/`, `media/`) are covered by the same MIT license; please credit this repository and keep the "simulation, not measurements" notice.

In memory of the victims of this tragedy.
