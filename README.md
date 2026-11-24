# MAITRI — MOAAP + Indian-monsoon layers (LPS, MTC, MISO, India ARs)

Prototype for the MAITRI project (Multiscale Atmospheric variability Tracking tool for precursors of Extreme events over
India; PI Dr. A. Nikumbh, IIT Bombay). Status: **work in progress** (first build 13 Nov 2026; last update 24 Nov 2026).

## Trial run: 12 June – 20 July 2006, every 12 hours

![Trial run, 12 Jun - 20 Jul 2006: ERA5 rain, MOAAP objects, MISO bands and phase, LPS (v2, T42), MTC and India ARs](docs/figures/trial_run_2006.gif)

Rain (ERA5) with MOAAP objects, and our layers on top: **LPS** (red dot + track; e.g. the deep depression from the Bay of
Bengal, 28 Jun – 7 Jul), **MTC** (purple square; Arabian Sea / Gujarat), **MISO wet/dry bands** (hatched / dotted) with the
MISO phase diagram (right), and **India ARs** (thick red outline). Full-resolution 6-hourly animation:
`runs/2006_jun10_jul20/overlay_2006_lps_v2_t42.html` (made with `scripts/make_overlay.py`).

## LPS: Vishnu et al. (2020) tracker — done and verified (24 Nov 2026)

![Trial 26 Jun - 8 Jul 2006 with the Vishnu-method LPS tracker (L = low, D = depression)](docs/figures/trial_2006_jun26_jul08_vishnu.gif)

The MAITRI LPS layer now reproduces Vishnu et al. (2020) exactly (850 hPa streamfunction + TempestExtremes): against their
published ERA5 catalogue, JJAS 2000–2018, **254 of 260 South Asian moist LPS found (98 %), CSI 0.94**, identical positions and
streamfunction (median difference 0.002 %). Method, verification and data issues: **`docs/lps_vishnu_method.md`**.

## Status at a glance (24 Nov 2026)

| Layer | Method (source) | Built | Validated against | Result so far |
|---|---|---|---|---|
| MOAAP objects (18 types) | Prein et al. 2023, upstream code unchanged | ✅ | — (upstream) | runs for 2006 and 2021 |
| **LPS** (Vishnu et al. 2020 tracker) | 850 hPa streamfunction (windspharm, below-ground winds = 0) + TempestExtremes with the authors' commands (Zenodo 3890646) | ✅ | Vishnu et al. ERA5 catalogue, JJAS 2000–2018 | **254/260 found (98 %), CSI 0.94 — verified** (`docs/lps_vishnu_method.md`) |
| LPS (`lps_hb.py` v2, superseded 23 Nov) | Hurley & Boos 2015 rebuilt from the TRACK papers | ✅ | HB15 counts 1979–2003 | 72 % of HB15's count; kept for the record |
| **MTC** (`mtc.py`) | Kushwaha et al. 2021 (detection, proposal method) + 2023 (tracking); v2 following the authors' code | ✅ (v2 in progress, not yet committed) | IMD event list (Choudhury et al. 2018, 35 events 1988–2008); K21 / K23 counts | **validation running** (ERA5 vorticity 1988–2019 downloading) |
| **MISO bands** (`miso.py`) | interim: GPCP rain regressed on the IITM MISO index (Suhas et al. 2013) + band objects (Kerns & Chen 2016/2020) | ✅ | — | proposal method (Karmakar et al. 2017, MSSA) **not built yet** |
| **India ARs** (`ar_india.py`) | Mahto et al. 2023 | ✅ | Mahto et al. 2023 AR-day counts | ~11 vs ~21 AR days per season — **open** |

Method audits (every rule of each paper vs our code): `docs/lps_method_audit.md`, `docs/mtc_method_audit.md`.
Figures: `docs/lps_figures/`; step-by-step explanation of the MISO layer: `docs/teach_miso/` (open the .html).

This repository runs the MOAAP multi-object tracker (Prein et al. 2023) on ERA5 and adds the three monsoon
features MOAAP does not have, so that for any snapshot we can show **where the low-pressure systems (LPS),
mid-tropospheric cyclones (MTC) and the MISO wet/dry bands were**, on top of MOAAP's own objects
(cyclones, anticyclones, jets, moisture streams/ARs, MCSs, tropical cyclones, equatorial waves).
The aim is integration: every layer uses an existing, published algorithm or dataset, credited below.

![overlay, 1 Jul 2021 12 UTC (ma'am's example date; all layers)](figures/overlay_2021-07-01_12UTC.png)

![overlay, 2 Jul 2006 (all layers incl. our LPS tracker and India ARs)](figures/overlay_2006-07-02_all_layers.png)

![overlay, 1 Jul 2006 12 UTC (MISO phase 2, tracked wet band over central India)](figures/overlay_2006_midframe.png)

![overlay, 22 Jun 2006 (MISO break, Arabian Sea MTC)](figures/overlay_2006-06-22_MTC_break.png)

Animations (6-hourly; open the .html in a browser): `runs/2021_2021-06-15_2021-07-15/overlay_2021.html` (15 Jun – 15 Jul 2021, all layers), `runs/2006_jun10_jul20/overlay_2006_layers.html` (12 Jun – 20 Jul 2006, all layers), `runs/2006_jun10_jul20/overlay_2006_jun12_jul20.html` (2006, before the 18 Nov layers).
MTC check: `figures/mtc_check_2006.png`.

## What each layer is

| Layer | Source / method | Output |
|---|---|---|
| MOAAP objects (incl. tropical waves: Kelvin, ER, MRG, IG, EIG0) | MOAAP (Prein et al. 2023), unchanged upstream code `andreas-prein/MOAAP` @ 975963f, ERA5 hourly 0.25° | `*_ObjectMasks_*.nc` + per-object `.pkl` |
| **LPS** (`moaap_india/lps.py`) | Published track catalogues put on the MOAAP grid/time axis. Primary: Hunt (2021) catalogue v2.1.2, 1979–2019 (ERA-Interim based; method Hunt et al. 2016, Hunt & Fletcher 2019). Reader also handles TempestExtremes files (Vishnu et al. 2020 algorithm) | `LPS_Objects` masks (display disc, default 500 km) + track dict |
| **LPS tracker** (`moaap_india/lps_hb.py`, v2 18–19 Nov 2026) | **Method named in the MAITRI proposal**: Hurley & Boos (2015) — 850 hPa vorticity maxima > 0.5×10⁻⁵ s⁻¹, ≥ 2 days, monsoon domain from the JJA T850 maximum, MSLP anomaly vs 21-day mean with Table-1 categories (low ≥ 2 hPa; depression 4–10 hPa AND 8.5–13.5 m/s; deep ≥ 10 hPa AND ≥ 13.5 m/s), closed SLP contour around the vortex centre. HB15 used the TRACK program (not public); v2 follows the TRACK papers: off-grid maxima (Hodges 1995), displacement and smoothness limits from Hodges (1999, Indian-monsoon example), gap penalty (Hodges 1994), optional T42 truncation of the vorticity (Thorncroft & Hodges 2001); orography filter from Vishnu et al. (2020). ERA5 6-hourly 0.75°. Works for any year. v1 kept as `lps_hb_v1_2026-11-18.py` | `data/lps_hb_tracks_<Y>.csv` (v1), `data/lps_compare/lps_hb_{full,t42}_<Y>.csv` (v2) |
| **India ARs** (`moaap_india/ar_india.py`, added 18 Nov 2026) | Mahto et al. (2023) India-specific AR criteria (IVT > 85th percentile per cell and day, > 150; ≥ 500 cells touching India; ≥ 5 % north of 20°N; poleward direction; mean IVT > 500 over India; length > 2000 km on the Guan & Waliser 2015 axis, L/W > 2; not round). Replaces MOAAP's AR step, which uses a fixed 500 and deletes ARs centred within 20° of the equator | `data/ar_india_<Y>.nc` + `.csv` |
| **MTC** (`moaap_india/mtc.py`) | Detection and MTC label of Kushwaha, Sukhatme & Nanjundiah (2021); automatic ERA5 six-hourly tracking of Kushwaha et al. (2023); ERA5 z, u, v, q on 27 levels 1000–100 hPa at 1.5° + surface pressure | candidate table + tracks CSV (`is_mtc` flag) |
| **MISO** (`moaap_india/miso.py`) | GPCP 1DD rain (Huffman et al. 2001), 25–90-day Lanczos band-pass (Duchon 1979), regressed on the IITM MISO index (MISO1, MISO2; Suhas et al. 2013); wet/dry bands beyond ±1σ of the JJAS 25–90-day rain (Zhang & Ling 2017; Kottapalli et al. 2025), daily objects ≥ 3×10⁵ km² linked by ≥ 50 % overlap (Kerns & Chen 2016, 2020), ≥ 3 days (Rajeevan et al. 2010) | `miso_rain`, `MISO_wet_Objects`, `MISO_dry_Objects` + per-band characteristics (centroid track, area, northward speed) |

### LPS — details
* `read_hunt()`, `read_tempestextremes()` → `select()` → `interpolate_tracks()` (6-hourly → MOAAP hourly, positions only)
  → `tracks_to_masks()` (MOAAP-style integer label array) and `track_characteristics()` (times, track, intensity, speed, lifetime).
* The 500 km disc is a **display / attribution footprint**, not a detected outline; the track points are the data.
* Why Hunt is primary: in the test period (Jun–Jul 2006) the Hunt catalogue and MOAAP's own surface-cyclone objects both
  show the strong low of 26 Jun–6 Jul 2006 (head of the Bay → central India), while a TempestExtremes track file of unconfirmed
  provenance had no track over India 23 Jun–14 Jul 2006.
  The official Vishnu et al. (2020) dataset (Zenodo 10.5281/zenodo.3890646, ERA5 1979–2019) should be downloaded and compared.
* Hunt v2.1.2 ends in 2019; for later years use Hunt v3.0 (ERA5, 1979–2021, 10.5281/zenodo.7568990) or v4.1 (ERA5 1940–2025,
  10.5281/zenodo.17175589) — not yet downloaded.

### MTC — details (every rule from the papers; read in full from arXiv:2011.13972 [K21] and arXiv:2203.04060 [K23])
| Step | Rule | Source |
|---|---|---|
| Data | ERA5 6-hourly, 27 levels 1000–100 hPa, interpolated to 1.5° | [K23] §2 (ERA5, 6-hourly, 1.5° charts); [K21] §2 (1000–100 hPa, 1.5°) |
| Centres | grid point of 600 hPa height lower than its 8 neighbours; no merging (none described) | [K21] §3 |
| Domain | 0–30°N, 50–140°E | [K21] §4 (South Asia) |
| Topography | reject if 600 hPa is below ground within 4° of the centre (ERA5: surface pressure < 600 hPa) | [K21] footnote 1 |
| Box | all properties averaged over a 4° × 4° box | [K21] §3 |
| Layers | ξm: 650–500 hPa; ξl: 1000–850 hPa; Qm: 650–500 hPa; Pξ: level of max vorticity in 1000–100 hPa | [K21] §3 |
| MTC point | 650 ≥ Pξ ≥ 500, ξm > 0, ξl > 0, Δξ > 1.5×10⁻⁵, Qm > 2 g/kg, ξm > 1.5×10⁻⁵ | [K21] §3 constraints 1, 3 |
| LTC point | 1000 ≥ Pξ ≥ 700, ξm > 0, ξl > 0, Δξ < 0.5×10⁻⁵, Qm > 2 g/kg, ξm > 1.5×10⁻⁵ | [K21] §3 constraints 2, 3 |
| Tracked centres | ξm > 1×10⁻⁵ s⁻¹ | [K23] §3.2 |
| First guess | P* = P(tₙ) + q[P(tₙ) − P(tₙ₋₁)], q = 1; nearest centre within 500 km | [K23] §3.2, Fig. S6; Hanley & Caballero (2012) |
| Vorticity check | ξ* = ξ(tₙ) + r[ξ(tₙ) − ξ(tₙ₋₁)], r = 0.75; ξ* − ξ(candidate) < 5×10⁻⁵ (as written) | [K23] §3.2 |
| End / keep | end after 12 h with no valid candidate; keep tracks lasting > 3 days | [K23] §3.2 |
| MTC label | Δξ > 1.5×10⁻⁵ (with Qm > 2, ξm > 1.5×10⁻⁵) on ≥ 2 days, and ξm > 1.5×10⁻⁵ on ≥ 2 consecutive days; evaluated at 12 UTC (once daily, as in [K21]); Pξ not used during tracking | [K21] §3.2 items 4–5, §4 |
| MTC / LTC phase | days with Δξ > 1.5×10⁻⁵ / Δξ < 0.5×10⁻⁵ | [K21] §4 |

* **Not applied:** the [K23] "strong and rainy NE Arabian Sea system" filter (composite vorticity > 2×10⁻⁵, composite TRMM rain
  > 7.6 mm/day, ≥ 24 h in their box, Fig. S6). It selects the systems of their regional study; the averaging area of
  "composite" is not stated and the box is given only as a figure.
* **Remaining differences from the papers:** [K21] tracked by hand on daily MERRA-2 maps; we use the automatic [K23]
  tracker on ERA5. [K23] states the vorticity test one-sided (ξ* − ξ < 5×10⁻⁵); Hanley & Caballero (2012) and Praveen et al.
  (2015) could not be opened (paywalled; AMS blocks automated reading) to check whether it is meant as an absolute value.
* The first version (0.5° data, 16 levels, own window/merge choices, a stricter "8 consecutive 6-h points" label) is superseded;
  its script is kept as `scripts/run_mtc_v0_0p5deg.py`.

### MISO — details
* Daily GPCP 1DD v1.3 rain, 1997–2020 → anomaly (minus mean + 3 harmonics daily climatology) → 25–90-day Lanczos band-pass
  (201 weights; the band of our earlier MISO code).
* Least-squares regression on MISO1 and MISO2 over JJAS 1998–2020 (2798 days) gives two maps; MISO rain(day) = A·MISO1 + B·MISO2.
  Only the MISO-related part is kept (MJO and local slow anomalies drop out). The index explains ~18 % of 25–90-day rain variance
  inside the index domain.
* Objects (changed 17 Nov 2026; every setting now from a paper, the 13 Nov version used own choices and is kept as `track_miso_v0`):
  | Rule | Value | Source |
  |---|---|---|
  | wet / dry band | MISO rain ≥ +1σ / ≤ −1σ, σ = JJAS (1998–2020) standard deviation of the 25–90-day filtered GPCP rain **at each grid point** | Zhang & Ling (2017): envelopes P′ > σ_P, σ "at each longitude grid point"; Kottapalli & Vinayachandran (2025): "JJAS standard deviation of the ISO-filtered rainfall"; ±1 also Rajeevan et al. (2010), Suhas et al. (2013), Kikuchi (2021) |
  | domain | 60.5–95.5°E, 12.5°S–30.5°N | Suhas et al. (2013) index domain |
  | daily object | contiguous cells, diagonal neighbours not connected, area ≥ 3×10⁵ km² | Kerns & Chen (2016, 2020): "minimum size of 400 contiguous grid cells (~300,000 km²)", "diagonal connectivity is not considered" |
  | link in time | objects on consecutive days overlap by ≥ 50 % of the grid points of either object | Kerns & Chen (2016, 2020) |
  | lifetime | ≥ 3 consecutive days | Rajeevan et al. (2010); Kikuchi (2021) |
  Deviations, stated openly: (i) Kerns & Chen link 3-hourly objects of 3-day-mean, Gaussian-smoothed *total* rain; we link daily
  objects of band-passed *anomalies* (as Zhang & Ling), so no extra smoothing; (ii) Kerns & Chen keep split/merged systems as separate
  overlapping systems, we join a split/merger into one band; (iii) their 7-day minimum is for MJO systems in 3-hourly data, we use the
  3-day spell length of Rajeevan et al. (2010), the Indian active/break standard.
  Because the MISO rain is the index-regressed part (its JJAS σ is ~0.5 of the full filtered σ), bands appear only when the index is strong
  (amplitude ≳ 2). In Jul–Aug 2006 the amplitude was 0.4–1.3, so there are no bands then — the Aug 2006 rain came from LPSs, not the MISO.
* 2006 example: wet band #2, 15 Jun → 4 Jul, centroid 1.6°S → 16.0°N, **+1.21° per day**, peak area 5.9 M km² (v0: 12 Jun → 10 Jul, +1.04°/day). Whole season: 3 wet and 8 dry bands (v0: 10 and 8).
* Note on the index data: the paper (Suhas et al. 2013) describes real-time monitoring with GPCP rain; IITM's README states that the
  archived index files (1998–2019) are derived from IMD 0.25° rain, and IITM's page gives the domain as 60–90°E, 12°S–30°N.
  Our map layer uses GPCP only to draw the band (it covers the ocean); phase and amplitude are always the IITM values.
  Our earlier independent reproduction of the index from GPCP matched it at r ≈ 0.90.

## Repository layout
```
moaap_india/           python package: lps.py, mtc.py, miso.py
scripts/               run_month.py (MOAAP run), build_miso.py, download_z600.py, run_mtc.py, make_overlay.py
runs/2006_jun10_jul20/ MOAAP output (10 Jun–20 Jul 2006, 30°S–60°N, all longitudes), animations
data/                  miso_layer_2006.nc, miso_objects_2006.pkl, mtc_candidates_2006.csv, mtc_tracks_2006.csv, era5_z600/
figures/               still frames used in this README
```

## How to reproduce (env: `~/.conda/envs/env_1`)
```bash
python scripts/build_miso.py 2006                       # MISO layer + band objects (~1 min, 32 cores)
python scripts/run_month.py               # MOAAP, all trackers (~1 h, ~110 GB RAM)
python scripts/download_era5_mtc.py VAR (geopotential, u_component_of_wind, v_component_of_wind, specific_humidity)
python scripts/download_era5_sp_1p5.py && python scripts/run_mtc.py   # MTC (CDS account needed)
python scripts/make_overlay.py runs/2006_jun10_jul20 2006 2006-06-12T00 2006-07-20T18 6 overlay_2006 \
       --mtc data/mtc_tracks_2006.csv                   # India animation (gif + html)
```
MOAAP input: preprocessed ERA5 files `INPUT_MOAAP_<year>.nc` (JJAS hourly, global 0.25°); set their location in
`config/paths_local.json` (copy `config/paths_example.json`). Units match the MOAAP code (Q850 kg/kg, Z500 m² s⁻², SLP Pa, PR mm/h, Tb K).

## Known limitations / next steps
* Demo season is 2006 because all inputs overlap there (IITM index 1998–2020, Hunt LPS ≤ 2019, preprocessed MOAAP input 2001–2022 with gaps).
  For 1 July 2021 (ma'am's example): LPS needs Hunt v3/v4 or Vishnu ERA5 tracks; MISO phase needs our own index computation for 2021.
* MTC: our code re-implements the published Kushwaha et al. rules (no code was available). Jun–Jul 2006 gives 21 tracks
  > 3 days in 0–30°N, 50–140°E, 11 with the MTC label; over 50–100°E: Arabian Sea 19–25 Jun, NE Arabian Sea 26 Jun–4 Jul,
  Bay of Bengal low 26 Jun–6 Jul that continues into the Arabian Sea on 5 Jul (the [K23] "Type 1" route), Gujarat/Arabian
  Sea 15–21 Jul, Indochina 27–31 Jul. The [K21] label is permissive by design (2 days with Δξ > 1.5×10⁻⁵ anywhere in the
  life): e.g. typhoon Ewiniar (W Pacific, 29 Jun–9 Jul) is labelled MTC from 2 such days. Not yet compared with a
  published event list (IMD/Choudhury et al. 2018 list ends 2008 and was not accessible here).
* MOAAP's "tropical cyclone" objects over India can be strong monsoon lows; check against the IMD record before calling them TCs.
* MISO objects are on the 1° GPCP grid (blocky outlines); the band is a regression-based typical pattern, not the full rain anomaly.

## References (DOIs checked against Crossref/Zenodo)
* Prein, A. F., Mooney, P. A., & Done, J. M. (2023). The multi-scale interactions of atmospheric phenomenon in mean and extreme precipitation. *Earth's Future*, 11, e2023EF003534. https://doi.org/10.1029/2023EF003534
* Hunt, K. M. R. (2021). Monsoon low-pressure-system tracks over South Asia (1979–2019), v2.1.2. Zenodo. https://doi.org/10.5281/zenodo.5575336
* Hunt, K. M. R., Turner, A. G., Inness, P. M., Parker, D. E., & Levine, R. C. (2016). On the structure and dynamics of Indian monsoon depressions. *Mon. Wea. Rev.*, 144, 3391–3416. https://doi.org/10.1175/MWR-D-15-0138.1
* Hunt, K. M. R., & Fletcher, J. K. (2019). The relationship between Indian monsoon rainfall and low-pressure systems. *Clim. Dyn.*, 53, 1859–1871. https://doi.org/10.1007/s00382-019-04744-x
* Vishnu, S., Boos, W. R., Ullrich, P. A., & O'Brien, T. A. (2020). Assessing historical variability of South Asian monsoon lows and depressions with an optimized tracking algorithm. *J. Geophys. Res. Atmos.*, 125, e2020JD032977. https://doi.org/10.1029/2020JD032977 (dataset: https://doi.org/10.5281/zenodo.3890646)
* Ullrich, P. A., & Zarzycki, C. M. (2017). TempestExtremes. *Geosci. Model Dev.*, 10, 1069–1090. https://doi.org/10.5194/gmd-10-1069-2017
* Ullrich, P. A., Zarzycki, C. M., McClenny, E. E., Pinheiro, M. C., Stansfield, A. M., & Reed, K. A. (2021). TempestExtremes v2.1: a community framework for feature detection, tracking, and analysis in large datasets. *Geosci. Model Dev.*, 14, 5023–5048. https://doi.org/10.5194/gmd-14-5023-2021
* Dawson, A. (2016). Windspharm: a high-level library for global wind field computations using spherical harmonics. *J. Open Res. Softw.*, 4, e31. https://doi.org/10.5334/jors.129
* Suhas, D. L., Vishnu, S., Goyal, S., Sarkar, S., Mukhopadhyay, P., Ullrich, P. A., & Boos, W. R. (2024). Automated operational forecasting of monsoon low pressure systems. *Bull. Amer. Meteor. Soc.*, 105. https://doi.org/10.1175/BAMS-D-23-0067.1
* Kushwaha, P., Sukhatme, J., & Nanjundiah, R. S. (2021). A global tropical survey of mid-tropospheric cyclones. *Mon. Wea. Rev.* https://doi.org/10.1175/MWR-D-20-0222.1 (criteria read from arXiv:2011.13972)
* Hanley, J., & Caballero, R. (2012). Objective identification and tracking of multicentre cyclones in the ERA-Interim reanalysis dataset. *Q. J. R. Meteorol. Soc.*, 138, 612–625. https://doi.org/10.1002/qj.948
* Praveen, V., Sandeep, S., & Ajayamohan, R. S. (2015). On the relationship between mean monsoon precipitation and low pressure systems in climate model simulations. *J. Climate*, 28, 5305–5324. https://doi.org/10.1175/JCLI-D-14-00415.1
* Kushwaha, P., Sukhatme, J., & Nanjundiah, R. S. (2023). Classification of mid-tropospheric cyclones over the Arabian Sea and western India. *Q. J. R. Meteorol. Soc.*, 149, 1572–1592. https://doi.org/10.1002/qj.4466
* Suhas, E., Neena, J. M., & Goswami, B. N. (2013). An Indian monsoon intraseasonal oscillations (MISO) index for real time monitoring and forecast verification. *Clim. Dyn.*, 40, 2605–2616. https://doi.org/10.1007/s00382-012-1462-5
* Kerns, B. W., & Chen, S. S. (2016). Large-scale precipitation tracking and the MJO over the Maritime Continent and Indo-Pacific warm pool. *J. Geophys. Res. Atmos.*, 121, 8755–8776. https://doi.org/10.1002/2015JD024661
* Kerns, B. W., & Chen, S. S. (2020). A 20-year climatology of Madden-Julian Oscillation convection: Large-scale precipitation tracking from TRMM-GPM rainfall. *J. Geophys. Res. Atmos.*, 125, e2019JD032142. https://doi.org/10.1029/2019JD032142
* Zhang, C., & Ling, J. (2017). Barrier effect of the Indo-Pacific Maritime Continent on the MJO: Perspectives from tracking MJO precipitation. *J. Climate*, 30, 3439–3459. https://doi.org/10.1175/JCLI-D-16-0614.1
* Kottapalli, A., & Vinayachandran, P. (2025). Equatorial convection controls boreal summer intraseasonal oscillations in the present and future climates. *npj Clim. Atmos. Sci.*, 8, 82. https://doi.org/10.1038/s41612-025-00959-4
* Rajeevan, M., Gadgil, S., & Bhate, J. (2010). Active and break spells of the Indian summer monsoon. *J. Earth Syst. Sci.*, 119, 229–247. https://doi.org/10.1007/s12040-010-0019-4
* Kikuchi, K. (2021). The boreal summer intraseasonal oscillation (BSISO): A review. *J. Meteor. Soc. Japan*, 99, 933–972. https://doi.org/10.2151/jmsj.2021-045
* Duchon, C. E. (1979). Lanczos filtering in one and two dimensions. *J. Appl. Meteor.*, 18, 1016–1022. https://doi.org/10.1175/1520-0450(1979)018<1016:LFIOAT>2.0.CO;2
* Huffman, G. J., et al. (2001). Global precipitation at one-degree daily resolution from multisatellite observations. *J. Hydrometeor.*, 2, 36–50. https://doi.org/10.1175/1525-7541(2001)002<0036:GPAODD>2.0.CO;2
* Hersbach, H., et al. (2020). The ERA5 global reanalysis. *Q. J. R. Meteorol. Soc.*, 146, 1999–2049. https://doi.org/10.1002/qj.3803
