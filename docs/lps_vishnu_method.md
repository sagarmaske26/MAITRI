# MAITRI LPS layer — Vishnu et al. (2020) tracker: implementation and verification (24 Nov 2026)

**Status: done and verified for JJAS 2000–2018.** This replaces the Hurley & Boos (2015) rebuild (`moaap_india/lps_hb.py`, kept for
the record) as the MAITRI LPS method (PI decision, 23 Nov 2026: current state of the art, also used operationally at IITM/IMD,
Suhas et al. 2024 BAMS).

## Method
Vishnu, Boos, Ullrich & O'Brien (2020), JGR 125, e2020JD032977 (doi:10.1029/2020JD032977); commands from their Zenodo record
(doi:10.5281/zenodo.3890646, `Run_tempest_lps.sh`), run with TempestExtremes 2.4.2 (Ullrich & Zarzycki 2017; Ullrich et al. 2021).

| Step | What | Script |
|---|---|---|
| 1 | 850 hPa streamfunction ψ from ERA5 u, v (global 0.25°, 00/06/12/18 UTC, Jun–Sep): **winds set to 0 where 850 hPa is below the surface** (surface pressure < 850 hPa; Vishnu 2020 App. A), then global spherical-harmonic inversion with windspharm (Dawson 2016) | `scripts/build_psi850.py` |
| 2 | Candidate lows: ψ minima with a closed contour +1.25×10⁶ m²/s within 10°, merge 5°, 35S–35N (DetectNodes) | `scripts/prep_tempest_inputs.py`, `scripts/run_tempest_lps.sh` |
| 3 | Tracks: ≤ 3° between steps, gaps ≤ 12 h, ≥ 1 day, max surface geopotential within 2° ≤ 8000 m²/s² on ≥ 1 day (StitchNodes) | `run_tempest_lps.sh` |
| 4 | MSLP closed-contour drop within 10°, 10 m wind max within 3° (NodeFileEditor) | `run_tempest_lps.sh` |
| 5 | Moist LPS (RH850 3° mean ≥ 85 % on ≥ 1 day cumulative; else heat low); depression (ΔMSLP ≥ 4 hPa and wind ≥ 8.5 m/s for ≥ 6 h) | `scripts/export_vishnu_tracks.py` |

Choices not stated in the paper, documented here: (a) the ψ software (Vishnu et al. do not name it) — windspharm, verified below;
(b) 6-hourly input (the algorithm was trained on 6-hourly reanalyses; their ERA5 catalogue is hourly); (c) in the published script
the 6-hourly block names the orography column `zs` but thresholds `zhi` — the catalogue shows the 8000 m²/s² rule was applied,
so `zs` is used; (d) no RH threshold at stitching (the published catalogue contains heat lows; moist/heat split afterwards, as in
their Python scripts). Option names follow TempestExtremes 2.4.2 (`--in_fmt`, `--mintime`).

## Verification against the published ERA5 catalogue (Zenodo 3890646), JJAS 2000–2018
* **ψ:** our ψ at every catalogue track point vs the ψ the catalogue stores: median difference 0.001–0.003 % in every year
  (2006: correlation 1.00000 over 2,745 points). Without the below-ground step the difference is 1.7 % (up to 17 %).
* **Tracks** (South Asian moist LPS, genesis 5–30N 50–100E; match = within 3° for ≥ 1 day, Vishnu 2020 sec. 2.5):
  **254 of 260 catalogue LPS found (98 %), 20 extra in 19 seasons, CSI 0.94** (per year 0.86–1.00); matched positions identical.
  For scale: Vishnu et al.'s own ERA5 vs the hand-analysed Sikka archive: CSI 0.83.
* All 6 misses diagnosed: the centre moves > 3° within one 6-h step (track broken at 6-hourly sampling) or is detected
  intermittently — both effects of 6-hourly vs hourly sampling with fixed stitching rules; detection itself is identical.
* Depressions: 131 (ours) vs 113 (catalogue): "≥ 6 h sustained" is one point at 6-hourly sampling vs six at hourly.

Table: `data/lps_vishnu_repro_table_2000_2018.csv` · per-region summary `data/lps_vishnu_repro_summary.csv` ·
ψ check `data/psi_vs_vishnu_summary_<Y>.csv` · figure `docs/figures/lps_vishnu_repro_2000_2018.png`, 2006 map
`docs/figures/lps_vishnu_repro_2006.png`.

![verification 2000-2018](figures/lps_vishnu_repro_2000_2018.png)

## Input data problems found (and handled)
Three files in the shared ERA5 archive on the HPC were wrong; each was caught by the checks above, replaced by a fresh ERA5
download, and the year reprocessed:
* "v850 2012" file contains 200 hPa wind → `scripts/download_v850_2012.py`;
* u850 2018 is constant (−1.59 m/s everywhere) from 19 Aug 06 UTC → `scripts/download_u850_2018.py`;
* MSLP 2010 is constant (99,334 Pa) for the whole season → `scripts/download_msl_fix.py` (ψ and tracks unaffected; depression labels fixed).
`build_psi850.py` and `prep_tempest_inputs.py` now stop on any missing value, wrong level or constant map.

## Output
`data/lps_vishnu_tracks_<Y>.csv` (2000–2018): moist Northern-Hemisphere LPS, one row per 6-h point
(track_id, time, lat, lon, ψ, MSLP, ΔMSLP, wind, RH, depression flag, south_asia_genesis).
Overlay: `scripts/make_overlay.py ... --lps data/lps_vishnu_tracks_<Y>.csv` → `docs/figures/trial_2006_jun26_jul08_vishnu.gif`.

## Run it
Environment: TempestExtremes 2.4.2 + windspharm (conda-forge) in a separate env; input locations in `config/paths_local.json`
(template `config/paths_example.json`). Per year: `build_psi850.py Y` → `compare_psi_vishnu.py Y` → `prep_tempest_inputs.py Y` →
`run_tempest_lps.sh Y` → `compare_tracks_vishnu.py Y` → `export_vishnu_tracks.py Y`; many years in parallel: `run_vishnu_worker.sh N`.
Extra ERA5 fields (10 m wind, surface pressure, RH850 where missing): `download_era5_vishnu_extra.py`.
