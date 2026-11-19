# Running moaap_india for any year

All commands from `code_files/MOAAP/moaap_india`, Python = `~/.conda/envs/env_1/bin/python`.
Every script skips work whose output already exists (delete the output to redo it).

## One command
```bash
scripts/run_year.sh 2021 2021-06-15T00 2021-07-15T18
```
This builds the MISO layer, LPS tracks, MTC tracks and India ARs (if missing), runs MOAAP for the window, and makes
`runs/2021_2021-06-15_2021-07-15/overlay_2021.html` (+ `.gif`). MOAAP needs ~1 h and ~140 GB RAM for a month.

## What data each layer needs, and what is already on disk (18 Nov 2026)

| Layer | Script | Input | Years ready |
|---|---|---|---|
| MOAAP (Prein et al. 2023) | `run_moaap.py YEAR T0 T1` | preprocessed ERA5 `INPUT_MOAAP_<Y>.nc` (location in `config/paths_local.json`) | 2001–2011, 2013, 2016–2022 |
| LPS (Hurley & Boos 2015) | `run_lps_hb.py YEAR` | `data/era5_lps_0p75/{sfc,uv850}_<Y>_05..10.nc` (12 files/yr), `t850_monthly_JJA_1979_2012.nc`, `sp_monthly_JJA_1979_2012.nc`, `orography_zs.nc` | 2006 done; others downloading (`download_era5_lps.py YEAR ...`) |
| LPS check vs Hunt | `check_lps_vs_hunt.py YEAR` | Hunt et al. catalogue (to 2019) | ≤ 2019 |
| MTC (Kushwaha et al. 2021/2023) | `run_mtc.py YEAR [06,07,08,09]` | `data/era5_mtc_1p5/*_1p5_<Y>_06..09.nc` (20 files/yr) | 2006 (Jun–Jul); others downloading (`download_era5_mtc_year.py YEAR ...`) |
| India ARs (Mahto et al. 2023) | `run_ar_india.py YEAR` | `data/ivt_daily/ivt_daily_<Y>.nc` + `data/ivt_p85_1980_2020.nc` | 1980–2022 (hourly ERA5 IVT; 2022 is JJAS only) |
| MISO index after 2020 | `build_miso_index_gpcp.py` | GPCP 1DD v1.3 (`raw_datasets/GPCP_1DD_v1.3`, 1997–2025) | 1997–2025 → `data/miso_index_gpcp.csv` |
| MISO layer | `build_miso.py YEAR` | GPCP 1DD + index (official ≤ 2020, GPCP reproduction after) | 1998–2025 |
| Overlay | `make_overlay.py RUN YEAR T0 T1 6 NAME --mtc ... --lps-hb ... --ar ...` | outputs above | — |

Background jobs started 18 Nov (logs in `logs/`): CDS downloads for LPS (all years 1980–2022) and MTC (2001–2022),
and `scripts/process_all_years.sh`, which builds LPS / MTC / MISO for each year as soon as its inputs are complete.
Restart either at any time; existing files are skipped.

## Adding a new year (e.g. 2023)
1. MOAAP input: none on the HPC for 2023 — must be preprocessed for MOAAP or another source used.
2. `download_era5_lps.py 2023`, `download_era5_mtc_year.py 2023` (CDS account in `~/.cdsapirc`).
3. Daily IVT: the hourly IVT input stops in 2022 → download ERA5 `vertical_integral_of_{eastward,northward}_water_vapour_flux`
   for 40–120E, 15S–40N, then `build_ivt_daily.py` (set ERA5_HOURLY_IVT_DIR in config/paths_local.json) and `run_ar_india.py 2023`.
4. GPCP for MISO: `scripts/download_gpcp_1dd.sh 2026` when needed, then rerun `build_miso_index_gpcp.py`.

## Validation numbers (2006 unless stated)
* India ARs: 21 AR days in JJAS 2006; Mahto et al. report 1497 JJAS AR days in 1951–2020 ≈ 21 per season; the
  August 2006 Surat-flood AR they name is detected 5–9 Aug 2006.
* LPS: 45 tracks with genesis in 60–100E, 5–30N (JJAS) vs 37 in the Hunt catalogue; 17/37 Hunt tracks matched
  (≥ 1 day within 3°). Deep depressions 29 Jun–4 Jul and 1–16 Aug 2006 are caught.
* MISO index (GPCP reproduction): r = 0.89 / 0.88 with the official MISO1 / MISO2 on independent years 2009–2020,
  phase within one of the official on 94 % of days.

## OPEN ISSUE — India ARs undercounted by ~half over 1980–2022
Across 1980–2022 we find **11.4 AR days per JJAS** (min 2, max 28); Mahto et al. report ≈ 21 (1497 days / 70 seasons).
2006 (21 days) matches only by chance. Which criterion removes candidate clusters first (clusters ≥ 500 cells touching India):
* 2006: mean IVT > 500 over India 31, direction > 15° 35, ≥ 5 % north of 20°N 23, length/LW 17, **kept 21** (of 127)
* 1985: mean IVT > 500 over India 35, direction 9, north 17, length/LW 14, **kept 2** (of 77)
The two dominant filters are exactly the two places where the paper is ambiguous: (1) how daily IVT is formed
(we use daily-mean components, then magnitude), and (2) what "IVT direction more than 15°" is measured from (we use the
angle above the zonal direction, i.e. a poleward component). Also our climatology is 1980–2020, theirs 1951–2020.
**Needed: Mahto et al. (2023) Supplementary Information (Fig. S1 flow chart) or their code — do not tune by guess.**

## CAVEAT — MISO after 2020 (GPCP reproduction of the index)
Phase is reliable (within one phase of the official index on 94 % of days, 2009–2020), but the **amplitude is too low in
recent years**: JJAS mean 1.30 vs official 1.77 (2019), 1.15 vs 1.92 (2020). So for 2021+ the MISO bands (which need
±1 σ) may be under-detected. 2021: amplitude 1.0–1.6 around 1 July (phases 7–8, break side; the monsoon stalled late
June–early July 2021), band field reaches only ~1.1 σ → **no MISO band objects in 2021**. Options (to decide): ask IITM for
2021+ index values; or recalibrate the amplitude on 2009–2020.

## LPS check, several years (JJAS, genesis 60–100E 5–30N; match = within 3° for ≥ 1 day)
| year | ours (low/dep/deep) | Hunt | Hunt matched | ours matched |
|---|---|---|---|---|
| 1980 | 32 (29/3/0) | 36 | 9 | 10 |
| 1981 | 30 (23/7/0) | 32 | 7 | 14 |
| 2006 | 45 (35/8/2) | 37 | 17 | 19 |
| 2008 | 30 (26/3/1) | 34 | 12 | 13 |
| 2009 | 28 (20/8/0) | 35 | 8 | 10 |
| 2014 | 34 (31/2/1) | 33 | 10 | 14 |
| 2015 | 30 (20/8/2) | 29 | 10 | 14 |
Counts per season agree with Hunt, but track-by-track agreement is low (20–45 %). Hunt uses ERA-Interim and a different
method; **next check: against the Vishnu et al. ERA5 catalogue** (`raw_datasets/LPS_tracks_Vishnu2020/LPS_Global_ERA5.dat`, to 2019),
which uses the same reanalysis.

### Against the Vishnu et al. ERA5 catalogue (same reanalysis; their moist-LPS filter RH850 ≥ 85 % for ≥ 24 h) — `check_lps_vs_vishnu.py`
| year | ours | Vishnu ERA5 | Vishnu matched by ours | ours matched |
|---|---|---|---|---|
| 1980 | 32 | 14 | 10 | 11 |
| 1981 | 30 | 11 | 6 | 13 |
| 2006 | 45 | 19 | 17 | 19 |
| 2008 | 30 | 14 | 9 | 10 |
| 2009 | 28 | 9 | 4 | 7 |
| 2014 | 34 | 15 | 11 | 15 |
| 2015 | 30 | 13 | 11 | 16 |
Ours finds ~70 % of Vishnu's moist LPS (68/95) but about twice as many systems overall: the extras are mostly weak "lows".
Likely causes: no humidity (heat-low) filter in HB15 and noisy 0.75° vorticity (TRACK usually works on smoothed fields;
HB15 do not state a truncation). **Decision for the user**: keep strict HB15, or add the Vishnu RH ≥ 85 % filter (published)?
