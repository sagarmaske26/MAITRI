# MTC tracker — line-by-line method audit (19 Nov 2026)

Papers read (method sections line by line, results for numbers), all in `sagar/Papers/moaap_india/mtc/`:
- **K21** Kushwaha, Sukhatme & Nanjundiah 2021 MWR (arXiv 2011.13972) — whole paper + supplementary sec. 6–7.
- **K23** Kushwaha, Sukhatme & Nanjundiah 2023 QJRMS (arXiv 2203.04060) — sec. 1–3, 6 (+ Fig. 5 read off the image).
- **HC12** Hanley & Caballero 2012 QJRMS 138:612 — sec. 2.1–2.2 (the first-guess tracker K23 cite).

Status: ✅ matches · ❌ differs, fix · ⚠️ paper silent/ambiguous · ℹ️ for information / validation target

## A. Data
| # | Paper statement | Ours | Status |
|---|---|---|---|
| A1 | K21: MERRA-2 once daily 12 UTC, 25 levels 1000–100 hPa, interpolated to 1.5° ("reduced resolution … filter-out small-scale vorticity centers") | ERA5 6-hourly, 27 levels 1000–100 hPa, 1.5° | ✅ (K23 data) |
| A2 | K23: ERA5 6-hourly, 1000–100 hPa, "native horizontal resolution. However, we use interpolated data on 1.5 degrees … for synoptic charts" | 1.5° for detection | ⚠️ K23 ambiguous whether detection is at native res or 1.5°; K21 explicit 1.5° → keep |

## B. Detection (K21 sec. 3, K23 sec. 3.2)
| # | Paper | Ours | Status |
|---|---|---|---|
| B1 | Local minima of 600 hPa geopotential at each grid point | 8-neighbour minima | ✅ |
| B2 | Properties averaged over a 4°×4° box | ±2° box | ✅ |
| B3 | ξm = mean vorticity 650–500 hPa, ξl = 1000–850 hPa, Qm = middle-layer q, Pξ = level of vorticity maximum | same | ✅ |
| B4 | Topography (K21 fn 1): reject if missing vorticity at centre or missing wind "within four degrees east, west, north and south" at 600 hPa (MERRA-2 has no data below ground) | ERA5 has no missing values → reject if sp < 600 hPa anywhere in the ±4° box | ⚠️ stand-in; box vs cross not specified |
| B5 | MTC point: 650 ≥ Pξ ≥ 500, ξm>0, ξl>0, δξ > 1.5e-5, Qm > 2 g/kg, ξm > 1.5e-5 | same | ✅ |
| B6 | LTC point: 1000 ≥ Pξ ≥ 700, ξm>0, ξl>0, δξ < 0.5e-5, Qm > 2, ξm > 1.5e-5 | same | ✅ |
| B7 | K21: "thresholds should be treated as tuning parameters and might need adjustment for different data sets" | K21 values | ℹ️ |

## C. Tracking
| # | Paper | Ours | Status |
|---|---|---|---|
| C1 | K21: **manual** tracking with controlled animation of daily maps; genesis when ξm>1.5e-5 ≥2 consecutive days and δξ>1.5e-5 ≥2 days; end when ξm<1.5e-5 two successive days; life >3 days | automatic (K23) | ℹ️ K21 counts are from manual tracks |
| C2 | K23: track only centres with ξm > 1e-5 | same | ✅ |
| C3 | K23: first guess P* = P(tn) + q[P(tn) − P(tn−1)], q = 1; nearest candidate to P* within D0 (500 km, K23 Fig. S6) | same | ✅ |
| C4 | HC12 (original method): D = 500 km for tracks < 12 h old, **840 km** for older; first step: candidates within **720 km**, decision deferred to the third step | 500 km always, no look-ahead | ⚠️ K23 cite HC12 but state D0 = 500 km and do not mention the rest → follow K23 |
| C5 | K23: vorticity check ξ* = ξ(tn) + r[ξ(tn) − ξ(tn−1)], r = 0.75; "ξ*(tn+1) − ξn+1 < 5e-5" | one-sided, as written | ✅ HC12 has **no** vorticity check (it is K23's addition) → K23's text is the only source; one-sided kept |
| C6 | K23: terminate if no valid candidate for 12 consecutive hours | same | ✅ |
| C7 | K23: keep tracks > 3 days | same | ✅ |
| C8 | K21: "Due to the shift of vorticity maxima among levels, we refrained from imposing constraints on Pξ during tracking" | Pξ only in point classes | ✅ |

## D. Labels and selection
| # | Paper | Ours | Status |
|---|---|---|---|
| D1 | K21: a track is an MTC if δξ > 1.5e-5 for ≥ 2 days; MTC phase δξ>1.5e-5, LTC phase δξ<0.5e-5 | same, on 12 UTC points | ✅ |
| D2 | K23 Fig. 5/sec. 6: regional study keeps only systems that are long-lived (>3 d), **intense ξm > 2e-5**, last **≥ 24 h in D2**, with mean rain **≥ 7.6 mm/day in D1** during the lifespan | not applied | ❌ add as an optional selection (needed for the K23 comparison) |
| D3 | K23 footnote 2: rain = composite over an **8° × 8°** area around the centre (sec. 3.2: "around 8 degrees of cyclone center and over western India") | docstring said "area not stated" | ❌ docstring wrong — fix |
| D4 | Boxes (read off K23 Fig. 5): D2 = 65–74E, 15–25N; D3 = 75–90E, 13–30N; D1 figure 68–74E, 18–22N **but** text (sec. 3.1) 68–72E, 15–22N | — | ⚠️ text and figure disagree for D1 |
| D5 | "ξm > 2e-5" for D2 selection: whether lifetime maximum or mean is not stated | — | ⚠️ |

## E. Validation targets (published numbers)
| # | Target | Source |
|---|---|---|
| E1 | 261 MTCs over South Asia 0–30N, 50–140E, JJAS 2000–2015 (manual) = 16.3 / season; 2414 track points, 1109 MTC-phase, 807 LTC-phase | K21 sec. 4.1 |
| E2 | Monthly genesis share, Arabian Sea (0–30N, 50–75E): Jun 42 %, Jul 20 %, Aug 13 %, Sep 23 % | K21 sec. 4.1.2 |
| E3 | Genesis maxima: Arabian Sea 18–22N 65–72E; Bay of Bengal 16–22N 85–90E; S China Sea 12–14N 110–130E | K21 sec. 4.1.1 |
| E4 | 191 rainy, long-lived, intense systems in D2, JJAS 1998–2019 (8.7 / season): Type 1 51 % (98), Type 2a 31 %, 2b 9–10 %, 2c 8 % | K23 sec. 6 |
| E5 | 237 Bay of Bengal / east India LPS not associated with Arabian Sea MTCs, 1998–2019 | K23 sec. 6 |
| E6 | On the dates of the 35 IMD MTC events: 725 non-topographic strong moist centres in 5–25N, 50–95E → 121 MTC, 246 LTC (K21 Table 1) | K21 sec. 3.1, 7.2; dates = Choudhury et al. 2018 Table 1 |
| E7 | **IMD event list** (Choudhury et al. 2018 JAS, Table 1): 35 mid-tropospheric circulations ≥ 5 days over 17–23N 65–74E, **1988–2008** (K21 wrote 1998–2008); 20 heavy-rain cases (≥ 25 cm over 17–23N 68–74E). Typed to `raw_datasets/MTC_events_IMD_Choudhury2018/MTC_events_IMD_1988_2008.csv`; days sum to 294 = K21's 294 days. Test: does our tracker have an MTC in that box on those dates? | Choudhury 2018 sec 3a |

## Plan
1. Fix D3 docstring; add the K23 D2/D1 selection as an option (D2).
2. Downloads for overlap years (smaller CDS requests), then compare with E1–E4 (counts, months, genesis maps).
3. Choudhury et al. 2018 received 19 Nov (Papers/moaap_india/mtc/) → event-by-event hit test (E7) and K21 Table 1 test (E6); inputs 1988–1997 downloading.
