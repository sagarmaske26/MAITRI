# MOAAP thresholds vs. India literature (review, updated 18 Nov 2026)

The proposal (MAITRI: Nikumbh, Dixit, Karmakar) asks us to "modify the hard-coded thresholds" of MOAAP for India.
It names ARs and surface lows, plus moisture streams and tropical waves (Year 1). **No code has been changed yet.**
MOAAP defaults are from `MOAAP/moaap/config.py` (upstream 975963f). The PDFs are in `sagar/Papers/moaap_india/`.
Status: **read** = methods read in full; **abstract** = abstract only.

## 1. Surface lows / LPS — MOAAP cannot see monsoon lows
| | MOAAP | Hurley & Boos 2015 (read) | Vishnu et al. 2020 (read) |
|---|---|---|---|
| field | SLP anomaly from a 3-day, 3000-km running mean | 850 hPa vorticity maxima > 0.5×10⁻⁵ s⁻¹ (TRACK); SLP anomaly from a **21-day** running mean | **850 hPa streamfunction minimum** (best of 512 tested set-ups) |
| strength | **< −12 hPa** (code comment: "10 hPa", original 12) | low ≥ **2 hPa**; depression 4–10 hPa + wind 8.5–13.5 m/s; deep ≥ 10 hPa | closed contour: ψ rises by **1.25×10⁶ m² s⁻¹ within 10°**; strongest candidate within 5° |
| moisture | — | — | 850 hPa RH ≥ **85 %** (within 3°) for ≥ 1 day (removes heat lows) |
| linking / life | ≥ 12 h | ≥ 2 days | points within 3° on successive steps, gap ≤ 12 h; surface geopotential < 8000 m² s⁻² for ≥ 24 h (removes orographic lows) |
| depression class | — | SLP + wind | SLP closed contour ≥ 4 hPa + wind > 8.5 m/s for ≥ 6 h |

Thomas et al. 2021 (Clim Dyn, partly read) use 850 hPa geopotential anomalies relative to the 8 surrounding points (< −120, −250, −500 m² s⁻² for increasing strength) plus vorticity.
**Proposal method = Hurley & Boos 2015.** The Vishnu set-up was the most skilful of the 512 they tested against the IMD/Sikka archive.

## 2. Atmospheric rivers — MOAAP removes monsoon ARs
| | MOAAP | Guan & Waliser 2015 (read) | Mahto et al. 2023, India (read) |
|---|---|---|---|
| IVT | ≥ **500** kg m⁻¹ s⁻¹ fixed | ≥ **85th percentile per grid cell and month**, floor 100 | ≥ **85th percentile of daily IVT per grid cell** (15-day window climatology, 1951–2020), floor **150** |
| size / shape | length ≥ 2000 km; L/W ≥ 2 | length > 2000 km; L/W > 2; IVT direction coherent (≤ 45° deviation for > half the cells) | cluster ≥ 500 grid cells (~50,000 km²), must touch Indian land; length > 2000 km; L/W > 2; circularity ≤ 0.5 and eccentricity ≥ 0.5 (removes depressions) |
| tropics | **deletes ARs with centroid \|lat\| < 20°** (`atmospheric_rivers.py:273`) | special filter for the tropical moisture reservoir | keep only if ≥ 5 % of the area is north of 20°N, and > 50 % of tropical cells have IVT direction > 15° (poleward); mean IVT > 500 over Indian land |

Mahto et al. state that a fixed 250 threshold "generates a preliminary cluster of large area due to high monsoonal flow". The monsoon-season mean IVT over India is ~350.

## 3. MCS — MOAAP is stricter than the standard global method
| | MOAAP | Feng et al. 2021 (read) |
|---|---|---|
| cold cloud | Tb ≤ 241 K, ≥ 40,000 km² | Tb < 241 K, > 4×10⁴ km² (same) |
| cold core | Tb ≤ **215 K** | Tb < **225 K** |
| rain | ≥ **15 mm/h** over ≥ 5000 km² | precipitation feature: rain > **3 mm/h**, major axis > 100 km, plus lifetime-dependent PF thresholds |
| life | ≥ 4 h | > 4 h; 50 % overlap linking |

The India-specific MCS paper, Tupsoundare et al. 2025 (JGR, 10.1029/2024JD042344), is **not yet available**.

## 4. Others
| Feature | MOAAP | Note |
|---|---|---|
| Jets | 20 m/s in `config.py`, **37** in the `main.py` docstring | inconsistent; no India paper found (Koteswaram 1958 Tellus 10.1111/j.2153-3490.1958.tb01984.x, classic TEJ, not read) |
| Tropical cyclones | Pmin ≤ 995 hPa, T850 ≥ 285 K | IMD categories not checked yet |
| Moisture streams | q·V850 ≥ 0.11 | no India source found |
| 500 hPa lows | Δz500 ≤ −120 m | MTCs are handled by our MTC layer (Kushwaha) |
| Equatorial waves | Tb-filter amplitudes; the ER filter has no period limits | postponed (user, 17 Nov) |

## 5. MISO method in the proposal (for later)
Karmakar, Chakraborty & Nanjundiah 2017 (MWR, skimmed): multichannel singular spectrum analysis (MSSA) of TRMM 3B42 daily rain anomalies,
1998–2014, domain 10°S–35°N, 60–110°E, window 60 days. Gives low-frequency (20–60 d) and high-frequency (10–20 d) ISO modes as reconstructed components.

## 6. Implementation status (18 Nov 2026)
* LPS (HB15) implemented: `moaap_india/lps_hb.py`; 2006: 45 LPS (genesis 60–100E 5–30N, JJAS) vs 37 Hunt; 17/37 Hunt matched.
* India ARs (Mahto 2023) implemented: `moaap_india/ar_india.py`; 1980–2022 mean 11.4 AR days/JJAS vs ~21 in the paper —
  see RUN_ANY_YEAR.md "OPEN ISSUE" (ambiguous IVT averaging and direction criterion; supplementary needed).
