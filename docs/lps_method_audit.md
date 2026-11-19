# LPS tracker — line-by-line method audit (18 Nov 2026)

Papers read in full (method sections line by line), all in `sagar/Papers/moaap_india/lps/`:
- **HB15** Hurley & Boos 2015 QJRMS 141:1049 (the proposal's method) — whole paper incl. appendix.
- **H94** Hodges 1994 MWR 122:2573 (TRACK: segmentation, feature points, cost function) — scanned, read as page images.
- **H95** Hodges 1995 MWR 123:3458 (TRACK on the sphere, off-grid maxima) — scanned, read as page images.
- **H98** Hodges 1998 MWR 126:785 (distance-transform feature points; for cloud imagery — not used for vorticity).
- **H99** Hodges 1999 MWR 127:1362 (adaptive constraints; worked example = Indian monsoon depressions, ERA T106).
- **TH01** Thorncroft & Hodges 2001 J Clim 14:1166 (TRACK at T42 on ECMWF reanalysis).
- **V20** Vishnu et al. 2020 JGR 125 e2020JD032977, sec. 2 (our stand-ins for linking/closed contour/orography).

Status: ✅ ours matches · ❌ ours differs, fix · ⚠️ paper silent/ambiguous, decision needed · ℹ️ for information

## A. What HB15 itself states
| # | HB15 statement (section) | Ours | Status |
|---|---|---|---|
| A1 | ERA-Interim 6-hourly, 0.7° (2.1) | ERA5 6-hourly 0.75° | ✅ stated deviation |
| A2 | Track 850 hPa relative vorticity with TRACK (2.2.1) | own tracker on 850 hPa vorticity | ⚠️ TRACK not available, see B |
| A3 | Vorticity maxima above 0.5e-5 s-1 (2.2.1) | same threshold | ✅ (but see B1: which resolution?) |
| A4 | Keep tracks with ≥1 point in monsoon domain: Equator to 5° poleward of JJA 850 hPa T max, masked where 850 hPa below ground (2.2.2, Fig 1) | same | ✅ |
| A5 | Only LPS ≥ 2 days (2.2.2) | same | ✅ |
| A6 | Category from SLP anomaly + surface wind, Table 1 | same idea | see A9 |
| A7 | SLP anomaly vs 21-day smoothed series (2.2.2) | 21-day centred running mean | ✅ (smoother type not stated) |
| A8 | SLP minimum within 500 km of the vorticity extremum AND "defined by closed contours surrounding the vortex centre … with values given in Table 1" | closed contour around SLP minimum, depth = Table value from the minimum (V20 style); vortex centre not checked | ❌ check vortex centre inside contour; ⚠️ "contour value" reading ambiguous |
| A9 | Table 1: low ≥2 hPa; depression 4–10 hPa AND 8.5–13.5 m/s; deep ≥10 hPa AND ≥13.5 m/s | lower bounds only (2006: 145/171 "depression" points have wind >13.5) | ❌ apply upper bounds |
| A10 | Wind max within 500 km of vortex centre | same | ✅ |
| A11 | Category = strongest met simultaneously, only within the domain | same | ✅ |
| A12 | No moisture criterion "by intent" (2.2.2) | none | ✅ |
| A13 | Counts by genesis time + location, per region of Fig 1 (vertical lines) (2.2.2, 3.3) | box 60–100E 5–30N | ⚠️ need Fig 1 longitudes (figures not in our PDF) |
| A14 | Lifetime ~7.5 d average for Indian LPS in ERA-I vs 5 d Sikka; ~16 LPS/summer over India (12 L, 4 D, <1 DD), JJAS 1979–2003 (3.1) | ours: median life 4–6 d, 28–45 / summer (larger box) | ℹ️ target numbers |
| A15 | Genesis/track density = counts within 500 km of each point (2.2.2) | not built | ℹ️ for figures |
| A16 | "A fair number of LPS … generated in the region of the Pakistan–Afghanistan heat low" (4) | many of our extras are there | ℹ️ these are part of HB15's population |
| A17 | Rain attribution: daily rain within 500 / 1000 km of the 00 UTC position (3.5) | not built | ℹ️ useful later for whiplash link |
| A18 | Composites: t-test 5 % (Fig 9) | — | ℹ️ |
| A19 | Their track data set is public (Boos website) (1) | not downloaded — registration form (name/email) at worldmonsoons.org | ⚠️ **user to fill form**; best validation |
| A20 | HB15 vs TH01: "may be a function of the higher resolution of ERA-Interim, compared with the T42 resolution of the earlier reanalysis product used by TH01" (3.2) | — | ⚠️ suggests HB15 did NOT truncate to T42 — see B1 |
| A21 | Kevin Hodges "provided the TRACK code and … assistance in configuring that code" (Ack.) | — | ℹ️ exact TRACK settings never published |

## B. TRACK details (not stated in HB15; from H94/H95/H99/TH01)
| # | Statement (source) | Ours | Status |
|---|---|---|---|
| B1 | Field resolution: TH01 used T42; H99: "reducing the resolution … from T106 to T42 … allows the tracking to make fewer mistakes"; V20 p2: TRACK "requires degrading … to T42". BUT HB15 3.2 (A20) implies HB15 ran at full ERA-I resolution. | raw 0.75° | ⚠️ **conflict** — HB15 most likely full resolution; decide by comparing with HB15's own tracks (A19) |
| B2 | Threshold depends on resolution: H99 at T106 used 3.0e-5 "somewhat higher than usually used at lower resolutions … systems appear more intense"; TH01 at T42 used 0.5e-5; H94/H95 1.0e-5 at T42 | 0.5e-5 at 0.75° | ⚠️ HB15 states 0.5e-5 → keep |
| B3 | Segmentation: threshold → connected-component labelling into objects; objects below a user-defined size removed (H94 sec 3) | local maxima over threshold, no object step, no size filter | ⚠️ size not given by HB15 → note |
| B4 | Feature points = local maxima per object; clusters of equal maxima merged (H94 sec 4) | 8-neighbour local maxima | ✅ |
| B5 | Off-grid feature points: B-spline surface + constrained conjugate-gradient local maximisation (H95 sec 3) — avoids "staircase" tracks | grid-point positions (our tracks look jagged) | ❌ add sub-grid refinement (e.g. quadratic/spline fit around the maximum) |
| B6 | Linking = minimise cost from local smoothness ψ = w1(1−T̂·T̂) + w2(1−2√(d1d2)/(d1+d2)) over 3 frames, with phantom points for gaps, forward/backward exchange iterations (H94 sec 5, H95 eq 3) | greedy nearest neighbour within 3°, gap ≤12 h (V20) | ⚠️ full optimiser large; add ψ limit + displacement limit as constraints |
| B7 | Parameters vary by paper: H94 w1 .6 w2 .4 dmax 6° φmax .25; H95 dmax 6.5°/6 h, w1 .2 w2 .8, ψmax .15; H99 (India example) zonal dmax 3.5° (20S–20N), 4.0° (20–30N), 5° poleward; w1 .2 w2 .8; adaptive Cmax 1.0/1.0/0.2/0.08 at mean displacement 0/1/2/5° | 3° everywhere, no ψ | ❌ use H99 (only set published for Indian monsoon systems) |
| B8 | Post-filters: H99 drop life <2 d and travel <5°, peak ≥3e-5; TH01 drop life <2 d and travel <10° | life ≥2 d only | ✅ HB15 states only 2 d and notes many tracks "short in distance travelled" (3.2) → no distance filter |
| B9 | Orography: high-res vorticity "clutter … particularly around the orography" (H99); "strong activity over the Himalayas … spurious … intersection of the 850-mb surface with the orography" (H94 sec 6) | V20 orography filter added | ⚠️ HB15 silent; keep V20 filter (published) and report; re-check |
| B10 | Tracking run on overlapping 15-day sections spliced together (H94) | whole season at once | ℹ️ efficiency only |
| B11 | Cyclonic = positive vorticity in NH (H94/H95) | NH only, positive | ✅ |

## C. Vishnu 2020 (where we borrow)
| # | Statement | Ours | Status |
|---|---|---|---|
| C1 | Link within 3° on successive times; end if nothing within 3° for 12 h | same | ✅ (to be replaced by B7 limits) |
| C2 | Keep only strongest candidate within 5° | same | ✅ stand-in for H94 object step |
| C3 | Closed contour by depth-first search: every path to the prescribed distance must rise by the magnitude | same algorithm | ✅ |
| C4 | Orography: max surface geopotential within 2° < 8000 m²/s² for ≥24 cumulative h | same | ✅ |
| C5 | Track matching: within 3° for ≥1 day | ours requires ≥4 shared 6-h points within 3° | ✅ |
| C6 | "tracking performed using vorticity … producing a disjointed track in both reanalyses" (2.4) | — | ℹ️ known weakness of raw vorticity tracking |

## Decisions for the user
1. **B1 / A20 — T42 or full resolution?** HB15's own words point to full resolution; general TRACK practice points to T42. Proposal: run both, compare each with HB15's published tracks (needs A19 download, overlap 1979–2012 via ERA5 years, e.g. 2003–2012) and keep the one that reproduces HB15.
2. **A19** — fill the worldmonsoons.org form (name, email) to get HB15 tracks; or email Boos/Hodges for the exact TRACK configuration.
3. **A8** — keep our closed-contour reading (depth from minimum) unless HB15 tracks show otherwise.
Fixes needing no decision: A8 (vortex inside contour), A9 (upper bounds), B5 (off-grid maxima), B7 (H99 displacement + smoothness limits).
