"""MTC plugin for MOAAP: mid-tropospheric cyclones, objective detection + tracking.

Every rule below is taken from the two Kushwaha, Sukhatme & Nanjundiah papers; section numbers refer to the arXiv
versions that were read in full (13 Nov 2026):
  [K21] Kushwaha, Sukhatme & Nanjundiah (2021), Mon. Wea. Rev., doi:10.1175/MWR-D-20-0222.1 (arXiv:2011.13972)
  [K23] Kushwaha, Sukhatme & Nanjundiah (2023), QJRMS, doi:10.1002/qj.4466 (arXiv:2203.04060), sec. 3.2 + Fig. S6

DATA ([K21] sec. 2, [K23] sec. 2): pressure levels 1000-100 hPa, interpolated to a 1.5 x 1.5 deg grid; 6-hourly
ERA5 as in [K23]. (ERA5 gives 27 levels in 1000-100 hPa; [K21] used 25 MERRA-2 levels.)

DETECTION ([K21] sec. 3; [K23] sec. 3.2)
* "checking each grid point of the 600 hPa geopotential height field to locate local minima": a grid point lower
  than all of its 8 neighbours. No merging of nearby minima is described, so none is done.
* properties "averaged over a 4 x 4 deg latitude-longitude box": all grid points within +-2 deg of the centre.
* xi_m = mean relative vorticity of the middle layer 650-500 hPa (650, 600, 550, 500); xi_l = lower layer
  1000-850 hPa; Qm = middle-layer specific humidity; P_xi = level of maximum (box-mean) vorticity, 1000-100 hPa.
* topographic centres rejected ([K21] footnote 1: missing vorticity at the centre or missing wind within 4 deg
  E/W/N/S at 600 hPa). MERRA-2 is missing below ground; ERA5 is not, so 'missing' = surface pressure < 600 hPa.
* point classes ([K21] sec. 3, constraints 1-3):
    MTC point: 650 >= P_xi >= 500, xi_m > 0, xi_l > 0, delta_xi = xi_m - xi_l > 1.5e-5, Qm > 2 g/kg, xi_m > 1.5e-5
    LTC point: 1000 >= P_xi >= 700, xi_m > 0, xi_l > 0, delta_xi < 0.5e-5,            Qm > 2 g/kg, xi_m > 1.5e-5

TRACKING ([K23] sec. 3.2, Fig. S6; first-guess method of Hanley & Caballero 2012, doi:10.1002/qj.948)
* only centres with xi_m > 1e-5 s-1 are tracked;
* first guess P* = P(t_n) + q [P(t_n) - P(t_n-1)], q = 1; the new position is the candidate nearest to P*
  "within the 500 km radius" (Fig. S6);
* vorticity check: xi* = xi(t_n) + r [xi(t_n) - xi(t_n-1)], r = 0.75, and xi* - xi_candidate < 5e-5 s-1
  (implemented exactly as written in [K23]);
* "if no valid candidates are found for consecutive 12 hours, then tracks are terminated";
* "only tracks that last for more than three days are retained".

MTC LABEL FOR A TRACK ([K21] sec. 3.2 items 4-5 and sec. 4), evaluated once daily at 12 UTC as in [K21]
(which used once-daily 12 UTC data):
* "all systems that show delta_xi > 1.5e-5 at least for two days are MTCs", with the moist/intense cut-offs of
  constraint 3 (Qm > 2 g/kg, xi_m > 1.5e-5) on those days; [K21] did not constrain P_xi during tracking;
* genesis rule: xi_m > 1.5e-5 for at least two consecutive days;
* MTC phase = days with delta_xi > 1.5e-5, LTC phase = days with delta_xi < 0.5e-5 ([K21] sec. 4).

REGIONAL SELECTION ([K23] sec. 6 + Fig. 5; applied only for the comparison with K23, see docs/mtc_method_audit.md D2-D5):
long-lived (> 3 d), intense (xi_m > 2e-5), >= 24 h inside box D2, mean rain >= 7.6 mm/day over D1 during the lifespan;
rain = composite over an 8 x 8 deg area around the centre ([K23] footnote 2). Boxes read off [K23] Fig. 5:
D2 = 65-74E, 15-25N; D3 = 75-90E, 13-30N; D1 = 68-72E, 15-22N in the text (sec. 3.1) but 68-74E, 18-22N in Fig. 5.
(19 Nov 2026: the earlier note "averaging area not stated" was wrong - footnote 2 states 8 x 8 deg.)
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import ndimage

A_EARTH = 6.371e6
G0 = 9.80665
MID = (650.0, 600.0, 550.0, 500.0)                                   # [K21] middle layer 650-500 hPa
LOW = (1000.0, 975.0, 950.0, 925.0, 900.0, 875.0, 850.0)             # [K21] lower layer 1000-850 hPa
BOX_HALF_DEG = 2.0                                                   # [K21] 4 x 4 deg box
TOPO_HALF_DEG = 4.0                                                  # [K21] footnote 1
REGION = (50.0, 140.0, 0.0, 30.0)                                    # [K21] sec. 4 South Asia domain (lon0, lon1, lat0, lat1)
XI_TRACK = 1e-5                                                      # [K23]
XI_STRONG, DXI_MTC, DXI_LTC, QM_MIN = 1.5e-5, 1.5e-5, 0.5e-5, 2.0    # [K21]
D0_KM, Q_POS, R_VORT, DXI_MAX, GAP_H, MIN_LIFE_H = 500.0, 1.0, 0.75, 5e-5, 12, 72   # [K23]


def relative_vorticity(u, v, lat, lon):
    """Relative vorticity on a regular lat/lon grid (centred differences); u, v [..., lat, lon] in m/s."""
    phi = np.deg2rad(lat)[:, None]
    dlam = np.gradient(np.deg2rad(lon))[None, :]
    dphi = np.gradient(np.deg2rad(lat))[:, None]
    dvdx = np.gradient(v, axis=-1) / dlam / (A_EARTH * np.cos(phi))
    ducos = np.gradient(u * np.cos(phi), axis=-2) / dphi / (A_EARTH * np.cos(phi))
    return dvdx - ducos


def _box(lat, lon, i, j, half):
    return (np.abs(lat - lat[i]) <= half + 1e-6)[:, None] & (np.abs(lon - lon[j]) <= half + 1e-6)[None, :]


def detect(z600, u, v, q, sp, lev, lat, lon, times):
    """Centres + properties for each time.
    z600 [t, lat, lon] geopotential (m2 s-2) or height (m); u, v, q [t, lev, lat, lon] (q in kg/kg);
    sp [t, lat, lon] surface pressure (Pa); lev 1-D (hPa) covering 1000-100 hPa."""
    lev = np.asarray(lev, float)
    zh = z600 / G0 if np.nanmean(z600) > 1e4 else z600
    imid = [int(np.where(lev == p)[0][0]) for p in MID]
    ilow = [int(np.where(lev == p)[0][0]) for p in LOW]
    inreg = ((lon[None, :] >= REGION[0]) & (lon[None, :] <= REGION[1]) &
             (lat[:, None] >= REGION[2]) & (lat[:, None] <= REGION[3]))
    fp = np.ones((3, 3), bool); fp[1, 1] = False
    rows = []
    for it, t in enumerate(times):
        z = np.asarray(zh[it], float)
        nb = ndimage.minimum_filter(z, footprint=fp, mode='constant', cval=np.inf)   # min of the 8 neighbours
        interior = np.zeros_like(z, bool); interior[1:-1, 1:-1] = True
        cand = np.argwhere((z < nb) & inreg & interior)
        if len(cand) == 0:
            continue
        xi = relative_vorticity(np.asarray(u[it], float), np.asarray(v[it], float), lat, lon)   # [lev, lat, lon]
        qq = np.asarray(q[it], float)
        spt = np.asarray(sp[it], float) / 100.0
        for i, j in cand:
            if (spt[_box(lat, lon, i, j, TOPO_HALF_DEG)] < 600.0).any():
                continue                                                  # topographic ([K21] footnote 1)
            b = _box(lat, lon, i, j, BOX_HALF_DEG)
            prof = xi[:, b].mean(1)
            xi_m, xi_l = prof[imid].mean(), prof[ilow].mean()
            qm = 1000.0 * qq[imid][:, b].mean()
            p_xi = lev[int(np.argmax(prof))]
            rows.append(dict(time=pd.Timestamp(t), lat=float(lat[i]), lon=float(lon[j]), z600=float(z[i, j]),
                             xi_m=xi_m, xi_l=xi_l, delta_xi=xi_m - xi_l, p_xi=p_xi, qm=qm))
    df = pd.DataFrame(rows)
    if len(df):
        common = (df.xi_m > 0) & (df.xi_l > 0) & (df.qm > QM_MIN) & (df.xi_m > XI_STRONG)
        df['mtc_point'] = common & (df.p_xi <= 650) & (df.p_xi >= 500) & (df.delta_xi > DXI_MTC)
        df['ltc_point'] = common & (df.p_xi <= 1000) & (df.p_xi >= 700) & (df.delta_xi < DXI_LTC)
        df['trackable'] = df.xi_m > XI_TRACK
    return df


def _km(lat1, lon1, lat2, lon2):
    p1, p2 = np.deg2rad(lat1), np.deg2rad(lat2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.deg2rad(lon2 - lon1) / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def track(cand, dt_h=6):
    """[K23] first-guess nearest-neighbour tracking of centres with xi_m > 1e-5; returns all tracks > 3 days
    with the [K21] MTC label (columns track_id, lifetime_h, n_mtc_days, max_strong_run_days, is_mtc, phase)."""
    c = cand[cand.trackable].sort_values('time').reset_index(drop=True)
    step = pd.Timedelta(hours=dt_h)
    active, done, nid = [], [], 0
    # loop over EVERY time step (also steps without any centre), so the 12 h termination rule is applied correctly
    for t in pd.date_range(c.time.min(), c.time.max(), freq=step):
        now = c[c.time == t]
        # every (track, candidate) pair that passes the [K23] tests, then nearest-first assignment
        pairs = []
        for ti, tr in enumerate(active):
            last = tr[-1]
            k = (t - last['time']) / step                   # 1 = next step, 2 = one missed step
            if len(tr) > 1:
                prev = tr[-2]
                n = (last['time'] - prev['time']) / step
                plat = last['lat'] + Q_POS * k * (last['lat'] - prev['lat']) / n
                plon = last['lon'] + Q_POS * k * (last['lon'] - prev['lon']) / n
                xi_pred = last['xi_m'] + R_VORT * (last['xi_m'] - prev['xi_m'])
            else:
                plat, plon, xi_pred = last['lat'], last['lon'], last['xi_m']
            for ci, row in now.iterrows():
                d = _km(plat, plon, row.lat, row.lon)
                if d <= D0_KM and (xi_pred - row.xi_m) < DXI_MAX:
                    pairs.append((d, ti, ci))
        used_t, used_c = set(), set()
        for d, ti, ci in sorted(pairs):
            if ti in used_t or ci in used_c:
                continue
            active[ti].append(now.loc[ci].to_dict()); used_t.add(ti); used_c.add(ci)
        for ci, row in now.iterrows():
            if ci not in used_c:
                active.append([row.to_dict()])
        # terminate when no candidate for 12 consecutive hours (i.e. at most one missed 6-h step is bridged)
        still = []
        for tr in active:
            (done if t - tr[-1]['time'] >= pd.Timedelta(hours=GAP_H) else still).append(tr)
        active = still
    done += active
    out = []
    for tr in done:
        g = pd.DataFrame(tr)
        life = (g.time.max() - g.time.min()) / pd.Timedelta(hours=1)
        if life <= MIN_LIFE_H:
            continue
        g['track_id'] = nid; nid += 1
        g['lifetime_h'] = life
        # [K21] label on once-daily 12 UTC points
        d12 = g[g.time.dt.hour == 12]
        mtc_day = (d12.delta_xi > DXI_MTC) & (d12.qm > QM_MIN) & (d12.xi_m > XI_STRONG)
        strong = (d12.xi_m > XI_STRONG).astype(int).values
        days = d12.time.dt.normalize().values
        run, best = 0, 0
        for s_, dd, prevd in zip(strong, days, np.r_[np.datetime64('NaT'), days[:-1]]):
            consecutive = (not np.isnat(prevd)) and (dd - prevd) == np.timedelta64(1, 'D')
            run = (run + 1 if consecutive else 1) if s_ else 0
            best = max(best, run)
        g['n_mtc_days'] = int(mtc_day.sum())
        g['max_strong_run_days'] = best
        g['is_mtc'] = (g['n_mtc_days'] >= 2) & (best >= 2)
        g['phase'] = np.where(g.delta_xi > DXI_MTC, 'MTC', np.where(g.delta_xi < DXI_LTC, 'LTC', '-'))
        out.append(g)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()
