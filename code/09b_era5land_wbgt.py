"""
09b_era5land_wbgt.py
Purpose: Compute daily maximum WBGT from ERA5-Land for the gridded-product
         comparison.

Method (chosen to match the Perry Weather sensor method and the NWS NDFD WBGT
method described in RCC WP-25-001, Table 5 "NWS"):
  * Natural wet bulb: WP-25-001 Equation 8 (the equation used by Perry Weather
    devices), with psychrometric wet bulb from WP-25-001 Appendix B
    (NWS NDFD iterative method) and actual surface pressure.
  * Globe temperature: Dimiceli (WP-25-001 Equation 3) with the published B
    term, h = 0.228 by day and 0 at night (zenith > 87 degrees), minimum wind
    1 m/s, ERA5-Land forecast albedo as surface albedo. Direct-beam fraction
    from the clearness index (Liljegren et al. 2008), capped at 0.75
    (WP-25-001 Appendix A).
  * Wind: ERA5-Land 10 m wind adjusted to 2 m with a 1/7 power law, the same
    neutral-stability law used for the Perry Weather devices.
  * Solar: ERA5-Land ssrd is ACCUMULATED from 00 UTC. Hourly energy = value at
    01 UTC, otherwise value minus the previous hour's value; divided by 3600 s
    to give W/m2. Solar geometry is evaluated at the middle of each hour.
    Checks: the running total never decreases within a day (confirms the
    00 UTC reset), no hour above 1,200 W/m2, and no solar when the sun is
    below the horizon.
  * WBGT = 0.7 Tnwb + 0.2 Tg + 0.1 Ta. Daily maximum of the 24 hourly values
    on each UTC calendar day (the sensor data are also on UTC days).

Inputs:  ERA5-Land monthly files era5land_conus_2025_MM.nc (March-October;
         March is used only for the last hour, for the solar difference)
         outputs/era5land_cells_county.csv and outputs/era5land_cells_sensor.csv
         (from 09a_era5land_cells.R)
Output:  outputs/era5land_daily/era5land_daily_max_wbgt_2025_MM[_H].csv.gz, one file per month
         or half-month (cell_lat, cell_lon, date, wbgt_max_F, hour_of_max_utc,
         land_cell_lat, land_cell_lon, wbgt_mean_F = mean of the 24 hourly values,
         used for the Shkembi et al. comparison in script 10); log appended to outputs/era5land_wbgt_log.txt

Usage:   for m in 4 5 6 7 8 9 10; do
           python3 scripts/09b_era5land_wbgt.py --era5-dir "/Volumes/Backup Plus/WBGT_Research/data/raw/conus" --month $m
         done
Author:  David Martin, Perry Weather.
"""

import argparse, csv, gzip, math, os, sys, time
from datetime import datetime, timedelta, timezone
import numpy as np
import netCDF4 as nc

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MONTHS = [4, 5, 6, 7, 8, 9, 10]
SIGMA = 5.67e-8
EPS_G_SIGMA = 5.3865e-8          # 0.95 x sigma, as in the NWS NDFD code
H_DAY, H_NIGHT = 0.228, 0.0      # Dimiceli convective coefficient (WP-25-001)
MIN_WIND_GLOBE = 1.0             # m/s (WP-25-001)
WIND_EXP = 1.0 / 7.0             # power law exponent, 10 m -> 2 m
FDB_CAP = 0.75
S_MAX_CHECK = 1200.0             # W/m2, hard ceiling for a physically valid hour
SOLAR_CONST = 1361.0

def log(msg, fh):
    line = f"{datetime.now().strftime('%H:%M:%S')}  {msg}"
    print(line, flush=True); fh.write(line + "\n"); fh.flush()

# ---------- solar geometry (NOAA/Spencer) ----------
def solar_cosz(lat_deg, lon_deg, t_utc):
    doy = t_utc.timetuple().tm_yday
    hr = t_utc.hour + t_utc.minute / 60.0
    g = 2 * math.pi / 365.0 * (doy - 1 + (hr - 12) / 24.0)
    eot = 229.18 * (0.000075 + 0.001868*math.cos(g) - 0.032077*math.sin(g)
                    - 0.014615*math.cos(2*g) - 0.040849*math.sin(2*g))   # minutes
    dec = (0.006918 - 0.399912*math.cos(g) + 0.070257*math.sin(g) - 0.006758*math.cos(2*g)
           + 0.000907*math.sin(2*g) - 0.002697*math.cos(3*g) + 0.00148*math.sin(3*g))
    ecc = 1.000110 + 0.034221*math.cos(g) + 0.001280*math.sin(g) + 0.000719*math.cos(2*g) + 0.000077*math.sin(2*g)
    tst = hr * 60.0 + eot + 4.0 * lon_deg          # true solar time, minutes
    ha = np.deg2rad(tst / 4.0 - 180.0)
    lat = np.deg2rad(lat_deg)
    cosz = np.sin(lat)*math.sin(dec) + np.cos(lat)*math.cos(dec)*np.cos(ha)
    return cosz, ecc

# ---------- WBGT components ----------
def psych_wetbulb_c(ta, td, p_hpa):
    """WP-25-001 Appendix B / NWS NDFD iterative psychrometric wet bulb (deg C)."""
    fp = 0.0006355 * p_hpa
    es = 6.11 * 10 ** (ta * 7.5 / (ta + 237.3))
    ed = 6.11 * 10 ** (td * 7.5 / (td + 237.3))
    s1, s2 = es - ed, ta - td
    with np.errstate(divide="ignore", invalid="ignore"):
        twc = np.where(s2 == 0, ta, (ta * fp + td * s1 / s2) / (fp + s1 / s2))
    c1, c2 = 0.0091, 6106.40
    for _ in range(5):
        twk = twc + 273.15
        ew = 6.11 * 10 ** (twc * 7.5 / (twc + 237.3))
        de = fp * (ta - twc) - (ew - ed)
        der = ew * (c1 - c2 / twk ** 2) - fp
        twc = (twk - de / der) - 273.15
    return twc

def fdb_clearness(S, cosz, ecc):
    """Direct-beam fraction from clearness index (Liljegren et al. 2008), capped at 0.75."""
    toa = SOLAR_CONST * ecc * np.maximum(cosz, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        s_star = np.where(toa > 1.0, np.minimum(S / toa, 0.85), 0.0)
        f = np.where(s_star > 0.01, np.exp(3.0 - 1.34 * s_star - 1.65 / s_star), 0.0)
    return np.clip(f, 0.0, FDB_CAP)

def wbgt_f(ta, td, p_hpa, u2, S, cosz, ecc, alb):
    td = np.minimum(td, ta)
    twc = psych_wetbulb_c(ta, td, p_hpa)
    tnwb = twc + 0.001651 * S - 0.09555 * u2 + 0.13235 * (ta - twc) + 0.20249   # Equation 8
    tnwb = np.maximum(tnwb, twc)
    day = cosz > math.cos(math.radians(87.0))
    h = np.where(day, H_DAY, H_NIGHT)
    fdb = np.where(day, fdb_clearness(S, cosz, ecc), 0.0)
    fdif = 1.0 - fdb
    a = np.exp(17.67 * (td - ta) / (td + 243.5))
    b = np.exp(17.502 * ta / (240.97 + ta))
    ea = a * (1.0007 + 0.00000346 * p_hpa) * (6.112 * b)
    ea2 = 0.575 * ea ** (1.0 / 7.0)
    cz = np.maximum(cosz, math.cos(math.radians(87.0)))
    b1 = fdb / (4 * cz * SIGMA) + ((1 + alb) / SIGMA) * fdif        # WP-25-001 Eq. 3 B term
    b2 = ea2 * ta ** 4
    B = S * b1 + b2
    u_mh = np.maximum(u2, MIN_WIND_GLOBE) * 3600.0
    C = u_mh ** 0.58 * h / EPS_G_SIGMA
    tg = np.where(day, (B + C * ta + 7680000.0) / (C + 256000.0), np.abs(b2) ** 0.25)
    return (0.7 * tnwb + 0.2 * tg + 0.1 * ta) * 1.8 + 32.0

# ---------- main ----------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--era5-dir", required=True)
    ap.add_argument("--month", type=int, required=True, choices=MONTHS)
    ap.add_argument("--half", type=int, default=0, choices=[0, 1, 2],
                    help="0 = whole month; 1 or 2 = first or second half (keeps each run short)")
    args = ap.parse_args()
    out_dir = os.path.join(ROOT, "outputs")
    fh = open(os.path.join(out_dir, "era5land_wbgt_log.txt"), "a")

    cells = set()
    for name in ("era5land_cells_county.csv", "era5land_cells_sensor.csv"):
        with open(os.path.join(out_dir, name)) as f:
            for r in csv.DictReader(f):
                cells.add((round(float(r["lat"]), 1), round(float(r["lon"]), 1)))
    cells = sorted(cells)
    log(f"{len(cells)} distinct grid cells requested", fh)

    f0 = nc.Dataset(os.path.join(args.era5_dir, "era5land_conus_2025_07.nc"))
    lats = np.round(f0.variables["latitude"][:].astype(float), 1)
    lons = np.round(f0.variables["longitude"][:].astype(float), 1)
    land = ~np.ma.getmaskarray(f0.variables["t2m"][12]) & np.isfinite(np.ma.filled(f0.variables["t2m"][12].astype(float), np.nan))
    f0.close()
    lat_ix = {v: i for i, v in enumerate(lats)}; lon_ix = {v: j for j, v in enumerate(lons)}

    # map each requested cell to a land cell (nearest land cell if the requested one is water)
    req_i, req_j, use_i, use_j, n_moved = [], [], [], [], 0
    for la, lo in cells:
        i, j = lat_ix[la], lon_ix[lo]
        ii, jj = i, j
        if not land[i, j]:
            found = None
            for rad in range(1, 6):
                cand = [(i+di, j+dj) for di in range(-rad, rad+1) for dj in range(-rad, rad+1)
                        if 0 <= i+di < len(lats) and 0 <= j+dj < len(lons) and land[i+di, j+dj]]
                if cand:
                    found = min(cand, key=lambda c: (c[0]-i)**2 + (c[1]-j)**2); break
            if found is None:
                raise SystemExit(f"No land cell within 5 cells of {la},{lo}")
            ii, jj = found; n_moved += 1
        req_i.append(i); req_j.append(j); use_i.append(ii); use_j.append(jj)
    use_i, use_j = np.array(use_i), np.array(use_j)
    log(f"{n_moved} requested cells were water and were moved to the nearest land cell", fh)
    cell_lat, cell_lon = lats[use_i], lons[use_j]

    def read_pts(ds, var, t0, t1):
        a = ds.variables[var][t0:t1, :, :]
        return np.ma.filled(a.astype(np.float64), np.nan)[:, use_i, use_j]

    m = args.month
    ds = nc.Dataset(os.path.join(args.era5_dir, f"era5land_conus_2025_{m:02d}.nc"))
    times = [datetime.fromtimestamp(int(s), tz=timezone.utc) for s in ds.variables["valid_time"][:]]
    n = len(times); assert n % 24 == 0 and times[0].hour == 0
    ndays = n // 24
    if args.half == 0: d_lo, d_hi = 0, ndays
    elif args.half == 1: d_lo, d_hi = 0, ndays // 2
    else: d_lo, d_hi = ndays // 2, ndays

    # accumulated solar at the hour before the first hour processed (for the 00 UTC difference)
    if d_lo == 0:
        dp = nc.Dataset(os.path.join(args.era5_dir, f"era5land_conus_2025_{m-1:02d}.nc"))
        prev_acc = read_pts(dp, "ssrd", -1, None)[0]; dp.close()
    else:
        prev_acc = read_pts(ds, "ssrd", d_lo*24 - 1, d_lo*24)[0]

    suffix = f"{m:02d}" + ("" if args.half == 0 else f"_{args.half}")
    out_path = os.path.join(out_dir, "era5land_daily", f"era5land_daily_max_wbgt_2025_{suffix}.csv.gz")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    out = gzip.open(out_path, "wt", newline="")
    w = csv.writer(out); w.writerow(["cell_lat", "cell_lon", "date", "wbgt_max_F", "hour_of_max_utc",
                                     "land_cell_lat", "land_cell_lon", "wbgt_mean_F"])

    t_start = time.time()
    t0, t1 = d_lo*24, d_hi*24
    V = {v: read_pts(ds, v, t0, t1) for v in ("t2m", "d2m", "sp", "u10", "v10", "ssrd", "fal")}
    ds.close()
    log(f"Month {m:02d} part {args.half}: read {d_hi-d_lo} days in {time.time()-t_start:.0f} s", fh)

    min_incr, max_S, max_night_S = 0.0, 0.0, 0.0
    for d in range(d_hi - d_lo):
        sl = slice(d*24, d*24 + 24)
        ta = V["t2m"][sl] - 273.15; td = V["d2m"][sl] - 273.15; p = V["sp"][sl] / 100.0
        u10 = np.hypot(V["u10"][sl], V["v10"][sl]); acc = V["ssrd"][sl]
        alb = np.clip(V["fal"][sl], 0.05, 0.95)
        day_times = times[t0 + d*24 : t0 + d*24 + 24]
        prev = np.vstack([prev_acc[None, :], acc[:-1]])
        hours = np.array([t.hour for t in day_times])[:, None]
        hourly_J = np.where(hours == 1, acc, acc - prev)
        min_incr = min(min_incr, float(np.nanmin(np.where(hours == 1, 0.0, hourly_J))) / 1e6)
        S = np.clip(hourly_J, 0.0, None) / 3600.0
        prev_acc = acc[-1]
        u2 = u10 * (2.0 / 10.0) ** WIND_EXP
        wb = np.full_like(ta, np.nan)
        for k in range(24):
            cosz, ecc = solar_cosz(cell_lat, cell_lon, day_times[k] - timedelta(minutes=30))
            max_S = max(max_S, float(np.nanmax(S[k])))
            night = cosz <= 0.0
            if night.any():
                max_night_S = max(max_night_S, float(np.nanmax(np.where(night, S[k], 0.0))))
            wb[k] = wbgt_f(ta[k], td[k], p[k], u2[k], S[k], cosz, ecc, alb[k])
        if max_S > S_MAX_CHECK:
            raise SystemExit(f"Solar check failed: {max_S:.0f} W/m2 on {day_times[0].date()}")
        if min_incr < -0.05:
            raise SystemExit(f"Solar accumulation check failed on {day_times[0].date()} ({min_incr:.3f} MJ/m2)")
        kmax = np.nanargmax(wb, axis=0); wmax = np.nanmax(wb, axis=0); wmean = np.nanmean(wb, axis=0)
        date = day_times[0].date().isoformat()
        for c in range(len(cells)):
            w.writerow([cells[c][0], cells[c][1], date, round(float(wmax[c]), 2), int(kmax[c]),
                        cell_lat[c], cell_lon[c], round(float(wmean[c]), 2)])
    out.close()
    log(f"Month {m:02d} part {args.half}: {d_hi-d_lo} days in {time.time()-t_start:.0f} s. "
        f"Largest decrease in running solar total within a day = {min_incr:.3f} MJ/m2 (should be about 0); "
        f"max hourly solar = {max_S:.0f} W/m2; max solar with sun below horizon at mid-hour = {max_night_S:.1f} W/m2", fh)
    log(f"Saved {out_path}", fh)

if __name__ == "__main__":
    main()
