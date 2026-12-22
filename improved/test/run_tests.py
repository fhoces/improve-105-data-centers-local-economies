"""Tests of the code on tiny MADE-UP files. Results are written only as "passed" or "failed" to RESULT.txt.

MADE UP, FOR EXECUTION ONLY: every file this script writes under test/fake/ is invented. No number computed from
these files may enter any log, README, table or message. The script prints only the check names and verdicts.
"""
import os
import subprocess
import sys
import traceback
import numpy as np
import pandas as pd
import geopandas as gpd
import shapely
from shapely.geometry import box, LineString, Point
from scipy.sparse import lil_matrix
from scipy.sparse.csgraph import dijkstra

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(HERE, "..", "code")
FAKE = os.path.join(HERE, "fake")
sys.path.insert(0, CODE)
import dc_iv, dc_share, dc_treatment, dc_shift, dc_table1, dc_table2  # noqa: E402

HEADER = "# MADE UP, FOR EXECUTION ONLY\n"
results = []


def check(name, fn):
    try:
        ok = bool(fn())
    except Exception:
        traceback.print_exc()
        ok = False
    results.append((name, "passed" if ok else "failed"))
    print(f"{name}: {'passed' if ok else 'failed'}")


def write_csv(df, name):
    p = os.path.join(FAKE, name)
    with open(p, "w") as f:
        f.write(HEADER)
        df.to_csv(f, index=False)
    return p


rng = np.random.default_rng(20261218)
os.makedirs(FAKE, exist_ok=True)
CRS = "EPSG:5070"

# ---------------------------------------------------------------- made-up geography
# 8 x 8 square counties of 40 km in the projected plane, 4 states of 16 counties (2 x 2 blocks of 4 x 4)
X0, Y0, W = -500000.0, 1500000.0, 40000.0
cells = []
for i in range(8):
    for j in range(8):
        hid = f"H{i}{j}"
        fips = f"{10 + (i // 4) * 2 + (j // 4):02d}{i * 8 + j:03d}"
        cells.append(dict(hist_id=hid, fips=fips, state=fips[:2],
                          geometry=box(X0 + j * W, Y0 + i * W, X0 + (j + 1) * W, Y0 + (i + 1) * W)))
counties = gpd.GeoDataFrame(cells, crs=CRS)
rails = gpd.GeoDataFrame(dict(id=[1, 2, 3, 4]), geometry=[
    LineString([(X0 - 10000, Y0 + 100000), (X0 + 340000, Y0 + 130000)]),
    LineString([(X0 + 150000, Y0 - 10000), (X0 + 170000, Y0 + 200000)]),
    LineString([(X0 + 170000, Y0 + 200000), (X0 + 260000, Y0 + 300000)]),
    LineString([(X0 + 60000, Y0 + 250000), (X0 + 120000, Y0 + 290000)])], crs=CRS)
ll = counties.to_crs(4326).total_bounds
lat = np.linspace(ll[1] - 0.3, ll[3] + 0.3, 40)
lon = np.linspace(ll[0] - 0.3, ll[2] + 0.3, 50)
LON, LAT = np.meshgrid(lon, lat)
elev = 300 + 900 * np.exp(-((LON - lon.mean()) / 0.4) ** 2) * (np.abs(LAT - lat.mean()) > 0.5) + rng.normal(0, 5, LON.shape)
np.savez(os.path.join(FAKE, "elevation.npz"), elev=elev, lat=lat, lon=lon)
terminals = pd.DataFrame([dict(pair=k, w_name=f"W{k}", w_lat=lat[2 + 5 * k], w_lon=lon[1], e_name=f"E{k}",
                               e_lat=lat[30 - 4 * k], e_lon=lon[-2]) for k in range(6)])
write_csv(terminals, "terminals.csv")
counties[["hist_id", "geometry"]].to_file(os.path.join(FAKE, "hist_counties.gpkg"), driver="GPKG")
counties[["fips", "geometry"]].to_file(os.path.join(FAKE, "modern_counties.gpkg"), driver="GPKG")
rails.to_file(os.path.join(FAKE, "rail1870.gpkg"), driver="GPKG")
cw = counties[["hist_id", "fips"]].copy()
cw["stable"] = 1
cw.loc[cw.index[-1], "stable"] = 0
write_csv(cw, "crosswalk.csv")


# ---------------------------------------------------------------- unit checks: geometry
def t_coverage_bruteforce():
    pieces = dc_share.rail_pieces(list(rails.geometry), "union")
    tree = shapely.STRtree(pieces)
    cov = dc_share.coverage(counties.iloc[[0, 9, 27, 50]], tree, 5000.0, 10.0, 50.0, "representative-point")
    u = shapely.unary_union(pieces)
    for k, (_, c) in enumerate(counties.iloc[[0, 9, 27, 50]].iterrows()):
        pts = []
        minx, miny, maxx, maxy = c.geometry.bounds
        x = np.floor(minx / 5000) * 5000 + 2500
        while x <= maxx + 5000:
            y = np.floor(miny / 5000) * 5000 + 2500
            while y <= maxy + 5000:
                if c.geometry.contains(Point(x, y)):
                    pts.append(Point(x, y))
                y += 5000
            x += 5000
        d = np.array([p.distance(u) for p in pts]) / 1000
        if len(pts) != cov.iloc[k]["grid_points"]:
            return False
        if abs(np.mean(d <= 10) - cov.iloc[k]["S_near"]) > 1e-12 or abs(np.mean(d <= 50) - cov.iloc[k]["S_broad"]) > 1e-12:
            return False
    return True


def t_log_odds_halfcell():
    v = dc_share.log_odds(np.array([10, 10]), np.array([0.0, 1.0]))
    return np.all(np.isfinite(v)) and abs(v[0] - np.log(0.5 / 10.5)) < 1e-12


def t_nodes_crossings_hand():
    lines = [LineString([(0, 0), (10000, 0)]), LineString([(10000, 0), (20000, 0)]),
             LineString([(15000, 0), (15000, 10000)])]
    poly = box(5000, -5000, 25000, 5000)
    g = gpd.GeoDataFrame(dict(hist_id=["X"]), geometry=[poly], crs=CRS)
    pieces = dc_share.rail_pieces(lines, "union")
    acc = dc_share.access_nodes(g, pieces, 100.0)
    xy, deg = dc_share.graph_nodes(pieces, 100.0)
    return (acc.loc[0, "N"] == 2 and acc.loc[0, "B"] == 2 and abs(acc.loc[0, "A"]) < 1e-12
            and sorted(deg.tolist()) == [1, 1, 1, 3])


def t_astar_vs_dijkstra():
    z = np.load(os.path.join(FAKE, "elevation.npz"))
    e, la, lo = z["elev"][:15, :18], z["lat"][:15], z["lon"][:18]
    ny, nx = e.shape
    A = lil_matrix((ny * nx, ny * nx))
    for i in range(ny):
        for j in range(nx):
            for di, dj in dc_share.NEIGH8:
                i2, j2 = i + di, j + dj
                if 0 <= i2 < ny and 0 <= j2 < nx:
                    A[i * nx + j, i2 * nx + j2] = dc_share.edge_cost(e, la, lo, i, j, i2, j2)
    D = dijkstra(A.tocsr(), indices=[0])
    ok = True
    for goal in [(14, 17), (3, 12), (10, 2)]:
        c, path = dc_share.astar(e, la, lo, (0, 0), goal)
        ok &= abs(c - D[0, goal[0] * nx + goal[1]]) < 1e-9 * max(1, c)
        ok &= path[0] == (0, 0) and path[-1] == goal
    return ok


def t_edge_cost_formula():
    e = np.array([[0.0, 100.0]])
    la, lo = np.array([40.0]), np.array([-100.0, -99.99])
    d = dc_share.haversine_km(40.0, -100.0, 40.0, -99.99)
    g = 100.0 / (d * 1000)
    return abs(dc_share.edge_cost(e, la, lo, 0, 0, 0, 1) - d * (1 + 400 * g * g)) < 1e-12


# ---------------------------------------------------------------- unit checks: treatment and shift
fac_rows = []
types = ["wholesale", "hyperscale", "powered shell", "retail", "cloud", "telco"]
statuses = ["operational", "operational", "not operational", "planned", "under construction", "land held"]
for k in range(400):
    us = k < 250
    c = counties.iloc[rng.integers(0, 64)]
    p = c.geometry.centroid
    fac_rows.append(dict(facility_id=k, country="United States" if us else ["Germany", "Japan", "Brazil"][k % 3],
                         build_year=int(rng.integers(1990, 2024)), revenue_musd=float(rng.gamma(2, 20)),
                         type=types[k % 6], status=statuses[(k // 6) % 6], crypto=int(k % 37 == 0),
                         county_fips=c["fips"] if (us and k % 2) else None, x=p.x, y=p.y))
fac = pd.DataFrame(fac_rows)
pts = gpd.GeoSeries(gpd.points_from_xy(fac["x"], fac["y"]), crs=CRS).to_crs(4326)
fac["lat"], fac["lon"] = pts.y, pts.x
fac = fac.drop(columns=["x", "y"])
fac.loc[fac.index[5], "revenue_musd"] = np.nan
write_csv(fac, "facilities.csv")


def t_treatment_bruteforce():
    f = pd.read_csv(os.path.join(FAKE, "facilities.csv"), comment="#", dtype={"county_fips": str})
    u = dc_treatment.us_facilities(f)
    u = dc_treatment.assign_counties(u, os.path.join(FAKE, "modern_counties.gpkg"))
    tr = dc_treatment.build_treatment(u, counties["fips"])
    ok = len(tr) == 64 * 29 and set(u["status"].str.lower()) <= {"operational", "not operational"}
    ok &= u["crypto"].sum() == 0
    for fips, yr in [(counties.fips[3], 2010), (counties.fips[40], 2023), (counties.fips[63], 1995)]:
        sel = u[(u["county_fips"].astype(str).str.zfill(5) == fips) & (u["build_year"] >= 1995) & (u["build_year"] <= yr)]
        q = sel["revenue_musd"].fillna(0).sum()
        row = tr[(tr.fips == fips) & (tr.year == yr)].iloc[0]
        ok &= abs(row["Q"] - q) < 1e-9 and abs(row["D"] - np.arcsinh(q)) < 1e-12
    ok &= np.allclose(tr.loc[tr.year == 1995, "dD"], 0)
    return ok


def t_shift_bruteforce():
    f = pd.read_csv(os.path.join(FAKE, "facilities.csv"), comment="#")
    sh = dc_shift.build_shift(f)
    keep = f[(f.country != "United States") & f.type.isin(["wholesale", "hyperscale", "powered shell"])
             & f.status.isin(["operational", "not operational"]) & (f.crypto == 0)
             & (f.build_year >= 1995) & (f.build_year <= 2023)]
    ok = sh["N"].iloc[-1] == len(keep) and abs(sh["G"].iloc[0]) < 1e-12
    n10 = (keep.build_year <= 2010).sum()
    ok &= abs(sh.loc[sh.year == 2010, "G"].iloc[0] - (np.arcsinh(n10) - np.arcsinh(sh["N"].iloc[0]))) < 1e-12
    return ok


# ---------------------------------------------------------------- unit checks: estimator
def fake_panel(nc=120, years=range(1995, 2024), beta=0.5, seed=1):
    r = np.random.default_rng(seed)
    st = np.repeat(np.arange(12), nc // 12)
    s = r.uniform(0, 1, nc)
    u = r.normal(0, 1, nc)
    G = np.linspace(0, 8, len(years))
    rows = []
    for c in range(nc):
        for t, yr in enumerate(years):
            v = r.normal(0, 0.3)
            D = 1.2 * s[c] * G[t] + 0.8 * u[c] * t / 10 + v
            Y = beta * D - 0.9 * u[c] * t / 10 + 0.2 * st[c] * t / 10 + r.normal(0, 0.3) + 0.5 * v
            rows.append((c, st[c], yr, s[c] * G[t], D, Y))
    return pd.DataFrame(rows, columns=["c", "state", "year", "Z", "D", "Y"])


def explicit_2sls(y, X_endog, Zx, Wx, cl):
    X = np.column_stack([X_endog, Wx])
    Zf = np.column_stack([Zx, Wx])
    PzX = Zf @ np.linalg.lstsq(Zf, X, rcond=None)[0]
    b = np.linalg.lstsq(PzX, y, rcond=None)[0]
    e = y - X @ b
    bread = np.linalg.pinv(PzX.T @ PzX)
    codes = np.unique(cl, return_inverse=True)[1]
    S = np.zeros((codes.max() + 1, X.shape[1]))
    sc = PzX * e[:, None]
    for j in range(X.shape[1]):
        S[:, j] = np.bincount(codes, weights=sc[:, j])
    V = bread @ (S.T @ S) @ bread
    return b[0], np.sqrt(V[0, 0])


def dummies(codes):
    u, inv = np.unique(codes, return_inverse=True)
    M = np.zeros((len(codes), len(u)))
    M[np.arange(len(codes)), inv] = 1
    return M


def t_absorb_vs_dummies():
    df = fake_panel(nc=48, years=range(1995, 2005), seed=2)
    sy = df.state.astype(str) + "_" + df.year.astype(str)
    r = dc_iv.iv_fit(df.Y, df.D, df.Z, cluster=df.state, fe=[df.c.values, sy.values], ssc="none", ref="normal")
    Wx = np.column_stack([dummies(df.c.values), dummies(sy.values)[:, 1:]])
    b, se = explicit_2sls(df.Y.values, df.D.values, df.Z.values[:, None], Wx, df.state.values)
    return abs(r["beta"] - b) < 1e-8 and abs(r["se"] - se) < 1e-8 * max(1, se)


def t_long_diff_vs_dummies():
    r0 = np.random.default_rng(3)
    n = 300
    st = r0.integers(0, 15, n)
    Z = r0.normal(size=(n, 2))
    W = r0.normal(size=(n, 3))
    u = r0.normal(size=n)
    d = Z @ np.array([0.6, 0.4]) + W @ np.array([0.2, -0.1, 0.3]) + u + r0.normal(size=n)
    y = 0.3 * d + W @ np.array([0.1, 0.1, -0.2]) - u + r0.normal(size=n)
    r = dc_iv.iv_fit(y, d, Z, cluster=st, fe=[st], W=W, ssc="none", ref="normal")
    b, se = explicit_2sls(y, d, Z, np.column_stack([W, dummies(st)]), st)
    return abs(r["beta"] - b) < 1e-8 and abs(r["se"] - se) < 1e-8 * max(1, se)


def t_planted_effect():
    df = fake_panel(nc=240, seed=4, beta=0.5)
    sy = df.state.astype(str) + "_" + df.year.astype(str)
    r = dc_iv.iv_fit(df.Y, df.D, df.Z, cluster=df.state, fe=[df.c.values, sy.values])
    from scipy import stats
    q = stats.t.ppf(0.975, r["clusters"] - 1)
    iv_covers = r["beta"] - q * r["se"] <= 0.5 <= r["beta"] + q * r["se"]
    ols_misses = abs(r["ols"] - 0.5) > 3 * r["ols_se"]
    return iv_covers and ols_misses and r["first_stage_F"] > 10 and r["p_ar"] < 0.05


def t_ssc_and_ref_switches():
    df = fake_panel(nc=48, years=range(1995, 2000), seed=5)
    sy = df.state.astype(str) + "_" + df.year.astype(str)
    a = dc_iv.iv_fit(df.Y, df.D, df.Z, cluster=df.state, fe=[df.c.values, sy.values], ssc="stata", ref="t")
    b = dc_iv.iv_fit(df.Y, df.D, df.Z, cluster=df.state, fe=[df.c.values, sy.values], ssc="none", ref="normal")
    G, n = a["clusters"], a["n"]
    return abs(a["se"] / b["se"] - np.sqrt(G / (G - 1) * (n - 1) / (n - 1))) < 1e-10 and a["p"] > b["p"]


# ---------------------------------------------------------------- end-to-end chain through the command lines
def run(args):
    r = subprocess.run([sys.executable, "-I"] + args, cwd=CODE, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stderr[-2000:])
    return r.returncode == 0


def t_chain_end_to_end():
    F = lambda n: os.path.join(FAKE, n)
    ok = run(["dc_share.py", "--hist-counties", F("hist_counties.gpkg"), "--rail", F("rail1870.gpkg"),
              "--elevation", F("elevation.npz"), "--terminals", F("terminals.csv"), "--crosswalk", F("crosswalk.csv"),
              "--out", F("share_hist.csv"), "--out-fips", F("share_fips.csv"), "--routes", F("routes.gpkg")])
    ok &= run(["dc_treatment.py", "--facilities", F("facilities.csv"), "--counties", F("modern_counties.gpkg"),
               "--universe", F("crosswalk.csv"), "--out", F("treatment.csv")])
    ok &= run(["dc_shift.py", "--facilities", F("facilities.csv"), "--out", F("shift.csv")])
    if not ok:
        return False
    share = pd.read_csv(F("share_fips.csv"), dtype={"fips": str})
    ok &= share["s"].between(0, 1).all() and len(share) == 63
    hist = pd.read_csv(F("share_hist.csv"))
    ok &= abs(hist["ZAN"].mean()) < 1e-9 and abs(hist["ZLC"].std(ddof=1) - 1) < 1e-9 and len(hist) == 64
    # made-up outcomes in levels, all positive
    tr = pd.read_csv(F("treatment.csv"), dtype={"fips": str})
    out = tr[["fips", "year"]].copy()
    out["state"] = out["fips"].str[:2]
    r0 = np.random.default_rng(6)
    out["emp"] = np.exp(8 + r0.normal(0, 0.1, len(out)))
    out["hpi"] = np.exp(5 + r0.normal(0, 0.1, len(out)))
    write_csv(out, "outcomes.csv")
    spec = pd.DataFrame([dict(outcome="Total employment", column="emp", transform="ihs", start=1995, end=2023),
                         dict(outcome="House-price index", column="hpi", transform="log", start=1995, end=2023)])
    write_csv(spec, "spec.csv")
    ctl = share[["fips"]].copy()
    ctl["log_pop1870"] = r0.normal(size=len(ctl))
    ctl["emp1986"] = r0.normal(size=len(ctl))
    write_csv(ctl, "controls.csv")
    ok &= run(["dc_table1.py", "--outcomes", F("outcomes.csv"), "--treatment", F("treatment.csv"), "--shift",
               F("shift.csv"), "--share", F("share_fips.csv"), "--spec", F("spec.csv"), "--out", F("table1.csv")])
    ok &= run(["dc_table2.py", "--outcomes", F("outcomes.csv"), "--treatment", F("treatment.csv"), "--share",
               F("share_fips.csv"), "--controls", F("controls.csv"), "--control-cols", "log_pop1870,emp1986",
               "--spec", F("spec.csv"), "--out", F("table2.csv")])
    if not ok:
        return False
    t1, t2 = pd.read_csv(F("table1.csv")), pd.read_csv(F("table2.csv"))
    # Table 2's column 4 follows the paper's rule on weak first stages
    ok &= np.allclose(t2["p_table"], np.where(t2["first_stage_F"] < 10, t2["p_ar"], t2["p"]))
    return (ok and len(t1) == 2 and len(t2) == 2 and t1[["estimate", "se", "implied_mean"]].notna().all().all()
            and t2[["estimate", "se", "pi_rail_access_node"]].notna().all().all()
            and (t1["n"] == 63 * 29).all())


# ---------------------------------------------------------------- added at the second check, 2026-12-21
def stderr_of(fn):
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stderr(buf):
        out = fn()
    return out, buf.getvalue()


def t_node_tolerance():
    """A line that continues after a gap below the tolerance has no node there, wherever the gap falls."""
    for x in range(10000, 10200, 7):
        gap = [LineString([(0, 0), (x, 0)]), LineString([(x + 40, 0), (20000, 0)])]
        tiny = [LineString([(0, 0), (x, 0)]), LineString([(x, 0), (x + 40, 0)]), LineString([(x + 40, 0), (20000, 0)])]
        for case in (gap, tiny):
            if sorted(dc_share.graph_nodes(case, 100.0)[1].tolist()) != [1, 1]:
                return False
    far = [LineString([(0, 0), (10000, 0)]), LineString([(10150, 0), (20000, 0)])]
    return len(dc_share.graph_nodes(far, 100.0)[0]) == 4


def small_long_diff(how):
    r0 = np.random.default_rng(7)
    n = 200
    f = [f"{k:05d}" for k in range(n)]
    st = np.arange(n) % 20
    Z = r0.normal(size=(n, 2))
    D = 2 + Z @ np.array([0.5, 0.4]) + r0.normal(0, 0.3, n)
    Q = np.sinh(np.abs(D))
    share = pd.DataFrame(dict(fips=f, ZAN=Z[:, 0], ZLC=Z[:, 1], C_std=r0.normal(size=n), A_std=r0.normal(size=n)))
    tr = pd.concat([pd.DataFrame(dict(fips=f, year=1995, Q=0.0, R=0.0, dD=0.0)),
                    pd.DataFrame(dict(fips=f, year=2023, Q=Q, R=Q, dD=np.arcsinh(Q)))])
    y0 = r0.uniform(50, 150, n)
    y1 = y0 * (1 + 0.4 * np.arcsinh(Q) + r0.normal(0, 0.05, n))
    o = pd.concat([pd.DataFrame(dict(fips=f, state=st, year=1995, p=y0)), pd.DataFrame(dict(fips=f, state=st, year=2023, p=y1))])
    df = dc_table2.long_diff(o, tr, share, None, "p", how, 1995, 2023, [])
    return df, y0, y1, dc_table2.run_row(o, tr, share, None, "p", how, 1995, 2023, [])


def t_growth_outcome():
    df, y0, y1, r = small_long_diff("growth")
    return (np.allclose(df["dY"], y1 / y0 - 1) and abs(r["implied_mean"] - r["estimate"] * df["dD"].mean()) < 1e-12
            and abs(r["estimate"] - 0.4) < 4 * r["se"])


def t_unbalanced_rows():
    """The spec's balanced column decides row by row; the printed IRS sample size needs an unbalanced panel."""
    fips = [f"{k:05d}" for k in range(40)]
    r0 = np.random.default_rng(8)
    p = pd.DataFrame([(f, k % 8, y) for k, f in enumerate(fips) for y in range(1995, 2000)], columns=["fips", "state", "year"])
    p["a"] = r0.uniform(1, 2, len(p))
    p["b"] = p["a"].where(~((p.fips == fips[0]) & (p.year == 1997)))
    tr = p[["fips", "year"]].copy()
    tr["R"] = r0.uniform(1, 9, len(tr))
    tr["Q"] = tr.groupby("fips")["R"].cumsum()
    tr["D"] = np.arcsinh(tr["Q"])
    names = {"outcomes": p, "treatment": tr, "shift": pd.DataFrame(dict(year=range(1995, 2000), G=range(5))),
             "share": pd.DataFrame(dict(fips=fips, s=r0.uniform(0, 1, 40))),
             "spec": pd.DataFrame([dict(outcome=k, column=c, transform="ihs", start=1995, end=1999, balanced=b)
                                   for k, c, b in (("1", "a", ""), ("2", "b", "yes"), ("3", "b", "no"))])}
    args = ["dc_table1.py", "--out", os.path.join(FAKE, "u_out.csv")]
    for k, d in names.items():
        args += ["--" + k, write_csv(d, f"u_{k}.csv")]
    return run(args) and pd.read_csv(os.path.join(FAKE, "u_out.csv"))["n"].tolist() == [200, 195, 199]


def t_no_silent_drops():
    f = pd.DataFrame(dict(country="US", build_year=[2000, np.nan, 2001, 2002], revenue_musd=[1.0, 1.0, 1.0, np.nan], type="wholesale",
                          status="operational", county_fips=["00001", "00001", None, "00009"]))
    tr, msg = stderr_of(lambda: dc_treatment.build_treatment(f, ["00001"]))
    ok = tr["Q"].iloc[-1] == 1 and "1 US facilities without a build year" in msg
    ok &= "1 US facilities without a reported revenue" in msg
    ok &= "1 US facilities built 1995 to 2023 have no county" in msg and "1 US facilities built 1995 to 2023 lie in" in msg
    sh, msg = stderr_of(lambda: dc_shift.build_shift(f.assign(country="France")))
    return ok and sh["N"].iloc[-1] == 3 and "1 foreign scale-oriented facilities without a build year" in msg


def t_duplicate_share_refused():
    df = pd.DataFrame(dict(fips=["00001"] * 2, state=1, year=[1995, 1996], y=1.0))
    tr = pd.DataFrame(dict(fips=["00001"] * 2, year=[1995, 1996], D=0.0, Q=0.0, R=0.0))
    try:
        dc_table1.panel(df, tr, pd.DataFrame(dict(year=[1995, 1996], G=[0, 1])),
                        pd.DataFrame(dict(fips=["00001"] * 2, s=[0.1, 0.2])), "y", 1995, 1996)
    except pd.errors.MergeError:
        return True
    return False


check("1 coverage S_c(h) equals a brute-force count of lattice points within h km", t_coverage_bruteforce)
check("2 log odds stay finite at shares 0 and 1 (half-cell adjustment)", t_log_odds_halfcell)
check("3 endpoints, junctions and boundary crossings on a hand-drawn case", t_nodes_crossings_hand)
check("4 A-star cost equals Dijkstra on the same grid", t_astar_vs_dijkstra)
check("5 edge cost equals d (1 + 400 g^2)", t_edge_cost_formula)
check("6 treatment Q, D and dD equal a brute-force sum; status and crypto rules applied", t_treatment_bruteforce)
check("7 shift N and G equal a brute-force count; G = 0 in 1995", t_shift_bruteforce)
check("8 absorbed-effects 2SLS equals explicit dummy-variable 2SLS (coefficient and clustered s.e.)", t_absorb_vs_dummies)
check("9 long-difference 2SLS with controls and state effects equals explicit 2SLS", t_long_diff_vs_dummies)
check("10 planted effect inside the IV 95 percent interval and outside OLS under a planted confounder", t_planted_effect)
check("11 small-sample and reference switches act as documented", t_ssc_and_ref_switches)
check("12 the whole chain runs end to end through the command lines (share, treatment, shift, Tables 1 and 2)",
      t_chain_end_to_end)
check("13 rail ends closer than the tolerance are one node, wherever they fall", t_node_tolerance)
check("14 house-price growth in Table 2 is the proportional change, with a linear implied effect", t_growth_outcome)
check("15 the balance rule can differ by row of Table 1", t_unbalanced_rows)
check("16 facilities left out for missing or unmatched fields are counted on stderr", t_no_silent_drops)
check("17 a county listed twice in the share file is refused", t_duplicate_share_refused)

if "--keep" not in sys.argv:
    import shutil
    shutil.rmtree(FAKE)  # made-up inputs and outputs are not kept; run with --keep to inspect them

with open(os.path.join(HERE, "RESULT.txt"), "w") as f:
    f.write("Tests of the code on made-up files (MADE UP, FOR EXECUTION ONLY). Verdicts only; no numbers.\n")
    for n, v in results:
        f.write(f"{n}: {v}\n")
    f.write(f"{sum(v == 'passed' for _, v in results)} of {len(results)} passed\n")
