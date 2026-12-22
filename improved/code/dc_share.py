"""Historical-corridor exposure share s_c, equations 7 to 15 of the paper (PDF pp. 29-30).

Blocks
  1. Near-line coverage (eq. 7): a fixed grid (5 km) inside each historical county; S_c(h) = share of grid points
     within h km of the 1870 rail network; L_c(h) = log((G S + 0.5) / (G (1 - S) + 0.5)); C_c = L_c(10) - L_c(50).
  2. Access-node geometry (eq. 8): N_c = endpoints and junctions of the rail graph inside the county (nodes of degree
     other than two); B_c = distinct places where a rail line crosses the county boundary;
     A_c = log(1 + N_c) - log(1 + B_c).
  3. Standardized interaction (eqs. 9 to 11): C~, A~ standardized in the instrument-construction sample;
     Z_AN = standardized (C~ A~).
  4. Terrain routes (eqs. 12 and 13): least-cost route for each of six terminal pairs on the elevation grid, edge cost
     d_e (1 + 400 g_e^2), found by A-star; d_LC = shortest straight-line distance from the county centroid to any
     route; Z_LC = standardized (-log(1 + d_LC)).
  5. Index and share (eqs. 14 and 15): H = (Z_AN + Z_LC) / sqrt(2); s = (H - min H) / (max H - min H).

Inputs
  --hist-counties  polygons with a column hist_id (any file geopandas reads)
  --rail           1870 rail lines (any file geopandas reads)
  --elevation      .npz with arrays elev (ny x nx, metres), lat (ny), lon (nx), a regular latitude-longitude grid
                   (for example a cut of NOAA ETOPO 2022 bedrock, converted from its netCDF or GeoTIFF)
  --terminals      CSV: pair, w_name, w_lat, w_lon, e_name, e_lat, e_lon (six rows)
  --sample         optional CSV with column hist_id: the instrument-construction sample (default: every county)
  --crosswalk      optional CSV: hist_id, fips, stable (1 or 0): historical to modern counties; output by fips too
Switches: see --help. Every default is recorded in out/choices.tsv.
Outputs: --out CSV by hist_id; --out-fips CSV by modern fips (stable rows only) when --crosswalk is given;
         --routes GeoPackage of the six predicted routes (optional).
"""
import argparse
import heapq
import math
import os
import sys
import numpy as np
import pandas as pd
import geopandas as gpd
import shapely
from shapely.geometry import LineString, Point, MultiPoint
from shapely.strtree import STRtree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import note

EARTH_KM = 6371.0088


# ---------------------------------------------------------------- block 1: near-line coverage
def lattice_points(poly, step_m):
    """Points of the fixed lattice (multiples of step_m in the projected plane, offset half a step) inside poly."""
    minx, miny, maxx, maxy = poly.bounds
    xs = np.arange(math.floor(minx / step_m) * step_m + step_m / 2, maxx + step_m, step_m)
    ys = np.arange(math.floor(miny / step_m) * step_m + step_m / 2, maxy + step_m, step_m)
    X, Y = np.meshgrid(xs, ys)
    X, Y = X.ravel(), Y.ravel()
    inside = shapely.contains_xy(poly, X, Y)
    return X[inside], Y[inside]


def log_odds(G, S):
    return np.log((G * S + 0.5) / (G * (1 - S) + 0.5))


def coverage(counties, rail_tree, step_m, near_km, broad_km, empty_rule):
    rows = []
    for hid, poly in zip(counties["hist_id"], counties.geometry):
        X, Y = lattice_points(poly, step_m)
        if len(X) == 0:
            if empty_rule == "drop":
                rows.append((hid, 0, np.nan, np.nan))
                continue
            rp = poly.representative_point()
            X, Y = np.array([rp.x]), np.array([rp.y])
        pts = shapely.points(X, Y)
        _, dist = rail_tree.query_nearest(pts, return_distance=True, all_matches=False)
        dist_km = np.asarray(dist) / 1000.0
        rows.append((hid, len(X), np.mean(dist_km <= near_km), np.mean(dist_km <= broad_km)))
    df = pd.DataFrame(rows, columns=["hist_id", "grid_points", "S_near", "S_broad"])
    df["C"] = log_odds(df["grid_points"], df["S_near"]) - log_odds(df["grid_points"], df["S_broad"])
    return df


# ---------------------------------------------------------------- block 2: access nodes and crossings
def rail_pieces(rail_geoms, noding):
    """LineStrings of the rail graph: noded at every intersection ("union") or the features as given ("endpoints")."""
    if noding == "union":
        u = shapely.unary_union(rail_geoms)
        parts = shapely.get_parts(u)
    else:
        parts = shapely.get_parts(np.asarray(rail_geoms))
    out = []
    for g in parts:
        if g.geom_type == "LineString" and not g.is_empty:
            out.append(g)
        elif g.geom_type == "MultiLineString":
            out.extend(list(g.geoms))
    return out


def graph_nodes(pieces, snap_m):
    """Nodes of degree other than two (endpoints, degree 1; junctions, degree 3 or more).

    Line ends within snap_m of each other (chained) are one node, placed at their mean. A piece no longer than snap_m
    with both ends in one node lies inside the node and adds no degree; a longer closed loop adds two.
    """
    if not len(pieces):
        return np.empty((0, 2)), np.empty(0, int)
    ends = np.array([c for ln in pieces for c in (ln.coords[0][:2], ln.coords[-1][:2])], float)
    pairs = cKDTree(ends).query_pairs(snap_m, output_type="ndarray")
    n = len(ends)
    k, lab = connected_components(coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)),
                                  directed=False)
    inside = (lab[0::2] == lab[1::2]) & (np.array([ln.length for ln in pieces]) <= snap_m)
    deg = np.bincount(lab, weights=np.repeat(~inside, 2).astype(float), minlength=k).astype(int)
    size = np.bincount(lab, minlength=k)
    xy = np.column_stack([np.bincount(lab, weights=ends[:, a], minlength=k) / size for a in (0, 1)])
    keep = (deg != 2) & (deg != 0)
    return xy[keep], deg[keep]


def distinct_points(geom, snap_m):
    """Distinct crossing places in an intersection result: points, and one point per shared line segment."""
    pts = []
    for g in shapely.get_parts(geom):
        if g.is_empty:
            continue
        if g.geom_type == "Point":
            pts.append((g.x, g.y))
        elif g.geom_type in ("LineString", "LinearRing"):
            p = g.interpolate(0.5, normalized=True)
            pts.append((p.x, p.y))
        else:
            for h in shapely.get_parts(g):
                p = h if h.geom_type == "Point" else h.interpolate(0.5, normalized=True)
                pts.append((p.x, p.y))
    keys = {(round(x / snap_m), round(y / snap_m)) for x, y in pts}
    # merge keys that are neighbours on the snap lattice (one crossing split across two cells)
    keys = sorted(keys)
    merged = []
    for k in keys:
        if not any(abs(k[0] - m[0]) <= 1 and abs(k[1] - m[1]) <= 1 for m in merged):
            merged.append(k)
    return len(merged)


def access_nodes(counties, pieces, snap_m):
    node_xy, _ = graph_nodes(pieces, snap_m)
    tree = STRtree(pieces)
    rows = []
    for hid, poly in zip(counties["hist_id"], counties.geometry):
        N = int(shapely.contains_xy(poly, node_xy[:, 0], node_xy[:, 1]).sum()) if len(node_xy) else 0
        bnd = poly.boundary
        idx = tree.query(bnd, predicate="intersects")
        B = 0
        if len(idx):
            inter = shapely.intersection(shapely.unary_union([pieces[i] for i in idx]), bnd)
            B = distinct_points(inter, snap_m)
        rows.append((hid, N, B))
    df = pd.DataFrame(rows, columns=["hist_id", "N", "B"])
    df["A"] = np.log1p(df["N"]) - np.log1p(df["B"])
    return df


# ---------------------------------------------------------------- block 4: terrain routes
def haversine_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dphi = p2 - p1
    dl = np.radians(lon2 - lon1)
    a = np.sin(dphi / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * EARTH_KM * np.arcsin(np.sqrt(np.minimum(1.0, a)))


NEIGH8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
NEIGH4 = [(-1, 0), (0, -1), (0, 1), (1, 0)]


def edge_cost(elev, lat, lon, i, j, i2, j2, grade_weight=400.0):
    """K_e = d_e (1 + 400 g_e^2), d_e in km (horizontal great-circle distance), g_e = |dz| / d_e (metres per metre)."""
    d = haversine_km(lat[i], lon[j], lat[i2], lon[j2])
    g = abs(elev[i2, j2] - elev[i, j]) / (d * 1000.0)
    return d * (1.0 + grade_weight * g * g)


def astar(elev, lat, lon, start, goal, neighbours=8, blocked=None, grade_weight=400.0):
    """Least-cost path on the grid from cell start (i, j) to cell goal; heuristic = great-circle distance to goal,
    admissible because every edge costs at least its length. Returns (cost, list of cells)."""
    ny, nx = elev.shape
    nb = NEIGH8 if neighbours == 8 else NEIGH4
    gi, gj = goal
    best = {start: 0.0}
    came = {}
    h0 = haversine_km(lat[start[0]], lon[start[1]], lat[gi], lon[gj])
    heap = [(h0, 0.0, start)]
    done = set()
    while heap:
        f, g, cur = heapq.heappop(heap)
        if cur in done:
            continue
        if cur == goal:
            path = [cur]
            while cur in came:
                cur = came[cur]
                path.append(cur)
            return g, path[::-1]
        done.add(cur)
        i, j = cur
        for di, dj in nb:
            i2, j2 = i + di, j + dj
            if not (0 <= i2 < ny and 0 <= j2 < nx) or (i2, j2) in done:
                continue
            if blocked is not None and blocked[i2, j2] and (i2, j2) != goal:
                continue
            ng = g + edge_cost(elev, lat, lon, i, j, i2, j2, grade_weight)
            if ng < best.get((i2, j2), math.inf):
                best[(i2, j2)] = ng
                came[(i2, j2)] = cur
                h = haversine_km(lat[i2], lon[j2], lat[gi], lon[gj])
                heapq.heappush(heap, (ng + h, ng, (i2, j2)))
    raise RuntimeError("astar: goal not reachable")


def nearest_cell(lat, lon, la, lo):
    return int(np.argmin(np.abs(lat - la))), int(np.argmin(np.abs(lon - lo)))


def terrain_routes(elev_npz, terminals, coarsen=1, neighbours=8, sea_mask=False):
    z = np.load(elev_npz)
    elev, lat, lon = z["elev"].astype(float), z["lat"].astype(float), z["lon"].astype(float)
    if coarsen > 1:
        ny, nx = (elev.shape[0] // coarsen) * coarsen, (elev.shape[1] // coarsen) * coarsen
        elev = elev[:ny, :nx].reshape(ny // coarsen, coarsen, nx // coarsen, coarsen).mean(axis=(1, 3))
        lat = lat[:ny].reshape(-1, coarsen).mean(axis=1)
        lon = lon[:nx].reshape(-1, coarsen).mean(axis=1)
    blocked = elev < 0 if sea_mask else None
    routes = []
    for _, t in terminals.iterrows():
        s = nearest_cell(lat, lon, t["w_lat"], t["w_lon"])
        g = nearest_cell(lat, lon, t["e_lat"], t["e_lon"])
        cost, path = astar(elev, lat, lon, s, g, neighbours, blocked)
        line = LineString([(lon[j], lat[i]) for i, j in path])
        routes.append(dict(pair=t["pair"], cost=cost, cells=len(path), geometry=line))
    return gpd.GeoDataFrame(routes, crs=4326)


# ---------------------------------------------------------------- blocks 3 and 5
def standardize(x, mask, ddof):
    return (x - x[mask].mean()) / x[mask].std(ddof=ddof)


def build_share(counties, rail, routes, crs, grid_km=5.0, near_km=10.0, broad_km=50.0, snap_m=100.0,
                noding="union", empty_rule="representative-point", centroid="centroid", sample=None,
                minmax="construction", ddof=1):
    counties = counties.to_crs(crs).reset_index(drop=True)
    rail = rail.to_crs(crs)
    pieces = rail_pieces(list(rail.geometry), noding)
    tree = STRtree(pieces)
    cov = coverage(counties, tree, grid_km * 1000.0, near_km, broad_km, empty_rule)
    acc = access_nodes(counties, pieces, snap_m)
    df = cov.merge(acc, on="hist_id")
    r = routes.to_crs(crs)
    pts = counties.geometry.centroid if centroid == "centroid" else counties.geometry.representative_point()
    dmin = np.min(np.vstack([pts.distance(g).values for g in r.geometry]), axis=0) / 1000.0
    df["dLC_km"] = dmin
    mask = np.ones(len(df), bool) if sample is None else df["hist_id"].isin(set(sample)).values
    mask &= df["C"].notna().values
    df["construction_sample"] = mask.astype(int)
    df["C_std"] = standardize(df["C"], mask, ddof)
    df["A_std"] = standardize(df["A"], mask, ddof)
    df["ZAN_raw"] = df["C_std"] * df["A_std"]
    df["ZAN"] = standardize(df["ZAN_raw"], mask, ddof)
    df["ZLC"] = standardize(-np.log1p(df["dLC_km"]), mask, ddof)
    df["H"] = (df["ZAN"] + df["ZLC"]) / math.sqrt(2.0)
    span = mask if minmax == "construction" else df["H"].notna().values
    lo, hi = df.loc[span, "H"].min(), df.loc[span, "H"].max()
    df["s"] = (df["H"] - lo) / (hi - lo)
    return df


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hist-counties", required=True)
    ap.add_argument("--rail", required=True)
    ap.add_argument("--elevation", required=True)
    ap.add_argument("--terminals", required=True)
    ap.add_argument("--sample")
    ap.add_argument("--crosswalk")
    ap.add_argument("--crs", default="EPSG:5070", help="equal-area projection (default CONUS Albers, EPSG:5070)")
    ap.add_argument("--grid-km", type=float, default=5.0)
    ap.add_argument("--near-km", type=float, default=10.0)
    ap.add_argument("--broad-km", type=float, default=50.0)
    ap.add_argument("--snap-m", type=float, default=100.0, help="tolerance for rail nodes and crossings")
    ap.add_argument("--noding", default="union", choices=["union", "endpoints"])
    ap.add_argument("--empty-county", default="representative-point", choices=["representative-point", "drop"])
    ap.add_argument("--centroid", default="centroid", choices=["centroid", "representative-point"])
    ap.add_argument("--minmax", default="construction", choices=["construction", "all"])
    ap.add_argument("--ddof", type=int, default=1)
    ap.add_argument("--terrain-coarsen", type=int, default=1)
    ap.add_argument("--neighbours", type=int, default=8, choices=[4, 8])
    ap.add_argument("--sea-mask", action="store_true", help="cells below sea level impassable (terminals excepted)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-fips")
    ap.add_argument("--routes")
    a = ap.parse_args()
    if bool(a.crosswalk) != bool(a.out_fips):
        ap.error("--crosswalk and --out-fips go together")
    counties = gpd.read_file(a.hist_counties)
    rail = gpd.read_file(a.rail)
    terminals = pd.read_csv(a.terminals, comment="#")
    routes = terrain_routes(a.elevation, terminals, a.terrain_coarsen, a.neighbours, a.sea_mask)
    if a.routes:
        routes.to_file(a.routes, driver="GPKG")
    sample = pd.read_csv(a.sample, comment="#")["hist_id"].tolist() if a.sample else None
    df = build_share(counties, rail, routes, a.crs, a.grid_km, a.near_km, a.broad_km, a.snap_m, a.noding,
                     a.empty_county, a.centroid, sample, a.minmax, a.ddof)
    df.to_csv(a.out, index=False)
    if a.crosswalk and a.out_fips:
        cw = pd.read_csv(a.crosswalk, comment="#", dtype={"fips": str})
        cw = cw[cw["stable"] == 1]
        out = cw.merge(df, on="hist_id", how="inner")
        if len(out) < len(cw):
            note(f"{len(cw) - len(out)} stable crosswalk rows have no historical polygon")
        out["fips"] = out["fips"].str.zfill(5)
        out.to_csv(a.out_fips, index=False)


if __name__ == "__main__":
    main()
