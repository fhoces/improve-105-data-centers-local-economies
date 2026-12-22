"""County-year treatment D_ct = asinh(Q_ct), equation 6 of the paper (PDF p. 29).

Q_ct = sum over US facilities i in county c built in 1995 <= b_i <= t of r_i, the annualized revenue currently
reported for facility i (millions of dollars, Table 1 notes, PDF p. 14). Each facility's revenue enters from its
reported build year on (footnote 2, PDF p. 6).

Inputs
  --facilities CSV: facility_id, country, build_year, revenue_musd, type, status, and either county_fips or lat, lon
  --counties   modern county polygons (any file geopandas reads) with a column `fips`; needed only for facilities
               without county_fips (point in polygon, WGS84 coordinates)
  --universe   CSV with column fips: the counties to keep (zeros filled for counties with no facility)
Switches
  --us-status  same-as-foreign (default: operational or not operational; planned, under construction, land-held and
               cryptocurrency out) or all (every US record). The paper states the status rule for the foreign shift
               only (PDF p. 31).
  --us-types   all (default: every US facility type) or scale (wholesale, powered shell, hyperscale).
A facility without a reported revenue adds nothing to Q (counting it as zero and dropping it are the same thing); the
script prints how many there are.
Output CSV: fips, year, Q, D, R (revenue of facilities built that year), dD (D_ct - D_c,1995)
"""
import argparse
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import SCALE_TYPES, KEEP_STATUS, US_NAMES, FIRST_YEAR, LAST_YEAR, norm, is_crypto, note, note_unknown_labels


def assign_counties(fac, counties_path):
    import geopandas as gpd
    need = fac["county_fips"].isna() if "county_fips" in fac else pd.Series(True, index=fac.index)
    if not need.any():
        return fac
    cty = gpd.read_file(counties_path)[["fips", "geometry"]].to_crs(4326)
    pts = gpd.GeoDataFrame(fac.loc[need].copy(), geometry=gpd.points_from_xy(fac.loc[need, "lon"], fac.loc[need, "lat"]),
                           crs=4326)
    j = gpd.sjoin(pts, cty, how="left", predicate="within")
    j = j[~j.index.duplicated()]
    fac.loc[need, "county_fips"] = j["fips"].values
    return fac


def us_facilities(fac, us_status="same-as-foreign", us_types="all"):
    fac = fac.copy()
    fac = fac[fac["country"].map(norm).isin(US_NAMES)]
    if us_status == "same-as-foreign":
        fac = fac[fac["status"].map(norm).isin(KEEP_STATUS)]
        fac = fac[~fac.apply(lambda r: is_crypto(r), axis=1)]
    if us_types == "scale":
        fac = fac[fac["type"].map(norm).isin(SCALE_TYPES)]
    return fac


def build_treatment(fac, universe, first=FIRST_YEAR, last=LAST_YEAR):
    """Return the county-year panel of R, Q, D and dD for the counties in `universe` (list of fips)."""
    fac = fac.copy()
    no_rev = fac["revenue_musd"].isna()
    if no_rev.any():
        note(f"{int(no_rev.sum())} US facilities without a reported revenue add nothing to Q")
    fac["revenue_musd"] = fac["revenue_musd"].fillna(0.0)
    no_year = fac["build_year"].isna()
    if no_year.any():
        note(f"{int(no_year.sum())} US facilities without a build year are left out of Q")
    fac = fac[(fac["build_year"] >= first) & (fac["build_year"] <= last)]
    fac["fips"] = fac["county_fips"].astype(str).str.zfill(5)
    no_cty = fac["county_fips"].isna()
    out_uni = ~no_cty & ~fac["fips"].isin({str(f).zfill(5) for f in universe})
    if no_cty.any():
        note(f"{int(no_cty.sum())} US facilities built {first} to {last} have no county and are left out of Q")
    if out_uni.any():
        note(f"{int(out_uni.sum())} US facilities built {first} to {last} lie in counties outside the universe")
    R = fac.groupby(["fips", "build_year"])["revenue_musd"].sum()
    years = np.arange(first, last + 1)
    idx = pd.MultiIndex.from_product([sorted({str(f).zfill(5) for f in universe}), years], names=["fips", "year"])
    R = R.rename_axis(["fips", "year"]).reindex(idx, fill_value=0.0)
    out = R.rename("R").reset_index()
    out["Q"] = out.groupby("fips")["R"].cumsum()
    out["D"] = np.arcsinh(out["Q"])
    base = out.loc[out["year"] == first].set_index("fips")["D"]
    out["dD"] = out["D"] - out["fips"].map(base)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--facilities", required=True)
    ap.add_argument("--counties")
    ap.add_argument("--universe", required=True)
    ap.add_argument("--us-status", default="same-as-foreign", choices=["same-as-foreign", "all"])
    ap.add_argument("--us-types", default="all", choices=["all", "scale"])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    fac = pd.read_csv(a.facilities, comment="#", dtype={"county_fips": str})
    note_unknown_labels(fac)
    fac = us_facilities(fac, a.us_status, a.us_types)
    if "county_fips" not in fac and not a.counties:
        ap.error("facilities have no county_fips: give --counties")
    if a.counties:
        fac = assign_counties(fac, a.counties)
    uni = pd.read_csv(a.universe, comment="#", dtype={"fips": str})["fips"]
    build_treatment(fac, uni).to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
