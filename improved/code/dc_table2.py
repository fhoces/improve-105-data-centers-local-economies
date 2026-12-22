"""Table 2 of the paper: long-difference 2SLS at the latest endpoint (equation 5, PDF p. 15; controls,
Appendix A.4, PDF p. 32; Table 2 and notes, PDF p. 17).

  dY_c = beta dD_c + X_c' delta + a_s + e_c,  dD_c instrumented by (Z_AN, Z_LC) jointly,
where dY = Y_end - Y_1995 (Y in IHS; logs for electricity prices; for house prices dY is the proportional change
P_end / P_1995 - 1, PDF pp. 18-19) and dD = D_end - D_1995. Controls always include the standardized lower-order components
C~ and A~ (PDF p. 30); "Early" adds log 1870 population, log land area, water proximity, terrain
ruggedness, historical temperature, 1986 IHS total employment, establishments and payroll, 1989 IHS tax returns,
AGI and wages; "Early + terrain" adds mean log nonnegative elevation, within-county elevation dispersion and mean
slope. State fixed effects; state clusters.

Inputs
  --outcomes, --treatment as in dc_table1.py; --share CSV by fips with ZAN, ZLC, C_std, A_std
  --controls   CSV by fips with the early (and terrain) control columns, already built
  --control-cols comma-separated list of control columns to use (the set chosen: Early or Early + terrain)
  --spec       CSV: outcome, column, transform (ihs, log or growth), start, end
Switches: --ssc, --ref as in dc_table1.py
Output: --out CSV with columns 1 to 6 of Table 2 (implied effects are shares, or percentage points / 100 for growth;
p_table is column 4: the Anderson-Rubin p when the first-stage F is below 10, else the conventional p), the first-stage coefficients and F, N and clusters.
"""
import argparse
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import note
from dc_iv import iv_fit
from dc_table1 import transform


def long_diff(outcomes, treatment, share, controls, column, how, start, end, control_cols):
    o = outcomes[["fips", "state", "year", column]].dropna()
    y0 = o[o["year"] == start].set_index("fips")[column]
    y1 = o[o["year"] == end].set_index("fips")[["state", column]]
    df = y1.join(y0.rename("y0"), how="inner").reset_index()
    n0 = len(df)
    if how == "growth":
        df["dY"] = df[column].astype(float) / df["y0"].astype(float) - 1
    else:
        df["dY"] = transform(df[column].astype(float), how) - transform(df["y0"].astype(float), how)
    t = treatment[treatment["year"] == end][["fips", "dD", "Q", "R"]]
    df = df.merge(t, on="fips", how="inner", validate="one_to_one")
    n1 = len(df)
    df = df.merge(share[["fips", "ZAN", "ZLC", "C_std", "A_std"]], on="fips", how="inner", validate="one_to_one")
    n2 = len(df)
    if control_cols:
        df = df.merge(controls[["fips"] + control_cols], on="fips", how="inner", validate="one_to_one")
    df = df.dropna(subset=["dY", "dD", "ZAN", "ZLC", "C_std", "A_std"] + control_cols).reset_index(drop=True)
    note(f"{column}: {n0} counties with the outcome in both years; {n0 - n1} have no treatment row, {n1 - n2} no "
         f"exposure share, {n2 - len(df)} a missing control or value; {len(df)} used")
    return df


def run_row(outcomes, treatment, share, controls, column, how, start, end, control_cols, ssc="stata", ref="t"):
    df = long_diff(outcomes, treatment, share, controls, column, how, start, end, control_cols)
    W = df[["C_std", "A_std"] + control_cols].values
    r = iv_fit(df["dY"].values, df["dD"].values, df[["ZAN", "ZLC"]].values, cluster=df["state"].values,
               fe=[df["state"].values], W=W, ssc=ssc, ref=ref)
    mean_change = df["dD"].mean()
    effect = (lambda x: r["beta"] * x) if how == "growth" else (lambda x: np.exp(r["beta"] * x) - 1)
    col5 = effect(mean_change)
    inc = treatment.loc[treatment["fips"].isin(df["fips"]) & (treatment["R"] > 0) & (treatment["year"] <= end), "R"]
    base = treatment.loc[treatment["fips"].isin(df["fips"]) & (treatment["Q"] > 0) & (treatment["year"] <= end), "Q"].mean()
    col6 = effect(np.arcsinh(base + inc.median()) - np.arcsinh(base)) if len(inc) else np.nan
    return dict(end=end, estimate=r["beta"], se=r["se"], p=r["p"], p_ar=r["p_ar"],
                p_table=r["p_ar"] if r["first_stage_F"] < 10 else r["p"], implied_mean=col5,
                implied_median=col6, mean_dD=mean_change, mean_change_pct=np.exp(mean_change) - 1,
                pi_rail_access_node=float(r["first_stage"][0]), pi_terrain_route=float(r["first_stage"][1]),
                first_stage_F=r["first_stage_F"], ols=r["ols"], n=r["n"], clusters=r["clusters"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ["outcomes", "treatment", "share", "controls", "spec", "out"]:
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--control-cols", default="")
    ap.add_argument("--ssc", default="stata", choices=["stata", "G", "none"])
    ap.add_argument("--ref", default="t", choices=["t", "normal"])
    a = ap.parse_args()
    rd = lambda p: pd.read_csv(p, comment="#", dtype={"fips": str})
    outcomes, treatment, share, controls, spec = (rd(a.outcomes), rd(a.treatment), rd(a.share), rd(a.controls),
                                                  rd(a.spec))
    cc = [c for c in a.control_cols.split(",") if c]
    rows = []
    for _, sp in spec.iterrows():
        res = run_row(outcomes, treatment, share, controls, sp["column"], sp["transform"], int(sp["start"]),
                      int(sp["end"]), cc, a.ssc, a.ref)
        rows.append(dict(outcome=sp["outcome"], **res))
    pd.DataFrame(rows).to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
