"""Table 1 of the paper: pooled annual historical-corridor shift-share 2SLS (equations 2 to 4, PDF pp. 11 and 13;
Table 1 and notes, PDF p. 14).

  D_ct = pi Z_ct + a_c + l_s(c)t + v_ct,   Y_ct = beta D^_ct + a_c + l_s(c)t + e_ct,   Z_ct = s_c G_t
Outcomes in IHS (logs for house and electricity prices); county and state-by-year fixed effects; state clusters.
Column 6: exp(beta * mean change of D over the outcome's estimation counties) - 1 (the unweighted mean sample change;
the paper's 9.8 percent for 0.430 is (1.243)^0.430 - 1, so the "24.3 percent" mean change is exp(mean dD) - 1).
Column 7: the median positive county-by-entry-year revenue increment evaluated at the mean positive-revenue base:
exp(beta * (asinh(base + inc) - asinh(base))) - 1 (about 1.1^beta - 1 for 10 at 100, Table 1 notes).

Inputs
  --outcomes   CSV: fips, state, year, and one column per outcome in levels
  --treatment  CSV from dc_treatment.py (fips, year, R, Q, D, dD)
  --shift      CSV from dc_shift.py (year, G)
  --share      CSV by fips with column s (from dc_share.py --out-fips)
  --spec       CSV: outcome, column, transform (ihs or log), start, end and, optional, balanced (yes or no); one row
               per Table 1 row. The printed sample sizes of the IRS, house-price and electricity rows are not whole
               multiples of their years, so those rows need balanced = no (PDF p. 14).
Switches: --balanced yes|no (for rows whose spec leaves balanced empty), --ssc stata|G|none, --ref t|normal
Output: --out CSV with columns 1 to 7 of Table 1 and the first-stage F, N, counties and clusters.
"""
import argparse
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import note
from dc_iv import iv_fit


def transform(x, how):
    if how not in ("ihs", "log"):
        raise ValueError(f"transform must be ihs or log, not {how}")
    return np.arcsinh(x) if how == "ihs" else np.log(x)


def panel(outcomes, treatment, shift, share, column, start, end, balanced=True):
    df = outcomes[["fips", "state", "year", column]].copy()
    df = df[(df["year"] >= start) & (df["year"] <= end)].dropna(subset=[column])
    counties = lambda x: x["fips"].nunique()
    n0 = counties(df)
    df = df.merge(treatment[["fips", "year", "D", "Q", "R"]], on=["fips", "year"], how="inner", validate="one_to_one")
    n1 = counties(df)
    df = df.merge(shift[["year", "G"]], on="year", how="inner", validate="many_to_one")
    df = df.merge(share[["fips", "s"]], on="fips", how="inner", validate="many_to_one").dropna(subset=["s"])
    n2 = counties(df)
    if balanced:
        nyear = end - start + 1
        full = df.groupby("fips")["year"].nunique()
        df = df[df["fips"].isin(full[full == nyear].index)]
    note(f"{column}: {n0} counties with the outcome; {n0 - n1} have no treatment row, {n1 - n2} no exposure share, "
         f"{n2 - counties(df)} dropped by the balance rule; {counties(df)} used")
    df["Z"] = df["s"] * df["G"]
    return df.sort_values(["fips", "year"]).reset_index(drop=True)


def implied_effects(beta, df, start, end):
    d0 = df[df["year"] == start].set_index("fips")["D"]
    d1 = df[df["year"] == end].set_index("fips")["D"]
    mean_change = (d1 - d0.reindex(d1.index)).mean()
    col6 = np.exp(beta * mean_change) - 1
    inc = df.loc[df["R"] > 0, "R"]
    base = df.loc[df["Q"] > 0, "Q"].mean()
    if len(inc) and np.isfinite(base):
        m = inc.median()
        col7 = np.exp(beta * (np.arcsinh(base + m) - np.arcsinh(base))) - 1
    else:
        m, col7 = np.nan, np.nan
    return mean_change, col6, m, base, col7


def run_row(outcomes, treatment, shift, share, column, how, start, end, balanced=True, ssc="stata", ref="t"):
    df = panel(outcomes, treatment, shift, share, column, start, end, balanced)
    y = transform(df[column].values.astype(float), how)
    state_year = df["state"].astype(str) + "_" + df["year"].astype(str)
    r = iv_fit(y, df["D"].values, df["Z"].values, cluster=df["state"].values,
               fe=[df["fips"].values, state_year.values], ssc=ssc, ref=ref)
    mean_change, col6, inc, base, col7 = implied_effects(r["beta"], df, start, end)
    return dict(end=end, estimate=r["beta"], se=r["se"], p=r["p"], p_ar=r["p_ar"], implied_mean=col6,
                implied_median=col7, mean_dD=mean_change, mean_change_pct=np.exp(mean_change) - 1,
                median_increment=inc, mean_positive_base=base, first_stage_F=r["first_stage_F"],
                first_stage_pi=float(r["first_stage"][0]), ols=r["ols"], n=r["n"], counties=df["fips"].nunique(),
                clusters=r["clusters"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ["outcomes", "treatment", "shift", "share", "spec", "out"]:
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--balanced", default="yes", choices=["yes", "no"])
    ap.add_argument("--ssc", default="stata", choices=["stata", "G", "none"])
    ap.add_argument("--ref", default="t", choices=["t", "normal"])
    a = ap.parse_args()
    rd = lambda p: pd.read_csv(p, comment="#", dtype={"fips": str})
    outcomes, treatment, shift, share, spec = rd(a.outcomes), rd(a.treatment), rd(a.shift), rd(a.share), rd(a.spec)
    rows = []
    for _, sp in spec.iterrows():
        bal = str(sp.get("balanced", "")).strip().lower()
        bal = bal if bal in ("yes", "no") else a.balanced
        res = run_row(outcomes, treatment, shift, share, sp["column"], sp["transform"], int(sp["start"]),
                      int(sp["end"]), bal == "yes", a.ssc, a.ref)
        rows.append(dict(outcome=sp["outcome"], **res))
    pd.DataFrame(rows).to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
