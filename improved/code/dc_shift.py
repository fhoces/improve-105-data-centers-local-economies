"""Leave-U.S.-out scale-growth shift G_t, equation 16 of the paper (PDF p. 31).

N_t = number of foreign scale-oriented facilities (wholesale, powered shell, hyperscale) built from 1995 to t,
counting facilities currently operational or not operational; planned, under-construction, land-held and
cryptocurrency facilities out. G_t = asinh(N_t) - asinh(N_1995).

Input  --facilities CSV with country, build_year, type, status (and optionally crypto)
Output CSV: year, openings, N, G
"""
import argparse
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import SCALE_TYPES, KEEP_STATUS, US_NAMES, FIRST_YEAR, LAST_YEAR, norm, is_crypto, note, note_unknown_labels


def foreign_scale(fac):
    f = fac[~fac["country"].map(norm).isin(US_NAMES)]
    f = f[f["type"].map(norm).isin(SCALE_TYPES)]
    f = f[f["status"].map(norm).isin(KEEP_STATUS)]
    f = f[~f.apply(lambda r: is_crypto(r), axis=1)]
    return f


def build_shift(fac, first=FIRST_YEAR, last=LAST_YEAR):
    f = foreign_scale(fac)
    if f["build_year"].isna().any():
        note(f"{int(f['build_year'].isna().sum())} foreign scale-oriented facilities without a build year are not counted")
    f = f[(f["build_year"] >= first) & (f["build_year"] <= last)]
    years = np.arange(first, last + 1)
    op = f.groupby("build_year").size().reindex(years, fill_value=0)
    out = pd.DataFrame({"year": years, "openings": op.values})
    out["N"] = out["openings"].cumsum()
    out["G"] = np.arcsinh(out["N"]) - np.arcsinh(out.loc[0, "N"])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--facilities", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    fac = pd.read_csv(a.facilities, comment="#")
    note_unknown_labels(fac)
    build_shift(fac).to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
