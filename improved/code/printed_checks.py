"""Arithmetic checks on numbers printed in the paper (no data; no made-up numbers). Writes out/checks.txt.

Page numbers are those of the PDF of the September 2026 revision with its Online Appendix.
"""
import math
import os
import sys
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "out", "checks.txt")

# Table 1 (PDF p. 14): outcome, coefficient, s.e., printed p, column 6 (%), column 7 (%)
T1 = [("Total employment", 0.430, 0.180, 0.022, 9.8, 4.2),
      ("Construction employment", 1.389, 0.535, 0.013, 35.2, 14.2),
      ("Establishments", 0.258, 0.102, 0.015, 5.8, 2.5),
      ("Annual payroll", 0.576, 0.215, 0.011, 13.3, 5.6),
      ("Tax returns", 0.193, 0.084, 0.028, 4.3, 1.9),
      ("Adjusted gross income", 0.210, 0.105, 0.052, 4.7, 2.0),
      ("Wages and salaries", 0.211, 0.093, 0.028, 4.7, 2.0),
      ("House-price index", 0.037, 0.053, 0.492, 0.9, 0.4),
      ("Electricity-price elasticity", 0.042, 0.071, 0.556, 0.9, 0.4),
      ("Water withdrawals", 0.247, 0.111, 0.033, 4.0, 2.4)]
# Table 2 (PDF p. 17): outcome, coefficient, s.e., printed p, column 5, column 6 (% or pp)
T2 = [("Total employment", 0.274, 0.122, 0.031, 6.0, 2.6),
      ("Construction employment", 0.600, 0.314, 0.064, 13.7, 5.9),
      ("Establishments", 0.226, 0.097, 0.025, 5.0, 2.2),
      ("Annual payroll", 0.360, 0.145, 0.018, 8.0, 3.5),
      ("Tax returns", 0.108, 0.083, 0.200, 2.3, 1.0),
      ("Adjusted gross income", 0.231, 0.113, 0.047, 5.0, 2.2),
      ("Wages and salaries", 0.190, 0.098, 0.061, 4.1, 1.8),
      ("House-price-index growth (pp)", 0.442, 0.179, None, 13.3, 4.2),
      ("Electricity-price elasticity", 0.048, 0.063, None, 1.0, 0.5),
      ("Public-supply withdrawals", 0.311, 0.163, 0.065, 6.7, 3.0)]

lines = []
ok_all = []


def col_range(b, m_lo, m_hi, digits=1):
    """Range of (1 + m)^beta - 1 (percent) over beta +- 0.0005 (printed to three decimals) and m in [m_lo, m_hi]."""
    vals = [((1 + m) ** bb - 1) * 100 for bb in (b - 0.0005, b + 0.0005) for m in (m_lo, m_hi)]
    return min(vals), max(vals)


def within(printed, lo, hi):
    return lo - 0.05 <= printed <= hi + 0.05


def say(s=""):
    lines.append(s)


def verdict(cond):
    ok_all.append(cond)
    return "agrees" if cond else "differs"


say("Arithmetic checks on printed numbers of NBER WP 35194 (September 2026 revision). No data were used.")
say("Each line: what is checked; the printed number; the computed number; the verdict.")
say("")
say("1. The shift G_t = asinh(N_t) - asinh(N_1995), equation 16 (PDF p. 31); N_1995 = 0 because the")
say("   first qualifying foreign cohorts are built in 1997 (PDF p. 32).")
g23 = math.asinh(1457)
say(f"   G_2023 with N = 1,457 (PDF p. 31): printed 7.977 (PDF p. 32); computed {g23:.3f}; "
    f"{verdict(round(g23, 3) == 7.977)}")
n13 = math.sinh(6.153)
say(f"   N_2013 implied by the printed G_2013 = 6.153 (PDF p. 32): {n13:.2f}; whole count 235 gives "
    f"asinh(235) = {math.asinh(235):.3f}; {verdict(round(math.asinh(235), 3) == 6.153)} (a whole count exists)")
say("")
say("2. Table 1, column 6 = (1 + m)^beta - 1 with the mean sample change m = 24.3 percent (PDF p. 13), and")
say("   column 7 = 1.1^beta - 1 (Table 1 notes: about 10 million dollars at a 100 million base, PDF p. 14).")
say("   Rows not on the CBP sample have their own mean change: the m that the printed column 6 implies is shown.")
for name, b, se, p, c6, c7 in T1:
    v6 = (1.243 ** b - 1) * 100
    r6 = col_range(b, 0.2425, 0.2435)
    v7 = (1.1 ** b - 1) * 100
    v7x = (math.exp(b * (math.asinh(110) - math.asinh(100))) - 1) * 100
    lo, hi = (c6 - 0.05) / 100, (c6 + 0.05) / 100
    m_lo, m_hi = (1 + lo) ** (1 / b) - 1, (1 + hi) ** (1 / b) - 1
    say(f"   {name}: beta {b:.3f}; col 6 printed {c6:.1f}, at m = 24.3% computed {v6:.1f} "
        f"({verdict(within(c6, *r6)) if name in ('Total employment', 'Construction employment', 'Establishments', 'Annual payroll') else 'other sample'}, range at the rounding bounds {r6[0]:.2f} to {r6[1]:.2f}); "
        f"implied m from {100*m_lo:.1f} to {100*m_hi:.1f} percent; col 7 printed {c7:.1f}, 1.1^beta computed {v7:.1f} "
        f"(asinh 100 to 110: {v7x:.1f}), {verdict(round(v7, 1) == c7)}")
say("")
say("3. Table 2, column 5 with m = 23.8 percent (PDF p. 17) and column 6 = 1.1^beta - 1. The house-price row is a")
say("   proportional change in percentage points (PDF pp. 18-19): its columns are beta times the change in D.")
for name, b, se, p, c5, c6 in T2:
    v5 = (1.238 ** b - 1) * 100
    r5 = col_range(b, 0.2375, 0.2385)
    pp = "(pp)" in name
    v6 = b * math.log(1.1) * 100 if pp else (1.1 ** b - 1) * 100
    if pp:
        say(f"   {name}: beta {b:.3f}; col 6 printed {c6:.1f}, 100 x beta x ln(1.1) computed {v6:.1f} "
            f"({verdict(round(v6, 1) == c6)}; the exponential form would give {(1.1 ** b - 1) * 100:.1f}); col 5 printed "
            f"{c5:.1f} implies a mean change in D of {c5 / 100 / b:.3f} on this row's own sample (not checked)")
        continue
    same = name in ("Total employment", "Construction employment", "Establishments", "Annual payroll")
    say(f"   {name}: beta {b:.3f}; col 5 printed {c5:.1f}, at m = 23.8% computed {v5:.1f} "
        f"({verdict(within(c5, *r5)) if same else 'other sample or units'}, range at the rounding bounds {r5[0]:.2f} to {r5[1]:.2f}); "
        f"col 6 printed {c6:.1f}, computed {v6:.1f} ({verdict(round(v6, 1) == c6)})")
say("")
say("4. Sample sizes (Table 1 notes, PDF p. 14; 1,577 counties, PDF p. 13).")
for label, years, printed in [("CBP, 1995 to 2023", 29, 45733), ("IRS, 1995 to 2022", 28, 44154),
                              ("Water, 2000 to 2020", 21, 33117)]:
    note = "" if 1577 * years == printed else " (not a whole multiple of 28, so this panel is not balanced)"
    say(f"   {label}: printed {printed:,}; 1,577 x {years} = {1577*years:,}; {verdict(1577*years == printed)}{note}")
say("   House prices 41,248 / 29 = 1,422.3 and electricity 45,079 / 29 = 1,554.4: not whole numbers of counties, so")
say("   those panels are unbalanced or use other counties (information only).")
say("")
say("5. The printed p-value of the main output: Total employment, 0.430 / 0.180.")
t = 0.430 / 0.180
say(f"   t = {t:.3f}; normal p = {2*stats.norm.sf(t):.3f}; printed p 0.022 (PDF p. 14).")
for k in (35, 38, 41):
    say(f"   t distribution, {k} degrees of freedom: p = {2*stats.t.sf(t, k):.4f}")


def df_range(b, se, p):
    """Degrees of freedom whose t p-value rounds to p, with b, se and p each anywhere inside their printed rounding."""
    t_lo, t_hi = (abs(b) - 0.0005) / (se + 0.0005), (abs(b) + 0.0005) / (se - 0.0005)
    d = [k for k in range(5, 2000) if 2 * stats.t.sf(t_hi, k) <= p + 0.0005 and 2 * stats.t.sf(t_lo, k) >= p - 0.0005]
    return d[0], d[-1]


lo, hi = df_range(0.430, 0.180, 0.022)
say(f"   With the rounding of the coefficient, the s.e. and the p-value, {lo} to {hi} degrees of freedom fit this row; the")
say("   normal gives at most 0.0173 and does not.")
for label, tab in (("Table 1 (ten rows)", T1), ("Table 2 (the eight rows with a conventional p-value)", T2)):
    r = [df_range(b, se, p) for _, b, se, p, _, _ in tab if p is not None]
    a, z = max(x[0] for x in r), min(x[1] for x in r)
    say(f"   {label}: every printed p-value fits {a} to {z} degrees of freedom; {verdict(a <= z)} (a common value exists)")
say("   The code's default reference, t with (state clusters - 1) degrees of freedom, follows these values. The number of")
say("   state clusters is not printed for these samples.")
say("")
say(f"Summary: {sum(ok_all)} of {len(ok_all)} checks agree.")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
open(OUT, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
