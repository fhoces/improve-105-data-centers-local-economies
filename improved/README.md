# Code for "Data Centers and Local Economies in the Age of AI: A Shift-Share Approach"

What was improved, and how it was checked: see [the report](../IMPROVEMENT-REPORT.md).

Fernando E. Alvarez, David Argente, Joyce Chow and Diana Van Patten, NBER Working Paper 35194, May 2026, revised
September 2026. The authors published no code and no data. This folder holds code written from the paper's text
(Section 4, Section 5 and Appendix A) by the AI-economy census project on 18 December 2026 and corrected at a second
check on 21 December 2026 (section 4 of the report). It has not been run on the paper's data: the facility
records are commercial (see "Inputs").

Page numbers below are those of the PDF of the September revision with its Online Appendix.

## What each script does

| script | what it does | paper |
|---|---|---|
| code/dc_common.py | facility type groups, status rules, years | footnote 2; Appendix A.3 |
| code/dc_treatment.py | US facilities to counties; Q_ct, D_ct = asinh(Q_ct), the change since 1995 | equation 6, PDF p. 29 |
| code/dc_shift.py | foreign scale-oriented openings, N_t, G_t = asinh(N_t) - asinh(N_1995) | equation 16, PDF p. 31 |
| code/dc_share.py | the exposure share: 5-km grid coverage of the 1870 rail network (C), access nodes and boundary crossings (A), the standardized interaction (Z_AN), least-cost terrain routes by A-star and the route proximity (Z_LC), the index H and the share s | equations 7 to 15, PDF pp. 29-30 |
| code/dc_iv.py | 2SLS with absorbed fixed effects, state-clustered errors, first-stage F, Anderson-Rubin p | Section 4, PDF pp. 12-13 |
| code/dc_table1.py | Table 1: pooled shift-share 2SLS, Z_ct = s_c G_t, county and state-by-year effects, columns 2 to 7 | PDF pp. 12 and 14 |
| code/dc_table2.py | Table 2: long differences 1995 to endpoint, Z_AN and Z_LC jointly, controls, state effects | equation 5, PDF pp. 15 and 17 |
| code/printed_checks.py | arithmetic checks on printed numbers (no data); writes out/checks.txt | |
| test/run_tests.py | tests on made-up files; writes verdicts only to test/RESULT.txt | |

## How to run

Python 3 with pandas, numpy, scipy, geopandas, shapely and pyogrio. From `improved/`:

    python3 code/dc_share.py --hist-counties H.gpkg --rail rail1870.gpkg --elevation etopo_cut.npz \
        --terminals terminals.csv --crosswalk crosswalk.csv --out share_hist.csv --out-fips share_fips.csv \
        --routes routes.gpkg
    python3 code/dc_treatment.py --facilities facilities.csv --counties counties.gpkg --universe crosswalk.csv \
        --out treatment.csv
    python3 code/dc_shift.py --facilities facilities.csv --out shift.csv
    python3 code/dc_table1.py --outcomes outcomes.csv --treatment treatment.csv --shift shift.csv \
        --share share_fips.csv --spec spec_table1.csv --out table1.csv
    python3 code/dc_table2.py --outcomes outcomes.csv --treatment treatment.csv --share share_fips.csv \
        --controls controls.csv --control-cols <comma list> --spec spec_table2.csv --out table2.csv
    python3 code/printed_checks.py
    python3 test/run_tests.py            (add --keep to keep the made-up files in test/fake/)

The input layout is in out/layout.md. The A-star search is plain Python: on a full 1-arc-minute cut of the western
US it can take many minutes per pair; --terrain-coarsen 2 or 4 shortens it.

## Switches

Every switch, its default, and the page it rests on are in out/choices.tsv (39 choices). The main ones:
--us-status and --us-types (which US facilities enter the treatment), --noding and --snap-m (how rail nodes and
crossings are found), --terrain-coarsen, --neighbours and --sea-mask (the terrain grid), --sample and --minmax
(the instrument-construction sample), --balanced (the panel, also set row by row in the spec file), --ssc and --ref (inference: by default the Stata-style
small-sample correction and a t with G - 1 degrees of freedom, which the printed p-values fit).

## Inputs and how to get them

- 451 Research Datacenter Knowledge Base (S&P Global Market Intelligence): facility coordinates, type, status, build
  year, annualized revenue, US and foreign. Commercial; the authors accessed it "through Yale subscription"
  (PDF p. 27). Not public; access through an S&P Global subscription or the authors. Both the treatment and the
  shift need it.
- County Business Patterns (US Census Bureau), county files 1986 and 1995 to 2023: public.
- IRS Statistics of Income county data, 1989 and 1995 to 2022: public.
- FHFA county repeat-sales house price index: public.
- EIA Form 861 utility revenue, sales and service territories (county average retail price built by the user): public.
- USGS Public Supply Water Use Reanalysis, version 2.0 (HUC12, 2000 to 2020) and the quinquennial county
  compilations: public.
- 1870 rail network (Atack et al. 2010; the 1870 graph of Donaldson and Hornbeck 2016): public as far as known,
  not checked here.
- 1890 county polygons: source not named in the paper (NHGIS needs a free registration; the Newberry Atlas of
  Historical County Boundaries is another source; not checked here).
- 1855 War Department Map of Routes for a Pacific Railroad (Library of Congress, gm70005365): terminal points, read by
  hand into inputs/terminals-template.csv.
- NOAA ETOPO 2022 bedrock elevation: public; convert a cut to the .npz layout of out/layout.md.
- Early controls (water proximity, ruggedness, historical temperature, elevation, slope): sources not named.

No input was fetched for this build.

## Checks

- out/checks.txt: arithmetic on printed numbers only (the shift against its printed values, the implied-effect
  columns of Tables 1 and 2, the sample sizes, the printed p-value).
- test/RESULT.txt: 17 checks on made-up files, verdicts only.

## What this code is not

It is not a re-run: it has never seen the authors' data, and it was not run on any public data. Values from the
made-up test files mean nothing and are not kept.
