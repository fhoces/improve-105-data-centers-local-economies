# Improvement report: Data Centers and Local Economies in the Age of AI

| | |
|---|---|
| Study | Data Centers and Local Economies in the Age of AI: A Shift-Share Approach |
| Authors | Fernando E. Alvarez, David Argente, Joyce Chow and Diana Van Patten, 2026 |
| Version used | NBER Working Paper 35194, May 2026, revised September 2026, https://www.nber.org/papers/w35194 |
| Census score before | 3 of 7: method described in detail; no code or data published |
| Census score after | 4 of 7: code written by the census project, not run on the authors' data; mark "our code" |
| Date | 18 December 2026 (searches, code, checks); 21 December 2026 (second check, corrections, this report) |
| Done by | Claude Opus 5.5 (searches, plan, code and checks) and Claude Opus 5.6 (second check, corrections, report), under the census project's improvement protocol |
| Cost | 11.89 dollars at API list prices: 9.81 for the plan, code and checks of 18 December and 2.08 for the second check |

## 1. Summary
The paper estimates how data centers change local economies. Its main result is that a 10 percent rise in a county's
data-center revenue raises employment by about 4.3 percent (Table 1: 0.430, standard error 0.180). The authors published
no code and no data. This work adds Python code for every step from the raw records to Tables 1 and 2, which moves
the study from 3 to 4 of 7. The code cannot produce the result without a commercial database.

## 2. What the authors published
The paper and its Online Appendix only. Places searched on 18 December 2026:

- GitHub: three searches on the title's words and searches for the four authors. Nothing for this paper.
- OSF, Harvard Dataverse and Zenodo: no deposit of the authors for this paper.
- The authors' web pages: two carry the September 2026 PDF, one links to the NBER page. No code or data. No page was
  found for the fourth author.
- The Becker Friedman Institute page: the May 2026 PDF only.
- The NBER page: refused the script. A copy saved in November 2026 shows no code or data.
- openICPSR: the search answered with a server error on 18 December and again on 21 December. Not searched.
- SSRN: records of the paper exist there. They were not opened, under the project's rules.

## 3. What was improved
- `code/dc_treatment.py` places US facilities in counties and builds the treatment, the inverse hyperbolic sine of
  cumulative revenue (equation 6, PDF p. 29).
- `code/dc_shift.py` counts foreign wholesale, powered-shell and hyperscale facilities and builds the shift (equation 16,
  PDF p. 31).
- `code/dc_share.py` builds the county exposure share from the 1870 rail network and from least-cost routes over terrain
  (equations 7 to 15, PDF pp. 29-30).
- `code/dc_iv.py`, `code/dc_table1.py` and `code/dc_table2.py` estimate the pooled design of Table 1 and the long
  differences of Table 2, with state-clustered errors, first-stage F and Anderson-Rubin tests.
- `code/printed_checks.py` tests the paper's printed numbers against each other (section 4).
- `out/layout.md` states the input files the code expects.

## 4. How it was checked
All checks were run by the census project's agents. None uses the authors' data. The checks of 18 December were run again
on 21 December with identical output, before any change.

- **Printed numbers against each other: 34 of 35 agree.**
  - The shift: 1,457 foreign facilities give 7.977 for 2023, as printed. The printed 6.153 for 2013 fits a whole count, 235.
  - Implied effects: the main coefficient gives 9.8 and 4.2 percent, as printed. The checked rows of both tables agree.
  - Sample sizes: 45,733 is 1,577 counties times 29 years, and 33,117 is 1,577 times 21.
  - The one that differs: the tax-record sample, 44,154, is not a whole multiple of its 28 years. That panel is not balanced.
  - The printed p-values of Table 1 all fit a t distribution with 36 to 42 degrees of freedom. The code uses a t
    distribution with one degree of freedom fewer than the number of states.
- **Execution tests on made-up files: 17 of 17 passed.** They cover the grid, the rail nodes, the route search, the
  treatment, the shift, the estimator against an explicit calculation, a planted effect and the whole chain. No estimate
  from the made-up files is kept.
- **Second reading of the paper on 21 December: these errors were found and fixed.** The first four have a
  test that fails on the old code. Only the third lies on the path to the main result.
  - House prices in Table 2 are a proportional change with effects in percentage points (Table 2; Figures 6 and 7, PDF
    pp. 17-19). The code offered only logs, and turned the effect into a percentage the wrong way (4.3 against the printed 4.2).
  - Three rows of Table 1 have sample sizes that a balanced panel cannot give. The code balanced every row. The rule is now
    set row by row.
  - Two rail ends closer than the stated tolerance could still count as two separate nodes. They are now one node. This
    step feeds the exposure share, so on real rail data the share could differ slightly from the old code's.
  - Facilities and counties with missing or unmatched fields were left out in silence. The scripts now print how many.
  - Smaller points: Table 2 now gives the p-value by the paper's rule for weak first stages. A county listed twice is
    refused. A switch for missing revenue that could not change anything was removed. The first statement of the degrees of
    freedom that fit the printed p-value ignored rounding, and was corrected.

## 5. What it does not do
- It does not reproduce Table 1 or Table 2. No estimate of the paper was recomputed from data.
- It was not run on any real data, including the public inputs.
- It does not build the county outcomes or the control variables. It takes them as files.
- It does not cover the alternative fiber design, the balance tests, the property-tax results or the spillover exercises
  (Appendices C to H).

## 6. Choices the paper does not state
All 39 are in `out/choices.tsv`, with the page and the reason. The ones that matter most:

- Which US facilities count: the status rule the paper gives for foreign facilities. Switch: `--us-status all`.
- Rail nodes: lines are joined at every crossing, with a tolerance of 100 m. Switches: `--noding`, `--snap-m`.
- Terrain grid: the resolution of the file supplied, with moves to eight neighbours. Switches: `--terrain-coarsen`,
  `--neighbours`.
- Route terminals: left empty. The paper names the six pairs. Their coordinates must be read off the 1855 map.
- Standardization sample: every historical county in the input. Switch: `--sample`.
- Historical to modern counties: a table supplied by the user. The paper does not state its rule for stable boundaries.
- Small-sample correction: the Stata-style one. Switch: `--ssc`.

## 7. How to get the data
- 451 Research Datacenter Knowledge Base (S&P Global Market Intelligence): facility location, type, status, build year and
  revenue, in the US and abroad. Commercial. The authors used a university subscription. Both the treatment and the shift
  need it, and no public substitute is known to the project.
- County outcomes: County Business Patterns (Census Bureau), Statistics of Income (IRS), house price index (FHFA), Form 861
  (EIA), public-supply water use (USGS). Public.
- Historical inputs: the 1870 rail network (Atack and co-authors 2010; Donaldson and Hornbeck 2016), 1890 county
  boundaries (source not named in the paper), the 1855 War Department map (Library of Congress), ETOPO 2022 (NOAA).
  Public as far as known. Access was not checked.
- Some controls (water proximity, ruggedness, historical temperature): sources not named in the paper.

Nothing was obtained. This work holds no data. Whoever runs the code on the records can compare with Table 1, total
employment: 0.430 (0.180), 45,733 county-years, 1,577 counties, first-stage F 11.18.

## 8. How to run it
Python 3 with pandas, numpy, scipy, geopandas, shapely and pyogrio. Run with Python 3.11.11, pandas 2.2.3, numpy 1.26.4,
scipy 1.13.1, geopandas 1.1.4, shapely 2.2.0 and pyogrio 0.13.0. From the folder `improved/`, these two run without any data:

```
python3 code/printed_checks.py
python3 test/run_tests.py
```

The commands for the full chain are in `README.md`, section "How to run". They need the inputs of section 7.

## 9. Files
- The authors published no code or data, so there are no original materials to point to but the paper.
- improved/ (the files of this work): `README.md`; `code/`, the eight scripts; `out/`, the input layout, the choices and the
  checks on printed numbers; `test/`, the tests and their result; `inputs/`, the addresses of the inputs (`SOURCES.tsv`) and a
  template for the route terminals with the names only.
