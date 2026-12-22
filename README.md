# Improvement of "Data Centers and Local Economies in the Age of AI: A Shift-Share Approach" (Alvarez, Argente, Chow and Van Patten)

NBER Working Paper 35194, May 2026, revised September 2026.

**What was improved, and how it was checked: see the report, [IMPROVEMENT-REPORT.md](IMPROVEMENT-REPORT.md).**

This repository holds one improvement made by the census of quantitative analyses of AI and the US economy: Python code, written from
the paper by the census project, for every step from the raw records to Tables 1 and 2, with checks on the paper's printed numbers and
tests on made-up files. Everything is in `improved/`. It holds none of the authors' materials and no input data.

## Where to get the original materials

- **The paper**: https://www.nber.org/papers/w35194 (also on the authors' web pages and the Becker Friedman Institute page). The authors
  published no code and no data for it. Section 2 of the report lists the places searched.
- **Facility records**: the 451 Research Datacenter Knowledge Base (S&P Global Market Intelligence). Commercial. The authors used a
  university subscription. The treatment and the shift both need it.
- **County outcomes** (public): County Business Patterns (Census Bureau), Statistics of Income (IRS), the county house price index
  (FHFA), Form 861 (EIA), public-supply water use (USGS).
- **Historical inputs** (public as far as known, access not checked): the 1870 rail network (Atack and co-authors 2010; Donaldson and
  Hornbeck 2016), 1890 county boundaries, the 1855 War Department map (Library of Congress, https://www.loc.gov/item/gm70005365/) and
  NOAA ETOPO 2022 elevation. Section 7 of the report has the details.

## Running

Python 3 with pandas, numpy, scipy, geopandas, shapely and pyogrio. From `improved/`, these two need no data:

    python3 code/printed_checks.py     # arithmetic on the paper's printed numbers
    python3 test/run_tests.py          # made-up files, execution test only

The full chain needs the inputs above. Its commands are in `improved/README.md`.
