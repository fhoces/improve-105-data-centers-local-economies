# Input layout for the code

All CSV files may start with comment lines beginning with "#". County codes are five-character FIPS strings.
Page numbers are those of the PDF of NBER WP 35194, September 2026 revision, with the Online Appendix.

## facilities.csv (DCKB extract; commercial, S&P Global Market Intelligence)

| column | type | meaning |
|---|---|---|
| facility_id | any | facility identifier |
| country | text | country of the facility; the US is "United States" (or USA, US) |
| build_year | integer | reported build year (PDF p. 29) |
| revenue_musd | number | currently reported annualized revenue, millions of dollars (Table 1 notes, PDF p. 14) |
| type | text | facility type: wholesale, powered shell, hyperscale, retail, telco, interconnect, hosting, cloud, reseller, small reseller, system integrator (footnote 2, PDF p. 6) |
| status | text | operational, not operational, planned, under construction, land held (PDF p. 31) |
| crypto | 0 or 1, optional | cryptocurrency facility (excluded, PDF p. 31) |
| county_fips | text, optional | county of a US facility; if empty, lat and lon are used |
| lat, lon | number, optional | WGS84 coordinates |

## Geography

- hist_counties: polygons of the historical counties with a column hist_id (the paper uses "1890 county polygons",
  PDF p. 7; source not named). Any CRS; the code projects to EPSG:5070.
- modern_counties: polygons with a column fips (only for facilities without county_fips).
- crosswalk.csv: hist_id, fips, stable (1 if the county belongs to the preferred sample of "boundaries stable by
  1870", PDF p. 7; the rule is not stated and is the user's).
- rail1870: line features of the 1870 rail network (Atack et al. 2010; Donaldson and Hornbeck 2016; PDF p. 7).
- elevation.npz: arrays elev (ny x nx, metres), lat (ny), lon (nx) on a regular latitude-longitude grid, cut from
  NOAA ETOPO 2022 bedrock (PDF p. 7) over the western two thirds of the US.
- terminals.csv: pair, w_name, w_lat, w_lon, e_name, e_lat, e_lon (inputs/terminals-template.csv).
- sample.csv, optional: hist_id of the instrument-construction sample.

## County outcomes (public)

- outcomes.csv: fips, state, year, and one column per outcome in levels: CBP total employment, construction
  employment (SIC 15, then NAICS 236), establishments, annual payroll (1995 to 2023); IRS SOI returns, AGI, wages
  (to 2022); FHFA county house-price index (to 2023); EIA 861 county average retail electricity price (to 2023);
  USGS public-supply withdrawals, MGD (2000 to 2020; HUC12 reanalysis allocated to counties by area; Table 2 also needs 1995, from the older county compilations, footnote 5). PDF pp. 6-7.
- spec.csv: outcome, column, transform, start, end; one line per table row. transform is ihs, log or, in Table 2 only, growth
  (proportional change). Table 1 also reads an optional column balanced (yes or no).
  Table 1: ihs for all rows but house and electricity prices (log); balanced = no for the IRS, house-price and
  electricity rows (PDF p. 14). Table 2: ihs, log for electricity prices, growth for house prices (PDF pp. 18-19).
- controls.csv (Table 2 only): fips and the Early or Early + terrain controls (PDF p. 32), built by
  the user: log 1870 population, log land area, water proximity, terrain ruggedness, historical temperature,
  1986 IHS CBP employment, establishments and payroll, 1989 IHS IRS returns, AGI and wages; and for Early +
  terrain, mean log nonnegative elevation, within-county elevation dispersion, mean slope.

## Sample rules

- Counties with observed 1870 population and boundaries stable by 1870 (PDF p. 7): the crosswalk's
  stable flag and the outcomes file decide.
- Table 1, CBP outcomes: balanced 1995 to 2023 panel, 1,577 counties, 45,733 county-years (PDF pp. 13-14).
- Table 2: 1995 to endpoint long differences; the first stage of Table B.1 has 1,547 counties (PDF p. 33). At the last
  endpoint house prices have 1,100 counties and electricity prices 1,498 (Figure 7, PDF p. 19).
- The scripts print on stderr how many facilities and counties each step leaves out and why.
