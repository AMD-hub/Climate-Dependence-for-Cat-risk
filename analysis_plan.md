# Statistical analysis plan: Climate dependence of U.S. landfalling hurricanes

## Purpose and status

This plan adapts the statistical workflow in Villarini et al., “U.S. Landfalling and North Atlantic Hurricanes: Statistical Modeling of Their Frequencies and Ratios” (Monthly Weather Review, 2012), to annual U.S. hurricane landfalls from 1945–2025, using HURDAT2 through Tropycal. It is a proposed empirical workflow, not a confirmed thesis objective. The paper analyzed 1878–2008 and modeled North Atlantic and U.S. landfalling hurricane counts, and their ratio, against tropical Atlantic SST, tropical mean SST, NAO, and SOI. It used conditional Poisson count models and binomial regression for the landfall fraction; climate effects could be linear or nonlinear. [Paper abstract and metadata](https://journals.ametsoc.org/view/journals/mwre/140/1/mwr-d-11-00063.1.xml) · [Princeton record](https://collaborate.princeton.edu/en/publications/us-landfalling-and-north-atlantic-hurricanes-statistical-modeling/)

## Research question and estimand

Primary question: how does annual U.S. hurricane landfall frequency vary with large-scale climate conditions during 1945–2025?

Primary outcome: for each Atlantic hurricane season, count distinct North Atlantic storms that made at least one U.S. mainland hurricane-strength landfall (maximum sustained wind at landfall ≥64 kt). Count a storm once, even if it makes multiple U.S. landfalls. Predefine whether Florida Keys, Gulf Coast, and U.S. territories are included; recommended primary geography is the contiguous U.S. coastline, with Alaska, Hawaii, Puerto Rico, and other territories excluded and a sensitivity definition reported separately. A landfall is a center crossing of the coastline, not a near-coast passage. HURDAT2 has an `L` record identifier for landfall, including its time, position, and storm maximum wind estimate. Use these records where available; for periods or cases where the `L` marker is absent or doubtful, inspect track segments against a coastline and audit against NHC Tropical Cyclone Reports. HURDAT2's maximum wind is a storm-level estimate, not a measurement of wind at the crossing point, so classify intensity using the estimate at the landfall record/time and flag borderline cases rather than implying false precision.

Secondary outcomes: (1) annual total North Atlantic hurricanes, defined as distinct storms reaching ≥64 kt at any point; (2) annual number of U.S. hurricane landfall events if counting each crossing; (3) the fraction of Atlantic hurricanes making a U.S. landfall. Keep the storm-count and crossing-count estimands separate.

## Data sources and source validation gate

### Storm records

- **Primary**: NHC HURDAT2 Atlantic best track, currently published through 2025. Archive the exact downloaded version/date and file checksum, since best-track records can be revised. [NHC Data Archive / HURDAT2](https://www.nhc.noaa.gov/data/)
- **Extraction**: Tropycal’s `tracks.TrackDataset(basin="north_atlantic", source="hurdat")` reads HURDAT2 and supplies season/storm objects. Do not assume a convenience “landfall” method implements this study’s exact threshold/geography/counting rule; derive and document the rule from track records, and validate against NHC reports. [Tropycal TrackDataset API](https://tropycal.github.io/tropycal/api/generated/tropycal.tracks.TrackDataset.html) · [Tropycal data caveats](https://tropycal.github.io/tropycal/data.html)
- **Coverage limitation**: HURDAT2 is the official best-track archive, but observational completeness and intensity estimates vary over time. The 1945 start is useful for a 81-season series.

### Climate variables: candidates and review checkpoint

Use the five covariates of Villarini et al. (2010, 2011) to maximize comparability: NAO_MJ, NAO_AO, SOI, SST_Atl and SST_Trop. All five come from two open-access sources that require no registration. The Climatic Research Unit (CRU, University of East Anglia) supplies the pressure indices, and the Met Office Hadley Centre HadISST1.1 supplies SST. Both cover the full requested 1945–2025 period, which gives 81 annual rows with no gaps to fill. [Villarini et al. 2011, JGR](https://www.gfdl.noaa.gov/wp-content/uploads/files/user_files/gav/publications/vvks_10_shorties.pdf) · [CRU NAO](https://crudata.uea.ac.uk/cru/data/nao/) · [CRU SOI](https://crudata.uea.ac.uk/cru/data/soi/) · [Met Office HadISST](https://www.metoffice.gov.uk/hadobs/hadisst/data/download.html)

**Local data status:** all three source files have been downloaded and are stored in `data/raw`:

| File | Source | Used for |
|---|---|---|
| `noa3dp.txt` | CRU, University of East Anglia | NAO_MJ, NAO_AO |
| `soi3dp.txt` | CRU, University of East Anglia | SOI |
| `HadISST_sst.nc` | Met Office Hadley Centre | SST_Atl, SST_Trop |

These raw files are kept unchanged; all processing (column naming, seasonal means, box averages) writes to a separate folder. The retrieval date and checksum of each file should be recorded in the index register.

| Variable | Source / status to verify | Planned annual aggregation |
|---|---|---|
| **NAO_MJ** (NAO, May–June) | CRU NAO index, local file `noa3dp.txt`. It is the normalized sea-level pressure difference between Gibraltar and SW Iceland, updated from Jones et al. (1997), monthly from 1821. Station pressure is normalized with 1951–1980 means and standard deviations. This is the same definition the paper used. | Mean of May and June. |
| **NAO_AO** (NAO, August–October; "AO" is not the Arctic Oscillation) | Same file as NAO_MJ. | Mean of August, September and October. |
| **SOI** | CRU SOI, local file `soi3dp.txt`. It is the normalized Tahiti minus Darwin sea-level pressure, computed with the Ropelewski & Jones (1987) method, monthly from 1866. The paper used Trenberth's (1984) variant, which has the same signal but slightly different scaling; state this difference in the methods. | Mean of August, September and October. |
| **SST_Atl** (tropical Atlantic SST anomaly) | HadISST1.1, local file `HadISST_sst.nc` (source download is `HadISST_sst.nc.gz`). Monthly values on a 1° global grid, 1870 to present. Box: 10°N–25°N, 80°W–20°W. | Area mean over ocean cells, weighted by cosine of latitude. Monthly anomalies against the 1981–2010 baseline, then the June–November mean. |
| **SST_Trop** (tropical mean SST anomaly) | Same HadISST1.1 file. Band: 30°S–30°N, all longitudes. | Same weighting, ocean mask, baseline and June–November window as SST_Atl. |

**File format note:** the CRU files have no header row. Each row holds the year, then 12 monthly values (January–December), then an annual value. Missing values are coded as −99.99. Assign column names on import.

**No-code alternative for SST:** NOAA PSL's Ocean WRIT time-series tool serves the same HadISST1.1 data. It computes cosine-weighted box averages and June–November seasonal anomalies, and returns the result as netCDF. [PSL Ocean WRIT](https://psl.noaa.gov/data/oceanwrit/timeseries/directions/)

**Optional robustness check:** the paper found its results were sensitive to the choice of SST product. A later check using NOAA ERSST (current version) can be added, but the primary model does not need it.

**Checkpoint for researcher review before merging climate predictors.** For each series, confirm the following:

- **(a) Source:** the source, its permanent file URL, and the local copy in `data\raw`.
- **(b) Definition:** the stations (Gibraltar/SW Iceland; Tahiti/Darwin) or the exact SST box.
- **(c) Normalization and baseline:**
  - CRU station standardization period (1951–1980; verify on CRU's method page).
  - One SST anomaly baseline shared by both SST series.
- **(d) Coverage:** 2025 has all 12 months, and there are no −99.99 values in 1945–2025.
- **(e) Revisions:**
  - CRU notes that recent values may change a few months after release.
  - HadISST switched its satellite SST source to METOP from June 2020.
  - HadISST switched its in-situ basis to unadjusted HadSST4 from April 2021.
  - Record the version and download date, and note a possible late-period inhomogeneity.
- **(f) Seasonal rule:** compute a seasonal mean only when all its months are present, with no interpolation.
- **(g) Timing:**
  - NAO_MJ comes before the peak of the hurricane season.
  - The NAO_AO, SOI and SST windows overlap the season, so they are concurrent explanatory covariates, not forecast predictors.
- **(h) Known caveat:** CRU advises caution when interpreting its NAO outside winter. Both NAO windows fall in the warm season, so state this as a limitation.

Keep an index register for each series with:

- URL
- retrieval date
- filename
- checksum
- units (NAO and SOI are standardized and dimensionless; SST is an anomaly in °C)
- the transformation applied

Expected result: 81 rows (1945–2025) × 5 covariates, with no gaps.

## Analysis workflow

1. **Freeze a protocol before modeling.** Record the outcome definition, geography, threshold, count unit, time window, candidate predictors, seasonal windows, exclusion rules, and primary/sensitivity models. Do this before examining fitted climate effects.
2. **Build storm-level table.** Read HURDAT2 with Tropycal. For each storm retain storm ID, season, six-hourly and special-record time/position/wind/status, the `special` record identifier, and source version. Use `L` records as the first-pass landfall list. Since NHC documentation notes that landfall identifiers are not uniformly marked across the full historical record, independently inspect track segments crossing the chosen U.S. coastline to identify likely unmarked crossings, then reconcile these candidates with NHC reports. Use the storm maximum wind at the landfall record/time as the operational intensity classification (≥64 kt); manually review values near the threshold and report a sensitivity case that excludes ambiguous classifications. Ensure each storm is counted once for the primary outcome.
3. **Aggregate annual outcomes.** Create the full 1945–2025 season index, including zero-count years. Compute U.S. landfalling hurricane storm count, Atlantic hurricane count, and (where the denominator is nonzero) landfall fraction. Produce a transparent event list and compare counts with NHC summaries/selected published climatologies; explain any discrepancy from differences in definition.
4. **Validate climate series at the review checkpoint.** Download only approved series; retain raw immutable copies and a metadata manifest. Check dates, duplicates, missingness, units, baseline transitions, and overlap. Standardize predictors on a stated reference period or use original standardized indices; apply consistent transformations and document choices.
5. **Describe before fitting.** Plot annual counts and predictors, report means/variance/zero years, compute pairwise predictor correlations, inspect temporal trends/autocorrelation, and show event completeness caveats by period. Avoid selecting predictors solely from uncorrected correlation screening.
6. **Fit a simple annual count baseline.** Start with Poisson regression:
   $$Y_t \sim \mathrm{Poisson}(\lambda_t), \qquad \log \lambda_t = \beta_0 + \boldsymbol{x}_t^\top\boldsymbol{\beta}.$$
   Begin with one climate predictor at a time, then a small, prespecified joint model using the paper predictors that pass data validation. Add a linear time term only as a sensitivity/control for nonstationarity, and report how it changes climate estimates. Compare Poisson dispersion with observed variance; if overdispersion is material, fit negative binomial as a robustness model. Small annual samples (81 seasons, fewer with NAO) argue against many predictors/splines.
7. **Model landfall probability conditional on basin activity.** To mirror the paper’s ratio analysis, use a binomial model conditional on the annual Atlantic hurricane count, e.g. $L_t\mid H_t\sim\mathrm{Binomial}(H_t,p_t)$ and $\mathrm{logit}(p_t)=\alpha_0+\boldsymbol{x}_t^\top\boldsymbol{\alpha}$, with clear explanation that this is an approximation if storms are not exchangeable and an alternative beta-binomial if overdispersed. Exclude years with $H_t=0$ from this conditional likelihood. This separates basin frequency from U.S. track/landfall fraction.
8. **Allow limited nonlinearity only as a planned extension.** Compare linear climate effects with a low-degree spline or quadratic for at most one or two physically motivated predictors. Use likelihood-based comparison and out-of-sample or blocked time validation where feasible; avoid flexible GAMs with this short series. Use AICc as a descriptive small-sample criterion, not a guarantee of predictive value.
9. **Inference and robustness.** Report rate ratios/odds ratios per 1 SD change, confidence intervals, fitted counts, residual diagnostics, dispersion, and influential years. Use a parametric bootstrap or robust interval check if asymptotic intervals are fragile; account for multiple predictor comparisons and autocorrelation. Repeat with alternate landfall definitions, later observational periods, climate-source variants, seasonal windows, and Poisson/NB or binomial/beta-binomial assumptions. Do not interpret association as causal attribution.
10. **Deliverables.** (a) source and definition register; (b) audited storm-level landfall table; (c) annual analysis table with all-zero years included; (d) reproducible extraction/analysis script; (e) figures for count series, climate series, fitted effects, diagnostics; (f) concise methods/results memo documenting caveats and deviations from the paper.

## Decision sequence

First, review and approve the climate-index source register and the landfall counting protocol. Then freeze HURDAT2 version and build the storm-level count table. Fit the baseline annual model before adding conditional fraction models or nonlinearities. The analysis is intended as a manageable staged project alongside full-time employment; each stage should end with a reviewable data/methods artifact.

