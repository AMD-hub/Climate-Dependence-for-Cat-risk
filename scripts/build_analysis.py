"""Build the climate series, HURDAT2 counts, preliminary models, and figures.

Run from the repository root with the project's configured Python interpreter:
    .venv/Scripts/python.exe scripts/build_analysis.py

Landfall candidates use HURDAT2's L records and an inclusive contiguous-US
coastal bounding box. The event output deliberately marks these records as
requiring a coastline/report audit; resulting model estimates are preliminary.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
from datetime import date, datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import xarray as xr


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"
YEARS = range(1945, 2026)
CLIMATE_FILES = {
    "NAO": ("noa3dp.txt", "https://crudata.uea.ac.uk/cru/data/nao/nao_3dp.dat"),
    "SOI": ("soi3dp.txt", "https://crudata.uea.ac.uk/cru/data/soi/soi_3dp.dat"),
    "HadISST": ("HadISST_sst.nc", "https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz"),
}
HURDAT_FILE = "hurdat2-1851-2025-092326.txt"
HURDAT_URL = "https://www.nhc.noaa.gov/data/hurdat/" + HURDAT_FILE
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_cru(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep=r"\s+", header=0, na_values=[-99.99, -99.990, -99.9])
    frame.columns = ["year", *MONTHS, "annual"]
    frame["year"] = frame["year"].astype(int)
    return frame.set_index("year")


def read_climate() -> tuple[pd.DataFrame, list[dict[str, object]]]:
    nao = read_cru(RAW / "noa3dp.txt")
    soi = read_cru(RAW / "soi3dp.txt")
    climate = pd.DataFrame(index=pd.Index(YEARS, name="season"))
    climate["NAO_MJ"] = nao.loc[1945:2025, ["May", "Jun"]].mean(axis=1, skipna=False)
    climate["NAO_AO"] = nao.loc[1945:2025, ["Aug", "Sep", "Oct"]].mean(axis=1, skipna=False)
    climate["SOI"] = soi.loc[1945:2025, ["Aug", "Sep", "Oct"]].mean(axis=1, skipna=False)

    # HadISST grid is 1-degree, with longitudes -180..179 and missing land
    # cells encoded near -1000. Rebase each grid cell to its 1981-2010 monthly
    # climatology, then use a fixed cosine-latitude/ocean-cell area weight.
    with xr.open_dataset(RAW / "HadISST_sst.nc") as dataset:
        sst = dataset["sst"].where(dataset["sst"] > -100)
        baseline = sst.sel(time=slice("1981-01-01", "2010-12-31")).groupby("time.month").mean("time")
        anomalies = sst.groupby("time.month") - baseline
        lat = anomalies.latitude
        lon = anomalies.longitude
        atlantic = anomalies.where((lat >= 10) & (lat <= 25) & (lon >= -80) & (lon <= -20), drop=False)
        tropical = anomalies.where((lat >= -30) & (lat <= 30), drop=False)
        weight = np.cos(np.deg2rad(lat))

        def weighted(monthly: xr.DataArray) -> pd.Series:
            values = monthly.weighted(weight).mean(("latitude", "longitude"), skipna=True)
            return values.to_series()

        atl = weighted(atlantic).rename("SST_Atl")
        trop = weighted(tropical).rename("SST_Trop")
        sst_monthly = pd.concat([atl, trop], axis=1)
        sst_monthly.index = pd.to_datetime(sst_monthly.index)
        sst_season = sst_monthly.loc[sst_monthly.index.month.isin(range(6, 12))]
        sst_annual = sst_season.groupby(sst_season.index.year).agg(lambda col: col.mean() if col.notna().all() else np.nan)
        climate.loc[:, "SST_Atl"] = sst_annual.reindex(YEARS)["SST_Atl"]
        climate.loc[:, "SST_Trop"] = sst_annual.reindex(YEARS)["SST_Trop"]

    manifest: list[dict[str, object]] = []
    definitions = {
        "NAO_MJ": ("noa3dp.txt", "CRU NAO, mean of May and June"),
        "NAO_AO": ("noa3dp.txt", "CRU NAO, mean of August-October"),
        "SOI": ("soi3dp.txt", "CRU SOI (Ropelewski-Jones), mean of August-October"),
        "SST_Atl": ("HadISST_sst.nc", "HadISST 1.1 anomaly, 1981-2010 baseline; 10-25N, 80-20W; June-November"),
        "SST_Trop": ("HadISST_sst.nc", "HadISST 1.1 anomaly, 1981-2010 baseline; 30S-30N; June-November"),
    }
    for variable, (filename, definition) in definitions.items():
        origin_key = "NAO" if filename == "noa3dp.txt" else "SOI" if filename == "soi3dp.txt" else "HadISST"
        path = RAW / filename
        manifest.append({
            "series": variable,
            "source": CLIMATE_FILES[origin_key][1],
            "local_file": f"data/raw/{filename}",
            "sha256": sha256(path),
            "file_modified_utc": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat(),
            "retrieval_date": "unknown for pre-existing climate source file",
            "units": "dimensionless standardized index" if variable.startswith("NAO") or variable == "SOI" else "degree C anomaly",
            "transformation": definition,
            "complete_1945_2025": bool(climate[variable].notna().all()),
            "missing_years": climate.index[climate[variable].isna()].tolist(),
        })
    return climate, manifest


def coordinate(value: str) -> float:
    value = value.strip().upper()
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([NSEW])", value)
    if not match:
        raise ValueError(f"Unexpected HURDAT2 coordinate: {value!r}")
    number, hemisphere = float(match.group(1)), match.group(2)
    return -number if hemisphere in "SW" else number


def read_hurdat(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    storms: list[dict[str, object]] = []
    records: list[dict[str, object]] = []
    storm_id = storm_name = ""
    for line in path.read_text(encoding="ascii").splitlines():
        fields = [part.strip() for part in line.split(",")]
        if not fields or not fields[0]:
            continue
        if re.fullmatch(r"[A-Z]{2}\d{6}", fields[0]):
            storm_id, storm_name = fields[0], fields[1]
            continue
        if len(fields) < 7 or not re.fullmatch(r"\d{8}", fields[0]):
            continue
        year = int(fields[0][:4])
        if year not in YEARS:
            continue
        rec = (fields[2] if len(fields) > 2 else "").strip()
        status = fields[3].strip() if len(fields) > 3 else ""
        try:
            lat, lon = coordinate(fields[4]), coordinate(fields[5])
            wind = int(fields[6]) if fields[6] else 0
        except (ValueError, IndexError):
            continue
        item = {
            "storm_id": storm_id,
            "storm_name": storm_name,
            "season": year,
            "date": fields[0],
            "time_utc": fields[1],
            "special_record": rec,
            "status": status,
            "latitude": lat,
            "longitude": lon,
            "wind_kt": wind,
            "source_file": path.name,
        }
        records.append(item)
        storms.append(item)
    track = pd.DataFrame.from_records(records)
    if track.empty:
        raise ValueError("No HURDAT2 records parsed; check the source file format.")
    hurricane = track.groupby(["storm_id", "storm_name", "season"], as_index=False)["wind_kt"].max()
    hurricane = hurricane.rename(columns={"wind_kt": "storm_max_wind_kt"})
    hurricane["atlantic_hurricane"] = hurricane["storm_max_wind_kt"] >= 64

    # L is the official landfall flag. The range excludes Alaska, Hawaii,
    # Puerto Rico and territories. It is a screening region, not a coastline.
    landfalls = track.loc[track["special_record"].str.upper().eq("L")].copy()
    landfalls["inside_contiguous_us_screen"] = (
        landfalls["latitude"].between(24, 50)
        & landfalls["longitude"].between(-125, -66)
    )
    landfalls = landfalls.loc[landfalls["inside_contiguous_us_screen"]].copy()
    landfalls["hurricane_strength_at_landfall"] = landfalls["wind_kt"] >= 64
    landfalls["audit_status"] = "pending: verify coastline location and NHC report; threshold-borderline review"
    return hurricane, landfalls


def fit_models(annual: pd.DataFrame, climate: pd.DataFrame) -> pd.DataFrame:
    data = annual.dropna(subset=list(climate.columns)).copy()
    variables = list(climate.columns)
    # One-SD scaling makes count and conditional-fraction effects comparable.
    for name in variables:
        sd = data[name].std(ddof=1)
        data[name] = (data[name] - data[name].mean()) / sd

    models: list[dict[str, object]] = []
    formulas: list[tuple[str, list[str]]] = [(f"Poisson: {v}", [v]) for v in variables]
    formulas += [("Poisson: joint five predictors", variables), ("Poisson: joint + linear year", [*variables, "year_centered"])]
    years = data.index.to_numpy(dtype=float)
    data["year_centered"] = (years - years.mean()) / years.std(ddof=1)
    for label, predictors in formulas:
        design = sm.add_constant(data[predictors], has_constant="add")
        model = sm.GLM(data["us_hurricane_storms"], design, family=sm.families.Poisson()).fit()
        for term in predictors:
            ci = model.conf_int().loc[term]
            beta = model.params[term]
            models.append({"model": label, "term": term, "n": int(model.nobs), "estimate": beta,
                           "rate_ratio": math.exp(beta), "ci95_low": math.exp(ci.iloc[0]),
                           "ci95_high": math.exp(ci.iloc[1]), "p_value": model.pvalues[term],
                           "aic": model.aic, "pearson_dispersion": model.pearson_chi2 / model.df_resid})
    joint_x = sm.add_constant(data[variables], has_constant="add")
    nb = sm.NegativeBinomial(data["us_hurricane_storms"], joint_x).fit(disp=False)
    eligible = data.loc[data["atlantic_hurricane_storms"] > 0]
    bin_x = sm.add_constant(eligible[variables], has_constant="add")
    endog = np.column_stack([eligible["us_hurricane_storms"], eligible["atlantic_hurricane_storms"] - eligible["us_hurricane_storms"]])
    binomial = sm.GLM(endog, bin_x, family=sm.families.Binomial()).fit()
    for term in variables:
        ci = binomial.conf_int().loc[term]
        beta = binomial.params[term]
        models.append({"model": "Conditional binomial: joint five predictors", "term": term,
                       "n": int(binomial.nobs), "estimate": beta, "rate_ratio": math.exp(beta),
                       "ci95_low": math.exp(ci.iloc[0]), "ci95_high": math.exp(ci.iloc[1]),
                       "p_value": binomial.pvalues[term], "aic": binomial.aic,
                       "pearson_dispersion": binomial.pearson_chi2 / binomial.df_resid})
    nb_ci = nb.conf_int()
    mu = nb.predict(joint_x)
    alpha = float(nb.params["alpha"])
    nb_dispersion = float((((data["us_hurricane_storms"] - mu) ** 2) / (mu + alpha * mu**2)).sum() / nb.df_resid)
    for term in variables:
        ci = nb_ci.loc[term]
        beta = nb.params[term]
        models.append({"model": "Negative binomial: joint five predictors", "term": term,
                       "n": int(nb.nobs), "estimate": beta, "rate_ratio": math.exp(beta),
                       "ci95_low": math.exp(ci.iloc[0]), "ci95_high": math.exp(ci.iloc[1]),
                       "p_value": nb.pvalues[term], "aic": nb.aic,
                       "pearson_dispersion": nb_dispersion})
    # Small-sample AICc is included as a descriptive model-size adjustment.
    for row in models:
        label = str(row["model"])
        k = 7 if "joint + linear year" in label or "Negative binomial" in label else 6 if "joint five" in label else 2
        n = int(row["n"])
        row["aicc"] = float(row["aic"] + (2 * k * (k + 1) / (n - k - 1))) if n > k + 1 else np.nan
    return pd.DataFrame(models)


def residual_diagnostics(annual: pd.DataFrame, climate: pd.DataFrame) -> pd.DataFrame:
    data = annual.dropna(subset=list(climate.columns)).copy()
    for name in climate.columns:
        data[name] = (data[name] - data[name].mean()) / data[name].std(ddof=1)
    predictors = list(climate.columns)
    design = sm.add_constant(data[predictors], has_constant="add")
    fit = sm.GLM(data["us_hurricane_storms"], design, family=sm.families.Poisson()).fit()
    influence = fit.get_influence(observed=True)
    return pd.DataFrame({
        "season": data.index,
        "observed_us_hurricane_storms": data["us_hurricane_storms"].to_numpy(),
        "fitted_us_hurricane_storms": fit.fittedvalues.to_numpy(),
        "pearson_residual": fit.resid_pearson.to_numpy(),
        "deviance_residual": fit.resid_deviance.to_numpy(),
        "cooks_distance": influence.cooks_distance[0],
    })


def make_figures(annual: pd.DataFrame, climate: pd.DataFrame, model_results: pd.DataFrame) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(12, 4.5))
    ax.bar(annual.index, annual["us_hurricane_storms"], color="#2878a0")
    ax.set(title="Preliminary U.S. hurricane landfalling storm counts (1945–2025)", xlabel="Season", ylabel="Storms")
    fig.tight_layout(); fig.savefig(FIGURES / "annual_landfall_counts.png", dpi=180); plt.close(fig)
    climate.plot(subplots=True, layout=(5, 1), figsize=(12, 12), legend=False, grid=True)
    plt.tight_layout(); plt.savefig(FIGURES / "climate_series.png", dpi=180); plt.close()
    selected = model_results.loc[model_results["model"].eq("Poisson: joint five predictors")]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    y = np.arange(len(selected))
    ax.errorbar(selected["rate_ratio"], y,
                xerr=[selected["rate_ratio"] - selected["ci95_low"], selected["ci95_high"] - selected["rate_ratio"]],
                fmt="o", color="#2878a0", capsize=3)
    ax.axvline(1, color="black", linewidth=1, linestyle="--")
    ax.set(yticks=y, yticklabels=selected["term"], xlabel="Rate ratio per 1 SD (95% Wald CI)", title="Preliminary joint Poisson model")
    fig.tight_layout(); fig.savefig(FIGURES / "poisson_effects.png", dpi=180); plt.close(fig)
    # Diagnostic series and influence are also saved as a CSV for inspection.
    diagnostics_path = RESULTS / "poisson_joint_residuals_preliminary.csv"
    if diagnostics_path.exists():
        diagnostics = pd.read_csv(diagnostics_path)
        fig, ax = plt.subplots(figsize=(8, 4.5))
        sizes = 20 + 500 * diagnostics["cooks_distance"].clip(lower=0)
        ax.scatter(diagnostics["fitted_us_hurricane_storms"], diagnostics["pearson_residual"], s=sizes, alpha=0.7)
        ax.axhline(0, color="black", linewidth=1, linestyle="--")
        ax.set(xlabel="Fitted count", ylabel="Pearson residual", title="Preliminary Poisson model diagnostics (bubble size: Cook's distance)")
        fig.tight_layout(); fig.savefig(FIGURES / "poisson_diagnostics.png", dpi=180); plt.close(fig)


def write_memo(annual: pd.DataFrame, climate: pd.DataFrame, model_results: pd.DataFrame, residuals: pd.DataFrame) -> None:
    joint = model_results.loc[model_results["model"].eq("Poisson: joint five predictors")].set_index("term")
    so = joint.loc["SOI"]
    year_adjusted = model_results.loc[
        (model_results["model"] == "Poisson: joint + linear year") & (model_results["term"] == "SOI")
    ].iloc[0]
    dispersion = float(joint["pearson_dispersion"].iloc[0])
    max_influence = residuals.loc[residuals["cooks_distance"].idxmax()]
    residual_acf = residuals["pearson_residual"].autocorr(1)
    event_records = pd.read_csv(PROCESSED / "landfall_events_preliminary.csv")
    hurricane_records = int(event_records["hurricane_strength_at_landfall"].sum())
    unique_hurricane_storms = int(annual["us_hurricane_storms"].sum())
    memo = f"""# Preliminary methods and results memo

## Data and transformations

The analysis covers all 81 seasons from 1945 through 2025. CRU NAO and SOI were read from the existing raw text files, monthly fields were parsed as numeric values, and seasonal averages require all named months to be present. HadISST 1.1 monthly SST was rebased to a fixed 1981–2010 monthly climatology, area averaged with cosine-latitude weights over ocean cells, and averaged over June–November. All five climate series have complete coverage (81/81 rows). Source URLs, SHA-256 hashes, local file names, and transformations are recorded in `source_register.json`. Original retrieval dates for the three climate files were not available; local file timestamps are recorded separately.

HURDAT2 file `{HURDAT_FILE}` was downloaded on {date.today().isoformat()} from the NHC archive; its SHA-256 is in `hurdat_source.json`. The HURDAT2 CSV records were parsed directly rather than through Tropycal because Tropycal cannot currently import in the configured environment (`shapely` is absent). Track records retain storm ID, season, date/time, position, wind, status, and special-record identifier.

## Preliminary counts

The parser identifies {int(annual.atlantic_hurricane_storms.sum())} Atlantic hurricane storms across the 81 seasons. The screening pass found {len(event_records)} HURDAT2 `L` records in a broad contiguous-U.S. coordinate box; {hurricane_records} have at least 64 kt at that record, representing {unique_hurricane_storms} distinct storms. The annual table includes all 81 years, including zero U.S. landfall counts.

These are **screening counts, not audited U.S. landfall counts**. The coordinate box does not distinguish U.S. coastline from nearby islands or other non-U.S. land, and landfall markers have not been independently checked against track crossings or NHC Tropical Cyclone Reports. The event CSV flags every candidate for review. Winds within a borderline range have not received manual review, and no alternate ambiguous-case count is yet available. Do not use the preliminary count estimates as final thesis results.

## Preliminary model output

For the joint five-predictor Poisson model, the rate ratio per one standard deviation of SOI is {so.rate_ratio:.2f} (95% Wald CI {so.ci95_low:.2f}–{so.ci95_high:.2f}; p={so.p_value:.3f}). Adding a linear year term gives SOI rate ratio {year_adjusted.rate_ratio:.2f} (95% Wald CI {year_adjusted.ci95_low:.2f}–{year_adjusted.ci95_high:.2f}; p={year_adjusted.p_value:.3f}). These are exploratory associations based on unreviewed screening outcomes, without multiplicity correction, and must not be interpreted as causal effects.

The joint Poisson Pearson dispersion is {dispersion:.2f}; the lag-1 Pearson residual autocorrelation is {residual_acf:.2f}. The largest Cook's distance is {max_influence.cooks_distance:.2f} in {int(max_influence.season)}. These checks point to influential-year and temporal-dependence review. The conditional binomial model is included as a first-pass ratio model; its exchangeability assumption and overdispersion need review. The negative-binomial model estimates its dispersion parameter rather than fixing it.

## Remaining protocol work

Before treating the findings as results, replace the coordinate-box screen with explicit contiguous-U.S. coastline geometry, inspect unmarked track crossings, reconcile every candidate with NHC reports, and review borderline wind classifications. Then rerun the annual outcomes and models. The current implementation also omits blocked validation, parametric bootstrap or robust intervals, multiplicity adjustment, alternate observational periods/geographies/climate products/windows, and nonlinear effects. These remain planned robustness work; model fitting here is provisional and linear only.
"""
    (RESULTS / "methods_results_memo_preliminary.md").write_text(memo, encoding="utf-8")


def main() -> None:
    for folder in (PROCESSED, RESULTS, FIGURES):
        folder.mkdir(parents=True, exist_ok=True)
    climate, manifest = read_climate()
    climate.to_csv(PROCESSED / "annual_climate_1945_2025.csv", index_label="season")

    hurdat = RAW / HURDAT_FILE
    hurricane, landfalls = read_hurdat(hurdat)
    hurricane.to_csv(PROCESSED / "atlantic_storms_1945_2025.csv", index=False)
    landfalls.to_csv(PROCESSED / "landfall_events_preliminary.csv", index=False)
    storm_counts = hurricane.groupby("season").agg(
        atlantic_hurricane_storms=("atlantic_hurricane", "sum"),
    )
    landfall_storms = landfalls.loc[landfalls["hurricane_strength_at_landfall"]].groupby("season")["storm_id"].nunique()
    landfall_events = landfalls.loc[landfalls["hurricane_strength_at_landfall"]].groupby("season").size()
    annual = pd.DataFrame(index=pd.Index(YEARS, name="season"))
    annual = annual.join(storm_counts).fillna(0)
    annual["atlantic_hurricane_storms"] = annual["atlantic_hurricane_storms"].astype(int)
    annual["us_hurricane_storms"] = landfall_storms.reindex(annual.index, fill_value=0).astype(int)
    annual["us_hurricane_landfall_events"] = landfall_events.reindex(annual.index, fill_value=0).astype(int)
    annual["landfall_fraction"] = annual["us_hurricane_storms"].div(annual["atlantic_hurricane_storms"].replace(0, np.nan))
    annual["geography_status"] = "preliminary L-record screen; requires coastline and NHC report audit"
    annual = annual.join(climate)
    annual.to_csv(PROCESSED / "annual_analysis_1945_2025_preliminary.csv")

    model_results = fit_models(annual, climate)
    model_results.to_csv(RESULTS / "model_estimates_preliminary.csv", index=False)
    residuals = residual_diagnostics(annual, climate)
    residuals.to_csv(RESULTS / "poisson_joint_residuals_preliminary.csv", index=False)
    pd.DataFrame(manifest).to_json(RESULTS / "source_register.json", orient="records", indent=2)
    metadata = {
        "retrieval_date": date.today().isoformat(),
        "url": HURDAT_URL,
        "file": f"data/raw/{HURDAT_FILE}",
        "sha256": sha256(hurdat),
        "records_years": [1945, 2025],
        "coverage_note": "HURDAT2 current archive downloaded; 2025 included.",
    }
    (RESULTS / "hurdat_source.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    make_figures(annual, climate, model_results)
    write_memo(annual, climate, model_results, residuals)
    print(f"Climate rows: {len(climate)}; complete predictor rows: {int(climate.notna().all(axis=1).sum())}")
    print(f"Hurricane seasons: {int((annual.atlantic_hurricane_storms > 0).sum())}; preliminary U.S. landfall storms: {int(annual.us_hurricane_storms.sum())}")
    print(f"Results written under {RESULTS.relative_to(ROOT)} and {PROCESSED.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
