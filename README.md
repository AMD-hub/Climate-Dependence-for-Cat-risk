# Climate Dependence for Catastrophe Risk

An exploratory analysis of historical Atlantic hurricane activity and selected climate indicators. The project examines annual hurricane frequency and average hurricane destructive potential (HDP) alongside sea-surface temperature (SST), the Southern Oscillation Index (SOI), and the North Atlantic Oscillation (NAO).

## Analysis

The main analysis is in [`scripts/notebook.ipynb`](scripts/notebook.ipynb) and covers the 1945-2025 Atlantic hurricane seasons. It includes:

- Annual hurricane counts and average HDP summaries, with descriptive comparisons to climate indicators.
- A Poisson generalized linear model (GLM) for hurricane counts, using a log link and HAC standard errors.
- A Gaussian GLM for log-transformed average HDP, also using HAC standard errors.
- Model diagnostics, including residual plots and checks for dispersion and serial dependence.

HDP is the hurricane destruction-potential measure provided by the HURDAT2 parser used in the notebook. Seasons without hurricanes have an average HDP of zero and are omitted from the log-scale severity model.

## Data

The notebook uses the following source datasets:

| Dataset | Source |
| --- | --- |
| Atlantic hurricane tracks and seasonal statistics (HURDAT2) | [NOAA National Hurricane Center](https://www.nhc.noaa.gov/data/hurdat/hurdat2-1851-2025-092326.txt) |
| Sea-surface temperature (HadISST) | [UK Met Office HadISST](https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz) |
| North Atlantic Oscillation (NAO) | [UEA CRU NAO data](https://crudata.uea.ac.uk/cru/data/nao/nao_3dp.dat) |
| Southern Oscillation Index (SOI) | [UEA CRU SOI data](https://crudata.uea.ac.uk/cru/data/soi/soi_3dp.dat) |

Source data are stored in `data/raw/`, and prepared annual datasets are stored in `data/processed/`. The notebook expects the prepared CSV files in the latter directory. SST is summarized over selected Atlantic and tropical regions; the notebook also derives seasonal climate summaries and SST anomalies.

The variable selection is informed by Villarini, G., Vecchi, G. A., & Smith, J. A. (2012). See the notebook for the analysis details and model specifications.

## Repository structure

```text
data/
  raw/          Source hurricane and climate data
  processed/    Prepared annual and climate-index datasets
figures/        Generated time-series and model-diagnostic figures
scripts/
  helpers.py    Reusable data and plotting helpers
  notebook.ipynb Main analysis
pyproject.toml  Project metadata and dependencies
uv.lock         Locked dependency versions
```

## Getting started

The project requires Python 3.15 or later, as declared in `pyproject.toml`, and uses [uv](https://docs.astral.sh/uv/) to manage its environment and dependencies. Install uv using its [official installation instructions](https://docs.astral.sh/uv/getting-started/installation/), then run these commands from the project root:

```powershell
uv python install 3.15
uv sync
```s

Open `scripts/notebook.ipynb` in VS Code (with the Jupyter extension) or JupyterLab, and select the project environment created by uv as the notebook kernel. Run the notebook from the project root so its relative data paths resolve correctly.

## Outputs

The `figures/` directory contains saved plots comparing hurricane counts and average HDP with climate indices, as well as GLM residual diagnostics. The notebook writes additional intermediate or prepared datasets under `data/processed/`.
