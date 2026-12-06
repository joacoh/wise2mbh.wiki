# How To Use WISE2MBH

This guide covers installing `wise2mbh` (`v2.0.2`), preparing an input catalogue, running the pipeline via the CLI or Python API, calling individual scaling-relation functions, and interpreting the output columns and quality flags.

## Contents

1. [Installation](#installation)
2. [Input Catalogue Format](#input-catalogue-format)
3. [Preparing a Sample (NED & AllWISE Query)](#preparing-a-sample-ned--allwise-query)
4. [Running the Pipeline (CLI)](#running-the-pipeline-cli)
5. [Running the Pipeline (Python API)](#running-the-pipeline-python-api)
6. [Using Individual Functions](#using-individual-functions)
7. [Output Columns & Quality Flags](#output-columns--quality-flags)
8. [Scripts & Notebooks](#scripts--notebooks)
9. [Running Tests](#running-tests)

---

## Installation

`wise2mbh` requires **Python >= 3.9**. Using a dedicated virtual environment is recommended.

```bash
pip install git+https://github.com/joacoh/wise2mbh.git
```

**Core dependencies** (installed automatically):
* `numpy>=1.23`
* `astropy>=5.3.4`
* `scipy>=1.12.0`
* `pandas>=2.2.1`
* `astroquery>=0.4.6`

### Optional & Versioned Installs

```bash
# Install with test dependencies (pytest)
pip install "wise2mbh[test] @ git+https://github.com/joacoh/wise2mbh.git"

# Install a specific release tag (e.g., v2.0.2)
pip install git+https://github.com/joacoh/wise2mbh.git@v2.0.2

# Install the legacy v1.0.1 release (before the v2.0 restructure)
pip install git+https://github.com/joacoh/wise2mbh.git@v1.0.1
```

For local development:

```bash
git clone https://github.com/joacoh/wise2mbh.git
cd wise2mbh
pip install -e ".[test]"
```

---

## Input Catalogue Format

The pipeline reads FITS tables (via `astropy.table.Table.read`). Your input table **must** contain the following 13 required columns (validated automatically by `validate_input()`):

| Column | Description |
|---|---|
| `ONAME` | Object name / identifier |
| `RA` | Right Ascension (degrees) |
| `DEC` | Declination (degrees) |
| `Z` | Redshift (sources with `Z <= 0` are removed during depuring) |
| `T` | Hubble morphological T-type (missing/NaN values are filled with `9876543.0` and estimated from W2−W3) |
| `W1mag`, `W2mag`, `W3mag` | AllWISE Vega magnitudes in W1, W2, and W3 bands |
| `e_W1mag`, `e_W2mag`, `e_W3mag` | Photometric uncertainties in W1, W2, and W3 (nulls are filled with `0`) |
| `qph` | AllWISE photometric quality flag (4-character string, e.g. `"AAAB"`; sources with `X` or `Z` in W1/W2/W3 are removed) |
| `ex` | AllWISE extended source flag (`"4"` or `"5"` triggers the resolved stellar mass calibration for blue W2−W3 sources) |

**Optional column:**
* `NED_TYPE` — NED object classification (e.g., `"G"`, `"QSO"`, `"RadioS"`). If omitted, it is automatically populated with `"Unknown"`.

---

## Preparing a Sample (NED & AllWISE Query)

If you only have a table of object names and coordinates (`ONAME`, `RA`, `DEC`), you can use `wise2mbh.query_ned` and `wise2mbh.xmatch_by_chunk` to fetch redshifts/types from NED and cross-match against AllWISE via VizieR:

```python
from astropy.table import Table
import wise2mbh as wm

# Table with at least ONAME, RA, DEC (in degrees)
sample = Table.read("my_coords.fits")

# 1. Query NED for redshifts (Z) and object types (NED_TYPE)
sample_ned = wm.query_ned(sample, ra_column="RA", dec_column="DEC", radius=3)

# 2. Cross-match against AllWISE (vizier:II/328/allwise) in chunks
sample_allwise = wm.xmatch_by_chunk(sample_ned, ra_column="RA", dec_column="DEC", radius=3)

# Add a placeholder T column if you do not have morphological T-types
sample_allwise["T"] = 9876543.0

sample_allwise.write("formatted_sample.fits", overwrite=True)
```

See also [`scripts/query.py`](https://github.com/joacoh/wise2mbh/blob/main/scripts/query.py) and [`notebooks/inputsamp_tutorial.ipynb`](https://github.com/joacoh/wise2mbh/blob/main/notebooks/inputsamp_tutorial.ipynb).

---

## Running the Pipeline (CLI)

Installing `wise2mbh` registers the `wise2mbh` command-line entry point, which supports both serial and parallel execution:

```bash
# Serial execution (default: saves to AllWISE_sample-w2m.fits)
wise2mbh AllWISE_sample.fits

# Specify output path
wise2mbh AllWISE_sample.fits -o output.fits

# Parallel execution with 8 workers
wise2mbh AllWISE_sample.fits -o output.fits --workers 8

# Save output as CSV and customize MC / chunk sizes
wise2mbh AllWISE_sample.fits -o output.csv --csv --mc-size 2000 --chunk-size 500 --workers 4
```

### CLI Options

| Flag | Default | Description |
|---|---|---|
| `input` | *(required)* | Path to the input FITS catalogue |
| `-o`, `--output` | `<input>-w2m.fits` | Output file path |
| `--mc-size` | `1000` | Number of Monte Carlo samples per source |
| `--chunk-size` | `400` | Number of rows processed per chunk |
| `--workers` | `1` | Number of parallel workers (`1` = serial, `> 1` = multiprocessing) |
| `--csv` | `False` | Save output as CSV instead of FITS |

---

## Running the Pipeline (Python API)

You can invoke the serial or parallel pipeline directly from Python:

```python
from wise2mbh import run_pipeline, run_parallel_pipeline

# Serial
result = run_pipeline(
    "AllWISE_sample.fits",
    output_path="output.fits",
    mc_size=1000,
    chunk_size=400,
    save_csv=False,
    log_level="INFO",
)

# Parallel (n_workers=None defaults to CPU count - 1)
result_mp = run_parallel_pipeline(
    "AllWISE_sample.fits",
    output_path="output_mp.fits",
    mc_size=1000,
    chunk_size=400,
    n_workers=8,
    save_csv=False,
    log_level="INFO",
)
```

Both functions return an `astropy.table.Table` containing the input columns plus all derived WISE2MBH columns, and automatically write the result to `output_path`.

---

## Using Individual Functions

All core scaling-relation and helper functions are exported at the top level of `wise2mbh`:

```python
import numpy as np
from wise2mbh import (
    wise_to_logsm,
    w2w3_to_morph,
    morph_to_bulge_ratio,
    bulge_to_mbh,
    comp_mbh,
    w3_to_SFR,
    kcorr_table,
    get_correction_factor,
)

# 1. Total stellar mass from W1 absolute magnitude and W1-W2 colour
log_sm = wise_to_logsm(w1abs=np.array([-23.5]), w1w2=np.array([0.25]), resolved=False)

# 2. Hubble T-type from K-corrected W2-W3 colour
t_type = w2w3_to_morph(np.array([2.5]), mc=False)

# 3. Bulge-to-total ratio (B/T) from T-type
bt = morph_to_bulge_ratio(t_type)

# 4. Bulge mass -> SMBH mass (Schutte+2019) with Monte Carlo scatter
log_bm = log_sm + np.log10(bt)
log_mbh_mc = bulge_to_mbh(log_bm, mc=True, n=1000)
log_mbh_comp = comp_mbh(log_mbh_mc)
print("Median log(M_BH / M_sun):", np.median(log_mbh_comp))

# 5. Star formation rate from W3 magnitude, W2-W3 colour, and redshift
log_sfr = w3_to_SFR(w3=np.array([6.0]), w2w3=np.array([2.5]), z=np.array([0.1]))

# 6. K-correction lookup (Jarrett+2023: 'E', 'L', or 'S')
e_tbl = kcorr_table("E")
k_w2w3 = get_correction_factor(e_tbl, redshift=0.1, correction_factor="W2-W3")
```

---

## Output Columns & Quality Flags

### Derived Columns

| Column(s) | Description |
|---|---|
| `W1-W2_obs`, `W2-W3_obs` | Observed WISE colours |
| `logSFR`, `low_logSFR`, `high_logSFR` | Median, 16th, and 84th percentile $\log(\text{SFR} / M_\odot\text{ yr}^{-1})$ |
| `SFR_Alert` | `0`: normal galaxy ($z \le 0.5$); `1`: AGN/QSO-contaminated (ULIRG relation used); `2`: $z > 0.5$ |
| `K_QUALITY` | `0`: optimal ($z < 0.5$, uncontaminated); `1`: suboptimal ($0.5 \le z \le 3$, uncontaminated); `2`: not K-corrected ($z > 3$ or AGN/QSO) |
| `W1-W2_kcor_f`, `W2-W3_kcor_f` | K-correction factors applied to W1−W2 and W2−W3 |
| `W1-W2_kcor`, `W2-W3_kcor` | Median K-corrected WISE colours |
| `W1_abs` | Median K-corrected W1 absolute Vega magnitude |
| `W1-W2_clipped` | Median K-corrected W1−W2 colour clipped to $[-0.2, 0.6]$ |
| `prior_logSM`, `prior_logSMres` | Unresolved and resolved stellar mass estimates ($\log M_\star / M_\odot$) |
| `logSM` | Adopted median total stellar mass ($\log M_\star / M_\odot$) |
| `AGN_FRACTION` | Stellar mass retention fraction (`1.0` for regular galaxies; $0.12 - 0.26 \log_{10}(\text{W1}-\text{W2})$ for AGN/QSO) |
| `T_USED` | Morphological T-type used (`-99` for AGN/QSO upper-limit sources) |
| `T_QUALITY` | `0`: input `T` used; `1`: estimated from W2−W3; `2`: AGN/QSO (no T-type used, $B/T = 1$) |
| `BT` | Adopted bulge-to-total ratio ($B/T$) |
| `logMBH`, `low_logMBH`, `high_logMBH` | Median, 16th, and 84th percentile compensated $\log(M_{\text{BH}} / M_\odot)$ |
| `logMBH_AGN_Cleaned`, `low_logMBH_AGN_Cleaned`, `high_logMBH_AGN_Cleaned` | Same as above, after applying `AGN_FRACTION` to the bulge mass |
| `MBHWISEUPLIM` | `0`: regular galaxy estimate; `1`: AGN/QSO-contaminated upper limit |
| `QF` | Combined 5-part quality flag string (see below) |

> **Note:** Missing numeric sentinel values use `NO_DATA = 9876543.0`.

### Quality Flag (`QF`) Format

`QF` concatenates five pieces of information: `<qph_W1W2W3><ex><MBHWISEUPLIM><K_QUALITY><T_QUALITY>`

For example, `AAA0001` means:
* `AAA` — AllWISE `qph` for W1, W2, W3 (excluding W4)
* `0` — AllWISE extended source flag (`ex`)
* `0` — `MBHWISEUPLIM` (`0` = galaxy estimate, `1` = AGN/QSO upper limit)
* `0` — `K_QUALITY` (`0` = optimal, `1` = suboptimal, `2` = no K-correction)
* `1` — `T_QUALITY` (`0` = input T-type, `1` = W2−W3 T-type, `2` = AGN/QSO)

---

## Scripts & Notebooks

| Resource | Path |
|---|---|
| Serial pipeline wrapper | [`scripts/pipeline.py`](https://github.com/joacoh/wise2mbh/blob/main/scripts/pipeline.py) |
| Parallel pipeline wrapper | [`scripts/pipeline-mp.py`](https://github.com/joacoh/wise2mbh/blob/main/scripts/pipeline-mp.py) |
| Sample creator script | [`scripts/query.py`](https://github.com/joacoh/wise2mbh/blob/main/scripts/query.py) |
| Pipeline tutorial notebook | [`notebooks/pipeline_tutorial.ipynb`](https://github.com/joacoh/wise2mbh/blob/main/notebooks/pipeline_tutorial.ipynb) |
| Input sample tutorial notebook | [`notebooks/inputsamp_tutorial.ipynb`](https://github.com/joacoh/wise2mbh/blob/main/notebooks/inputsamp_tutorial.ipynb) |

---

## Running Tests

The test suite includes 64 unit and integration tests covering all core functions and serial/parallel pipeline parity:

```bash
pip install -e ".[test]"
pytest tests/ -v
```
