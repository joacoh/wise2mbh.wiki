# How WISE2MBH Works

This page describes the architecture, scientific algorithm, and API reference for **WISE2MBH `v2.0.2`**.

## Contents

1. [Package Architecture](#package-architecture)
2. [Pipeline Algorithm](#pipeline-algorithm)
   - [1. Input Validation & Depuring](#1-input-validation--depuring)
   - [2. Monte Carlo Sampling & Initial Colour Cut](#2-monte-carlo-sampling--initial-colour-cut)
   - [3. AGN/QSO Classification](#3-agnqso-classification)
   - [4. Star Formation Rate (SFR)](#4-star-formation-rate-sfr)
   - [5. K-Corrections & W1 Absolute Magnitude](#5-k-corrections--w1-absolute-magnitude)
   - [6. Total Stellar Mass](#6-total-stellar-mass)
   - [7. AGN Contamination Fraction](#7-agn-contamination-fraction)
   - [8. Morphological T-Type](#8-morphological-t-type)
   - [9. Bulge-to-Total Ratio, Bulge Mass & SMBH Mass](#9-bulge-to-total-ratio-bulge-mass--smbh-mass)
   - [10. Quality Flags & Final Outlier Removal](#10-quality-flags--final-outlier-removal)
3. [API Reference: Core Functions (`wise2mbh.wise2mbh`)](#api-reference-core-functions-wise2mbhwise2mbh)
4. [API Reference: Pipeline (`wise2mbh.pipeline`)](#api-reference-pipeline-wise2mbhpipeline)
5. [API Reference: Query Tools (`wise2mbh.query`)](#api-reference-query-tools-wise2mbhquery)
6. [K-Correction Lookup Tables (`wise2mbh.kcorrections`)](#k-correction-lookup-tables-wise2mbhkcorrections)

---

## Package Architecture

In `v2.0.x`, WISE2MBH is structured as a standard PEP 621 Python package (`pyproject.toml`) using **Planck18** cosmology (`astropy.cosmology.Planck18`) and `numpy.random.default_rng()`:

```text
wise2mbh/
├── __init__.py          # Top-level exports and __version__ ("2.0.2")
├── wise2mbh.py          # Core scaling relations, MC utilities, and cosmology helpers
├── pipeline.py          # Shared serial/parallel pipeline engine + `wise2mbh` CLI entry point
├── query/
│   └── __init__.py      # NED (`query_ned`) and VizieR AllWISE (`xmatch_by_chunk`) query helpers
└── kcorrections/
    ├── __init__.py      # Loads Jarrett+2023 .tbl files via `importlib.resources`
    ├── E.kcorrection_fw1_w1w2_w1w3.tbl
    ├── S0.kcorrection_fw1_w1w2_w1w3.tbl
    └── Sb.kcorrection_fw1_w1w2_w1w3.tbl
```

Both `scripts/pipeline.py` and `scripts/pipeline-mp.py` are thin wrappers around `wise2mbh.pipeline.run_pipeline` and `wise2mbh.pipeline.run_parallel_pipeline`, which are also unified under the `wise2mbh` CLI (`--workers N`).

---

## Pipeline Algorithm

The pipeline processes the input catalogue in chunks (`chunk_size=400` by default) using `process_chunk()`. Each chunk runs through the following stages:

### 1. Input Validation & Depuring

* `validate_input()` verifies that all 13 required columns (`ONAME`, `RA`, `DEC`, `Z`, `T`, `W1mag`, `W2mag`, `W3mag`, `e_W1mag`, `e_W2mag`, `e_W3mag`, `qph`, `ex`) are present.
* `depure_sample()` filters out sources with `Z <= 0` or with `X` / `Z` in the first three characters of `qph` (W1, W2, W3).
* Adds an `INTERNAL_ID` index for chunk reassembly.
* Preserves existing `NED_TYPE` and `T` values, filling only missing/masked/NaN entries with `"Unknown"` and `NO_DATA = 9876543.0`, respectively.
* Fills masked/null entries in `e_W1mag`, `e_W2mag`, `e_W3mag` with `0`.

### 2. Monte Carlo Sampling & Initial Colour Cut

* Observed colours `W1-W2_obs` and `W2-W3_obs` are computed.
* Vectorized Monte Carlo arrays of shape `(M, mc_size)` are generated for `W1mag`, `W2mag`, and `W3mag` using `array_montecarlo()`.
* Sources with `W2-W3_obs > 4.4` are rejected immediately.

### 3. AGN/QSO Classification

A source is flagged as AGN/QSO-contaminated (`cont_cond`) if **any** of the following hold:
* `NED_TYPE` is `"RadioS"` or `"QSO"`
* `W1-W2_obs > 0.8` and `W2-W3_obs < 2.2`
* `W1-W2_obs > 0.05 * (W2-W3_obs) + 0.38` and `2.2 <= W2-W3_obs <= 4.4`

Sources are then partitioned into three K-correction regimes:
* **Optimal (`K_QUALITY = 0`)**: `Z < 0.5` and uncontaminated
* **Suboptimal (`K_QUALITY = 1`)**: `0.5 <= Z <= 3` and uncontaminated
* **Not K-corrected (`K_QUALITY = 2`)**: `Z > 3` or contaminated

### 4. Star Formation Rate (SFR)

* `w3_to_SFR()` computes $\log \text{SFR}$ from W3 magnitude, observed W2−W3 colour, and redshift using the Wright+2010 W2−W3 colour correction and the **Cluver+2017** calibration with Monte Carlo scatter (`mc=True`).
* Uncontaminated galaxies use the standard relation ($\log \text{SFR} = 0.889 \log(\nu L_\nu / L_\odot) - 7.76$).
* Contaminated sources (`cont_cond`) use the ULIRG/AGN relation ($\log \text{SFR} = 1.43 \log(\nu L_\nu / L_\odot) - 13.17$).
* Records median `logSFR`, 16th/84th percentiles (`low_logSFR`, `high_logSFR`), and `SFR_Alert` (`0` normal, `1` AGN/QSO, `2` $z > 0.5$).

### 5. K-Corrections & W1 Absolute Magnitude

* For optimal and suboptimal sources, K-corrections (`W1-W2`, `W2-W3`, and W1 flux factor `f1`) are interpolated from the **Jarrett+2023** lookup tables (`ekcorr`, `lkcorr`, `skcorr`) via `get_correction_factor()`:
  * `T <= -3`: Elliptical (`E`)
  * `-3 < T <= 0`: Lenticular (`L` / `S0`)
  * `T > 0` (and `T != NO_DATA`): Spiral (`S` / `Sb`)
  * `T == NO_DATA`: `E` if $\text{W2}-\text{W3} \le -2.5(\log_{10}(31.674 / 171.787) + 0.1) \approx 1.59$, else `S`
* For `K_QUALITY = 2` sources, colour K-corrections are set to `0` and `f1 = 1`.
* K-corrected W1 flux is converted to Vega magnitude and then to W1 absolute magnitude `W1_abs` using `distance_modulus_z(z)`.

### 6. Total Stellar Mass

* K-corrected W1−W2 MC distributions are clipped to $[-0.2, 0.6]$ using vectorized `clipping_dist()`.
* `wise_to_logsm()` computes $\log M_\star$ using the **Cluver+2014 / Willmer+2018** mass-to-light relation ($M_{\odot,\text{W1}} = 3.26$):
  * Unresolved (`resolved=False`): $\log(M_\star / L_{\text{W1}}) = -1.96\,(\text{W1}-\text{W2}) - 0.03$
  * Resolved (`resolved=True`): $\log(M_\star / L_{\text{W1}}) = -2.54\,(\text{W1}-\text{W2}) - 0.17$
* Sources with `ex` in `{"4", "5"}` and blue K-corrected `W2-W3` (`< w2w3_limit`) adopt the resolved calibration.
* Sources outside $6.5 \le \log M_\star \le 13$ are filtered out.

### 7. AGN Contamination Fraction

* For regular galaxies, `AGN_FRACTION = 1.0`.
* For AGN/QSO-contaminated sources, `W1-W2_obs` is clipped to $[0.5, 1.2]$ and `AGN_FRACTION` is computed as $0.12 - 0.26 \log_{10}(\text{W1}-\text{W2})$ (Hernández-Yévenes+in prep).

### 8. Morphological T-Type

* For regular galaxies with valid input `T` in $[-5, 8]$, the input `T` is used (`T_QUALITY = 0`).
* For regular galaxies missing `T` or outside $[-5, 8]$, `w2w3_to_morph()` estimates T-type from K-corrected W2−W3 using the Jarrett+2023 logit S-curve, clamped to $[-5, 8]$ (`T_QUALITY = 1`).
* For AGN/QSO sources, `T_USED = -99` and `T_QUALITY = 2`.

### 9. Bulge-to-Total Ratio, Bulge Mass & SMBH Mass

* Regular galaxies convert `T_USED` to $B/T$ via `morph_to_bulge_ratio()`; AGN/QSO sources assume $B/T = 1$ (upper limit).
* Bulge mass: $\log M_{\text{bulge}} = \log M_\star + \log_{10}(B/T)$.
* AGN-cleaned bulge mass: $\log M_{\text{bulge,cleaned}} = \log M_{\text{bulge}} + \log_{10}(\text{AGN\_FRACTION})$.
* `bulge_to_mbh(..., mc=True)` applies the **Schutte+2019** relation with parameter uncertainties and $0.68\text{ dex}$ intrinsic scatter:
  $$\log(M_{\text{BH}}/M_\odot) = 1.24\,(\log M_{\text{bulge}} - 11) + 8.8$$
* `comp_mbh()` applies the empirical bias compensation ($\Delta \log M_{\text{BH}} = -0.10378699 \log M_{\text{BH}} + 0.98153064$).
* Median and 16th/84th percentiles are stored in `logMBH`, `low_logMBH`, `high_logMBH` and `logMBH_AGN_Cleaned`, `low_logMBH_AGN_Cleaned`, `high_logMBH_AGN_Cleaned`.

### 10. Quality Flags & Final Outlier Removal

* `MBHWISEUPLIM` is `1` for AGN/QSO-contaminated sources and `0` otherwise.
* `QF` concatenates `<qph_W1W2W3><ex><MBHWISEUPLIM><K_QUALITY><T_QUALITY>`.
* Final filter removes sources with `logMBH < 5` or `W2-W3_kcor > 4.4`.

---

## API Reference: Core Functions (`wise2mbh.wise2mbh`)

All functions below are importable directly from `wise2mbh`:

| Function | Signature | Description |
|---|---|---|
| `kcorr_table` | `kcorr_table(morphtype: str = "E")` | Returns the Jarrett+2023 K-correction `DataFrame` (`'E'`, `'L'`, or `'S'`). |
| `get_correction_factor` | `get_correction_factor(lookup_table, redshift, correction_factor="W2-W3")` | Linearly interpolates a K-correction column (`'W1-W2'`, `'W2-W3'`, `'f1'`, etc.) at scalar or array `redshift`. |
| `param_montecarlo` | `param_montecarlo(nominal=0, std=1, n=1000)` | Draws `n` normal samples $\mathcal{N}(\text{nominal}, \text{std}^2)$. |
| `array_montecarlo` | `array_montecarlo(nominal, std, n=1000)` | Vectorized `(M, n)` normal MC array for length-`M` nominal/std arrays. |
| `clipping_dist` | `clipping_dist(array, tresh, val=0.01, greater_than=True)` | Vectorized shift-clipping of `(M, n)` colour distributions to threshold `tresh`. |
| `distance_modulus_z` | `distance_modulus_z(z)` | Distance modulus $\mu$ from redshift `z` (Planck18). |
| `lumdist_z` | `lumdist_z(z)` | Luminosity distance in Mpc from redshift `z` (Planck18). |
| `distance_modulus_dist` | `distance_modulus_dist(dist)` | Distance modulus $\mu$ from distance `dist` in Mpc. |
| `w1w2_treshold_qso` | `w1w2_treshold_qso(w2w3)` | Boxy AGN region W1−W2 threshold: `0.05 * w2w3 + 0.38`. |
| `w3_to_SFR` | `w3_to_SFR(w3, w2w3, z, ulirgs=False, mc=False, n=1000)` | Cluver+2017 $\log \text{SFR}$ from W3 magnitude, W2−W3 colour, and redshift. Supports 1D and 2D MC inputs. |
| `wise_to_logsm` | `wise_to_logsm(w1abs, w1w2, resolved=False)` | Cluver+2014 / Willmer+2018 $\log M_\star$ from W1 absolute magnitude and W1−W2 colour. |
| `agn_fraction` | `agn_fraction(w1w2)` | Stellar mass retention fraction $0.12 - 0.26 \log_{10}(\text{W1}-\text{W2})$ for AGN/QSO sources. |
| `w2w3_to_morph` | `w2w3_to_morph(color, mc=False, n=1000)` | Jarrett+2023 logit S-curve converting W2−W3 colour to Hubble T-type in $[-5, 8]$. |
| `morph_to_bulge_ratio` | `morph_to_bulge_ratio(t_value)` | Converts Hubble T-type to bulge-to-total ratio $B/T \le 1$. |
| `bulge_to_mbh` | `bulge_to_mbh(bulgemass, mc=False, n=1000)` | Schutte+2019 $\log M_{\text{BH}}$ from $\log M_{\text{bulge}}$. Supports 1D and 2D MC inputs. |
| `comp_mbh` | `comp_mbh(mbh)` | Applies empirical bias compensation to $\log M_{\text{BH}}$. |
| `drop_irregulars` | `drop_irregulars(strings)` | Tutorial helper: boolean mask excluding irregular morphology strings. |
| `keep_first_and_non_capitals` | `keep_first_and_non_capitals(strings)` | Tutorial helper: normalizes morphology notation strings. |

---

## API Reference: Pipeline (`wise2mbh.pipeline`)

* `validate_input(table: Table) -> None` — Raises `ValueError` if any of `REQUIRED_COLUMNS` is missing.
* `depure_sample(input_sample: Table) -> Table` — Cleans invalid redshifts / photometry and prepares tracking columns.
* `process_chunk(input_sample: Table, start: int, end: int, mc_size: int = 1000) -> Table` — Runs the full algorithm on rows `[start:end]`.
* `run_pipeline(input_path, output_path=None, mc_size=1000, chunk_size=400, save_csv=False, log_level="INFO") -> Table` — Runs the serial pipeline and writes the output table.
* `run_parallel_pipeline(input_path, output_path=None, mc_size=1000, chunk_size=400, n_workers=None, save_csv=False, log_level="INFO") -> Table` — Runs the pipeline in parallel via `multiprocessing.Pool`.
* `main()` — Entry point for the `wise2mbh` CLI command.

---

## API Reference: Query Tools (`wise2mbh.query`)

* `query_ned(input_table, ra_column="RA", dec_column="DEC", radius=3, equinox="J2000.0", chunk=400, sleep_time=0.2) -> Table`
  Queries NED around each coordinate (`radius` in arcsec) and populates `Z` and `NED_TYPE` (normalised to `"G"`, `"QSO"`, `"RadioS"`, or `"Unknown"`).
* `xmatch_by_chunk(input_table, ra_column="RA", dec_column="DEC", radius=3, chunk=400, sleep_time=0.2, catalog="vizier:II/328/allwise") -> Table`
  Cross-matches `input_table` against AllWISE (or another VizieR catalogue) in chunks via `astroquery.xmatch.XMatch`.

---

## K-Correction Lookup Tables (`wise2mbh.kcorrections`)

The package bundles three whitespace-separated `.tbl` files produced by **T. H. Jarrett** ([Jarrett et al. 2023, ApJ](https://iopscience.iop.org/article/10.3847/1538-4357/acb68f/meta)), loaded at import time via `importlib.resources`:

* `ekcorr` — `E.kcorrection_fw1_w1w2_w1w3.tbl` (Elliptical)
* `lkcorr` — `S0.kcorrection_fw1_w1w2_w1w3.tbl` (Lenticular / S0)
* `skcorr` — `Sb.kcorrection_fw1_w1w2_w1w3.tbl` (Spiral / Sb)

If you only use these lookup tables, please cite Jarrett et al. (2023).
