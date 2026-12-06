[[images/logo.png]]

> **Current version:** `v2.0.2` (Python >= 3.9)

1. [What Is WISE2MBH?](#what-is-wise2mbh)
2. [What WISE2MBH Does](#what-wise2mbh-does)
3. [What Problem Does WISE2MBH Solve?](#what-problem-does-wise2mbh-solve)
4. [Documentation](#documentation)
5. [Citation](#citation)

---

## What Is WISE2MBH?

In astronomy, you often need an estimate of the mass of a supermassive black hole (SMBH). In most cases, this estimate **needs** to be independently derived, i.e., not calculated with the same data or procedures you are using in your own analysis. The challenge is deciding which estimator to trust and whether it can be applied consistently across a wide variety of galaxies.

**WISE2MBH** is a Python package and pipeline that uses infrared photometric data from the *Wide-field Infrared Survey Explorer* (WISE) to estimate SMBH masses ($M_{\text{BH}}$) alongside host galaxy properties such as star formation rate (SFR), total stellar mass ($M_\star$), morphological Hubble T-type, and bulge-to-total ratio ($B/T$). It is built on well-calibrated galaxy scaling relations: starting from WISE photometry, the pipeline estimates the total stellar mass of a galaxy, scales it to the bulge mass, and finally derives $M_{\text{BH}}$ with full Monte Carlo error propagation.

---

## What WISE2MBH Does

[[images/diagram.png]]

The WISE2MBH pipeline processes an AllWISE catalogue in the following order:

1. **Validate & depure** the input sample (remove invalid redshifts and null WISE photometry).
2. **Classify** objects into regular galaxies or AGN/QSO-contaminated sources (using NED object types and WISE colour cuts).
3. **Estimate star formation rate (SFR)** from observed W3 magnitude and W2−W3 colour.
4. **Calculate K-corrections** for W1 flux, W1−W2, and W2−W3 colours using Jarrett+2023 lookup tables.
5. **Estimate total stellar mass ($\log M_\star$)** from K-corrected W1 absolute magnitude and clipped W1−W2 colour.
6. **Compute AGN contamination fraction** for AGN/QSO-flagged sources.
7. **Estimate morphological type (T-type)** from K-corrected W2−W3 colour (when not already provided in the input catalogue).
8. **Obtain the bulge-to-total ratio ($B/T$)** from the T-type and compute the bulge mass.
9. **Estimate SMBH mass ($\log M_{\text{BH}}$)** from the bulge mass using the Schutte+2019 relation and apply an empirical bias compensation.
10. **Assign quality flags (`QF`)** and filter final outliers ($\log M_{\text{BH}} < 5$ or K-corrected $\text{W2}-\text{W3} > 4.4$).

With a sufficiently large volume-limited sample ($> 100\text{ Mpc}$), the resulting masses can also be used to construct a Black Hole Mass Function (BHMF), as presented in the original paper.

---

## What Problem Does WISE2MBH Solve?

Direct dynamical SMBH mass measurements are only available for a few hundred nearby galaxies, while reverberation mapping and single-epoch virial estimators are restricted to active galactic nuclei (AGN) with broad emission lines. For large-scale, all-sky statistical studies—such as building BHMFs, selecting targets for VLBI/EHT observations, or studying galaxy-black hole co-evolution, a uniform, homogeneous, all-sky $M_{\text{BH}}$ estimator is needed.

WISE2MBH solves this by:

* **Leveraging all-sky WISE photometry** (AllWISE) to provide consistent $M_{\text{BH}}$ estimates for both quiescent galaxies and AGN/QSOs.
* **Propagating uncertainties end-to-end** via vectorized Monte Carlo sampling (`mc_size=1000` by default), yielding median values along with 16th and 84th percentile confidence intervals.
* **Flagging AGN contamination and data quality** transparently through a 5-character quality flag (`QF`) and providing both raw (`logMBH`) and AGN-cleaned (`logMBH_AGN_Cleaned`) estimates.
* **Scaling to large catalogues** through chunked processing and built-in multiprocessing (`--workers N`).

---

## Documentation

* **[[How To Use]]** — Installation, input catalogue preparation, CLI and Python API usage, individual function examples, and output column / quality flag reference.
* **[[How it Works]]** — Detailed walkthrough of the algorithm, scaling relations, K-correction tables, and complete API reference for `wise2mbh` v2.0.2.

---

## Citation

If WISE2MBH is useful for your research, please cite **[Hernández-Yévenes et al. (2024), MNRAS, 531, 4503](https://doi.org/10.1093/mnras/stae1372)**:

```bibtex
@ARTICLE{2024MNRAS.531.4503H,
      author = {{Hern{\'a}ndez-Y{\'e}venes}, J. and {Nagar}, N. and {Arratia}, V. and {Jarrett}, T.~H.},
       title = "{WISE2MBH: a scaling-based algorithm for probing supermassive black hole masses through WISE catalogues}",
     journal = {\mnras},
    keywords = {Astrophysics - Astrophysics of Galaxies},
        year = 2024,
       month = jul,
      volume = {531},
      number = {4},
       pages = {4503-4523},
         doi = {10.1093/mnras/stae1372},
archivePrefix = {arXiv},
      eprint = {2405.18336},
primaryClass = {astro-ph.GA},
      adsurl = {https://ui.adsabs.harvard.edu/abs/2024MNRAS.531.4503H}
}
```
