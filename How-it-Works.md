## Contents

1. <a href="#Package">Package and Functions</a>
1. <a href="#Public">Public Pipeline</a>
1. <a href="#Internal">Internal Pipeline</a>

<a name='Package'/>

## Package and Functions

This project started as a simple approach to a scaling relation, using famous Python packages as `numpy`, `scipy`, `astropy`, `pandas` and `astroquery`, which already handle all the classes/objects needed, so there was no need to create new classes/objects. WISE2MBH pipeline works thanks to its package, and its package is composed of `wise2mbh.wise2mbh`, `wise2mbh.query` and `wise2mbh.kcorrections`. The first is the main package, including all necesary functions for the pipeline. The second include some functions needed to create samples in the right format to use the pipeline, for more info, please go to the tutorials. The third cannot be used by the user directly, and only through `wise2mbh.wise2mbh`, wich uses it to load k-correction tables into memory.

### wise2mbh.wise2mbh functions

---

#### Preamble

```python
import numpy as np 
from scipy.special import logit
from astropy.cosmology import Planck18 as cosmo
from numpy.random import default_rng
from wise2mbh.kcorrections import ekcorr, skcorr, lkcorr
rng = default_rng()

mc_size = 1000
```

The package relies on several external libraries and internal functions to perform calculations related to galaxy properties and black hole masses. Below is an overview of the key dependencies:

- **NumPy (`numpy`)**: Provides array operations and numerical computations.
- **SciPy (`scipy.special.logit`)**: Used for logistic transformation calculations.
- **Astropy (`astropy.cosmology.Planck18`)**: Defines the cosmological model used in distance and redshift calculations.
- **NumPy Random Generator (`numpy.random.default_rng`)**: Ensures reproducibility in Monte Carlo simulations.
- **K-corrections (`wise2mbh.kcorrections`)**: Includes functions (`ekcorr`, `skcorr`, `lkcorr`) to load K-correction tables.

#### Global Parameters

- **`mc_size = 1000`**: Specifies the default number of Monte Carlo iterations for uncertainty estimation.

#### Functions

## `kcorr_table`

<details>
  <summary><b>Show more</b></summary>

### Description
Retrieves the K-correction look-up table from **Jarrett+2023** for a set of WISE colors (`W1`, `W1W2`, `W1W3`, `W3W4`, `W2W3`). The function allows selecting different morphological types.

### Parameters
- **`morphtype`** (*str*, optional)  
  The morphological type of the table to use. Supported values:  
  - `'E'` (default): Elliptical galaxies  
  - `'S'`: Spiral galaxies  
  - `'L'`: Late-type galaxies  

### Returns
- **`table`** (*pandas.DataFrame*)  
  A lookup table for K-corrections based on the selected morphological type.
</details>

## `param_montecarlo`

<details>
  <summary><b>Show more</b></summary>

### Description
Generates a Monte Carlo sample of a parameter using a normal distribution. This is useful for error propagation or applying scatter to a given parameter.

### Parameters
- **`nominal`** (*float*, optional)  
  The central value of the parameter. If modeling scatter, set this to `0`. Default is `0`.  

- **`std`** (*float*, optional)  
  The standard deviation of the parameter. If modeling scatter, this represents the scatter itself. Default is `1`.  

- **`n`** (*int*, optional)  
  The size of the random distribution. Default is `mc_size` (1000).  

### Returns
- **`param`** (*numpy.ndarray*)  
  A normal random distribution of size `n`, centered at `nominal` with a standard deviation of `std`.  

</details>


