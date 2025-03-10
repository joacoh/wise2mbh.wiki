## Contents

1. <a href="#Package">Package and Functions</a>
1. <a href="#Public">Public Pipeline</a>
1. <a href="#Internal">Internal Pipeline</a>

<a name='Package'/>

## Package and Functions

This project started as a simple approach to a scaling relation, using famous Python packages as `numpy`, `scipy`, `astropy`, `pandas` and `astroquery`, which already handle all the classes/objects needed, so there was no need to create new classes/objects. WISE2MBH pipeline works thanks to its package, and its package is composed of `wise2mbh.wise2mbh`, `wise2mbh.query` and `wise2mbh.kcorrections`. The first is the main package, including all necesary functions for the pipeline. The second include some functions needed to create samples in the right format to use the pipeline, for more info, please go to the tutorials. The third cannot be used by the user directly, and only through `wise2mbh.wise2mbh`, wich uses it to load k-correction tables into memory.

### wise2mbh.wise2mbh functions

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

---