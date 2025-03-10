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

```python
def kcorr_table(morphtype='E'):
    table = ekcorr
    if morphtype=='S':
        table = skcorr
    elif morphtype=='L':
        table = lkcorr
    return table
```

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

```python
def param_montecarlo(nominal=0, std=1, n=mc_size):
    param = nominal + std*rng.standard_normal(n)
    return param
```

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

## `array_montecarlo`

```python
def array_montecarlo(nominal, std, n=mc_size):
    to_append = []
    for i,j in zip(nominal,std):
        true_hist = i + j*rng.standard_normal(n)
        to_append.append(true_hist.tolist())

    array_mc = np.array(to_append)
    return array_mc
```

<details>
  <summary><b>Show more</b></summary>

### Description
Generates a Monte Carlo simulation for an **array of quantities**, where each quantity is represented by a normal distribution with a specified mean and standard deviation. This is useful for uncertainty propagation across multiple parameters.

### Parameters
- **`nominal`** (*numpy.ndarray*)  
  An array of mean values for the quantities.  

- **`std`** (*numpy.ndarray*)  
  An array of standard deviations (errors) corresponding to each quantity.  

- **`n`** (*int*, optional)  
  The number of Monte Carlo samples per quantity. Default is `mc_size` (1000).  

### Returns
- **`array_mc`** (*numpy.ndarray*)  
  A **MxN** array where:  
  - Each **row** corresponds to a different quantity.  
  - Each **column** represents one Monte Carlo sample.  
  - Values are drawn from a normal distribution with the specified `nominal` (mean) and `std` (standard deviation).  

</details>

## `clipping_dist`

```python
def clipping_dist(array, tresh, val=0.01, greater_than=True):
    mean = np.mean(array, axis=1)
    new_array = np.copy(array)
    for i, m in zip(np.arange(np.shape(array)[0]), mean):
        if greater_than:
            while m > tresh:
                new_array[i,:] -= val
                m = np.mean(new_array[i,:])
        else:
            while m < tresh:
                new_array[i,:] += val
                m = np.mean(new_array[i,:])
    return new_array
```

<details>
  <summary><b>Show more</b></summary>

### Description
[Clips (not truncates)](https://www.johndcook.com/blog/2020/04/21/truncated-vs-clipped/) a **W1-W2 color distribution** to a specified threshold by iteratively shifting the values. This function ensures that the mean of each distribution does not exceed (or fall below) the given threshold.

### Parameters
- **`array`** (*numpy.ndarray*)  
  The W1-W2 color distribution to be clipped.  

- **`tresh`** (*float*)  
  The limit value for clipping.  

- **`val`** (*float*, optional)  
  The step size used for shifting values in the distribution. Default is `0.01`.  

- **`greater_than`** (*bool*, optional)  
  Defines the clipping direction:  
  - `True` (default): Ensures the mean does not exceed `tresh`.  
  - `False`: Ensures the mean does not fall below `tresh`.  

### Returns
- **`new_array`** (*numpy.ndarray*)  
  The modified W1-W2 color distribution, clipped to the specified threshold.  

</details>

## `distance_modulus_z`

```python
def distance_modulus_z(z):
    if z.size==0:
        return np.array([])  # Return an empty array if z is empty
    lum_dist = cosmo.luminosity_distance(z).value
    mu = 5 * np.log10(lum_dist * 1e6) - 5
    return mu
```

<details>
  <summary><b>Show more</b></summary>

### Description
Calculates the **distance modulus** (µ) for a given redshift (z) based on the **luminosity distance** from the **Planck18 cosmology** model.

### Parameters
- **`z`** (*numpy.ndarray*)  
  An array of redshift values.

### Returns
- **`mu`** (*numpy.ndarray*)  
  An array of corresponding distance moduli for the input redshifts.

</details>

## `lumdist_z`

```python
def lumdist_z(z):
    if z.size==0:
        return np.array([])  # Return an empty array if z is empty
    lum_dist = cosmo.luminosity_distance(z).value
    return lum_dist
```

<details>
  <summary><b>Show more</b></summary>

### Description
Calculates the **luminosity distance** for a given redshift using the **Planck18 cosmology** model.

### Parameters
- **`z`** (*numpy.ndarray*)  
  An array of redshift values.

### Returns
- **`lum_dist`** (*numpy.ndarray*)  
  An array of corresponding luminosity distances for the input redshifts.

</details>

## `distance_modulus_dist`

```python
def distance_modulus_dist(dist):
    if dist.size==0:
        return np.array([])  # Return an empty array if z is empty
    mu = 5*np.log10(dist*1e6)-5
    return mu
```

<details>
  <summary><b>Show more</b></summary>

### Description
Calculates the **distance modulus** (µ) for a given distance in megaparsecs (Mpc).

### Parameters
- **`dist`** (*numpy.ndarray*)  
  An array of distances in Mpc.

### Returns
- **`mu`** (*numpy.ndarray*)  
  An array of corresponding distance moduli for the input distances.

</details>

## `w2w3_to_morph`

```python
def w2w3_to_morph(color, mc=False, n=mc_size):
    if type(color) is list:
        color = np.array(color)

    params = [0.745953333333333, 2.7095333333333333, 1.20656567, 1.36157769]
    color_desp_norm = (color-params[0])/params[1]
    t_value = params[2]*logit(color_desp_norm)+params[3]
    if mc:
        params_mc = [1.20656567, 1.36157769]
        t_value = param_montecarlo(params_mc[0],0.01,n=n)*logit(color_desp_norm)+param_montecarlo(params_mc[1],0.02,n=n)

    t_value = np.where((t_value<-5) | (color_desp_norm<=0), -5, t_value)
    t_value = np.where((t_value>8) | (color_desp_norm>=1), 8, t_value)

    return t_value
```

<details>
  <summary><b>Show more</b></summary>

### Description
Converts the **WISE color (W2-W3)** to the **Hubble type (T-value)** morphological classification of a galaxy using a [logit fit](https://en.wikipedia.org/wiki/Logit). The function optionally allows using a Monte Carlo approach for uncertainty propagation.

### Parameters
- **`color`** (*numpy.ndarray*)  
  The W2-W3 color from the WISE bands, representing the galaxy's color.

- **`mc`** (*bool*, optional)  
  If `True`, the function uses a Monte Carlo approach to propagate uncertainty. Default is `False`.

- **`n`** (*int*, optional)  
  The number of Monte Carlo samples. Default is `mc_size` (1000).

### Returns
- **`t_value`** (*numpy.ndarray*)  
  The Hubble type (T-value) corresponding to the morphological class of the galaxy, derived from the color.

</details>

## `wise_to_logsm`

```python
def wise_to_logsm(w1abs, w1w2, resolved=False):
    w1_abs_sun = 3.26                   #from Willmer (2018) https://iopscience.iop.org/article/10.3847/1538-4365/aabfdf

    log_sm_lw1 = -1.96*w1w2 - 0.03
    if resolved:
        log_sm_lw1 = -2.54*w1w2 - 0.17
    log_lw1 = -0.4*(w1abs-w1_abs_sun)   #from Cluver et al. (2014) https://iopscience.iop.org/article/10.1088/0004-637X/782/2/90
    log_sm = log_sm_lw1 + log_lw1
    
    return log_sm
```

<details>
  <summary><b>Show more</b></summary>

### Description
Converts **WISE magnitudes** and **W1-W2 color** into the **logarithmic stellar mass** (`log_M_*`) of an extragalactic object. The function includes an option to account for resolved sources (e.g., WXSC) that use different slopes and intercepts.

### Parameters
- **`w1abs`** (*numpy.ndarray*)  
  An array of **W1 absolute magnitudes**.

- **`w1w2`** (*numpy.ndarray*)  
  An array of **W1-W2 colors**.

- **`resolved`** (*bool*, optional)  
  If `True`, the function uses different slopes and intercepts, accounting for the case where the WISE magnitudes and colors come from a resolved source (like WXSC). Default is `False`.

### Returns
- **`log_sm`** (*numpy.ndarray*)  
  An array of the **logarithmic stellar mass** (`log_M_*`) corresponding to the input W1 magnitudes and W1-W2 colors.

</details>


