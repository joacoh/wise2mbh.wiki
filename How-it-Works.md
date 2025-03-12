## Contents

1. <a href="#Package">Package and Functions</a>
1. <a href="#Public">Public Pipeline</a>
1. <a href="#Internal">Internal Pipeline</a>

<a name='Package'/>

## Package and Functions

This project began as a simple approach to a scaling relation, utilizing well-known Python packages such as `numpy`, `scipy`, `astropy`, `pandas`, and `astroquery`. These dependencies already handle all the necessary classes and objects, removing the need to create new ones. The project quickly evolved into a more comprehensive pipeline that not only estimates black hole masses (MBH) but also provides other properties of interest for a sample of extragalactic objects, such as total stellar mass and star formation rate. This makes the WISE2MBH pipeline more versatile than just an MBH estimator.

The **WISE2MBH** pipeline works through its package, which is composed of three main modules:  

- **`wise2mbh`** – The core module containing all the necessary functions for the pipeline.
- **`wise2mbh.query`** – Includes helper functions for creating samples in the correct format to use with the pipeline. For more details, refer to the tutorials.
- **`wise2mbh.kcorrections`** – A background module used to load K-correction tables into memory. It is not directly accessible to the user but is utilized through `wise2mbh`.

This section contains the following content:

1. <a href="#main">wise2mbh functions</a>
1. <a href="#query">wise2mbh.query functions</a>
1. <a href="#kcor">wise2mbh.kcorrections functions</a>

---

<a name='main'/>

### wise2mbh functions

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

#### Dependencies

The following dependencies are required for this package:
- **`numpy`**: Provides array operations and numerical computations.
- **`scipy.special.logit`**: Used for logistic transformation calculations.
- **`astropy.cosmology.Planck18`**: Defines the cosmological model used in distance and redshift calculations.
- **`numpy.random.default_rng`**: Ensures reproducibility in Monte Carlo simulations.
- **`wise2mbh.kcorrections`**: Includes functions (`ekcorr`, `skcorr`, `lkcorr`) to load K-correction tables.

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
Converts **WISE magnitudes** and **W1-W2 color** into the **logarithmic stellar mass** (`log_M_*`) of an extragalactic object based on the empirical relation from **Cluver et al. (2014)**. The function includes an option to account for resolved sources (e.g., WXSC) that use different slopes and intercepts.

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

## `morph_to_bulge_ratio`

```python
def morph_to_bulge_ratio(t_value):
    values = [0.35777546, 7.72843881, 0.09658478, 0.05159308]
    b_ratio =  values[3] + values[0]*(values[1]**(-values[2]*t_value))
    b_ratio[b_ratio>1] = 1

    return b_ratio
```

<details>
  <summary><b>Show more</b></summary>

### Description
Converts the **morphological classification (T-Type)** of a galaxy to its **Bulge-to-Total (B/T) ratio** based on the Hubble sequence using an [exponential decay fit](https://en.wikipedia.org/wiki/Exponential_decay).

### Parameters
- **`t_value`** (*numpy.ndarray*)  
  An array of **morphological classifications** (T-type) of galaxies, where T-type represents the Hubble sequence of the galaxy.

### Returns
- **`b_ratio`** (*numpy.ndarray*)  
  An array of corresponding **Bulge-to-Total (B/T) ratios** for the input morphological classifications. Values above `1` are capped at `1`.

</details>

## `bulge_to_mbh`

```python
def bulge_to_mbh(bulgemass, mc=False, n=mc_size):
    mbh = 1.24*(bulgemass - 11) +8.8

    if mc:
        param1 = param_montecarlo(1.24,0.08, n=n)
        param2 = param_montecarlo(8.8,0.09, n=n)
        sct = param_montecarlo(0,0.68, n=n)

        mbh = param1*(bulgemass - 11) + param2 + sct
    return mbh
```

<details>
  <summary><b>Show more</b></summary>

### Description
Converts **bulge mass** to **black hole mass** (MBH) based on the empirical relation from **Schutte et al. (2019)**. The function also supports using a Monte Carlo approach for uncertainty propagation.

### Parameters
- **`bulgemass`** (*numpy.ndarray*)  
  An array of **bulge masses** (in solar masses).

- **`mc`** (*bool*, optional)  
  If `True`, the function uses a Monte Carlo approach to propagate uncertainty in the parameters. Default is `False`.

- **`n`** (*int*, optional)  
  The number of Monte Carlo samples. Default is `mc_size` (1000).

### Returns
- **`mbh`** (*numpy.ndarray*)  
  An array of **black hole masses** (MBH) corresponding to the input bulge masses. If `mc` is `True`, the returned values will include propagated uncertainties.

</details>

## `comp_mbh`

```python
def comp_mbh(mbh):
    params = [-0.10378699,  0.98153064]
    comp_par = params[0]*mbh + params[1]   #derived in notebook for the defined control sample
    new_mbh = mbh + comp_par

    return new_mbh
```

<details>
  <summary><b>Show more</b></summary>

### Description
Applies a **compensation factor** (C_f) to **black hole masses** (MBH) to compute the compensated MBH values.

### Parameters
- **`mbh`** (*numpy.ndarray*)  
  An array of **black hole masses** (MBH) that will be compensated.

### Returns
- **`new_mbh`** (*numpy.ndarray*)  
  An array of **compensated black hole masses** (MBH) after applying the compensation factor.

</details>

## `get_correction_factor`

```python
def get_correction_factor(lookup_table, redshift, correction_factor='W2-W3'):
    if isinstance(redshift, (float,int,np.float64,np.float32)):
        if redshift < lookup_table['z'].min() or redshift > lookup_table['z'].max():
            nearest_values = lookup_table.iloc[np.abs(lookup_table['z'] - redshift).argsort()[:2]]
            return np.interp(redshift, nearest_values['z'], nearest_values[correction_factor])
        else:
            return np.interp(redshift, lookup_table['z'], lookup_table[correction_factor])
    else:
        to_return = []
        for redshift in redshift:
            if redshift < lookup_table['z'].min() or redshift > lookup_table['z'].max():
                nearest_values = lookup_table.iloc[np.abs(lookup_table['z'] - redshift).argsort()[:2]]
                a = np.interp(redshift, nearest_values['z'], nearest_values[correction_factor])
            else:
                a = np.interp(redshift, lookup_table['z'], lookup_table[correction_factor])
            to_return.append(a)
        return to_return
```

<details>
  <summary><b>Show more</b></summary>

### Description
Calculates the **K-correction** for WISE colors based on a lookup table and redshift. The function [interpolates](https://en.wikipedia.org/wiki/Interpolation) the correction factor for the given redshift and color.

### Parameters
- **`lookup_table`** (*pandas.DataFrame*)  
  The K-correction table to use, typically containing redshift (`z`) and color correction factors.

- **`redshift`** (*float, int, or numpy.ndarray*)  
  An array-like object or scalar value of **redshifts** for which to calculate the K-correction.

- **`correction_factor`** (*str*, optional)  
  The **color** for which to calculate the correction factor. Default is `'W2-W3'`. Other options can be used depending on the lookup table.

### Returns
- **`to_return`** (*float or numpy.ndarray*)  
  The K-correction factors for the selected color, either as a single value or an array of values for multiple redshifts.

</details>

## `w1w2_treshold_qso`

```python
def w1w2_treshold_qso(w2w3):
    w1w2_tresh = (0.05*w2w3)+0.38
    return w1w2_tresh
```

<details>
  <summary><b>Show more</b></summary>

### Description
Calculates the **W1-W2 color threshold** in the boxy region based on the observed **W2-W3 color**. This threshold can be used to test the location of sources in color space.

### Parameters
- **`w2w3`** (*numpy.ndarray*)  
  An array of **observed W2-W3 colors** for a set of sources to test.

### Returns
- **`w1w2_tresh`** (*numpy.ndarray*)  
  The calculated **W1-W2 color threshold** for the boxy region.

</details>

## `w3_to_SFR`

```python
def w3_to_SFR(w3,w2w3,z,ulirgs=False,mc=False,n=mc_size):
    f_v0 = 29.045                       #zero magnitude flux density fora assumed constant power-law (https://wise2.ipac.caltech.edu/docs/release/allsky/expsup/sec4_4h.html)
    sun_ergs = np.log10(3.839e33)       #from Jarret+13 in ergs/s (https://iopscience.iop.org/article/10.1088/0004-6256/145/1/6)
    flux_dens = f_v0*(10**(- w3/2.5))   #Eq. 1 from same documentation as above, in Jansky (10-26 W m-2 Hz-1)

    consts = [0.02172314, 2.09222101, 0.91801391]
    fc = consts[0] * ((w2w3-consts[1])**2) + consts[2]  #get correction factor based on W2-W3 obs color from Wright+10 (https://iopscience.iop.org/article/10.1088/0004-6256/140/6/1868/pdf)
    flux_dens_corr = flux_dens/fc                       #flux corrected by color

    hz_W3 = 3e8/1.2e-5                  #12 micrometers to Hz (for vLv)

    dist_in_mpc = cosmo.luminosity_distance(z).value
    dist_in_m = dist_in_mpc*3.085e22    # to meters

    flux_watts = flux_dens_corr*10e-26          # in W m-2 Hz-1
    lum_nu = 4*np.pi*flux_watts*(dist_in_m**2)  # in W Hz-1
    nu_lum_nu = hz_W3*lum_nu                    # in W

    nu_lum_nu_ergs = nu_lum_nu*1e6              # W to ergs/s
    log_nu_lum = np.log10(nu_lum_nu_ergs)       # to log scales
    log_nu_lum_lsun = log_nu_lum - sun_ergs     # divided by solar luminosity

    wise_sfr = 0.889*log_nu_lum_lsun - 7.76     # from Cluver+17 (https://iopscience.iop.org/article/10.3847/1538-4357/aa92c7/pdf)

    if ulirgs:
        wise_sfr = 1.43*log_nu_lum_lsun - 13.17 # from Cluver+17 but for AGN/ULIRGS (https://iopscience.iop.org/article/10.3847/1538-4357/aa92c7/pdf)

    if mc & (not ulirgs):
        param1 = param_montecarlo(0.889,0.018,n=n)
        param2 = param_montecarlo(-7.76,0.15,n=n)
        scatter = param_montecarlo(0,0.15,n=n)

        wise_sfr = param1*log_nu_lum_lsun + param2 + scatter
    
    if mc & ulirgs:
        param1 = param_montecarlo(0.889,0.018,n=n)
        param2 = param_montecarlo(-7.76,0.15,n=n)
        scatter = param_montecarlo(0,0.15,n=n)

        wise_sfr = param1*log_nu_lum_lsun + param2 + scatter

        ids = np.where(log_nu_lum_lsun.mean(axis=1)>=10)[0]

        param1 = param_montecarlo(1.43,0.161,n=n)
        param2 = param_montecarlo(-13.17,1.66,n=n)
        scatter = param_montecarlo(0,0.22,n=n)

        wise_sfr_ulirgs = param1*log_nu_lum_lsun[ids] + param2 + scatter

        wise_sfr[ids] = wise_sfr_ulirgs

    return wise_sfr
```

<details>
  <summary><b>Show more</b></summary>

### Description
Calculates the **logarithmic Star Formation Rate (SFR)** from the **W3 magnitude** using the relation from **Cluver et al. (2017)**. It can also apply a Monte Carlo approach for error propagation and is adjustable for **ULIRGs** (Ultra-Luminous InfraRed Galaxies).

### Parameters
- **`w3`** (*float or numpy.ndarray*)  
  The **W3 magnitude** in magnitudes.
  
- **`w2w3`** (*float or numpy.ndarray*)  
  The **observed W2-W3 color**.

- **`z`** (*float*)  
  The **redshift** of the object.

- **`ulirgs`** (*bool*, optional)  
  Boolean flag to use the ULIRG adjustment in Cluver et al. (2017), default is `False`.

- **`mc`** (*bool*, optional)  
  Boolean flag to apply **Monte Carlo error propagation**, default is `False`.

- **`n`** (*int*, optional)  
  The **size of the Monte Carlo array** used, default is `mc_size`.

### Returns
- **`wise_sfr`** (*float or numpy.ndarray*)  
  The calculated **log Star Formation Rate (SFR)** in **M_Sun/yr**.

</details>

## `agn_fraction`

```python
def agn_fraction(w1w2):
    agn_frac = 0.12 - 0.26 * np.log10(w1w2)
    return agn_frac
```

<details>
  <summary><b>Show more</b></summary>

### Description
Calculates the **AGN fraction** to avoid contamination in the stellar mass estimation, based on the observed **W1-W2 color**. The relation is from **Hernandez-Yevenes et al. (2025)**.

### Parameters
- **`w1w2`** (*float or numpy.ndarray*)  
  The **observed W1-W2 color**.

### Returns
- **`agn_frac`** (*float or numpy.ndarray*)  
  The **fraction of the total stellar mass** to consider for AGN-contaminated sources.

</details>

---

<a name='query'/>

### wise2mbh.query functions

#### Preamble

```python
from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
from astroquery.ipac.ned import Ned
import astropy.units as u
from astroquery.xmatch import XMatch
import numpy as np
import time
```

#### Dependencies

The following dependencies are required for this subpackage:
- **`astropy.coordinates`**: Handles celestial coordinate transformations.
- **`astropy.table`**: Provides structured table operations.
- **`astroquery.ipac.ned`**: Interfaces with NED to query extragalactic objects.
- **`astroquery.xmatch`**: Provides access to the CDS XMatch service for catalog cross-matching.
- **`astropy.units`**: Enables unit-aware calculations.
- **`numpy`**: Supports numerical computations.
- **`time`**: Used for managing query delays and execution timing.

#### Global Parameters

- **`sleep_time = 0.2`**: Specifies the default time between iterations to avoid ban from the server.

#### Functions

## `query_ned`

```python
def query_ned(input_table, ra_column='RA', dec_column='DEC', radius=3, equinox='J2000.0', chunk=400, sleep_time=sleep_time):
    table = input_table

    if (ra_column not in table.colnames or dec_column not in table.colnames):
        raise ValueError(f"Columns '{ra_column}' and '{dec_column}' must exist in the input table.")
    
    table['INTERNAL_INDEX'] = list(range(len(table)))
    table['Z'] = np.float64(0)
    table['NED_TYPE'] = 'Unknown'

    if len(table)<=chunk:

        coordinates = SkyCoord(table[ra_column].value*u.deg, table[dec_column].value*u.deg, equinox=equinox)

        for i, coord in enumerate(coordinates):
            ned_results = Ned.query_region(coord, radius=radius*u.arcsec)
            
            if len(ned_results)==0:  
                continue

            ned_results.sort('Separation')
            ned_results['Redshift'] = ned_results['Redshift'].filled(0)
            ned_results = ned_results[0][['Redshift','Type']]
            
            if table['INTERNAL_INDEX'][i] == i:
                table[i][['Z','NED_TYPE']] = ned_results
        
    else:  
        print('Table size bigger than defined chunk ({}), applying slicing.'.format(chunk))
        rows = np.arange(0,len(table)+chunk,chunk)
        ini_query = table[rows[0]:rows[1]]

        coordinates = SkyCoord(ini_query[ra_column].value*u.deg, ini_query[dec_column].value*u.deg, equinox=equinox)

        for i, coord in enumerate(coordinates):
            ned_results = Ned.query_region(coord, radius=radius*u.arcsec)
            
            if len(ned_results)==0:  
                continue

            ned_results.sort('Separation')
            ned_results['Redshift'] = ned_results['Redshift'].filled(0)
            ned_results = ned_results[0][['Redshift','Type']]
            
            if ini_query['INTERNAL_INDEX'][i] == i:
                ini_query[i][['Z','NED_TYPE']] = ned_results       

        for index in range(1, len(rows)-1):
            temp_table = table[rows[index]:rows[index+1]]
            coordinates = SkyCoord(temp_table[ra_column].value*u.deg, temp_table[dec_column].value*u.deg, equinox=equinox)

            for i, coord in enumerate(coordinates):
                ned_results = Ned.query_region(coord, radius=radius*u.arcsec)
                
                if len(ned_results)==0:  
                    continue

                ned_results.sort('Separation')
                ned_results['Redshift'] = ned_results['Redshift'].filled(0)
                ned_results = ned_results[0][['Redshift','Type']]
                
                if temp_table['INTERNAL_INDEX'][i] == i:
                    temp_table[i][['Z','NED_TYPE']] = ned_results      
            
            ini_query = vstack([ini_query,temp_table])
            time.sleep(sleep_time)
        table = ini_query

    table.remove_column('INTERNAL_INDEX')

    object_types_to_keep = ['G', 'QSO', 'RadioS']
    for row in table:
        if row['NED_TYPE'] not in object_types_to_keep:
            row['NED_TYPE'] = 'Unknown'

    return table
```

<details>
  <summary><b>Show more</b></summary>

### Description
Queries the **NASA/IPAC Extragalactic Database (NED)** for additional information based on **RA and DEC coordinates** and merges the results with the input table. It retrieves **redshift (Z)** and **object type** (e.g., Galaxy, QSO, Radio Source). The function processes large tables in chunks to prevent memory overflow.

### Parameters
- **`input_table`** (*astropy.table.Table*)  
  The **input table** containing RA and DEC coordinates.

- **`ra_column`** (*str*, optional)  
  Name of the **RA column** in the table, default is `'RA'`.

- **`dec_column`** (*str*, optional)  
  Name of the **DEC column** in the table, default is `'DEC'`.

- **`radius`** (*float*, optional)  
  **Search radius** in arcseconds, default is `3`.

- **`equinox`** (*str*, optional)  
  The **equinox** for coordinates, default is `'J2000.0'`.

- **`chunk`** (*int*, optional)  
  **Batch size** for querying large tables to avoid overflow, default is `400`.

### Returns
- **`table`** (*astropy.table.Table*)  
  The **merged table** containing original data with added **redshift (Z) and NED object type**. If no match is found, redshift defaults to `0` and type to `'Unknown'`.

</details>

## `xmatch_by_chunk`

```python
def xmatch_by_chunk(input_table, ra_column='RA', dec_column='DEC', radius=3, chunk=400, sleep_time=sleep_time, catalog='vizier:II/328/allwise'):
    rows = np.arange(0,len(input_table)+chunk,chunk)
    print('Slicing into {} slices of size {}'.format(len(rows)-1, chunk))
    ini_query = XMatch.query(cat1=input_table[rows[0]:rows[1]],
                    cat2=catalog,
                    max_distance=radius*u.arcsec, colRA1=ra_column,
                    colDec1=dec_column)

    for index in range(1, len(rows)-1):
        print('Iteration from row {} to {} out of {} rows ({}%)'.format(rows[index], rows[index+1], rows[-1], np.around(((rows[index]+rows[index+1])/2)/rows[-1]*100, decimals=2)))
        next_query = XMatch.query(cat1=input_table[rows[index]:rows[index+1]],
                        cat2=catalog,
                        max_distance=radius*u.arcsec, colRA1=ra_column,
                        colDec1=dec_column)
        ini_query = vstack([ini_query,next_query])
        time.sleep(sleep_time)
    
    return ini_query
```

<details>
  <summary><b>Show more</b></summary>

### Description
Performs a **cross-match (XMatch)** between an input catalog and the **AllWISE catalog** in **Vizier**, using **RA and DEC coordinates**. The function processes large tables in **chunks** to prevent memory overflow and provides progress updates during execution.

### Parameters
- **`input_table`** (*astropy.table.Table*)  
  The **input table** containing RA and DEC coordinates.

- **`ra_column`** (*str*, optional)  
  Name of the **RA column** in the table, default is `'RA'`.

- **`dec_column`** (*str*, optional)  
  Name of the **DEC column** in the table, default is `'DEC'`.

- **`radius`** (*float*, optional)  
  **Search radius** in arcseconds, default is `3`.

- **`chunk`** (*int*, optional)  
  **Batch size** for querying large tables to avoid overflow, default is `400`.

- **`catalog`** (*str*, optional)  
  The **Vizier catalog identifier** to cross-match with, default is `'vizier:II/328/allwise'` (AllWISE).

### Returns
- **`table`** (*astropy.table.Table*)  
  The **merged table** containing original data with **AllWISE catalog information**.

</details>

---

<a name='kcor'/>

### wise2mbh.kcorrections functions

This subpackage is only meant to provide access to the K-correction tables and load them in the memory, to then be used by the `wise2mbh.kcorr_table` function.

#### Content

```python
import pkg_resources
import pandas as pd

ekcorr = pd.read_table(pkg_resources.resource_filename('wise2mbh.kcorrections','E.kcorrection_fw1_w1w2_w1w3.tbl'), sep='\s+')
skcorr = pd.read_table(pkg_resources.resource_filename('wise2mbh.kcorrections','Sb.kcorrection_fw1_w1w2_w1w3.tbl'), sep='\s+')
lkcorr = pd.read_table(pkg_resources.resource_filename('wise2mbh.kcorrections','S0.kcorrection_fw1_w1w2_w1w3.tbl'), sep='\s+')
```

#### Dependencies

- **`pkg_resources`**: Enables access to package data files.
- **`pandas`**: Handles table loading and manipulation.

#### Global Parameters

- **`ekcorr`**: K-correction table for **Elliptical galaxies** (`E.kcorrection_fw1_w1w2_w1w3.tbl`).
- **`skcorr`**: K-correction table for **Spiral galaxies** (`Sb.kcorrection_fw1_w1w2_w1w3.tbl`).
- **`lkcorr`**: K-correction table for **Lenticular galaxies** (`S0.kcorrection_fw1_w1w2_w1w3.tbl`).

These tables provide **precomputed K-correction factors** for the W1 magnitude and many WISE colors, facilitating accurate rest-frame magnitude/color estimations.

---
<a name='Public'/>

## Public Pipeline

The **WISE2MBH** public pipeline is designed to function on any system that meets the required Python version and dependencies. These requirements are clearly outlined [here](https://github.com/joacoh/wise2mbh?tab=readme-ov-file#instalation).  

This section provides a detailed breakdown of the pipeline’s functionality, explaining each code segment as it appears in the original file:

1. <a href="#pp-pre">Preamble</a>
1. <a href="#pp-import">Importing and Depuring initial sample</a>
1. <a href="#pp-start">Start main algorithm</a>
1. <a href="#pp-class">Classifying objects between Galaxies or AGN/QSO</a>
1. <a href="#pp-sfr">Estimating SFR from obs. W3 magnitude and W2-W3 color</a>
1. <a href="#pp-kcor">Calculating K-corrections for W1, W2 and W3 magnitudes/colors</a>
1. <a href="#pp-star">Estimating total stellar mass from corrected W1 magnitude and W1-W2 color</a>
1. <a href="#pp-agn">AGN compensation</a>
1. <a href="#pp-morph">Estimating T-type from corrected W2-W3 color</a>
1. <a href="#pp-mbh">Obtaining B/T from T-type, obtaining bulge mass from B/T and total stellar mass and then MBH</a>
1. <a href="#pp-final">Final steps and saving results</a>

<a name='pp-pre'/>

### Preamble

```python
import wise2mbh as wm 
import numpy as np
from astropy.table import Table
import gc
import time

no_data = 9876543.0
verbose = False
chunk = 400
mc_size = int(1e3)
save_csv = False
directory = 'samples/AllWISE_sample.fits'

print('Running with an MC size of {}, if this is not correct, please abort.'.format(mc_size))
```

This section imports the necessary dependencies, initializes key variables, and prints a warning message about the Monte Carlo (MC) size:

#### Dependencies

The following dependencies are required for this pipeline:
  - **`wise2mbh`**: for the main pipeline functions.
  - **`numpy`**: for numerical operations.
  - **`astropy.table`**: for handling tabular data.
  - **`gc`**: for garbage collection.
  - **`time`**: for timing and delays.

#### Variables

  - **`no_data = 9876543.0`**: Flag value for missing data, it can be changed to the needed value.
  - **`verbose = False`**: Flag for detailed output.
  - **`chunk = 400`**: Size of data chunks for processing.
  - **`mc_size = int(1e3)`**: Number of Monte Carlo simulations.
  - **`save_csv = False`**: Flag for saving results in CSV (`True`) or FITS (`False`).
  - **`directory`**: Path to the sample FITS file, it can changed to the needed value.

At the end, the print statement show the `mc_size` variable, due to its relevance in memory consumption, time and integrity of the final results. 

<a name='pp-import'/>

### Importing and Depuring initial sample

```python
input_sample = Table.read(directory)

size_before_depure = len(input_sample)
print(f'Size before depure: {size_before_depure}')

allowed_z = input_sample[input_sample['Z']!=0]                                               
qph_list = input_sample['qph'].tolist()                                                       
null_phot = ['X', 'Z']                                                                         
not_null_quality = [not any(letter in qph[:-1] for letter in null_phot) for qph in qph_list]   

input_sample = allowed_z[not_null_quality].copy()                                             

size_after_depure = len(input_sample)
rejected = size_before_depure - size_after_depure
print(f'Size after depure: {size_after_depure}')

input_sample['INTERNAL_ID'] = np.arange(0,len(input_sample))
input_sample['NED_TYPE'] = 'Unknown'
input_sample['T'] = no_data

for err in ['e_W1mag','e_W2mag','e_W3mag']:
    try:
        fill_err_zero = input_sample[err].data.filled(0)
        input_sample[err] = fill_err_zero
        print('{} band present null entries in {} column. Filled with zeros'.format(err[2:4], err))
    except:
        print('Every {} band entry have 1-sigma error in the {} column.'.format(err[2:4], err))
    
input_sample.add_index('INTERNAL_ID')

rows = np.arange(0,len(input_sample)+chunk,chunk)
```

1. **Load Sample Data**:
   - `input_sample = Table.read(directory)`  
     Reads the input sample from a FITS file at the given directory.

2. **Initial Size**:
   - `size_before_depure = len(input_sample)`  
     Stores the size of the sample before any filtering.
   - `print(f'Size before depure: {size_before_depure}')`  
     Prints the size before filtering.

3. **Filter Redshifts**:
   - `allowed_z = input_sample[input_sample['Z'] != 0]`  
     Filters out entries with a redshift (`Z`) of 0 (invalid or missing).

4. **Extract and Test Quality Flags**:
   - `qph_list = input_sample['qph'].tolist()`  
     Extracts the quality flags from the 'qph' column into a list.
   - `null_phot = ['X', 'Z']`  
     Defines values considered as null or upper limit (in W bands).
   - `not_null_quality = [not any(letter in qph[:-1] for letter in null_phot) for qph in qph_list]`  
     Creates a boolean list to identify valid quality flags (excludes 'X' and 'Z').

5. **Apply Filtering**:
   - `input_sample = allowed_z[not_null_quality].copy()`  
     Filters the sample to keep only those with valid redshifts and quality flags.

6. **Size After Filtering**:
   - `size_after_depure = len(input_sample)`  
     Stores the size of the sample after filtering.
   - `rejected = size_before_depure - size_after_depure`  
     Calculates how many entries were removed.
   - `print(f'Size after depure: {size_after_depure}')`  
     Prints the size after filtering.

7. **Add Internal Columns**:
   - `input_sample['INTERNAL_ID'] = np.arange(0, len(input_sample))`  
     Adds an internal ID column starting from 0.

8. **Handle Errors in Magnitude Columns**:
   - Loops over the error columns (`e_W1mag`, `e_W2mag`, `e_W3mag`):
     - `fill_err_zero = input_sample[err].data.filled(0)`  
       Fills missing data with zeros.
     - Updates the error columns with the filled values and prints a message indicating any filled null entries.

9. **Add Index**:
   - `input_sample.add_index('INTERNAL_ID')`  
     Adds an index based on the 'INTERNAL_ID' column for faster access.

10. **Chunking for Processing**:
    - `rows = np.arange(0, len(input_sample) + chunk, chunk)`  
      Prepares a list of row indices, dividing the data into chunks of size `chunk`.

<a name='pp-start'/>

### Start main algorithm

```python
print('Running WISE2MBH for catalog in {}:'.format(directory))
for index in range(0,len(rows)-1):
    if index==0:
        start_time = time.time()
    else:
        print('Iteration from row {} to {} out of {} rows ({}%)'.format(rows[index], rows[index+1], rows[-1], np.around(((rows[index]+rows[index+1])/2)/rows[-1]*100, decimals=2)))
    
    allwise = input_sample.iloc['INTERNAL_ID',rows[index]:rows[index+1]]                   
    size_sub_sample = len(allwise)

    allwise['W1-W2_obs'] = allwise['W1mag'] - allwise['W2mag']
    allwise['W2-W3_obs'] = allwise['W2mag'] - allwise['W3mag']

    w1 = wm.array_montecarlo(allwise['W1mag'],allwise['e_W1mag'],n=mc_size)
    w2 = wm.array_montecarlo(allwise['W2mag'],allwise['e_W2mag'],n=mc_size)
    w3 = wm.array_montecarlo(allwise['W3mag'],allwise['e_W3mag'],n=mc_size)
    z = np.array(allwise['Z'])

    w1w2_obs = w1.astype(float)-w2.astype(float)
    w2w3_obs = w2.astype(float)-w3.astype(float)

    first_reject_zone = allwise['W2-W3_obs']<=4.4

    w1 = w1[first_reject_zone]
    w2 = w2[first_reject_zone]
    w3 = w3[first_reject_zone]
    z = z[first_reject_zone]

    w1w2_obs = w1w2_obs[first_reject_zone]
    w2w3_obs = w2w3_obs[first_reject_zone]

    allwise = allwise[first_reject_zone]

    w1w2_kcors = np.zeros(np.shape(w1w2_obs)[0])                                                
    w2w3_kcors = np.zeros(np.shape(w2w3_obs)[0])
    f1complete = np.zeros(np.shape(w1)[0])
```

1. **Start Message**:
   - `print('Running WISE2MBH for catalog in {}:'.format(directory))`  
     Prints a message indicating the start of the process for the given catalog directory.

2. **Iterate Through Rows in Chunks**:
   - `for index in range(0, len(rows) - 1):`  
     Iterates over the row indices in chunks.
     - `if index == 0:`  
       Records the start time of the first iteration.
     - `else:`  
       Prints progress details for subsequent iterations, including the current row range and percentage of completion.

3. **Slice Input Sample**:
   - `allwise = input_sample.iloc['INTERNAL_ID', rows[index]:rows[index+1]]`  
     Takes a slice of the data based on the current chunk of row indices.

4. **Calculate Colors**:
   - `allwise['W1-W2_obs'] = allwise['W1mag'] - allwise['W2mag']`  
     Calculates the observed W1-W2 color.
   - `allwise['W2-W3_obs'] = allwise['W2mag'] - allwise['W3mag']`  
     Calculates the observed W2-W3 color.

5. **Monte Carlo Sampling**:
   - `w1 = wm.array_montecarlo(allwise['W1mag'], allwise['e_W1mag'], n=mc_size)`  
     Applies the Monte Carlo method to W1 magnitudes and their errors.
   - `w2 = wm.array_montecarlo(allwise['W2mag'], allwise['e_W2mag'], n=mc_size)`  
     Applies the Monte Carlo method to W2 magnitudes and their errors.
   - `w3 = wm.array_montecarlo(allwise['W3mag'], allwise['e_W3mag'], n=mc_size)`  
     Applies the Monte Carlo method to W3 magnitudes and their errors.
   - `z = np.array(allwise['Z'])`  
     Converts the redshift values to a numpy array.

6. **Compute Colors After Monte Carlo**:
   - `w1w2_obs = w1.astype(float) - w2.astype(float)`  
     Computes the W1-W2 observed color for Monte Carlo samples.
   - `w2w3_obs = w2.astype(float) - w3.astype(float)`  
     Computes the W2-W3 observed color for Monte Carlo samples.

7. **First Rejection Zone**:
   - `first_reject_zone = allwise['W2-W3_obs'] <= 4.4`  
     Defines the first rejection zone based on the W2-W3 observed color.

8. **Apply Rejection Zone**:
   - Filters the Monte Carlo arrays and observed colors by the rejection zone:
     - `w1 = w1[first_reject_zone]`
     - `w2 = w2[first_reject_zone]`
     - `w3 = w3[first_reject_zone]`
     - `z = z[first_reject_zone]`
     - `w1w2_obs = w1w2_obs[first_reject_zone]`
     - `w2w3_obs = w2w3_obs[first_reject_zone]`
     - `allwise = allwise[first_reject_zone]`

9. **Initialize K-Corrections Arrays**:
   - `w1w2_kcors = np.zeros(np.shape(w1w2_obs)[0])`  
     Initializes an array for W1-W2 K-corrections.
   - `w2w3_kcors = np.zeros(np.shape(w2w3_obs)[0])`  
     Initializes an array for W2-W3 K-corrections.
   - `f1complete = np.zeros(np.shape(w1)[0])`  
     Initializes an array for flags related to the completeness of the first band.

<a name='pp-class'/>

### Classifying objects between Galaxies or AGN/QSO

```python
    object_condition = (allwise['NED_TYPE']=='RadioS') | (allwise['NED_TYPE']=='QSO')
    color_condition_1 = (allwise['W1-W2_obs']>0.8) & (allwise['W2-W3_obs']<2.2)
    color_condition_2 = (allwise['W1-W2_obs']>wm.w1w2_treshold_qso(allwise['W2-W3_obs'])) & (allwise['W2-W3_obs']>=2.2) & (allwise['W2-W3_obs']<=4.4)

    optimal_cond = (allwise['Z']<0.5) & ~(object_condition | color_condition_1 | color_condition_2)
    suboptimal_cond = (allwise['Z']>=0.5) & (allwise['Z']<=3) & ~(object_condition | color_condition_1 | color_condition_2)
    nok_cond = (allwise['Z']>3) | object_condition | color_condition_1 | color_condition_2

    optimal_sample = allwise[optimal_cond]
    suboptimal_sample = allwise[suboptimal_cond]                                                                            #Samples for k-correcion                
    nok_sample = allwise[nok_cond]
```

1. **Object Type Condition**:
   - `object_condition = (allwise['NED_TYPE'] == 'RadioS') | (allwise['NED_TYPE'] == 'QSO')`  
     This condition filters objects with `NED_TYPE` equal to 'RadioS' (radio sources) or 'QSO' (quasi-stellar objects), marking them as special object types that need to be excluded from other conditions.

2. **Color Condition 1**:
   - `color_condition_1 = (allwise['W1-W2_obs'] > 0.8) & (allwise['W2-W3_obs'] < 2.2)`  
     Filters objects that have a W1-W2 observed color greater than 0.8 and a W2-W3 observed color less than 2.2. These are color-based conditions to exclude certain objects from further analysis.

3. **Color Condition 2**:
   - `color_condition_2 = (allwise['W1-W2_obs'] > wm.w1w2_treshold_qso(allwise['W2-W3_obs'])) & (allwise['W2-W3_obs'] >= 2.2) & (allwise['W2-W3_obs'] <= 4.4)`  
     Defines another color condition where the W1-W2 observed color must exceed a threshold calculated using the function `w1w2_treshold_qso`, and the W2-W3 observed color should be between 2.2 and 4.4.

4. **Optimal, Suboptimal, and NOK Conditions**:
   - **Optimal Condition**: 
     - `optimal_cond = (allwise['Z'] < 0.5) & ~(object_condition | color_condition_1 | color_condition_2)`  
       Filters objects with redshifts less than 0.5, excluding those of object types defined by `object_condition`, and excluding those that satisfy either of the color conditions.

   - **Suboptimal Condition**: 
     - `suboptimal_cond = (allwise['Z'] >= 0.5) & (allwise['Z'] <= 3) & ~(object_condition | color_condition_1 | color_condition_2)`  
       Filters objects with redshifts between 0.5 and 3, excluding those of object types defined by `object_condition`, and excluding those that satisfy either of the color conditions.

   - **NOK (no K-correction) Condition**: 
     - `nok_cond = (allwise['Z'] > 3) | object_condition | color_condition_1 | color_condition_2`  
       Includes objects with redshifts greater than 3 or objects that satisfy the `object_condition` or any of the color conditions.

5. **Creating Subsamples Based on Conditions**:
   - `optimal_sample = allwise[optimal_cond]`  
     The objects that meet the `optimal_cond` condition (optimal redshift and properties) are stored in `optimal_sample`.

   - `suboptimal_sample = allwise[suboptimal_cond]`  
     The objects that meet the `suboptimal_cond` condition (suboptimal redshift and properties) are stored in `suboptimal_sample`.

   - `nok_sample = allwise[nok_cond]`  
     The objects that meet the `nok_cond` condition (not acceptable) are stored in `nok_sample`.

These conditions categorize objects based on their redshift, type, and color properties into optimal, suboptimal, or not acceptable for K-correction.

<a name='pp-sfr'/>

### Estimating SFR from obs. W3 magnitude and W2-W3 color

```python
    sfr = wm.w3_to_SFR(w3,w2w3_obs,z[:,None],mc=True,n=mc_size)
    ids_cont = np.where(object_condition & (color_condition_1 | color_condition_2))
    sfr_cont = wm.w3_to_SFR(w3[ids_cont],w2w3_obs[ids_cont],z[:,None][ids_cont],ulirgs=True,mc=True,n=mc_size)

    sfr[ids_cont] = sfr_cont

    allwise['logSFR'] = np.median(sfr, axis=1)         
    allwise['low_logSFR'], allwise['high_logSFR'] = np.percentile(sfr, [16,84], axis=1)
    allwise['SFR_Alert'] = 1*(object_condition & (color_condition_1 | color_condition_2))
    allwise['SFR_Alert'] = np.where((allwise['Z']>0.5),2,allwise['SFR_Alert'])
```

1. **Estimating SFR from W3 Magnitude and W2-W3 Color**:
   - `sfr = wm.w3_to_SFR(w3, w2w3_obs, z[:, None], mc=True, n=mc_size)`  
     This line estimates the Star Formation Rate (SFR) for each object using the `w3_to_SFR` function from the `wm` (WISE2MBH) module. The function uses the observed W3 magnitude (`w3`), the W2-W3 color (`w2w3_obs`), and redshift (`z`) to calculate the SFR. The `mc=True` argument indicates that Monte Carlo simulations will be used for error propagation, and `n=mc_size` specifies the number of Monte Carlo iterations.

2. **Handling Specific Conditions for Contaminants**:
   - `ids_cont = np.where(object_condition & (color_condition_1 | color_condition_2))`  
     This line finds the indices of objects that satisfy the object type condition (`object_condition`) and either of the two color conditions (`color_condition_1` or `color_condition_2`). These are identified as contaminants and treated separately in the next step.

   - `sfr_cont = wm.w3_to_SFR(w3[ids_cont], w2w3_obs[ids_cont], z[:, None][ids_cont], ulirgs=True, mc=True, n=mc_size)`  
     For the identified contaminants, the SFR is calculated again, but with the `ulirgs=True` argument, which likely adjusts the SFR calculation for objects classified as ULIRGs (Ultra Luminous Infrared Galaxies). Monte Carlo simulations are again applied.

3. **Updating SFR for Contaminants**:
   - `sfr[ids_cont] = sfr_cont`  
     The SFR values for the contaminants, previously calculated, are replaced with the new SFR values obtained from the `ulirgs=True` case.

4. **Storing SFR Data**:
   - `allwise['logSFR'] = np.median(sfr, axis=1)`  
     The logarithm of the SFR is stored in `logSFR` as the median value across the Monte Carlo simulations for each object.

   - `allwise['low_logSFR'], allwise['high_logSFR'] = np.percentile(sfr, [16, 84], axis=1)`  
     The 16th and 84th percentiles are stored as `low_logSFR` and `high_logSFR`, respectively, providing the range of the SFR estimates.

5. **Setting SFR Alerts**:
   - `allwise['SFR_Alert'] = 1*(object_condition & (color_condition_1 | color_condition_2))`  
     A flag is set to 1 for objects that meet the object condition and either of the color conditions, marking them for special attention (as contaminants or outliers).

   - `allwise['SFR_Alert'] = np.where((allwise['Z'] > 0.5), 2, allwise['SFR_Alert'])`  
     For objects with redshift greater than 0.5, the alert flag is updated to 2, indicating a different level of concern for these objects.

These steps calculate the SFR for all objects, handle contaminants with special treatment.

<a name='pp-kcor'/>

### Calculating K-corrections for W1, W2 and W3 magnitudes/colors

```python                                                                                    
    allwise['K_QUALITY'] = 0
    allwise['K_QUALITY'] = np.where(suboptimal_cond, 1, allwise['K_QUALITY'])
    allwise['K_QUALITY'] = np.where(nok_cond, 2, allwise['K_QUALITY'])

    e_table = wm.kcorr_table('E')
    l_table = wm.kcorr_table('L')
    s_table = wm.kcorr_table('S')

    factor_w2 = 171.787
    factor_w3 = 31.674

    w2w3_limit = -2.5*(np.log10(factor_w3/factor_w2) + 0.1)    #Last value is the flux limit from Mateos et al. (2012)

    identifier = np.random.choice(np.arange(10), size=3, replace=False)
    for idn, sample, cond in zip(identifier,[optimal_sample, suboptimal_sample, nok_sample], [optimal_cond,suboptimal_cond,nok_cond]):
        if len(sample)!=0:
            if idn!=identifier[2]:                                                                      
                object_condition = (sample['NED_TYPE']=='RadioS') | (sample['NED_TYPE']=='QSO')

                e_index = np.where((sample['T']<=-3) & ~object_condition)[0]
                l_index = np.where((sample['T']>-3) & (sample['T']<=0) & ~object_condition)[0]          
                s_index = np.where((sample['T']>0) & (sample['T']!=no_data) & ~object_condition)[0]

                no_type_index = np.where((sample['T']==no_data) & ~object_condition)[0]                
                w1w2_no_type = sample[no_type_index]['W1-W2_obs']                                      
                w2w3_no_type = sample[no_type_index]['W2-W3_obs']  
                z_no_type = sample[no_type_index]['Z']                                                    

                e_f1_kcorrected = wm.get_correction_factor(lookup_table=e_table, redshift=sample[e_index]['Z'], correction_factor='f1')
                l_f1_kcorrected = wm.get_correction_factor(lookup_table=l_table, redshift=sample[l_index]['Z'], correction_factor='f1')   
                s_f1_kcorrected = wm.get_correction_factor(lookup_table=s_table, redshift=sample[s_index]['Z'], correction_factor='f1')

                e_w2w3_kcor = wm.get_correction_factor(lookup_table=e_table, redshift=sample[e_index]['Z'], correction_factor='W2-W3')
                l_w2w3_kcor = wm.get_correction_factor(lookup_table=l_table, redshift=sample[l_index]['Z'], correction_factor='W2-W3')     
                s_w2w3_kcor = wm.get_correction_factor(lookup_table=s_table, redshift=sample[s_index]['Z'], correction_factor='W2-W3')

                e_w1w2_kcor = wm.get_correction_factor(lookup_table=e_table, redshift=sample[e_index]['Z'], correction_factor='W1-W2')
                l_w1w2_kcor = wm.get_correction_factor(lookup_table=l_table, redshift=sample[l_index]['Z'], correction_factor='W1-W2')    
                s_w1w2_kcor = wm.get_correction_factor(lookup_table=s_table, redshift=sample[s_index]['Z'], correction_factor='W1-W2')

                no_type_w1w2_kcor = [
                    wm.get_correction_factor(lookup_table=e_table, redshift=z, correction_factor='W1-W2') if (color_x<=w2w3_limit)
                    else wm.get_correction_factor(lookup_table=s_table, redshift=z, correction_factor='W1-W2') if (color_x>w2w3_limit) else 0
                    for color_x,color_y,z in zip(w2w3_no_type,w1w2_no_type, z_no_type)
                    ]
                no_type_w2w3_kcor = [
                    wm.get_correction_factor(lookup_table=e_table, redshift=z, correction_factor='W2-W3') if (color_x<=w2w3_limit)
                    else wm.get_correction_factor(lookup_table=s_table, redshift=z, correction_factor='W2-W3') if (color_x>w2w3_limit) else 0
                    for color_x,color_y,z in zip(w2w3_no_type,w1w2_no_type, z_no_type)
                    ]

                no_type_f1_kcor = [
                    wm.get_correction_factor(lookup_table=e_table, redshift=z, correction_factor='f1') if (color_x<=w2w3_limit)
                    else wm.get_correction_factor(lookup_table=s_table, redshift=z, correction_factor='f1') if (color_x>w2w3_limit) else 1
                    for color_x,color_y,z in zip(w2w3_no_type,w1w2_no_type, z_no_type)
                    ]

                w1w2_kcors[np.where(cond)[0][e_index]] = e_w1w2_kcor
                w1w2_kcors[np.where(cond)[0][l_index]] = l_w1w2_kcor                
                w1w2_kcors[np.where(cond)[0][s_index]] = s_w1w2_kcor
                w1w2_kcors[np.where(cond)[0][no_type_index]] = no_type_w1w2_kcor

                w2w3_kcors[np.where(cond)[0][e_index]] = e_w2w3_kcor
                w2w3_kcors[np.where(cond)[0][l_index]] = l_w2w3_kcor                  
                w2w3_kcors[np.where(cond)[0][s_index]] = s_w2w3_kcor
                w2w3_kcors[np.where(cond)[0][no_type_index]] = no_type_w2w3_kcor

                f1complete[np.where(cond)[0][e_index]] = e_f1_kcorrected
                f1complete[np.where(cond)[0][l_index]] = l_f1_kcorrected                
                f1complete[np.where(cond)[0][s_index]] = s_f1_kcorrected
                f1complete[np.where(cond)[0][no_type_index]] = no_type_f1_kcor
                
            else:
                w1w2_kcors[np.where(cond)[0]] = 0
                w2w3_kcors[np.where(cond)[0]] = 0                                   
                f1complete[np.where(cond)[0]] = 1
        else:
            continue
 
    w1w2_kcorrected = w1w2_obs - w1w2_kcors[:,None]                                 
    w2w3_kcorrected = w2w3_obs - w2w3_kcors[:,None]
    
    w1_flux = 309.540 * (10**(-w1/2.5))

    w1_flux_k_corrected = w1_flux*f1complete[:,None]

    w1_ab_mag = -2.5*np.log10(w1_flux_k_corrected) + 8.926
    w1_vega_mag_k_corrected = w1_ab_mag-2.699

    w1abs = w1_vega_mag_k_corrected - wm.distance_modulus_z(z)[:,None]

    allwise['W1-W2_kcor_f'] = w1w2_kcors
    allwise['W2-W3_kcor_f'] = w2w3_kcors

    allwise['W1-W2_kcor'] = np.median(w1w2_kcorrected, axis=1)                     
    allwise['W2-W3_kcor'] = np.median(w2w3_kcorrected, axis=1)
```

1. **Setting Initial K-Correction Quality**:
   - `allwise['K_QUALITY'] = 0`  
     Initializes the `K_QUALITY` column to 0 for all objects.

   - `allwise['K_QUALITY'] = np.where(suboptimal_cond, 1, allwise['K_QUALITY'])`  
     For objects that meet the `suboptimal_cond`, the `K_QUALITY` value is set to 1.

   - `allwise['K_QUALITY'] = np.where(nok_cond, 2, allwise['K_QUALITY'])`  
     For objects that meet the `nok_cond`, the `K_QUALITY` value is set to 2.

2. **Loading K-Correction Tables**:
   - `e_table = wm.kcorr_table('E')`, `l_table = wm.kcorr_table('L')`, `s_table = wm.kcorr_table('S')`  
     These lines load the K-correction lookup tables for different galaxy types: Elliptical (`E`), Lenticular (`L`), and Spiral (`S`).

3. **K-Correction Factor Definitions**:
   - `factor_w2 = 171.787`, `factor_w3 = 31.674`  
     These are constants used in the calculation of the W2 and W3 magnitudes' flux limits.

   - `w2w3_limit = -2.5*(np.log10(factor_w3/factor_w2) + 0.1)`  
     This computes the W2-W3 color limit used to determine the appropriate K-correction factors for different objects.

4. **Selecting Random Subsamples**:
   - `identifier = np.random.choice(np.arange(10), size=3, replace=False)`  
     Randomly selects 3 identifiers from a set of 10 to apply different K-correction processes on various samples.

5. **K-Correction Calculation for Different Redshift Ranges**:
   - For each sample (`optimal_sample`, `suboptimal_sample`, `nok_sample`), the corresponding K-corrections for W1, W2, and W3 magnitudes/colors are calculated:
   
     - **For `z < 0.5` (Optimal Redshifts)**:
       - **Object Type Condition**: Filters for different object types (Elliptical, Lenticular, and Spiral) based on the `T` value (which classifies galaxies based on morphology).
       - **K-Correction Calculation**: For each type of galaxy, the K-correction factor is computed for `W1-W2`, `W2-W3`, and `f1` using the respective K-correction tables.
       - **For `no_type_index` (Objects with no T value)**: K-corrections are applied based on a color-based threshold (`w2w3_limit`), distinguishing between Elliptical and Spiral galaxies.

     - **For `z > 3` (NOK Condition)**:
       - No K-correction is applied. The K-correction factors are set to zero, and the `f1complete` values are set to 1 for these objects.

6. **Applying K-Correction Factors**:
   - The calculated K-corrections (`w1w2_kcors`, `w2w3_kcors`, and `f1complete`) are stored for each object type, depending on the sample conditions (optimal, suboptimal, or NOK).

7. **Correcting the Observed Magnitudes**:
   - `w1w2_kcorrected = w1w2_obs - w1w2_kcors[:, None]`  
     The observed `W1-W2` magnitudes are corrected by subtracting the K-correction factors for each object.

   - `w2w3_kcorrected = w2w3_obs - w2w3_kcors[:, None]`  
     The observed `W2-W3` magnitudes are similarly corrected.

8. **Flux and Magnitude Calculations**:
   - `w1_flux = 309.540 * (10 ** (-w1 / 2.5))`  
     The flux for the W1 band is calculated from the observed magnitude.

   - `w1_flux_k_corrected = w1_flux * f1complete[:, None]`  
     The flux is then corrected using the `f1complete` K-correction factors.

   - `w1_ab_mag = -2.5 * np.log10(w1_flux_k_corrected) + 8.926`  
     The AB magnitude for the W1 band is calculated from the corrected flux.

   - `w1_vega_mag_k_corrected = w1_ab_mag - 2.699`  
     The W1 Vega magnitude is then derived by adjusting the AB magnitude.

   - `w1abs = w1_vega_mag_k_corrected - wm.distance_modulus_z(z)[:, None]`  
     The absolute magnitude for W1 is calculated by applying the distance modulus based on redshift.

9. **Saving the K-Correction Data**:
   - `allwise['W1-W2_kcor_f'] = w1w2_kcors`, `allwise['W2-W3_kcor_f'] = w2w3_kcors`  
     The K-correction factors for W1-W2 and W2-W3 are stored in the `allwise` dataframe.

   - `allwise['W1-W2_kcor'] = np.median(w1w2_kcorrected, axis=1)`, `allwise['W2-W3_kcor'] = np.median(w2w3_kcorrected, axis=1)`  
     The median corrected magnitudes for W1-W2 and W2-W3 are saved in the `allwise` dataframe.

These steps calculate and apply the necessary K-corrections for the W1, W2, and W3 magnitudes/colors, depending on the object's redshift and type, and store the results in the `allwise` dataframe for further analysis.

<a name='pp-star'/>

### Estimating total stellar mass from corrected W1 magnitude and W1-W2 color

```python
    w1w2_sat_top = wm.clipping_dist(w1w2_kcorrected, 0.6)                           
    w1w2_sat_complete = wm.clipping_dist(w1w2_sat_top, -0.2, greater_than=False)

    allwise['W1_abs'] = np.median(w1abs, axis=1)
    allwise['W1-W2_clipped'] = np.median(w1w2_sat_complete, axis=1)

    log_sm = wm.wise_to_logsm(w1abs, w1w2_sat_complete)

    allwise['prior_logSM'] = np.median(log_sm, axis=1)

    log_sm_res = wm.wise_to_logsm(w1abs, w1w2_sat_complete, resolved=True)         

    allwise['prior_logSMres'] = np.median(log_sm_res, axis=1)

    log_sm[np.where(((allwise['ex']==b'5') | (allwise['ex']==b'4')) & (allwise['W2-W3_kcor']<w2w3_limit))[0]] = log_sm_res[np.where(((allwise['ex']==b'5') | (allwise['ex']==b'4')) & (allwise['W2-W3_kcor']<w2w3_limit))[0]]

    allwise['logSM'] = np.median(log_sm, axis=1)
    
    low_sm = 6.5            
    high_sm = 13                                                                    
                                                                                    
    log_sm_mask = (allwise['logSM']>=low_sm) & (allwise['logSM']<=high_sm)

    log_sm = np.delete(log_sm, np.where(~log_sm_mask)[0], axis=0)       
    w2w3_kcorrected = np.delete(w2w3_kcorrected, np.where(~log_sm_mask)[0], axis=0)
    allwise = allwise[log_sm_mask]                                                     

    object_condition = (allwise['NED_TYPE']==b'RadioS') | (allwise['NED_TYPE']==b'QSO')
    color_condition_1 = (allwise['W1-W2_kcor']>0.8) & (allwise['W2-W3_kcor']<2.2)
    color_condition_2 = (allwise['W1-W2_kcor']>wm.w1w2_treshold_qso(allwise['W2-W3_kcor'])) & (allwise['W2-W3_kcor']>=2.2) & (allwise['W2-W3_kcor']<=4.4)
    
    allwise_estim_cond = ~(object_condition | color_condition_1 | color_condition_2)
    allwise_uplim_cond = object_condition | color_condition_1 | color_condition_2
```

1. **Clipping the W1-W2 Color**:
   - `w1w2_sat_top = wm.clipping_dist(w1w2_kcorrected, 0.6)`  
     This applies a (upper) clipping operation to the `w1w2_kcorrected` values to limit the W1-W2 color between -0.2 and 0.6 (typical for M/L ratios).

   - `w1w2_sat_complete = wm.clipping_dist(w1w2_sat_top, -0.2, greater_than=False)`  
     Further (lower) clipping is applied to ensure that values are restricted between -0.2 and 0.6.

2. **Assigning Median Values**:
   - `allwise['W1_abs'] = np.median(w1abs, axis=1)`  
     The median value of the W1 absolute magnitudes is computed and stored in the `allwise` dataframe.

   - `allwise['W1-W2_clipped'] = np.median(w1w2_sat_complete, axis=1)`  
     Similarly, the median of the clipped W1-W2 values is computed and stored.

3. **Calculating Stellar Mass (logSM)**:
   - `log_sm = wm.wise_to_logsm(w1abs, w1w2_sat_complete)`  
     The logarithmic stellar mass (`logSM`) is calculated using the W1 absolute magnitude (`w1abs`) and the clipped W1-W2 color (`w1w2_sat_complete`).

   - `allwise['prior_logSM'] = np.median(log_sm, axis=1)`  
     The median of the `log_sm` values is saved as the `prior_logSM` in the `allwise` dataframe.

4. **Calculating Resolved Stellar Mass**:
   - `log_sm_res = wm.wise_to_logsm(w1abs, w1w2_sat_complete, resolved=True)`  
     A resolved version of the stellar mass (`log_sm_res`) is computed, taking into account the resolved sources.

   - `allwise['prior_logSMres'] = np.median(log_sm_res, axis=1)`  
     The median of the resolved stellar mass (`log_sm_res`) is stored as `prior_logSMres` in the `allwise` dataframe.

5. **Updating Stellar Mass for Specific Conditions**:
   - The `log_sm` values are updated for objects that meet certain conditions (like specific `ex` values and W2-W3 color conditions). This ensures that the resolved stellar mass (`log_sm_res`) is used for these objects.
   
   - `allwise['logSM'] = np.median(log_sm, axis=1)`  
     The updated `logSM` is stored in the `allwise` dataframe after the changes.

6. **Masking Stellar Mass**:
   - `low_sm = 6.5`, `high_sm = 13`  
     These are the lower and upper bounds for stellar mass (`logSM`).

   - `log_sm_mask = (allwise['logSM']>=low_sm) & (allwise['logSM']<=high_sm)`  
     A mask is created for `logSM` values within the specified range.

   - `log_sm = np.delete(log_sm, np.where(~log_sm_mask)[0], axis=0)`  
     The `log_sm` values outside the defined range are removed.

   - `w2w3_kcorrected = np.delete(w2w3_kcorrected, np.where(~log_sm_mask)[0], axis=0)`  
     The corresponding `w2w3_kcorrected` values are also deleted based on the `log_sm_mask`.

   - `allwise = allwise[log_sm_mask]`  
     The `allwise` dataframe is filtered using the mask, removing rows outside the defined stellar mass range.

7. **Conditions for Specific Object Types**:
   - `object_condition = (allwise['NED_TYPE']==b'RadioS') | (allwise['NED_TYPE']==b'QSO')`  
     A condition is created to identify objects that are of type `RadioS` or `QSO`.

   - `color_condition_1 = (allwise['W1-W2_kcor']>0.8) & (allwise['W2-W3_kcor']<2.2)`  
     A condition for objects with `W1-W2` greater than 0.8 and `W2-W3` less than 2.2.

   - `color_condition_2 = (allwise['W1-W2_kcor']>wm.w1w2_treshold_qso(allwise['W2-W3_kcor'])) & (allwise['W2-W3_kcor']>=2.2) & (allwise['W2-W3_kcor']<=4.4)`  
     A second condition for objects with `W1-W2` above a threshold and `W2-W3` between 2.2 and 4.4.

8. **Filtering Based on Conditions**:
   - `allwise_estim_cond = ~(object_condition | color_condition_1 | color_condition_2)`  
     This defines the condition for objects that do not meet any of the specified conditions (i.e., objects for which the K-correction will be applied).

   - `allwise_uplim_cond = object_condition | color_condition_1 | color_condition_2`  
     This defines the condition for objects that meet any of the specified conditions (objects for which upper limits will be applied).

<a name='pp-agn'/>

### AGN compensation

```python
    w1w2_for_agn = allwise['W1-W2_obs']
    w1w2_for_agn[w1w2_for_agn>1.2] = 1.2
    w1w2_for_agn[w1w2_for_agn<0.5] = 0.5

    agn_frac_dirty = wm.agn_fraction(w1w2_for_agn)
    agn_frac_ready = np.where(allwise_estim_cond, 1, agn_frac_dirty)

    allwise['AGN_FRACTION'] = agn_frac_ready
```

1. **W1-W2 for AGN Calculation**:
   - `w1w2_for_agn = allwise['W1-W2_obs']`  
     Extracts the observed W1-W2 color from the `allwise` data frame.

   - `w1w2_for_agn[w1w2_for_agn > 1.2] = 1.2`  
     Limits the W1-W2 color to a maximum value of 1.2 to ensure that it does not exceed this threshold.

   - `w1w2_for_agn[w1w2_for_agn < 0.5] = 0.5`  
     Sets a lower bound for the W1-W2 color, ensuring that values less than 0.5 are adjusted to 0.5.

2. **AGN Fraction Calculation**:
   - `agn_frac_dirty = wm.agn_fraction(w1w2_for_agn)`  
     Computes the AGN fraction based on the adjusted W1-W2 color using the `agn_fraction` function.

3. **Final AGN Fraction**:
   - `agn_frac_ready = np.where(allwise_estim_cond, 1, agn_frac_dirty)`  
     If `allwise_estim_cond` is True, sets the AGN fraction to 1; otherwise, it uses the computed `agn_frac_dirty` values.

4. **Storing AGN Fraction**:
   - `allwise['AGN_FRACTION'] = agn_frac_ready`  
     Stores the final AGN fraction in the `AGN_FRACTION` column of the `allwise` data frame.

<a name='pp-morph'/>

### Estimating T-type from corrected W2-W3 color

```python
    cond_change_t = (allwise_estim_cond) & ((allwise['T']==no_data) | (allwise['T']>8) | (allwise['T']<-5))     
    w2w3_to_use = w2w3_kcorrected[np.where(cond_change_t)[0]]              
    new_t_value = wm.w2w3_to_morph(w2w3_to_use)                

    t_value_dist = wm.array_montecarlo(allwise['T'], np.zeros(len(allwise['T'])), n=mc_size)  
    t_value_dist[cond_change_t] = new_t_value

    allwise['T_USED'] = -99                                                                                                 
    allwise['T_USED'] = np.where(allwise_estim_cond, np.median(t_value_dist, axis=1), allwise['T_USED'])

    allwise['T_QUALITY'] = 0
    allwise['T_QUALITY'] = np.where(cond_change_t, 1, allwise['T_QUALITY'])
    allwise['T_QUALITY'] = np.where(allwise_uplim_cond, 2, allwise['T_QUALITY'])

    var_names = [
        'w1', 'w2', 'w3', 'w1abs', 'w1w2', 'w2w3',
        'e_sources', 'l_sources', 's_sources', 'no_type_sources',
        'w1w2_kcorrected', 'w1w2_kcors', 'w1w2_no_type', 'w1w2_sat_complete', 'w1w2_sat_top',
        'w2w3_kcorrected', 'w2w3_kcors', 'w2w3_no_type', 'w2w3_to_use'
    ]
    
    for var_name in var_names:
        try:
            del globals()[var_name] 
            if verbose:
                print(f"Deleted {var_name}")
        except KeyError:
            if verbose:
                print(f"{var_name} doesn't exist, skipping")
```

1. **Condition for Changing T-Type**:
   - `cond_change_t = (allwise_estim_cond) & ((allwise['T'] == no_data) | (allwise['T'] > 8) | (allwise['T'] < -5))`  
     Creates a condition to identify sources where the T-type value is either missing (`no_data`), out of the valid range (>8 or < -5).

2. **Selecting W2-W3 Color**:
   - `w2w3_to_use = w2w3_kcorrected[np.where(cond_change_t)[0]]`  
     Filters the corrected W2-W3 color using the condition `cond_change_t` to select the sources that require a new T-type.

3. **Calculating New T-Value**:
   - `new_t_value = wm.w2w3_to_morph(w2w3_to_use)`  
     Calculates new T-type values for the selected sources using the `w2w3_to_morph` function, based on the W2-W3 color.

4. **Generating Monte Carlo Distribution for T-Values**:
   - `t_value_dist = wm.array_montecarlo(allwise['T'], np.zeros(len(allwise['T'])), n=mc_size)`  
     Creates a Monte Carlo simulation for the existing T-values with Gaussian distributions.

   - `t_value_dist[cond_change_t] = new_t_value`  
     Replaces the T-values that require change with the newly calculated T-values.

5. **Assigning New T-Values to DataFrame**:
   - `allwise['T_USED'] = -99`  
     Initializes the 'T_USED' column with a default value of -99.

   - `allwise['T_USED'] = np.where(allwise_estim_cond, np.median(t_value_dist, axis=1), allwise['T_USED'])`  
     Assigns the median of the Monte Carlo distribution to the `T_USED` column for sources meeting the `allwise_estim_cond` condition.

6. **Assigning T-Quality**:
   - `allwise['T_QUALITY'] = 0`  
     Initializes the 'T_QUALITY' column with a default value of 0.

   - `allwise['T_QUALITY'] = np.where(cond_change_t, 1, allwise['T_QUALITY'])`  
     Sets the T-quality to 1 for sources that required a change in T-type.

   - `allwise['T_QUALITY'] = np.where(allwise_uplim_cond, 2, allwise['T_QUALITY'])`  
     Sets the T-quality to 2 for sources with upper-limit conditions.

7. **Deleting Temporary Variables**:
   - Loops through a list of variable names (`var_names`) and attempts to delete them from memory if they exist, printing the result:
     - `del globals()[var_name]`  
     - `if verbose: print(f"Deleted {var_name}")`
     - If the variable does not exist, prints a message:  
       - `if verbose: print(f"{var_name} doesn't exist, skipping")`

<a name='pp-mbh'/>

### Obtaining B/T from T-type, obtaining bulge mass from B/T and total stellar mass and then MBH

```python
    allwise['BT'] = no_data
    allwise['BT'] = np.where(allwise_uplim_cond,1, allwise['BT'])

    bulge_frac = wm.morph_to_bulge_ratio(t_value_dist)                                         
    allwise['BT'] = np.where(allwise_estim_cond, np.median(bulge_frac, axis=1), allwise['BT'])

    bf_all = wm.array_montecarlo(np.ones(len(allwise)), np.zeros(len(allwise)), n=mc_size)   
    bf_all[allwise_estim_cond] = bulge_frac[allwise_estim_cond]

    log_bm = np.log10(bf_all) + log_sm                                
    log_sm_agn_cleaned = np.log10(allwise['AGN_FRACTION'])[:,None] + log_bm
  
    log_mbh = wm.bulge_to_mbh(log_bm,mc=True,n=mc_size)
    log_mbh_cleaned = wm.bulge_to_mbh(log_sm_agn_cleaned,mc=True,n=mc_size)

    comp_mbh = wm.comp_mbh(log_mbh)                                   
    comp_mbh_cleaned = wm.comp_mbh(log_mbh_cleaned)

    allwise['logMBH'] = np.median(comp_mbh, axis=1)       
    allwise['low_logMBH'], allwise['high_logMBH'] = np.percentile(comp_mbh_cleaned, [16,84], axis=1)

    allwise['logMBH_AGN_Cleaned'] = np.median(comp_mbh, axis=1)         
    allwise['low_logMBH_AGN_Cleaned'], allwise['high_logMBH_AGN_Cleaned'] = np.percentile(comp_mbh_cleaned, [16,84], axis=1)
```

1. **Initializing B/T Column**:
   - `allwise['BT'] = no_data`  
     Initializes the 'BT' (bulge-to-total ratio) column with a default value `no_data`.

   - `allwise['BT'] = np.where(allwise_uplim_cond, 1, allwise['BT'])`  
     Sets the 'BT' value to 1 for sources that meet the `allwise_uplim_cond` condition.

2. **Calculating Bulge Fractions**:
   - `bulge_frac = wm.morph_to_bulge_ratio(t_value_dist)`  
     Calculates bulge fractions using the `morph_to_bulge_ratio` function, based on the Monte Carlo distribution of T-values.

   - `allwise['BT'] = np.where(allwise_estim_cond, np.median(bulge_frac, axis=1), allwise['BT'])`  
     Updates the 'BT' column with the median of the bulge fractions for sources meeting the `allwise_estim_cond` condition.

3. **Monte Carlo Simulation for Bulge Fractions**:
   - `bf_all = wm.array_montecarlo(np.ones(len(allwise)), np.zeros(len(allwise)), n=mc_size)`  
     Generates a Monte Carlo simulation for bulge ratios, assuming a uniform distribution.

   - `bf_all[allwise_estim_cond] = bulge_frac[allwise_estim_cond]`  
     Overwrites the Monte Carlo bulge ratios with the previously calculated bulge fractions for sources that meet the `allwise_estim_cond` condition.

4. **Calculating Log Bulge Mass**:
   - `log_bm = np.log10(bf_all) + log_sm`  
     Calculates the log of the bulge mass by adding the log of the bulge fraction to the log of stellar mass (`log_sm`).

5. **Calculating Log Stellar Mass for AGN**:
   - `log_sm_agn_cleaned = np.log10(allwise['AGN_FRACTION'])[:,None] + log_bm`  
     Calculates the log stellar mass for AGN sources, adjusting for the AGN fraction.

6. **Calculating Log Black Hole Mass (MBH)**:
   - `log_mbh = wm.bulge_to_mbh(log_bm, mc=True, n=mc_size)`  
     Calculates the log of the black hole mass (`log_mbh`) based on the bulge mass (`log_bm`) using the `bulge_to_mbh` function.

   - `log_mbh_cleaned = wm.bulge_to_mbh(log_sm_agn_cleaned, mc=True, n=mc_size)`  
     Calculates the cleaned log black hole mass (`log_mbh_cleaned`) based on the adjusted stellar mass for AGN sources.

7. **Compensating for Empirical Black Hole Mass**:
   - `comp_mbh = wm.comp_mbh(log_mbh)`  
     Compensates the black hole mass (`log_mbh`) using empirical corrections via the `comp_mbh` function.

   - `comp_mbh_cleaned = wm.comp_mbh(log_mbh_cleaned)`  
     Compensates the cleaned black hole mass (`log_mbh_cleaned`) using the empirical corrections.

8. **Saving Results**:
   - `allwise['logMBH'] = np.median(comp_mbh, axis=1)`  
     Stores the median of the compensated black hole mass in the `logMBH` column.

   - `allwise['low_logMBH'], allwise['high_logMBH'] = np.percentile(comp_mbh_cleaned, [16, 84], axis=1)`  
     Stores the 16th and 84th percentiles of the compensated black hole mass in the `low_logMBH` and `high_logMBH` columns, respectively.

   - `allwise['logMBH_AGN_Cleaned'] = np.median(comp_mbh, axis=1)`  
     Stores the median of the compensated black hole mass (AGN cleaned) in the `logMBH_AGN_Cleaned` column.

   - `allwise['low_logMBH_AGN_Cleaned'], allwise['high_logMBH_AGN_Cleaned'] = np.percentile(comp_mbh_cleaned, [16, 84], axis=1)`  
     Stores the 16th and 84th percentiles of the compensated black hole mass (AGN cleaned) in the `low_logMBH_AGN_Cleaned` and `high_logMBH_AGN_Cleaned` columns, respectively.

<a name='pp-final'/>

### Final steps and saving results

```python
    allwise['MBHWISEUPLIM'] = 0
    allwise['MBHWISEUPLIM'] = np.where(allwise_uplim_cond, 1, allwise['MBHWISEUPLIM'])

    allwise['MBHWISEUPLIM'] = 0
    allwise['MBHWISEUPLIM'] = np.where(allwise_uplim_cond, 1, allwise['MBHWISEUPLIM'])
    phot_info = [x[:-1] for x in allwise['qph']]
    ex_info = allwise['ex']                             
    mbh_info = allwise['MBHWISEUPLIM'].astype(str)
    k_quality = allwise['K_QUALITY'].astype(str)
    t_quality = allwise['T_QUALITY'].astype(str)

    quality_flag = []
    for i in np.arange(len(phot_info)):
        str_info = phot_info[i] + ex_info[i] + mbh_info[i] + k_quality[i] + t_quality[i]
        quality_flag.append(str_info)

    allwise['QF'] = quality_flag 

    mbh_non_outliers = allwise['logMBH']>=5
    non_reject_sources = allwise['W2-W3_kcor']<=4.4

    final_allwise = allwise[mbh_non_outliers & non_reject_sources]

    size_after_algorithm = len(allwise)
    to_add = size_sub_sample - size_after_algorithm

    rejected += to_add

    cols = ['W1-W2_obs','W2-W3_obs','logSFR','low_logSFR','high_logSFR','SFR_Alert','K_QUALITY','W1-W2_kcor_f','W2-W3_kcor_f','W1-W2_kcor','W2-W3_kcor','W1_abs','W1-W2_clipped','prior_logSM','prior_logSMres','logSM','BT','AGN_FRACTION','T_USED','T_QUALITY','logMBH','low_logMBH','high_logMBH', 'logMBH_AGN_Cleaned', 'low_logMBH_AGN_Cleaned', 'high_logMBH_AGN_Cleaned' ,'MBHWISEUPLIM','QF']

    for col in cols:
        input_sample[col] = (np.ones(len(input_sample))*no_data).astype(allwise[col].dtype)

    input_sample.loc[final_allwise['INTERNAL_ID']] = final_allwise
    
    del allwise, bf_all, bulge_frac, log_bm, log_mbh, log_sm, comp_mbh, new_t_value, t_value_dist
    gc.collect()
    
    if index==0:
        end_time = time.time()
        elapsed_time = end_time - start_time
        print('Estimated total time: {} minutes'.format(np.around((elapsed_time*len(rows)/60)+3.5, decimals=1)))
        print('Iteration from row {} to {} out of {} rows ({}%)'.format(rows[index], rows[index+1], rows[-1], np.around(((rows[index]+rows[index+1])/2)/rows[-1]*100, decimals=2)))

input_sample  = input_sample[(input_sample['logMBH']!=no_data) & (input_sample['logMBH']>=5)]

print('Succesfully finished!')
print('Total rejected sources: {}'.format(rejected))

if save_csv:
    input_sample.write(directory[:-5]+'-w2m.csv')
else:
    input_sample.write(directory[:-5]+'-w2m.fits')
```

1. **Setting the `MBHWISEUPLIM` Column**:
   - `allwise['MBHWISEUPLIM'] = 0`  
     Initializes the `MBHWISEUPLIM` column to 0.
   
   - `allwise['MBHWISEUPLIM'] = np.where(allwise_uplim_cond, 1, allwise['MBHWISEUPLIM'])`  
     Sets the `MBHWISEUPLIM` value to 1 for sources that meet the `allwise_uplim_cond` condition.

2. **Combining Photometric, Extension, and Quality Information**:
   - `phot_info = [x[:-1] for x in allwise['qph']]`  
     Extracts photometric quality information from the 'qph' column.
   
   - `ex_info = allwise['ex']`  
     Retrieves the extension flag (`ex`) column.
   
   - `mbh_info = allwise['MBHWISEUPLIM'].astype(str)`  
     Converts the `MBHWISEUPLIM` values to strings for concatenation.
   
   - `k_quality = allwise['K_QUALITY'].astype(str)`  
     Converts the `K_QUALITY` values to strings.
   
   - `t_quality = allwise['T_QUALITY'].astype(str)`  
     Converts the `T_QUALITY` values to strings.

3. **Creating the Quality Flag**:
   - `quality_flag = []`  
     Initializes an empty list to store the quality flag.
   
   - A loop iterates over all sources to concatenate their photometric, extension, MBHWISE, K-quality, and T-quality information:
     ```python
     for i in np.arange(len(phot_info)):
         str_info = phot_info[i] + ex_info[i] + mbh_info[i] + k_quality[i] + t_quality[i]
         quality_flag.append(str_info)
     ```
   
   - `allwise['QF'] = quality_flag`  
     Stores the concatenated quality flags in the `QF` column.

4. **Filtering Non-Outliers and Non-Reject Sources**:
   - `mbh_non_outliers = allwise['logMBH'] >= 5`  
     Creates a mask for sources with `logMBH` values greater than or equal to 5.
   
   - `non_reject_sources = allwise['W2-W3_kcor'] <= 4.4`  
     Creates a mask for sources with `W2-W3_kcor` values less than or equal to 4.4.

   - `final_allwise = allwise[mbh_non_outliers & non_reject_sources]`  
     Filters the `allwise` dataframe to keep only sources that meet both conditions.

5. **Tracking the Sample Size and Rejected Sources**:
   - `size_after_algorithm = len(allwise)`  
     Stores the size of the `allwise` dataframe after applying the algorithm.
   
   - `to_add = size_sub_sample - size_after_algorithm`  
     Calculates the number of sources to be rejected.

   - `rejected += to_add`  
     Updates the `rejected` count with the number of sources rejected.

6. **Populating `input_sample` with Final Data**:
   - The list `cols` defines the columns to be added to `input_sample`.
   - For each column in `cols`, initializes the column in `input_sample` with `no_data` values, matching the datatype of the corresponding column in `allwise`.
   - `input_sample.loc[final_allwise['INTERNAL_ID']] = final_allwise`  
     Adds the filtered `final_allwise` data to `input_sample`.

7. **Memory Management**:
   - `del allwise, bf_all, bulge_frac, log_bm, log_mbh, log_sm, comp_mbh, new_t_value, t_value_dist`  
     Deletes unnecessary variables to free up memory.
   
   - `gc.collect()`  
     Forces garbage collection to release memory.

8. **Printing Execution Information**:
   - If it's the first iteration (`index == 0`), calculate and print the estimated total execution time and progress percentage.

9. **Final Filtering of `input_sample`**:
   - `input_sample = input_sample[(input_sample['logMBH'] != no_data) & (input_sample['logMBH'] >= 5)]`  
     Filters `input_sample` to exclude sources with no `logMBH` or `logMBH` less than 5.

10. **Printing Completion Message**:
    - `print('Succesfully finished!')`  
      Prints a success message after completing the process.

    - `print('Total rejected sources: {}'.format(rejected))`  
      Prints the total number of rejected sources.

11. **Saving the Data**:
    - If `save_csv` is `True`, the final `input_sample` is saved as a CSV file.
    - Otherwise, the data is saved as a FITS file.

---

<a name='Internal'/>

## Internal Pipeline

The **WISE2MBH internal pipeline** is more than just a private version of the public pipeline used for the **ETHER database**—it also serves as the primary testing environment. Every update and modification is first implemented in the **ETHER database** to identify potential issues in a real-world setting. This includes detecting unusual object populations, inconsistencies between runs, memory usage problems, and other unexpected behaviors.  

Because of this, the **public pipeline is always slightly outdated** compared to the internal version. Only when the internal pipeline reaches a stable state—where no significant changes occur between **ETHER runs**—is it adapted and released in the repository.  


There are several differences between the **public** and **internal** versions of the pipeline, including:  
- The specific columns created in the output.  
- Differences in how certain processes are executed.  
- Variations in variable names and data structures.  

The **internal pipeline** is designed to **overwrite** the **ETHER database**, while the **public pipeline** processes data from scratch to generate a sample.  

Not all internal scripts are included in this repository. In fact, **`internal.py`** is just one of several scripts used within the **ETHER database**. While you can modify `internal.py` to work on your system and perform the same tasks as `pipeline.py`, it will never replicate the full functionality of the internal system.

The content in this section is the follwing:

1. <a href="#pp-clean">ETHER cleaning process</a>
1. <a href="#pp-agncrit">Multiple AGN/QSO criteria</a>
1. <a href="#pp-col">Fundamental difference in column handling</a>
1. <a href="#pp-write">ETHER overwritting process</a>

---

<a name='pp-clean'/>

### ETHER cleaning process

```python
print('Cleaning old estimates from ETHER subsample ({})...'.format(ether_directory))

to_clean_id = [idx for idx, val in enumerate(ether['MBHPUB']) if val == 50]

columns_to_clean_1 = ['MBH','MBHLO','MBHHI','MBHSOURCE','MBHPUB','MBHLIM','MBHQUALITY']
columns_to_clean_2 = ['MBHWISE','MBHWISELO','MBHWISEHI','MBHWISEPUB','MBHWISESOURCE','MBHWISEUPLIM','MSTARWISE','BULGEFRACWISE','MBHWISEQUALITY']

for col in columns_to_clean_1:
    ether[col][to_clean_id] = no_data

for col in columns_to_clean_2:
    if col=='MBHWISEQUALITY':
        ether[col] = ether[col].astype(str)
        ether[col] = str(no_data)[:7]
    else:
        ether[col] = no_data

print('Values in ETHER columns cleaned: {}'.format(len(to_clean_id)))
print('All WISE2MBH columns were cleaned!')
```

1. **Printing the Cleaning Process Start Message**:  
   - `print('Cleaning old estimates from ETHER subsample ({})...'.format(ether_directory))`  
     Displays a message indicating that old estimates from the **ETHER subsample** are being cleaned.

2. **Identifying Entries to Clean**:  
   - `to_clean_id = [idx for idx, val in enumerate(ether['MBHPUB']) if val == 50]`  
     Creates a list of indices where the `MBHPUB` column has a value of **50**, meaning these entries need to be cleaned.

3. **Defining Columns to Clean**:  
   - `columns_to_clean_1` contains MBH-related columns that need to be reset.  
   - `columns_to_clean_2` includes WISE-based MBH estimates and other related data.

4. **Cleaning the First Set of Columns**:  
   - A loop iterates through `columns_to_clean_1`, setting values to `no_data` for entries marked in `to_clean_id`.  
     ```python
     for col in columns_to_clean_1:
         ether[col][to_clean_id] = no_data
     ```

5. **Cleaning the Second Set of Columns**:  
   - For each column in `columns_to_clean_2`:  
     - If the column is `'MBHWISEQUALITY'`, it is explicitly converted to a string and assigned a truncated `no_data` value.  
     - Otherwise, the entire column is set to `no_data`.  
     ```python
     for col in columns_to_clean_2:
         if col == 'MBHWISEQUALITY':
             ether[col] = ether[col].astype(str)
             ether[col] = str(no_data)[:7]
         else:
             ether[col] = no_data
     ```

6. **Printing the Cleaning Summary**:  
   - `print('Values in ETHER columns cleaned: {}'.format(len(to_clean_id)))`  
     Displays the number of entries that were cleaned.

   - `print('All WISE2MBH columns were cleaned!')`  
     Confirms that all relevant columns have been reset.

---

<a name='pp-agncrit'/>

### Multiple AGN/QSO criteria

While in the public version, object criteria is only this:

```python
object_condition = (allwise['NED_TYPE']==b'RadioS') | (allwise['NED_TYPE']==b'QSO')
```

in the internal version, it is more complex:

```python
object_condition = (allwise['AGNTYPE']==3) | (allwise['AGNTYPE']==4) | (allwise['AGNTYPE']==6) | (allwise['AGNTYPE']==7) | (allwise['AGNTYPE']==8) | (allwise['AGNTYPE']==9) | (allwise['AGNTYPE']==10) | (allwise['AGNTYPE']==22)

```

1. **Different Classification Criteria**  
   - The **public version** uses the `NED_TYPE` column to define `object_condition`, specifically selecting objects labeled as `b'RadioS'` (Radio Sources) or `b'QSO'` (AGNs or Quasars).  
   - The **internal version** relies on the `AGNTYPE` column, selecting objects with multiple AGN classifications (`3, 4, 6, 7, 8, 9, 10, 22`).

2. **Broader Selection in the Internal Version**  
   - The **public version** only includes **two** specific object types, leading to a more restrictive filtering.  
   - The **internal version** includes **eight** different `AGNTYPE` values, which is a more detailed AGN classification system. Once again, the meaning of each value is not shown.

3. **Column Source Difference**  
   - `NED_TYPE` (public version) is a classification from the NASA/IPAC Extragalactic Database (NED), which provides broad object categorizations based on external astronomical surveys.  
   - `AGNTYPE` (internal version) is a **custom classification scheme** used within the **ETHER database**, giving a more detailed breakdown of different AGN types.

4. **Greater Flexibility in the Internal Version**  
   - The **internal version** is more adaptable, allowing for finer categorization based on multiple AGN types.  
   - The **public version** is simpler but may miss specific AGN subtypes that are included in the internal dataset.

---

<a name='pp-col'/>

### Fundamental difference in column handling

While in the public version, column handling is done like this:

```python
cols = ['W1-W2_obs','W2-W3_obs','logSFR','low_logSFR','high_logSFR','SFR_Alert','K_QUALITY','W1-W2_kcor_f','W2-W3_kcor_f','W1-W2_kcor','W2-W3_kcor','W1_abs','W1-W2_clipped','prior_logSM','prior_logSMres','logSM','BT','AGN_FRACTION','T_USED','T_QUALITY','logMBH','low_logMBH','high_logMBH', 'logMBH_AGN_Cleaned', 'low_logMBH_AGN_Cleaned', 'high_logMBH_AGN_Cleaned' ,'MBHWISEUPLIM','QF']

for col in cols:
    input_sample[col] = (np.ones(len(input_sample))*no_data).astype(allwise[col].dtype)

input_sample.loc[final_allwise['INTERNAL_ID']] = final_allwise
```

in the internal version, it is done like this:

```python
cols = ['W1-W2_obs','W2-W3_obs','logSFR','low_logSFR','high_logSFR','SFR_Alert','K_QUALITY','W1-W2_kcor_f','W2-W3_kcor_f','W1-W2_kcor','W2-W3_kcor','W1_abs','W1-W2_clipped','prior_logSM','prior_logSMres','logSM','BT','AGN_FRACTION','T_USED','T_QUALITY','logMBH','low_logMBH','high_logMBH', 'logMBH_AGN_Cleaned', 'low_logMBH_AGN_Cleaned', 'high_logMBH_AGN_Cleaned' ,'MBHWISEUPLIM','MBHWISEQUALITY','QF']

if not np.isin('K_QUALITY',input_sample.colnames):
    for col in cols:
        input_sample[col] = (np.ones(len(input_sample))*no_data).astype(allwise[col].dtype)

input_sample.loc[final_allwise['INTERNAL_ID']] = final_allwise
```

1. **Additional Column in the Internal Version (`MBHWISEQUALITY`)**  
   - The internal version includes the `MBHWISEQUALITY` column, which is missing from the public version.  
   - This column likely provides a quality assessment for the `MBHWISE` estimates, adding an extra layer of information that is not available in the public dataset.
   - The values that `MBHWISEQUALITY` can be are also shown in the code, but the true meaning and use of them is not shown.

2. **Conditional Check for `K_QUALITY` in the Internal Version**  
   - The internal version first checks if `'K_QUALITY'` exists in `input_sample` before initializing new columns:  
     ```python
     if not np.isin('K_QUALITY', input_sample.colnames):
     ```  
   - If `K_QUALITY` is missing, only then does it initialize all the columns.  
   - This prevents unnecessary overwriting and ensures consistency with an existing dataset.  
   - The public version does **not** perform this check, meaning it always initializes the columns, potentially overwriting existing values.

3. **Column Initialization Strategy**  
   - In the **internal version**, column initialization depends on whether `K_QUALITY` exists in `input_sample`. If it does, the columns are not reinitialized.  
   - In the **public version**, the columns are always initialized, which might introduce redundant operations or overwrite existing data.

4. **Handling of `MBHWISEQUALITY`**  
   - The public version lacks `MBHWISEQUALITY`, meaning it does not track quality metrics for `MBHWISE`, potentially making the dataset less reliable in certain use cases.

5. **Overall Purpose Difference**  
   - The **internal version** is built to work with the **ETHER database**, ensuring consistency by checking existing column structures before modifying `input_sample`.  
   - The **public version** assumes a clean dataset and initializes columns without verification, ensuring that the output is standardized for external users.

---

<a name='pp-write'/>

### ETHER overwritting process

```python
input_sample  = input_sample[(input_sample['logMBH']!=no_data) & (input_sample['logMBH']>=5)]

print('Succesfully finished!')
print('Total rejected sources: {}'.format(rejected))

print('Overwriting ETHER subsample ({})...'.format(ether_directory))
new_mbh_id = (input_sample['MBH']==no_data) | (input_sample['MBHPUB']==50)

master_id = input_sample['SUBSAMPLE_ID'][new_mbh_id]  
cat_id = new_mbh_id 

ether['MBH'][master_id] = input_sample['logMBH'][cat_id]
ether['MBHLO'][master_id] = input_sample['low_logMBH'][cat_id]
ether['MBHHI'][master_id] = input_sample['high_logMBH'][cat_id]
ether['MBHSOURCE'][master_id] = 10
ether['MBHPUB'][master_id] = 50
ether['MBHQUALITY'][master_id] = input_sample['MBHWISEQUALITY'][cat_id]
ether['MBHLIM'][master_id] = input_sample['MBHWISEUPLIM'][cat_id]

master_id = input_sample['SUBSAMPLE_ID']

ether['MBHWISE'][master_id] = input_sample['logMBH']
ether['MBHWISELO'][master_id] = input_sample['low_logMBH']
ether['MBHWISEHI'][master_id] = input_sample['high_logMBH']
ether['MBHWISE_AGNCLEANED'][master_id] = input_sample['logMBH_AGN_Cleaned']
ether['MBHWISELO_AGNCLEANED'][master_id] = input_sample['low_logMBH_AGN_Cleaned']
ether['MBHWISEHI_AGNCLEANED'][master_id] = input_sample['high_logMBH_AGN_Cleaned']
ether['SFRWISE'][master_id] = input_sample['logSFR']
ether['SFRWISELO'][master_id] = input_sample['low_logSFR']
ether['SFRWISEHI'][master_id] = input_sample['high_logSFR']
ether['SFRWISEALERT'][master_id] = input_sample['SFR_Alert']
ether['MBHWISEPUB'][master_id] = 50
ether['MBHWISESOURCE'][master_id] = 10
ether['MBHWISEUPLIM'][master_id] = input_sample['MBHWISEUPLIM']
ether['MSTARWISE'][master_id] = input_sample['logSM']
ether['BULGEFRACWISE'][master_id] = input_sample['BT']
ether['MBHWISEQUALITY'][master_id] = input_sample['QF']

new_mbh = len(ether[ether['MBHPUB']==50]['MBH'])
total_mbh = len(ether[ether['MBHWISEPUB']==50]['MBHWISE'])

print('New MBH estimations from WISE: {}'.format(new_mbh))
print('Total MBH estimations from WISE: {}'.format(total_mbh))

ether.write(ether_directory, overwrite=True)
```

1. **Filter Valid MBH Estimates**:  
   - `input_sample = input_sample[(input_sample['logMBH'] != no_data) & (input_sample['logMBH'] >= 5)]`  
     Filters out entries where the `logMBH` value is either missing (`no_data`) or below a threshold of 5, ensuring only valid estimates are included.

2. **Print Completion Message**:  
   - `print('Succesfully finished!')`  
     Displays a message confirming the successful completion of the filtering process.
   - `print('Total rejected sources: {}'.format(rejected))`  
     Prints the number of sources rejected during the filtering process.

3. **Print Overwriting Message**:  
   - `print('Overwriting ETHER subsample ({})...'.format(ether_directory))`  
     Indicates that the process is now updating the **ETHER subsample** with new data.

4. **Identify Entries for MBH Update**:  
   - `new_mbh_id = (input_sample['MBH'] == no_data) | (input_sample['MBHPUB'] == 50)`  
     Identifies rows where the `MBH` is missing (`no_data`) or where the `MBHPUB` value is 50, which indicates that the data is from a WISE-based estimate.
   - `master_id = input_sample['SUBSAMPLE_ID'][new_mbh_id]`  
     Extracts the `SUBSAMPLE_ID` of the entries that require updating.
   - `cat_id = new_mbh_id`  
     Stores the condition used to identify the entries to update.

5. **Update ETHER-Related Columns**:  
   - `ether['MBH'][master_id] = input_sample['logMBH'][cat_id]`  
     Updates the `MBH` column in the ETHER database with the new logMBH values.
   - Similarly, other ETHER-related columns such as `MBHLO`, `MBHHI`, `MBHSOURCE`, `MBHPUB`, `MBHQUALITY`, and `MBHLIM` are updated with corresponding values from the `input_sample`.

6. **Update WISE-Based MBH Columns**:  
   - The code updates columns for **WISE-based MBH estimates**, including:
     - `MBHWISE`, `MBHWISELO`, `MBHWISEHI` (WISE-based MBH estimates).
     - Other related columns such as `MBHWISE_AGNCLEANED`, `SFRWISE`, and `SFRWISEALERT`.
     - Quality control columns like `MBHWISEQUALITY`.

7. **Print New MBH Estimation Summary**:  
   - `new_mbh = len(ether[ether['MBHPUB'] == 50]['MBH'])`  
     Counts how many new **MBH estimations** were made using the WISE data (entries where `MBHPUB` equals 50).
   - `total_mbh = len(ether[ether['MBHWISEPUB'] == 50]['MBHWISE'])`  
     Counts how many **total WISE-based MBH estimations** exist in the ETHER database.
   - `print('New MBH estimations from WISE: {}'.format(new_mbh))`  
     Prints the number of new MBH estimations.
   - `print('Total MBH estimations from WISE: {}'.format(total_mbh))`  
     Prints the total number of WISE-based MBH estimations in the ETHER database.

8. **Save the Updated ETHER Database**:  
   - `ether.write(ether_directory, overwrite=True)`  
     Saves the updated ETHER database, overwriting the existing file at the specified directory.

---