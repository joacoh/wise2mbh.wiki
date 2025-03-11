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

## Public Pipeline

The **WISE2MBH** public pipeline is designed to function on any system that meets the required Python version and dependencies. These requirements are clearly outlined [here](https://github.com/joacoh/wise2mbh?tab=readme-ov-file#instalation).  

This section provides a detailed breakdown of the pipeline’s functionality, explaining each code segment as it appears in the original file.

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

### Importing and Depuring initial sample

```python
input_sample = Table.read(directory)

size_before_depure = len(input_sample)
print(f'Size before depure: {size_before_depure}')

allowed_z = input_sample[input_sample['Z']!=0]                                                  #Masking of null redshifts
qph_list = input_sample['qph'].tolist()                                                         #Extract quality flags
null_phot = ['X', 'Z']                                                                          #Null and uplim values in W bands
not_null_quality = [not any(letter in qph[:-1] for letter in null_phot) for qph in qph_list]    #Test quality flags

input_sample = allowed_z[not_null_quality].copy()                                               #Keep non-null values in quality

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
   - `input_sample['NED_TYPE'] = 'Unknown'`  
     Initializes a column for NED object types, setting the value as 'Unknown'.
   - `input_sample['T'] = no_data`  
     Adds a column 'T' initialized to a placeholder value (`no_data`).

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


## Internal Pipeline