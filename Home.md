[[images/logo.png]]

1. <a href="#what">What Is WISE2MBH?</a>
1. <a href="#how">What WISE2MBH Does?</a>
1. <a href="#problem">What Problem Does WISE2MBH Solve?</a>

<a name="what" />

## What Is WISE2MBH?

In astronomy, many times you will need an estimate of the mass of a super massive black hole (SMBH). There are many reasons for that, and in most cases, this estimate **needs** to be indepdently derived, i.e., not calculated with the same data or procdures you are using in your own analysis. The problem comes when you have to decide which estimator to trust and if that estimator in particular can be used for a variety of objects. WISE2MBH is a pipeline that uses cataloged data from the Wide-field Infrared Survey Explorer (WISE) to obtain black hole mass (MBH) estimates for SMBHs. It it based on the same idea as a simple scaling relation, i.e., that important physical properties of galaxies present strong trends. In this case, the pipeline starts by estimating the total stellar mass of a galaxy to then scale it down to the MBH.

<a name="how" />

## What WISE2MBH Does?

[[images/diagram.png]]

WISE2MBH pipeline is designed to work in the following order:
* Depure the initial sample to use.
* Classify objects between regular galaxies or AGN/QSO.
* Estimate star formation rate (SFR) from observed W3 magnitude and W2-W3 color.
* Calculate K-corrections for W1, W2 and W3 magnitudes.
* Estimate total stellar mass from corrected W1 magnitude and W1-W2 color.
* Estimate morphological type (T-type) from corrected W2-W3 color.
* Obtain the bulge-to-total ratio (B/T) from the T-type.
* Obtain the bulge mass from the total stellar mass and the B/T.
* Estimate the MBH from the bulge mass.

Also, a black hole mass function (BHMF) can be calculated if you have a large enough sample in a certain volume (>100 Mpc). Several BHMFs were presented in the original paper.

<a name="problem" />

## What Problem Does WISE2MBH Solve?

Learn more about [[How It Works]] and [[How To Use]].
