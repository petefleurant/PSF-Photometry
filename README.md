# PSF-Photometry

<<<<<<< HEAD
MAOPhot 1.2.2
Welcome to MAOPhot 1.2.2, a PSF photometry tool built with Astropy 7.1.1 and Photutils 2.3.0.

Version 1.2.2 Changes
1)	Added much needed check for saturated (above linearity limit) target, check, and comp stars when calling Photometry-->Get Comparison Stars
Version 1.2.1 Changes
1)	Fixed problem when reloading photometry data

Version 1.2.0 Changes
1)	New feature: Multi-color photometry
Adds support for 3-color and 4-color transformed reports. Analysis uses the AAVSO-recommended iterative solution, following the approach used by AAVSO TransformApplier (v2.7.1).
MAOPhot applies the AAVSO-recommended transformation coefficients.
MAOPhot requires the following coefficients:
=======
## MAOPhot 1.3.0
>>>>>>> revision1.3.0

Welcome to MAOPhot 1.3.0, a PSF photometry tool built with Astropy 8.0.2 and Photutils 3.1.0.

Download: [MAOPhot 1.3.0 release](https://github.com/petefleurant/PSF-Photometry/releases/tag/v1.3.0)

### Version 1.3.0 Changes

1) Upgraded to Astropy 8.0.2 and Photutils 3.1.0, which make PSF photometry faster.
2) Photometry → Get Comparison Stars now gets VSX variables directly from the AAVSO, with VizieR as a backup.
3) VizieR queries try several mirrors in turn (Harvard, South Africa, then CDS Strasbourg), so an outage at one site does not stop Get Comparison Stars. The console shows which mirror answered.
4) APASS DR9 and APASS DR10 comparison stars now work for B, V, SR and SI images, and APASS DR10 also for R and I (see Technical Notes in the help file). APASS DR9 has no R or I magnitudes; use AAVSO or APASS DR10 for those. Catalog uncertainties are now reported as CREFERR and KREFERR.
5) APASS comparison labels are now based on the star’s V magnitude, so a label names the same star in every filter (e.g., 107B for APASS DR9, 107A for APASS DR10; stars with the same label are numbered 107B_1, 107B_2, …). The labels are saved in MAOPhot_APASS_DR9_labels.csv or MAOPhot_APASS_DR10_labels.csv in the image folder, so keep all images of a field, in every filter, in the same folder. Delete the file to start the numbering over.
6) After upgrading: APASS labels from earlier versions no longer match. Run Photometry → Get Comparison Stars again and re-enter Use Check Star and Select Comp Stars from the new labels.
7) The report’s CHART field now names the comparison sequence actually used: the AAVSO chart ID, or the catalog name (e.g., APASS DR9). With APASS, NOTES also names the catalog (e.g., COMPS=APASS DR9 II/336). For a photometry .csv made by an earlier version, run Get Comparison Stars again.
8) The target is now matched to the detection closest to its VSX position (or to α, δ). Earlier versions could pick a neighboring star when using α, δ, so reports that relied on α, δ are worth checking.
9) Minimum SNR now works like the saturation check: if any detection of a comparison or check star is below the minimum, the star is not used. A few comparison stars accepted by earlier versions may now be excluded.
10) Generate AAVSO Report checks the check and comparison stars before writing the report and, if the check star is not found, lists the labels you can use.
11) Bug fixes, including errors under pandas 3, APASS DR9 and DR10 exceptions, and a case where the target was found but missing from the photometry table.
12) Gaia DR2 is disabled and will return in a future release.

### Version 1.2.2 Changes

1) Added much needed check for saturated (above linearity limit) target, check, and comp stars when calling Photometry → Get Comparison Stars.

### Version 1.2.1 Changes

1) Fixed problem when reloading photometry data.

### Version 1.2.0 Changes

1) New feature: Multi-color photometry

   Adds support for 3-color and 4-color transformed reports. Analysis uses the AAVSO-recommended iterative solution, following the approach used by AAVSO TransformApplier (v2.71).

   MAOPhot applies the AAVSO-recommended transformation coefficients.

   MAOPhot requires the following coefficients:

   | coeff | B     | V     | R     | I     |
   |-------|-------|-------|-------|-------|
   | BVRI  | Tb_bv | Tv_bv | Tr_vi | Ti_vi |
   | BVR   | Tb_bv | Tv_bv | Tvr   |       |
   | BVI   | Tb_bv | Tv_bv |       | Ti_vi |
   | VRI   |       | Tv_vi | Tr_vi | Tvi   |
   | BV    | Tb_bv | Tv_bv |       |       |
   | VR    |       | Tv_vr | Tr_vr |       |
   | VI    |       | Tv_vi |       | Tvi   |

2) Upgraded packages:
   1. Astropy 7.2.0
   2. NumPy 2.4.0
   3. Pandas 3.0.1
   4. Pillow 12.1.1
   5. SciPy 1.17.1
   6. tqdm 4.67.3
3) Settings changes:
   1. Added Oversampling, used when building the ePSF model (default: 2).
   2. Added additional transformation coefficients (e.g., Tb_br, Tb_bi, Tr_ri).
   3. Added User Note.
   4. Added Date-Obs (UTC).
   5. Date-Obs (JD) and Date-Obs (UTC) are read-only and are obtained from the FITS file.
4) Saved the current oversampling value in the exported ePSF file.
5) Corrected the single-comparison-star error calculation (uses 1/SNR).
6) Added Minimum SNR to Settings. If any comparison star or check star has an SNR below the minimum, that star is excluded.
7) Corrected a case where the check star was not labeled.
8) Reports now record the correct transformation coefficients in the Notes section of the AEFF (AAVSO Extended File Format) report.
9) AAVSO report names are now derived from the Master Report name rather than the loaded FITS file.

## Overview

This program is derived from “MetroPSF” by Maxym Usatov. It has been renamed and extended to generate AAVSO reports and to streamline creation of an effective PSF (ePSF) for PSF photometry.

MAOPhot calculates stellar magnitudes from FITS-formatted images using PSF photometry. It produces an AAVSO Extended File Format (AEFF) report that can be submitted to the AAVSO via WebObs.

MAOPhot uses PSF (point spread function) photometry exclusively.

MAOPhot is written in Python using Astropy (a common core package for astronomy) and Photutils. For background on the Photutils classes and methods used by MAOPhot, see the Photutils [“PSF Photometry” user guide](https://photutils.readthedocs.io/en/stable/user_guide/psf.html).

### Key Features

MAOPhot is designed for AAVSO reporting and includes the following features:

- Built with Astropy and Photutils
- Generates an effective PSF (ePSF) model following Anderson and King (2000; PASP 112, 1360), with optional creation of a rejection list of stars to exclude from the ePSF build
- Option to use a Circular Gaussian PRF (Pixel Response Function) as a model
- Option to use a Moffat PSF model
- Supports iterative PSF photometry (Photutils IterativePSFPhotometry), where new sources are detected in the residual image after fitted sources are subtracted—useful for crowded fields
- PSF Photometry using an ensemble of comparison stars or a single comp star
- Generates multi-color photometry reports (BV, VR, VI, BVR, BVI, VRI, and BVRI) using transformation coefficients (TCs) in AAVSO extended format; single-image photometry reports are also supported
- Use of telescope Transformation Coefficients (needed for Color Photometry)
- User can specify check star and list of comp stars
- Manually select a star for measurement
- Intermediate results are saved as .csv files
- Optionally enter an AAVSO Chart ID when retrieving comparison star data
- When image file is loaded, optionally elect to find weighted median Moffat β value and weighted median FWHM value

### System Requirements

1. MAOPhot runs on Windows 10 or Windows 11 (a Unix installation is also available).
2. 8 GB of memory and 1 GB storage

See HelpFile.pdf for more information.
