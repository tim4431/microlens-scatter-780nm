# Microlens surface scattering at 780 nm

[Scientific report (PDF)](report.pdf) · [Loss by lens index (Excel)](data/scatter_loss.xlsx) · [All 36 results (CSV)](data/results.csv) · [Cumulative spectra (CSV)](data/cumulative.csv)

For a 71 µm Gaussian intensity radius and near-normal reflection, lenses **008 and 010** have estimated single-reflection scatter of **63.0 and 65.4 ppm** of reflected power over the measured band. Their sensitivities to a 10 µm displacement overlap. Both are candidates for repeat measurements. The median across 36 distinct lenses is 3,382 ppm.

These estimates include surface periods from 1.714 to 71 µm. The 0.857 µm sampling interval leaves shorter periods unresolved. Instrument noise and the lateral transfer function have not been independently characterized. Direct scatter measurements or higher-resolution surface measurements are needed to assess total loss.

![Histogram of estimated single-reflection scatter, with 3, 10, 9, 10 and 4 lenses per decade from 10 to 1,000,000 ppm.](figures/histogram.png)

## Comparing the surfaces

The residual maps below show all measured spatial periods after a Gaussian-weighted fit removes offset, tilt and rotationally symmetric curvature. The maps share the same color limits and profile axes. The RMS in the header uses only the stated spatial band.

![Lens 008 with a slowly varying profile and a band-limited RMS height of 0.493 nm.](figures/lens_008.png)

![Lens 001 with strong horizontal ripple, a period near 20 micrometres and a band-limited RMS height of 34.2 nm.](figures/lens_001.png)

## What changes if the target is mode overlap?

For lens 008, an astigmatic component accounts for 81.5% of the Gaussian-weighted residual **height variance**. The same component accounts for 0.9% in 022. This fraction describes surface figure. It is distinct from the fraction of optical power outside a mode.

With a fixed 40 mm target radius, the lowest modeled single-reflection mode mismatch is 0.617% for 022, followed by 0.646% for 024. Both metrics include some of the same surface frequencies. Adding them would count some errors twice. Cavity loss requires a propagation model for the actual optics.

## Files and units

| File | Contents |
| --- | --- |
| [results.csv](data/results.csv) | One row per lens, in file order. The integer scan number matches the three-digit file suffix. It does not encode a physical array position. |
| [scatter_loss.xlsx](data/scatter_loss.xlsx) | Editable loss calculations, lens-index plot and histogram. |
| [cumulative.csv](data/cumulative.csv) | RMS and scatter estimate versus maximum surface period. Variance CDF is normalized at 71 µm and left blank beyond that limit. |
| [ecdf.csv](data/ecdf.csv) | Empirical distribution across lenses, sorted by estimated scatter. |
| [astigmatism.csv](data/astigmatism.csv) | Projection of each full residual onto the two quadratic astigmatism terms. |
| [spectra.npz](data/spectra.npz) | Numerical spectra, centers and residual maps. Array order is lens, row, column. Each map is a 560 × 560 crop starting at row and column 220 of its 1,000 × 1,000 scan. Only points inside the central 210 µm radius contribute. |

Column suffixes give units. The `loss_71_ppm` column is the primary result. Heights are in nm, lateral periods in µm and curvature radii in mm. The `roc_165_mm` radius uses a uniform circular fit with a radius of 165 µm. The `roc_gaussian_mm` fit weights the illuminated area. The four `shift_` directions displace the beam by 10 µm. They provide a sensitivity check, not an experimental confidence interval.

## Reproduce the analysis

Use Python 3.11 or newer. From the repository root, install the packages in a local virtual environment and run the consistency check.

```shell
python -m pip install -r requirements.txt
python code/check.py
python code/astigmatism.py
python code/plot_profiles.py
python code/report.py
```

The check integrates the spectra again from the residual maps, verifies all 36 loss estimates and checks the histogram. The plotting and report scripts are specific to this experiment.

To repeat the initial processing with a local copy of the original instrument archive, place it under `raw/` and use the following commands. These write to separate directories to preserve the supplied results.

```shell
python code/read_zygo.py --zip raw/150232_TEST_RawZygo.zip --export build/input
python code/analyze.py --input build/input/scans.h5 --output build/check
```

The public data comprise the derived measurements. The original instrument archive and correspondence are excluded.

## Method

For a Gaussian field proportional to exp(−r²/w²), the two-dimensional spectrum of the weighted height is integrated over an annulus from 1/71 to 0.58353 cycles/µm. With σ the resulting RMS and λ = 780 nm, the model estimates the scattered fraction as 1 − exp[−(4πσ/λ)²]. Strong periodic features can produce distinct diffraction orders and make this approximation less reliable. The report includes a separate phase-overlap calculation and details of both numerical checks.

See [Harvey and Choi, *Domain of validity of the equation for total integrated scatter*](https://doi.org/10.1117/12.930566) and [Dittman, *K-correlation power spectral density & surface scatter model*, p. 3](https://lasp.colorado.edu/galaxy/download/attachments/232894171/K-correlation_PSD_and_Surface_Scatter_Model_Dittman2006.pdf?api=v2#page=3).

