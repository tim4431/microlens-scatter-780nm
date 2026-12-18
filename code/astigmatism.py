"""Diagnose the quadrupolar component of the residual on the 71 um beam.

The projection uses the same intensity weights as analyze.py. It does not
alter the primary scatter or mode overlap calculations. Coordinates are
local to the fitted lens center, in um. Heights are in nm and ROC in mm.
"""
import csv
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / 'data'


def diagnose(archive):
    y, x = np.mgrid[220:780, 220:780]
    heights = archive['residual_nm']
    for i, height in enumerate(heights):
        xx = (x - archive['cx_px'][i]) * archive['dx']
        yy = (y - archive['cy_px'][i]) * archive['dx']
        r2 = xx**2 + yy**2
        edge = np.clip((np.sqrt(r2) - 190) / 20, 0, 1)
        u = np.exp(-r2 / 71**2) * np.cos(edge * np.pi / 2)**2
        u[r2 >= 210**2] = 0
        u /= np.linalg.norm(u)
        basis = np.array([xx**2 - yy**2, 2 * xx * yy])
        design = (basis * u).reshape(2, -1).T
        c = np.linalg.lstsq(design, (height*u).ravel(), rcond=None)[0]
        rms = np.linalg.norm(height*u)
        after = np.linalg.norm((height - np.einsum('i,ijk->jk', c, basis)) * u)
        assert np.isclose(rms, archive['all_residual_nm'][i], rtol=1e-6)
        # Principal curvatures of the fitted symmetric + traceless quadratic.
        inv_r = 1 / archive['roc_gaussian_mm'][i] + 2*np.linalg.norm(c)*np.array([1, -1])
        yield dict(scan=i + 1, all_residual_nm=rms, residual_after_quadrupole_nm=after,
                   fraction_of_variance=1 - (after/rms)**2,
                   coeff_x2_minus_y2_nm_per_um2=c[0], coeff_2xy_nm_per_um2=c[1],
                   principal_roc_1_mm=1/inv_r[0], principal_roc_2_mm=1/inv_r[1])


if __name__ == '__main__':
    with np.load(DATA/'spectra.npz') as z:
        rows = list(diagnose(z))
    with (DATA/'astigmatism.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

