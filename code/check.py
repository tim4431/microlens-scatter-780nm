"""Validate the 36-scan release and recompute scatter from the residual maps.

Run from the repository root with python code/check.py. All paths are relative
to this script. For source data and independently calibrated inputs, see README.
"""
import csv
from pathlib import Path
import numpy as np
from analyze import X, Y, DiskIntegral, W, D, WL, loss

root = Path(__file__).resolve().parents[1] / "data"
with (root / 'results.csv').open(encoding="utf-8-sig") as file:
    summary = list(csv.DictReader(file))
assert [int(row['scan']) for row in summary] == list(range(1,37))
rms = np.array([float(row['rms_71_nm']) for row in summary])
ppm = np.array([float(row['loss_71_ppm']) for row in summary])
np.testing.assert_allclose(loss(rms), ppm, atol=1e-6)
np.testing.assert_array_equal(np.histogram(ppm, bins=10.**np.arange(1,7))[0], [3,10,9,10,4])
with np.load(root / "spectra.npz", allow_pickle=False) as d:
    dx = float(d["dx"])
    np.testing.assert_allclose(d['rms_71_nm'],rms)
    periods = d['period_um']
    curves = d['rms_nm']
    assert np.all(np.diff(periods)>0) and np.all(np.diff(curves,axis=1)>=0)
    np.testing.assert_allclose(curves[:,np.searchsorted(periods,W)], rms)
    np.testing.assert_allclose(d['rms_fft2048_nm'],rms,rtol=0.0062)
    disk = DiskIntegral(dx, [max(2*dx, WL/2000), W])
    recomputed = []
    for i,h in enumerate(d["residual_nm"]):
        r = np.hypot(X-d['cx_px'][i],Y-d['cy_px'][i])*dx
        u = np.exp(-(r/W)**2)*np.cos(np.pi/2*np.clip((r-D/2+20)/20,0,1))**2
        u[r>=D/2]=0.
        u /= np.linalg.norm(u)
        recomputed.append(disk.integrate(h*u)[-1])
    np.testing.assert_allclose(recomputed, rms, rtol=2e-6)
    print(f"All {len(rms)} records verified. Median estimate {np.median(ppm):,.1f} ppm.")

