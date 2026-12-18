"""Gaussian-weighted surface spectra and single-bounce loss at 780 nm.
Run with Python 3.11+, numpy, scipy, h5py. No network or GUI required.
Lengths in micrometres except heights (nm), radii of curvature (mm), indices (px).
"""
from pathlib import Path
import csv
import h5py
import numpy as np
from scipy.fft import rfft2, irfft2
from scipy.special import j1

ROOT = Path(__file__).resolve().parents[1] / "data"
DATA = ROOT.parent / "raw" / "scans.h5"
W, D, WL = 71., 420., 780.    # intensity 1/e^2 radius, aperture, vacuum wavelength in nm
FIT_RADIUS = 165.
NFFT = 2048
CUTS = [3., 5., 10., 15., 17., 20., 23., 25., 30., 40., 50., 60., 71., 85., 100., 142.]
OFFSETS = [(10.,0.), (-10.,0.), (0.,10.), (0.,-10.)]
Y, X = np.mgrid[220:780,220:780]  # covers the entire central clear aperture
ALPHA = 4*np.pi/WL

def loss(sigma):
    return -np.expm1(-(ALPHA*np.asarray(sigma))**2) * 1e6

def write_csv(name, rows):
    with (ROOT/name).open('w', encoding='utf-8-sig', newline='') as file:
        out = csv.DictWriter(file, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)

def locate(z, dx):
    """Phase of the array fundamental, allowing a background slope and harmonics."""
    t = (np.arange(z.shape[0])-499.5)*dx
    k = 2*np.pi/D
    A = np.column_stack([np.ones_like(t),t/D] +
                        [g(k*i*t) for i in (1,2,3) for g in (np.cos,np.sin)])
    coeff = np.linalg.lstsq(A, np.stack([z.mean(0), z.mean(1)], axis=1), rcond=None)[0]
    return 499.5 + np.arctan2(-coeff[3], -coeff[2]) / (k*dx)

def fit(z, x, y, r2, weight, fixed=None):
    """Fit piston, x and y slopes and isotropic quadratic. No astigmatism removed."""
    b = [np.ones_like(x), x/100, y/100]
    if fixed is None:
        b.append(r2/1e4)
    else:
        z = z - r2/(2*fixed)  # height in nm with R in mm
    A = np.array([[(weight*u*v).sum() for u in b] for v in b])
    coeff = np.linalg.solve(A, [(weight*u*z).sum() for u in b])
    resid = z - sum(c*u for c,u in zip(coeff,b))
    return resid, (5000/coeff[3] if fixed is None else fixed)

def beam(z, cx, cy, dx, xoff=0, yoff=0):
    x0, y0 = (X-cx)*dx, (Y-cy)*dx
    r2 = x0*x0+y0*y0
    x, y = x0-xoff, y0-yoff
    # Soft edge on the last 20 um of the lens. Negligible power at this radius.
    edge = np.cos(np.clip((np.sqrt(r2)-(D/2-20))/20, 0, 1)*np.pi/2)**2
    u = np.exp(-(x*x+y*y)/W**2) * edge
    u[r2 >= (D/2)**2] = 0
    u /= np.sqrt(np.sum(u*u))
    res, roc = fit(z, x0, y0, r2, u*u)
    return res, u, roc

class Radial:
    """Integrate circular disks on a padded real FFT with fractional boundary cells.

    Disk radius is in Fourier grid steps. The squared-radius prefix sum includes
    all centres inside. A correction integrates boundary squares (16 x slices).
    The two conjugate halves are counted exactly once. Nyquist endpoints wrap.
    """
    def __init__(self, n, dx, periods):
        self.n = n
        self.periods = periods
        a = np.minimum(np.arange(n),n-np.arange(n)).astype(np.int32)
        b = np.arange(n//2+1, dtype=np.int32)
        self.k2 = ((a[:,None]**2) + b**2).ravel()
        self.mult = np.ones(len(b))*2
        self.mult[[0,-1]]=1.
        R = n*dx/periods
        self.index = np.floor(R**2).astype(int)
        order = np.argsort(self.k2,kind='stable')
        k = self.k2[order]
        self.corrections = []
        for r in R:
            left, right = np.searchsorted(k, [(r-.71)**2,(r+.71)**2])
            ids = order[left:right]
            i,j = np.divmod(ids, n//2+1)
            y = a[i].astype(float)
            x = b[j].astype(float)
            # Integrate over x and clip each chord against the cell's y interval.
            frac = np.zeros(len(ids))
            for shift in (np.arange(16)+.5)/16-.5:
                ymax = np.sqrt(np.maximum(r*r - (x+shift)**2,0))
                frac += np.maximum(0, np.minimum(y+.5,ymax)-np.maximum(y-.5,-ymax))/16
            self.corrections.append((ids,frac * (1. + ((x==n//2)|(y==n//2))) - (self.k2[ids] <= r*r)))
        self.dx=dx

    def integrate(self, weighted, detail=False):
        ft = rfft2(weighted,s=(self.n,self.n),norm='ortho',workers=3)
        power = (np.abs(ft)**2 * self.mult).ravel()
        del ft
        full = np.sum(weighted**2)
        if not np.isclose(power.sum(),full,rtol=2e-12,atol=1e-12):
            raise ArithmeticError('Parseval mismatch')
        cumsum = np.cumsum(np.bincount(self.k2,weights=power))
        disks = cumsum[self.index] + [np.sum(power[ids]*w) for ids,w in self.corrections]
        variance = disks[0]-disks
        if np.any(np.diff(variance)<-1e-7):
            raise ArithmeticError('Non-monotone variance')
        answer = np.sqrt(np.maximum(0,variance))
        if not detail:
            return answer
        # Strongest individual Fourier pixel in the 17–23 um period ring.
        k0 = self.n*self.dx
        mask = (self.k2 >= (k0/23)**2)&(self.k2 <= (k0/17)**2)
        ids = np.flatnonzero(mask)
        yy,xx = np.divmod(ids, self.n//2+1)
        j = np.argmax(power[ids]/self.mult[xx])
        peak = k0/np.sqrt(self.k2[ids[j]])
        angle = np.degrees(np.arctan2(min(yy[j],self.n-yy[j]),xx[j]))
        return answer, peak, angle

class DiskIntegral:
    """Continuous disk integrals of a discrete 2D Fourier power spectrum.

    Autocorrelation support is < 2 * 210/dx pixels along either axis. At
    separation rho (pixels) the disk kernel is a*J1(2*pi*a*rho)/rho, with
    value pi*a**2 at zero. a = dx/period in cycles/pixel. Subtracting the
    inner disk yields the requested annulus without threshold binning.
    """
    def __init__(self,dx,periods):
        n = self.n = 1024
        assert n/2 > D/dx
        d = np.minimum(np.arange(n),n-np.arange(n))**2
        self.r2 = (d[:,None]+d).ravel()
        self.ids = np.unique(self.r2[self.r2<=(D/dx)**2])
        r = np.sqrt(self.ids[1:])
        a = dx/np.asarray(periods)
        self.kernel = np.empty((len(a),len(self.ids)))
        self.kernel[:,0] = np.pi*a**2
        for i,v in enumerate(a):
            self.kernel[i,1:] = v*j1(2*np.pi*v*r)/r
        self.kernel = self.kernel[0] - self.kernel

    def integrate(self,weighted):
        ft = rfft2(weighted,s=(self.n,self.n),workers=3)
        ac = irfft2(np.abs(ft)**2, workers=3)
        if not np.isclose(ac[0,0],np.sum(weighted**2),rtol=1e-12):
            raise ArithmeticError('Parseval mismatch')
        by_r = np.bincount(self.r2,weights=ac.ravel())[self.ids]
        var = np.einsum('ij,j->i',self.kernel,by_r)
        if np.min(np.diff(var)) < -1e-7:
            raise ArithmeticError('Non-monotone variance')
        return np.sqrt(np.maximum(0,var))

def mode_loss(res,u):
    # Exact scalar overlap with a uniform-phase reference after the indicated fit.
    return max(0., 1-abs(np.sum(u*u*np.exp(1j*ALPHA*res)))**2)*1e6

def main():
    ROOT.mkdir(exist_ok=True, parents=True)
    rows, curves, patches, checks = [], [], [], []
    with h5py.File(DATA,'r') as f:
        dx = f['pixel_um'][0]
        assert np.allclose(f['pixel_um'][:],dx)
        pmin = max(2*dx, WL/2000)
        p = np.unique(np.r_[np.geomspace(pmin,142,241),CUTS])
        grid = DiskIntegral(dx,p)
        small = DiskIntegral(dx,np.array([pmin,W]))
        fft_grid = Radial(NFFT,dx,np.array([pmin,W]))
        for ix,number in enumerate(f['scan'][:]):
            Z = f['height_um'][ix]*1000.
            assert np.isfinite(Z).all()
            cx,cy = locate(Z,dx)
            z = Z[220:780,220:780]
            x,y=(X-cx)*dx,(Y-cy)*dx
            r2=x*x+y*y
            res,u,roc=beam(z,cx,cy,dx)
            sigma=grid.integrate(res*u)
            comparison,peak,theta=fft_grid.integrate(res*u,True)
            levels=dict(zip(p,sigma))
            s=levels[W]
            rfit={}
            for radius in (100,165,210):
                _,rfit[radius]=fit(z,x,y,r2,(r2<=radius**2).astype(float))
            fixed,_=fit(z,x,y,r2,u*u,40.)
            check=comparison[-1]
            shifted=[small.integrate(np.prod(beam(z,cx,cy,dx,a,b)[:2],axis=0))[-1]
                     for a,b in OFFSETS]
            checks.append(abs(check-s)/s)
            band20=(levels[23.]**2-levels[17.]**2)/s**2
            rows.append(dict(scan=int(number),cx_px=cx,cy_px=cy,
                 rms_71_nm=s,loss_71_ppm=loss(s),loss_71_percent=loss(s)/1e4,phase_rms_rad=ALPHA*s,
                 rms_10_nm=levels[10],rms_15_nm=levels[15],rms_50_nm=levels[50],
                 rms_60_nm=levels[60],rms_85_nm=levels[85],rms_142_nm=levels[142],
                 fraction_variance_17_23=band20,peak_in_17_23_um=peak,
                 peak_freq_angle_from_x_deg=theta,roc_100_mm=rfit[100],roc_165_mm=rfit[165],
                 roc_210_mm=rfit[210],roc_gaussian_mm=roc,
                 all_residual_nm=np.linalg.norm((res*u).ravel()),
                 all_mode_mismatch_ppm=mode_loss(res,u),
                 fixed40_residual_nm=np.linalg.norm((fixed*u).ravel()),
                 fixed40_mode_mismatch_ppm=mode_loss(fixed,u),
                 rms_fft2048_nm=check,shift_xplus_nm=shifted[0],shift_xminus_nm=shifted[1],
                 shift_yplus_nm=shifted[2],shift_yminus_nm=shifted[3],
                 shift_min_nm=min(*shifted,s),shift_max_nm=max(*shifted,s)))
            curves.append(sigma)
            patches.append(res.astype('f4'))
            if number%6==0:
                print('scans',number,'last band RMS',round(s,4),flush=True)
    curves=np.stack(curves)
    vals=curves[:,np.searchsorted(p,W)]
    for rank,j in enumerate(np.argsort(vals),1):
        rows[j]['rank_by_band_rms']=rank
    write_csv('results.csv',rows)
    cdf=[]
    for i,sigma in enumerate(curves):
        for j,period in enumerate(p):
            cdf.append(dict(scan=i+1,period_um=period,f_low_per_um=1/period,
                            f_high_per_um=1/pmin,cumulative_rms_nm=sigma[j],
                            variance_cdf_71=(sigma[j]/vals[i])**2 if period<=W else '',
                            cumulative_loss_ppm=loss(sigma[j])))
    write_csv('cumulative.csv',cdf)
    write_csv('ecdf.csv',[dict(fraction=k/len(rows),scan=ix+1,rms_nm=vals[ix],
                 loss_ppm=loss(vals[ix])) for k,ix in enumerate(np.argsort(vals),1)])
    np.savez_compressed(ROOT/'spectra.npz',period_um=p,rms_nm=curves,dx=dx,
                        residual_nm=np.stack(patches),**{k:np.array([r[k] for r in rows]) for k in rows[0]})
    print('max difference vs 2048 FFT (%)',100*max(checks))
    print('RMS nm',np.percentile(vals,[0,25,50,75,100]))
    print('loss ppm',np.percentile(loss(vals),[0,25,50,75,100]))

if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=DATA, help='HDF5 from read_zygo.py')
    parser.add_argument('--output', type=Path, default=ROOT, help='directory for spectra and CSV tables')
    args = parser.parse_args()
    DATA, ROOT = args.input, args.output
    main()


