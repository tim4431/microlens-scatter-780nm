"""Make matched microlens height profiles and a loss histogram.

Run 'python code/plot_profiles.py' from the release directory. Requires
NumPy and Matplotlib. The input is data/spectra.npz from the PSD analysis.
"""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from matplotlib import patheffects
from matplotlib.ticker import NullLocator
import numpy as np


ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "data" / "spectra.npz"
OUT = ROOT / "figures"
INK = "#142E44"
SLATE = "#415C70"
TEAL = "#00776E"
RUST = "#B44E19"
HAIR = "#D5E0E6"
SIZE = (12, 7.2)
DPI = 200
RADIUS = 71
DISPLAY = 150
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
    "axes.labelcolor": INK, "axes.labelsize": 12, "axes.labelpad": 7,
    "axes.edgecolor": "#8AA1AD", "axes.linewidth": .75,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.spines.left": False, "xtick.color": SLATE, "ytick.color": SLATE,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "xtick.major.size": 0, "ytick.major.size": 0,
    "xtick.major.pad": 6, "ytick.major.pad": 6, "axes.axisbelow": True,
    "figure.facecolor": "white", "savefig.facecolor": "white",
    "path.simplify": False
}


def label(f, x, y, s, size=11, color=INK, weight="normal", align="left"):
    f.text(x, y, s, size=size, color=color, weight=weight, va="center", ha=align)


def header(title, first, second):
    f = Figure(figsize=SIZE, dpi=DPI)
    label(f, .042, .933, title, 20.3, weight="bold")
    label(f, .042, .871, "780 nm   /   Near-normal reflection   /   71 µm Gaussian beam radius (1/e²)", 11.25, SLATE)
    for x, (value, field) in zip((.741, .957), (first, second)):
        label(f, x, .934, value, 18.4, TEAL, "bold", "right")
        label(f, x, .878, field, 10.8, SLATE, align="right")
    for y in [.821, .132]:
        f.add_artist(Line2D([.042, .958], [y, y], color=HAIR,
                            transform=f.transFigure, lw=1.0))
    return f


def save(f, path, text):
    f.savefig(OUT / path, dpi=DPI,
              metadata={"Description": text, "Source": "data/spectra.npz"})
    f.clear()


def profile(data, number):
    i = np.flatnonzero(data["scan"] == number).item()
    dx = data["dx"].item()
    # residual_nm stores original camera pixels [220:780] on both axes.
    x = (np.arange(220, 780) - data["cx_px"][i]) * dx
    y = (np.arange(220, 780) - data["cy_px"][i]) * dx
    z = data["residual_nm"][i].copy()
    assert z.shape == (len(y), len(x)) and np.isfinite(z).all()
    # Hide the corners outside the nominal 420 µm diameter. No interpolation.
    z[np.hypot(y[:, None], x[None, :]) > 210] = np.nan
    limits = np.abs(y) <= DISPLAY + dx
    shown = z[limits, :][:, np.abs(x) <= DISPLAY + dx]
    assert np.nanmax(abs(shown)) < 120
    col = np.argmin(abs(x))
    assert np.max(abs(z[limits, col])) < 100
    rms = data["rms_71_nm"][i]
    loss = data["loss_71_ppm"][i]
    loss_str = f"{loss:.1f} ppm" if loss < 1e3 else f"{loss/1e4:.1f}%"
    f = header(f"Lens {number:03d}  /  Residual surface height",
               (f"{rms:.3g} nm", "Band-limited RMS"),
               (loss_str, "Estimated scatter loss"))
    label(f, .095, .769, "A    Surface map", 13.2, weight="bold")
    label(f, .575, .769, "B    Vertical profile through the center", 13.2, weight="bold")
    a = f.add_axes([.095, .264, .273, .455])
    extent = [x[0]-dx/2, x[-1]+dx/2, y[-1]+dx/2, y[0]-dx/2]
    im = a.imshow(z, origin="upper", extent=extent, interpolation="nearest",
                  cmap="RdBu_r", vmin=-120, vmax=120)
    ticks = np.arange(-150, 151, 75)
    a.set(xticks=ticks, yticks=ticks, xlim=(-DISPLAY, DISPLAY), ylim=(DISPLAY, -DISPLAY),
          xlabel="x position (µm)", ylabel="y position (µm)")
    a.spines["bottom"].set_visible(False)
    contrast = [patheffects.withStroke(linewidth=2.4, foreground="white", alpha=.95)]
    a.add_patch(Circle((0, 0), RADIUS, lw=1.1, ec=INK, ls=(0, (4, 3)),
                       fill=False, path_effects=contrast))
    a.axvline(x[col], color=INK, lw=.85, ls=":", path_effects=contrast)
    cbax = f.add_axes([.388, .264, .012, .455])
    cb = f.colorbar(im, cax=cbax, ticks=[-120, -60, 0, 60, 120])
    cb.outline.set_visible(False)
    cb.set_label("Height (nm)", labelpad=5)
    b = f.add_axes([.575, .264, .381, .455])
    b.axvspan(-RADIUS, RADIUS, color="#DCF1EE", zorder=0)
    b.grid(axis="y", color=HAIR, lw=.75)
    b.axhline(0, color="#839DA8", lw=1.0)
    for u in [-RADIUS, RADIUS]:
        b.axvline(u, color=TEAL, ls=(0, (4, 3)), lw=1)
    b.plot(y, z[:, col], color=INK, lw=1.45)
    b.set(xlim=(-DISPLAY, DISPLAY), xticks=ticks, ylim=(-100, 100),
          yticks=np.arange(-100, 101, 50), xlabel="y position (µm)", ylabel="Height (nm)")
    b.text(0, 89, "±71 µm", va="center", ha="center", color=TEAL, weight="bold", size=10)
    label(f, .042, .087, "The dashed circle and shaded interval mark the beam radius. Heights retain all measured periods after removal of", 10.8, SLATE)
    label(f, .042, .045, "offset, tilt and fitted curvature. RMS and scatter estimates include only spatial periods from 1.714 to 71 µm.", 10.8, SLATE)
    save(f, f"lens_{number:03d}.png",
         f"Lens {number:03d}. Central 300 µm field, positive y down. Dotted line at x = {x[col]:.3f} µm. "
         f"Shared ±120 nm color range and ±100 nm profile scale. "
         f"Band-limited RMS {rms:.3g} nm and estimated single-reflection scatter loss {loss_str}.")


def histogram(data):
    values = data["loss_71_ppm"]
    edges = 10.**np.arange(1, 7)
    count, _ = np.histogram(values, bins=edges)
    assert len(values) == 36 and count.sum() == len(values)
    below = np.count_nonzero(values < 100)
    f = header("Estimated scatter loss by microlens",
               (f"{np.median(values):,.0f} ppm", "Median loss"),
               (f"{below} of {len(values)}", "Below 100 ppm"))
    a = f.add_axes([.097, .267, .842, .49])
    a.set_xscale("log")
    a.set(xlim=(edges[0], edges[-1]), ylim=(0, 11.8),
          xlabel="Estimated single-reflection scatter loss (ppm, log scale)",
          ylabel="Number of microlenses", yticks=np.arange(0, 11, 2))
    a.set_xticks(edges, [f"{v:,.0f}" for v in edges])
    a.xaxis.set_minor_locator(NullLocator())
    a.grid(axis="y", color=HAIR, lw=.8)
    a.bar(edges[:-1], count, width=np.diff(edges), align="edge",
          color=[TEAL]+["#275374"]*4, edgecolor="white", linewidth=1.1)
    for k, n in enumerate(count):
        mid = np.sqrt(edges[k] * edges[k+1])
        a.text(mid, n+.24, str(n), ha="center", va="bottom", weight="bold", size=14, color=INK)
        a.text(mid, n-.63, f"{100*n/len(values):.1f}%", ha="center", va="center",
               color="white", size=11.5)
    label(f, .042, .087, "Each bin includes the lower bound and excludes the upper bound. The labels show counts and percentages of all 36 lenses.", 10.5, SLATE)
    label(f, .042, .045, "Estimates cover spatial periods from 1.714 to 71 µm. The scans do not resolve shorter periods.", 10.5, SLATE)
    save(f, "histogram.png", "Loss estimates at 780 nm in five log-spaced bins from 10 to 1,000,000 ppm. "
         f"Counts {count.tolist()} for {len(values)} lenses. No estimates excluded.")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    with np.load(SOURCE) as data, mpl.rc_context(STYLE):
        for lens in (8, 1):
            profile(data, lens)
        histogram(data)
