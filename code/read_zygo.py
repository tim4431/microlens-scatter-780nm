"""Read the 150232 Zygo package in place. Only NumPy is needed for read_scan().

    from read_zygo import read_scan
    s = read_scan(1)  # 001, numbered as in the ZIP
    print(s["height_um"][500, 500], s["pixel_um"])

Run python read_zygo.py to check the package, or use --export DIR to also
write scans.h5 (requires h5py) and summary.csv into a new or empty folder.
Reference: ZYGO MetroPro Reference Guide, chapter 12, pp. 12-2 to 12-11.
https://labcit.ligo.caltech.edu/~coreopt/metropro/Zygo/MetroPro%20Reference%20Guide.pdf#page=384
"""
import argparse
import csv
import hashlib
from pathlib import Path
import struct
import zipfile

import numpy as np

ZIP = Path(__file__).resolve().parent.parent / "raw" / "150232_TEST_RawZygo.zip"
MEMBER = "150232_PDTGeneric/150232_PDTGeneric_10X Mirau{:03d}.dat"
NUMBERS = range(1, 37)
PHASE_INVALID = 2147483640
INTENSITY_INVALID = 65535


def read_dat(data):
    """Decode a DAT byte string. Only supports the layout in this experiment."""
    magic, version, header = struct.unpack_from(">Ihi", data, 0)
    if (magic, version, header) != (0x881B036F, 1, 834):
        raise ValueError("Expected MetroPro format 1 with an 834-byte header")
    ix, iy, iw, ih, buckets, imax, ibytes = struct.unpack_from(">5hHI", data, 48)
    px, py, w, h, pbytes = struct.unpack_from(">4hI", data, 64)
    if (px, py, w, h) != (0, 0, 1000, 1000) or (ix, iy, iw, ih, buckets) != (px, py, w, h, 1):
        raise ValueError("Expected one matching intensity and phase frame at (0, 0)")
    if (ibytes, pbytes) != (2*w*h, 4*w*h) or len(data) != header + ibytes + pbytes:
        raise ValueError("Incorrect DAT length")
    scale, wave_m, na, obliquity, _, pitch_m = struct.unpack_from(">6f", data, 164)
    resolution, = struct.unpack_from(">h", data, 218)
    sign, = struct.unpack_from(">h", data, 232)
    if sign != 0 or resolution not in (0, 1) or not all(
        np.isfinite(x) and x > 0 for x in (scale, wave_m, obliquity, pitch_m)
    ):
        raise ValueError("Unsupported sign, phase resolution or calibration")
    counts_per_fringe = (4096, 32768)[resolution]
    um_per_count = scale * obliquity * wave_m * 1e6 / counts_per_fringe
    # Preserve the camera order. First index is row (y down), second is column.
    intensity = np.frombuffer(data, ">u2", w*h, header).astype(np.uint16).reshape(h, w)
    phase = np.frombuffer(data, ">i4", w*h, header+ibytes).astype(np.int32).reshape(h, w)
    if np.any((intensity > imax) & (intensity != INTENSITY_INVALID)):
        raise ValueError("Intensity exceeds the recorded range")
    height = phase.astype(np.float64) * um_per_count
    height[phase >= PHASE_INVALID] = np.nan
    return dict(intensity=intensity, phase_counts=phase, height_um=height,
                wavelength_nm=wave_m*1e9, pixel_um=pitch_m*1e6, um_per_count=um_per_count,
                counts_per_fringe=counts_per_fringe, scale_factor=scale,
                obliquity=obliquity, numerical_aperture=na, data_sign=sign)


def read_scan(number=1, archive=ZIP):
    """Read one file directly from the original ZIP using a 1-based scan number."""
    if number not in NUMBERS:
        raise ValueError("Use a scan number from 1 to 36")
    with zipfile.ZipFile(archive) as z:
        return read_dat(z.read(MEMBER.format(number)))


def scans(archive):
    with zipfile.ZipFile(archive) as z:
        if sorted(f.filename for f in z.infolist() if not f.is_dir()) != [
            MEMBER.format(n) for n in NUMBERS
        ]:
            raise ValueError("Expected the 36 DAT files numbered 001 through 036")
        for n in NUMBERS:
            name = MEMBER.format(n)
            data = z.read(name)  # zipfile checks each CRC on full read
            s = read_dat(data)
            height = s["height_um"]
            row = dict(scan=n, filename=Path(name).name, **{
                k: v for k, v in s.items() if np.isscalar(v)
            }, valid_height=int(np.isfinite(height).sum()),
                valid_intensity=int((s["intensity"] != INTENSITY_INVALID).sum()),
                min_um=np.nanmin(height), median_um=np.nanmedian(height), max_um=np.nanmax(height),
                dat_sha256=hashlib.sha256(data).hexdigest())
            yield row, s


def export(archive, directory):
    import h5py
    directory.mkdir(parents=True, exist_ok=True)
    if (directory / "summary.csv").exists():
        raise FileExistsError("Choose a new export directory")
    rows = []
    with h5py.File(directory / "scans.h5", "x") as f:
        f.attrs["source"] = archive.name
        with archive.open("rb") as stream:
            f.attrs["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
        f.attrs["axes"] = "scan, row, column. Origin upper left. x right, y down."
        f.attrs["height"] = "Micrometres from phase_counts * um_per_count per scan. No levelling."
        for i, (row, s) in enumerate(scans(archive)):
            rows.append(row)
            if i == 0:
                for key in ("intensity", "phase_counts", "height_um"):
                    f.create_dataset(key, shape=(len(NUMBERS), *s[key].shape), dtype=s[key].dtype,
                                     chunks=(1, 250, 250), shuffle=True, compression="gzip",
                                     compression_opts=2, fletcher32=True)
                f["intensity"].attrs["invalid"] = INTENSITY_INVALID
                f["phase_counts"].attrs["invalid_at_or_above"] = PHASE_INVALID
                f["height_um"].attrs["unit"] = "um"
            for key in ("intensity", "phase_counts", "height_um"):
                f[key][i] = s[key]
        for key in rows[0]:
            f[key] = np.asarray([r[key] for r in rows], dtype="S" if isinstance(rows[0][key], str) else None)
    with (directory / "summary.csv").open("x", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", type=Path, default=ZIP)
    parser.add_argument("--export", type=Path)
    args = parser.parse_args()
    results = export(args.zip, args.export) if args.export else [r for r, _ in scans(args.zip)]
    for r in results:
        print(f"{r['scan']:03d}  {r['wavelength_nm']:.4f} nm  "
              f"{r['min_um']:.6f} to {r['max_um']:.6f} um  valid heights {r['valid_height']}")
    print(f"Read {len(results)} scans. Valid heights: {sum(r['valid_height'] for r in results)}")


