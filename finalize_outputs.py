#!/usr/bin/env python
"""
Final step: give the merged REMAP outputs their release names and metadata.

For each scenario <name>, writes
    <run-dir>/final/geomip_WACCM_<name>_to_NorESM2-LM_{p,sun,earth}.nc
from
    <run-dir>/out/<name>/ccmi_WACCM_to_ECHAM6_{p,sun,earth}.nc
with an accurate title and global attributes recording the scenario,
period, input directory and processing. Data are copied unchanged.

How (and why this way): netCDF-3 keeps its metadata in a header directly
in front of the data, so lengthening it in place forces the library to
shift the whole data section - slow, and a file interrupted mid-shift is
corrupted. Instead, each file is copied once into a new file whose header
is written with the final metadata from the start, streamed 12 months at a
time, checked against the original, and only then renamed into final/.
The originals in out/<name>/ are deleted only after all three files of the
scenario have been written and checked. An interrupted run leaves the
originals intact and at most a *.tmp file, which the next run removes.

  python finalize_outputs.py NAME [NAME ...]
  python finalize_outputs.py --all          # every scenario with outputs in out/

Single-wavelength outputs (--mono): a narrow band added to bands.dat to get
a value at one wavelength (e.g. 0.549-0.551 um for 550 nm) is moved out of
the band dimension into its own variable, in every file:

  --mono solar_bands:5:550nm:0.55 --mono terrestrial_bands:10:11um:11.0

means: band 5 of solar_bands becomes ext_550nm (in the sun file) and band 10
of terrestrial_bands becomes ext_11um (in the earth file); both bands are
removed from the band dimension and from wl1_*/wl2_*. --mono-vars sets which
properties are extracted (default: ext only; e.g. ext,omega,g).

Also corrects the `pressure` units attribute, which the writers label hPa
although the values are Pa.
"""
import argparse
import datetime
import glob
import os
import sys

import numpy as np
import netCDF4

KINDS = {
    "sun": "Short-wave (solar) optical properties of stratospheric aerosol: "
           "extinction, single-scattering albedo, asymmetry factor",
    "earth": "Long-wave (terrestrial) optical properties of stratospheric "
             "aerosol: extinction, single-scattering albedo, asymmetry factor",
    "p": "Pressure, surface area density and mean radius of stratospheric "
         "aerosol",
}
STEP = 12  # months per copy slice


def read_source(scen_dir):
    info = {}
    path = os.path.join(scen_dir, "source.txt")
    if os.path.exists(path):
        for line in open(path):
            if line.startswith("input directory:"):
                info["input_directory"] = line.split(":", 1)[1].strip()
            elif line.startswith("period:"):
                info["period"] = line.split(":", 1)[1].strip()
    pfile = os.path.join(scen_dir, "period.dat")
    if "period" not in info and os.path.exists(pfile):
        info["period"] = open(pfile).readline().strip()
    return info


def plan(kind, s, mono, mono_vars):
    """Which band index to drop per dimension, and which variables to add."""
    drop = {dim: idx for dim, idx, _, _ in mono if dim in s.dimensions}
    extra = []
    for dim, idx, tag, wl in mono:
        for v in mono_vars:
            src = f"{v}_{'sun' if dim == 'solar_bands' else 'earth'}"
            if src in s.variables and dim in s.variables[src].dimensions:
                extra.append((f"{v}_{tag}", src, dim, idx, wl))
    return drop, extra


def transform(name, data, dims, drop):
    """Remove the dropped band(s) from an array read from variable `name`."""
    for dim, idx in drop.items():
        if dim in dims:
            data = np.delete(data, idx, axis=dims.index(dim))
    return data


def copy_with_attrs(src, dst, new_attrs, mono=(), mono_vars=("ext",)):
    """Copy src to dst (same netCDF format) with global attributes updated,
    single-wavelength bands moved into their own variables, and the pressure
    units attribute corrected."""
    with netCDF4.Dataset(src) as s, \
         netCDF4.Dataset(dst, "w", format=s.data_model) as d:
        s.set_auto_maskandscale(False)
        d.set_fill_off()
        drop, extra = plan(None, s, mono, mono_vars)

        # --- define mode: everything that goes in the header ---------------
        attrs = {k: s.getncattr(k) for k in s.ncattrs()}
        attrs.update(new_attrs)
        d.setncatts(attrs)
        for name, dim in s.dimensions.items():
            n = len(dim) - (1 if name in drop else 0)
            d.createDimension(name, None if dim.isunlimited() else n)
        for name, v in s.variables.items():
            fill = v.getncattr("_FillValue") if "_FillValue" in v.ncattrs() else None
            nv = d.createVariable(name, v.dtype, v.dimensions, fill_value=fill)
            va = {k: v.getncattr(k) for k in v.ncattrs() if k != "_FillValue"}
            if name == "pressure" and va.get("units") == "hPa":
                va["units"] = "Pa"              # values are Pa (hyam*1e5 + hybm*PS)
            nv.setncatts(va)
        for new, srcname, dim, idx, wl in extra:
            v = s.variables[srcname]
            dims = tuple(x for x in v.dimensions if x != dim)
            nv = d.createVariable(new, v.dtype, dims)
            prop = new.split("_")[0]
            unit = {"ext": "km-1", "omega": "1", "g": "1"}[prop]
            long = {"ext": "aerosol extinction coefficient",
                    "omega": "aerosol single-scattering albedo",
                    "g": "aerosol asymmetry factor"}[prop]
            nv.setncatts({"long_name": f"{long} at {wl:g} um", "units": unit,
                          "wavelength_um": float(wl),
                          "comment": f"from a narrow band ({srcname} band {idx + 1}) "
                                     "computed alongside the radiation bands"})

        # --- data: streamed in slices along the first dimension ------------
        def slices(v):
            if v.ndim == 0:
                yield Ellipsis
            elif v.ndim == 1 or v.shape[0] <= STEP:
                yield slice(None)
            else:
                for i in range(0, v.shape[0], STEP):
                    yield slice(i, i + STEP)

        for name, v in s.variables.items():
            nv = d.variables[name]
            nv.set_auto_maskandscale(False)
            for sl in slices(v):
                nv[sl] = transform(name, v[sl], v.dimensions, drop)
        for new, srcname, dim, idx, wl in extra:
            v = s.variables[srcname]
            nv = d.variables[new]
            nv.set_auto_maskandscale(False)
            ax = v.dimensions.index(dim)
            for sl in slices(v):
                nv[sl] = np.take(v[sl], idx, axis=ax)
    return drop, extra


def check_copy(src, dst, drop, extra):
    """Shapes as expected; first and last slices bit-identical after the same
    band removal / extraction."""
    with netCDF4.Dataset(src) as s, netCDF4.Dataset(dst) as d:
        s.set_auto_maskandscale(False)
        d.set_auto_maskandscale(False)
        want = set(s.variables) | {e[0] for e in extra}
        if want != set(d.variables):
            return "variable lists differ"
        for name, v in s.variables.items():
            w = d.variables[name]
            if v.ndim == 0:
                ok = np.array_equal(v[...], w[...])
            else:
                ok = all(np.array_equal(transform(name, v[i], v.dimensions[1:], drop), w[i])
                         for i in (0, -1)) if v.ndim > 1 else \
                     np.array_equal(transform(name, v[:], v.dimensions, drop), w[:])
            if not ok:
                return f"{name}: data differ"
        for new, srcname, dim, idx, wl in extra:
            v, w = s.variables[srcname], d.variables[new]
            ax = v.dimensions.index(dim) - 1
            for i in (0, -1):
                if not np.array_equal(np.take(v[i], idx, axis=ax), w[i]):
                    return f"{new}: data differ"
    return None


def finalize(name, out_root, final, scen_root, model, overwrite, stamp,
             mono=(), mono_vars=("ext",)):
    src = {k: os.path.join(out_root, name, f"ccmi_WACCM_to_ECHAM6_{k}.nc")
           for k in KINDS}
    dst = {k: os.path.join(final, f"geomip_WACCM_{name}_to_{model}_{k}.nc")
           for k in KINDS}
    tmp = {k: dst[k] + ".tmp" for k in KINDS}
    for t in tmp.values():                      # leftovers from an interrupted run
        if os.path.exists(t):
            os.remove(t)

    missing = [k for k in KINDS if not os.path.exists(src[k])]
    if missing:
        if all(os.path.exists(dst[k]) for k in KINDS):
            return None, "already finalized"
        return None, f"missing {', '.join(missing)} in out/{name}/"
    clash = [k for k in KINDS if os.path.exists(dst[k])]
    if clash and not overwrite:
        return None, f"final/ already has {', '.join(clash)} (use --overwrite)"

    info = read_source(os.path.join(scen_root, f"WACCM_data_{name}"))
    period = info.get("period", "unknown")
    try:
        for k in KINDS:
            with netCDF4.Dataset(src[k]) as s:
                old_title = getattr(s, "title", "")
                old_hist = getattr(s, "history", "")
            new = {
                "title": (f"{KINDS[k]}, from CESM2-WACCM6 scenario {name}, on "
                          f"{model} radiation bands, monthly mean "
                          f"{period[:6]} - {period[7:]}"),
                "source_model": "CESM2-WACCM6",
                "target_model": model,
                "scenario": name,
                "period": period,
                "processing": ("REMAP Mie tool (ETH; Luo et al.), zonal-mean "
                               "WACCM inputs, H2SO4 wt% unit fix and vwater double-precision fix applied (v2)"),
                "history": (f"{stamp}: renamed and title/attributes set by "
                            f"finalize_outputs.py (previous title: "
                            f"'{old_title}')\n" + old_hist),
            }
            if "input_directory" in info:
                new["source_input_directory"] = info["input_directory"]
            print(f"  {name} {k}: copying ...", flush=True)
            drop, extra = copy_with_attrs(src[k], tmp[k], new, mono, mono_vars)
            err = check_copy(src[k], tmp[k], drop, extra)
            if err:
                raise RuntimeError(f"{k}: copy check failed: {err}")
    except Exception as e:
        for t in tmp.values():
            if os.path.exists(t):
                os.remove(t)
        return None, f"FAILED ({e}); originals in out/{name}/ untouched"

    # all three written and checked: publish, then remove the originals
    for k in KINDS:
        os.replace(tmp[k], dst[k])
    for k in KINDS:
        os.remove(src[k])
    try:
        os.rmdir(os.path.join(out_root, name))
    except OSError:
        pass
    with open(os.path.join(final, "MANIFEST.txt"), "a") as f:
        for k in KINDS:
            f.write(f"{stamp}  {os.path.basename(dst[k])}  period={period}  "
                    f"input={info.get('input_directory', '?')}\n")
    return f"{name} ({period})", None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("names", nargs="*")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--run-dir", default=".")
    ap.add_argument("--scen-root", help="prep output root "
                    "(default <run-dir>/scenarios)")
    ap.add_argument("--model", default="NorESM2-LM")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--mono", action="append", default=[],
                    metavar="DIM:BAND:TAG:WAVELENGTH_UM",
                    help="move a narrow band into its own variable, e.g. "
                         "solar_bands:5:550nm:0.55 (repeatable)")
    ap.add_argument("--mono-vars", default="ext",
                    help="properties to extract for --mono bands (default ext)")
    a = ap.parse_args()
    mono = []
    for m in a.mono:
        dim, band, tag, wl = m.split(":")
        if dim not in ("solar_bands", "terrestrial_bands"):
            ap.error(f"--mono dimension must be solar_bands or terrestrial_bands, not {dim}")
        mono.append((dim, int(band) - 1, tag, float(wl)))
    mono_vars = tuple(x.strip() for x in a.mono_vars.split(",") if x.strip())

    out_root = os.path.join(a.run_dir, "out")
    final = os.path.join(a.run_dir, "final")
    scen_root = a.scen_root or os.path.join(a.run_dir, "scenarios")
    names = a.names
    if a.all:
        names = sorted(os.path.basename(d.rstrip("/"))
                       for d in glob.glob(os.path.join(out_root, "*/")))
    if not names:
        ap.error("give scenario names or --all")
    os.makedirs(final, exist_ok=True)

    stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    done, problems = [], []
    for name in names:
        ok, why = finalize(name, out_root, final, scen_root, a.model,
                           a.overwrite, stamp, mono, mono_vars)
        if ok:
            done.append(ok)
        else:
            problems.append(f"{name}: {why}")
        print(f"{'ok  ' if ok else 'skip'}  {ok or name + ': ' + why}", flush=True)

    print(f"\nFinalized {len(done)} scenario(s) into {final}/")
    for p in problems:
        print(f"  skip  {p}")
    sys.exit(1 if any("FAILED" in p for p in problems) else 0)


if __name__ == "__main__":
    main()

