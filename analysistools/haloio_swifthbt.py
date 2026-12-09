#!/usr/bin/env python3
"""
haloio_swifthbt.py

Reader for HBT-HERONS subhalo catalogues (SubSnap_<snap>.<rank>.hdf5), as
produced from SWIFT runs (see https://hbt-herons.strw.leidenuniv.nl).

HBT-HERONS writes one directory per output, with one SubSnap file per MPI
rank.  Each file holds a compound-typed ``Subhalos`` dataset plus metadata
(``Cosmology/ScaleFactor``, ``Units/MassInMsunh``, ``Units/LengthInMpch``,
``Units/VelInKmS``, ``NumberOfFiles``).  This reader concatenates all rank
files of one output.

HBT has no FOF-group table of its own, so the "halos" table returned here is
built from the subhaloes: one row per host FOF group (``HostHaloId``), with
the summed bound mass and the central's (Rank == 0) position.

Units
-----
Every raw HBT field is returned untouched (internal units).  In addition the
reader adds a few derived columns already converted with the file's own
``Units`` factors, which are the ones used by the unified schema:

    Mass   [Msun/h]       (Mbound * MassInMsunh)
    Pos    [comoving Mpc/h]
    Vel    [km/s, peculiar]   (only if PhysicalAverageVelocity exists)
    RHalf  [comoving Mpc/h]

so the catalogue is h-scaled (see NATIVE_INCLUDES_LITTLE_H in halo_tools.py)
and HaloTools(little_h=False) divides h out in the usual way.
"""

import glob
import os
import re
from typing import Dict, List, Tuple

import h5py
import numpy as np

_SUBSNAP_RE = re.compile(r"SubSnap_(\d+)\.(\d+)\.hdf5$")


def _find_files(filename: str) -> List[str]:
    """Resolve `filename` to the ordered list of per-rank SubSnap files.

    Accepts the output directory (e.g. .../hbt/125), or any single
    SubSnap_<snap>.<rank>.hdf5 file from it.
    """
    if os.path.isdir(filename):
        folder, snap = filename, None
    else:
        m = _SUBSNAP_RE.search(os.path.basename(filename))
        if m is None:
            raise ValueError(
                f"{filename!r} is neither an HBT output directory nor a "
                "SubSnap_<snap>.<rank>.hdf5 file")
        folder, snap = os.path.dirname(filename) or ".", m.group(1)

    found = []
    for path in glob.glob(os.path.join(folder, "SubSnap_*.*.hdf5")):
        m = _SUBSNAP_RE.search(os.path.basename(path))
        if m and (snap is None or m.group(1) == snap):
            found.append((int(m.group(2)), path))
    if not found:
        raise FileNotFoundError(f"No SubSnap files found for {filename!r}")
    return [p for _, p in sorted(found)]


def _first(h5, names, default=None):
    """First of `names` found in an HDF5 group, as a Python scalar."""
    for n in names:
        if n in h5:
            return np.ravel(h5[n][()])[0]
    return default


def read_swifthbt(filename: str) -> Tuple[Dict, Dict, Dict]:
    """Read one HBT-HERONS output.

    Parameters
    ----------
    filename : str
        Output directory or one of its SubSnap_<snap>.<rank>.hdf5 files.

    Returns
    -------
    metadata, halos, subhalos : dict
        ``subhalos`` has one row per subhalo with Nbound > 0 (raw HBT fields
        plus Mass/Pos/Vel/RHalf, see module docstring); ``halos`` has one row
        per host FOF group.
    """
    files = _find_files(filename)

    tables = []
    with h5py.File(files[0], "r") as f0:
        cosmo = f0["Cosmology"] if "Cosmology" in f0 else {}
        a = float(_first(cosmo, ["ScaleFactor"], np.nan))
        metadata = {
            "ScaleFactor": a,
            "Redshift": 1.0 / a - 1.0 if np.isfinite(a) else None,
            "HubbleParam": _first(cosmo, ["HubbleParam"]),
            "OmegaM0": _first(cosmo, ["OmegaM0"]),
            "OmegaLambda0": _first(cosmo, ["OmegaLambda0"]),
            "BoxSize": None,  # not stored in SubSnap files
            "NumFiles": int(_first(f0, ["NumberOfFiles"], len(files))),
            "MassInMsunh": float(f0["Units/MassInMsunh"][0]),
            "LengthInMpch": float(f0["Units/LengthInMpch"][0]),
            "VelInKmS": float(_first(f0["Units"], ["VelInKmS"], 1.0)),
        }
    for key in ("HubbleParam", "OmegaM0", "OmegaLambda0"):
        if metadata[key] is not None:
            metadata[key] = float(metadata[key])

    for path in files:
        with h5py.File(path, "r") as f:
            tables.append(f["Subhalos"][...])
    sub = np.concatenate(tables)
    sub = sub[sub["Nbound"] > 0]          # drop empty (dead/placeholder) entries
    names = sub.dtype.names

    subhalos = {n: sub[n] for n in names}
    mu, lu, vu = (metadata["MassInMsunh"], metadata["LengthInMpch"],
                  metadata["VelInKmS"])
    subhalos["Mass"] = subhalos["Mbound"] * mu
    subhalos["Pos"] = subhalos["ComovingMostBoundPosition"] * lu
    if "PhysicalAverageVelocity" in names:
        subhalos["Vel"] = subhalos["PhysicalAverageVelocity"] * vu
    if "RHalfComoving" in names:
        subhalos["RHalf"] = subhalos["RHalfComoving"] * lu

    # ---- host (FOF-group-level) table built from the subhaloes -------------
    host = subhalos["HostHaloId"]
    has_host = host >= 0
    ids, inverse = np.unique(host[has_host], return_inverse=True)
    mass = np.bincount(inverse, weights=subhalos["Mass"][has_host],
                       minlength=len(ids))
    npart = np.bincount(inverse, weights=subhalos["Nbound"][has_host],
                        minlength=len(ids)).astype(np.int64)

    # Central = Rank 0 member of each host; hosts with none get NaN.
    cen = has_host & (subhalos["Rank"] == 0)
    cen_host = host[cen]
    order = np.argsort(cen_host)
    pos_in = np.searchsorted(cen_host[order], ids)
    pos_in = np.clip(pos_in, 0, max(len(order) - 1, 0))
    found = (len(order) > 0) & (cen_host[order][pos_in] == ids) if len(order) else np.zeros(len(ids), bool)
    cen_idx = np.flatnonzero(cen)[order][pos_in] if len(order) else np.zeros(len(ids), int)

    def from_central(arr):
        out = np.full((len(ids),) + arr.shape[1:], np.nan)
        out[found] = arr[cen_idx[found]]
        return out

    halos = {
        "HaloID": ids.astype(np.int64),
        "Mass": mass,
        "NumPart": npart,
        "Pos": from_central(subhalos["Pos"]),
        "NumSubhalos": np.bincount(inverse, minlength=len(ids)),
    }
    if "Vel" in subhalos:
        halos["Vel"] = from_central(subhalos["Vel"])
    if "BoundR200CritComoving" in names:
        halos["R200"] = from_central(subhalos["BoundR200CritComoving"] * lu)

    return metadata, halos, subhalos
