"""Tests for the HBT-HERONS SubSnap reader (synthetic two-rank catalogue)."""
import h5py
import numpy as np
import pytest

from analysistools.halo_tools import HaloTools
from analysistools.haloio_swifthbt import read_swifthbt

H, A = 0.7, 0.5
MASS_U, LEN_U = 1.0e10, 2.0   # Msun/h per internal unit, Mpc/h per internal unit

_DT = np.dtype([
    ("TrackId", "<i8"), ("Nbound", "<i8"), ("Mbound", "<f4"), ("Rank", "<i8"),
    ("HostHaloId", "<i8"), ("ComovingMostBoundPosition", "<f4", (3,)),
    ("RHalfComoving", "<f4"),
])


def _rows(spec):
    out = np.zeros(len(spec), dtype=_DT)
    for i, (tid, nb, m, rank, host) in enumerate(spec):
        out[i] = (tid, nb, m, rank, host, (tid, 0.0, 1.0), 0.1)
    return out


def _write(path, rows, nfiles=2):
    with h5py.File(path, "w") as f:
        f["Subhalos"] = rows
        f["NumberOfFiles"] = np.array([nfiles])
        f["Cosmology/ScaleFactor"] = np.array([A])
        f["Cosmology/HubbleParam"] = np.array([H])
        f["Units/MassInMsunh"] = np.array([MASS_U])
        f["Units/LengthInMpch"] = np.array([LEN_U])
        f["Units/VelInKmS"] = np.array([1.0])


@pytest.fixture
def outdir(tmp_path):
    d = tmp_path / "125"
    d.mkdir()
    # host 0: central + satellite split over ranks; host 1: central only;
    # one empty (Nbound = 0) entry that must be dropped.
    _write(d / "SubSnap_125.0.hdf5", _rows([(0, 100, 5.0, 0, 0), (1, 10, 1.0, 1, 0)]))
    _write(d / "SubSnap_125.1.hdf5", _rows([(2, 50, 2.0, 0, 1), (3, 0, 0.0, 0, -1)]))
    return d


def test_reads_and_concatenates_ranks(outdir):
    meta, halos, subs = read_swifthbt(str(outdir))
    assert len(subs["TrackId"]) == 3                 # empty entry dropped
    assert list(subs["TrackId"]) == [0, 1, 2]
    assert meta["Redshift"] == pytest.approx(1.0 / A - 1.0)
    assert meta["HubbleParam"] == pytest.approx(H)


def test_single_file_path_finds_siblings(outdir):
    _, _, subs = read_swifthbt(str(outdir / "SubSnap_125.1.hdf5"))
    assert len(subs["TrackId"]) == 3


def test_unit_conversion_and_host_table(outdir):
    _, halos, subs = read_swifthbt(str(outdir))
    assert subs["Mass"][0] == pytest.approx(5.0 * MASS_U)
    assert subs["Pos"][2, 0] == pytest.approx(2 * LEN_U)
    assert list(halos["HaloID"]) == [0, 1]
    assert halos["Mass"] == pytest.approx([6.0 * MASS_U, 2.0 * MASS_U])
    assert list(halos["NumPart"]) == [110, 50]
    assert halos["Pos"][0, 0] == pytest.approx(0.0)  # central of host 0 is TrackId 0
    assert halos["Pos"][1, 0] == pytest.approx(2 * LEN_U)


def test_haloTools_standardise_divides_h(outdir):
    ht = HaloTools(little_h=False)
    meta, halos, subs = ht.read_catalogue(str(outdir), "SWIFT_HBT", standardise=True)
    assert ht.standardised_subhalos["mass"][0] == pytest.approx(5.0 * MASS_U / H)
    assert ht.standardised_subhalos["pos"][2, 0] == pytest.approx(2 * LEN_U / H)
    assert list(ht.standardised_subhalos["halo_id"]) == [0, 1, 2]


def test_bad_path(tmp_path):
    with pytest.raises(FileNotFoundError):
        read_swifthbt(str(tmp_path))
