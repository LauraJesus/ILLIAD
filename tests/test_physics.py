"""
Checks against an independent calculation and physical limits.

Here the expected values do not come from a previous run of Illiad: they
are recomputed with plain NumPy from the coordinates, so these tests catch
errors that a regression test would happily keep.
"""
import numpy as np
import pandas as pd
import pytest
import MDAnalysis as mda

from conftest import DATA_DIR

PDB = DATA_DIR / "traj20.pdb"
GROUPS = DATA_DIR / "grupos.txt"
N_FRAMES = 20


@pytest.fixture(scope="module")
def coords():
    """Positions of every frame: array (n_frames, n_atoms, 3), plus the universe."""
    u = mda.Universe(str(PDB))
    pos = np.array([ts.positions.copy() for ts in u.trajectory])
    return u, pos


def read_dist(path):
    return pd.read_csv(path, sep=r"\s+")


def read_geometry(path):
    """Second block of *_angles.dat / *_dihedrals.dat: one row per frame."""
    lines = path.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("Frame"))
    rows = [list(map(float, line.split()[1:])) for line in lines[start + 1:]]
    return np.array(rows)


def atom_index(u, resname, name):
    return u.select_atoms(f"resname {resname} and name {name}").indices[0]


# ── Distances ──────────────────────────────────────────────────────────────
@pytest.mark.parametrize("cutoff", [None, 6.0])
def test_atom_distances_match_numpy(run_illiad, coords, cutoff):
    u, pos = coords
    args = [PDB, "-r", "SEH"] + (["-d", cutoff] if cutoff else [])
    out = run_illiad(*args)
    df = read_dist(f"{out}_H-dist_CMB.dat")

    for _, row in df.iterrows():
        i = atom_index(u, "SEH", row.Label1)
        j = atom_index(u, "CMB", row.Label2)
        d = np.linalg.norm(pos[:, i] - pos[:, j], axis=1)
        if cutoff:
            d = d[d < cutoff]
        assert row.Frequency == len(d)
        assert row.Dist == pytest.approx(d.mean(), abs=1e-3)
        assert row.Sigma == pytest.approx(d.std(), abs=1e-3)


def test_pairs_without_cutoff_cover_every_frame(run_illiad):
    out = run_illiad(PDB, "-r", "SEH")
    df = read_dist(f"{out}_H-dist_CMB.dat")
    assert (df.Frequency == N_FRAMES).all()   # SEH and CMB have no repeated atom names


def test_group_distances_match_numpy(run_illiad, coords):
    """Group pair statistics pool every atom-atom distance of both groups."""
    u, pos = coords
    out = run_illiad(PDB, "-r", "SEH", "-g", GROUPS, "-d", 6)
    df = read_dist(f"{out}_H-dist_CMB_GROUP.dat")

    import illiad
    groups = illiad.parse_groups_file(str(GROUPS), u)["groups"]

    def members(res, label):
        return [atom_index(u, res, n) for n, g in groups[res].items()
                if g == label and len(u.select_atoms(f"resname {res} and name {n}"))]

    for _, row in df.iterrows():
        ii, jj = members("SEH", str(row.Label1)), members("CMB", str(row.Label2))
        d = np.linalg.norm(pos[:, ii, None, :] - pos[:, None, jj, :], axis=-1).ravel()
        d = d[d < 6]
        assert row.Frequency == len(d)
        assert row.Dist == pytest.approx(d.mean(), abs=1e-3)


def test_distance_columns_are_physical(run_illiad):
    out = run_illiad(PDB, "-r", "SEH", "-g", GROUPS, "-d", 6)
    for suffix in ("CMB", "SOL", "CMB_GROUP"):
        df = read_dist(f"{out}_H-dist_{suffix}.dat")
        assert (df.Dist > 0).all() and (df.Dist < 6).all()
        assert (df.Sigma >= 0).all()
        assert (df.Frequency > 0).all()


# ── Angles and dihedrals ───────────────────────────────────────────────────
def numpy_angle(a, b, c):
    v1, v2 = a - b, c - b
    cos = np.sum(v1 * v2, axis=1) / (np.linalg.norm(v1, axis=1) * np.linalg.norm(v2, axis=1))
    return np.degrees(np.arccos(np.clip(cos, -1, 1)))


def numpy_dihedral(p0, p1, p2, p3):
    """IUPAC convention (same sign as MDAnalysis / GROMACS)."""
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1, axis=1)[:, None]
    v = b0 - np.sum(b0 * b1n, axis=1)[:, None] * b1n
    w = b2 - np.sum(b2 * b1n, axis=1)[:, None] * b1n
    x = np.sum(v * w, axis=1)
    y = np.sum(np.cross(b1n, v) * w, axis=1)
    return np.degrees(np.arctan2(y, x))


def test_angles_match_numpy(run_illiad, coords):
    u, pos = coords
    out = run_illiad(PDB, "-r", "SEH", "-g", GROUPS)
    series = read_geometry(out.parent / f"{out.name}_angles.dat")

    i, j, k = (atom_index(u, "CMB", "O0R"), atom_index(u, "SEH", "C08"),
               atom_index(u, "SEH", "H0P"))
    assert series[:, 0] == pytest.approx(numpy_angle(pos[:, i], pos[:, j], pos[:, k]), abs=1e-3)


def test_dihedrals_match_numpy(run_illiad, coords):
    u, pos = coords
    out = run_illiad(PDB, "-r", "SEH", "-g", GROUPS)
    series = read_geometry(out.parent / f"{out.name}_dihedrals.dat")

    ix = [atom_index(u, "SEH", n) for n in ("H0O", "C07", "C08", "H0P")]
    expected = numpy_dihedral(*(pos[:, i] for i in ix))
    assert series[:, 0] == pytest.approx(expected, abs=1e-3)


def test_numpy_dihedral_sign_convention():
    """Sanity check of the reference formula itself: +90° and -90° geometries."""
    p0, p1, p2 = np.array([[1., 0, 0]]), np.array([[0., 0, 0]]), np.array([[0., 0, 1]])
    assert numpy_dihedral(p0, p1, p2, np.array([[0., 1, 1]]))[0] == pytest.approx(90)
    assert numpy_dihedral(p0, p1, p2, np.array([[0., -1, 1]]))[0] == pytest.approx(-90)
    assert numpy_dihedral(p0, p1, p2, np.array([[-1., 0, 1]]))[0] == pytest.approx(180)


def test_geometry_ranges_and_histograms(run_illiad):
    out = run_illiad(PDB, "-r", "SEH", "-g", GROUPS, "--bin-width", 7)
    angles = read_geometry(out.parent / f"{out.name}_angles.dat")
    dihedrals = read_geometry(out.parent / f"{out.name}_dihedrals.dat")
    assert ((angles >= 0) & (angles <= 180)).all()
    assert ((dihedrals >= -180) & (dihedrals <= 180)).all()

    for kind, n_geom in (("angles", angles.shape[1]), ("dihedrals", dihedrals.shape[1])):
        hist = pd.read_csv(out.parent / f"{out.name}_{kind}_hist.dat", sep=r"\s+")
        for g in range(n_geom):
            label = "Angle" if kind == "angles" else "Dihedral"
            assert hist[f"{label}_{g}_count"].sum() == N_FRAMES
            assert hist[f"{label}_{g}_freq(%)"].sum() == pytest.approx(100, abs=0.1)


# ── Time window ────────────────────────────────────────────────────────────
def test_time_window_with_dt(run_illiad):
    """--dt 2 -b 10 -e 30 keeps frames 5..15 (times 10..30 ps) = 11 frames."""
    out = run_illiad(PDB, "-r", "SEH", "-g", GROUPS, "--dt", 2, "-b", 10, "-e", 30)
    angles = read_geometry(out.parent / f"{out.name}_angles.dat")
    assert len(angles) == 11
