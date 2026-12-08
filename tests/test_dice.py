"""
DICE input (--dice, --dice-txt, --names-from).

The PDB test trajectory is converted to the DICE format (.xyz + .txt). Read
through DICE, the same system must give the same results as read from the
PDB, so the PDB run is the reference.
"""
import sqlite3
from contextlib import closing

import numpy as np
import pytest
import MDAnalysis as mda

from conftest import DATA_DIR, assert_dat_equal

Z = {"H": 1, "C": 6, "N": 7, "O": 8}
NMOL = ["1", "1", "4"]
RESNAMES = ["SEH", "CMB", "SOL"]
STEP = 350          # DICE configuration interval used in the fake .xyz


@pytest.fixture(scope="module")
def dice_system(tmp_path_factory):
    """
    Write the test trajectory as PDB + DICE .xyz + DICE .txt.

    The dummy atom X01 of the PDB is dropped, since it has no element.
    Returns a dict with the paths and the number of frames.
    """
    d = tmp_path_factory.mktemp("dice")
    u = mda.Universe(str(DATA_DIR / "traj20.pdb"))
    atoms = u.select_atoms("not name X01")
    symbols = [n[0] for n in atoms.names]

    pdb, xyz, txt = d / "sys.pdb", d / "sys.xyz", d / "sys.txt"
    with mda.Writer(str(pdb), multiframe=True) as w:
        for _ in u.trajectory:
            w.write(atoms)

    with open(xyz, "w") as f:
        for ts in u.trajectory:
            f.write(f"{len(atoms):12d}\n")
            f.write(f" Configuration number : {(ts.frame + 1) * STEP:8d}L = "
                    f"{50:9.4f}{50:9.4f}{50:9.4f}\n")
            for s, p in zip(symbols, atoms.positions):
                f.write(f"   {s:2s}{p[0]:15.5f}{p[1]:15.5f}{p[2]:15.5f}\n")

    with open(txt, "w") as f:
        f.write("*\n3\n")
        for r in RESNAMES:
            ag = atoms.select_atoms(f"resname {r}")
            mol = ag[ag.resindices == ag.resindices[0]]      # first molecule, without X01
            f.write(f"{len(mol)}\n")
            for a, p in zip(mol, mol.positions):
                f.write(f"1 {Z[a.name[0]]:3d} {p[0]:10.4f} {p[1]:10.4f} {p[2]:10.4f}"
                        f"  0.0000  0.0000  0.0000\n")

    return {"pdb": pdb, "xyz": xyz, "txt": txt, "n_frames": len(u.trajectory)}


def dice_txt_args(sys_, names=True):
    args = ["--dice", sys_["xyz"], "--dice-txt", sys_["txt"],
            "--nmol", *NMOL, "--resnames", *RESNAMES]
    if names:
        args += ["--names-from"] + [f"{r}={sys_['pdb']}" for r in RESNAMES]
    return args


def compare_runs(out_a, out_b):
    files_a = sorted(p.name.split("_", 1)[1] for p in out_a.parent.glob(f"{out_a.name}_*.dat"))
    files_b = sorted(p.name.split("_", 1)[1] for p in out_b.parent.glob(f"{out_b.name}_*.dat"))
    assert files_a == files_b and files_a
    for f in files_a:
        assert_dat_equal(out_b.parent / f"{out_b.name}_{f}", out_a.parent / f"{out_a.name}_{f}")


def test_dice_with_txt_topology_matches_pdb(run_illiad, dice_system):
    common = ["-r", "SEH", "-g", DATA_DIR / "grupos.txt", "-d", 6]
    ref = run_illiad(dice_system["pdb"], *common, prefix="pdb")
    dice = run_illiad(*dice_txt_args(dice_system), *common, prefix="dice")
    compare_runs(ref, dice)


def test_dice_with_pdb_topology_matches_pdb(run_illiad, dice_system):
    common = ["-r", "SEH", "-g", DATA_DIR / "grupos.txt"]
    ref = run_illiad(dice_system["pdb"], *common, prefix="pdb")
    dice = run_illiad(dice_system["pdb"], "--dice", dice_system["xyz"], *common, prefix="dice")
    compare_runs(ref, dice)


def test_dice_topology_file_is_written(run_illiad, dice_system):
    out = run_illiad(*dice_txt_args(dice_system, names=False), "-r", "SEH")
    top = mda.Universe(str(out.parent / f"{out.name}_dice_topology.pdb"))
    assert len(top.atoms) == sum(1 for _ in open(dice_system["xyz"]).readlines()[2:2 + len(top.atoms)])
    assert top.atoms.names[0] == "N1"           # generated: element + position
    assert set(top.residues.resnames) == set(RESNAMES)


def test_dice_begin_end_are_configuration_numbers(run_illiad, dice_system):
    out = run_illiad(*dice_txt_args(dice_system), "-r", "SEH", "-g", DATA_DIR / "grupos.txt",
                     "-b", 2 * STEP, "-e", 4 * STEP)
    lines = (out.parent / f"{out.name}_angles.dat").read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("Frame"))
    assert len(lines) - start - 1 == 3          # configurations 700, 1050, 1400


def test_dice_db_without_pdb(run_illiad, dice_system, tmp_path):
    db = tmp_path / "r.db"
    run_illiad(*dice_txt_args(dice_system, names=False), "-r", "SEH", "--db", db)
    with closing(sqlite3.connect(db)) as con:
        pdb_col, n = con.execute("SELECT pdb, n_frames FROM runs").fetchone()
    assert pdb_col.endswith("sys.xyz") and n == dice_system["n_frames"]


@pytest.mark.parametrize("bad", [
    ["--dice-txt", "x.txt", "--nmol", "1", "--resnames", "A"],                 # no --dice
    ["--dice", "x.xyz", "--dice-txt", "x.txt", "--resnames", "A"],             # no --nmol
    ["--dice", "x.xyz", "--dice-txt", "x.txt", "--nmol", "1", "2", "--resnames", "A"],
    ["x.pdb", "--dice", "x.xyz", "--dt", "2"],                                  # --dt with DICE
    ["--dice", "x.xyz", "--dice-txt", "x.txt", "--nmol", "1", "--resnames", "A",
     "--names-from", "A:x.pdb"],                                                # bad RES=PDB
    [],                                                                         # no input
])
def test_dice_invalid_arguments(bad):
    import illiad
    with pytest.raises(SystemExit):
        illiad.parse_args(["-r", "SEH", *bad])
