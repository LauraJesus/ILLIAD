"""
Regression: the current code must reproduce the golden outputs.

The golden files were produced by the version validated against the C++
program. A failure here means the output changed: either a bug, or an
intended change that needs new golden files (see make_golden.py).
"""
import sqlite3
from contextlib import closing

import pytest

from cases import CASES, case_argv
from conftest import DATA_DIR, GOLDEN_DIR, assert_dat_equal


@pytest.mark.parametrize("case", CASES)
def test_outputs_match_golden(case, tmp_path):
    import illiad

    illiad.main(case_argv(case, DATA_DIR, tmp_path / "t"))

    golden = GOLDEN_DIR / case
    expected = sorted(p.name for p in golden.glob("*.dat"))
    produced = sorted(p.name for p in tmp_path.glob("*.dat"))
    assert produced == expected, "different set of output files"

    for name in expected:
        assert_dat_equal(tmp_path / name, golden / name)


def test_db_matches_dat_files(run_illiad, tmp_path):
    """--db must store exactly what the .dat files contain."""
    db = tmp_path / "r.db"
    out = run_illiad(DATA_DIR / "traj20.pdb", "-r", "SEH", "-g", DATA_DIR / "grupos.txt",
                     "-d", "6", "--db", db)
    with closing(sqlite3.connect(db)) as con:
        _check_db(con, tmp_path, out)


def _check_db(con, tmp_path, out):
    n_atom_rows = sum(len((tmp_path / f"{out.name}_H-dist_{r}.dat").read_text().splitlines()) - 1
                      for r in ("CMB", "SOL"))
    assert con.execute("SELECT COUNT(*) FROM atom_distances").fetchone()[0] == n_atom_rows

    n_frames = con.execute("SELECT n_frames FROM runs").fetchone()[0]
    n_angles = con.execute("SELECT COUNT(*) FROM geometry_stats WHERE kind='angle'").fetchone()[0]
    n_series = con.execute("SELECT COUNT(*) FROM geometry_series WHERE kind='angle'").fetchone()[0]
    assert n_series == n_frames * n_angles


def test_db_appends_runs(run_illiad, tmp_path):
    db = tmp_path / "r.db"
    for _ in range(2):
        run_illiad(DATA_DIR / "traj20.pdb", "-r", "SEH", "--db", db)
    with closing(sqlite3.connect(db)) as con:
        assert con.execute("SELECT COUNT(*) FROM runs").fetchone()[0] == 2
