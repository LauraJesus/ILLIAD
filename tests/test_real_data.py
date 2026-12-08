"""
Regression on the real trajectory (teste_dados/traj10frames.pdb).

Skipped until the golden files exist. To create them, run the version that
was validated against the C++ program ONCE:

    python src/illiad.py teste_dados/traj10frames.pdb -r SEH \
        -g teste_dados/grupos.txt -o tests/golden/real/traj
"""
from pathlib import Path

import pytest

from conftest import GOLDEN_DIR, TESTS_DIR, assert_dat_equal

DATA = TESTS_DIR.parent / "teste_dados"
GOLDEN = GOLDEN_DIR / "real"

pytestmark = pytest.mark.skipif(
    not (DATA / "traj10frames.pdb").exists() or not any(GOLDEN.glob("*.dat")),
    reason="real data or tests/golden/real/ not available")


def test_real_trajectory_matches_golden(tmp_path):
    import illiad

    illiad.main([str(DATA / "traj10frames.pdb"), "-r", "SEH",
                 "-g", str(DATA / "grupos.txt"), "-o", str(tmp_path / "traj")])

    expected = sorted(p.name for p in GOLDEN.glob("*.dat"))
    assert sorted(p.name for p in tmp_path.glob("*.dat")) == expected
    for name in expected:
        assert_dat_equal(tmp_path / name, GOLDEN / name)
