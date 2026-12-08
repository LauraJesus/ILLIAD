"""Unit tests of the helper functions."""
import numpy as np
import pytest
import MDAnalysis as mda

import illiad
from conftest import DATA_DIR


@pytest.fixture(scope="module")
def universe():
    return mda.Universe(str(DATA_DIR / "traj20.pdb"))


# ── parse_args ─────────────────────────────────────────────────────────────
def test_parse_args_defaults():
    args = illiad.parse_args(["x.pdb", "-r", "SEH"])
    assert (args.begin, args.end, args.max_dist, args.bin_width, args.dt) == (0, -1, -1, 10, None)


@pytest.mark.parametrize("bad", [["--bin-width", "0"], ["--bin-width", "-5"], ["--dt", "0"]])
def test_parse_args_rejects_invalid_values(bad):
    with pytest.raises(SystemExit):
        illiad.parse_args(["x.pdb", "-r", "SEH", *bad])


def test_parse_args_requires_reference():
    with pytest.raises(SystemExit):
        illiad.parse_args(["x.pdb"])


def test_output_prefix():
    assert illiad.output_prefix(illiad.parse_args(["dir/traj.pdb", "-r", "S"])) == "dir/traj"
    assert illiad.output_prefix(illiad.parse_args(["traj.pdb", "-r", "S", "-o", "p"])) == "p"


# ── mean_std ───────────────────────────────────────────────────────────────
def test_mean_std_matches_numpy():
    x = np.array([1.2, 3.4, 2.2, 5.0])
    avg, sd = illiad.mean_std(len(x), x.sum(), (x * x).sum())
    assert avg == pytest.approx(x.mean()) and sd == pytest.approx(x.std())


def test_mean_std_never_nan_for_constant_values():
    """Round-off can make sum_sq/n - avg² slightly negative; sigma must be 0, not NaN."""
    x = np.full(7, 1e8 + 0.1)
    _, sd = illiad.mean_std(len(x), x.sum(), (x * x).sum())
    assert sd == 0.0


# ── parse_groups_file ──────────────────────────────────────────────────────
def test_groups_types_follow_order_of_appearance(universe):
    cfg = illiad.parse_groups_file(str(DATA_DIR / "grupos.txt"), universe)
    assert list(cfg["types"]["SEH"].items())[:3] == [("1", 1), ("3", 2), ("4", 3)]
    assert cfg["types"]["SEH"]["a"] == 7
    assert cfg["groups"]["SEH"]["H0P"] == "a"


def test_groups_angles_by_name_and_by_index(universe):
    cfg = illiad.parse_groups_file(str(DATA_DIR / "grupos.txt"), universe)
    assert len(cfg["angles"]) == 2      # 'CMB O0R SEH C08 SEH H0P' and '5 7 9'
    assert len(cfg["dihedrals"]) == 2
    assert cfg["angles"][1] == [4, 6, 8]   # ids 5 7 9 -> 0-based indices


def test_groups_bad_lines_are_skipped_with_warning(universe, tmp_path, capsys):
    f = tmp_path / "g.txt"
    f.write_text("[ angle ]\nSEH C08 SEH H0P\nSEH XXX SEH C08 SEH H0P\n"
                 "[ dihedral ]\nSEH C08 SEH H0P\n")
    cfg = illiad.parse_groups_file(str(f), universe)
    assert cfg["angles"] == [] and cfg["dihedrals"] == []
    out = capsys.readouterr().out
    assert "angle line has 2 atoms" in out
    assert "no atom found for resname=SEH name=XXX" in out


def test_groups_energy_section_is_ignored(universe, tmp_path):
    f = tmp_path / "g.txt"
    f.write_text("[ energy ]\nanything here\n[ SEH ]\n1 H0G\n")
    cfg = illiad.parse_groups_file(str(f), universe)
    assert "energy" not in cfg["groups"] and cfg["groups"]["SEH"] == {"H0G": "1"}


def test_groups_without_file(universe):
    assert illiad.parse_groups_file(None, universe) == \
        {"angles": [], "dihedrals": [], "groups": {}, "types": {}}


# ── write_histogram ────────────────────────────────────────────────────────
def test_histogram_last_bin_is_narrower(tmp_path):
    edges, cols = illiad.write_histogram(tmp_path / "h.dat", [[1, 50, 179.9]],
                                         "Angle", 0, 180, 7)
    assert edges[-1] == 180 and edges[-1] - edges[-2] == pytest.approx(5)
    assert cols[0][0].sum() == 3


def test_frame_time():
    class TS:
        frame, time = 4, 123.0
    assert illiad.frame_time(TS, 2.5) == 10.0
    assert illiad.frame_time(TS, None) == 123.0
