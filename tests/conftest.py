import re
import sys
from pathlib import Path

import pytest

TESTS_DIR = Path(__file__).parent
DATA_DIR = TESTS_DIR / "data"
GOLDEN_DIR = TESTS_DIR / "golden"

# make src/illiad.py and src/illiad_db.py importable
sys.path.insert(0, str(TESTS_DIR.parent / "src"))

_NUMBER = re.compile(r"^-?\d+(\.(\d+))?$")


def assert_dat_equal(actual, expected):
    """
    Compare two .dat files token by token.

    Text must match exactly; numbers may differ by at most one unit in the
    last printed decimal (e.g. 0.001 for '%.3f'), which absorbs round-off
    differences between NumPy versions without hiding real changes.
    """
    a_lines = Path(actual).read_text().splitlines()
    e_lines = Path(expected).read_text().splitlines()
    assert len(a_lines) == len(e_lines), \
        f"{Path(actual).name}: {len(a_lines)} lines, expected {len(e_lines)}"

    for n, (a_line, e_line) in enumerate(zip(a_lines, e_lines), start=1):
        a_tok, e_tok = a_line.split(), e_line.split()
        assert len(a_tok) == len(e_tok), f"{Path(actual).name}:{n}: '{a_line}' != '{e_line}'"
        for a, e in zip(a_tok, e_tok):
            m = _NUMBER.match(e)
            if m and _NUMBER.match(a):
                decimals = len(m.group(2) or "")
                tol = 10 ** -decimals if decimals else 0
                assert abs(float(a) - float(e)) <= tol + 1e-12, \
                    f"{Path(actual).name}:{n}: {a} != {e}"
            else:
                assert a == e, f"{Path(actual).name}:{n}: '{a}' != '{e}'"


@pytest.fixture
def run_illiad(tmp_path):
    """Run illiad.main with the given arguments inside a temporary folder."""
    import illiad

    def _run(*args, prefix="t"):
        out = tmp_path / prefix
        illiad.main([str(a) for a in args] + ["-o", str(out)])
        return out
    return _run
