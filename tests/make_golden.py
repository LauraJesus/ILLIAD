"""
Create (or recreate) the golden outputs used by test_regression.py.

Run it with the version of illiad.py you trust, ONLY when an output change
is intended and has been checked by hand:

    python tests/make_golden.py                   # uses src/illiad.py
    python tests/make_golden.py path/to/illiad.py # uses another version
"""
import shutil
import subprocess
import sys
from pathlib import Path

from cases import CASES, case_argv

TESTS_DIR = Path(__file__).parent
script = Path(sys.argv[1]) if len(sys.argv) > 1 else TESTS_DIR.parent / "src" / "illiad.py"

for name in CASES:
    out_dir = TESTS_DIR / "golden" / name
    shutil.rmtree(out_dir, ignore_errors=True)
    out_dir.mkdir(parents=True)
    argv = case_argv(name, TESTS_DIR / "data", out_dir / "t")
    subprocess.run([sys.executable, "-W", "ignore", str(script), *argv],
                   check=True, stdout=subprocess.DEVNULL)
    print(f"{name}: {len(list(out_dir.iterdir()))} files")
