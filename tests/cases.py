"""
Regression cases: command-line arguments run against tests/data.

`{data}` is replaced by the path of tests/data. The golden outputs of each
case live in tests/golden/<case name>/ and are created by make_golden.py.
"""
CASES = {
    "default":        "{data}/traj20.pdb -r SEH -g {data}/grupos.txt",
    "cutoff":         "{data}/traj20.pdb -r SEH -g {data}/grupos.txt -d 6",
    "time_window":    "{data}/traj20.pdb -r SEH -g {data}/grupos.txt --dt 2 -b 10 -e 30 --bin-width 7",
    "ref_cmb":        "{data}/traj20.pdb -r CMB -g {data}/grupos.txt -d 5",
    "no_groups":      "{data}/traj20.pdb -r SEH",
    "repeated_names": "{data}/traj20.pdb -r SOL -g {data}/grupos.txt -d 4",
}


def case_argv(name, data_dir, prefix):
    """Argument list of a case, writing its outputs with `prefix`."""
    return CASES[name].format(data=data_dir).split() + ["-o", str(prefix)]
