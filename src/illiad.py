import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import calc_angles, calc_dihedrals
from MDAnalysis.analysis import distances as mda_distances
import argparse
import warnings
import illiad_db
import dice_io

# Comentários do código gerados com auxílio de IA (Claude, Anthropic) para facilitar a leitura por terceiros.


DIST_HEADER = " Id1   Label1  Id2   Label2     Dist     Sigma  Frequency\n"

# kind -> (column label, file suffix, histogram lower bound, upper bound)
GEOMETRY = {
    'angle':    ('Angle',    'angles',    0,    180),
    'dihedral': ('Dihedral', 'dihedrals', -180, 180),
}

def output_prefix(args):
    """
    Prefix used for every output file.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed arguments (uses ``output``, ``pdb`` and ``dice``).

    Returns
    -------
    str
        ``args.output`` if given, otherwise the input file name (the PDB, or
        the DICE .xyz when there is no PDB) without its extension.
    """
    if args.output:
        return args.output
    return (args.pdb or args.dice).rsplit('.', 1)[0]


def parse_args(argv=None):
    """
    Build the command-line parser and validate the arguments.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to parse. ``None`` reads ``sys.argv[1:]``; passing a list
        lets tests call ``main([...])`` without a subprocess.

    Returns
    -------
    argparse.Namespace
        Parsed arguments. Exits with an error message (via ``parser.error``)
        when a value is out of range.
    """
    parser = argparse.ArgumentParser(
        description="Calculate distances, angles, and dihedrals using MDAnalysis.")
    parser.add_argument("pdb", nargs="?",
                        help="Input PDB file (with --dice: topology only; not needed with --dice-txt)")
    parser.add_argument("-r", "--reference",   required=True, help="Reference residue name")
    parser.add_argument("-b", "--begin",       type=float, default=0,  help="Start time (ps)")
    parser.add_argument("-e", "--end",         type=float, default=-1, help="End time (ps)")
    parser.add_argument("-d", "--max-dist",    type=float, default=-1, help="Maximum distance (Å)")
    parser.add_argument("-g", "--groups",                    help="Groups definition file")
    parser.add_argument("-o", "--output",                    help="Output prefix")
    parser.add_argument("--all", action="store_true",        help="Save all frame distances (not implemented yet)")
    parser.add_argument("--bin-width", type=float, default=10,
                        help="Bin width (degrees) for the angle/dihedral frequency histograms")
    parser.add_argument("--dt", type=float,
                        help="Time between frames (ps). Frame i is at time i*dt. "
                             "Without it, the trajectory time is used (for multi-model "
                             "PDBs that is MDAnalysis' 1 ps default, i.e. the frame index)")
    parser.add_argument("--db",
                        help="SQLite file to also store the results in (created if missing; "
                             "each run is added to it)")
    parser.add_argument("--dice", metavar="XYZ",
                        help="DICE trajectory (outname.xyz). Coordinates come from it; atom and "
                             "residue names come from the PDB, which must list the atoms in the "
                             "same order as the DICE .txt. -b/-e are then configuration numbers")
    parser.add_argument("--dice-txt", metavar="TXT",
                        help="DICE .txt (ljname) to build the topology without a PDB "
                             "(needs --nmol and --resnames)")
    parser.add_argument("--nmol", type=int, nargs="+",
                        help="Number of molecules of each type, in the .txt order (as in the DICE input)")
    parser.add_argument("--resnames", nargs="+",
                        help="Residue name for each molecule type, in the .txt order (e.g. CMB SEH WAT)")
    parser.add_argument("--names-from", nargs="+", default=[], metavar="RES=PDB",
                        help="Take the atom names of a molecule type from a PDB of one molecule "
                             "(same atom order as the .txt), e.g. SEH=seh.pdb. "
                             "Types without it get generated names (C1, H2, ...)")
    args = parser.parse_args(argv)

    if args.bin_width <= 0:
        parser.error("--bin-width must be greater than 0")
    if args.dt is not None and args.dt <= 0:
        parser.error("--dt must be greater than 0")

    # input: a PDB, or DICE (.xyz + topology from a PDB or from the .txt)
    if args.dice_txt:
        if not args.dice:
            parser.error("--dice-txt needs --dice (the DICE .xyz trajectory)")
        if not args.nmol or not args.resnames:
            parser.error("--dice-txt needs --nmol and --resnames")
        if len(args.nmol) != len(args.resnames):
            parser.error("--nmol and --resnames must have the same number of values")
    elif not args.pdb:
        parser.error("give a PDB file, or --dice with --dice-txt")
    if args.dice and args.dt is not None:
        parser.error("--dt cannot be used with --dice (frame time is the configuration number)")
    try:
        args.names_pdb = dict(item.split("=", 1) for item in args.names_from)
    except ValueError:
        parser.error("--names-from expects RES=file.pdb")
    return args


def _is_atom_index(token):
    """
    Check whether a token is an atom index.

    Parameters
    ----------
    token : str
        Token from a line of the groups file.

    Returns
    -------
    bool
        True if the token is a pure integer.
    """
    try:
        int(token)
        return True
    except ValueError:
        return False

def _parse_atom_tokens(tokens, u):
    """
    Resolve the atoms of an [angle] or [dihedral] line.

    Each atom is given either by its index (``42``) or by a residue name
    followed by an atom name (``SEH C08``).

    Parameters
    ----------
    tokens : list of str
        Tokens of one line of the groups file.
    u : MDAnalysis.Universe
        Universe used for the selections.

    Returns
    -------
    list of MDAnalysis.AtomGroup
        One AtomGroup per atom found. Atoms that match nothing are skipped
        with a warning, so the caller must check the length.
    """
    atoms = []
    i = 0
    while i < len(tokens):
        if _is_atom_index(tokens[i]):
            ag = u.select_atoms(f"id {tokens[i]}")
            if len(ag) == 0:
                print(f"  WARNING: no atom found with id {tokens[i]}")
            else:
                atoms.append(ag)
            i += 1
        else:
            if i + 1 >= len(tokens):
                print(f"  WARNING: expected atomname after resname '{tokens[i]}'")
                break
            resname, atomname = tokens[i], tokens[i + 1]
            ag = u.select_atoms(f"resname {resname} and name {atomname}")
            if len(ag) == 0:
                print(f"  WARNING: no atom found for resname={resname} name={atomname}")
            else:
                atoms.append(ag)
            i += 2
    return atoms


def parse_groups_file(filename, u):
    """
    Read the groups file.

    Sections named ``angle``, ``dihedral`` or ``energy`` are read as such;
    any other section name is a residue, whose lines are
    ``<group label> <atom name> <atom name> ...``.

    Parameters
    ----------
    filename : str or None
        Path to the groups file. ``None`` returns empty configurations.
    u : MDAnalysis.Universe
        Universe used to resolve the atoms of angles and dihedrals.

    Returns
    -------
    dict
        ``'groups'``    : resname -> {atom name -> group label}
        ``'types'``     : resname -> {group label -> integer id}, in order of
        appearance (as ``types[rname][gname] = ++gnumber`` in the C++ code)
        ``'angles'``    : list of [i, j, k] atom indices
        ``'dihedrals'`` : list of [i, j, k, l] atom indices

    Notes
    -----
    The ``[energy]`` section is recognized but its content is ignored for now.
    """
    configs = {
        'angles': [],
        'dihedrals': [],
        'groups': {},   # resname -> {atomname -> group_label}
        'types':  {},   # resname -> {group_label -> int_id}
    }

    current_section = None
    rname = None

    if not filename:
        return configs

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith('['):
                section = line.replace('[', '').replace(']', '').strip()
                if section in ("angle", "dihedral", "energy"):
                    current_section = section
                else:
                    current_section = "group"
                    rname = section
                    configs['groups'][rname] = {}
                    configs['types'][rname]  = {}
                continue

            tokens = line.split()
            if not tokens:
                continue

            if current_section == "angle":
                atoms = _parse_atom_tokens(tokens, u)
                if len(atoms) == 3:
                    # Store atom indices from the original universe (positions update each frame)
                    indices = [ag.indices[0] for ag in atoms]
                    configs['angles'].append(indices)
                else:
                    print(f"  WARNING: angle line has {len(atoms)} atoms (expected 3): '{line}'")

            elif current_section == "dihedral":
                atoms = _parse_atom_tokens(tokens, u)
                if len(atoms) == 4:
                    indices = [ag.indices[0] for ag in atoms]
                    configs['dihedrals'].append(indices)
                else:
                    print(f"  WARNING: dihedral line has {len(atoms)} atoms (expected 4): '{line}'")

            elif current_section == "group":
                gname    = tokens[0]
                atomnames = tokens[1:]
                # assign integer id in order of appearance (like types[rname][gname]=++gnumber)
                if gname not in configs['types'][rname]:
                    configs['types'][rname][gname] = len(configs['types'][rname]) + 1
                for aname in atomnames:
                    configs['groups'][rname][aname] = gname

    return configs

def _group_codes(names, grp_of, grps_u):
    """
    Integer group code of each atom.

    Parameters
    ----------
    names : array_like of str
        Atom names.
    grp_of : dict
        Atom name -> group label, for one residue.
    grps_u : list of str
        Sorted unique group labels of that residue.

    Returns
    -------
    numpy.ndarray of int
        Index of the atom's group in ``grps_u``, or -1 when the atom belongs
        to no group.
    """
    return np.array([grps_u.index(grp_of[n]) if n in grp_of else -1 for n in names],
                    dtype=int)


def build_selections(u, ref_name, groups):
    """
    Build the atom selections, pair keys and empty accumulators.

    Each (reference atom name, other atom name) pair maps to an integer key,
    so per-frame distances can be accumulated with ``np.bincount``. The
    topology is fixed, so this is done once, before the frame loop.

    Parameters
    ----------
    u : MDAnalysis.Universe
        Loaded universe.
    ref_name : str
        Name of the reference residue.
    groups : dict
        ``configs['groups']`` from :func:`parse_groups_file`.

    Returns
    -------
    ref : dict
        Reference residue: ``'atoms'`` (AtomGroup), ``'names'`` (sorted unique
        atom names), ``'grps'`` (sorted unique group labels).
    sel : dict
        One entry per other residue name, with its AtomGroup, unique names,
        pair keys, group keys and the count / sum / sum-of-squares
        accumulators (per atom pair and per group pair).
    """
    ref_atoms = u.select_atoms(f"resname {ref_name}")
    ref_names_u, ref_codes = np.unique(ref_atoms.names, return_inverse=True)

    ref_grp_of   = groups.get(ref_name, {})
    ref_grps_u   = sorted(set(ref_grp_of.values()))
    ref_grp_code = _group_codes(ref_atoms.names, ref_grp_of, ref_grps_u)

    ref = {'atoms': ref_atoms, 'names': ref_names_u, 'grps': ref_grps_u}

    sel = {}
    other_resnames = [r for r in np.unique(u.atoms.resnames) if r != ref_name]
    for other_res in other_resnames:
        ag = u.select_atoms(f"resname {other_res}")
        oth_names_u, oth_codes = np.unique(ag.names, return_inverse=True)
        n_keys = len(ref_names_u) * len(oth_names_u)

        oth_grp_of   = groups.get(other_res, {})
        oth_grps_u   = sorted(set(oth_grp_of.values()))
        oth_grp_code = _group_codes(ag.names, oth_grp_of, oth_grps_u)
        n_grp_keys = len(ref_grps_u) * len(oth_grps_u)
        grp_key = np.where((ref_grp_code[:, None] >= 0) & (oth_grp_code[None, :] >= 0),
                           ref_grp_code[:, None] * len(oth_grps_u) + oth_grp_code[None, :],
                           -1)

        sel[other_res] = {
            'atoms':      ag,
            'names':      oth_names_u,
            'pair_key':   ref_codes[:, None] * len(oth_names_u) + oth_codes[None, :],
            'n':          np.zeros(n_keys, dtype=np.int64),
            'sum':        np.zeros(n_keys),
            'sumsq':      np.zeros(n_keys),
            'grps':       oth_grps_u,
            'grp_key':    grp_key,
            'grp_n':      np.zeros(n_grp_keys, dtype=np.int64),
            'grp_sum':    np.zeros(n_grp_keys),
            'grp_sumsq':  np.zeros(n_grp_keys),
        }
    return ref, sel


def frame_time(ts, dt, steps=None):
    """
    Time of a frame: ps for a PDB, configuration number for DICE.

    Parameters
    ----------
    ts : MDAnalysis.coordinates.base.Timestep
        Current timestep.
    dt : float or None
        Time between frames given with ``--dt``.
    steps : numpy.ndarray, optional
        DICE configuration number of each frame (from :func:`load_universe`).

    Returns
    -------
    float
        ``steps[ts.frame]`` for DICE; otherwise ``ts.frame * dt`` when ``dt``
        is given, else ``ts.time``.
    """
    if steps is not None:
        return steps[ts.frame]
    return ts.frame * dt if dt is not None else ts.time


def _accumulate_distances(ref_positions, s, max_dist):
    """
    Add one frame's distances to the accumulators of one residue.

    Parameters
    ----------
    ref_positions : numpy.ndarray, shape (n_ref, 3)
        Positions of the reference atoms in this frame.
    s : dict
        Entry of ``sel`` (from :func:`build_selections`); updated in place.
    max_dist : float
        Distance cutoff in Å. Pairs at or beyond it are skipped; a value
        <= 0 keeps every pair.
    """
    dist_mat = mda_distances.distance_array(ref_positions, s['atoms'].positions)

    if max_dist > 0:
        mask = dist_mat < max_dist
        d, keys, gkeys = dist_mat[mask], s['pair_key'][mask], s['grp_key'][mask]
    else:
        d, keys, gkeys = dist_mat.ravel(), s['pair_key'].ravel(), s['grp_key'].ravel()

    n_keys = len(s['n'])
    s['n']     += np.bincount(keys, minlength=n_keys)
    s['sum']   += np.bincount(keys, weights=d,     minlength=n_keys)
    s['sumsq'] += np.bincount(keys, weights=d * d, minlength=n_keys)

    # group accumulation (mirrors the C++ logic)
    in_grp = gkeys >= 0
    if in_grp.any():
        gk, gd = gkeys[in_grp], d[in_grp]
        n_grp_keys = len(s['grp_n'])
        s['grp_n']     += np.bincount(gk, minlength=n_grp_keys)
        s['grp_sum']   += np.bincount(gk, weights=gd,      minlength=n_grp_keys)
        s['grp_sumsq'] += np.bincount(gk, weights=gd * gd, minlength=n_grp_keys)


def accumulate(u, args, configs, ref, sel, steps=None):
    """
    Sweep the trajectory and accumulate every quantity.

    Distances go into the ``sel`` accumulators (in place); angles and
    dihedrals are stored frame by frame.

    Parameters
    ----------
    u : MDAnalysis.Universe
        Loaded universe.
    args : argparse.Namespace
        Uses ``begin``, ``end``, ``dt`` and ``max_dist``.
    configs : dict
        Output of :func:`parse_groups_file`.
    ref : dict
        Reference residue, from :func:`build_selections`.
    sel : dict
        Accumulators, from :func:`build_selections`; updated in place.
    steps : numpy.ndarray, optional
        DICE configuration numbers; when given, ``-b``/``-e`` refer to them.

    Returns
    -------
    dict
        ``'n_frames'``    : number of frames processed
        ``'frame_times'`` : time (ps) or DICE configuration of each processed frame
        ``'angle'``       : per-angle list of values in degrees, one per frame
        ``'dihedral'``    : same, for the dihedrals
    """
    series = {'angle':    [[] for _ in configs['angles']],
              'dihedral': [[] for _ in configs['dihedrals']]}
    measure = {'angle':    lambda p: calc_angles(p[0], p[1], p[2]),
               'dihedral': lambda p: calc_dihedrals(p[0], p[1], p[2], p[3])}

    if steps is not None:
        print("Frame time: DICE configuration number (-b/-e select configurations)")
    elif args.dt is not None:
        print(f"Frame time: frame index * {args.dt} ps (--dt)")
    else:
        print(f"Frame time: trajectory time (dt = {u.trajectory.dt} ps); "
              f"use --dt if -b/-e should be in real time")
    print(f"Processing {len(u.trajectory)} frames...")

    frame_times = []
    for ts in u.trajectory:
        time = frame_time(ts, args.dt, steps)
        if time < args.begin:
            continue
        if args.end >= 0 and time > args.end:
            break
        frame_times.append(time)

        for s in sel.values():
            _accumulate_distances(ref['atoms'].positions, s, args.max_dist)

        for kind, values in series.items():
            for i, indices in enumerate(configs[kind + 's']):
                pos = u.atoms[indices].positions   # positions update each frame
                values[i].append(np.degrees(measure[kind](pos)))

    print(f"Processed {len(frame_times)} frames.")
    return {'n_frames': len(frame_times), 'frame_times': frame_times, **series}


def mean_std(n, total, total_sq):
    """
    Mean and population standard deviation from running sums.

    Parameters
    ----------
    n : int
        Number of values.
    total : float
        Sum of the values.
    total_sq : float
        Sum of the squared values.

    Returns
    -------
    avg : float
        Mean.
    sd : float
        Population standard deviation; clipped at 0 to absorb round-off.
    """
    avg = total / n
    return avg, np.sqrt(max(total_sq / n - avg * avg, 0.0))


def write_atom_distances(prefix, u, ref, sel):
    """
    Write ``<prefix>_H-dist_<RES>.dat``, one file per other residue.

    Mirrors ``output_dist_stat`` of the C++ version.

    Parameters
    ----------
    prefix : str
        Output prefix.
    u : MDAnalysis.Universe
        Loaded universe.
    ref : dict
        Reference residue, from :func:`build_selections`.
    sel : dict
        Filled accumulators.

    Returns
    -------
    list of tuple
        ``(resname, id1, label1, id2, label2, dist, sigma, frequency)`` for
        each written row, for :func:`illiad_db.save_run`.

    Notes
    -----
    ``Id1``/``Id2`` are the position of the atom name inside its residue
    selection (last occurrence when a name repeats), as in the C++ output.
    """
    ref_atom_ids = {a.name: i for i, a in enumerate(ref['atoms'])}
    rows = []

    for other_res, s in sel.items():
        path = f"{prefix}_H-dist_{other_res}.dat"
        print(f"Writing atom-atom distances to: {path}")
        other_atom_ids = {a.name: i for i, a in enumerate(s['atoms'])}
        n_oth = len(s['names'])

        with open(path, 'w') as f:
            f.write(DIST_HEADER)
            # keys are ref-name-major and both name lists come sorted from
            # np.unique, so iterating keys in order sorts rows by (ref, other)
            for key in np.nonzero(s['n'])[0]:
                ref_aname = ref['names'][key // n_oth]
                oth_aname = s['names'][key % n_oth]
                n = s['n'][key]
                avg, sd = mean_std(n, s['sum'][key], s['sumsq'][key])
                id1 = ref_atom_ids.get(ref_aname, 0)
                id2 = other_atom_ids.get(oth_aname, 0)
                rows.append((other_res, id1, ref_aname, id2, oth_aname, avg, sd, n))
                f.write(f"{id1:4d} {ref_aname:>8s} {id2:4d} {oth_aname:>8s} "
                        f"{avg:8.3f} {sd:9.3f} {n:10d}\n")
    return rows


def write_group_distances(prefix, ref_name, ref, sel, types):
    """
    Write ``<prefix>_H-dist_<RES>_GROUP.dat``, one file per other residue.

    Mirrors ``output_grp_stat`` of the C++ version. Nothing is written when
    no group pair was ever accumulated.

    Parameters
    ----------
    prefix : str
        Output prefix.
    ref_name : str
        Name of the reference residue.
    ref : dict
        Reference residue, from :func:`build_selections`.
    sel : dict
        Filled accumulators.
    types : dict
        ``configs['types']`` from :func:`parse_groups_file`; gives the
        integer id written in ``Id1``/``Id2``.

    Returns
    -------
    list of tuple
        Same layout as :func:`write_atom_distances`, per group pair.
    """
    rows = []
    if not any(s['grp_n'].any() for s in sel.values()):
        return rows

    for other_res, s in sel.items():
        path = f"{prefix}_H-dist_{other_res}_GROUP.dat"
        print(f"Writing group distances to: {path}")
        n_oth = len(s['grps'])

        with open(path, 'w') as f:
            f.write(DIST_HEADER)
            for key in np.nonzero(s['grp_n'])[0]:
                ref_grp = ref['grps'][key // n_oth]
                oth_grp = s['grps'][key % n_oth]
                n = s['grp_n'][key]
                avg, sd = mean_std(n, s['grp_sum'][key], s['grp_sumsq'][key])
                ni = types.get(ref_name,  {}).get(ref_grp, 0)
                nj = types.get(other_res, {}).get(oth_grp, 0)
                rows.append((other_res, ni, ref_grp, nj, oth_grp, avg, sd, n))
                f.write(f"{ni:4d} {ref_grp:>8s} {nj:4d} {oth_grp:>8s} "
                        f"{avg:8.3f} {sd:9.3f} {n:10d}\n")
    return rows


def write_histogram(path, results, label, lo, hi, width):
    """
    Write the frequency of occurrence of each angle/dihedral.

    Parameters
    ----------
    path : str
        Output file.
    results : list of list of float
        Per-angle values, one per frame.
    label : str
        Column label (``'Angle'`` or ``'Dihedral'``).
    lo, hi : float
        Range covered by the bins, in degrees.
    width : float
        Bin width in degrees. When it does not divide the range, the last
        bin is narrower.

    Returns
    -------
    edges : numpy.ndarray
        Bin edges.
    columns : list of tuple
        Per angle, ``(counts, freqs)`` with freqs in percent.
    """
    edges = np.arange(lo, hi, width)
    edges = np.append(edges, hi)   # last bin is narrower when width does not divide the range

    with open(path, 'w') as f:
        header = f"{'Bin_start':>10} {'Bin_end':>10} {'Bin_center':>10}"
        for i in range(len(results)):
            header += f" {f'{label}_{i}_count':>16} {f'{label}_{i}_freq(%)':>18}"
        f.write(header + "\n")

        columns = []
        for data in results:
            counts, _ = np.histogram(data, bins=edges)
            n = counts.sum()
            freqs = 100.0 * counts / n if n > 0 else np.zeros(len(counts))
            columns.append((counts, freqs))

        for b in range(len(edges) - 1):
            start, end = edges[b], edges[b + 1]
            row = f"{start:10.2f} {end:10.2f} {(start + end) / 2:10.2f}"
            for counts, freqs in columns:
                row += f" {counts[b]:16d} {freqs[b]:18.2f}"
            f.write(row + "\n")

    return edges, columns


def _describe_atoms(u, indices):
    """
    Readable description of an angle/dihedral.

    Parameters
    ----------
    u : MDAnalysis.Universe
        Loaded universe.
    indices : list of int
        Atom indices.

    Returns
    -------
    str
        e.g. ``'CMB O0R (12) - SEH C08 (197)'``.
    """
    return " - ".join(f"{a.resname} {a.name} ({a.id})" for a in u.atoms[indices])


def load_universe(args):
    """
    Load the trajectory into an MDAnalysis Universe.

    Single entry point for reading input. Three cases:

    - PDB only: names and coordinates from the multi-frame PDB.
    - ``--dice`` + PDB: coordinates from the DICE .xyz, names from the PDB
      (same atom order as the DICE .txt).
    - ``--dice`` + ``--dice-txt``: topology built from the DICE .txt with
      ``--nmol`` / ``--resnames`` (names generated or taken from
      ``--names-from``), coordinates from the .xyz.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed arguments (uses ``pdb``, ``dice``, ``dice_txt``, ``nmol``,
        ``resnames`` and ``names_pdb``).

    Returns
    -------
    u : MDAnalysis.Universe
        Universe whose trajectory holds every frame of the input.
    steps : numpy.ndarray or None
        DICE configuration number of each frame (used as frame time), or
        ``None`` for a PDB trajectory.
    """
    if not args.dice:
        return mda.Universe(args.pdb), None

    if args.dice_txt:
        topology = dice_io.build_topology_from_txt(args.dice_txt, args.nmol,
                                                   args.resnames, args.names_pdb)
    else:
        topology = args.pdb
    u, steps, _ = dice_io.load_dice_universe(topology, args.dice)
    return u, steps


def write_dice_topology(prefix, u, txt):
    """
    Save the topology built from the DICE .txt as ``<prefix>_dice_topology.pdb``.

    Written with the first configuration, so the generated atom names can be
    checked (e.g. in VMD) and used in the groups file.

    Parameters
    ----------
    prefix : str
        Output prefix.
    u : MDAnalysis.Universe
        Universe returned by :func:`load_universe`.
    txt : str
        Path of the DICE .txt, only for the message.
    """
    path = f"{prefix}_dice_topology.pdb"
    u.trajectory[0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        u.atoms.write(path)
    print(f"Topology built from {txt}: {len(u.atoms)} atoms, "
          f"{len(u.residues)} molecules. Atom names saved in: {path}")

def write_geometry(prefix, kind, u, indices, results, n_frames, bin_width):
    """
    Write the statistics and the histogram of the angles or dihedrals.

    Produces ``<prefix>_<kind>s.dat`` (mean/std block, then frame-by-frame
    block) and ``<prefix>_<kind>s_hist.dat``.

    Parameters
    ----------
    prefix : str
        Output prefix.
    kind : {'angle', 'dihedral'}
        Which geometry to write.
    u : MDAnalysis.Universe
        Loaded universe.
    indices : list of list of int
        Atom indices of each angle/dihedral.
    results : list of list of float
        Per-angle values in degrees, one per processed frame.
    n_frames : int
        Number of processed frames.
    bin_width : float
        Histogram bin width in degrees.

    Returns
    -------
    dict
        ``kind``, ``atoms``, ``series``, ``edges`` and ``hist``, in the
        layout expected by :func:`illiad_db.save_run`.
    """
    label, suffix, lo, hi = GEOMETRY[kind]
    id_col = f"{label}_ID"

    path_avg = f"{prefix}_{suffix}.dat"
    with open(path_avg, 'w') as f:
        f.write(f"{id_col}    Average    StdDev\n")
        for i, data in enumerate(results):
            if data:
                f.write(f"{i:<{len(id_col) + 3}} {np.mean(data):.4f}    {np.std(data):.4f}\n")

        f.write("Frame   " + "   ".join(f"{label}_{i}" for i in range(len(indices))) + "\n")
        for frame_idx in range(n_frames):
            row = f"{frame_idx + 1:<8}"
            for values in results:
                if frame_idx < len(values):
                    row += f" {values[frame_idx]:.4f}"
            f.write(row + "\n")
    print(f"{label} statistics saved to: {path_avg}")

    path_hist = f"{prefix}_{suffix}_hist.dat"
    edges, hist = write_histogram(path_hist, results, label, lo, hi, bin_width)
    print(f"{label} frequency of occurrence saved to: {path_hist}")

    return {'kind': kind, 'atoms': [_describe_atoms(u, ix) for ix in indices],
            'series': results, 'edges': edges, 'hist': hist}

def main(argv=None):
    """
    Run the full analysis.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments; ``None`` reads ``sys.argv[1:]``.
    """
    args     = parse_args(argv)
    u, steps = load_universe(args)
    prefix   = output_prefix(args)
    if args.dice_txt:
        write_dice_topology(prefix, u, args.dice_txt)

    configs  = parse_groups_file(args.groups, u)
    ref, sel = build_selections(u, args.reference, configs['groups'])
    traj     = accumulate(u, args, configs, ref, sel, steps)

    atom_rows  = write_atom_distances(prefix, u, ref, sel)
    group_rows = []
    if configs['groups']:
        group_rows = write_group_distances(prefix, args.reference, ref, sel, configs['types'])

    geometries = [write_geometry(prefix, kind, u, configs[kind + 's'], traj[kind],
                                 traj['n_frames'], args.bin_width)
                  for kind in GEOMETRY if configs[kind + 's']]

    if args.db:
        # runs.pdb is NOT NULL: in DICE mode without a PDB, record the .xyz
        db_args = argparse.Namespace(**{**vars(args), 'pdb': args.pdb or args.dice})
        run_id = illiad_db.save_run(args.db, db_args, traj['n_frames'], traj['frame_times'],
                                    atom_rows, group_rows, geometries)
        print(f"Results saved to database: {args.db} (run_id = {run_id})")
    print("Done.")


if __name__ == "__main__":
    main()
