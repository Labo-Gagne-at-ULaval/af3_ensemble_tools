#!/usr/bin/env python3
"""af3_ensemble_dedup: reduce an AlphaFold 3 conformer ensemble of a protein without losing diversity.

Keeps the fewest conformers such that every input conformer lies within a threshold
of a kept one, and no two kept ones are within that threshold of each other.
Cluster populations play no part. Optional steps then add back the fewest conformers
needed to preserve every local phi/psi state, and every side-chain contact and hydrogen bond
(backbone-to-backbone hydrogen bonds included).

Residues
  --core          used to superpose the models (default: suggested by the program)
  --measure-rmsd  used to compute the RMSD (default: everything except the floppy
                  chain ends found by the program)
  Residues in neither are excluded, and listed in the output.

All models are superposed once on the core; the RMSD of the measured residues is then
taken in that frame, without refitting. Two conformers are redundant when RMSD <= eps.

  --flex-loops    optional: very flexible measured regions taken out of the main RMSD
                  and compared separately, each against --eps-flex-loop. Then
                  D = max( RMSD_measured / eps , RMSD_loop1 / eps_flex_loop , ... )
                  and two conformers are redundant when D <= 1.

Suggested regions (--suggest)
  Prints a suggested core and suggested measured residues, and stops. The same --core-cutoff serves both methods.
  ca-ca     (default) without superposition: the residue whose CA-CA distances to the others vary most
            is dropped, until the spread is at most --core-cutoff for all. Core pieces too short to be useful are
            then dropped too. This is also what a run uses when --core or --measure-rmsd is not given.
  rmsf      all models are superposed on the first one with all residues, the core residue with the highest RMSF
            is dropped, and the models are superposed again on the rest, until the highest RMSF in the
            core is below --core-cutoff. The superposition and the RMSF both use the --atoms chosen.
            Each step is printed, with the highest, mean and SD of the RMSF over the core residues of that step, and
            suggest_rmsf.pdf, in the output folder, has one page per step: the RMSF plot on its full scale, and
            zoomed to 10 x --core-cutoff. To use the result, give it to
            --core and --measure-rmsd.

Selection (--method)
  cover     (default) the fewest conformers that cover the whole ensemble, found by local
            search and integer programming, then swapped at that size so that no two kept ones are within the
            threshold and the kept set is spread as evenly as possible. Also reports a proven
            lower limit on the number needed. Slowest, and not nested across thresholds.
  farthest  farthest-point picking, from the best ranked conformer outwards (from one of the two
            most different ones with --prefer-rank none), stopped
            when every conformer is covered. Fast, keeps the extremes, nested with --prefer-rank none, but needs
            more conformers for the same coverage.
  minimax   a minimax-linkage tree cut at the threshold, one representative per cluster.
            Close to complete linkage, but measuring to a cluster's best representative
            instead of its diameter. Gives a tree, and respects the threshold.

Best model and preference (--prefer-rank)
  The model with the best ranking_score, or the metric given, is always kept: it is fixed first, and the
  method then selects among the models farther than the threshold from it, so the kept set stays minimal
  and separated. Afterwards kept models are swapped for better ranked ones wherever the size, the coverage
  and the separation all survive. --prefer-rank none turns both off. Sweeps do the same.

Models added back (--phipsi, --phipsi-joint, --contacts)
  --phipsi looks at one residue at a time, and may use a different kept model for each. --phipsi-joint asks for one kept model
  that is within its limit at all the measured residues at once, so that no combination of states is lost, be it of two residues or more, near
  or far in the sequence. It needs a larger limit, e.g. --phipsi 10 --phipsi-joint 30.
  The fewest models that restore all the lost states are found for all kinds together: phi/psi, phi/psi combinations, contacts
  and hydrogen bonds. Each added model is then labelled by the kind of the states that it alone restores, or
  by several kinds, e.g. added_phipsi+hbonds, when it is needed for each of them. The lost state of a residue
  pair counts as a hydrogen-bond state when no kept model has the same hydrogen bonding there (a bond formed,
  or broken), and as a contact state otherwise. added_back.csv lists all that each added model restores.

Measured interactions (--keep-interactions)
  --keep-interactions FOLDER uses the results of af3_ensemble_hbonds.py, af3_ensemble_contacts.py and af3_ensemble_asa.py, run
  before on the same models. FOLDER holds their output folders, whatever their names; those that are missing are not used.
  Every hydrogen bond, salt bridge and hydrophobic interaction between measured residues then has a kept model where it is formed,
  and one where it is not, if the ensemble has both. The fewest models are added back for this, together with those of --phipsi
  and --contacts, which are not needed for it. interactions.csv gives how often each one is formed, before and after.
  --interaction-min-count N leaves out what is seen in fewer than N models (default 1: everything is kept). How often a state is
  seen in an AlphaFold 3 ensemble says little about its importance, so raise it only when many models are added for noise.
  With the relative ASA in FOLDER, --contacts ignores the side-chain contacts of surface residues: those where at least one residue
  is exposed (by the limit of af3_ensemble_asa.py, 25%) in all the models. A residue that is buried in one of them still counts, and
  so do all hydrogen bonds. --exposed-contacts keeps the ignored ones too.

Scores, printed at the end and in report.json
  Distances are in units of the threshold, so 1.0 is the threshold itself, and the similarity
  of two conformers is exp(-distance): 1 for identical, 0.37 at the threshold.
  diversity retained V  the effective number of distinct conformers in the reduced set, over
                        the same number for the full ensemble. A near-duplicate adds almost
                        nothing to either, so V stays near 1 even when most conformers go.
                        It is judged on the scale of the threshold in use: in a --sweep it does
                        not show the detail lost by raising eps, so do not choose eps on V alone. The sweep also gives V on
                        one fixed scale, that of --eps, which does show it.
  evenness J            0 to 1: how evenly the kept conformers are spread over the ground they
                        cover. 1 means every kept pair is equally dissimilar; a lower value
                        means some kept conformers sit in tight groups and others alone.
                        It too is judged on the scale of the threshold in use: when eps is far below the
                        RMSDs all models look unrelated and J is near 1, however crowded they are. The
                        sweep also gives J on the fixed scale of --eps, which compares rows directly.
  Vendi score           the effective number of distinct conformers, given for the full ensemble and for
                        the reduced set: exp of the entropy of the eigenvalues of the similarity matrix
                        divided by the number of models. From 1 (all identical) to the number of models
                        (all unrelated). Unlike V it counts every model equally, so crowding lowers it:
                        the reduced set can score higher than the full ensemble, by being more even, and
                        the ratio of the two is not a fraction retained. It depends on the scale as V and
                        J do, so a --sweep gives it on the scale of each eps and on that of --eps.
  Vendi per model       the RMSD Vendi score over the number of models: 1 when no two of them are alike, near 0
                        when most are redundant. It measures redundancy only, not what was lost (a single
                        model scores 1), so read it with the diversity retained. A --sweep gives it on the
                        scale of --eps, as any set looks free of redundancy on a very small scale.
  Two more Vendi scores do not use the RMSD, nor eps, and so check the reduction independently:
  phi/psi Vendi         one per residue: its effective number of backbone states, 1 when rigid
                        and 2 for two equally populated, well separated states. The similarity of two
                        models is exp(-(2 - cos dphi - cos dpsi) / w^2), w being --vendi-width. Averaged
                        over the measured residues. The profile (phipsi_vendi) covers the whole sequence and also gives phi and psi
                        apart, each by the same formula with its own term only; its plot shows these two.
  contact Vendi         one for the whole protein: the similarity of two models is the number of side-chain
                        contacts and hydrogen bonds they share, over the number present in either.
  phi/psi coverage      what the reduction lost of the backbone conformations, whatever the number of models in each. The
                        distance between two models at a residue is the larger of their phi and psi differences, in degrees. For
                        each residue: the largest distance from a model of the full ensemble to its nearest kept one (the
                        Hausdorff distance between the two ensembles), and the percentage of the models that have a kept one within
                        5, 10 and 20 degrees. --phipsi 10 adds back the fewest models that bring this largest distance to 10 at
                        most, at all measured residues. Each residue is judged alone.
  phi/psi combinations  the same when one kept model must represent several residues. For all the measured residues at once: the
                        largest distance, the number of models beyond 20, 30 and 60 degrees, and the largest dRMSD, the root mean square of all
                        the phi and psi differences. members.csv has both for each model. For two residues: phipsi_pairs.csv lists
                        the pairs above 10 degrees, and its plot shows all of them and those that are less well kept than their residues.
  All but the coverage are also given for the main group alone (the largest set of models linked by RMSD steps of
  at most --main-group-gap, 1.5 A by default) when some models stand apart from it. Such outsiders are nearly all kept, which
  raises V, and mixing them with the crowded main group lowers J.
  report.json also holds worst_case_loss, the distance from the worst-represented conformer to
  its nearest kept one (never above 1.0), and redundant, the fraction of kept conformers that
  have another kept one within the threshold (0 for the shape set, by construction).

Input : single-model .cif/.pdb files (folder or glob), or one multi-model .pdb.
        All models must hold the same protein atoms in the same order.
Output: models/ (relative links to the kept files and to their two AlphaFold 3 .json files,
        filename_confidences.json and filename_summary_confidences.json; a multi-model
        .pdb is written out instead), run.log (the command and all it printed), members.csv, added_back.csv
        (with --phipsi, --phipsi-joint, --contacts or --keep-interactions), interactions.csv (with --keep-interactions), report.json, rmsf.csv, map.csv, map_axes.csv
        (how much each residue contributes to the two axes of the map, in %), phipsi_coverage.csv, phipsi_pairs.csv and phipsi_vendi.csv, plus the
        plots rmsf, map, map_axes, phipsi_coverage, phipsi_pairs and phipsi_vendi (PNG by default; --png, --svg and --pdf choose the formats).
        models_metrics.csv has one line per kept model: how many models it represents (itself included), and its
        ranking_score, pTM, ipTM and fraction_disorder, from filename_summary_confidences.json, and its
        mean pLDDT over the measured residues and the --atoms chosen (from the B-factor column), each with the
        median, scaled MAD and maximum over the models it represents.
        With --map-regions, map_regions.csv and its plot: a second map with one region per axis.
        With --window, windows.csv has one line per window: the median, scaled MAD and maximum of
        its RMSD over all pairs of models, before (all) and after (red) the reduction.
        --sweep writes sweep.log, sweep.csv, sweep.json and the plot sweep instead, and leaves the
        results of a run in the same folder untouched.
        --suggest rmsf writes suggest_rmsf.pdf and suggest_rmsf.log (the command and all it printed) only, and leaves the rest of the folder untouched.
Needs : Python 3.9+, numpy, scipy >= 1.9; matplotlib >= 3.5 for the plots

Examples
  af3_ensemble_dedup.py models/ --start 25 --suggest ca-ca
  af3_ensemble_dedup.py models/ --start 25 --suggest rmsf --core-cutoff 0.5
  af3_ensemble_dedup.py models/ --start 25 --core A:36-54+62-85+104-128 --measure-rmsd A:32-144 --sweep
  af3_ensemble_dedup.py models/ --start 25 --core A:36-54+62-85+104-128 --measure-rmsd A:32-144 --sweep 0.1 0.6 0.02 1.15
  af3_ensemble_dedup.py models/ --start 25 --core A:36-54+62-85+104-128 --measure-rmsd A:32-144 --svg -o reduced
  af3_ensemble_dedup.py models/ --start 25 --measure-rmsd A:32-144 --flex-loops A:86-103 --eps-flex-loop 1.0 --phipsi 90 --contacts -o reduced
  af3_ensemble_dedup.py models/ --start 25 --keep-interactions interactions_full_ensemble -o reduced
"""
import argparse, collections, csv, glob, json, multiprocessing, multiprocessing.connection, os, re, shlex, shutil, sys, textwrap, time, traceback
from concurrent.futures import ThreadPoolExecutor
MAX_THREADS = 8
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")  # the workers below do the parallel work; set before numpy is loaded
from af3_ensemble_config import parse
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split())
BACKBONE = {"N", "CA", "C", "O", "OXT"}
ATOMSETS = {"ca": {"CA"}, "backbone": {"N", "CA", "C"}, "bb_extended": {"N", "CA", "C", "O", "CB"}, "heavy": None}
FORMATS = ["png", "svg", "pdf"]
PLOTS = ["rmsf", "map", "map_axes", "map_regions", "phipsi_coverage", "phipsi_pairs", "phipsi_vendi"]
COVERAGE = 5, 10, 20  # degrees: the phi/psi coverage is the share of the models that have a kept one within these
CHAIN = 20, 30, 60  # the same for all the measured residues at once, which small differences make larger
OUTPUTS = ["members.csv", "added_back.csv", "interactions.csv", "contacts.csv", "contact_states.npz", "rmsf.csv", "map.csv", "map_axes.csv", "map_regions.csv", "phipsi_coverage.csv", "phipsi_pairs.csv", "phipsi_vendi.csv", "windows.csv", "models_metrics.csv", "run.log", "report.json"] + \
          [f"{n}.{e}" for n in PLOTS for e in FORMATS]
SWEEP_OUTPUTS = ["sweep.csv", "sweep.json", "sweep.log"] + [f"{n}.{e}" for n in ("sweep", "sweep_vendi") for e in FORMATS]  # sweep_vendi: from earlier versions, only to be cleared
SUGGEST_PDF, SUGGEST_LOG = SUGGEST_OUTPUTS = ["suggest_rmsf.pdf", "suggest_rmsf.log"]
SWEEP_EPS = [0.1, 0.13, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0]      # --sweep rows, the --eps values
SWEEP_FLEX = [0.5, 0.75, 1, 1.5, 2, 3]                                   # --sweep columns, the --eps-flex-loop values
MAP_GAP = 1.5  # A; on the map, the main group is the largest set of models linked by RMSD steps no longer than this (default of --main-group-gap)
# Chemically equivalent side-chain atoms, exchanged together
SWAPS = {"PHE": [("CD1", "CD2"), ("CE1", "CE2")], "TYR": [("CD1", "CD2"), ("CE1", "CE2")],
         "ASP": [("OD1", "OD2")], "GLU": [("OE1", "OE2")], "ARG": [("NH1", "NH2")]}
DONORS = {("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"), ("ASN", "ND2"), ("GLN", "NE2"), ("HIS", "ND1"), ("HIS", "NE2"),
          ("LYS", "NZ"), ("SER", "OG"), ("THR", "OG1"), ("TRP", "NE1"), ("TYR", "OH")}
PHIPSI, CONTACTS, HBONDS, SALT, HYDROPHOBIC, JOINT = range(6)  # why a model is added back
REASONS = ["phipsi", "contacts", "hbonds", "salt_bridges", "hydrophobic", "phipsi_joint"]
REASON_TEXT = ["phi/psi", "contacts", "hydrogen bonds", "salt bridges", "hydrophobic interactions", "phi/psi combinations"]
CONTACT, SC_HBOND, BB_HBOND = 1, 2, 4   # the bits of a residue pair's state, 0 being apart
STATE_BITS = [("sidechain_contact", CONTACT), ("sidechain_hbond", SC_HBOND), ("backbone_hbond", BB_HBOND)]
ACCEPTORS = {("ASN", "OD1"), ("ASP", "OD1"), ("ASP", "OD2"), ("GLN", "OE1"), ("GLU", "OE1"), ("GLU", "OE2"),
             ("HIS", "ND1"), ("HIS", "NE2"), ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH")}


# ---------------------------------------------------------------- parallel work
_JOB = None


def _run_job(x):
    return _JOB(x)


def pmap(fn, items, threads=1, chunk=1):
    """fn over items, in order, in forked worker processes (they share the loaded models without copying).
    Runs one by one with threads=1, or where forking is not safe (anything but Linux)."""
    global _JOB
    items = list(items)
    threads = min(threads, -(-len(items) // chunk))
    if threads < 2 or not sys.platform.startswith("linux"):
        yield from map(fn, items)
        return
    _JOB = fn
    with multiprocessing.get_context("fork").Pool(threads) as pool:
        yield from pool.imap(_run_job, items, chunk)


def _send_all(conn, fn, x):
    for v in fn(x):
        conn.send(v)
    conn.close()


def guarded(fn, items, threads=1, deadline=np.inf, grace=1.0):
    """fn(item) yields better and better results; returns the last one of each item. Every item has a process of its
    own, so that one still busy after the deadline (time.monotonic) can be killed, whatever it is doing: compiled
    solvers do not always respect their time limit. An item is never killed before its first result."""
    items = list(items)
    best = [None] * len(items)
    if not sys.platform.startswith("linux") or multiprocessing.current_process().daemon:
        for k, x in enumerate(items):
            for best[k] in fn(x):
                pass
        return best
    ctx, todo, live = multiprocessing.get_context("fork"), list(range(len(items)))[::-1], {}
    try:
        while todo or live:
            while todo and len(live) < max(1, threads):
                k = todo.pop()
                get, put = ctx.Pipe(duplex=False)
                p = ctx.Process(target=_send_all, args=(put, fn, items[k]), daemon=True)
                p.start(); put.close(); live[get] = k, p
            over = time.monotonic() > deadline + grace
            for conn in multiprocessing.connection.wait(list(live), .1 if over else min(1., max(.02, deadline + grace - time.monotonic()))):
                k, p = live[conn]
                try:
                    best[k] = conn.recv()
                except EOFError:
                    del live[conn]; conn.close(); p.join()
                    if best[k] is None:
                        raise RuntimeError("a worker process stopped before it gave a result")
            for conn, (k, p) in list(live.items()):
                if best[k] is not None and time.monotonic() > deadline + grace:
                    p.kill(); p.join(); conn.close(); del live[conn]
    finally:
        for conn, (_, p) in live.items():
            p.kill(); p.join(); conn.close()
    return best


def tmap(fn, items, threads=1):
    """fn over items, in order, in threads: for work that numpy does outside the interpreter lock."""
    if threads < 2:
        return list(map(fn, items))
    with ThreadPoolExecutor(threads) as pool:
        return list(pool.map(fn, items))


# ---------------------------------------------------------------- input
def _cif_columns(path):
    """chain, residue number, residue, atom, element, altloc and x, y, z, B-factor columns of the atom table"""
    with open(path) as fh:
        text = fh.read()
    cols, at = [], 0 if text.startswith("_atom_site.") else text.find("\n_atom_site.") + 1
    if at or text.startswith("_atom_site."):
        while text.startswith("_atom_site.", at):
            end = text.find("\n", at)
            cols.append(text[at + 11:end].strip()); at = end + 1
    n = len(cols)
    end = text.find("\n#", at)
    tok = text[at:end if end >= 0 else len(text)].split() if n else []
    if not tok or len(tok) % n or not set(tok[::n]) <= {"ATOM", "HETATM"}:  # unusual layout: go line by line
        cols, rows = [], []
        for line in map(str.strip, text.splitlines()):  # cctbx (Phenix, Reduce2) indents the table
            if line.startswith("_atom_site."):
                cols.append(line.split(".", 1)[1].strip())
            elif cols and line.startswith(("ATOM", "HETATM")):
                rows.append(line.split())
            elif rows:
                break
        n = len(cols)
        tok = [t for row in rows for t in row]
        if not rows or any(len(row) != n for row in rows):
            raise ValueError(f"{path}: cannot read the atom table.")
    ix = {c: i for i, c in enumerate(cols)}
    if "pdbx_PDB_model_num" in ix and len(set(tok[ix["pdbx_PDB_model_num"]::n])) > 1:
        raise ValueError(f"{path}: multi-model mmCIF is not supported; split it, or use a multi-model PDB.")
    get = lambda c: tok[ix[c]::n]
    return ([get("auth_asym_id" if "auth_asym_id" in ix else "label_asym_id"), get("auth_seq_id" if "auth_seq_id" in ix else "label_seq_id"),
             get("label_comp_id"), get("label_atom_id"), get("type_symbol"), get("label_alt_id")],
            [get("Cartn_x"), get("Cartn_y"), get("Cartn_z"), get("B_iso_or_equiv") if "B_iso_or_equiv" in ix else ["nan"] * (len(tok) // n)])


def _pdb_columns(lines):
    L = [l for l in lines if l.startswith(("ATOM", "HETATM"))]
    return ([[l[21] for l in L], [l[22:27].strip() for l in L], [l[17:20].strip() for l in L], [l[12:16].strip() for l in L],
             [l[76:78].strip() or re.sub(r"\d", "", l[12:16]).strip()[:1] for l in L], [l[16] for l in L]],
            [[l[a:a + 8] for l in L] for a in (30, 38, 46)] + [[l[60:66].strip() or "nan" for l in L]])


def _protein_atoms(ident):
    """Which atoms are protein heavy atoms, and their (chain, number, residue, atom) keys"""
    ok = [res in AA and el not in ("H", "D") and alt in (".", "?", " ", "A", "") for _, _, res, _, el, alt in zip(*ident)]
    return np.array(ok, bool), [(c, q, res, name.strip('"')) for (c, q, res, name, _, _), k in zip(zip(*ident), ok) if k]


def _load(source, ref=None):
    """One model, from a path or a list of PDB lines. Returns error, (ident, mask, keys), xyz and B-factor of the protein atoms.
    With ref, the same tuple from the first model, the middle item is None when the atoms agree."""
    try:
        if isinstance(source, str) and source.lower().endswith(".cif"):
            ident, xyz = _cif_columns(source)
        elif isinstance(source, str):
            with open(source) as fh:
                ident, xyz = _pdb_columns(fh)
        else:
            ident, xyz = _pdb_columns(source)
        same = ref is not None and ident == ref[0]
        info = ref if same else (ident, *_protein_atoms(ident))
        number = lambda v: float("nan") if v in ("?", ".") else float(v)
        xyz = np.array([[float(v) for v in c] for c in xyz[:3]] + [[number(v) for v in xyz[3]]]).T.reshape(-1, 4)[info[1]]
        if ref is not None and not same and info[2] != ref[2]:
            return "differs", None, None
        return None, None if ref is not None else info, xyz
    except (ValueError, KeyError, OSError) as e:
        return (str(e) if not isinstance(e, KeyError) else f"{source}: the atom table has no {e} column."), None, None


class Ensemble:
    def __init__(self, source, offset=0, threads=1, start=None):
        files = []
        for s in source:
            files += (sorted(glob.glob(os.path.join(s, "**", "*"), recursive=True)) if os.path.isdir(s) else sorted(glob.glob(s)))
        files = [f for f in files if f.lower().endswith((".cif", ".pdb")) and os.path.isfile(f)]
        if not files:
            sys.exit("No .cif or .pdb models found.")
        self.blocks = None
        if len(files) == 1 and files[0].lower().endswith(".pdb"):
            blocks, cur = [], []
            for l in open(files[0]):
                if l.startswith("MODEL"):
                    cur = []
                elif l.startswith("ENDMDL"):
                    blocks.append(cur); cur = []
                else:
                    cur.append(l)
            if not blocks:
                sys.exit("Only one model found.")
            self.blocks = blocks
            self.names = [f"model_{i + 1:04d}" for i in range(len(blocks))]
            todo = blocks
        else:
            self.names = [os.path.splitext(os.path.basename(f))[0] for f in files]
            todo = files
        self.files = files
        err, ref, first = _load(todo[0])
        if err:
            sys.exit(err)
        self.keys, xyz = ref[2], [first]
        for name, (err, _, x) in zip(self.names[1:], pmap(lambda k: _load(todo[k], ref), range(1, len(todo)), threads, 16)):
            if err:
                sys.exit(f"{name}: atoms differ from those of {self.names[0]}." if err == "differs" else err)
            xyz.append(x)
        xyz = np.array(xyz)
        self.X, self.B = xyz[..., :3].copy(), xyz[..., 3]  # AlphaFold writes the pLDDT of each atom as its B-factor
        self.res, self.rid = [], []
        for k in self.keys:
            if not self.res or self.res[-1] != k[:3]:
                self.res.append(k[:3])
            self.rid.append(len(self.res) - 1)
        self.rid = np.array(self.rid)
        self.name = np.array([k[3] for k in self.keys])
        chains = list(dict.fromkeys(c for c, _, _ in self.res))
        shift = {c: offset for c in chains} if start is None else self.start_shift(start, chains)
        self.res = [(c, re.sub(r"-?\d+", lambda m: str(int(m[0]) + shift.get(c, 0)), q, count=1), n) for c, q, n in self.res]
        self.multichain = len({r[0] for r in self.res}) > 1

    @staticmethod
    def start_shift(text, chains):
        """'25' or 'A:25,B:3' -> what to add to the residue numbers of each chain, residue 1 becoming the number given"""
        out = {}
        for part in filter(None, re.split(r"[,\s]+", text)):
            m = re.fullmatch(r"(?:([^:]+):)?(-?\d+)", part)
            if not m:
                sys.exit(f"--start: cannot read '{part}'; give a number (chain A), or one per chain, e.g. A:25,B:3.")
            c = m[1] or "A"
            if c not in chains:
                sys.exit(f"--start: there is no protein chain {c}; the models have {', '.join(chains)}." + ("" if m[1] else " Name the chain, e.g. --start " + f"{chains[0]}:{m[2]}."))
            if c in out:
                sys.exit(f"--start gives chain {c} twice.")
            out[c] = int(m[2]) - 1
        return out

    def label(self, i):
        ch, seq, _ = self.res[i]
        return f"{ch}:{seq}" if self.multichain else seq

    def atoms(self, residues, kind):
        ok = np.isin(self.rid, list(residues))
        if ATOMSETS[kind]:
            ok &= np.isin(self.name, list(ATOMSETS[kind]))
        return np.where(ok)[0]

    def plddt(self, residues, kind):
        """Mean pLDDT of each model over these atoms; nan when the B-factors cannot be pLDDT values (absent, all equal, or outside 0-100)"""
        return self.B[:, self.atoms(residues, kind)].mean(1) if self.has_plddt() else np.full(len(self.X), np.nan)

    def has_plddt(self):
        B = self.B
        return not (np.isnan(B).all() or np.nanmin(B) == np.nanmax(B) or np.nanmin(B) < 0 or np.nanmax(B) > 100)

    def residue_plddt(self, models, kind):
        """Mean pLDDT of each residue over these atoms and over these models; None without pLDDT values"""
        if not self.has_plddt():
            return None
        b = self.B[models].mean(0)
        return np.array([b[self.atoms([i], kind)].mean() for i in range(len(self.res))])

    def atom(self, name):
        a = np.full(len(self.res), -1)
        w = np.where(self.name == name)[0]
        a[self.rid[w]] = w
        return a

    def segments(self, text):
        """PyMOL-style 'A:36-54+62-85' (commas also accepted) -> one sorted list of residue indices per segment"""
        out, ch = [], None
        for part in filter(None, re.split(r"[+,\s]+", text or "")):
            if ":" in part:
                ch, part = part.split(":", 1)
            m = re.fullmatch(r"(-?\d+)(?:-(-?\d+))?", part)
            if not m:
                sys.exit(f"Cannot read residue range '{part}'.")
            lo, hi = int(m[1]), int(m[2] or m[1])
            hit = [i for i, (c, q, _) in enumerate(self.res) if ch in (None, c) and lo <= int(re.sub(r"[A-Za-z]", "", q)) <= hi]
            if not hit:
                sys.exit(f"No residues match '{part}'.")
            out.append(hit)
        return out

    def parse(self, text):
        return {i for g in self.segments(text) for i in g}

    def ranges(self, idx):
        """PyMOL-style text, e.g. A:36-54+62-85"""
        out, idx = {}, sorted(idx)
        for g in runs(idx):
            while g:
                c = self.res[g[0]][0]
                k = [i for i in g if self.res[i][0] == c]
                g = g[len(k):]
                out.setdefault(c, []).append(self.res[k[0]][1] + (f"-{self.res[k[-1]][1]}" if len(k) > 1 else ""))
        return ", ".join(f"{c}:{'+'.join(v)}" for c, v in out.items())


def runs(idx, gap=0):
    out = []
    for i in sorted(idx):
        if out and i - out[-1][-1] <= gap + 1:
            out[-1].extend(range(out[-1][-1] + 1, i + 1))
        else:
            out.append([i])
    return out


# ---------------------------------------------------------------- geometry
def rigid_residues(ens, cutoff):
    """Superposition-free: drop the residue whose CA-CA distances to the rest vary most, until all are below cutoff (A)."""
    P = ens.X[:, ens.atom("CA")]
    n = len(P)
    mean = np.zeros((P.shape[1],) * 2)
    sq = mean.copy()
    for p in P:
        d = np.sqrt(((p[:, None] - p[None]) ** 2).sum(-1))
        mean += d; sq += d * d
    var = np.maximum(0, sq / n - (mean / n) ** 2)
    keep = np.arange(len(var))
    while len(keep) > 3:
        s = np.sqrt(var[np.ix_(keep, keep)].sum(1) / (len(keep) - 1))
        if s.max() <= cutoff:
            break
        keep = np.delete(keep, s.argmax())
    return set(keep.tolist())


def outside_core(ens, core):
    """The stretches outside the core, bridging core pieces of one or two residues, and whether each reaches a chain end"""
    ends = {i for i in range(len(ens.res)) if i in (0, len(ens.res) - 1)
            or ens.res[i - 1][0] != ens.res[i][0] or ens.res[i + 1][0] != ens.res[i][0]}
    return [(set(r), bool(ends & set(r))) for r in runs(set(range(len(ens.res))) - core, gap=2)]


def suggest_regions(ens, cutoff, min_run=3):
    """Suggested core, and the floppy chain ends. Everything else is internal and is measured by default."""
    core, tails = rigid_residues(ens, cutoff), set()
    for r, end in outside_core(ens, core):
        if end:
            tails |= r
        if end or len(r) >= min_run:
            core -= r
    return core, tails


def rmsf_steps(ens, kind, cutoff):
    """Superpose all models on the first one, drop the core residue with the highest RMSF, and again, until the highest is
    below cutoff (A) or only 3 residues are left. Yields the core (sorted indices) and the RMSF of every residue at each step."""
    use = ens.atoms(range(len(ens.res)), kind)
    rid, Y, core = ens.rid[use], ens.X, np.arange(len(ens.res))
    count = np.bincount(rid, minlength=len(ens.res))
    if (count == 0).any():
        sys.exit(f"--suggest rmsf: {ens.ranges(np.where(count == 0)[0])} has none of the --atoms {kind} atoms.")
    if kind != "heavy":
        Y = Y[:, use]
    while True:
        Y = superpose(Y, np.isin(rid, core), rounds=1)  # one round: the reference stays the first model
        if kind == "heavy":
            Y = canonical_symmetry(ens, Y)
        f = np.sqrt(np.bincount(rid, ((Y - Y.mean(0)) ** 2).sum(-1).mean(0), len(count)) / count)
        yield core, f
        if f[core].max() < cutoff or len(core) <= 3:
            return
        core = np.delete(core, f[core].argmax())


def suggest_by_rmsf(ens, kind, cutoff, path, title=None):
    """Prints the steps of rmsf_steps and plots them in a PDF. Returns the last core, and the floppy chain ends."""
    print(f"\nRMSF (A) of the core residues, {ATOM_LABEL[kind]}, after superposing on them; the highest is dropped until it is below {cutoff:g} A")
    try:
        pm = "±".encode(sys.stdout.encoding or "ascii") and "±"
    except (UnicodeEncodeError, LookupError):
        pm = "+/-"  # for a terminal that cannot show it
    print(f"{'Step_#':>6s}  {'n_res':>5s}  {'highest_rmsf':>12s}  {f'mean_rmsf {pm} sd_rmsf':>{18 + len(pm)}s}  core_residues")
    steps = []
    for core, f in rmsf_steps(ens, kind, cutoff):
        steps.append((core, f))
        print(f"{len(steps):6d}  {len(core):5d}  {f[core].max():12.3f}  {f[core].mean():9.3f} {pm} {f[core].std():<7.3f}  {ens.ranges(core)}", flush=True)
    try:
        plot_rmsf_steps(path, ens, steps, kind, cutoff, title)
        print(f"\n{len(steps)} pages of RMSF plots written to {path}\n")
    except ImportError:
        print("\nmatplotlib is not installed: the RMSF plots were skipped\n")
    core, f = steps[-1]
    if f[core].max() >= cutoff:
        sys.exit(f"No core found: with {len(core)} residues left, the highest RMSF is still {f[core].max():.3g} A; raise --core-cutoff.")
    core = set(core.tolist())
    return core, set().union(*(r for r, end in outside_core(ens, core) if end)) - core


def superpose(X, fit, rounds=10):
    ref = X[0]
    for _ in range(rounds):
        cm = X[:, fit].mean(1, keepdims=True)
        rm = ref[fit].mean(0)
        U, _, Vt = np.linalg.svd(np.einsum("nki,kj->nij", X[:, fit] - cm, ref[fit] - rm))
        U[:, :, 2] *= np.sign(np.linalg.det(U @ Vt))[:, None]
        Y = np.einsum("nki,nij->nkj", X - cm, U @ Vt) + rm
        new = Y.mean(0)
        if np.sqrt(((new[fit] - ref[fit]) ** 2).sum(1).mean()) < 1e-6:
            break
        ref = new
    return Y


def min_rmsd(A, threads=1):
    """RMSD of every pair after refitting on these same atoms (used for sliding windows)."""
    A = A - A.mean(1, keepdims=True)
    n, m = A.shape[:2]
    F = A.transpose(0, 2, 1).reshape(3 * n, m)
    S = (F @ F.T).reshape(n, 3, n, 3).transpose(0, 2, 1, 3)
    g = (A ** 2).sum((1, 2))
    D = np.zeros((n, n))

    def row(i):
        H = S[i, i + 1:]
        s = np.linalg.svd(H, compute_uv=False)
        s[:, 2] *= np.sign(np.linalg.det(H))
        D[i, i + 1:] = np.sqrt(np.maximum(0, (g[i] + g[i + 1:] - 2 * s.sum(1)) / m))

    tmap(row, range(n - 1), threads)
    return D + D.T


def frame_rmsd(A):
    """RMSD of every pair in the common core frame, without refitting."""
    n, m = A.shape[:2]
    F = A.reshape(n, -1) - A.reshape(n, -1).mean(0)
    g = (F ** 2).sum(1)
    D = np.sqrt(np.maximum(0, g[:, None] + g[None] - 2 * F @ F.T) / m)
    np.fill_diagonal(D, 0)
    return D


def canonical_symmetry(ens, Y):
    """Heavy-atom mode: name equivalent atoms consistently, by the assignment nearest the ensemble mean, iterated."""
    Y = Y.copy()
    groups = []
    for r in range(len(ens.res)):
        a = {ens.name[i]: i for i in np.where(ens.rid == r)[0]}
        sw = [(a[p], a[q]) for p, q in SWAPS.get(ens.res[r][2], []) if p in a and q in a]
        if sw:
            groups.append(np.array(sw))
    ref = Y[0].copy()
    for _ in range(5):
        for g in groups:
            p, q = g[:, 0], g[:, 1]
            same = ((Y[:, p] - ref[p]) ** 2 + (Y[:, q] - ref[q]) ** 2).sum((1, 2))
            swap = ((Y[:, q] - ref[p]) ** 2 + (Y[:, p] - ref[q]) ** 2).sum((1, 2))
            w = np.where(swap < same)[0]
            if len(w):
                t = Y[np.ix_(w, p)].copy()
                Y[np.ix_(w, p)] = Y[np.ix_(w, q)]
                Y[np.ix_(w, q)] = t
        ref = Y.mean(0)
    return Y


def window_starts(m, window):
    """First positions of the windows over m residues: every window // 4, and one that ends on the last residue"""
    last = max(0, m - window)
    return sorted({*range(0, last + 1, max(1, window // 4)), last})


def pair_stats(D):
    """Median, scaled MAD (1.4826 x, comparable to a standard deviation) and maximum over all pairs, and the pair at the maximum"""
    if len(D) < 2:
        return None
    v = D[np.triu_indices(len(D), 1)]
    med = np.median(v)
    return med, 1.4826 * np.median(np.abs(v - med)), v.max(), np.unravel_index(D.argmax(), D.shape)


def distances(ens, core, measured, flex, kind, window=0, threads=1, stats=None):
    """Separate distance matrices (A), all after one superposition on the core: the measured residues
    outside flexible loops, one per flexible loop, and optionally the largest local-window RMSD.
    A list given as stats receives the residues and the pair_stats of each window."""
    Y = superpose(ens.X, ens.atoms(core, "backbone"))
    if kind == "heavy":
        Y = canonical_symmetry(ens, Y)
    parts = {"measured": frame_rmsd(Y[:, ens.atoms(set(measured) - set().union(*flex), kind)])}
    for r in flex:
        parts["flex loop " + ens.ranges(r)] = frame_rmsd(Y[:, ens.atoms(r, kind)])
    if window:
        used, W = sorted(measured), None
        for s in window_starts(len(used), window):
            d = min_rmsd(Y[:, ens.atoms(used[s:s + window], kind)], threads)
            W = d if W is None else np.maximum(W, d)
            if stats is not None:
                stats.append((used[s:s + window], pair_stats(d)))
        parts["window"] = W
    return parts, Y


def combine(parts, eps, eps_flex=1.0, eps_window=1.0):
    return np.max([d / (eps if n == "measured" else eps_window if n == "window" else eps_flex) for n, d in parts.items()], axis=0)


# ---------------------------------------------------------------- selection (threshold is always 1)
def _minimal_rows(A):
    """Indices of constraints not implied by a tighter one."""
    U, ix = np.unique(A, axis=0, return_index=True)
    s = U.sum(1)
    U = U.astype(np.float32)
    implied = np.concatenate([((U[k:k + 2000] @ U.T >= s[None] - .5) & (s[None] < s[k:k + 2000, None] - .5)).any(1)
                              for k in range(0, len(U), 2000)])
    return ix[~implied]


def search_cover(R, seed=0, goal=0):
    """Small set cover on boolean R by local search: whenever every row is covered, drop a column and repair the
    gaps by swaps, giving more weight to the rows that stay uncovered longest. Stops early at goal columns."""
    rng = np.random.default_rng(seed)
    (m, n), F = R.shape, R.astype(float)
    on, cnt, best = np.zeros(n, bool), np.zeros(m, int), None
    while (cnt == 0).any():
        j = int((F[cnt == 0].sum(0) + rng.random(n) / 2).argmax())
        on[j] = True; cnt += R[:, j]
    weight, last = np.ones(m), np.zeros(n)
    gain, loss = np.zeros(n), F[cnt == 1].sum(0)  # weight newly covered by adding a column, or uncovered by removing it

    def flip(j, add):
        nonlocal gain, loss
        rows = np.where(R[:, j])[0]
        a, b = (rows[cnt[rows] == 0], rows[cnt[rows] == 1]) if add else (rows[cnt[rows] == 1], rows[cnt[rows] == 2])
        da, db = weight[a] @ F[a], weight[b] @ F[b]
        gain, loss = (gain - da, loss + da - db) if add else (gain + da, loss - da + db)
        cnt[rows] += 1 if add else -1
        on[j] = add; last[j] = t

    def worst(skip=-1):
        c = np.where(on)[0]
        c = c[c != skip] if len(c) > 1 else c
        c = c[loss[c] <= loss[c].min() + 1e-9]
        return int(c[last[c].argmin()])

    newest = -1
    for t in range(1, min(15000, 30 * n) + 1):
        while cnt.all():
            best = np.where(on)[0]
            if len(best) <= max(goal, 1):
                return best
            flip(worst(), False)
        if on.any():
            flip(worst(newest), False)
        gaps = np.where(cnt == 0)[0]
        c = np.where(R[gaps[rng.integers(len(gaps))]])[0]
        c = c[last[c] < t] if (last[c] < t).any() else c
        c = c[gain[c] >= gain[c].max() - 1e-9]
        newest = int(c[last[c].argmin()])
        flip(newest, True)
        gaps = np.where(cnt == 0)[0]
        weight[gaps] += 1
        gain = gain + F[gaps].sum(0)
    return best


def cover_bound(R):
    """Fewest columns that linear programming proves necessary, to cover every row of boolean R."""
    n = R.shape[1]
    lp = linprog(np.ones(n), A_ub=-csr_matrix(R.astype(float)), b_ub=-np.ones(len(R)), bounds=(0, 1), options=dict(time_limit=10))
    return int(np.ceil(lp.fun - 1e-6)) if lp.status == 0 else 1


def _solve_cover(R, deadline):
    """Set cover on boolean R: yields the cover found by a quick search with the bound set by linear programming,
    then, unless these already agree, what integer programming makes of it before the deadline."""
    n = R.shape[1]
    lb = cover_bound(R)
    pick = search_cover(R, goal=lb)
    yield pick, lb
    left = deadline - time.monotonic()
    if len(pick) > lb and left > .05:
        r = milp(np.ones(n), constraints=LinearConstraint(csr_matrix(R.astype(float)), 1, np.inf), integrality=np.ones(n),
                 bounds=Bounds(0, 1), options=dict(time_limit=left))
        if r.mip_dual_bound is not None and np.isfinite(r.mip_dual_bound):
            lb = max(lb, int(np.ceil(r.mip_dual_bound - 1e-6)))
        if r.x is not None and (r.x > .5).sum() < len(pick):
            pick = np.where(r.x > .5)[0]
        yield pick, lb


def strip_cover(A):
    """Drops the rows and columns that cannot change the smallest cover. Returns the rest, and which columns they are."""
    R, cols = A, np.arange(A.shape[1])
    while True:
        shape = R.shape
        R = R[_minimal_rows(R)]
        keep = _minimal_rows(~R.T)
        R, cols = R[:, keep], cols[keep]
        if R.shape == shape:
            return R, cols


def split_cover(R):
    """Independent parts of a stripped cover problem: the columns that settle the trivial parts, and the
    (rows, columns) of the others, largest first."""
    m, n = R.shape
    i, j = np.nonzero(R)
    _, part = connected_components(coo_matrix((np.ones(len(i)), (i, m + j)), shape=(m + n, m + n)), directed=False)
    parts = [(np.where(part[:m] == p)[0], np.where(part[m:] == p)[0]) for p in np.unique(part[:m])]
    easy = [c[0] for r, c in parts if len(r) == 1 or len(c) == 1]
    return easy, sorted((q for q in parts if len(q[0]) > 1 and len(q[1]) > 1), key=lambda q: -len(q[0]) * len(q[1]))


def join_cover(easy, hard, solved):
    pick, lb = list(easy), len(easy)
    for (_, c), (x, b) in zip(hard, solved):
        pick.extend(c[x]); lb += b
    return np.array(pick, int), lb


def min_cover(A, limit, threads=1):
    """Fewest columns of boolean A such that every row has one. Returns columns, proven lower bound.
    Redundant rows and columns are stripped until none is left; what remains usually falls apart into
    independent problems, which are solved in parallel. The limit is for all of them together."""
    deadline = time.monotonic() + limit
    R, cols = strip_cover(A)
    easy, hard = split_cover(R)
    pick, lb = join_cover(easy, hard, guarded(lambda q: _solve_cover(R[np.ix_(*q)], deadline), hard, threads, deadline))
    return cols[pick], lb


def even_out(D, S, rng, restarts=12):
    """Fixed size and full coverage: swap members to remove pairs closer than 1, then to raise equal-weight diversity."""
    A, Z = D <= 1, np.exp(-D)
    Ai = A.astype(np.int32)
    alone = Ai.sum(0) == 1  # nothing else is near these: they must stay

    def climb(S):
        S = np.array(S)
        cnt, tot = Ai[S].sum(0), Z[S].sum(0)  # kept models near each model, and their summed similarity to it
        for _ in range(40):
            moved = False
            for a in rng.permutation(len(S)):
                s = S[a]
                if alone[s]:
                    continue
                c = np.where(A[(cnt == 1) & A[s]].all(0))[0]  # what could replace s without losing coverage
                v, z = cnt[c] - Ai[s, c], tot[c] - Z[s, c]
                low = np.where(v == v.min())[0]
                i = low[z[low].argmin()]
                if (v[i], z[i]) < (cnt[s] - 1, tot[s] - 1 - 1e-9):
                    cnt += Ai[c[i]] - Ai[s]
                    tot += Z[c[i]] - Z[s]
                    S[a] = c[i]; moved = True
            if not moved:
                break
        return S, ((A[np.ix_(S, S)].sum() - len(S)) // 2, Z[np.ix_(S, S)].sum())

    best = climb(S)
    for _ in range(restarts if len(S) > 1 else 0):
        T = best[0].copy()
        cnt = Ai[T].sum(0)
        for a in rng.choice(len(T), max(1, len(T) // 4), replace=False):
            if alone[T[a]]:
                continue
            j = int(rng.choice(np.where(A[(cnt == 1) & A[T[a]]].all(0))[0]))
            if j not in T:
                cnt += Ai[j] - Ai[T[a]]; T[a] = j
        q = climb(T)
        if q[1] < best[1]:
            best = q
    return best


def spread_cover(D, S, rng, restarts=12):
    """Turns a cover into one whose members are all more than 1 apart, adding as few as possible."""
    S, (bad, _) = even_out(D, S, rng, restarts)
    for _ in range(max(10, len(S) // 4)):
        if not bad:
            break
        sub = D[np.ix_(S, S)] + np.eye(len(S)) * 1e9
        T = list(np.delete(S, np.unravel_index(sub.argmin(), sub.shape)[0]))
        while (left := np.where(D[:, T].min(1) > 1)[0]).size:
            T.append(int(left[(D[np.ix_(left, left)] <= 1).sum(1).argmax()]))
        S, (bad, _) = even_out(D, np.array(T), rng, restarts)
    if bad:  # guaranteed fallback: greedy separated cover
        T, left = [], np.ones(len(D), bool)
        while left.any():
            j = int(((D[:, left] <= 1).sum(1) * left).argmax()); T.append(j); left &= D[j] > 1
        S = np.array(T)
    return np.sort(S)


def select_cover(D, seed=0, limit=10, threads=1, tries=4, prove=True):
    """Fewest models that cover the ensemble and stay apart: the best of several independent searches, which run in
    parallel with the integer programme that gives the lower bound (prove=False leaves that out)."""
    deadline = time.monotonic() + limit
    R, cols = strip_cover(D <= 1)
    easy, hard = split_cover(R) if prove else ([], [])
    goal = cover_bound(R)

    def job(k):
        if k < len(hard):
            yield from _solve_cover(R[np.ix_(*hard[k])], deadline)
        else:
            rng = np.random.default_rng([seed, k - len(hard)])
            S = cols[search_cover(R, rng, goal)]
            yield spread_cover(D, S, rng), len(S)

    done = guarded(job, range(len(hard) + tries), threads, deadline)
    out, lb = done[len(hard):], None
    if prove:
        exact, lb = join_cover(easy, hard, done[:len(hard)])
        lb = max(lb, goal)
        if len(exact) < min(c for _, c in out):  # rare: the programme found a smaller cover than any search
            out.append((spread_cover(D, cols[exact], np.random.default_rng(seed)), len(exact)))
    return min((S for S, _ in out), key=lambda S: (len(S), np.exp(-D[np.ix_(S, S)]).sum())), lb


def select_farthest(D, first=None):
    S = [int(np.unravel_index(D.argmax(), D.shape)[0]) if first is None else first]
    m = D[S[0]].copy()
    while m.max() > 1:
        S.append(int(m.argmax())); m = np.minimum(m, D[S[-1]])
    return np.array(S)


def select_minimax(D):
    n = len(D)
    M, L = D.copy(), D + np.diag(np.full(n, np.inf))
    mem = np.eye(n, dtype=bool)
    act = np.ones(n, bool)
    while act.sum() > 1:
        i, j = np.unravel_index(L.argmin(), L.shape)
        if L[i, j] > 1:
            break
        M[i] = np.maximum(M[i], M[j]); mem[i] |= mem[j]; act[j] = False
        L[j] = L[:, j] = np.inf
        o = np.where(act)[0]; o = o[o != i]
        if len(o):
            E = np.where(mem[i] | mem[o], np.maximum(M[i], M[o]), np.inf).min(1)
            L[i, o] = L[o, i] = E
    return np.array([np.where(mem[c], M[c], np.inf).argmin() for c in np.where(act)[0]])


def prefer_rank(D, S, rank):
    """Replace members by better ranked models (0 is the best) where coverage and separation both survive, until none is left."""
    A, S = D <= 1, [int(q) for q in S]
    cnt, moved = A[:, S].sum(1), True
    while moved:
        moved = False
        for a in np.argsort(-rank[S]):  # the worst ranked first
            s, T = S[a], S[:a] + S[a + 1:]
            c = np.where(A[(cnt == 1) & A[:, s]].all(0) & (rank < rank[s]))[0]
            c = c[~A[np.ix_(c, T)].any(1)] if T else c
            if len(c):
                S[a] = int(c[rank[c].argmin()]); moved = True
                cnt += A[:, S[a]].astype(int) - A[:, s]
    return np.array(S)


def select(D, method, rank=None, **cover):
    """The kept models, sorted, and for method cover the proven lower bound. With rank (0 is the best), the best ranked model is
    fixed first. What it covers is then settled, and models that close to it are ruled out as kept ones, so that what remains is
    the same problem on the others: the result is as small as with the fixed model inside the integer programme."""
    top = None if rank is None else int(rank.argmin())
    rest = np.arange(len(D)) if top is None else np.where(D[:, top] > 1)[0]
    lb = None
    if method == "farthest":
        S = select_farthest(D, top)
    elif not len(rest):
        S, lb = np.array([], int), 0
    else:
        sub = D[np.ix_(rest, rest)]
        S, lb = select_cover(sub, **cover) if method == "cover" else (select_minimax(sub), None)
        S = rest[S]
    if top is not None:
        if method != "farthest":
            S, lb = np.r_[top, S], None if lb is None else lb + 1
        S = prefer_rank(D, S, rank)
    return np.sort(S), lb if method == "cover" else None


# ---------------------------------------------------------------- local states to preserve
def dihedral(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
    w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
    return np.degrees(np.arctan2((np.cross(b1, v) * w).sum(-1), (v * w).sum(-1)))


def phipsi(ens):
    N, CA, C, X = ens.atom("N"), ens.atom("CA"), ens.atom("C"), ens.X
    out = np.full((len(X), len(ens.res), 2), np.nan)
    for i in range(len(ens.res)):
        if i and ens.res[i - 1][0] == ens.res[i][0]:
            out[:, i, 0] = dihedral(X[:, C[i - 1]], X[:, N[i]], X[:, CA[i]], X[:, C[i]])
        if i + 1 < len(ens.res) and ens.res[i + 1][0] == ens.res[i][0]:
            out[:, i, 1] = dihedral(X[:, N[i]], X[:, CA[i]], X[:, C[i]], X[:, N[i + 1]])
    return out


def phipsi_rows(ang, residues, theta, S, threads=1):
    """One row per (conformer, residue) state not yet represented; True where a conformer would represent it."""
    def near(a, b):  # an angle that does not exist (chain ends) never tells two conformers apart
        d = np.abs(a[:, None] - b[None])
        return ~(np.minimum(d, 360 - d) > theta).any(-1)

    def one(i):
        a = ang[:, i]
        miss = ~near(a, a[S]).any(1)
        return (np.unique(near(a[miss], a), axis=0), int(miss.sum())) if miss.any() else None

    todo = sorted(residues)
    found = [(i, f) for i, f in zip(todo, tmap(one, todo, threads)) if f]
    return (np.vstack([f[0] for _, f in found]) if found else np.zeros((0, len(ang)), bool)), [i for i, f in found for _ in f[0]]


def phipsi_coverage(ang, S, threads=1):
    """Residues x models: the distance in degrees from each model to the nearest of the kept models S, at each residue.
    The distance is the larger of the phi and psi differences, as for --phipsi, so the highest of a residue is the Hausdorff
    distance between the full and the reduced ensembles. nan where neither angle exists."""
    def one(i):
        a = ang[:, i][:, ~np.isnan(ang[:, i]).any(0)]
        if not a.shape[1]:
            return np.full(len(ang), np.nan)
        d = np.abs(a[:, None] - a[S][None])
        return np.minimum(d, 360 - d).max(-1).min(1)

    return np.array(tmap(one, range(ang.shape[1]), threads))


def phipsi_whole(ang, residues, threads=1):
    """Two arrays, models x models, over all the residues given: the largest phi or psi difference, and the dihedral RMSD
    (root mean square of all the phi and psi differences), in degrees. Angles that do not exist are left out."""
    use = [(i, c) for i in sorted(residues) for c in (0, 1) if not np.isnan(ang[:, i, c]).any()]
    n = len(ang)

    def one(part):
        top, total = np.zeros((n, n), np.float32), np.zeros((n, n), np.float32)
        for i, c in part:
            a = ang[:, i, c].astype(np.float32)
            d = np.abs(a[:, None] - a[None])
            np.minimum(d, 360 - d, out=d)
            np.maximum(top, d, out=top)
            total += d * d
        return top, total

    parts = tmap(one, [q for q in (use[t::threads] for t in range(threads)) if q], threads) or [one([])]
    return np.max([q[0] for q in parts], axis=0), np.sqrt(sum(q[1] for q in parts) / max(1, len(use)))


def phipsi_pairs(ang, S, residues, whole, threads=1):
    """Combinations of conformations of two residues. For each pair: the largest distance from a model to its nearest kept one when the same
    kept model must represent both residues, the model concerned, and the number of models beyond each limit of COVERAGE.
    Arrays residues x residues, filled above the diagonal; the diagonal has the distance of each residue alone. whole: from phipsi_whole"""
    a = ang[:, residues]
    gone = np.setdiff1d(np.arange(len(ang)), S)
    size = len(residues)
    top, who = np.zeros((size, size)), np.full((size, size), S[0])
    beyond = np.zeros((len(COVERAGE), size, size), int)
    if not len(gone):
        return top, who, beyond

    def near(i):  # hundredths of a degree, in two bytes
        d = np.abs(a[gone, i][:, None] - a[S, i][None])
        return np.rint(100 * np.nanmax(np.minimum(d, 360 - d), -1)).astype(np.uint16)

    D = np.array(tmap(near, range(size), threads))
    alone = D.min(2)
    order = whole[np.ix_(gone, S)].min(1) * 100 + 1  # a pair is never worse than the whole chain

    def one(i):
        least = min(alone[i].max(), 100 * COVERAGE[0])
        m = np.where(order > least)[0]  # the others change neither the largest distance nor the counts
        if not len(m):
            m = alone[i].argmax()[None]
        mine = D[i][m]
        for j in range(i, size, 32):
            J = np.maximum(mine[None], D[j:j + 32][:, m]).min(2)
            k = J.argmax(1)
            t = np.arange(j, j + len(J))
            top[i, t], who[i, t] = J[np.arange(len(J)), k] / 100, gone[m[k]]
            for b, q in zip(beyond, COVERAGE):
                b[i, t] = (J > 100 * q).sum(1)

    tmap(one, range(size), threads)
    each = top.diagonal()
    return np.triu(np.maximum(top, np.maximum(each[:, None], each[None]))), who, beyond


def contact_states(ens, residues, hb=3.5, cut=4.5, sep=3, threads=1):
    """dict (i, j) -> one state per model, a mask of the bits above: 0 apart, CONTACT when side-chain heavy
    atoms lie within cut, SC_HBOND for a hydrogen bond involving a side chain, BB_HBOND for a backbone N-H...O=C
    one. Residues fewer than sep apart in sequence are skipped. The models hold no hydrogens, so a bond is taken
    on the donor-acceptor distance plus an angle above 90 degrees at each end, measured to the bonded heavy atoms."""
    nres, nm = len(ens.res), len(ens.X)
    side = ~np.isin(ens.name, list(BACKBONE))
    use = np.isin(ens.rid, list(residues))
    resn = [ens.res[r][2] for r in ens.rid]
    don = np.array([(r, a) in DONORS or (a == "N" and r != "PRO") for r, a in zip(resn, ens.name)])
    acc = np.array([(r, a) in ACCEPTORS or a in ("O", "OXT") for r, a in zip(resn, ens.name)])
    # bonded heavy-atom neighbours, from the first model, padded so the angles can be tested in one go
    nb = [[] for _ in ens.name]
    for p, q in cKDTree(ens.X[0]).query_pairs(1.75):
        nb[p].append(q); nb[q].append(p)
    wide = max(max(map(len, nb)), 1)
    nbi = np.zeros((len(nb), wide), int)
    nbm = np.zeros((len(nb), wide), bool)
    for k, v in enumerate(nb):
        nbi[k, :len(v)], nbm[k, :len(v)] = v, True

    def points_away(x, a, b):
        """True where every heavy atom bonded to a lies on the far side of a from b (angle at a above 90 deg)."""
        u = x[b] - x[a]
        return (((x[nbi[a]] - x[a][:, None]) * u[:, None]).sum(-1) < 0) | ~nbm[a]

    sub = np.where(use)[0]

    def one(m):
        x, out = ens.X[m], []
        pr = sub[cKDTree(x[sub]).query_pairs(cut, output_type="ndarray")]
        i, j = pr[:, 0], pr[:, 1]
        ri, rj = ens.rid[i], ens.rid[j]
        ok = np.abs(ri - rj) >= sep
        i, j, ri, rj = i[ok], j[ok], ri[ok], rj[ok]
        key = np.minimum(ri, rj) * nres + np.maximum(ri, rj)
        h = ((don[i] & acc[j]) | (acc[i] & don[j])) & (np.linalg.norm(x[i] - x[j], axis=1) <= hb)
        if h.any():
            h[h] = points_away(x, i[h], j[h]).all(1) & points_away(x, j[h], i[h]).all(1)
        sc = side[i] | side[j]
        for mask, bit in ((side[i] & side[j], CONTACT), (h & sc, SC_HBOND), (h & ~sc, BB_HBOND)):
            k = np.unique(key[mask])
            out.append((np.full(len(k), m), k, np.full(len(k), bit, np.int8)))
        return tuple(np.concatenate(v) for v in zip(*out))

    mods, keys, bits = zip(*pmap(one, range(nm), threads, 16))
    if not sum(map(len, keys)):
        return {}
    uniq, inv = np.unique(np.concatenate(keys), return_inverse=True)
    S = np.zeros((len(uniq), nm), np.int8)
    np.bitwise_or.at(S, (inv, np.concatenate(mods)), np.concatenate(bits))
    return {(int(k // nres), int(k % nres)): S[t] for t, k in enumerate(uniq)}


def contact_rows(P, S, min_count):
    """One row per state of a residue pair that no kept model S has, its (pair, state), and its kind: HBONDS when the hydrogen
    bonding differs from that of every kept model, or, if only the combination is new, when it includes a bond; else CONTACTS."""
    rows, lost, kind = [], [], []
    bond = SC_HBOND | BB_HBOND
    for k, s in P.items():
        kept = np.unique(s[S])
        for st in np.setdiff1d(np.unique(s), kept):
            has = s == st
            if has.sum() >= min_count:
                new_bonding, new_contact = (st & bond) not in kept & bond, (st & CONTACT) not in kept & CONTACT
                rows.append(has); lost.append((k, int(st)))
                kind.append(HBONDS if new_bonding or (not new_contact and st & bond) else CONTACTS)
    return (np.array(rows) if rows else np.zeros((0, len(next(iter(P.values()))) if P else 0), bool)), lost, kind


class Measured:
    """The interactions of --keep-interactions: rows holds, for each, True for the models that have it"""
    def __init__(self, text, ens, residues):
        import af3_ensemble_query as query  # here: it imports this program
        results = query.Results(text, argparse.Namespace(start=None, offset=0), [])
        mine = [(c, name) for c, _, name in ens.res]
        if mine != [(c, name) for (c, _), name in results.res.items()]:
            sys.exit(f"--keep-interactions: the results in {text} do not have the same residues as the models. If they were made with --exclude, run them again without it.")
        self.other_numbers = [(c, q) for c, q, _ in ens.res] != list(results.res)
        at = {r: k for k, r in enumerate(results.res)}
        names = [query.plain(m) for m in ens.names]
        place = {}
        for program, part in results.parts.items():
            if program == "af3_ensemble_phipsi":
                continue
            missing = [m for m in names if m not in part.at]
            if missing:
                sys.exit(f"--keep-interactions: {len(missing)} of the {len(names)} models are not in {part.folder}, e.g. {missing[0]}. Run {program}.py on all the models.")
            place[program] = [part.at[m] for m in names]
        self.exposed, self.limit = None, results.limit()
        if "af3_ensemble_asa" in place:
            known = results.exposed  # without the residues that --exclude of af3_ensemble_asa.py removed: these do not count as exposed
            self.exposed = np.array([r in known and known[r][place["af3_ensemble_asa"]].all() for r in results.res])  # in all the models
        self.left_out = list(dict.fromkeys(filter(None, (results.parts[p].settings.get("excluded") for p in place))))
        self.items, self.rows, self.unmeasured = [], [], 0  # items: (kind, residue, atom, residue, atom), the atoms for hydrogen bonds only
        kinds = {"salt": SALT, "hbond": HBONDS, "hydrophobic": HYDROPHOBIC}
        for key, v in results.found.items():
            i, j = at[v.a], at[v.b]
            has = v.has[place["af3_ensemble_hbonds" if key[0] == "hbond" else "af3_ensemble_contacts"]]
            if not {i, j} <= residues:
                self.unmeasured += bool(has.any())
            elif has.any():
                self.items.append((kinds[key[0]], i, (v.atoms or ("", ""))[0], j, (v.atoms or ("", ""))[1])); self.rows.append(has)
        self.used = {}  # {kind: definition}
        if "af3_ensemble_hbonds" in place:
            self.used[HBONDS] = results.parts["af3_ensemble_hbonds"].settings["definition"]
        if "af3_ensemble_contacts" in place:
            cutoffs = results.parts["af3_ensemble_contacts"].settings
            self.used[SALT], self.used[HYDROPHOBIC] = f"{cutoffs['salt_cutoff']:g} A", f"{cutoffs['hydrophobic_cutoff']:g} A"
        self.missing = [t for p, t in (("af3_ensemble_hbonds", "hydrogen bonds"), ("af3_ensemble_contacts", "salt bridges and hydrophobic interactions"),
                                       ("af3_ensemble_asa", "ASA")) if p not in place]

    def name(self, item, ens):
        kind, i, x, j, y = item
        side = lambda r, atom: f"{ens.res[r][2]}{ens.label(r)}" + (f".{atom}" if atom else "")
        return f"{side(i, x)}-{side(j, y)}"

    def lost(self, S, min_count, ens):
        """As contact_rows: one row per interaction that no kept model S has, or that they all have while other models do not"""
        rows, what, kind = [], [], []
        for item, has in zip(self.items, self.rows):
            for state, word in ((has, "formed"), (~has, "not_formed")):
                if state.sum() >= max(min_count, 1) and not state[S].any():
                    rows.append(state); kind.append(item[0]); what.append(f"{self.name(item, ens)}({REASONS[item[0]]}_{word})")
        return np.array(rows).reshape(-1, len(ens.names)).astype(bool), what, kind

    def save(self, path, ens, final):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["kind", "definition", "residue_1", "atom_1", "residue_2", "atom_2", "n_models_all", "percent_all", "n_models_reduced", "percent_reduced", "lost"])
            for (kind, i, x, j, y), has in sorted(zip(self.items, self.rows), key=lambda q: q[0]):
                kept = has[final]
                w.writerow([REASONS[kind], self.used[kind], f"{ens.res[i][2]}{ens.label(i)}", x, f"{ens.res[j][2]}{ens.label(j)}", y, has.sum(), f"{100 * has.mean():.1f}",
                            kept.sum(), f"{100 * kept.mean():.1f}", "formed" if not kept.any() else "not_formed" if kept.all() and not has.all() else ""])


def without_exposed(P, exposed):
    """The states of contact_states without the side-chain contacts of the residues that are exposed, and how many pairs this changes"""
    out = {k: s & ~np.int8(CONTACT) if exposed[k[0]] or exposed[k[1]] else s for k, s in P.items()}
    return out, sum(bool((s & CONTACT).any()) and out[k] is not s for k, s in P.items())


def added_for(need, kind, added):
    """The kinds of the states that each added model alone restores among the added ones; of all it restores if there is none"""
    kind, R = np.asarray(kind), need[:, added]
    alone = R.sum(1) == 1
    return [tuple(sorted(set(kind[R[:, k] & alone].tolist()) or set(kind[R[:, k]].tolist()))) for k in range(len(added))]


def clashes(ens, cut=2.0, threads=1):
    """Heavy-atom pairs closer than cut (A), at least two residues apart, disulfides ignored. Reported, never filtered."""
    sg = ens.name == "SG"

    def one(m):
        p = cKDTree(ens.X[m]).query_pairs(cut, output_type="ndarray")
        return int(((np.abs(ens.rid[p[:, 0]] - ens.rid[p[:, 1]]) >= 2) & ~(sg[p[:, 0]] & sg[p[:, 1]])).sum())

    return np.array(list(pmap(one, range(len(ens.X)), threads, 16)))


# ---------------------------------------------------------------- scores
def max_diversity(Z, sweeps=3000, tol=1e-5):
    """Largest sum of weights w >= 0 for which no model's summed similarity, Z w, needs to exceed 1."""
    # active set: solve for the models in use, drop the negative weights, bring in the most neglected models
    on = np.ones(len(Z), bool)
    for _ in range(60):
        try:
            v = np.linalg.solve(Z[np.ix_(on, on)], np.ones(on.sum()))
        except np.linalg.LinAlgError:
            break
        if v.min() < 0:
            on[np.where(on)[0][v < 0]] = False
            continue
        w = np.zeros(len(Z)); w[on] = v
        short = 1 - Z @ w
        if short.max() <= tol:
            return w.sum()
        on |= short > max(tol, short.max() / 2)
    w = np.zeros(len(Z)); g = np.zeros(len(Z))  # slow but sure
    for _ in range(sweeps):
        big = 0.
        for i in range(len(Z)):
            d = max(0., w[i] + 1 - g[i]) - w[i]
            if d:
                g += Z[i] * d; w[i] += d; big = max(big, abs(d))
        if big < tol:
            break
    return w.sum()


def vendi(Z):
    """Vendi score (order 1): exp of the Shannon entropy of the eigenvalues of Z / n, Z being a similarity matrix with
    ones on its diagonal. exp(-RMSD) has no negative eigenvalues; the largest of several distances (flexible loops,
    windows) can give slightly negative ones, which are left out."""
    return spectrum_vendi(np.linalg.eigvalsh(Z / len(Z)))


def spectrum_vendi(p):
    p = p[p > 1e-15]
    p = p / p.sum()
    return float(np.exp(-(p * np.log(p)).sum()))


def low_rank(d2, n, tol=1e-6):
    """Features L (models x few) with L @ L.T equal to the similarity matrix exp(-d2) within tol, by pivoted Cholesky.
    d2(i) gives the row i of d2. The spectrum of any subset of models then takes a small matrix only."""
    left, L = np.ones(n), np.zeros((n, 0))
    while left.max() > tol and L.shape[1] < n:
        i = int(left.argmax())
        c = (np.exp(-d2(i)) - L @ L[i]) / np.sqrt(left[i])
        L = np.c_[L, c]
        left = np.maximum(0, left - c * c)
        left[i] = 0
    return L


class LocalVendi:
    """Vendi scores that do not use the RMSD: one per residue on phi/psi, and one on contacts and hydrogen bonds."""
    def __init__(self, ang, states, residues, width, threads=1, others=()):
        """residues: those that count in the average; others: those that are only given a score of their own"""
        self.residues, n = sorted({*residues, *others}), len(ang)
        self.counted = np.isin(self.residues, list(residues))
        self.rad, self.w2, self.apart = np.radians(ang), np.radians(width) ** 2, None
        self.L = list(pmap(self.features, self.residues, threads))
        bits = [(s & b) > 0 for s in states.values() for _, b in STATE_BITS]
        B = np.array([b for b in bits if b.any()], np.float32).reshape(-1, n).T
        both, size = (B @ B.T).astype(float), B.sum(1).astype(float)
        either = size[:, None] + size[None] - both
        self.J = np.divide(both, either, out=np.ones((n, n)), where=either > 0)  # shared / present in either

    def features(self, i, angles=(0, 1)):
        """Of the residue i, for phi (0), psi (1) or both; an angle that does not exist (chain ends) is left out"""
        a = self.rad[:, i, list(angles)]
        a = a[:, ~np.isnan(a).any(0)]
        return low_rank(lambda k: (1 - np.cos(a - a[k])).sum(1) / self.w2, len(a)) if a.shape[1] else None

    @staticmethod
    def effective(L, T):
        L = L[T] / np.sqrt(len(T))
        return spectrum_vendi(np.linalg.eigvalsh(L.T @ L if L.shape[1] < len(L) else L @ L.T))

    def profile(self, T):
        """One score per residue, phi and psi together"""
        return np.array([self.effective(L, T) if L is not None else 1. for L in self.L])

    def angle_profile(self, T):
        """Two scores per residue, phi and psi apart; nan where the angle does not exist"""
        if self.apart is None:
            self.apart = [[self.features(i, [c]) for c in (0, 1)] for i in self.residues]
        return np.array([[np.nan if L is None else self.effective(L, T) for L in q] for q in self.apart])

    def both(self, T):
        """phi/psi score averaged over the residues that count, and contact score, of the models T"""
        return float(self.profile(T)[self.counted].mean()), vendi(self.J[np.ix_(T, T)])


def scores(D, S, full=None):
    """Scores of the kept models S, and (diversity, Vendi score) of the full ensemble, to be passed back as full"""
    Z = np.exp(-D)
    full = full or (max_diversity(Z), vendi(Z))
    DX = full[0]
    ZS = Z[np.ix_(S, S)]
    dS, d2 = max_diversity(ZS), 1 / ZS.mean()
    off = D[np.ix_(S, S)] + np.eye(len(S)) * 1e9
    return dict(kept=len(S), worst_case_loss=float(D[:, S].min(1).max()), redundant=float((off.min(1) <= 1).mean()),
                diversity_retained_V=dS / DX, evenness_J=d2 / dS, combined_E=d2 / DX, full_ensemble_E=1 / Z.mean() / DX,
                vendi=vendi(ZS), vendi_full_ensemble=full[1]), full


# ---------------------------------------------------------------- plots
def rmsf(ens, Y, kind):
    """Per-residue RMSF (A) about the mean of the superposed models Y, over the selected atoms."""
    f = ((Y - Y.mean(0)) ** 2).sum(-1).mean(0)
    return np.array([np.sqrt(f[ens.atoms([i], kind)].mean()) for i in range(len(ens.res))])


def mds(A):
    """Classical MDS in 2D of the RMSD between superposed models, and the share of variation on each axis.
    RMSD without refitting is a Euclidean distance, so this equals a PCA of the coordinates."""
    n = len(A)
    F = A.reshape(n, -1)
    F = F - F.mean(0)
    G = F @ F.T
    v, U = eigh(G, subset_by_index=[n - 2, n - 1])
    v, U = np.maximum(v[::-1], 0), U[:, ::-1]
    U = U * np.sign(U[np.abs(U).argmax(0), [0, 1]])
    return U * np.sqrt(v / A.shape[1]), v / max(np.trace(G), 1e-12)


def region_axis(A, like=None):
    """Position (A) of each model along the largest movement of these atoms, and the share of their variation that it holds.
    The sign, arbitrary, is chosen to agree with like, if given."""
    xy, share = mds(A)
    x = xy[:, 0]
    return (-x if like is not None and x @ (like - like.mean()) < 0 else x), share[0]


def axis_residues(A, xy, rid, n):
    """Contribution (%) of each of n residues to the two map axes xy of the models A, rid being the residue of each atom: its share
    of the squared atom movements that make up the axis. Each axis adds up to 100; nan for the residues without atoms in A."""
    F = A.reshape(len(A), -1)
    V = (F - F.mean(0)).T @ xy  # proportional to the movement of each coordinate along each axis
    V = (V ** 2).reshape(A.shape[1], 3, 2).sum(1)
    out = np.zeros((n, 2))
    np.add.at(out, rid, 100 * V / np.maximum(V.sum(0), 1e-12))
    out[np.setdiff1d(np.arange(n), rid)] = np.nan
    return out


def group_scores(D, S, group, full=None):
    """scores of the kept models S that belong to group, judged against that group alone"""
    g = np.where(group)[0]
    return scores(D[np.ix_(g, g)], np.searchsorted(g, S[group[S]]), full)


def main_group(R, gap):
    """Largest group of models linked by steps of at most gap in the RMSD matrix R (single linkage), and the sizes of
    all the groups, largest first."""
    c = connected_components(csr_matrix(R <= gap), directed=False)[1]
    size = np.bincount(c)
    return c == size.argmax(), np.sort(size)[::-1]


SCREEN = 12.8, 7.2  # inches, 16:9
STYLE = {"font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9,
         "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"}  # text stays text and editable in SVG and PDF
# Okabe-Ito palette, readable with any type of colour blindness; its yellow, too pale for lines on white,
# only fills the star of the best model
YELLOW = "#F0E442"
BLACK, ORANGE, SKY, GREEN, BLUE, VERMILLION, PURPLE = "#000000", "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7"
KEPT, ADDED, DIM, OUTSIDE = BLUE, VERMILLION, BLACK, GREEN
LOOPS = [BLACK, SKY, ORANGE, BLUE, PURPLE, GREEN]  # the eps_flex_loop values of a sweep; the line at --eps is vermillion
CORE_AREA, LOOP_AREA, OUT_AREA = dict(color=SKY, alpha=.25), dict(color=ORANGE, alpha=.25), dict(color=BLACK, alpha=.1)
ATOM_LABEL = {"ca": "CA", "backbone": "N,CA,C", "bb_extended": "N,CA,C,O,CB", "heavy": "all heavy atoms"}


def page_title(fig, title, below="", size=10):
    """The --title, if any, on top of the page, then the text that the page has anyway"""
    big, lines = 14, textwrap.wrap(title or "", int(fig.get_figwidth() * 8.5))
    room = "\n" * int(np.ceil(1.25 * big / size * len(lines))) if below else ""  # empty lines that leave the place of the title
    plain = lambda t: t.replace("$", r"\$")
    if below:
        fig.suptitle(room + plain(below), x=.01, ha="left", fontsize=size)
        if lines:
            fig.text(.01, 1 - .05 / fig.get_figheight(), plain("\n".join(lines)), ha="left", va="top", fontsize=big, fontweight="bold")
    elif lines:
        fig.suptitle(plain("\n".join(lines)), x=.01, ha="left", fontsize=big, fontweight="bold")


def plot_rmsf(paths, ens, all_, kept, n_kept, core, flex, excl, kind, plddt=None, title=None):
    """all_, kept: the RMSF of each residue; plddt: its mean pLDDT over all the models and over the kept ones, or None"""
    import matplotlib
    from matplotlib.figure import Figure
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=SCREEN, layout="constrained")
        page_title(fig, title)
        ax = fig.subplots(3 if plddt else 2, 1, sharex=True)
        x = np.arange(len(ens.res))
        starts = [i for i in x if i and ens.res[i][0] != ens.res[i - 1][0]]
        cut = lambda v: np.insert(np.asarray(v, float), starts, np.nan)
        for a, (every, some) in zip(ax, [(all_, kept)] * 2 + [plddt]):
            for idx, colour, label in ((core, CORE_AREA, "core (fitted)"), ([i for r in flex for i in r], LOOP_AREA, "flexible loop"),
                                       (excl, OUT_AREA, "excluded")):
                for k, r in enumerate(runs(idx)):
                    a.axvspan(r[0] - .5, r[-1] + .5, **colour, lw=0, zorder=0, label=label if k == 0 else None)
            a.plot(cut(x), cut(every), color=DIM, lw=1.3, label=f"all {len(ens.X)} models")
            a.plot(cut(x), cut(some), color=KEPT, lw=1.5, ls=(0, (4, 1.5)), label=f"{n_kept} kept models")
            a.set_ylabel("RMSF (Å)")
            a.set_xlim(-1.5, len(x) + .5)
        ax[0].set_ylim(0, max(all_.max(), kept.max()) * 1.05 or 1)
        shown = np.array([i not in excl for i in x])
        top = .5 * max(all_[shown].max(), kept[shown].max()) or 1
        ax[1].set_ylim(0, top)
        ax[0].set_title(f"RMSF after fitting on the core ({ATOM_LABEL[kind]})")
        ax[1].set_title(f"Same curves, zoomed to 50% of the maximum outside the excluded residues (0–{top:.2g} Å)")
        if plddt:
            ax[2].set_title(f"Mean pLDDT ({ATOM_LABEL[kind]})")
            ax[2].set_ylabel("pLDDT")
            for level in (90, 70, 50):  # AlphaFold's limits between very high, confident, low and very low
                ax[2].axhline(level, color=BLACK, alpha=.3, lw=.8, zorder=1)
            ax[2].set_ylim(max(0, min(40, 10 * np.floor((min(map(np.min, plddt)) - 1) / 10))), 100)
            ax[2].set_yticks([q for q in (10, 30, 50, 70, 90) if q >= ax[2].get_ylim()[0]])
        num = [int(re.sub(r"[A-Za-z]", "", r[1])) for r in ens.res]
        step = next(s for s in (5, 10, 20, 50, 100, 200, 500, 1000) if len(x) / s <= 14 or s == 1000)
        t = [i for i in x if num[i] % step == 0]
        ax[-1].set_xticks(t)
        ax[-1].set_xticklabels([ens.label(i) for i in t])
        ax[-1].set_xlabel("Residue")
        fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncols=5) if matplotlib.__version_info__ >= (3, 7) \
            else ax[0].legend()
        for path in paths:
            fig.savefig(path, dpi=300)


def plot_rmsf_steps(path, ens, steps, kind, cutoff, title=None):
    """One page per step of rmsf_steps, the RMSF of every residue, the current core highlighted, on two scales that are
    the same on all pages: up to the highest RMSF of all steps, and up to 10 x cutoff."""
    import matplotlib
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure
    x = np.arange(len(ens.res))
    starts = [i for i in x if i and ens.res[i][0] != ens.res[i - 1][0]]
    cut = lambda v: np.insert(np.asarray(v, float), starts, np.nan)
    num = [int(re.sub(r"[A-Za-z]", "", r[1])) for r in ens.res]
    step = next(s for s in (5, 10, 20, 50, 100, 200, 500, 1000) if len(x) / s <= 14 or s == 1000)
    ticks = [i for i in x if num[i] % step == 0]
    tops = 1.05 * max(f.max() for _, f in steps) or 1, 10 * cutoff if cutoff > 0 else 1
    heads = []
    for k, (core, f) in enumerate(steps):
        worst = core[f[core].argmax()]
        after = "below the cutoff: final core" if f[worst] < cutoff else "dropped next" if k + 1 < len(steps) else "cutoff not reached"
        heads.append([f"Step {k + 1} of {len(steps)}: {len(core)} core residues, RMSF {f[core].mean():.3f} ± {f[core].std():.3f} Å (mean ± SD); "
                      f"highest {f[worst]:.3f} Å at residue {ens.label(worst)}, {after}", *textwrap.wrap(f"Core: {ens.ranges(core)}", 170)])
    tall = max(map(len, heads))  # the same room on every page, so that the plot does not move from one to the next
    with matplotlib.rc_context(STYLE), PdfPages(path) as pdf:
        for (core, f), head in zip(steps, heads):
            fig = Figure(figsize=SCREEN, layout="constrained")
            page_title(fig, title, "\n".join(head + [" "] * (tall - len(head))))
            ax = fig.subplots(2, 1, sharex=True)
            inside = np.isin(x, core)
            worst = core[f[core].argmax()]
            for q, top in zip(ax, tops):
                for k, r in enumerate(runs(core)):
                    q.axvspan(r[0] - .5, r[-1] + .5, **CORE_AREA, lw=0, zorder=0, label="current core (fitted)" if k == 0 else None)
                q.plot(cut(x), cut(f), color=BLACK, alpha=.45, lw=1.2, label="RMSF, all residues")
                q.plot(cut(x), cut(np.where(inside, f, np.nan)), color=KEPT, lw=2, marker="o", ms=3, label="RMSF, current core")
                q.plot(worst, f[worst], "o", mfc="none", mec=VERMILLION, mew=1.8, ms=10, ls="none", label="highest in the core")
                q.axhline(cutoff, color=VERMILLION, lw=1.2, ls=(0, (4, 2)), label=f"--core-cutoff {cutoff:g} Å")
                q.set_ylim(0, top)
                q.set_ylabel("RMSF (Å)")
            ax[0].set_title(f"RMSF after fitting on the current core of the first model ({ATOM_LABEL[kind]})")
            ax[1].set_title(f"Same curves, 0 to 10 × --core-cutoff ({tops[1]:g} Å)")
            ax[1].set_xlim(-1.5, len(x) + .5)
            ax[1].set_xticks(ticks)
            ax[1].set_xticklabels([ens.label(i) for i in ticks])
            ax[1].set_xlabel("Residue")
            fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncols=5) if matplotlib.__version_info__ >= (3, 7) \
                else ax[0].legend()
            pdf.savefig(fig)


def plot_map(paths, panels, tag, main, best=None, metric=None, page=None, regions=None):
    """panels: list of (title, mask, xy, share); main: which models belong to the main group. The colour tells the group, the
    marker what became of the model. best: the best ranked model by that metric, given a star.
    regions: for the map of --map-regions, the names of the two regions and the text above the plots."""
    import matplotlib
    from matplotlib.figure import Figure
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=SCREEN, layout="constrained")
        page_title(fig, page, regions[2] if regions else "")
        for a, (title, mask, xy, share) in zip(np.atleast_1d(fig.subplots(1, len(panels))), panels):
            t, m = np.where(np.char.find(tag.astype(str), "+") >= 0, "several", tag)[mask], main[mask]
            for name, inside, label, style in (
                    ("discarded", True, "discarded", dict(s=14, c=BLACK, alpha=.22, lw=0)),
                    ("discarded", False, "discarded, outside", dict(s=14, c=OUTSIDE, alpha=.45, lw=0)),
                    ("shape_set", True, "kept", dict(s=22, c=KEPT, edgecolors="white", linewidths=.5)),
                    ("shape_set", False, "kept, outside", dict(s=22, c=OUTSIDE, edgecolors="white", linewidths=.5)),
                    *((name, inside, label + (", outside" if not inside else ""),
                       dict(s=size, c=colour if inside else OUTSIDE, marker=marker, edgecolors="white", linewidths=.5))
                      for name, label, colour, marker, size in (
                          ("added_phipsi", "added back for φ/ψ", ADDED, "D", 14), ("added_contacts", "added back for contacts", ORANGE, "^", 26),
                          ("added_hbonds", "added back for H-bonds", PURPLE, "s", 16), ("added_salt_bridges", "added back for salt bridges", SKY, "v", 26),
                          ("added_hydrophobic", "added back for hydrophobic", BLACK, "X", 22), ("several", "added back for several of these", BLACK, "P", 26))
                      for inside in (True, False))):
                q = (t == name) & (m == inside) & (np.where(mask)[0] != (-1 if best is None else best))  # the best has its star only
                if q.any():
                    a.scatter(*xy[q].T, label=label, **style)
            if best is not None and mask[best]:
                a.scatter(*xy[mask[:best].sum()], s=42, c=YELLOW, marker="*", edgecolors=BLACK, linewidths=.6, zorder=5, label=f"best {metric}, always kept")
            a.set_title(f"{title}: {(t != 'discarded').sum()} of {len(t)} kept")
            for put, c in ((a.set_xlabel, 0), (a.set_ylabel, 1)):
                put(f"Main movement of {regions[c]} (Å), {share[c]:.0%} of its variation" if regions
                    else f"MDS axis {c + 1} (Å), {share[c]:.0%}" + " of variation" * (c == 0))
            a.margins(.06)
            if not regions:  # two regions can move on very different scales
                a.set_aspect("equal", adjustable="datalim")
        first = fig.axes[0]  # all the models: the panel that has every kind
        fig.legend(*first.get_legend_handles_labels(), loc="outside lower center", ncols=5,
                   title="outside = not in the main group" if not main.all() else None) if matplotlib.__version_info__ >= (3, 7) else first.legend()
        for path in paths:
            fig.savefig(path, dpi=300)


def plot_axes(paths, ens, panels, core, flex, excl, kind, page=None):
    """panels: (title, share of variation of the two axes, contribution of each residue to them)"""
    import matplotlib
    from matplotlib.figure import Figure
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=SCREEN, layout="constrained")
        page_title(fig, page, f"Contribution of each residue to the axes of the map ({ATOM_LABEL[kind]}); each axis adds up to 100%")
        ax = fig.subplots(len(panels), 1, sharex=True, squeeze=False)[:, 0]
        x = np.arange(len(ens.res))
        starts = [i for i in x if i and ens.res[i][0] != ens.res[i - 1][0]]
        cut = lambda v: np.insert(np.asarray(v, float), starts, np.nan)
        for a, (title, share, v) in zip(ax, panels):
            for idx, colour, label in ((core, CORE_AREA, "core (fitted)"), ([i for q in flex for i in q], LOOP_AREA, "flexible loop"),
                                       (excl, OUT_AREA, "excluded")):
                for t, q in enumerate(runs(idx)):
                    a.axvspan(q[0] - .5, q[-1] + .5, **colour, lw=0, zorder=0, label=label if t == 0 else None)
            for c, style in enumerate((dict(color=BLUE, lw=1.6), dict(color=VERMILLION, lw=1.5, ls=(0, (4, 1.5))))):
                a.plot(cut(x), cut(v[:, c]), label=f"MDS axis {c + 1}", **style)
            a.set_title(f"{title}: axis 1 = {share[0]:.0%} of the variation, axis 2 = {share[1]:.0%}")
            a.set_ylabel("Contribution (%)")
            a.set_ylim(0, np.nanmax(v) * 1.06 or 1)
            a.set_xlim(-1.5, len(x) + .5)
        num = [int(re.sub(r"[A-Za-z]", "", q[1])) for q in ens.res]
        step = next(q for q in (5, 10, 20, 50, 100, 200, 500, 1000) if len(x) / q <= 14 or q == 1000)
        t = [i for i in x if num[i] % step == 0]
        ax[-1].set_xticks(t)
        ax[-1].set_xticklabels([ens.label(i) for i in t])
        ax[-1].set_xlabel("Residue")
        fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncols=5) if matplotlib.__version_info__ >= (3, 7) \
            else ax[0].legend()
        for path in paths:
            fig.savefig(path, dpi=300)


def plain_log(a, steps):
    """Ticks of a log axis at these multiples of 1, 10, 100..., written as plain numbers"""
    from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator
    a.yaxis.set_major_locator(LogLocator(subs=steps, numticks=99))
    a.yaxis.set_major_formatter(FuncFormatter(lambda q, _: f"{q:g}"))
    a.yaxis.set_minor_locator(NullLocator())


def plot_phipsi_vendi(paths, ens, residues, counted, panels, core, flex, excl, width, page=None):
    """panels: (title, models before, models kept, scores before, scores kept), the scores being (phi, psi) of each of the
    sorted residues; phi is drawn a quarter of a residue before the residue number, psi a quarter after.
    counted: which of them enter the means"""
    import matplotlib
    import matplotlib.lines
    from matplotlib.figure import Figure
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=SCREEN, layout="constrained")
        ax = fig.subplots(len(panels), 1, sharex=True, sharey=True, squeeze=False)[:, 0]
        x = np.arange(len(ens.res))
        starts = [i for i in x if i and ens.res[i][0] != ens.res[i - 1][0]]
        for a, (title, n, k, before, kept) in zip(ax, panels):
            for idx, colour, label in ((core, CORE_AREA, "core (fitted)"), ([i for q in flex for i in q], LOOP_AREA, "flexible loop"),
                                       (excl, OUT_AREA, "excluded")):
                for t, q in enumerate(runs(idx)):
                    a.axvspan(q[0] - .5, q[-1] + .5, **colour, lw=0, zorder=0, label=label if t == 0 else None)
            for v, name, style in ((before, "before reduction", dict(color=DIM, lw=1.3)), (kept, "kept", dict(color=KEPT, lw=1.5, ls=(0, (4, 1.5))))):
                y = np.full((len(x), 2), np.nan)
                y[residues] = v
                at = x[:, None] + [-.25, .25]
                a.plot(np.insert(at.ravel(), [2 * i for i in starts], np.nan), np.insert(y.ravel(), [2 * i for i in starts], np.nan), label=name, **style)
                for c, face in ((0, style["color"]), (1, "white")):
                    a.plot(at[:, c], y[:, c], ls="none", marker="o", ms=2.6, mew=.7, mec=style["color"], mfc=face)
            means = [f"{q} {np.nanmean(before[counted, c]):.2f} → {np.nanmean(kept[counted, c]):.2f}" for c, q in enumerate("φψ")]
            a.set_title(f"{title}: {k} of {n} kept; mean over the measured residues {', '.join(means)}")
            a.set_ylabel("Effective states")
        ax[0].set_xlim(residues[0] - 1.5, residues[-1] + 1.5)
        top = max(np.nanmax(q) for *_, b, k in panels for q in (b, k))
        ax[0].set_yscale("log")  # one very mobile residue would otherwise flatten all the others
        plain_log(ax[0], (1, 1.2, 1.5, 2, 3, 5, 7))
        ax[0].set_ylim(.98, max(1.3, top * 1.08))
        page_title(fig, page, f"Vendi score of each φ and ψ angle (width {width:g}°)")
        num = [int(re.sub(r"[A-Za-z]", "", q[1])) for q in ens.res]
        step = next(q for q in (5, 10, 20, 50, 100, 200, 500, 1000) if len(residues) / q <= 14 or q == 1000)
        t = [i for i in residues if num[i] % step == 0]
        ax[-1].set_xticks(t)
        ax[-1].set_xticklabels([ens.label(i) for i in t])
        ax[-1].set_xlabel("Residue")
        lines, names = ax[0].get_legend_handles_labels()
        dot = dict(ls="none", marker="o", ms=4, mec="black", mew=.8)
        lines += [matplotlib.lines.Line2D([], [], mfc=c, **dot) for c in ("black", "white")]
        names += ["φ", "ψ"]
        fig.legend(lines, names, loc="outside lower center", ncols=7) if matplotlib.__version_info__ >= (3, 7) else ax[0].legend(lines, names)
        for path in paths:
            fig.savefig(path, dpi=300)


def residue_name(ens, i):
    """Thr56, or Thr A:56 when there are several chains"""
    return f"{ens.res[i][2].title()}{' ' * (':' in ens.label(i))}{ens.label(i)}"


def label_peaks(ax, x, y, names, above):
    """Write the names of the highest peaks beside them, highest first, wherever there is room"""
    lo, hi = ax.get_xlim()
    tall = ax.get_ylim()[1] * .065
    taken = []
    for i in sorted(np.where(y > above)[0], key=lambda i: -y[i]):
        wide = (hi - lo) * .0085 * len(names[i])
        gap = (hi - lo) * .005
        for x0, y0, ha in ((x[i] + gap, y[i] - tall / 2, "left"), (x[i] - gap - wide, y[i] - tall / 2, "right"), (x[i] - wide / 2, y[i] + tall * .35, "center")):
            x1, y1 = x0 + wide, y0 + tall
            if x0 < lo or x1 > hi or any(x0 < b[2] and b[0] < x1 and y0 < b[3] and b[1] < y1 for b in taken) \
                    or any(x0 - gap / 2 < x[j] < x1 + gap / 2 and y[j] > y0 for j in range(len(x)) if j != i):
                continue
            ax.text({"left": x0, "right": x1, "center": x[i]}[ha], y0 + tall / 2, names[i], ha=ha, va="center", fontsize=9)
            taken.append((x0, y0, x1, y1))
            break


def plot_phipsi_coverage(paths, ens, far, kept, core, flex, excl, page=None):
    """far: from phipsi_coverage; kept: number of models kept"""
    import matplotlib
    from matplotlib.figure import Figure
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=SCREEN, layout="constrained")
        ax = fig.subplots(2, 1, sharex=True)
        here = np.where(~np.isnan(far).any(1))[0]
        top, n = far[here].max(1), far.shape[1]
        for a in ax:
            for idx, colour, label in ((core, CORE_AREA, "core (fitted)"), ([i for q in flex for i in q], LOOP_AREA, "flexible loop"),
                                       (excl, OUT_AREA, "excluded")):
                for t, q in enumerate(runs(idx)):
                    a.axvspan(q[0] - .5, q[-1] + .5, **colour, lw=0, zorder=0, label=label if t == 0 else None)
            a.grid(axis="y", color="0.85", lw=.6)
            a.set_axisbelow(True)
        ax[0].set_xlim(here[0] - 1.5, here[-1] + 1.5)
        ax[0].vlines(here, 0, top, color=BLUE, lw=1.5)
        ax[0].plot(here, top, ls="none", marker="o", ms=3.5, color=BLUE)
        ax[0].set_ylim(0, max(10, top.max() * 1.12))
        label_peaks(ax[0], here, top, [residue_name(ens, i) for i in here], max(COVERAGE[1], 2 * np.median(top)))
        ax[0].set_ylabel("Maximum distance (°)")
        ax[0].set_title("Worst represented model: largest φ/ψ distance from a model to its nearest kept one")
        least = 100.
        for limit, colour, mark in zip(COVERAGE[::-1], (BLACK, ORANGE, BLUE), "^so"):
            share = np.full(len(ens.res), np.nan)
            share[here] = 100 * (far[here] <= limit).mean(1)
            least = min(least, np.nanmin(share))
            breaks = [i for i in range(1, len(ens.res)) if ens.res[i][0] != ens.res[i - 1][0]]
            ax[1].plot(np.insert(np.arange(len(share), dtype=float), breaks, np.nan), np.insert(share, breaks, np.nan), color=colour, lw=1)
            low = np.where(share < 100)[0]
            ax[1].plot(low, share[low], ls="none", marker=mark, ms=5, color=colour)
            ax[1].plot([], [], color=colour, lw=1, marker=mark, ms=5, label=f"within {limit}°")
        span = max(1., 100 - least)
        ax[1].set_ylim(max(-2., 100 - 1.1 * span), 100 + .04 * span)
        ax[1].set_ylabel("Models represented (%)")
        ax[1].set_title("Coverage: models that have a kept one within " + ", ".join(f"{q}°" for q in COVERAGE[:-1]) + f" or {COVERAGE[-1]}° (markers where below 100%" + ("; the axis does not start at 0)" if least > 10 else ")"))
        page_title(fig, page, f"φ/ψ coverage: {kept} of {n} models kept")
        num = [int(re.sub(r"[A-Za-z]", "", q[1])) for q in ens.res]
        step = next(q for q in (5, 10, 20, 50, 100, 200, 500, 1000) if len(here) / q <= 20 or q == 1000)
        t = [i for i in here if num[i] % step == 0]
        ax[1].set_xticks(t)
        ax[1].set_xticklabels([ens.label(i) for i in t])
        ax[1].set_xlabel("Residue")
        lines, names = ax[1].get_legend_handles_labels()
        fig.legend(lines, names, loc="outside lower center", ncols=6) if matplotlib.__version_info__ >= (3, 7) else ax[1].legend(lines, names)
        for path in paths:
            fig.savefig(path, dpi=300)


def plot_phipsi_pairs(paths, ens, residues, top, kept, page=None):
    """top: from phipsi_pairs, for these residues"""
    import matplotlib
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.figure import Figure
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=SCREEN, layout="constrained")
        ax, bars = fig.subplots(1, 2, width_ratios=(1.45, 1)) if matplotlib.__version_info__ >= (3, 6) else fig.subplots(1, 2, gridspec_kw=dict(width_ratios=(1.45, 1)))
        each = top.diagonal()
        alone = np.maximum(each[:, None], each[None])
        up = np.triu(np.ones(top.shape, bool), 1)
        image = ax.imshow(np.where(up, top, alone).T, origin="lower", aspect="auto", interpolation="nearest", vmin=0, vmax=max(60, top.max()),
                          cmap=LinearSegmentedColormap.from_list("blue", ["#FFFFFF", SKY, BLUE, BLACK]))
        ax.plot([-.5, len(top) - .5], [-.5, len(top) - .5], color=BLACK, lw=.6)
        for t in range(1, len(residues)):
            if residues[t] != residues[t - 1] + 1 or ens.res[residues[t]][0] != ens.res[residues[t - 1]][0]:
                ax.axhline(t - .5, color=BLACK, lw=.5, ls=":")
                ax.axvline(t - .5, color=BLACK, lw=.5, ls=":")
        num = [int(re.sub(r"[A-Za-z]", "", ens.res[i][1])) for i in residues]
        step = next(q for q in (5, 10, 20, 50, 100, 200, 500, 1000) if len(residues) / q <= 12 or q == 1000)
        t = [k for k, q in enumerate(num) if q % step == 0]
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_ticks(t)
            axis.set_ticklabels([ens.label(residues[k]) for k in t])
        ax.set_xlabel("Residue")
        ax.set_ylabel("Residue")
        ax.set_title("Above the diagonal: both residues together\nBelow: the worse of the two alone")
        fig.colorbar(image, ax=ax, label="Largest distance to the nearest kept model (°)", shrink=.8, pad=.02)
        lost = np.where(up, top - alone, 0)
        lost[top <= COVERAGE[1]] = 0
        best = [np.unravel_index(k, top.shape) for k in np.argsort(-lost, axis=None, kind="stable")[:20] if lost.flat[k] > .05]
        best.sort(key=lambda q: -top[q])
        name = lambda k: residue_name(ens, residues[k])
        if best:
            y = np.arange(len(best))
            bars.barh(y, [top[q] for q in best], color=BLUE, height=.7, label="both together")
            bars.plot([alone[q] for q in best], y, ls="none", marker="o", ms=5, color=ORANGE, mec="white", mew=.6, label="the worse of the two alone")
            bars.set_yticks(y)
            bars.set_yticklabels([f"{name(i)} – {name(j)}" for i, j in best])
            bars.set_ylim(max(len(best), 8) - .4, -.6)
            bars.set_xlim(0, max(20, max(top[q] for q in best) * 1.05))
            bars.set_xlabel("Largest distance to the nearest kept model (°)")
            bars.grid(axis="x", color="0.85", lw=.6)
            bars.set_axisbelow(True)
            lines, names = bars.get_legend_handles_labels()
            fig.legend(lines, names, loc="outside lower right", ncols=2) if matplotlib.__version_info__ >= (3, 7) else bars.legend(lines, names)
            bars.set_title("Combinations less well kept than each residue alone")
        else:
            bars.axis("off")
            bars.text(.5, .5, f"No combination beyond {COVERAGE[1]}° is less well kept\nthan its two residues alone", ha="center", va="center", transform=bars.transAxes)
        page_title(fig, page, f"φ/ψ combinations of two measured residues, represented by the same kept model: {kept} of {len(ens.X)} models kept")
        for path in paths:
            fig.savefig(path, dpi=300)


def sweep_panels(fixed, width):
    """The panels of the left and right halves of the sweep plot: title, column of the kept models, how the axis is drawn, column of the full ensemble"""
    return [("Models kept", 0, "count", None),
            ("Diversity retained, on the scale of each eps", 1, "percent", None),
            (f"Diversity retained, on a fixed scale ({fixed})", 2, "percent", None),
            ("Evenness, on the scale of each eps", 3, "fraction", None),
            (f"Evenness, on a fixed scale ({fixed})", 4, "fraction", None)], \
           [("Vendi score on RMSD, on the scale of each eps", 5, "log", 6),
            (f"Vendi score on RMSD, on a fixed scale ({fixed})", 7, "count", 8),
            (f"Vendi score on RMSD per model, on a fixed scale ({fixed})", 13, "fraction", 14),
            (f"Vendi score on φ/ψ together, mean over the measured residues (width {width:g}°)", 9, "states", 10),
            ("Vendi score on contacts and hydrogen bonds", 11, "states", 12)]


def plot_sweep(paths, eps, flex, tables, mark, halves, heading, page=None):
    """tables: (name, models in it, values); values[row, column, score] over eps (rows) and eps_flex_loop (columns), the scores
    being those of sweep_panels, which also gives the panels (halves: left, right). Without flexible loops the tables share the panels; with
    them, each has its own column in each half. mark: the --eps value; heading: lines above the plot."""
    import matplotlib
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter
    import matplotlib.lines
    with matplotlib.rc_context(STYLE):
        wide = len(tables) if flex else 1
        width = 13 if wide == 1 else 19
        text = [t for h in heading for t in textwrap.wrap(h, int(width * 14), subsequent_indent="      ")]
        fig = Figure(figsize=(width, .8 + .3 * bool(page) + 2 * max(map(len, halves)) + .17 * len(text)), layout="constrained")
        page_title(fig, page, "\n".join(text), 9)
        ax = fig.subplots(max(map(len, halves)), 2 * wide, sharex=True, squeeze=False)
        for q in ax:
            for c in range(2 * wide):
                if c % wide:  # the columns of one half share their vertical axes
                    q[c].sharey(q[c - c % wide])
                    q[c].tick_params(labelleft=False)
        before = dict(lw=1.3, ls=(0, (1, 1.3)), zorder=1.8)  # the full ensemble
        for half, panels in enumerate(halves):
            part = ax[:, half * wide:(half + 1) * wide]
            for t, (name, n, v) in enumerate(tables):
                col = part[:, t if flex else 0]
                for (_, k, kind, full), a in zip(panels, col):
                    if flex:
                        for c, colour in enumerate(LOOPS[:len(flex)]):
                            a.plot(eps, v[:, c, k], color=colour, marker="osD^vP"[c % 6], ms=4.5, lw=1.5, label=f"{flex[c]:g} Å")
                            if full and (kind == "log" or c == 0):  # only that on the scale of each eps varies
                                a.plot(eps, v[:, c, full], color=colour if kind == "log" else DIM, **before)
                    else:
                        a.plot(eps, v[:, 0, k], color=(DIM, KEPT)[t] if len(tables) > 1 else KEPT, marker="os"[t], ms=4.5, lw=1.5,
                               ls=("--", "-")[t] if len(tables) > 1 else "-", label=f"{name} ({n})")
                        if full:
                            a.plot(eps, v[:, 0, full], color=(DIM, KEPT)[t] if len(tables) > 1 else KEPT, **before)
            for r, (title, k, kind, full) in enumerate(panels):
                y = np.concatenate([v[..., [k] + [full] * bool(full)].ravel() for _, _, v in tables])
                a = part[r, 0]
                if kind == "count":
                    a.set_ylim(0, y.max() * 1.08)
                elif kind == "log":
                    a.set_yscale("log")
                    plain_log(a, (1, 2, 5) if y.max() > 5 * y.min() else (1, 1.5, 2, 3, 4, 5, 6, 8))
                elif kind == "states":  # never below 1
                    a.set_ylim(max(1, y.min() - max(.02, .1 * np.ptp(y))) if y.min() > 1 else .98, y.max() + max(.02, .1 * np.ptp(y)))
                else:
                    a.set_ylim(max(0, min(.8, y.min() - .05)), 1.02)  # differences of 1-2% are noise
                    if kind == "percent":
                        a.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
                if not (flex and r == 0):
                    a.set_title(title)
            if flex:
                for t, (name, n, _) in enumerate(tables):
                    part[0, t].set_title(f"{name} ({n})" + (f"\n{panels[0][0]}" if len(panels[0][0]) < 50 or t == 0 else ""))
        for a in ax.flat:
            a.grid(color="#E6E6E6", lw=.7)
            a.set_axisbelow(True)
            a.margins(x=.04)
            if eps[0] <= mark <= eps[-1]:
                a.axvline(mark, color=ADDED, lw=1.2, ls=":", zorder=1.5, label=f"--eps {mark:g} Å")
        for a in ax[-1]:
            a.set_xlabel("eps (Å)")
        keys = dict(title="eps-flex-loop" if flex else None, ncol=7 if flex else 4)
        lines, names = ax[0, -1].get_legend_handles_labels()
        if any(full for panels in halves for *_, full in panels):
            lines, names = lines + [matplotlib.lines.Line2D([], [], color=DIM, **before)], names + ["before reduction"]
            if flex:
                keys["ncol"] = 8
        if matplotlib.__version_info__ >= (3, 7):
            fig.legend(lines, names, loc="outside lower center", **keys)
        else:
            ax[0, -1].legend(lines, names, **{**keys, "ncol": 1})
        for path in paths:
            fig.savefig(path, dpi=300)


# ---------------------------------------------------------------- sweep range
def sweep_values(spec, fail, limit=120, places=3):
    """No values: SWEEP_EPS. Else start, end, step [, step multiplier]: step grows (or shrinks) geometrically.
    The series is built at full precision; each value is then rounded to `places` decimals, which is what is
    used and printed, so the rounding never accumulates. Values that round to the same threshold are dropped."""
    if not spec:
        return list(SWEEP_EPS)
    try:
        v = [float(x) for x in spec]
    except ValueError:
        fail(f"--sweep takes numbers: START END STEP [STEP_MULTIPLIER], not {' '.join(spec)!r}")
    if len(v) not in (3, 4):
        fail("--sweep takes no values, or START END STEP [STEP_MULTIPLIER]")
    (start, end, step), mult = v[:3], (v[3] if len(v) > 3 else 1.0)
    if start <= 0 or end < start or step <= 0 or mult <= 0:
        fail("--sweep needs START > 0, END >= START, STEP > 0 and STEP_MULTIPLIER > 0")
    exact = []
    while start <= end + 1e-9:
        exact.append(start)
        start += step
        step *= mult
        if len(exact) > limit:
            fail(f"--sweep would print more than {limit} rows; raise STEP or STEP_MULTIPLIER")
    out = []
    for v in exact:
        v = round(v, places)
        if v <= 0:
            fail(f"--sweep: a threshold rounds to {v:.{places}f}; START must be at least {0.5 * 10 ** -places:g}")
        if not out or v != out[-1]:
            out.append(v)
    return out


# ---------------------------------------------------------------- output folder
def check_out(out, overwrite, files, sweep=False, suggest=False):
    """Stops before any work if the output folder cannot be used. A sweep, a run and the plots of --suggest rmsf can
    share a folder: each only ever replaces its own files, and only with --overwrite."""
    if not os.path.lexists(out):
        return
    if not os.path.isdir(out):
        sys.exit(f"{out} is not a folder.")
    here = {f for f in ("report.json", "sweep.json", *SUGGEST_OUTPUTS) if os.path.isfile(os.path.join(out, f))}
    if os.listdir(out) and not here:
        sys.exit(f"{out} was not written by this program (no report.json, sweep.json or {SUGGEST_LOG}), so it will not be used; choose another output folder.")
    marks, what = (SUGGEST_OUTPUTS, "--suggest rmsf") if suggest else (["sweep.json"], "a sweep") if sweep else (["report.json"], "a run")
    if here & set(marks) and not overwrite:
        sys.exit(f"{out} already holds the results of {what}; choose another output folder, or add --overwrite.")
    root = os.path.realpath(out)
    if not sweep and not suggest and any(os.path.commonpath([root, os.path.realpath(f)]) == root for f in files):
        sys.exit(f"{out} contains the input models, so it will not be overwritten.")


def clear_out(out, sweep=False):
    """Remove the results of an earlier run, or sweep; any other file in the folder is left alone."""
    if not sweep and os.path.isdir(os.path.join(out, "models")):
        shutil.rmtree(os.path.join(out, "models"))
    for f in SWEEP_OUTPUTS if sweep else OUTPUTS:
        if os.path.exists(os.path.join(out, f)):
            os.remove(os.path.join(out, f))


JSONS = ("_confidences.json", "_summary_confidences.json")  # what AlphaFold 3 writes for filename.cif: filename + these
METRICS = [("ranking_score", "ranking_score"), ("pTM", "ptm"), ("ipTM", "iptm"), ("fraction_disorder", "fraction_disordered")]  # column, name in the .json file
COLUMNS = [c for c, _ in METRICS] + ["pLDDT"]


def json_paths(f):
    """The two .json files of a model, beside it or, when it is itself a link, beside the original; None for a missing one"""
    near = [os.path.splitext(f)[0], os.path.splitext(os.path.realpath(f))[0]]
    return [next((q + j for q in near if os.path.isfile(q + j)), None) for j in JSONS]


def link_models(files, keep, folder):
    """Relative links in folder to the kept files and to their two .json files, or copies where the file system has no links.
    Returns, for each kept file, the paths of its .json files, None for a missing one."""
    base, start, found = collections.Counter(os.path.basename(f) for f in files), os.path.realpath(folder), []

    def link(source, name):
        source = os.path.join(os.path.realpath(os.path.dirname(source) or "."), os.path.basename(source))
        try:
            os.symlink(os.path.relpath(source, start), os.path.join(folder, name))
        except (OSError, NotImplementedError, ValueError):
            shutil.copy(source, os.path.join(folder, name))

    for i in keep:
        f = files[i]
        root, ext = os.path.splitext(os.path.basename(f))
        if base[root + ext] > 1:  # the same file name in several folders: the folder is put in front
            root = os.path.basename(os.path.dirname(os.path.abspath(f))) + "_" + root
        while os.path.lexists(os.path.join(folder, root + ext)):
            root = "x" + root
        link(f, root + ext)
        found.append(json_paths(f))
        for j, path in zip(JSONS, found[-1]):
            if path:
                link(path, root + j)
    return found


def read_metrics(path):
    """The METRICS of one summary file; nan for a value, or a file, that is missing or null"""
    try:
        with open(path) as fh:
            d = json.load(fh)
        return [float("nan") if d.get(k) is None else float(d[k]) for _, k in METRICS]
    except (OSError, ValueError, TypeError, AttributeError):
        return [float("nan")] * len(METRICS)


def write_metrics(path, names, values, near, keep):
    """One line per kept model: how many models it represents, itself included, and for each metric its own value, then the
    median, scaled MAD and maximum over those models; NA for these three when fewer than two of them have a value."""
    text = lambda v: "NA" if np.isnan(v) else f"{v:.4g}"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["representative", "n_represented"] + [f"{c}_{x}" for c in COLUMNS for x in ("rep", "median", "MAD", "max")])
        for i in keep:
            mine, row = np.where(near == i)[0], []
            for k in range(len(COLUMNS)):
                v = values[mine, k]
                v = v[~np.isnan(v)]
                m = np.median(v) if len(v) > 1 else np.nan
                row += [values[i, k]] + ([m, 1.4826 * np.median(np.abs(v - m)), v.max()] if len(v) > 1 else [np.nan] * 3)
            w.writerow([names[i], len(mine), *map(text, row)])


# ---------------------------------------------------------------- regions
def choose_regions(ens, core_text, measure_text, flex_text, cutoff, suggested=None):
    """Returns core, measured (flexible loops included), list of flexible loops.
    suggested: the core and the floppy chain ends, when not those of suggest_regions."""
    core, tails = suggested or (suggest_regions(ens, cutoff) if not (core_text and measure_text) else (set(), set()))
    if core_text:
        core = ens.parse(core_text)
    flex = [] if flex_text.lower() == "none" else ens.segments(flex_text)
    inflex = [i for r in flex for i in r]
    if len(inflex) != len(set(inflex)):
        sys.exit("--flex-loops segments overlap.")
    inflex = set(inflex)
    if core_text and core & inflex:
        sys.exit(f"{ens.ranges(core & inflex)} is in both --core and --flex-loops.")
    core -= inflex
    measured = ens.parse(measure_text) if measure_text else (set(range(len(ens.res))) - tails) | core
    if not core_text:
        core &= measured  # a suggested core never uses residues the user left out
    if inflex - measured:
        sys.exit(f"--flex-loops must lie within the measured residues; {ens.ranges(inflex - measured)} is outside "
                 f"{'--measure-rmsd' if measure_text else 'the suggested range, so give --measure-rmsd'}.")
    if len(core) < 3:
        sys.exit("Fewer than 3 core residues; raise --core-cutoff or give --core.")
    if not measured - inflex:
        sys.exit("No measured residues are left outside --flex-loops.")
    return core, measured, flex


# ---------------------------------------------------------------- log
class Log:
    """Copies all that is printed to a file as well; what comes before the file is opened is kept until then."""
    def __init__(self, argv):
        self.kept, self.fh = [], None
        self.write(f"# {time.strftime('%Y-%m-%d %H:%M:%S %z')}, in {os.getcwd()}\n$ {shlex.join([sys.argv[0], *argv])}\n\n")

    def write(self, text):
        if self.fh:
            self.fh.write(text); self.fh.flush()  # flushed at once: worker processes must not inherit unwritten text
        else:
            self.kept.append(text)

    def open(self, path, add=False):
        """add: after what the file already holds, and not instead of it"""
        self.fh = open(path, "a" if add else "w", encoding="utf-8")
        if add and self.fh.tell():
            self.write("\n")
        self.write("".join(self.kept))

    def __enter__(self):
        self.streams = sys.stdout, sys.stderr
        sys.stdout, sys.stderr = (Tee(q, self) for q in self.streams)
        return self

    def __exit__(self, kind, value, trace):
        sys.stdout, sys.stderr = self.streams
        if self.fh:
            if kind and issubclass(kind, SystemExit):
                self.write(f"{value}\n" if isinstance(value.code, str) else "")  # as on screen, where Python prints it last
            elif kind:
                self.write("".join(traceback.format_exception(kind, value, trace)))
            self.fh.close()


class Tee:
    def __init__(self, stream, log):
        self.stream, self.log = stream, log

    def write(self, text):
        self.log.write(text)
        return self.stream.write(text)

    def __getattr__(self, name):
        return getattr(self.stream, name)


# ---------------------------------------------------------------- main
def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    with Log(argv) as log:
        run(argv, log)


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", nargs="+", help="folder, glob or files (.cif/.pdb), or one multi-model .pdb")
    p.add_argument("-o", "--out", default="dedup_out", help="output folder (default dedup_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder; with --sweep, those of an earlier sweep only; "
                   "with --suggest rmsf, the earlier suggest_rmsf.pdf and suggest_rmsf.log only")
    number = p.add_mutually_exclusive_group()
    number.add_argument("--start", metavar="N", help="number given to residue 1 of the files, for input ranges and all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does")
    number.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    p.add_argument("--core", help="residues used for superposition, PyMOL style, e.g. A:36-54+62-85 (default: suggested)")
    p.add_argument("--measure-rmsd", metavar="RANGES", help="residues used for the RMSD, normally including the core, e.g. A:32-144 or "
                   "A:32-85+104-144 (default: all except the floppy chain ends)")
    p.add_argument("--eps", type=float, default=0.3, help="threshold for the measured residues, A RMSD (default 0.3); with --sweep, "
                   "the value marked on the plot, and the fixed scale on which the scores are also given")
    p.add_argument("--flex-loops", metavar="RANGES", default="none", help="very flexible measured regions given their own threshold, "
                   "each segment separate, e.g. A:86-103 (default: none)")
    p.add_argument("--eps-flex-loop", type=float, help="threshold for each --flex-loops segment, A RMSD in the core frame (default 1.0)")
    p.add_argument("--atoms", choices=ATOMSETS, default="backbone", help="ca | backbone (N,CA,C; default) | bb_extended (N,CA,C,O,CB) | heavy")
    p.add_argument("--core-cutoff", type=float, default=0.5, help="A, spread of CA-CA distances allowed in the suggested core, or, with "
                   "--suggest rmsf, the RMSF below which all core residues must be (default 0.5)")
    p.add_argument("--method", choices=["cover", "farthest", "minimax"], default="cover",
                   help="cover: the fewest models that cover the ensemble, by local search and integer programming, then spread out (default); "
                        "farthest: farthest-point picking, stopped at the threshold, nested but larger; "
                        "minimax: a minimax-linkage tree cut at the threshold. See the description above for all three")
    p.add_argument("--window", type=int, default=0, help="also compare sliding windows of this many measured residues, each refitted (0 = off)")
    p.add_argument("--eps-window", type=float, default=1.0)
    p.add_argument("--phipsi", type=float, metavar="DEG", help="add back lost phi/psi states: each model then has a kept one within this many degrees "
                   "for phi and for psi, at each measured residue. 90 keeps the distinct states, 10 nearly every detail")
    p.add_argument("--phipsi-joint", type=float, metavar="DEG", help="add back lost combinations of phi/psi states: each model then has one kept model within this many degrees "
                   "for phi and for psi at all the measured residues at once; 30 is a sensible start, as small differences add up over the chain. It can be used with --phipsi")
    p.add_argument("--contacts", action="store_true", help="add back lost side-chain contacts and hydrogen bonds, "
                   "backbone-to-backbone hydrogen bonds included")
    p.add_argument("--keep-interactions", metavar="FOLDER", help="add back models so that no measured hydrogen bond, salt bridge or hydrophobic interaction is lost. "
                   "FOLDER holds the output folders of af3_ensemble_hbonds.py, af3_ensemble_contacts.py and af3_ensemble_asa.py for these models; those that are "
                   "missing are not used. They can also be named one by one, with commas and no space. --sweep does not use them. See the description above")
    p.add_argument("--interaction-min-count", type=int, default=1, metavar="N", help="with --keep-interactions: ignore what is seen in fewer models than this (default 1)")
    p.add_argument("--exposed-contacts", action="store_true", help="with --contacts and an ASA in --keep-interactions: do not ignore the side-chain contacts of surface residues")
    p.add_argument("--vendi-width", type=float, default=30, metavar="DEG", help="angular width of the phi/psi Vendi score: differences well below it "
                   "do not count as different states (default 30)")
    p.add_argument("--main-group-gap", type=float, default=MAP_GAP, metavar="A", help="the main group is the largest set of models linked by RMSD steps "
                   f"of at most this, over the measured residues (default {MAP_GAP:g}); lower it to leave out more models. It changes the "
                   "main group scores and map, not the models kept")
    p.add_argument("--contact-min-count", type=int, default=1, help="ignore contact states seen in fewer models than this (default 1)")
    p.add_argument("--prefer-rank", choices=["ranking_score", "ptm", "iptm", "plddt", "none"], default="ranking_score",
                   help="metric by which models are ranked: the best one is always kept, and better ones are preferred at equal size and coverage. "
                        "plddt is the mean over the measured residues and the --atoms chosen; the others come from filename_summary_confidences.json "
                        "(default ranking_score, ignored if the files have none; none turns it off)")
    p.add_argument("--map-regions", nargs=2, metavar=("X", "Y"), help="also draw a map with one region per axis, e.g. --map-regions A:55-61 A:86-103: each axis is the "
                   "largest movement of its region, after the superposition on the core. It changes nothing else")
    p.add_argument("--title", help="title written on top of every page of graphs, in quotes")
    p.add_argument("--png", action="store_true", help="write the plots as PNG (the default when none of --png, --svg and --pdf is given)")
    p.add_argument("--svg", action="store_true", help="write the plots as SVG, with the text editable in Inkscape or Illustrator")
    p.add_argument("--pdf", action="store_true", help="write the plots as PDF; several of these options write several formats")
    p.add_argument("--suggest", nargs="?", const="ca-ca", choices=["ca-ca", "rmsf"],
                   help="print the suggested regions and stop. ca-ca (default): from the spread of CA-CA distances, as in a run without --core; "
                        "rmsf: by superposing on the first model and dropping the residue with the highest RMSF, repeatedly, "
                        "each step being printed, and plotted in suggest_rmsf.pdf. See the description above")
    p.add_argument("--sweep", nargs="*", metavar="V",
                   help="print the models kept, diversity retained, evenness and Vendi score over a range of thresholds, save them in --out as "
                        "sweep.csv, sweep.json and a plot, and stop; the main group is also scored alone if some models stand apart. With no values, --eps runs over "
                        + " ".join(f"{x:g}" for x in SWEEP_EPS) + "; give START END STEP [STEP_MULTIPLIER] for your own, "
                        "the step being multiplied after each row (e.g. 0.1 0.6 0.02 1.15; a multiplier of 1, the default, "
                        "keeps the step constant). Those thresholds are worked out at full precision, then each is "
                        "rounded to three decimals before it is used and printed. With --flex-loops, --eps-flex-loop runs over "
                        + " ".join(f"{x:g}" for x in SWEEP_FLEX) + " across the columns")
    p.add_argument("--time-limit", type=float, default=10, help="longest time spent proving how few models are needed, s (default 10); enforced, even if the solver gets stuck")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1),
                   help=f"parallel workers (default: the available cores, at most {MAX_THREADS}); it changes the speed, not the result")
    a = parse(p, argv, "dedup")
    if "eps_flex_loop" in a.from_config and a.flex_loops.lower() == "none":  # a default for the runs that use it
        a.eps_flex_loop = None
    if a.eps_flex_loop is not None and a.flex_loops.lower() == "none":
        p.error("--eps-flex-loop has no effect without --flex-loops")
    asked = "prefer_rank" in a.given
    a.eps_flex_loop = 1.0 if a.eps_flex_loop is None else a.eps_flex_loop
    if a.suggest == "rmsf" and a.core:
        p.error("--suggest rmsf looks for the core, so it cannot be used with --core")
    if min(1 if q is None else q for q in (a.phipsi, a.phipsi_joint)) <= 0:
        p.error("--phipsi and --phipsi-joint must be positive")
    if a.main_group_gap <= 0:
        p.error("--main-group-gap must be positive")
    if a.vendi_width <= 0:
        p.error("--vendi-width must be positive")
    if min(a.eps, a.eps_flex_loop, a.eps_window) <= 0:
        p.error("thresholds must be positive")
    sweep = None if a.sweep is None else sweep_values(a.sweep, p.error)
    a.formats = [f for f in FORMATS if getattr(a, f)] or ["png"] * ("png" not in a.given)  # --nopng alone: no plots
    if a.interaction_min_count < 1:
        p.error("--interaction-min-count must be at least 1")
    if not a.keep_interactions:
        a.interaction_min_count = 1 if "interaction_min_count" in a.from_config else a.interaction_min_count
        a.exposed_contacts = a.exposed_contacts and "exposed_contacts" not in a.from_config
    if not a.keep_interactions and (a.interaction_min_count != 1 or a.exposed_contacts):
        p.error("--interaction-min-count and --exposed-contacts go with --keep-interactions")
    for top in filter(None, (a.keep_interactions or "").split(",")):
        if not os.path.isdir(top):
            p.error(f"--keep-interactions: there is no folder {top}")
    if a.threads < 1:
        p.error("--threads must be at least 1")
    clock, spent = [time.perf_counter()], []

    def lap(what):
        clock.append(time.perf_counter()); spent.append((what, clock[-1] - clock[-2]))

    ens = Ensemble(a.input, a.offset, a.threads, a.start)
    lap("reading")
    n = len(ens.X)
    print(f"{n} models, {len(ens.res)} residues, {len(ens.keys)} protein heavy atoms")

    suggested = None
    if a.suggest == "rmsf":
        check_out(a.out, a.overwrite, ens.files, suggest=True)
        for f in SUGGEST_OUTPUTS:
            if os.path.exists(os.path.join(a.out, f)):
                os.remove(os.path.join(a.out, f))
        os.makedirs(a.out, exist_ok=True)
        log.open(os.path.join(a.out, SUGGEST_LOG))
        suggested = suggest_by_rmsf(ens, a.atoms, a.core_cutoff, os.path.join(a.out, SUGGEST_PDF), a.title)
    core, measured, flex = choose_regions(ens, a.core, a.measure_rmsd, a.flex_loops, a.core_cutoff, suggested)
    excl = set(range(len(ens.res))) - core - measured
    eps_text = lambda eps: "" if a.suggest else f", eps {eps:g} A" if sweep is None else ", eps swept"
    how = lambda given: "given" if given else "suggested"
    print(f"core (superposition)   {ens.ranges(core)}  [{how(a.core)}]")
    print(f"measured (RMSD)        {ens.ranges(measured)}  [{how(a.measure_rmsd)}]" + eps_text(a.eps))
    for r in flex:
        print(f"  flexible loop        {ens.ranges(r)}  compared separately" + eps_text(a.eps_flex_loop))
    if core - measured:
        print(f"core but not measured  {ens.ranges(core - measured)}")
    print(f"excluded               {ens.ranges(excl) or '-'}")
    regions = [ens.parse(q) for q in a.map_regions or []]
    if regions and regions[0] & regions[1]:
        sys.exit(f"--map-regions: {ens.ranges(regions[0] & regions[1])} is in both regions.")
    if a.suggest:
        return
    check_out(a.out, a.overwrite, ens.files, sweep is not None)
    summary = [None] * n if ens.blocks else [json_paths(f)[1] for f in ens.files]
    lacking = summary.count(None)
    metrics = np.c_[np.array([read_metrics(q or "") for q in summary]), ens.plddt(measured, a.atoms)]
    rank = top = None
    if a.prefer_rank != "none":
        v = metrics[:, [c.lower() for c in COLUMNS].index(a.prefer_rank)]
        if not np.isnan(v).all():
            rank = np.empty(n, int)
            rank[np.argsort(np.where(np.isnan(v), np.inf, -v), kind="stable")] = np.arange(n)  # equal values: in file order; no value: last
            top = int(rank.argmin())
            tied = int((v == v[top]).sum()) - 1
            print(f"best model             {ens.names[top]}, {a.prefer_rank} {v[top]:.4g}, always kept" + (f"; {tied} others have the same value" if tied else ""))
        elif asked:
            sys.exit(f"--prefer-rank {a.prefer_rank}: no model has this metric" + (" (the B-factors are not pLDDT values)." if a.prefer_rank == "plddt" else " (from filename_summary_confidences.json)."))
        else:
            print("best model             no ranking_score found, so no model is preferred")
    found = None
    if a.keep_interactions and sweep is None:
        found = Measured(a.keep_interactions, ens, measured)
        surface = found.exposed is not None and a.contacts and not a.exposed_contacts
        if not found.used and not (found.exposed is not None and a.contacts):
            sys.exit(f"--keep-interactions: {a.keep_interactions} has no hydrogen bonds, salt bridges or hydrophobic interactions.")
        count = collections.Counter(q[0] for q in found.items)
        print("interactions           " + (", ".join(f"{count[k]} {REASON_TEXT[k]} ({v})" for k, v in found.used.items()) or "none")
              + f", from {a.keep_interactions}" + (f"; not there: {', '.join(found.missing)}" if found.missing else ""))
        if found.unmeasured:
            print(f"                       {found.unmeasured} others involve residues that are not measured, and are not looked at")
        if found.left_out:
            print(f"                       measured with --exclude {'; '.join(found.left_out)}, so nothing is known there, and nothing is protected")
        if found.other_numbers:
            print("                       their residue numbers are not those of this run; the residues were matched by their order")
        lap("interactions")
    windows = [] if sweep is None else None
    parts, Y = distances(ens, core, measured, flex, a.atoms, a.window, a.threads, windows)
    R = frame_rmsd(Y[:, ens.atoms(measured, a.atoms)])
    grp, sizes = main_group(R, a.main_group_gap)
    print(f"main group             {sizes[0]} of {n} models, linked by RMSD steps of at most {a.main_group_gap:g} A; "
          + (f"other groups: {', '.join(map(str, sizes[1:9]))}{', ...' if len(sizes) > 9 else ''}" if len(sizes) > 1 else "no model outside it"))
    print("  with another gap     " + ", ".join(f"{main_group(R, a.main_group_gap * f)[1][0]} at {a.main_group_gap * f:.3g} A" for f in (.25, .5, .75, 1.5, 2)))
    del R
    split = bool(3 <= grp.sum() < n)  # some models stand apart, so the main group is also scored alone
    lap("distances")
    ang, states = phipsi(ens), contact_states(ens, measured, threads=a.threads)
    local = LocalVendi(ang, states, measured, a.vendi_width, a.threads, range(len(ens.res)) if sweep is None else ())
    everyone, g = np.arange(n), np.where(grp)[0]
    lap("phi/psi and contacts")

    if sweep is not None:
        el = SWEEP_FLEX if flex else [a.eps_flex_loop]

        F = combine(parts, a.eps, a.eps_flex_loop, a.eps_window)  # the fixed scale
        whole = [(max_diversity(Z), vendi(Z)) for Z in [np.exp(-F)] + [np.exp(-F[np.ix_(g, g)])] * split]
        whole = [w + local.both(T) for w, T in zip(whole, (everyone, g))]

        def cell(c):
            D = combine(parts, *c, a.eps_window)
            S, _ = select(D, a.method, rank, seed=a.seed, tries=1, prove=False)

            def row(sc, T, top):  # the scores of the models T, on both scales
                Z = np.exp(-F[np.ix_(T, T)])
                d, near = max_diversity(Z), local.both(T)
                return [sc["kept"], sc["diversity_retained_V"], d / top[0], sc["evenness_J"], 1 / Z.mean() / d,
                        sc["vendi"], sc["vendi_full_ensemble"], vendi(Z), top[1], near[0], top[2], near[1], top[3]]

            out = row(scores(D, S)[0], S, whole[0])
            if split:
                out += row(group_scores(D, S, grp)[0], S[grp[S]], whole[1])
            return out

        found, table = pmap(cell, [(e, x) for e in sweep for x in el], a.threads), []
        head = "eps \\ eps-flex-loop " + "".join(f"{x:>7.2f}" for x in el)
        scale = f"eps {a.eps:g} Å" + (f", eps-flex-loop {a.eps_flex_loop:g} Å" if flex else "")
        print(f"fixed scale            {scale.replace('Å', 'A')}  (from --eps{' and --eps-flex-loop' if flex else ''})")
        print(f"\nConformers kept (method {a.method})")
        if flex:
            print(head)
        else:
            at = f"at {a.eps:g} A"
            if split:
                print(f"{'':7s} {f'all {n} models':^49s}   {f'main group ({grp.sum()})':^49s}   {f'outside ({n - grp.sum()})':>13s}")
            print(f"{'eps':>7s}" + "  ".join([f" {'kept':>6s} {'diversity':>10s} {at:>10s} {'evenness':>9s} {at:>10s}"] * (1 + split)) + f"   {'kept':>13s}" * split)
        for e in sweep:
            table.append([next(found) for _ in el])
            if flex:
                print(f"{e:19.3f} " + "".join(f"{v[0]:7d}" for v in table[-1]), flush=True)
            else:
                v = table[-1][0]
                print(f"{e:7.3f}" + "  ".join(f" {v[k]:6d} {v[k + 1]:10.1%} {v[k + 2]:10.1%} {v[k + 3]:9.2f} {v[k + 4]:10.2f}" for k in range(0, len(v), 13))
                      + (f"   {v[0] - v[13]:13d}" if split else ""), flush=True)
        table = np.array(table, float)
        tables = [("All models", n, table[..., :13])] + ([("Main group", int(grp.sum()), table[..., 13:])] if split else [])
        # and the Vendi score per model on the fixed scale: kept, before reduction
        tables = [(name, m, np.concatenate([v, v[..., 7:8] / v[..., :1], v[..., 8:9] / m], -1)) for name, m, v in tables]
        if flex:
            if split:
                print(f"\nConformers kept, outside the main group ({n - grp.sum()})\n{head}")
                for e, row in zip(sweep, table):
                    print(f"{e:19.3f} " + "".join(f"{x:7.0f}" for x in row[:, 0] - row[:, 13]))
            for name, m, v in tables:
                at, was = scale.replace("Å", "A"), v[0, 0]
                for t, title, form in ((0, "Conformers kept", "7.0f"), (1, "Diversity retained", "7.1%"), (2, f"Diversity retained at {at}", "7.1%"),
                                       (3, "Evenness", "7.2f"), (4, f"Evenness at {at}", "7.2f"),
                                       (5, "Vendi score on RMSD", "7.1f"), (6, "Vendi score on RMSD, before reduction", "7.1f"),
                                       (7, f"Vendi score on RMSD at {at} (before reduction: {was[8]:.1f})", "7.1f"),
                                       (13, f"Vendi score on RMSD per model at {at} (before reduction: {was[14]:.3f})", "7.2f"),
                                       (9, f"Vendi score on phi/psi, mean over residues (before reduction: {was[10]:.3f})", "7.3f"),
                                       (11, f"Vendi score on contacts (before reduction: {was[12]:.2f})", "7.2f")):
                    if name == "All models" and t == 0:
                        continue  # printed above, as it was computed
                    print(f"\n{title}, {name.lower()} ({m})\n{head}")
                    for e, row in zip(sweep, v[..., t]):
                        print(f"{e:19.3f} " + "".join(f"{x:{form}}" for x in row))
        else:
            print("\nVendi score on RMSD (effective number of distinct conformers), of the kept models and before reduction;"
                  "\nper model = divided by the number of models, 1 being no redundancy")
            at = f"at {a.eps:g} A"
            if split:
                print(f"{'':7s} {f'all {n} models':^56s}   {f'main group ({grp.sum()})':^56s}")
                print(f"{'':7s}" + "  ".join([f" {'':17s} {at:>16s} {'per model ' + at:>21s}"] * 2))
            else:
                print(f"{'':7s} {'':17s} {at:>16s} {'per model ' + at:>21s}")
            print(f"{'eps':>7s}" + "  ".join([f" {'kept':>8s} {'before':>8s} {'kept':>7s} {'before':>8s} {'kept':>12s} {'before':>8s}"] * (1 + split)))
            for t, e in enumerate(sweep):
                print(f"{e:7.3f}" + "  ".join(f" {q[5]:8.1f} {q[6]:8.1f} {q[7]:7.1f} {q[8]:8.1f} {q[13]:12.2f} {q[14]:8.2f}" for q in [v[t, 0] for *_, v in tables]))
            print("\nVendi scores that do not use the RMSD: on phi/psi (effective states per residue, mean) and on contacts and hydrogen bonds")
            if split:
                print(f"{'':7s} {f'all {n} models':^50s}   {f'main group ({grp.sum()})':^50s}")
            print(f"{'eps':>7s}" + "  ".join([f" {'phi/psi':>9s} {'before':>9s} {'contacts':>14s} {'before':>15s}"] * (1 + split)))
            for e, v in zip(sweep, table[:, 0]):
                print(f"{e:7.3f}" + "  ".join(f" {v[k]:9.3f} {v[k + 1]:9.3f} {v[k + 2]:14.2f} {v[k + 3]:15.2f}" for k in range(9, len(v), 13)))
        lap("sweep")
        clear_out(a.out, True)
        os.makedirs(a.out, exist_ok=True)
        log.open(os.path.join(a.out, "sweep.log"))
        with open(os.path.join(a.out, "sweep.json"), "w") as fh:
            json.dump(dict(settings=vars(a), core=ens.ranges(core), measured=ens.ranges(measured), flex_loops=[ens.ranges(r) for r in flex],
                           excluded=ens.ranges(excl), models=n, main_group_models=int(grp.sum()), eps=sweep, eps_flex_loop=el if flex else None), fh, indent=1, default=float)
        with open(os.path.join(a.out, "sweep.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["eps (A)"] + ["eps_flex_loop (A)"] * bool(flex) + [f"{c}{g}" for g in ["", "_main_group"][:1 + split]
                                                                                    for c in ("kept", "diversity_retained", "diversity_retained_fixed_scale", "evenness", "evenness_fixed_scale")]
                       + ["kept_outside_main_group"] * split
                       + [f"{c}{g}" for g in ["", "_main_group"][:1 + split]
                          for c in ("vendi_kept", "vendi_before", "vendi_kept_fixed_scale", "vendi_before_fixed_scale")]
                       + [f"{c}{g}" for g in ["", "_main_group"][:1 + split]
                          for c in ("vendi_phipsi_kept", "vendi_phipsi_before", "vendi_contacts_kept", "vendi_contacts_before")]
                       + [f"{c}{g}" for g in ["", "_main_group"][:1 + split]
                          for c in ("vendi_per_model_kept_fixed_scale", "vendi_per_model_before_fixed_scale")])
            for t, (e, row) in enumerate(zip(sweep, table)):
                for c, (x, v) in enumerate(zip(el, row)):
                    w.writerow([f"{e:.3f}"] + [f"{x:g}"] * bool(flex) + [f"{q:.0f}" if k % 13 == 0 else f"{q:.4f}" for k, q in enumerate(v) if k % 13 < 5]
                               + ([f"{v[0] - v[13]:.0f}"] if split else []) + [f"{q:.4f}" for k, q in enumerate(v) if 5 <= k % 13 < 9]
                               + [f"{q:.4f}" for k, q in enumerate(v) if k % 13 >= 9]
                               + [f"{q:.4f}" for *_, u in tables for q in u[t, c, 13:]])
        if a.formats:
            try:
                plot_sweep([os.path.join(a.out, f"sweep.{f}") for f in a.formats], sweep, el if flex else None, tables, a.eps, sweep_panels(scale, a.vendi_width),
                           [f"--method {a.method}     --atoms {a.atoms}" + (f" ({ATOM_LABEL[a.atoms]})" if a.atoms != "ca" else ""),
                            f"--core {ens.ranges(core)}" + ("" if a.core else " (suggested)"),
                            f"--measure-rmsd {ens.ranges(measured)}" + ("" if a.measure_rmsd else " (suggested)")]
                           + [f"--flex-loops {ens.ranges(i for q in flex for i in q)}"] * bool(flex), a.title)
            except ImportError:
                print("matplotlib is not installed: the sweep plot was skipped (its data are in sweep.csv)")
        lap("files and plot")
        print(f"\nsweep.csv{', sweep.json and the plot' if a.formats else ' and sweep.json'} written to {a.out}/")
        print(f"time {clock[-1] - clock[0]:.1f} s with {a.threads} thread{'s' * (a.threads > 1)}: " + ", ".join(f"{k} {v:.1f}" for k, v in spent))
        return

    D = combine(parts, a.eps, a.eps_flex_loop, a.eps_window)
    S, lb = select(D, a.method, rank, seed=a.seed, limit=a.time_limit, threads=a.threads)
    lap("selection")
    sc, full = scores(D, S)
    print(f"\nshape set: {len(S)} models" + ((f" (at least {lb} needed with the best model kept)" if rank is not None else f" (coverage alone needs at least {lb})") if lb else ""))

    why, rows, kind, what = [], [np.zeros((0, n), bool)], [], []  # one row per lost state, its kind, and its name
    if a.phipsi:
        r, lost = phipsi_rows(ang, measured, a.phipsi, S, a.threads)
        lap("phi/psi")
        rows.append(r); kind += [PHIPSI] * len(r); what += [ens.label(i) for i in lost]
        why.append(f"phi/psi states lost at residues {ens.ranges(set(lost)) or '-'}")
    whole, drmsd = phipsi_whole(ang, measured, a.threads)
    if a.phipsi_joint:
        lost = np.where(whole[:, S].min(1) > a.phipsi_joint)[0]
        rows.append(whole[lost] <= a.phipsi_joint); kind += [JOINT] * len(lost); what += [ens.names[i] for i in lost]
        why.append(f"{len(lost)} models have a combination of phi/psi states that no kept model has within {a.phipsi_joint:g} degrees")
        lap("phi/psi combinations")
    P = None
    if a.contacts:
        P = seen = states
        if found and surface:
            seen, ignored = without_exposed(P, found.exposed)
            why.append(f"side-chain contacts of {ignored} residue pairs ignored: at least one residue is exposed (relative ASA above {found.limit:g}%) in all models")
        r, lostc, kc = contact_rows(seen, S, a.contact_min_count)
        lap("contacts")
        if len(r):
            rows.append(r); kind += kc
            what += [f"{'-'.join(ens.res[i][2] + ens.label(i) for i in pair)}({'+'.join(b for b, v in STATE_BITS if st & v) or 'apart'})" for pair, st in lostc]
        why.append(f"{kc.count(CONTACTS)} contact states and {kc.count(HBONDS)} hydrogen-bond states lost, "
                   f"of {sum(len(np.unique(s)) for s in seen.values())} states in {len(P)} residue pairs")
    if found and found.used:
        r, w, km = found.lost(S, a.interaction_min_count, ens)
        rows.append(r); kind += km; what += w
        why.append("measured interactions lost, formed or not: " + ", ".join(f"{km.count(k)} of {REASON_TEXT[k]}" for k in found.used)
                   + (f" (seen in {a.interaction_min_count} models or more)" if a.interaction_min_count > 1 else ""))
    need = np.vstack(rows)
    added, reasons = np.array([], int), []
    if len(need):
        added, alb = min_cover(need, a.time_limit, a.threads)
        lap("adding back")
        added = np.sort(added)
        reasons = added_for(need, kind, added)
        count = collections.Counter(reasons)
        why.append(f"{len(added)} models added back (at least {alb} needed): "
                   + ", ".join(f"{c} for {' and '.join(REASON_TEXT[k] for k in q)}" for q, c in sorted(count.items(), key=lambda q: (len(q[0]), q[0]))))
    for w in why:
        print(w)
    final = np.sort(np.r_[S, added]).astype(int)
    fsc, _ = scores(D, final, full)
    msc = None
    if split:
        msc, mx = group_scores(D, final, grp)
        msc = dict(models=int(grp.sum()), shape_set=group_scores(D, S, grp, mx)[0], final_set=msc)
    kg = final[grp[final]]
    profiles = [("All models", n, len(final), local.profile(everyone), local.profile(final))]
    if split:
        profiles.append(("Main group", len(g), len(kg), local.profile(g), local.profile(kg)))
    apart = [local.angle_profile(T) for T in [everyone, final] + [g, kg] * split]
    contact = [vendi(local.J[np.ix_(T, T)]) for T in [everyone, final] + [g, kg] * split]
    for t, (m, prof) in enumerate(zip((fsc, msc and msc["final_set"]), profiles)):
        m.update(vendi_phipsi=float(prof[4][local.counted].mean()), vendi_phipsi_full_ensemble=float(prof[3][local.counted].mean()),
                 vendi_per_model=m["vendi"] / prof[2], vendi_per_model_full_ensemble=m["vendi_full_ensemble"] / prof[1], vendi_contacts=contact[2 * t + 1], vendi_contacts_full_ensemble=contact[2 * t])
    print(f"reduced ensemble: {len(final)} of {n} models")
    far = phipsi_coverage(ang, final, a.threads)
    worst = far.max(1)  # nan where neither angle exists
    inside = np.array([i for i in sorted(measured) if not np.isnan(worst[i])], int)
    coverage, apart_by = None, np.zeros((2, n))
    if len(inside):
        coverage = dict(max_distance_deg=worst[inside].max(), max_distance_residue=ens.label(inside[worst[inside].argmax()]), median_of_max_distance_deg=np.median(worst[inside]),
                        measured_residues=len(inside), **{f"residues_fully_covered_{q}deg": int((worst[inside] <= q).sum()) for q in COVERAGE},
                        **{f"lowest_percent_within_{q}deg": 100 * (far[inside] <= q).mean(1).min() for q in COVERAGE})
        apart_by = [q[:, final].min(1) for q in (drmsd, whole)]  # all measured residues at once, each from its own nearest kept model
        pairs, pair_model, pair_beyond = phipsi_pairs(ang, final, inside, whole, a.threads)
        each = pairs.diagonal()
        each = np.maximum(each[:, None], each[None])
        gain = np.triu(pairs - each, 1)
        pi, pj = np.unravel_index(gain.argmax(), gain.shape)
        coverage.update(whole_chain=dict(max_distance_deg=apart_by[1].max(), max_distance_model=ens.names[apart_by[1].argmax()], **{f"models_beyond_{q}deg": int((apart_by[1] > q).sum()) for q in CHAIN},
                                         max_drmsd_deg=apart_by[0].max(), max_drmsd_model=ens.names[apart_by[0].argmax()]),
                        pairs=dict(max_distance_deg=pairs.max(), **{f"pairs_beyond_{q}deg": int((np.triu(pairs, 1) > q).sum()) for q in CHAIN}))

    # ---- output
    clear_out(a.out)
    os.makedirs(a.out, exist_ok=True)
    # written first: it marks the folder as this program's, even if a run is interrupted
    with open(os.path.join(a.out, "report.json"), "w") as fh:
        json.dump(dict(settings=vars(a), core=ens.ranges(core), measured=ens.ranges(measured), flex_loops=[ens.ranges(r) for r in flex],
                       core_not_measured=ens.ranges(core - measured), excluded=ens.ranges(excl),
                       best_model=None if top is None else ens.names[top], lower_bound=lb, shape_set=sc, final_set=fsc, main_group=msc, phipsi_coverage=coverage, notes=why), fh, indent=1, default=float)
    log.open(os.path.join(a.out, "run.log"))
    os.makedirs(os.path.join(a.out, "models"))
    if ens.blocks:
        with open(os.path.join(a.out, "models", "reduced.pdb"), "w") as fh:
            for i in final:
                fh.write(f"MODEL     {i + 1:4d}\n{''.join(ens.blocks[i])}ENDMDL\n")
    else:
        links = link_models(ens.files, final, os.path.join(a.out, "models"))
        lost = sum(None in q for q in links)
        print(f"models/: links to {len(final)} models and {sum(j is not None for q in links for j in q)} .json files"
              + (f"; {lost} models lack filename_confidences.json or filename_summary_confidences.json" if lost else ""))
    near = final[D[:, final].argmin(1)]  # every model is represented by the nearest kept one,
    near[final] = final  # and every kept one, added back or not, by itself
    if not np.isnan(metrics).all():
        write_metrics(os.path.join(a.out, "models_metrics.csv"), ens.names, metrics, near, final)
        if 0 < lacking < n:
            print(f"check: {lacking} of the {n} models have no filename_summary_confidences.json; models_metrics.csv leaves them out of its statistics")
    cl = clashes(ens, threads=a.threads)
    if cl[final].any():
        print(f"check: {(cl[final] > 0).sum()} kept models have non-bonded heavy atoms closer than 2.0 A (see members.csv)")
    tag = np.full(n, "discarded", object); tag[S] = "shape_set"
    for i, q in zip(added, reasons):
        tag[i] = "added_" + "+".join(REASONS[k] for k in q)
    if a.phipsi or a.phipsi_joint or a.contacts or found:
        given = [*range(JOINT if found else 3)] + [JOINT] * bool(a.phipsi_joint)  # salt bridges and hydrophobic come from the measured interactions only
        with open(os.path.join(a.out, "added_back.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["model", "status"] + [f"{REASONS[k]}_restored" for k in given] + [f"{REASONS[k]}_restored_by_it_alone" for k in given])
            kinds, alone = np.array(kind, int), need[:, added].sum(1) == 1
            for i in added:
                w.writerow([ens.names[i], tag[i]] + [" ".join(dict.fromkeys(what[t] for t in np.where(need[:, i] & (kinds == k) & only)[0]))
                                                     for only in (True, alone) for k in given])
    if found and found.used:
        found.save(os.path.join(a.out, "interactions.csv"), ens, final)
    with open(os.path.join(a.out, "members.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model", "status", "represented_by"] + [f"{k} (A)" for k in parts] + ["clashes", "phipsi_drmsd (deg)", "phipsi_max_distance (deg)"])
        for i in range(n):
            w.writerow([ens.names[i], tag[i], ens.names[near[i]]] + [f"{d[i, near[i]]:.3f}" for d in parts.values()] + [cl[i], f"{apart_by[0][i]:.2f}", f"{apart_by[1][i]:.2f}"])
    if P is not None:
        with open(os.path.join(a.out, "contacts.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["residue_1", "residue_2"] + [f"{x}_{y}" for y in ("all", "reduced") for x in ["apart"] + [b for b, _ in STATE_BITS]] + ["sidechain_contact_ignored"] * (seen is not P))
            for (i, j), s in sorted(P.items()):
                w.writerow([f"{ens.res[i][2]}{ens.label(i)}", f"{ens.res[j][2]}{ens.label(j)}"] +
                           [int(((q & bit) > 0).sum()) if bit else int((q == 0).sum())
                            for q in (s, s[final]) for bit in [0] + [v for _, v in STATE_BITS]]
                           + (["yes" if ((s ^ seen[i, j]) & CONTACT).any() else "no"] if seen is not P else []))
        ks = sorted(P)
        np.savez_compressed(os.path.join(a.out, "contact_states.npz"), states=np.array([P[k] for k in ks]).T,
                            pairs=np.array([[f"{ens.res[i][2]}{ens.label(i)}" for i in k] for k in ks]), models=np.array(ens.names),
                            state_bit_names=np.array([b for b, _ in STATE_BITS]), state_bit_values=np.array([v for _, v in STATE_BITS]))

    if windows:
        with open(os.path.join(a.out, "windows.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["start", "end"] + [f"{x}_rmsd_{y}" for y in ("all", "red") for x in ("med", "mad", "max")]
                       + ["max_rmsd_all_conformer1_name", "max_rmsd_all_conformer2_name"])
            for used, before in windows:
                after = pair_stats(min_rmsd(Y[np.ix_(final, ens.atoms(used, a.atoms))], a.threads))
                w.writerow([ens.label(used[0]), ens.label(used[-1])]
                           + [f"{v:.3f}" for v in before[:3]] + ([f"{v:.3f}" for v in after[:3]] if after else [""] * 3) + [ens.names[i] for i in before[3]])

    # ---- RMSF and 2D map
    fa, fk = rmsf(ens, Y, a.atoms), rmsf(ens, Y[final], a.atoms)
    pa, pk = ens.residue_plddt(everyone, a.atoms), ens.residue_plddt(final, a.atoms)
    role = lambda i: "+".join([w for w, s in (("core", core), ("measured", measured), ("flex_loop", {j for r in flex for j in r})) if i in s]) or "excluded"
    with open(os.path.join(a.out, "rmsf.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "residue", "name", "role", "rmsf_all (A)", "rmsf_kept (A)", "plddt_all", "plddt_kept"])
        for i, (c, q, r) in enumerate(ens.res):
            w.writerow([c, q, r, role(i), f"{fa[i]:.3f}", f"{fk[i]:.3f}"] + (["NA"] * 2 if pa is None else [f"{pa[i]:.2f}", f"{pk[i]:.2f}"]))
    with open(os.path.join(a.out, "phipsi_coverage.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "residue", "name", "role", "max_distance (deg)", "worst_represented_model"] + [f"percent_within_{q}deg" for q in COVERAGE] + [f"n_models_beyond_{q}deg" for q in COVERAGE])
        for i, v in enumerate(far):
            w.writerow([*ens.res[i], role(i)] + ([""] * (2 + 2 * len(COVERAGE)) if np.isnan(worst[i]) else
                       [f"{worst[i]:.2f}", ens.names[v.argmax()]] + [f"{100 * (v <= q).mean():.1f}" for q in COVERAGE] + [int((v > q).sum()) for q in COVERAGE]))
    if coverage:
        with open(os.path.join(a.out, "phipsi_pairs.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["residue_1", "residue_2", "max_distance_together (deg)", "max_distance_alone (deg)", "worst_represented_model"] + [f"n_models_beyond_{q}deg" for q in COVERAGE])
            far_pairs = np.argwhere(np.triu(pairs, 1) > COVERAGE[1])
            for i, j in sorted(far_pairs.tolist(), key=lambda q: (-round(pairs[tuple(q)], 2), q)):
                w.writerow([f"{ens.res[inside[k]][2]}{ens.label(inside[k])}" for k in (i, j)] + [f"{pairs[i, j]:.2f}", f"{each[i, j]:.2f}", ens.names[pair_model[i, j]]] + [int(b[i, j]) for b in pair_beyond])
    with open(os.path.join(a.out, "phipsi_vendi.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "residue", "name", "role"] + [f"{x}{y}" for y in ["", "_main_group"][:1 + split] for x in ("vendi_before", "vendi_kept")]
                   + [f"vendi_{c}_{x}{y}" for y in ["", "_main_group"][:1 + split] for c in ("phi", "psi") for x in ("before", "kept")])
        for t, i in enumerate(local.residues):
            w.writerow([*ens.res[i], role(i)] + [f"{v[t]:.3f}" for q in profiles for v in q[3:]]
                       + ["" if np.isnan(v) else f"{v:.3f}" for b, k in zip(apart[::2], apart[1::2]) for c in (0, 1) for v in (b[t, c], k[t, c])])
    A = Y[:, ens.atoms(measured, a.atoms)]
    every = np.ones(n, bool)
    panels = [("All models", every, *mds(A))]
    if split:
        panels.append(("Main group", grp, *mds(A[grp])))
    rid = ens.rid[ens.atoms(measured, a.atoms)]
    axes = [axis_residues(A[mask], q, rid, len(ens.res)) for _, mask, q, _ in panels]
    with open(os.path.join(a.out, "map_axes.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["chain", "residue", "name", "role"] + [f"axis{c}{y} (%)" for y in ["", "_main_group"][:1 + split] for c in (1, 2)])
        for i in range(len(ens.res)):
            w.writerow([*ens.res[i], role(i)] + ["NA" if np.isnan(q) else f"{q:.3f}" for v in axes for q in v[i]])
    xy = np.full((n, 2), np.nan)
    xy[panels[-1][1]] = panels[-1][2]
    with open(os.path.join(a.out, "map.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model", "status", "group", "x (A)", "y (A)", "x_main_group (A)", "y_main_group (A)"])
        for i in range(n):
            w.writerow([ens.names[i], tag[i], "main" if grp[i] else "outside", *(f"{v:.3f}" for v in panels[0][2][i]),
                        *("" if np.isnan(v) else f"{v:.3f}" for v in xy[i])])
    if regions:
        at = [ens.atoms(q, a.atoms) for q in regions]
        whole = [region_axis(Y[:, q]) for q in at]
        both = [("All models", every, whole)]
        if split:
            both.append(("Main group", grp, [region_axis(Y[np.ix_(grp, q)], x[grp]) for q, (x, _) in zip(at, whole)]))
        both = [(t, mask, np.c_[u[0], v[0]], (u[1], v[1])) for t, mask, (u, v) in both]
        linked = [np.corrcoef(q.T)[0, 1] if q.std(0).min() > 0 else 0. for _, _, q, _ in both]
        for (t, _, _, q), c in zip(both, linked):
            print(f"map of two regions, {t.lower()}: axes hold {q[0]:.0%} of the variation of {ens.ranges(regions[0])} and {q[1]:.0%} of that of {ens.ranges(regions[1])}; correlation {c:.2f}")
        own = np.full((n, 2), np.nan)
        own[both[-1][1]] = both[-1][2]
        with open(os.path.join(a.out, "map_regions.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["model", "status", "group"] + [f"{ens.ranges(q)}{y} (A)" for y in ("", " main_group") for q in regions])
            for i in range(n):
                w.writerow([ens.names[i], tag[i], "main" if grp[i] else "outside", *(f"{v:.3f}" for v in both[0][2][i]), *("" if np.isnan(v) else f"{v:.3f}" for v in own[i])])
    out_paths = lambda name: [os.path.join(a.out, f"{name}.{e}") for e in a.formats]
    if a.formats:
        try:
            plot_rmsf(out_paths("rmsf"), ens, fa, fk, len(final), core, flex, excl, a.atoms, None if pa is None else (pa, pk), a.title)
            plot_map(out_paths("map"), panels, tag, grp, top, {"ptm": "pTM", "iptm": "ipTM", "plddt": "pLDDT"}.get(a.prefer_rank, a.prefer_rank), a.title)
            if regions:
                plot_map(out_paths("map_regions"), [(f"{t} (correlation {c:.2f})", *q) for (t, *q), c in zip(both, linked)], tag, grp, top,
                         {"ptm": "pTM", "iptm": "ipTM", "plddt": "pLDDT"}.get(a.prefer_rank, a.prefer_rank), a.title,
                         [*map(ens.ranges, regions), f"Largest movement of each region, after fitting on the core ({ATOM_LABEL[a.atoms]})"])
            plot_axes(out_paths("map_axes"), ens, [(f"{t} ({mask.sum()})", q, v) for (t, mask, _, q), v in zip(panels, axes)], core, flex, excl, a.atoms, a.title)
            if not np.isnan(worst).all():
                plot_phipsi_coverage(out_paths("phipsi_coverage"), ens, far, len(final), core, flex, excl, a.title)
            if len(inside) > 1:
                plot_phipsi_pairs(out_paths("phipsi_pairs"), ens, inside, pairs, len(final), a.title)
            plot_phipsi_vendi(out_paths("phipsi_vendi"), ens, local.residues, local.counted,
                              [(*q[:3], b, k) for q, b, k in zip(profiles, apart[::2], apart[1::2])], core, flex, excl, a.vendi_width, a.title)
        except ImportError:
            print("matplotlib is not installed: the plots were skipped (their data are in rmsf.csv, map.csv, map_axes.csv, phipsi_coverage.csv, phipsi_pairs.csv and phipsi_vendi.csv)")
    line = lambda m: f"diversity retained {m['diversity_retained_V']:.0%}, evenness {m['evenness_J']:.2f}"
    print(line(fsc))
    if msc:
        print(f"main group alone, {len(kg)} of {len(g)} models: {line(msc['final_set'])}")
    print("Vendi scores (before -> kept)")
    for name, m in [("all models", fsc)] + ([("main group", msc["final_set"])] if msc else []):
        print(f"  {name:11s} RMSD {m['vendi_full_ensemble']:.1f} -> {m['vendi']:.1f} ({m['vendi_per_model_full_ensemble']:.2f} -> {m['vendi_per_model']:.2f} per model), phi/psi per residue {m['vendi_phipsi_full_ensemble']:.3f} -> "
              f"{m['vendi_phipsi']:.3f}, contacts {m['vendi_contacts_full_ensemble']:.2f} -> {m['vendi_contacts']:.2f}")
    if coverage:
        print(f"phi/psi coverage of the {len(inside)} measured residues (distance from each model to its nearest kept one)")
        peaks = sorted(inside, key=lambda i: -worst[i])[:5]
        print(f"  maximum distance    median {coverage['median_of_max_distance_deg']:.1f} deg; highest " + ", ".join(f"{worst[i]:.1f} at {ens.res[i][2]} {ens.label(i)}" for i in peaks))
        for q in COVERAGE:
            print(f"  within {q:2d} deg       all models at {coverage[f'residues_fully_covered_{q}deg']} residues; at least {coverage[f'lowest_percent_within_{q}deg']:.1f}% of them at the others" if coverage[f'residues_fully_covered_{q}deg'] < len(inside)
                  else f"  within {q:2d} deg       all models at all residues")
        chain = coverage["whole_chain"]
        print("phi/psi combinations (the same kept model for several residues)")
        print(f"  all residues        highest distance {chain['max_distance_deg']:.1f} deg; models beyond " + ", ".join(f"{q} deg: {chain[f'models_beyond_{q}deg']}" for q in CHAIN) + f"; highest dRMSD {chain['max_drmsd_deg']:.1f} deg")
        if gain.max() > .05:
            print("  two residues        largest loss " + " and ".join(f"{ens.res[inside[k]][2]} {ens.label(inside[k])}" for k in (pi, pj)) + f": {pairs[pi, pj]:.1f} deg together, {each[pi, pj]:.1f} alone")
    print(f"written to {a.out}/")
    lap("scores, files and plots")
    print(f"time {clock[-1] - clock[0]:.1f} s with {a.threads} thread{'s' * (a.threads > 1)}: " + ", ".join(f"{k} {v:.1f}" for k, v in spent))


if __name__ == "__main__":
    main()
