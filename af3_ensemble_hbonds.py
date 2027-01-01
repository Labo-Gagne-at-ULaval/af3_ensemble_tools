#!/usr/bin/env python3
"""
Hydrogen bonds of an ensemble of AlphaFold 3 models of one protein, and how often each one forms.
Two ensembles analysed this way can then be compared.

The models must hold hydrogens, which AlphaFold 3 does not write: add them first with UCSF ChimeraX and
chimerax_addh_hbonds.py, or with another program. Their positions are used as they are, so the bonds to hydrogen MUST
have their nuclear length, N-H about 1.01 A, as ChimeraX makes them and as the limits of Mills & Dean assume. Reduce and
Reduce2 make shorter bonds by default (electron-cloud length, N-H 0.86 A), with which hydrogen bonds are missed: ask them
for nuclear lengths, with -Nuclear for Reduce and use_neutron_distances=True for mmtbx.reduce2.

  1. Each model: a donor N, O or S that carries a hydrogen, and an acceptor O or N of another residue, form a
     bond when they meet the limits of --definition:
       relaxed (default)  the limits of Mills & Dean, widened by --dist-tol (0.4 A) and --angle-tol (20 degrees), as
                          "hbonds relax true" does in ChimeraX
       strict             the limits of Mills & Dean as published, as "hbonds relax false" does in ChimeraX
       baker-hubbard      H...acceptor below 2.5 A and donor-H...acceptor above 120 degrees, for all atoms alike
     Mills & Dean (J. Comput.-Aided Mol. Des. 1996, 10, 607, Tables 5-8) set limits of their own for each kind of
     donor and acceptor. They left out S-H groups, so the limits used for Cys are an estimate: those of a hydroxyl,
     0.43 A longer. Bonds of a sulphur are marked in the results.
  2. The ensemble: a bond is counted once per model, and its frequency is the percentage of models that have it.
     Atoms that are chemically equivalent (Asp OD1/OD2, Glu OE1/OE2, Arg NH1/NH2, the two C-terminal O) are taken
     together, as OD*, OE*, NH* and O*, unless --separate is given. A model with both bonds of such a pair counts
     once, with the shorter one. The frequency by the other two definitions is always given beside the one chosen.
     Frequencies describe what AlphaFold 3 samples, not thermodynamic populations.
  3. --compare: the difference between the frequencies of two analysed ensembles. When they share no model, a 95%
     interval is computed by resampling whole seeds (1000 times), as the models of one seed may not be independent.
     With many bonds, about 1 interval in 20 excludes 0 by chance alone.
     When they share models, as a reduced ensemble does with the full one, no interval is given: it would mean nothing.

The hydroxyl of Ser, Thr and Tyr, the ammonium of Lys, the thiol of Cys and the protonation of His are choices of the
program that added the hydrogens: the donor_class column tells these bonds apart (rotatable, his) from the others.

Input : single-model .cif/.pdb files with hydrogens (folder or glob), or one multi-model .pdb.
        All models must hold the same protein heavy atoms in the same order. Ligands and ions are ignored.
Output: hbonds.csv            one line per bond: frequencies, distances and angle over the models that have it
        hbonds_residues.csv   the same per pair of residues, whatever the atoms and the direction
        hbonds_per_model.csv  every bond of every model, with its atoms
        models.csv            the models, their seed and their number of bonds
        distances.csv, distances_per_model.csv  with --distance
        report.json, run.log  settings, and all that the program printed
        --compare writes compare_hbonds.csv, compare_residues.csv, report.json and run.log
        --png, --svg, --pdf add plots: hbonds_map (which residues are bonded), hbonds_amides (how often each backbone N-H is bonded),
        hbonds_variable (the bonds nearest to 50%), hbonds_fingerprint (bonds that come and go together); with --compare,
        compare_hbonds and compare_residues
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plots, and af3_ensemble_dedup.py and af3_ensemble_plots.py in the same folder

Examples
  af3_ensemble_hbonds.py models_H/ -o hb_full
  af3_ensemble_hbonds.py models_H/ -o hb_full --overwrite --png --title "Full ensemble"
  af3_ensemble_hbonds.py models_H/ --only dedup_out/models -o hb_reduced
  af3_ensemble_hbonds.py --compare hb_full hb_reduced -o hb_compare
  af3_ensemble_hbonds.py models_H/ --start 25 --exclude A:190-206 --distance A:156:SG A:55:ND1 -o hb_full
"""
import argparse, collections, csv, glob, json, os, re, sys, time
from af3_ensemble_config import parse
from af3_ensemble_dedup import ACCEPTORS, DONORS, Ensemble, Log, MAX_THREADS, _cif_columns, _pdb_columns, pmap
from af3_ensemble_plots import add_options, check_options, draw, plot_files
import numpy as np
from scipy.spatial import cKDTree

HBOND_DONORS = DONORS | {("CYS", "SG")}
ROTATABLE = {("SER", "OG"), ("THR", "OG1"), ("TYR", "OH"), ("LYS", "NZ"), ("CYS", "SG")}
EQUIVALENT = {("ASP", "OD1"): "OD*", ("ASP", "OD2"): "OD*", ("GLU", "OE1"): "OE*", ("GLU", "OE2"): "OE*", ("ARG", "NH1"): "NH*", ("ARG", "NH2"): "NH*"}
DEFINITIONS = ["relaxed", "strict", "baker-hubbard"]
OUTPUTS = ["hbonds.csv", "hbonds_residues.csv", "hbonds_per_model.csv", "models.csv", "distances.csv", "distances_per_model.csv",
           "compare_hbonds.csv", "compare_residues.csv", "report.json", "run.log"] + plot_files("af3_ensemble_hbonds")
SULPHUR = 0.43      # A, added to the distance limits for a sulphur: C=S less C=O in Table 5
REACH = 3.75        # A, no published limit is longer than this between donor and acceptor (3.30 + SULPHUR)
BH_DISTANCE, BH_ANGLE = 2.5, 120.
NO = np.nan         # no limit

# ---------------------------------------------------------------- the limits of Mills & Dean
# Donors (Tables 7 and 8), for an sp2 oxygen acceptor, then for a hydroxyl or an aromatic nitrogen:
#   longest H...A; longest D...A; range of the angle X-D...A; smallest angle D-H...A; torsion about X-D between A and the plane of
#   the group (largest allowed when positive) or the nearest eclipsed position (smallest allowed when negative); smallest angle at the acceptor
DONOR_LIMITS = {
    "amide N-H":      [(2.23, NO, NO, NO, 146, NO, NO), (2.23, NO, NO, NO, 146, NO, 140)],       # CON-H
    "aromatic N-H":   [(2.09, NO, NO, NO, 146, NO, NO), (2.09, NO, NO, NO, 141, NO, 140)],       # Het5 N-H: His, Trp
    "Arg NE":         [(2.36, NO, NO, NO, 141, NO, NO), (2.48, NO, NO, NO, 146, NO, 150)],       # R2N-H, the row that agrees with ChimeraX
    "Arg NH2":        [(NO, 3.17, 90, 146, 140, 30, NO), (NO, 3.17, 90, 146, 140, 22.5, 150)],   # R-N+H2
    "ammonium":       [(NO, 3.17, 90, 136, 140, -20, NO), (NO, 3.17, 90, 132, 150, -25, 130)],   # R-N+H3
    "hydroxyl":       [(NO, 3.17, 90, 141, 130, NO, NO), (NO, 3.03, 90, 141, 135, NO, 140)],     # R-OH
    "phenol":         [(NO, 3.03, 103, 136, 145, 37.5, NO), (NO, 3.03, 103, 136, 150, 45, 140)], # Ph-OH
    "primary amide":  [(NO, 3.30, 103, 153, 135, 45, NO), (NO, 3.30, 109, 141, 140, 30, 140)],   # CO-NH2
}
DONOR_LIMITS["thiol"] = [(a, b + SULPHUR, *rest) for a, b, *rest in DONOR_LIMITS["hydroxyl"]]
DONOR_KINDS = list(DONOR_LIMITS)
# Acceptors (Tables 5 and 6): longest D...A; smallest angle at the acceptor; range of the angle X-A...D; smallest angle D-H...A.
# For C=O and COO the angle at the acceptor, and for C=O the angle D-H...A, depend on the lone pair (side) that the donor is on.
CARBONYL, CARBOXYLATE, HYDROXYL, PHENOL, AROMATIC_N = range(5)
ACCEPTOR_LIMITS = np.array([(3.30, 110, NO, NO, 130), (3.17, 110, NO, NO, 145), (3.03, NO, 100, 161, 145), (3.17, NO, 100, 153, 150), (3.30, 150, NO, NO, 135)])
CARBONYL_N_SIDE_ANGLE, CARBOXYLATE_O_SIDE_ANGLE = 135, 90


def donor_kind(res, atom, first):
    if atom == "N":
        return "ammonium" if first else "amide N-H"
    return {"NE": "Arg NE", "NH1": "Arg NH2", "NH2": "Arg NH2", "NZ": "ammonium", "OG": "hydroxyl", "OG1": "hydroxyl", "OH": "phenol",
            "SG": "thiol", "ND2": "primary amide", "NE2": "primary amide" if res == "GLN" else "aromatic N-H"}.get(atom, "aromatic N-H")


def acceptor_kind(res, atom, last):
    if res in ("ASP", "GLU") and atom in EQUIVALENT_O or atom == "OXT" or (last and atom == "O"):
        return CARBOXYLATE
    if atom == "O" or res in ("ASN", "GLN"):
        return CARBONYL
    return AROMATIC_N if res == "HIS" else PHENOL if res == "TYR" else HYDROXYL


EQUIVALENT_O = {"OD1", "OD2", "OE1", "OE2"}


class Topology:
    """What is the same in all models: the donor and acceptor atoms, their kinds, and the heavy atoms bonded to them."""
    def __init__(self, ens, residues):
        x, rid, name = ens.X[0], ens.rid, ens.name
        near = collections.defaultdict(list)
        for p, q in sorted(cKDTree(x).query_pairs(2.0)):
            sulphur = name[p][0] == "S" or name[q][0] == "S"
            if np.linalg.norm(x[p] - x[q]) < (2.0 if sulphur else 1.75) and abs(rid[p] - rid[q]) <= 1 and not (sulphur and rid[p] != rid[q]):
                near[p].append(q); near[q].append(p)
        chain = [r[0] for r in ens.res]
        first = {i for i in range(len(chain)) if i == 0 or chain[i - 1] != chain[i]}
        last = {ens.rid[k] for k in np.where(name == "OXT")[0]}
        D, A = [], []
        for k in range(len(name)):
            r, res, a = rid[k], ens.res[rid[k]][2], name[k]
            if r not in residues or not near[k]:
                continue
            if (a == "N" and res != "PRO") or (res, a) in HBOND_DONORS:
                b = near[k][0]
                D.append((k, DONOR_KINDS.index(donor_kind(res, a, r in first)), b, next((n for n in near[b] if n != k), b)))
            if a in ("O", "OXT") or (res, a) in ACCEPTORS:
                kind = acceptor_kind(res, a, r in last)
                if kind in (CARBONYL, CARBOXYLATE):
                    b = near[k][0]; side = ([n for n in near[b] if n != k] * 2)[:2]
                elif kind == AROMATIC_N:
                    b = near[k][0]; side = near[k][:2]
                else:
                    b = near[k][0]; side = [b, b]
                A.append((k, kind, b, *side))
        self.don, self.dkind, self.db, self.dc = np.array(D).T
        self.acc, self.akind, self.ab, self.a1, self.a2 = np.array(A).T
        self.nitrogen = np.array([n[0] == "N" for n in name])
        self.oxygen = np.array([n[0] == "O" for n in name])
        self.sulphur = np.array([n[0] == "S" for n in name])
        self.rid = rid
        polar = np.union1d(self.don, self.acc)
        self.polar = polar
        self.must = np.isin(self.don, np.where(name == "N")[0])  # a backbone N always carries a hydrogen
        self.limits = np.array([DONOR_LIMITS[k] for k in DONOR_KINDS], float)


# ---------------------------------------------------------------- one model
def hydrogens(source, ens):
    """Coordinates and residue index of the hydrogens of one model"""
    if isinstance(source, str) and source.lower().endswith(".cif"):
        ident, xyz = _cif_columns(source)
    elif isinstance(source, str):
        with open(source) as fh:
            ident, xyz = _pdb_columns(fh)
    else:
        ident, xyz = _pdb_columns(source)
    keep = [k for k, (el, alt) in enumerate(zip(ident[4], ident[5])) if el in ("H", "D") and alt in (".", "?", " ", "A", "")]
    index = ens.index
    pairs = [(k, index[ident[0][k], ident[1][k], ident[2][k]]) for k in keep if (ident[0][k], ident[1][k], ident[2][k]) in index]
    return np.array([[float(c[k]) for c in xyz[:3]] for k, _ in pairs]).reshape(-1, 3), np.array([r for _, r in pairs], int)


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def angle(a, b, c):
    """Angle at b, in degrees"""
    return np.degrees(np.arccos(np.clip((unit(a - b) * unit(c - b)).sum(-1), -1, 1)))


def torsion(a, b, c, d):
    b1 = unit(c - b); v, w = a - b, d - c
    v = v - (v * b1).sum(-1, keepdims=True) * b1; w = w - (w * b1).sum(-1, keepdims=True) * b1
    return np.degrees(np.arctan2((np.cross(b1, v) * w).sum(-1), (v * w).sum(-1)))


def bonds(x, h, hres, top, reach):
    """The donor-acceptor pairs of one model that could be bonds. Returns the atoms of each, its D...A and H...A distances and D-H...A angle,
    by how much it exceeds the published limits (distance, angle; 0 or less when it meets them all) and whether it meets Baker-Hubbard."""
    none = tuple(np.zeros(0, int) for _ in range(2)) + tuple(np.zeros(0) for _ in range(5)) + (np.zeros(0, bool),)
    # each hydrogen belongs to the nearest polar atom of its residue, if that is near enough to be bonded to it
    H = np.full((len(x), 3, 3), np.nan); count = np.zeros(len(x), int)
    if len(h):
        near = cKDTree(x[top.polar]).query_ball_point(h, 1.45)
        for k, found in enumerate(near):
            found = [top.polar[f] for f in found if top.rid[top.polar[f]] == hres[k]]
            if found:
                p = min(found, key=lambda f: ((x[f] - h[k]) ** 2).sum())
                if count[p] < 3:
                    H[p, count[p]] = h[k]; count[p] += 1
    bare = np.where((count[top.don] == 0) & top.must)[0]
    if len(bare):
        raise ValueError(f"{len(bare)} backbone N have no hydrogen")
    dn = np.where(count[top.don] > 0)[0]
    ac = np.where((top.akind != AROMATIC_N) | (count[top.acc] == 0))[0]  # a protonated ring nitrogen of His cannot accept
    if not len(dn) or not len(ac):
        return none
    pairs = [(i, j) for i, near in enumerate(cKDTree(x[top.acc[ac]]).query_ball_point(x[top.don[dn]], reach)) for j in near]
    if not pairs:
        return none
    i, j = np.array(pairs).T
    i, j = dn[i], ac[j]
    ok = top.rid[top.don[i]] != top.rid[top.acc[j]]
    i, j = i[ok], j[ok]
    d, a = top.don[i], top.acc[j]
    D, A = x[d], x[a]
    r = np.linalg.norm(D - A, axis=1)
    each_ha = np.linalg.norm(H[d] - A[:, None], axis=2)
    each = angle(D[:, None], H[d], A[:, None])
    best = np.nanargmax(each, axis=1); row = np.arange(len(d))
    ha, theta = each_ha[row, best], each[row, best]
    baker = ((each_ha < BH_DISTANCE) & (each > BH_ANGLE)).any(1)

    # angle at the acceptor, in the plane of its lone pairs
    kind, B, S1, S2 = top.akind[j], x[top.ab[j]], x[top.a1[j]], x[top.a2[j]]
    ring, oh = kind == AROMATIC_N, np.isin(kind, (HYDROXYL, PHENOL))
    HA = np.where((count[a] > 0)[:, None], H[a, 0], np.nan)
    axis = np.where(ring[:, None], (S1 + S2) / 2, np.where(oh[:, None], (B + HA) / 2, B))
    normal = np.where(ring[:, None], np.cross(S1 - A, S2 - A), np.where(oh[:, None], np.cross(B - A, HA - A), np.cross(A - B, S1 - B)))
    normal = unit(normal)
    flat = D - ((D - A) * normal).sum(-1, keepdims=True) * normal
    phi = angle(axis, A, flat)
    side = np.where(((S1 - flat) ** 2).sum(1) <= ((S2 - flat) ** 2).sum(1), top.a1[j], top.a2[j])

    lim = ACCEPTOR_LIMITS[kind].copy()
    lim[(kind == CARBONYL) & top.nitrogen[side], 4] = CARBONYL_N_SIDE_ANGLE
    lim[(kind == CARBOXYLATE) & top.oxygen[side], 1] = CARBOXYLATE_O_SIDE_ANGLE
    lim[top.sulphur[d], 0] += SULPHUR
    ups = angle(B, A, D)
    far = [r - lim[:, 0]]
    bent = [lim[:, 1] - phi, lim[:, 2] - ups, ups - lim[:, 3], lim[:, 4] - theta]

    lim = top.limits[top.dkind[i], np.where(kind <= CARBOXYLATE, 0, 1)]
    P = x[top.db[i]]
    ups = angle(P, D, A)
    turn = np.abs(torsion(x[top.dc[i]], P, D, A))
    out_of_plane, eclipsed = np.minimum(turn, 180 - turn), np.minimum(turn % 120, 120 - turn % 120)
    far += [ha - lim[:, 0], r - lim[:, 1]]
    bent += [lim[:, 2] - ups, ups - lim[:, 3], lim[:, 4] - theta, np.where(lim[:, 5] > 0, out_of_plane - lim[:, 5], -lim[:, 5] - eclipsed), lim[:, 6] - phi]
    far, bent = (np.max(np.nan_to_num(np.array(v), nan=-np.inf), axis=0) for v in (far, bent))
    return d, a, r, ha, theta, far, bent, baker


# ---------------------------------------------------------------- the ensemble
def seed_of(name):
    """The seed in a model name: seed-12_sample-3 as AlphaFold 3 writes it, or s012-03; None if there is none"""
    m = re.search(r"seed-(\d+)", name) or re.search(r"(?:^|_)s(\d+)-\d+(?:_|$)", name)
    return m[1].lstrip("0") or "0" if m else None


def plain(name):
    return re.sub(r"_H$", "", name)


def chosen_names(what):
    """Model names from a folder of models, or from a text file with one name or path per line"""
    if os.path.isdir(what):
        lines = [f for f in glob.glob(os.path.join(what, "**", "*"), recursive=True) if f.lower().endswith((".cif", ".pdb"))]
    elif os.path.isfile(what):
        with open(what) as fh:
            lines = [l.strip() for l in fh if l.strip() and not l.startswith("#")]
    else:
        sys.exit(f"--only: there is no folder or file {what}.")
    return {plain(re.sub(r"\.(cif|pdb)$", "", os.path.basename(l), flags=re.I)) for l in lines}


def find_models(source, only):
    files = []
    for s in source:
        files += sorted(glob.glob(os.path.join(s, "**", "*"), recursive=True)) if os.path.isdir(s) else sorted(glob.glob(s))
    files = [f for f in files if f.lower().endswith((".cif", ".pdb")) and os.path.isfile(f)]
    if not files:
        sys.exit("No .cif or .pdb models found.")
    if only:
        want = chosen_names(only)
        if not want:
            sys.exit(f"--only: no model names in {only}.")
        files = [f for f in files if plain(os.path.splitext(os.path.basename(f))[0]) in want]
        lost = want - {plain(os.path.splitext(os.path.basename(f))[0]) for f in files}
        if lost:
            sys.exit(f"--only: {len(lost)} of the {len(want)} models asked for are not in the input, e.g. {sorted(lost)[0]}.")
    names = collections.Counter(os.path.splitext(os.path.basename(f))[0] for f in files)
    twice = [n for n, c in names.items() if c > 1]
    if twice:
        sys.exit(f"{len(twice)} model names occur more than once in the input, e.g. {twice[0]}.")
    return files


def spread(v):
    v = np.asarray(v, float)
    return [f"{v.mean():.2f}", f"{v.std(ddof=1):.2f}" if len(v) > 1 else "", f"{v.min():.2f}", f"{v.max():.2f}"]


def percent(n, total):
    return f"{100 * n / total:.1f}"


def write_csv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(header); w.writerows(rows)


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


BOND = ["donor_chain", "donor_number", "donor_residue", "donor_atom", "acceptor_chain", "acceptor_number", "acceptor_residue", "acceptor_atom"]
PAIR = ["chain_1", "number_1", "residue_1", "chain_2", "number_2", "residue_2"]
FREQUENCIES = ["percent_relaxed", "percent_strict", "percent_baker_hubbard"]


def donor_class(res, atom):
    return "rotatable" if (res, atom) in ROTATABLE else "his" if res == "HIS" and atom != "N" else "fixed"


def analyse(args, log):
    files = find_models(args.input, args.only)
    with_h = [f for f in files if os.path.splitext(f)[0].endswith("_H")]
    if with_h and len(with_h) < len(files):
        print(f"Using the {len(with_h)} files whose name ends in _H, and not the other {len(files) - len(with_h)}.")
        files = with_h
    print("Reading the models ...", flush=True)
    ens = Ensemble(files, args.offset, args.threads, args.start)
    raw = {}
    for (c, q, res), i in zip(dict.fromkeys(k[:3] for k in ens.keys), range(len(ens.res))):
        raw[c, q, res] = i  # residue numbers of the files, before --start
    ens.index = raw
    names = [plain(n) for n in ens.names]
    n = len(names)
    out = ens.parse(args.exclude) if args.exclude else set()
    top = Topology(ens, set(range(len(ens.res))) - out)
    print(f"{n} models, {len(ens.res)} residues" + (f"; excluded: {ens.ranges(out)}" if out else ""))
    track = [(text, *(find_atom(ens, t) for t in text)) for text in args.distance or []]

    sources = ens.blocks or files
    reach = REACH + max(args.dist_tol, 0)

    def one(m):
        try:
            return None, bonds(ens.X[m], *hydrogens(sources[m], ens), top, reach)
        except ValueError as e:
            return f"{names[m]}: {e}", None

    found = []
    for error, v in pmap(one, range(n), args.threads, 4):
        if error:
            sys.exit(f"{error}. The models must hold all their hydrogens; see chimerax_addh_hbonds.py.")
        found.append(v)
    model = np.repeat(np.arange(n), [len(v[0]) for v in found])
    d, a, r, ha, theta, far, bent, baker = (np.concatenate(v) for v in zip(*found))
    met = {"strict": (far <= 0) & (bent <= 0), "relaxed": (far <= args.dist_tol) & (bent <= args.angle_tol), "baker-hubbard": baker}
    if args.check:
        check(args.check, ens, names, model, d, a, met)

    last = {ens.rid[k] for k in np.where(ens.name == "OXT")[0]}
    def shown(k):
        res, atom = ens.res[ens.rid[k]][2], ens.name[k]
        if args.separate:
            return atom
        return "O*" if atom in ("O", "OXT") and ens.rid[k] in last else EQUIVALENT.get((res, atom), atom)
    label = [(ens.rid[k], shown(k)) for k in range(len(ens.name))]
    code = {v: q for q, v in enumerate(dict.fromkeys(label))}; back = list(code)
    code = np.array([code[v] for v in label])

    use = met[args.definition]
    listed = np.isin(code[d] * len(back) + code[a], np.unique((code[d] * len(back) + code[a])[use]))
    plddt = ens.residue_plddt(np.arange(n), "heavy")
    groups, pairs = collections.defaultdict(list), collections.defaultdict(list)
    for k in np.where(listed)[0]:
        groups[code[d[k]], code[a[k]]].append(k)
        pairs[tuple(sorted((int(ens.rid[d[k]]), int(ens.rid[a[k]]))))].append(k)

    def frequencies(ks):
        return [percent(len(np.unique(model[ks[met[q][ks]]])), n) for q in DEFINITIONS]

    def one_per_model(ks):
        ks = ks[use[ks]]; ks = ks[np.lexsort((r[ks], model[ks]))]
        return ks[np.unique(model[ks], return_index=True)[1]]

    where = lambda i: list(ens.res[i])
    lowest = lambda i, j: [f"{min(plddt[i], plddt[j]):.1f}"] if plddt is not None else [""]
    gap = lambda i, j: abs(i - j) if ens.res[i][0] == ens.res[j][0] else ""
    rows, res_rows = [], []
    for (p, q), ks in groups.items():
        (i, x), (j, y) = back[p], back[q]
        ks = np.array(ks); b = one_per_model(ks)
        side = "-".join("backbone" if t in ("N", "O", "OXT", "O*") else "side chain" for t in (x, y))
        rows.append((len(b), i, j, where(i) + [x] + where(j) + [y] + [side, donor_class(ens.res[i][2], x), "yes" if x == "SG" else "no", gap(i, j), len(b)]
                     + frequencies(ks) + spread(r[b]) + spread(ha[b]) + spread(theta[b]) + lowest(i, j)))
    for (i, j), ks in pairs.items():
        ks = np.array(ks); b = one_per_model(ks)
        kinds = collections.Counter(f"{ens.name[d[k]]}({ens.res[ens.rid[d[k]]][1]})-{ens.name[a[k]]}({ens.res[ens.rid[a[k]]][1]})" for k in ks[use[ks]])
        res_rows.append((len(b), i, j, where(i) + where(j) + [gap(i, j), len(b)] + frequencies(ks) + spread(r[b]) + [" ".join(t for t, _ in kinds.most_common())] + lowest(i, j)))
    order = lambda v: [t[-1] for t in sorted(v, key=lambda t: (t[1], t[2], -t[0]))]
    stats = lambda v: [f"{v}_{s}" for s in ("mean", "sd", "min", "max")]
    write_csv(os.path.join(args.out, "hbonds.csv"), BOND + ["type", "donor_class", "sulphur_estimate", "separation", "n_models"] + FREQUENCIES + stats("DA_distance")
              + stats("HA_distance") + stats("DHA_angle") + ["lowest_plddt"], order(rows))
    write_csv(os.path.join(args.out, "hbonds_residues.csv"), PAIR + ["separation", "n_models"] + FREQUENCIES + stats("DA_distance") + ["atoms", "lowest_plddt"], order(res_rows))
    keep = np.where(np.logical_or.reduce(list(met.values())))[0]
    keep = keep[np.lexsort((a[keep], d[keep], model[keep]))]
    write_csv(os.path.join(args.out, "hbonds_per_model.csv"), ["model"] + BOND + DEFINITIONS + ["DA_distance", "HA_distance", "DHA_angle"],
              ([names[model[k]]] + where(ens.rid[d[k]]) + [ens.name[d[k]]] + where(ens.rid[a[k]]) + [ens.name[a[k]]] + [int(met[q][k]) for q in DEFINITIONS]
               + [f"{r[k]:.3f}", f"{ha[k]:.3f}", f"{theta[k]:.1f}"] for k in keep))
    total = {q: np.bincount(model[met[q]], minlength=n) for q in DEFINITIONS}
    seeds = [seed_of(m) for m in names]
    write_csv(os.path.join(args.out, "models.csv"), ["model", "seed"] + [f"n_{q.replace('-', '_')}" for q in DEFINITIONS],
              [[m, s or "", *(int(total[q][k]) for q in DEFINITIONS)] for k, (m, s) in enumerate(zip(names, seeds))])
    if track:
        distances(args.out, track, ens, names)

    print("\nHydrogen bonds per model (mean ± SD):")
    for q in DEFINITIONS:
        print(f"  {q:<14}{total[q].mean():7.1f} ± {total[q].std(ddof=1) if n > 1 else 0:.1f}" + ("   <- used for the results" if q == args.definition else ""))
    f = np.array([t[0] for t in rows]) / n
    print(f"\n{len(rows)} different bonds in the ensemble: {(f >= .9).sum()} in 90% of the models or more, {((f >= .1) & (f < .9)).sum()} in 10-90%, {(f < .1).sum()} in fewer than 10%")
    print(f"{len(res_rows)} pairs of residues are bonded")
    soft = np.mean([t[-1][9] != "fixed" for t in rows for _ in range(t[0])]) if rows else 0
    print(f"{100 * soft:.0f}% of the bonds depend on how the hydrogens of Ser, Thr, Tyr, Lys, Cys or His were placed (donor_class)")
    settings = {"definition": args.definition, "dist_tol": args.dist_tol, "angle_tol": args.angle_tol, "equivalent_atoms": "separate" if args.separate else "together",
                "excluded": ens.ranges(out) if out else None}
    report = {"program": "af3_ensemble_hbonds", "kind": "ensemble", "n_models": n, "n_seeds": len({s for s in seeds if s}), "settings": settings,
              "residues": ens.res, "n_bonds": len(rows), "bonds_per_model": {q: float(total[q].mean()) for q in DEFINITIONS}}
    save_report(args.out, report)


def save_report(out, report):
    with open(os.path.join(out, "report.json"), "w") as fh:
        json.dump(report, fh, indent=1); fh.write("\n")


# ---------------------------------------------------------------- distances asked for
def find_atom(ens, text):
    """A:156:SG -> atom index"""
    m = re.fullmatch(r"(?:([^:]+):)?(-?\d+[A-Za-z]?):(\w+)", text)
    if not m:
        sys.exit(f"--distance: cannot read '{text}'; write chain:number:atom, e.g. A:156:SG.")
    hit = [k for k in range(len(ens.name)) if ens.res[ens.rid[k]][0] == (m[1] or ens.res[0][0]) and ens.res[ens.rid[k]][1] == m[2] and ens.name[k] == m[3]]
    if not hit:
        sys.exit(f"--distance: there is no heavy atom {text} in the models.")
    return hit[0]


def distances(out, track, ens, names):
    full = lambda k: f"{ens.res[ens.rid[k]][0]}:{ens.res[ens.rid[k]][2]}{ens.res[ens.rid[k]][1]}:{ens.name[k]}"
    V = np.array([np.linalg.norm(ens.X[:, p] - ens.X[:, q], axis=1) for _, p, q in track])
    write_csv(os.path.join(out, "distances.csv"), ["atom_1", "atom_2", "mean", "sd", "median", "min", "max"],
              [[full(p), full(q), *spread(v)[:2], f"{np.median(v):.2f}", *spread(v)[2:]] for (_, p, q), v in zip(track, V)])
    write_csv(os.path.join(out, "distances_per_model.csv"), ["model"] + [f"{full(p)}-{full(q)}" for _, p, q in track], ([m] + [f"{v:.3f}" for v in V[:, k]] for k, m in enumerate(names)))
    print("\nDistances (A), mean ± SD, and range over the models:")
    for (_, p, q), v in zip(track, V):
        print(f"  {full(p)} - {full(q)}: {v.mean():.2f} ± {v.std(ddof=1) if len(v) > 1 else 0:.2f}, {v.min():.2f}-{v.max():.2f}")


# ---------------------------------------------------------------- against ChimeraX
def check(folder, ens, names, model, d, a, met):
    """Compares the bonds with the lists that chimerax_addh_hbonds.py saved for the same models"""
    key = np.array([f"{ens.res[ens.rid[k]][0]} {ens.keys[k][1]} {ens.name[k]}" for k in range(len(ens.name))])
    print("\nAgainst ChimeraX, all models together (bonds of a sulphur apart):")
    for q, end in (("strict", "_hbonds.txt"), ("relaxed", "_hbonds_relaxed.txt")):
        count = collections.Counter(); seen = 0; examples = []
        for m, name in enumerate(names):
            path = os.path.join(folder, name + end)
            if not os.path.isfile(path):
                continue
            seen += 1; theirs = set()
            with open(path) as fh:
                for line in fh:
                    t = line.split()
                    if len(t) >= 8 and t[0].startswith("/") and t[4].startswith("/"):
                        theirs.add((f"{t[0][1:]} {t[2]} {t[3]}", f"{t[4][1:]} {t[6]} {t[7]}"))
            ks = np.where((model == m) & met[q])[0]
            ours = set(zip(key[d[ks]], key[a[ks]]))
            for what, bonds_ in (("both", ours & theirs), ("only here", ours - theirs), ("only in ChimeraX", theirs - ours)):
                for b in bonds_:
                    s = any(t.split()[-1] in ("SG", "SD") for t in b)
                    count[what, s] += 1
                    if what != "both" and not s and len(examples) < 5:
                        examples.append(f"{name}: {b[0]} -> {b[1]}, {what}")
        if not seen:
            print(f"  {q}: no *{end} files in {folder}"); continue
        text = lambda s: ", ".join(f"{count[w, s]} {w}" for w in ("both", "only here", "only in ChimeraX"))
        print(f"  {q} ({seen} models): {text(False)}; sulphur: {text(True)}")
        for e in examples:
            print(f"    {e}")


# ---------------------------------------------------------------- two ensembles
def load_result(folder, program, tables):
    try:
        with open(os.path.join(folder, "report.json")) as fh:
            report = json.load(fh)
        if report.get("program") != program or report.get("kind") != "ensemble":
            raise ValueError
    except (OSError, ValueError):
        sys.exit(f"{folder} does not hold the results of an ensemble analysed by this program.")
    return report, read_csv(os.path.join(folder, "models.csv")), *(read_csv(os.path.join(folder, t)) for t in tables)


def presence(models, table, columns, definition=None):
    """{key: which models have it}, for the bonds, or pairs of residues, named by the columns"""
    at, out = {m["model"]: k for k, m in enumerate(models)}, {}
    for t in table:
        if definition is None or t[definition] == "1":
            out.setdefault(columns(t), np.zeros(len(models), bool))[at[t["model"]]] = True
    return out


def resample(models, M, rng, times=1000):
    """Frequencies (%) in ensembles rebuilt from whole seeds drawn at random. M: bonds x models"""
    seeds = [m["seed"] or m["model"] for m in models]
    names = {s: k for k, s in enumerate(dict.fromkeys(seeds))}
    g = np.array([names[s] for s in seeds]); size = np.bincount(g).astype(float)
    counts = np.stack([np.bincount(g, row, len(size)) for row in M.astype(float)])
    draw = rng.multinomial(len(size), np.full(len(size), 1 / len(size)), times)
    return 100 * counts @ draw.T / (draw @ size)


class Comparison:
    """Two output folders of one program, checked to be comparable"""
    def __init__(self, args, program, tables):
        (self.ra, self.ma, *self.ta), (self.rb, self.mb, *self.tb) = (load_result(f, program, tables) for f in args.compare)
        ra, rb, ma, mb = self.ra, self.rb, self.ma, self.mb
        if ra["settings"] != rb["settings"]:
            diff = [k for k in ra["settings"] if ra["settings"][k] != rb["settings"].get(k)]
            sys.exit(f"The two ensembles were analysed with different settings ({', '.join(diff)}); analyse them again with the same ones.")
        if ra["residues"] != rb["residues"]:
            sys.exit("The two ensembles do not have the same residues and numbering.")
        A, B = args.names or [os.path.basename(os.path.normpath(f)) for f in args.compare]
        if A == B:
            A, B = "A", "B"
        self.A, self.B, self.args, self.program = A, B, args, program
        self.shared = len({m["model"] for m in ma} & {m["model"] for m in mb})
        self.seeds = [len({m["seed"] or m["model"] for m in v}) for v in (ma, mb)]
        self.interval = not self.shared and min(self.seeds) > 1
        self.order = {tuple(r[:2]): k for k, r in enumerate(ra["residues"])}
        print(f"{A}: {len(ma)} models from {self.seeds[0]} seeds\n{B}: {len(mb)} models from {self.seeds[1]} seeds")

    def explain(self):
        print(f"{self.shared} models are in both, so only the differences are given" if self.shared else
              "No model in common: 95% intervals from whole seeds resampled 1000 times" if self.interval else "A single seed: no interval can be computed")

    def table(self, a, b, step, what, header, path, show=None, unit=""):
        """Writes and prints the frequencies in both, from presence(). step: where the second residue starts in the keys;
        unit: added to the names of the two columns of percentages"""
        A, B, interval, order = self.A, self.B, self.interval, self.order
        keys = sorted(a.keys() | b.keys(), key=lambda k: (order[k[0], k[1]], order[k[step], k[step + 1]], k))
        if not keys:
            write_csv(os.path.join(self.args.out, path), header + [f"percent_{A}{unit}", f"percent_{B}{unit}", "difference"], [])
            print(f"\nNo {what} in either ensemble")
            return
        Fa, Fb = (np.stack([v.get(k, np.zeros(len(m), bool)) for k in keys]) for v, m in ((a, self.ma), (b, self.mb)))
        fa, fb = 100 * Fa.mean(1), 100 * Fb.mean(1)
        change = fb - fa
        rows = [[*k, f"{x:.1f}", f"{y:.1f}", f"{z:+.1f}"] for k, x, y, z in zip(keys, fa, fb, change)]
        extra = []
        if interval:
            rng = np.random.default_rng(0)
            lo, hi = np.percentile(resample(self.mb, Fb, rng) - resample(self.ma, Fa, rng), [2.5, 97.5], axis=1)
            extra = ["difference_low95", "difference_high95"]
            rows = [r + [f"{x:+.1f}", f"{y:+.1f}"] for r, x, y in zip(rows, lo, hi)]
        write_csv(os.path.join(self.args.out, path), header + [f"percent_{A}{unit}", f"percent_{B}{unit}", "difference"] + extra, rows)
        print(f"\n{len(keys)} {what}: {((fa > 0) & (fb > 0)).sum()} in both ensembles, {(fb == 0).sum()} only in {A}, {(fa == 0).sum()} only in {B}")
        print(f"Mean absolute difference {np.abs(change).mean():.1f} points; {(np.abs(change) >= 20).sum()} {what} differ by 20 points or more"
              + (f", {((lo > 0) | (hi < 0)).sum()} have an interval that excludes 0" if interval else ""))
        if show:
            top = np.argsort(-np.abs(change), kind="stable")[:10]
            width = max(len(show(keys[k])) for k in top)
            print(f"Largest differences ({A} -> {B}, % of models):")
            for k in top:
                print(f"  {show(keys[k]):<{width}}  {fa[k]:5.1f} -> {fb[k]:5.1f}")

    def save(self):
        save_report(self.args.out, {"program": self.program, "kind": "comparison", "ensembles": {self.A: self.args.compare[0], self.B: self.args.compare[1]},
                                    "n_models": [len(self.ma), len(self.mb)], "n_seeds": self.seeds, "shared_models": self.shared, "intervals": bool(self.interval),
                                    "settings": self.ra["settings"]})


def compare(args, log):
    both = Comparison(args, "af3_ensemble_hbonds", ["hbonds_per_model.csv"])
    definition, (ta,), (tb,) = both.ra["settings"]["definition"], both.ta, both.tb
    print(f"Definition: {definition}")
    both.explain()
    together = both.ra["settings"]["equivalent_atoms"] == "together"
    ends = {(t[f"{w}_chain"], t[f"{w}_number"]) for v in (ta, tb) for t in v for w in ("donor", "acceptor") if t[f"{w}_atom"] == "OXT"}

    def bond(t):
        v = [t[c] for c in BOND]
        for k in (0, 4) if together else ():
            v[k + 3] = "O*" if v[k + 3] in ("O", "OXT") and (v[k], v[k + 1]) in ends else EQUIVALENT.get((v[k + 2], v[k + 3]), v[k + 3])
        return tuple(v)

    def pair(t):
        return tuple(x for r in sorted(([t[c] for c in BOND[:3]], [t[c] for c in BOND[4:7]]), key=lambda r: both.order[r[0], r[1]]) for x in r)

    for what, columns, header, path in (("bonds", bond, BOND, "compare_hbonds.csv"), ("pairs of residues", pair, PAIR, "compare_residues.csv")):
        a, b = (presence(m, t, columns, definition) for m, t in ((both.ma, ta), (both.mb, tb)))
        both.table(a, b, 4 if columns is bond else 3, what, header, path, show if columns is bond else None)
    both.save()


def show(k):
    return f"{k[0]}:{k[2]}{k[1]} {k[3]} -> {k[4]}:{k[6]}{k[5]} {k[7]}"


# ---------------------------------------------------------------- main
def prepare(args, program="af3_ensemble_hbonds", outputs=OUTPUTS):
    """Stops before any work if the output folder holds anything but the results of this program, or if --overwrite is needed"""
    out = args.out
    if os.path.lexists(out):
        if not os.path.isdir(out):
            sys.exit(f"{out} is not a folder.")
        here = os.listdir(out)
        if set(here) - set(outputs):
            sys.exit(f"{out} holds other files than the results of this program; choose another output folder.")
        if "report.json" in here:  # without it, what is there was left by a run that stopped
            try:
                with open(os.path.join(out, "report.json")) as fh:
                    mine = json.load(fh).get("program") == program
            except (OSError, ValueError, AttributeError):
                mine = False
            if not mine:
                sys.exit(f"{out} was not written by this program; choose another output folder.")
            if any(os.path.realpath(out) == os.path.realpath(f) for f in args.compare or []):
                sys.exit(f"{out} holds one of the ensembles to compare; choose another output folder.")
            if not args.overwrite:
                sys.exit(f"{out} already holds results; choose another output folder, or add --overwrite.")
    return out


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", nargs="*", help="folder, glob or files (.cif/.pdb) with hydrogens, or one multi-model .pdb. The bonds to "
                   "hydrogen must have their nuclear length (N-H about 1.01 A), see above. In a folder that also holds "
                   "the models without hydrogens, only the files whose name ends in _H are read")
    p.add_argument("-o", "--out", default="hbonds_out", help="output folder (default hbonds_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder")
    p.add_argument("--compare", nargs=2, metavar=("A", "B"), help="instead of analysing models: compare two output folders of this program")
    p.add_argument("--names", nargs=2, metavar=("A", "B"), help="with --compare, what to call the two ensembles (default: the names of the folders)")
    p.add_argument("--only", metavar="WHAT", help="analyse only these models of the input: a folder that holds models of the same names, such as "
                   "dedup_out/models, or a text file with one name per line. A final _H in the names does not matter")
    p.add_argument("--definition", choices=DEFINITIONS, default="relaxed", help="which limits decide that there is a bond (default relaxed); see above")
    p.add_argument("--dist-tol", type=float, default=0.4, metavar="A", help="added to the distance limits by the relaxed definition (default 0.4)")
    p.add_argument("--angle-tol", type=float, default=20, metavar="DEG", help="by which it widens the angle limits (default 20)")
    p.add_argument("--separate", action="store_true", help="do not take chemically equivalent atoms together")
    p.add_argument("--exclude", metavar="RANGES", help="residues whose bonds are left out, PyMOL style, e.g. A:190-206 for a tag")
    number = p.add_mutually_exclusive_group()
    number.add_argument("--start", metavar="N", help="number given to residue 1 of the files, for input ranges and all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does")
    number.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    p.add_argument("--distance", nargs=2, action="append", metavar=("ATOM", "ATOM"), help="also give the distance between two heavy atoms in all models, bonded or not, "
                   "e.g. --distance A:156:SG A:55:ND1; can be repeated")
    p.add_argument("--check", metavar="FOLDER", help="also compare the bonds with the lists that chimerax_addh_hbonds.py saved in this folder")
    add_options(p)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, os.cpu_count() or 1), help=f"processes (default: all cores, {MAX_THREADS} at most)")
    args = parse(p, argv, "hbonds")
    if bool(args.input) == bool(args.compare):
        p.error("give either models to analyse, or --compare and two output folders")
    if args.names and not args.compare:
        p.error("--names goes with --compare")
    if min(args.dist_tol, args.angle_tol) < 0:
        p.error("--dist-tol and --angle-tol cannot be negative")
    check_options(p, args)
    began = time.time()
    prepare(args)
    os.makedirs(args.out, exist_ok=True)
    for f in OUTPUTS:
        if os.path.exists(os.path.join(args.out, f)):
            os.remove(os.path.join(args.out, f))
    log.open(os.path.join(args.out, "run.log"))
    (compare if args.compare else analyse)(args, log)
    draw(args, "af3_ensemble_hbonds")
    print(f"\nResults in {args.out}/ ({time.time() - began:.0f} s)")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    with Log(argv) as log:
        run(argv, log)


if __name__ == "__main__":
    main()
