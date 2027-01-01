#!/usr/bin/env python3
"""
Solvent accessible surface area (ASA) of each residue in an ensemble of AlphaFold 3 models of one protein, raw and relative.
Two ensembles analysed this way can then be compared.

Only heavy atoms are used, so the models can be read as AlphaFold 3 wrote them; hydrogens are ignored when there are any.

  1. Each model: the surface is that of Lee & Richards (J. Mol. Biol. 1971, 55, 379), computed as FreeSASA does by default
     (Mitternacht, F1000Research 2016, 5, 189): a probe of 1.4 A, 20 slices per atom, and the ProtOr radii (Tsai et al.,
     J. Mol. Biol. 1999, 290, 253), which allow for the hydrogens that are not there. FreeSASA itself is not needed.
     The surface is that of all the protein chains together. Ligands and ions are ignored, and so cover nothing.
  2. Relative ASA: the raw one as a percentage of the largest that the residue can have, the theoretical values of Tien et al.
     (PLoS ONE 2013, 8, e80635). It can exceed 100%, and is not capped. These values do not hold for the first and last residues
     of a chain, which are marked in the chain_end column.
  3. The ensemble: mean, SD, median, minimum and maximum of both over the models, and the percentage of models in which the
     residue is exposed, that is with a relative ASA above --exposed (25%).
     Frequencies describe what AlphaFold 3 samples, not thermodynamic populations.
  4. --compare: the difference between two analysed ensembles. When they share no model, a 95% interval is computed by
     resampling whole seeds (1000 times), as the models of one seed may not be independent. With many residues, about
     1 interval in 20 excludes 0 by chance alone.
     When they share models, as a reduced ensemble does with the full one, no interval is given: it would mean nothing.

Input : single-model .cif/.pdb files (folder or glob), or one multi-model .pdb.
        All models must hold the same protein heavy atoms in the same order.
Output: asa.csv            one line per residue: raw ASA (A2), relative ASA (%), percentage of models that expose it
        asa_per_model.csv  raw ASA, one line per model and one column per residue
        rsa_per_model.csv  the same for the relative ASA
        models.csv         the models, their seed, total ASA and number of exposed residues
        report.json, run.log   settings, and all that the program printed
        --compare writes compare_asa.csv, report.json and run.log
        --png, --svg, --pdf add plots: asa_relative, asa_raw, asa_variable (the residues that vary most); with --compare, compare_asa
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plots, and af3_ensemble_dedup.py, af3_ensemble_hbonds.py and af3_ensemble_plots.py in the same folder

Examples
  af3_ensemble_asa.py models/ -o asa_full
  af3_ensemble_asa.py models/ -o asa_full --overwrite --png --title "Full ensemble"
  af3_ensemble_asa.py models/ --only dedup_out/models -o asa_reduced
  af3_ensemble_asa.py --compare asa_full asa_reduced -o asa_compare
  af3_ensemble_asa.py models/ --start 25 --exclude A:190-206 -o asa_no_tag
"""
import argparse, os, sys, time
from af3_ensemble_config import parse
from af3_ensemble_dedup import BACKBONE, Ensemble, Log, MAX_THREADS, pmap
from af3_ensemble_hbonds import Comparison, find_models, percent, plain, prepare, read_csv, resample, save_report, seed_of, write_csv
from af3_ensemble_plots import add_options, check_options, draw, plot_files
import numpy as np
from scipy.spatial import cKDTree

PROGRAM = "af3_ensemble_asa"
OUTPUTS = ["asa.csv", "asa_per_model.csv", "rsa_per_model.csv", "models.csv", "compare_asa.csv", "report.json", "run.log"] + plot_files("af3_ensemble_asa")
RESIDUE = ["chain", "number", "residue"]
# largest ASA of a residue X in Gly-X-Gly, A2: Tien et al. 2013, Table 1, theoretical
MAX_ASA = {"ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLU": 223, "GLN": 225, "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201,
           "LYS": 236, "MET": 224, "PHE": 240, "PRO": 159, "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174, "MSE": 224}
# ProtOr radii, A: 1.88 for the carbons that carry no double bond, and those below
FLAT = {"C", ("ARG", "CZ"), ("ASN", "CG"), ("ASP", "CG"), ("GLN", "CD"), ("GLU", "CD"), ("HIS", "CG"), ("PHE", "CG"), ("TYR", "CG"), ("TYR", "CZ"),
        ("TRP", "CG"), ("TRP", "CD2"), ("TRP", "CE2")}  # no hydrogen: 1.61
AROMATIC_CH = {("HIS", "CD2"), ("HIS", "CE1"), ("TRP", "CD1"), ("TRP", "CE3"), ("TRP", "CZ2"), ("TRP", "CZ3"), ("TRP", "CH2"), ("PHE", "CZ"),
               *((r, a) for r in ("PHE", "TYR") for a in ("CD1", "CD2", "CE1", "CE2"))}  # 1.76
OXYGEN_H = {"OXT", "OG", "OG1", "OH", "OD2", "OE2"}  # with a hydrogen, or that could have one: 1.46; the others 1.42


def radius(res, atom):
    if atom[:2] == "SE":
        return 1.90
    if atom[0] == "C":
        return 1.61 if atom in FLAT or (res, atom) in FLAT else 1.76 if (res, atom) in AROMATIC_CH else 1.88
    return {"N": 1.64, "S": 1.77, "O": 1.46 if atom in OXYGEN_H else 1.42}[atom[0]]


def surface(x, R, slices):
    """ASA of each atom, by the method of Lee & Richards. R: radii with that of the probe added"""
    n = len(x)
    p, q = cKDTree(x).query_pairs(2 * R.max(), output_type="ndarray").T
    near = ((x[p] - x[q]) ** 2).sum(1) < (R[p] + R[q]) ** 2
    p, q = np.r_[p[near], q[near]], np.r_[q[near], p[near]]
    step = 2 * R / slices
    height = step[:, None] * (np.arange(slices) + .5) - R[:, None]      # of each slice, from the centre of its atom
    circle = np.sqrt(R[:, None] ** 2 - height ** 2)                     # its radius there
    away = x[q] - x[p]
    flat = np.hypot(away[:, 0], away[:, 1])
    other = R[q][:, None] ** 2 - (height[p] - away[:, 2:]) ** 2         # squared radius of the neighbour in the same slice
    k, s = np.nonzero(other > 0)
    other, mine, d, a = np.sqrt(other[k, s]), circle[p[k], s], flat[k], p[k] * slices + s
    free = np.ones(n * slices, bool)
    free[a[d + mine <= other]] = False                                  # all of the circle is within the neighbour
    cut = (d < mine + other) & (d + other > mine) & free[a]
    a, d, mine, other, k = a[cut], d[cut], mine[cut], other[cut], k[cut]
    half = np.arccos(np.clip((mine ** 2 + d ** 2 - other ** 2) / (2 * mine * d), -1, 1))
    first = (np.arctan2(away[k, 1], away[k, 0]) - half) % (2 * np.pi)
    last = first + 2 * half
    over = last > 2 * np.pi                                             # an arc that passes 0 is cut in two
    a, first, last = np.r_[a, a[over]], np.r_[first, np.zeros(over.sum())], np.r_[np.minimum(last, 2 * np.pi), last[over] - 2 * np.pi]
    order = np.lexsort((first, a)); a, first, last = a[order], first[order], last[order]
    # what the arcs leave uncovered; adding 10 x a keeps the circles apart, so that one running maximum serves them all
    new = np.r_[True, a[1:] != a[:-1]] if len(a) else np.zeros(0, bool)
    shift = np.cumsum(new) * 10.
    ends = np.maximum.accumulate(last + shift) - shift if len(a) else last
    gaps = np.where(new, first, first - np.r_[0, ends[:-1]]) if len(a) else first
    open_ = np.where(free, 2 * np.pi, 0.)
    if len(a):
        left = np.bincount(a, np.maximum(gaps, 0), n * slices)
        stop = np.r_[new[1:], True]
        left[a[stop]] += 2 * np.pi - ends[stop]
        open_[a[new]] = left[a[new]]
    return R * step * open_.reshape(n, slices).sum(1)


def in_name(value):
    return f"{value:g}"


def spread(v, places):
    sd = v.std(ddof=1) if len(v) > 1 else None
    return [f"{t:.{places}f}" if t is not None else "" for t in (v.mean(), sd, np.median(v), v.min(), v.max())]


def analyse(args, log):
    files = find_models(args.input, args.only)
    names = {os.path.splitext(os.path.basename(f))[0] for f in files}
    double = {f for f in files if os.path.splitext(f)[0].endswith("_H") and plain(os.path.splitext(os.path.basename(f))[0]) in names}
    if double:
        print(f"{len(double)} models are there with and without hydrogens; those without are used.")
        files = [f for f in files if f not in double]
    print("Reading the models ...", flush=True)
    ens = Ensemble(files, args.offset, args.threads, args.start)
    names = [plain(n) for n in ens.names]
    n = len(names)
    out = ens.parse(args.exclude) if args.exclude else set()
    kept = [i for i in range(len(ens.res)) if i not in out]
    if not kept:
        sys.exit("--exclude leaves no residue.")
    print(f"{n} models, {len(ens.res)} residues" + (f"; removed before the calculation: {ens.ranges(out)}" if out else ""))
    unknown = sorted({ens.res[i][2] for i in kept} - set(MAX_ASA))
    if unknown:
        print(f"No largest ASA is known for {', '.join(unknown)}: no relative ASA for these.")

    atoms = np.where(np.isin(ens.rid, kept))[0]
    at = {i: k for k, i in enumerate(kept)}
    row = np.array([at[r] for r in ens.rid[atoms]])
    R = np.array([radius(ens.res[r][2], a) for r, a in zip(ens.rid[atoms], ens.name[atoms])]) + args.probe
    main_chain = np.isin(ens.name[atoms], list(BACKBONE))

    def one(m):
        s = surface(ens.X[m][atoms], R, args.slices)
        return np.bincount(row, s, len(kept)), np.bincount(row, s * main_chain, len(kept))

    A, M = (np.array(v) for v in zip(*pmap(one, range(n), args.threads, 4)))
    top = np.array([MAX_ASA.get(ens.res[i][2], np.nan) for i in kept], float)
    S = 100 * A / top
    exposed = S > args.exposed
    plddt = ens.residue_plddt(np.arange(n), "heavy")
    linked = lambda i, j: j in at and ens.res[i][0] == ens.res[j][0]
    end = [not (linked(i, i - 1) and linked(i, i + 1)) for i in kept]
    limit = in_name(args.exposed)
    stats = lambda v: [f"{v}_{s}" for s in ("mean", "sd", "median", "min", "max")]
    rows = [[*ens.res[i], *spread(A[:, k], 1), *(spread(S[:, k], 1) if top[k] > 0 else [""] * 5), percent(exposed[:, k].sum(), n) if top[k] > 0 else "",
             f"{M[:, k].mean():.1f}", f"{(A - M)[:, k].mean():.1f}", in_name(top[k]) if top[k] > 0 else "", "yes" if end[k] else "no",
             f"{plddt[i]:.1f}" if plddt is not None else ""] for k, i in enumerate(kept)]
    write_csv(os.path.join(args.out, "asa.csv"), RESIDUE + stats("asa") + stats("rsa") + [f"percent_exposed_rsa{limit}", "asa_backbone_mean", "asa_sidechain_mean",
              "max_asa", "chain_end", "plddt"], rows)
    label = [":".join(ens.res[i]) for i in kept]
    for f, V in (("asa_per_model.csv", A), ("rsa_per_model.csv", S)):
        write_csv(os.path.join(args.out, f), ["model"] + label, ([m] + [f"{v:.2f}" if v == v else "" for v in V[k]] for k, m in enumerate(names)))
    seeds = [seed_of(m) for m in names]
    write_csv(os.path.join(args.out, "models.csv"), ["model", "seed", "total_asa", f"n_exposed_rsa{limit}"],
              [[m, s or "", f"{A[k].sum():.1f}", int(exposed[k].sum())] for k, (m, s) in enumerate(zip(names, seeds))])

    total, f = A.sum(1), exposed.mean(0)
    sd = lambda v: v.std(ddof=1) if n > 1 else 0
    print(f"\nTotal ASA: {total.mean():.0f} ± {sd(total):.0f} A2 (mean ± SD)")
    print(f"Exposed residues (relative ASA above {limit}%): {exposed.sum(1).mean():.1f} ± {sd(exposed.sum(1)):.1f} of {len(kept)} per model")
    print(f"{(f >= .9).sum()} residues are exposed in 90% of the models or more, {((f >= .1) & (f < .9)).sum()} in 10-90%, {(f < .1).sum()} in fewer than 10%")
    if n > 1:
        order = np.argsort(-np.nan_to_num(S.std(0)), kind="stable")[:10]
        print("Residues whose relative ASA varies most (%, mean ± SD, range):")
        for k in order:
            print(f"  {show(ens.res[kept[k]]):<10} {S[:, k].mean():5.1f} ± {S[:, k].std(ddof=1):.1f}, {S[:, k].min():.0f}-{S[:, k].max():.0f}")
    settings = {"probe": args.probe, "slices": args.slices, "exposed": args.exposed, "excluded": ens.ranges(out) if out else None}
    save_report(args.out, {"program": PROGRAM, "kind": "ensemble", "n_models": n, "n_seeds": len({s for s in seeds if s}), "settings": settings,
                           "residues": ens.res, "total_asa": float(total.mean()), "exposed_per_model": float(exposed.sum(1).mean())})


def show(res):
    return f"{res[0]}:{res[2]}{res[1]}"


def compare(args, log):
    both = Comparison(args, PROGRAM, [])
    both.explain()
    limit = both.ra["settings"]["exposed"]
    label = [":".join(r) for r in both.ra["residues"]]

    def load(folder, models, name):
        table = read_csv(os.path.join(folder, name))
        if [t["model"] for t in table] != [m["model"] for m in models]:
            sys.exit(f"{folder}: {name} and models.csv do not hold the same models.")
        columns = [c for c in label if c in table[0]]
        return columns, np.array([[float(t[c] or "nan") for t in table] for c in columns])  # residues x models

    (columns, Aa), (_, Ab) = (load(f, m, "asa_per_model.csv") for f, m in zip(args.compare, (both.ma, both.mb)))
    (_, Sa), (_, Sb) = (load(f, m, "rsa_per_model.csv") for f, m in zip(args.compare, (both.ma, both.mb)))
    header, cells = list(RESIDUE), [c.split(":") for c in columns]
    note = f"percent_exposed_rsa{in_name(limit)}"
    change = {}
    for what, a, b, sds in (("asa", Aa, Ab, True), ("rsa", Sa, Sb, True), (note, 100. * (Sa > limit), 100. * (Sb > limit), False)):
        a_, b_ = a.mean(1), b.mean(1)
        change[what] = a_, b_
        mean = "_mean" if sds else ""
        parts = [(f"{what}{mean}_{both.A}", a_, ""), (f"{what}{mean}_{both.B}", b_, ""), (f"{what}_difference", b_ - a_, "+")]
        if sds:
            parts += [(f"{what}_sd_{N}", v.std(1, ddof=1) if v.shape[1] > 1 else np.full(len(v), np.nan), "") for N, v in ((both.A, a), (both.B, b))]
        if both.interval:
            rng = np.random.default_rng(0)
            lo, hi = np.percentile((resample(both.mb, b, rng) - resample(both.ma, a, rng)) / 100, [2.5, 97.5], axis=1)
            parts += [(f"{what}_difference_low95", lo, "+"), (f"{what}_difference_high95", hi, "+")]
            if what == "rsa":
                clear = int(((lo > 0) | (hi < 0)).sum())
        for h, v, sign in parts:
            header.append(h)
            for c, t in zip(cells, v):
                c.append(f"{t:{sign}.1f}" if t == t else "")
    write_csv(os.path.join(args.out, "compare_asa.csv"), header, cells)
    a, b = change["rsa"]; d = np.nan_to_num(b - a)
    print(f"\nTotal ASA: {change['asa'][0].sum():.0f} -> {change['asa'][1].sum():.0f} A2")
    print(f"Mean absolute difference in relative ASA: {np.abs(d).mean():.1f} points; {(np.abs(d) >= 10).sum()} of {len(d)} residues differ by 10 points or more"
          + (f", {clear} have an interval that excludes 0" if both.interval else ""))
    print(f"Largest differences ({both.A} -> {both.B}, mean relative ASA, %):")
    for k in np.argsort(-np.abs(d), kind="stable")[:10]:
        print(f"  {show(cells[k]):<10} {a[k]:5.1f} -> {b[k]:5.1f}")
    both.save()


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", nargs="*", help="folder, glob or files (.cif/.pdb), or one multi-model .pdb")
    p.add_argument("-o", "--out", default="asa_out", help="output folder (default asa_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder")
    p.add_argument("--compare", nargs=2, metavar=("A", "B"), help="instead of analysing models: compare two output folders of this program")
    p.add_argument("--names", nargs=2, metavar=("A", "B"), help="with --compare, what to call the two ensembles (default: the names of the folders)")
    p.add_argument("--only", metavar="WHAT", help="analyse only these models of the input: a folder that holds models of the same names, such as "
                   "dedup_out/models, or a text file with one name per line. A final _H in the names does not matter")
    p.add_argument("--exposed", type=float, default=25, metavar="PERCENT", help="relative ASA above which a residue is exposed (default 25)")
    p.add_argument("--exclude", metavar="RANGES", help="residues removed before the calculation, PyMOL style, e.g. A:190-206 for a tag: the surface that they cover "
                   "counts as exposed. Without it, a disordered tag covers other residues in each model where it lies on them")
    p.add_argument("--probe", type=float, default=1.4, metavar="A", help="radius of the probe (default 1.4)")
    p.add_argument("--slices", type=int, default=20, metavar="N", help="slices per atom (default 20); more are slower and more exact")
    number = p.add_mutually_exclusive_group()
    number.add_argument("--start", metavar="N", help="number given to residue 1 of the files, for input ranges and all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does")
    number.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    add_options(p)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, os.cpu_count() or 1), help=f"processes (default: all cores, {MAX_THREADS} at most)")
    args = parse(p, argv, "asa")
    if bool(args.input) == bool(args.compare):
        p.error("give either models to analyse, or --compare and two output folders")
    if args.names and not args.compare:
        p.error("--names goes with --compare")
    if not 0 <= args.probe <= 10 or not 5 <= args.slices <= 1000:
        p.error("--probe must be 0 to 10 A, and --slices 5 to 1000")
    if args.exposed < 0:
        p.error("--exposed cannot be negative")
    check_options(p, args)
    began = time.time()
    prepare(args, PROGRAM, OUTPUTS)
    os.makedirs(args.out, exist_ok=True)
    for f in OUTPUTS:
        if os.path.exists(os.path.join(args.out, f)):
            os.remove(os.path.join(args.out, f))
    log.open(os.path.join(args.out, "run.log"))
    (compare if args.compare else analyse)(args, log)
    draw(args, "af3_ensemble_asa")
    print(f"\nResults in {args.out}/ ({time.time() - began:.0f} s)")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    with Log(argv) as log:
        run(argv, log)


if __name__ == "__main__":
    main()
