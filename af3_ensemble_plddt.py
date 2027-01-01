#!/usr/bin/env python3
"""
pLDDT of an ensemble of AlphaFold 3 models: of each model and of each residue, over all atoms, the backbone and the side chains.

AlphaFold 3 writes the pLDDT of each atom in the B-factor column of its models, from 0 to 100. Only the heavy atoms of proteins are
used: ligands, ions and hydrogens are ignored. Each value is given for three sets of atoms:

  pLDDT            all heavy atoms
  backbone_pLDDT   N, CA and C
  sidechain_pLDDT  all heavy atoms except N, CA, C and O (and OXT, the second O at the end of a chain). Gly has none, and so no value

  1. Each model: model_pLDDT, model_backbone_pLDDT and model_sidechain_pLDDT are the averages over these atoms of the whole model.
     Each atom counts once, so a large residue counts more than a small one.
  2. Each residue of each model: per_residue_pLDDT, ... are the averages over these atoms of the residue.
  3. The ensemble: mean with SD (n - 1), and median with MAD_scaled, of both over the models. MAD_scaled is the median absolute
     deviation x 1.4826, which equals the SD when the values are normally distributed.
  4. Two lists of residues, ready to be given to --exclude of the other programs: those whose mean or median pLDDT of the backbone
     is below 50, and the same for the side chain, where Gly is judged by its backbone. These are proposals: the program itself
     leaves out nothing.

A pLDDT is the confidence of AlphaFold 3 in the position of an atom. It is not a measurement of its mobility.

Input : single-model .cif/.pdb files (folder or glob), or one multi-model .pdb.
        All models must hold the same protein heavy atoms in the same order.
Output: per_model_plddt.csv    one line per model
        per_residue_plddt.csv  one line per residue: mean, SD, median and MAD_scaled over the models
        report.json, run.log   settings, statistics of the ensemble, proposed --exclude, and all that the program printed
        --png, --svg, --pdf add two pages of plots: plddt_mean (mean and SD) and plddt_median (median and MAD_scaled). With several
        protein chains, each has its own: plddt_mean_A, plddt_mean_B, ... In the plot of the side chains, Gly has the value of its
        backbone, marked by an open circle.
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plots, and af3_ensemble_dedup.py, af3_ensemble_hbonds.py and af3_ensemble_plots.py in the same folder

Examples
  af3_ensemble_plddt.py models/ -o plddt_full
  af3_ensemble_plddt.py models/ -o plddt_full --start 30 --overwrite --png --title "Full ensemble"
  af3_ensemble_plddt.py models/ --only dedup_out/models -o plddt_reduced
"""
import argparse, os, re, sys, time
from af3_ensemble_config import parse
from af3_ensemble_dedup import BACKBONE, FORMATS, Ensemble, Log, MAX_THREADS
from af3_ensemble_hbonds import find_models, plain, prepare, save_report, seed_of, write_csv
from af3_ensemble_plots import MAD_SCALE, PLOTS, add_options, check_options, draw
import numpy as np

PROGRAM = "af3_ensemble_plddt"
OUTPUTS = ["per_model_plddt.csv", "per_residue_plddt.csv", "report.json", "run.log"]
SETS = ["pLDDT", "backbone_pLDDT", "sidechain_pLDDT"]
STATISTICS = ["mean", "SD", "median", "MAD_scaled"]
LOW = 50  # pLDDT below which a residue is proposed for --exclude


def outputs(folder):
    """The files of this program, with the plots that it made there: their names depend on the chains"""
    plot = re.compile(f"({'|'.join(PLOTS[PROGRAM])})(_[^.]+)?\\.({'|'.join(FORMATS)})")
    return OUTPUTS + [f for f in (os.listdir(folder) if os.path.isdir(folder) else []) if plot.fullmatch(f)]


def statistics(v):
    """Mean, SD, median and MAD_scaled over the models, the first axis. No SD or MAD_scaled with a single model"""
    middle = np.median(v, axis=0)
    none = np.full(v.shape[1:], np.nan)
    return np.array([v.mean(0), v.std(0, ddof=1) if len(v) > 1 else none, middle, MAD_SCALE * np.median(np.abs(v - middle), axis=0) if len(v) > 1 else none])


def cell(v):
    return f"{v:.2f}" if v == v else ""


def analyse(args):
    files = find_models(args.input, args.only)
    names = {os.path.splitext(os.path.basename(f))[0] for f in files}
    double = {f for f in files if os.path.splitext(f)[0].endswith("_H") and plain(os.path.splitext(os.path.basename(f))[0]) in names}
    if double:
        print(f"{len(double)} models are there with and without hydrogens; those without are used.")
        files = [f for f in files if f not in double]
    print("Reading the models ...", flush=True)
    ens = Ensemble(files, args.offset, args.threads, args.start)
    if not ens.has_plddt() or np.isnan(ens.B).any():
        sys.exit("The B-factors of these models are not pLDDT values: some are missing, all are equal, or some are outside 0-100.")
    names = [plain(n) for n in ens.names]
    n, n_res = len(names), len(ens.res)
    print(f"{n} models, {n_res} residues")

    used = [np.ones(len(ens.name), bool), np.isin(ens.name, ["N", "CA", "C"]), ~np.isin(ens.name, list(BACKBONE))]
    of_model, of_residue = [], []
    for mask in used:
        B, rid = ens.B[:, mask], ens.rid[mask]
        atoms = np.bincount(rid, minlength=n_res)
        total = np.zeros((n, n_res))
        np.add.at(total.T, rid, B.T)
        of_model.append(B.mean(1) if mask.any() else np.full(n, np.nan))
        of_residue.append(np.where(atoms, total / np.maximum(atoms, 1), np.nan))
    whole = [statistics(v) for v in of_model]
    each = [statistics(v) for v in of_residue]  # statistics x residues

    write_csv(os.path.join(args.out, "per_model_plddt.csv"), ["model"] + [f"model_{s}" for s in SETS],
              [[m, *(cell(v[k]) for v in of_model)] for k, m in enumerate(names)])
    write_csv(os.path.join(args.out, "per_residue_plddt.csv"), ["chain", "number", "residue"] + [f"{q}_per_residue_{s}" for s in SETS for q in STATISTICS],
              [[*r, *(cell(t) for v in each for t in v[:, i])] for i, r in enumerate(ens.res)])

    print(f"\nOver the {n} model{'s' if n > 1 else ''}:")
    print(f"  {'':<16} {'mean':>6} ± {'SD':<5}  {'median':>6} ± MAD_scaled")
    for s, v in zip(SETS, whole):
        mean, sd, middle, mad = (cell(t) or "-" for t in v)
        print(f"  {s:<16} {mean:>6} ± {sd:<5}  {middle:>6} ± {mad}")

    proposed = {}
    print(f"\nResidues whose mean or median pLDDT is below {LOW}, to be given to the other programs:")
    _, main, side = each
    for s, v in (("backbone", main), ("sidechain", np.where(np.isnan(side[0]), main, side))):  # Gly has no side chain: its backbone decides
        low = np.where((v[0] < LOW) | (v[2] < LOW))[0]
        proposed[s] = ens.ranges(low) or None
        text = proposed[s] or ""
        print(f"  {s + ' (' + str(len(low)) + ')':<16} " + (f'--exclude "{text}"' if " " in text else f"--exclude {text}" if text else "none"))
    number = f"--start {args.start}" if args.start else f"--offset {args.offset}" if args.offset else ""
    if number and any(proposed.values()):
        print(f"These numbers are those of {number}: give it to the other programs too.")
    save_report(args.out, {"program": PROGRAM, "kind": "ensemble", "n_models": n, "n_seeds": len({s for s in map(seed_of, names) if s}),
                           "settings": {"exclude_below": LOW, "mad_scale": MAD_SCALE}, "residues": ens.res,
                           "statistics": {s: {q: round(float(t), 4) if t == t else None for q, t in zip(STATISTICS, v)} for s, v in zip(SETS, whole)},
                           "proposed_exclude": proposed})


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", nargs="+", help="folder, glob or files (.cif/.pdb), or one multi-model .pdb")
    p.add_argument("-o", "--out", default="plddt_out", help="output folder (default plddt_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder")
    p.add_argument("--only", metavar="WHAT", help="analyse only these models of the input: a folder that holds models of the same names, such as "
                   "dedup_out/models, or a text file with one name per line. A final _H in the names does not matter")
    number = p.add_mutually_exclusive_group()
    number.add_argument("--start", metavar="N", help="number given to residue 1 of the files, for all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does")
    number.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    add_options(p)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, os.cpu_count() or 1), help=f"processes (default: all cores, {MAX_THREADS} at most)")
    p.set_defaults(compare=None)  # what the shared functions expect
    args = parse(p, argv, "plddt")
    check_options(p, args)
    began = time.time()
    known = outputs(args.out)
    prepare(args, PROGRAM, known)
    os.makedirs(args.out, exist_ok=True)
    for f in known:
        if os.path.exists(os.path.join(args.out, f)):
            os.remove(os.path.join(args.out, f))
    log.open(os.path.join(args.out, "run.log"))
    analyse(args)
    draw(args, PROGRAM)
    print(f"\nResults in {args.out}/ ({time.time() - began:.0f} s)")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    with Log(argv) as log:
        run(argv, log)


if __name__ == "__main__":
    main()
