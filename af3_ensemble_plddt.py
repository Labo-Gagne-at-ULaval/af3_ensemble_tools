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
     is below 50, and the same for the side chain, where Gly is judged by its backbone. A single residue between two of these
     is added to the list. These are proposals: the program itself leaves out nothing.
  5. The 20% of the models that AlphaFold 3 ranks best, and the 20% that it ranks worst (--top-bottom): RMSF of the backbone (N, CA, C) of each
     residue, and mean pLDDT of the backbone. The rank is the one in the names that af3_ensemble_sort.py gives, or else comes from the
     ranking_score in filename_summary_confidences.json. Without either, or with fewer than 2 models in a group, this part is skipped.
     With --top-bottom 100, all the models are one group, and no rank is needed.
     For the RMSF, each group is superposed on the core, and each residue is compared with its mean position in that group.
     The core is found with all the models, as af3_ensemble_dedup.py --suggest rmsf does: superpose the backbones, drop the residue
     with the highest RMSF, and again, until all that are left are below --core-cutoff. Each chain has its own core, and is
     superposed by itself, so movements of a chain relative to the others do not count.

A pLDDT is the confidence of AlphaFold 3 in the position of an atom. It is not a measurement of its mobility.

Input : single-model .cif/.pdb files (folder or glob), or one multi-model .pdb.
        All models must hold the same protein heavy atoms in the same order.
Output: per_model_plddt.csv    one line per model
        per_residue_plddt.csv  one line per residue: mean, SD, median and MAD_scaled over the models
        top_bottom.csv         one line per residue: RMSF and mean backbone pLDDT of the best and worst ranked models, core or not
        report.json, run.log   settings, statistics of the ensemble, proposed --exclude, and all that the program printed
        --png, --svg, --pdf add plots: plddt_mean (mean and SD), plddt_median (median and MAD_scaled) and top_bottom. With several
        protein chains, each has its own: plddt_mean_A, plddt_mean_B, ... In the plot of the side chains, Gly has the value of its
        backbone, marked by an open circle.
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plots, and af3_ensemble_dedup.py, af3_ensemble_hbonds.py and af3_ensemble_plots.py in the same folder

Examples
  af3_ensemble_plddt.py models/ -o plddt_full
  af3_ensemble_plddt.py models/ -o plddt_full --start 30 --overwrite --png --title "Full ensemble"
  af3_ensemble_plddt.py models/ --only dedup_out/models -o plddt_reduced
"""
import argparse, copy, os, re, sys, time
from af3_ensemble_config import parse
from af3_ensemble_dedup import BACKBONE, FORMATS, Ensemble, Log, MAX_THREADS, json_paths, read_metrics, rmsf, rmsf_steps, superpose
from af3_ensemble_hbonds import find_models, plain, prepare, save_report, seed_of, write_csv
from af3_ensemble_plots import MAD_SCALE, PLOTS, add_options, check_options, draw
import numpy as np

PROGRAM = "af3_ensemble_plddt"
OUTPUTS = ["per_model_plddt.csv", "per_residue_plddt.csv", "top_bottom.csv", "report.json", "run.log"]
SETS = ["pLDDT", "backbone_pLDDT", "sidechain_pLDDT"]
STATISTICS = ["mean", "SD", "median", "MAD_scaled"]
LOW = 50  # pLDDT below which a residue is proposed for --exclude
RANKED = re.compile(r".+_(\d{3,})_s-?\d+-\d+(_rs-?\d+_ptm\d+_iptm(\d+|NA)_plddt\d+)?")  # a name given by af3_ensemble_sort.py


def outputs(folder):
    """The files of this program, with the plots that it made there: their names depend on the chains. top_bottom_20percent: from an
    earlier version, only to be cleared"""
    plot = re.compile(f"({'|'.join(PLOTS[PROGRAM])})(_[^.]+)?\\.({'|'.join(FORMATS)})")
    return OUTPUTS + ["top_bottom_20percent.csv"] + [f for f in (os.listdir(folder) if os.path.isdir(folder) else []) if plot.fullmatch(f)]


def statistics(v):
    """Mean, SD, median and MAD_scaled over the models, the first axis. No SD or MAD_scaled with a single model"""
    middle = np.median(v, axis=0)
    none = np.full(v.shape[1:], np.nan)
    return np.array([v.mean(0), v.std(0, ddof=1) if len(v) > 1 else none, middle, MAD_SCALE * np.median(np.abs(v - middle), axis=0) if len(v) > 1 else none])


def cell(v):
    return f"{v:.2f}" if v == v else ""


def ranking(ens, names):
    """The models from the best to the worst for AlphaFold 3, where that comes from, and the scores if they were used; None without a rank"""
    found = [RANKED.fullmatch(m) for m in names]
    if all(found):
        return np.argsort([int(m[1]) for m in found], kind="stable"), "the rank in their names", None
    score = np.array([read_metrics(json_paths(f)[1] or "")[0] for f in ens.files]) if not ens.blocks else np.array([np.nan])
    if np.isnan(score).any():
        return None
    return np.argsort(-score, kind="stable"), "ranking_score", score


def one_chain(ens, chain):
    """The same ensemble with this chain only, and the numbers of its residues in the whole"""
    at = np.array([k for k, r in enumerate(ens.res) if r[0] == chain])
    atoms = np.isin(ens.rid, at)
    part = copy.copy(ens)
    part.X, part.name, part.rid, part.res = ens.X[:, atoms], ens.name[atoms], ens.rid[atoms] - at[0], [ens.res[k] for k in at]
    return part, at


def top_bottom(args, ens, names, backbone, lows):
    """The RMSF and the backbone pLDDT of the best and worst ranked models. backbone: pLDDT, models x residues; lows: the residues
    proposed for --exclude, by the backbone and by the side chain. Writes the table, and returns what the report says of it"""
    n, percent = len(names), f"{args.top_bottom:g}"
    size, everything = int(n * args.top_bottom / 100 + .5), args.top_bottom == 100
    print("\nRMSF and backbone pLDDT of all the models:" if everything else f"\nBest and worst ranked {percent}% of the models:")
    ranked = (np.arange(n), None, None) if everything else ranking(ens, names)
    if size < 2 or ranked is None:
        print("  skipped: " + ("there are too few models" if size < 2 else "the models have no rank in their names, and not all have a ranking_score (from filename_summary_confidences.json)"))
        return None
    order, source, score = ranked
    groups = {"all": order} if everything else {"top": order[:size], "bottom": order[-size:]}
    if not everything:
        print(f"  {size} models each, by {source}" + (f"; {2 * size - n} models are in both groups" if 2 * size > n else ""))
    if score is not None:
        print(f"  ranking_score: top {score[order[0]]:g} to {score[order[size - 1]]:g}, bottom {score[order[-size]]:g} to {score[order[-1]]:g}")
        tied = [g for g, k in (("top", size), ("bottom", n - size)) if 0 < k < n and score[order[k - 1]] == score[order[k]]]
        if tied:
            print(f"  At the limit of the {' and '.join(tied)} group, several models have the same ranking_score; the order of the files decides")

    core, F = set(), {g: np.full(len(ens.res), np.nan) for g in groups}
    for chain in dict.fromkeys(r[0] for r in ens.res):
        part, at = one_chain(ens, chain)
        for mine, f in rmsf_steps(part, "backbone", args.core_cutoff):
            pass
        if len(mine) < 3 or f[mine].max() >= args.core_cutoff:
            print(f"  chain {chain}: no core found, so no RMSF; try a --core-cutoff above {args.core_cutoff:g}")
            continue
        core |= set(at[mine].tolist())
        for g, models in groups.items():
            F[g][at] = rmsf(part, superpose(part.X[models], part.atoms(mine, "backbone")), "backbone")
    if core:
        print(f"  core (N, CA, C; RMSF below {args.core_cutoff:g} A): {ens.ranges(core)}, {len(core)} residues")
    P = {g: backbone[models].mean(0) for g, models in groups.items()}
    inside = np.isin(np.arange(len(ens.res)), list(core))
    with_rmsf = ~np.isnan(next(iter(F.values())))
    print(f"  {'':<8} {'RMSF of the core':>17} {'of the rest':>12} {'backbone_pLDDT':>15}   (means over the residues)")
    for g in groups:
        mean = lambda keep: f"{F[g][keep].mean():.2f} A" if keep.any() else "-"
        print(f"  {g:<8} {mean(inside):>17} {mean(with_rmsf & ~inside):>12} {P[g].mean():>15.2f}")
    yes = lambda v: "yes" if v else "no"
    label = {g: "all_models" if everything else f"{g}_{percent}percent" for g in groups}
    write_csv(os.path.join(args.out, "top_bottom.csv"), ["chain", "number", "residue", f"core_{args.core_cutoff:g}A", *(f"exclude_{s}_below_{LOW}" for s in lows)]
              + [f"RMSF_backbone_{t}" for t in label.values()] + [f"mean_per_residue_backbone_pLDDT_{t}" for t in label.values()],
              [[*r, yes(i in core), *(yes(i in low) for low in lows.values()), *(f"{F[g][i]:.3f}" if with_rmsf[i] else "" for g in groups), *(cell(P[g][i]) for g in groups)]
               for i, r in enumerate(ens.res)])
    return {"percent": args.top_bottom, "n_models": size, "ranked_by": source, "core": ens.ranges(core) or None, "columns": label,
            "models": {g: [names[k] for k in models] for g, models in groups.items()}}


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

    proposed, lows = {}, {}
    print(f"\nResidues whose mean or median pLDDT is below {LOW}, to be given to the other programs (single residues between them added):")
    _, main, side = each
    for s, v in (("backbone", main), ("sidechain", np.where(np.isnan(side[0]), main, side))):  # Gly has no side chain: its backbone decides
        low = (v[0] < LOW) | (v[2] < LOW)
        chain = np.array([r[0] for r in ens.res])
        low[1:-1] |= low[:-2] & low[2:] & (chain[:-2] == chain[2:])  # a single residue between two of them
        low = np.where(low)[0]
        proposed[s], lows[s] = ens.ranges(low) or None, set(low.tolist())
        text = proposed[s] or ""
        print(f"  {s + ' (' + str(len(low)) + ')':<16} " + (f'--exclude "{text}"' if " " in text else f"--exclude {text}" if text else "none"))
    number = f"--start {args.start}" if args.start else f"--offset {args.offset}" if args.offset else ""
    if number and any(proposed.values()):
        print(f"These numbers are those of {number}: give it to the other programs too.")
    groups = top_bottom(args, ens, names, of_residue[1], lows)
    save_report(args.out, {"program": PROGRAM, "kind": "ensemble", "n_models": n, "n_seeds": len({s for s in map(seed_of, names) if s}),
                           "settings": {"core_cutoff": args.core_cutoff, "rmsf_max": args.rmsf_max, "exclude_below": LOW, "mad_scale": MAD_SCALE}, "residues": ens.res,
                           "statistics": {s: {q: round(float(t), 4) if t == t else None for q, t in zip(STATISTICS, v)} for s, v in zip(SETS, whole)},
                           "proposed_exclude": proposed, "top_bottom": groups})


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", nargs="+", help="folder, glob or files (.cif/.pdb), or one multi-model .pdb")
    p.add_argument("-o", "--out", default="plddt_out", help="output folder (default plddt_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder")
    p.add_argument("--only", metavar="WHAT", help="analyse only these models of the input: a folder that holds models of the same names, such as "
                   "dedup_out/models, or a text file with one name per line. A final _H in the names does not matter")
    p.add_argument("--top-bottom", type=float, default=20, metavar="PERCENT", help="size of the group of the best ranked models, and of that of the worst ranked ones, whose "
                   "RMSF and backbone pLDDT are given (default 20). 100: all the models, as one group")
    p.add_argument("--core-cutoff", type=float, default=0.5, metavar="A", help="how rigid the core must be, on which the models are superposed for the RMSF: the backbone "
                   "RMSF of each of its residues is below this (default 0.5). Higher: a larger core")
    p.add_argument("--rmsf-max", type=float, metavar="A", help="top of the RMSF axis of the top_bottom plot, so that several plots have the same one; higher values are cut. "
                   "Without it, the axis fits the values")
    number = p.add_mutually_exclusive_group()
    number.add_argument("--start", metavar="N", help="number given to residue 1 of the files, for all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does")
    number.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    add_options(p)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, os.cpu_count() or 1), help=f"processes (default: all cores, {MAX_THREADS} at most)")
    p.set_defaults(compare=None)  # what the shared functions expect
    args = parse(p, argv, "plddt")
    if not 0 < args.top_bottom <= 100:
        p.error("--top-bottom must be above 0, and 100 at most")
    if not args.core_cutoff > 0:
        p.error("--core-cutoff must be above 0 A")
    if args.rmsf_max is not None and not args.rmsf_max > 0:
        p.error("--rmsf-max must be above 0 A")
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
