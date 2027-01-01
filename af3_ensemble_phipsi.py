#!/usr/bin/env python3
"""
Backbone angles phi and psi of each residue in an ensemble of AlphaFold 3 models of one protein, with circular statistics.
Two ensembles analysed this way can then be compared.

  1. Each model: phi and psi, computed by the function of af3_ensemble_dedup.py. phi does not exist for the first residue of a
     chain, nor psi for the last.
  2. The ensemble: angles go round, so that 179 and -179 are 2 degrees apart. Their mean is therefore the direction of the
     summed unit vectors, and their SD is sqrt(-2 ln R), R being the length of the mean vector (Mardia & Jupp, Directional
     Statistics, 2000), as in scipy.stats.circmean and circstd. The range is that of the smallest arc that holds all models.
     A mean says little when a residue has two conformations: see the regions.
  3. Entropy: how widely the angles are spread, whatever the number of conformations, which mean and SD do not show. It is the
     Shannon entropy, -sum p ln p, of a histogram with bins of --entropy-bin (15 degrees, 24 bins for the full turn), for phi,
     for psi, and for the two together (phipsi, 24 x 24 bins). It has no unit (nats); multiply by R for J/mol/K.
       0            all models in the same bin        ln 2 = 0.69   two conformations, equally frequent
       ln 24 = 3.18 spread over the full turn         2 ln 24 = 6.36 the same for phi and psi together
     A few models find fewer of the bins than many do, which lowers the entropy: (occupied bins - 1) / 2N is added for that
     (Miller-Madow). And a residue that sits on the edge of a bin would seem to have two conformations, so the entropy is the
     mean over 5 positions of the bins, 5 x 5 for the two angles together. Compare values of the same bin width only.
  4. Regions of the Ramachandran plot: the percentage of models in each of the four regions of the ABEGO classification
     (Wintjens et al., J. Mol. Biol. 1996, 255, 235), with the limits used in Rosetta. They cover the whole plot:
       A  phi < 0,  psi from -75 to 50     right-handed helix
       B  phi < 0,  all other psi          extended: beta strand, polyproline II
       G  phi >= 0, psi from -100 to 100   left-handed helix
       E  phi >= 0, all other psi          extended, mostly glycine
     A residue near a limit can change region with a small move, so look at the SD too.
     The fifth class of ABEGO, a cis peptide bond, is given apart: percent_cis is the percentage of models in which the bond
     before the residue is cis (omega within 90 degrees of 0).
     Frequencies describe what AlphaFold 3 samples, not thermodynamic populations.
  5. --compare: the shift of the mean phi and psi (the shorter way round), the difference in entropy, and region_change, the percentage of the models that
     would have to change region for the two ensembles to agree. When they share no model, a 95% interval of each shift is
     computed by resampling whole seeds (1000 times), as the models of one seed may not be independent. With many residues,
     about 1 interval in 20 excludes 0 by chance alone.
     No interval is given for the entropy, which resampling itself would lower.
     When they share models, as a reduced ensemble does with the full one, no interval is given: it would mean nothing.

Input : single-model .cif/.pdb files (folder or glob), or one multi-model .pdb, with or without hydrogens.
        All models must hold the same protein heavy atoms in the same order. Ligands and ions are ignored.
Output: phipsi.csv         one line per residue: mean, SD, range and entropy of phi and psi, and percentage of models in each region
        phi_per_model.csv, psi_per_model.csv   each angle, one line per model and one column per residue
        models.csv         the models, their seed and their number of residues in each region
        report.json, run.log   settings, and all that the program printed
        --compare writes compare_phipsi.csv, report.json and run.log
        --png, --svg, --pdf add plots: phipsi_entropy, ramachandran, ramachandran_variable (the residues that vary most),
        phipsi_map (each angle along the sequence), phipsi_regions; with --compare, compare_phipsi and compare_ramachandran
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plots, and af3_ensemble_dedup.py, af3_ensemble_hbonds.py and af3_ensemble_plots.py in the same folder

Examples
  af3_ensemble_phipsi.py models/ -o pp_full
  af3_ensemble_phipsi.py models/ -o pp_full --overwrite --png --title "Full ensemble"
  af3_ensemble_phipsi.py models/ --only dedup_out/models -o pp_reduced
  af3_ensemble_phipsi.py --compare pp_full pp_reduced -o pp_compare
  af3_ensemble_phipsi.py models/ --start 25 --exclude A:190-206 -o pp_full
"""
import argparse, os, sys, time
from af3_ensemble_config import parse
from af3_ensemble_dedup import Ensemble, Log, MAX_THREADS, dihedral, phipsi
from af3_ensemble_hbonds import Comparison, find_models, percent, plain, prepare, read_csv, resample, save_report, seed_of, write_csv
from af3_ensemble_plots import add_options, check_options, draw, plot_files
import numpy as np

PROGRAM = "af3_ensemble_phipsi"
OUTPUTS = ["phipsi.csv", "phi_per_model.csv", "psi_per_model.csv", "models.csv", "compare_phipsi.csv", "report.json", "run.log"] + plot_files("af3_ensemble_phipsi")
RESIDUE = ["chain", "number", "residue"]
REGIONS = "ABGE"


def regions(phi, psi):
    """0-3 for A, B, G, E; -1 where an angle does not exist"""
    left = phi < 0
    middle = np.where(left, (psi >= -75) & (psi < 50), (psi >= -100) & (psi < 100))
    return np.where(np.isnan(phi) | np.isnan(psi), -1, np.where(left, np.where(middle, 0, 1), np.where(middle, 2, 3)))


def wrap(d):
    """An angle, or a difference of angles, between -180 and 180"""
    return (d + 180) % 360 - 180


def circular(v):
    """Mean and SD of angles in degrees, models along the first axis"""
    c, s = np.cos(np.radians(v)).mean(0), np.sin(np.radians(v)).mean(0)
    R = np.clip(np.hypot(c, s), 1e-12, 1)
    return np.degrees(np.arctan2(s, c)), np.degrees(np.sqrt(-2 * np.log(R)))


def arc(v):
    """Width of the smallest arc that holds all the angles"""
    v = np.sort(v % 360, axis=0)
    return 360 - np.diff(np.concatenate([v, v[:1] + 360]), axis=0).max(0)


def entropy(angles, width, positions=5):
    """Shannon entropy (nats) of the histogram of one angle, or of several together (list of arrays, models x residues), for each residue"""
    n, count = angles[0].shape
    bins, step = round(360 / width), width / positions
    # the bin of each angle, for each position of the bins
    at = [[((v + 180 + k * step) % 360 // width).astype(int) % bins for k in range(positions)] for v in [np.nan_to_num(v) for v in angles]]
    total = np.zeros(count)
    grids = [(k,) for k in range(positions)] if len(angles) == 1 else [(k, q) for k in range(positions) for q in range(positions)]
    cells = bins ** len(angles)
    for grid in grids:
        code = at[0][grid[0]] if len(angles) == 1 else at[0][grid[0]] * bins + at[1][grid[1]]
        h = np.bincount((code + np.arange(count) * cells).ravel(), minlength=count * cells).reshape(count, cells) / n
        total += -(h * np.log(np.where(h > 0, h, 1))).sum(1) + ((h > 0).sum(1) - 1) / (2 * n)
    total = np.minimum(total / len(grids), np.log(cells))
    return np.where(np.isnan(np.sum(angles, axis=0)).any(0), np.nan, total)


def entropies(phi, psi, width):
    return {"phi": entropy([phi], width), "psi": entropy([psi], width), "phipsi": entropy([phi, psi], width)}


def cis_bonds(ens):
    """True where the peptide bond before the residue is cis; models x residues"""
    CA, C, N = ens.atom("CA"), ens.atom("C"), ens.atom("N")
    out = np.zeros((len(ens.X), len(ens.res)), bool)
    for i in range(1, len(ens.res)):
        if ens.res[i - 1][0] == ens.res[i][0]:
            out[:, i] = np.abs(dihedral(*(ens.X[:, k] for k in (CA[i - 1], C[i - 1], N[i], CA[i])))) < 90
    return out


def number(v, places=1, sign=""):
    return f"{v:{sign}.{places}f}" if v == v else ""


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
    print(f"{n} models, {len(ens.res)} residues" + (f"; excluded: {ens.ranges(out)}" if out else ""))

    angles = phipsi(ens)[:, kept]
    phi, psi = angles[..., 0], angles[..., 1]
    where = regions(phi, psi)
    cis = cis_bonds(ens)[:, kept]
    share = np.array([(where == q).mean(0) for q in range(4)]) * 100            # regions x residues
    defined = (where >= 0).all(0)
    plddt = ens.residue_plddt(np.arange(n), "heavy")
    stats = [(*circular(v), arc(v)) for v in (phi, psi)]
    spread = entropies(phi, psi, args.entropy_bin)
    unit = f"entropy_{args.entropy_bin:g}deg"
    rows = []
    for k, i in enumerate(kept):
        row = [*ens.res[i]]
        for mean, sd, width in stats:
            row += [number(mean[k]), number(sd[k]) if n > 1 else "", number(width[k])]
        row += [number(v[k], 2) for v in spread.values()]
        row += [REGIONS[share[:, k].argmax()]] + [f"{v:.1f}" for v in share[:, k]] if defined[k] else [""] * 5
        rows.append(row + [percent(cis[:, k].sum(), n) if i and ens.res[i - 1][0] == ens.res[i][0] else "", f"{plddt[i]:.1f}" if plddt is not None else ""])
    write_csv(os.path.join(args.out, "phipsi.csv"), RESIDUE + [f"{a}_{s}" for a in ("phi", "psi") for s in ("mean", "sd", "range")] + [f"{a}_{unit}" for a in spread] + ["main_region"]
              + [f"percent_{q}" for q in REGIONS] + ["percent_cis", "plddt"], rows)
    label = [":".join(ens.res[i]) for i in kept]
    for f, V in (("phi_per_model.csv", phi), ("psi_per_model.csv", psi)):
        write_csv(os.path.join(args.out, f), ["model"] + label, ([m] + [number(v, 3) for v in V[k]] for k, m in enumerate(names)))
    seeds = [seed_of(m) for m in names]
    write_csv(os.path.join(args.out, "models.csv"), ["model", "seed"] + [f"n_{q}" for q in REGIONS] + ["n_cis"],
              [[m, s or "", *(int((where[k] == q).sum()) for q in range(4)), int(cis[k].sum())] for k, (m, s) in enumerate(zip(names, seeds))])

    several = defined & (share.max(0) < 90)
    counts = [(where == q).sum(1).mean() for q in range(4)]
    print("\nResidues per model in each region: " + ", ".join(f"{q} {c:.1f}" for q, c in zip(REGIONS, counts)))
    print(f"{several.sum()} of {defined.sum()} residues have less than 90% of the models in one region" + (f": {ens.ranges([kept[k] for k in np.where(several)[0]])}" if several.any() else ""))
    often = np.where(cis.any(0))[0]
    if len(often):
        print("Cis peptide bond before: " + ", ".join(f"{show(ens.res[kept[k]])} ({percent(cis[:, k].sum(), n)}%)" for k in often))
    if n > 1:
        most = np.fmax(stats[0][1], stats[1][1])
        print("Residues whose angles vary most (circular mean ± SD, entropy of phi and psi together, % of the models in A/B/G/E):")
        for k in np.argsort(-most, kind="stable")[:10]:
            print(f"  {show(ens.res[kept[k]]):<10} phi {number(stats[0][0][k], 0) or '-':>4} ± {number(stats[0][1][k], 0) or '-':<4} psi {number(stats[1][0][k], 0) or '-':>4} ± {number(stats[1][1][k], 0) or '-':<4}"
                  + (f"  {spread['phipsi'][k]:.2f}  " + "/".join(f"{v:.0f}" for v in share[:, k]) if defined[k] else ""))
    settings = {"regions": "ABEGO", "entropy_bin": args.entropy_bin, "excluded": ens.ranges(out) if out else None}
    save_report(args.out, {"program": PROGRAM, "kind": "ensemble", "n_models": n, "n_seeds": len({s for s in seeds if s}), "settings": settings,
                           "residues": ens.res, "residues_per_region": dict(zip(REGIONS, map(float, counts)))})


def show(res):
    return f"{res[0]}:{res[2]}{res[1]}"


def compare(args, log):
    both = Comparison(args, PROGRAM, [])
    both.explain()
    label = [":".join(r) for r in both.ra["residues"]]
    models = both.ma, both.mb

    def load(name):
        out = []
        for folder, m in zip(args.compare, models):
            table = read_csv(os.path.join(folder, name))
            if [t["model"] for t in table] != [t["model"] for t in m]:
                sys.exit(f"{folder}: {name} and models.csv do not hold the same models.")
            columns = [c for c in label if c in table[0]]
            out.append(np.array([[float(t[c] or "nan") for c in columns] for t in table]))  # models x residues
        return columns, out

    header, shifts, clear = list(RESIDUE), [], None
    columns, phi = load("phi_per_model.csv")
    _, psi = load("psi_per_model.csv")
    cells = [c.split(":") for c in columns]

    def add(name, values, sign="", places=1):
        header.append(name)
        for c, v in zip(cells, values):
            c.append(number(v, places, sign))

    for what, pair in (("phi", phi), ("psi", psi)):
        (ma, sa), (mb, sb) = (circular(v) for v in pair)
        shift = wrap(mb - ma); shifts.append(np.abs(np.nan_to_num(shift)))
        for name, v, sign in ((f"{what}_mean_{both.A}", ma, ""), (f"{what}_mean_{both.B}", mb, ""), (f"{what}_shift", shift, "+"),
                              (f"{what}_sd_{both.A}", sa if len(pair[0]) > 1 else sa * np.nan, ""), (f"{what}_sd_{both.B}", sb if len(pair[1]) > 1 else sb * np.nan, "")):
            add(name, v, sign)
        if both.interval:
            rng, means = np.random.default_rng(0), []
            for m, v in zip(models, pair):
                state = rng.bit_generator.state                                  # the same seeds for the two sums of an ensemble
                c = resample(m, np.cos(np.radians(v)).T, rng); rng.bit_generator.state = state
                means.append(np.degrees(np.arctan2(resample(m, np.sin(np.radians(v)).T, rng), c)))
            lo, hi = shift + np.percentile(wrap(means[1] - means[0] - shift[:, None]), [2.5, 97.5], axis=1)
            add(f"{what}_shift_low95", lo, "+"); add(f"{what}_shift_high95", hi, "+")
            out = (lo > 0) | (hi < 0)
            clear = out if clear is None else clear | out
    width = both.ra["settings"]["entropy_bin"]
    ea, eb = (entropies(a, b, width) for a, b in zip(phi, psi))
    for what in ea:
        name = f"{what}_entropy_{width:g}deg"
        add(f"{name}_{both.A}", ea[what], places=2); add(f"{name}_{both.B}", eb[what], places=2); add(f"{name}_difference", eb[what] - ea[what], "+", 2)
    states = [regions(a, b) for a, b in zip(phi, psi)]
    share = [np.array([np.where((w >= 0).all(0), 100 * (w == q).mean(0), np.nan) for q in range(4)]) for w in states]
    change = np.abs(share[1] - share[0]).sum(0) / 2
    for q, name in enumerate(REGIONS):
        add(f"percent_{name}_{both.A}", share[0][q]); add(f"percent_{name}_{both.B}", share[1][q])
    add("region_change", change)
    write_csv(os.path.join(args.out, "compare_phipsi.csv"), header, cells)

    moved = np.maximum(*shifts)
    print(f"\nMean phi or psi shifted by 20 degrees or more: {(moved >= 20).sum()} of {len(moved)} residues"
          + (f"; {clear.sum()} residues have an interval of phi or psi that excludes 0" if both.interval else ""))
    print(f"20% of the models or more in another region: {(np.nan_to_num(change) >= 20).sum()} residues")
    more = np.nan_to_num(eb["phipsi"] - ea["phipsi"])
    print(f"Entropy of phi and psi together ({width:g} degree bins), mean over the residues: {np.nanmean(ea['phipsi']):.2f} -> {np.nanmean(eb['phipsi']):.2f}")
    print(f"Largest changes of entropy ({both.A} -> {both.B}):")
    for k in np.argsort(-np.abs(more), kind="stable")[:10]:
        print(f"  {show(cells[k]):<10} {ea['phipsi'][k]:.2f} -> {eb['phipsi'][k]:.2f}")
    print(f"Largest changes of region ({both.A} -> {both.B}, % of the models in A/B/G/E):")
    text = lambda v: "/".join(f"{x:.0f}" for x in v)
    for k in np.argsort(-np.nan_to_num(change), kind="stable")[:10]:
        if change[k] > 0:
            print(f"  {show(cells[k]):<10} {text(share[0][:, k]):>12} -> {text(share[1][:, k])}")
    both.save()


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", nargs="*", help="folder, glob or files (.cif/.pdb), or one multi-model .pdb")
    p.add_argument("-o", "--out", default="phipsi_out", help="output folder (default phipsi_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder")
    p.add_argument("--compare", nargs=2, metavar=("A", "B"), help="instead of analysing models: compare two output folders of this program")
    p.add_argument("--names", nargs=2, metavar=("A", "B"), help="with --compare, what to call the two ensembles (default: the names of the folders)")
    p.add_argument("--only", metavar="WHAT", help="analyse only these models of the input: a folder that holds models of the same names, such as "
                   "dedup_out/models, or a text file with one name per line. A final _H in the names does not matter")
    p.add_argument("--exclude", metavar="RANGES", help="residues left out of the results, PyMOL style, e.g. A:190-206 for a tag")
    p.add_argument("--entropy-bin", type=float, default=15, metavar="DEG", help="width of the bins of the entropy (default 15); 360 must be a multiple of it")
    renumber = p.add_mutually_exclusive_group()
    renumber.add_argument("--start", metavar="N", help="number given to residue 1 of the files, for input ranges and all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does")
    renumber.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    add_options(p)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, os.cpu_count() or 1), help=f"processes (default: all cores, {MAX_THREADS} at most)")
    args = parse(p, argv, "phipsi")
    if bool(args.input) == bool(args.compare):
        p.error("give either models to analyse, or --compare and two output folders")
    if args.names and not args.compare:
        p.error("--names goes with --compare")
    if not 1 <= args.entropy_bin <= 180 or abs(360 / args.entropy_bin - round(360 / args.entropy_bin)) > 1e-6:
        p.error("--entropy-bin must divide 360 exactly, and be from 1 to 180")
    check_options(p, args)
    began = time.time()
    prepare(args, PROGRAM, OUTPUTS)
    os.makedirs(args.out, exist_ok=True)
    for f in OUTPUTS:
        if os.path.exists(os.path.join(args.out, f)):
            os.remove(os.path.join(args.out, f))
    log.open(os.path.join(args.out, "run.log"))
    (compare if args.compare else analyse)(args, log)
    draw(args, "af3_ensemble_phipsi")
    print(f"\nResults in {args.out}/ ({time.time() - began:.0f} s)")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    with Log(argv) as log:
        run(argv, log)


if __name__ == "__main__":
    main()
