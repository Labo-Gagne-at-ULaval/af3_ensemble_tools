#!/usr/bin/env python3
"""
Salt bridges and hydrophobic interactions of an ensemble of AlphaFold 3 models of one protein, and how often each one forms.
Two ensembles analysed this way can then be compared.

Distances are between heavy atoms, so the models can be read as AlphaFold 3 wrote them. When there are hydrogens, they only tell
which His are charged.

  1. Each model: two residues interact when the shortest distance between the atoms below is no longer than the cutoff.
       salt bridge   a side-chain O of Asp or Glu, and N of Lys (NZ) or Arg (NE, NH1, NH2); --salt-cutoff, 4.0 A
                     (Barlow & Thornton, J. Mol. Biol. 1983, 168, 867)
       hydrophobic   side-chain C or S atoms of two of Ala, Val, Leu, Ile, Met, Phe, Trp, Pro and Tyr; --hydrophobic-cutoff, 5.0 A
                     (as in the PIC server: Tina et al., Nucleic Acids Res. 2007, 35, W473). Residues next to each other in the
                     sequence are left out; see --separation
     AlphaFold 3 does not say if a His is charged, so in its models His is not counted. In models with hydrogens, a His that
     carries one on both ring nitrogens (ND1 and NE2) is charged, and counts in each model where this is so. --his counts all
     His, whatever their hydrogens. The charges of the two ends of the chain are not counted.
  2. The ensemble: an interaction is counted once per model and pair of residues, whatever the atoms, and its frequency is the
     percentage of models that have it. The frequency at a second cutoff is given beside, to show how much it depends on the
     choice: 6.0 A for salt bridges (PIC) and 4.0 A for hydrophobic interactions (PLIP).
     The names of the columns carry the cutoff they were computed with, e.g. n_models_4.0A, percent_4.0A and percent_6.0A.
     Frequencies describe what AlphaFold 3 samples, not thermodynamic populations.
  3. --compare: the difference between the frequencies of two analysed ensembles. When they share no model, a 95%
     interval is computed by resampling whole seeds (1000 times), as the models of one seed may not be independent.
     With many interactions, about 1 interval in 20 excludes 0 by chance alone.
     When they share models, as a reduced ensemble does with the full one, no interval is given: it would mean nothing.

Input : single-model .cif/.pdb files (folder or glob), or one multi-model .pdb.
        All models must hold the same protein heavy atoms in the same order. Ligands and ions are ignored.
Output: salt_bridges.csv            one line per pair of residues: frequencies, and shortest distance over the models that have it
        hydrophobic.csv             the same, with the number of pairs of atoms within the cutoff
        salt_bridges_per_model.csv, hydrophobic_per_model.csv   every interaction of every model
        salt_bridges_distances_per_model.csv   distance between the charged groups in all models, bridge or not, for each salt bridge listed
        models.csv                  the models, their seed and their numbers of interactions
        report.json, run.log        settings, and all that the program printed
        --compare writes compare_salt_bridges.csv, compare_hydrophobic.csv, report.json and run.log
        --png, --svg, --pdf add plots: salt_bridges_arcs (along the sequence), salt_bridges_distances (in all models),
        salt_bridges_combinations (which are formed at the same time), hydrophobic_network, hydrophobic_map,
        hydrophobic_fingerprint (those that come and go together); with --compare, compare_salt_bridges and compare_hydrophobic
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plots, and af3_ensemble_dedup.py, af3_ensemble_hbonds.py and af3_ensemble_plots.py in the same folder

Examples
  af3_ensemble_contacts.py models/ -o ct_full
  af3_ensemble_contacts.py models/ -o ct_full --overwrite --png --title "Full ensemble"
  af3_ensemble_contacts.py models/ --only dedup_out/models -o ct_reduced
  af3_ensemble_contacts.py --compare ct_full ct_reduced -o ct_compare
  af3_ensemble_contacts.py models/ --hbonds hb_full --salt-cutoff 3.5 -o ct_full
"""
import argparse, collections, os, sys, time
from af3_ensemble_config import parse
from af3_ensemble_dedup import BACKBONE, Ensemble, Log, MAX_THREADS, pmap
from af3_ensemble_hbonds import Comparison, find_models, hydrogens, load_result, percent, plain, prepare, presence, save_report, seed_of, spread, write_csv
from af3_ensemble_plots import add_options, check_options, draw, plot_files
import numpy as np
from scipy.spatial import cKDTree

PROGRAM = "af3_ensemble_contacts"
ACID = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
BASE = {("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2")}
HIS = {("HIS", "ND1"), ("HIS", "NE2")}
APOLAR = {"ALA", "VAL", "LEU", "ILE", "MET", "MSE", "PHE", "TRP", "PRO", "TYR"}
SECOND = {"salt": 6.0, "hydrophobic": 4.0}  # A, the other cutoff whose frequency is always given
SALT = ["acid_chain", "acid_number", "acid_residue", "base_chain", "base_number", "base_residue"]
PAIR = ["chain_1", "number_1", "residue_1", "chain_2", "number_2", "residue_2"]
OUTPUTS = ["salt_bridges.csv", "hydrophobic.csv", "salt_bridges_per_model.csv", "salt_bridges_distances_per_model.csv", "hydrophobic_per_model.csv", "models.csv",
           "compare_salt_bridges.csv", "compare_hydrophobic.csv", "report.json", "run.log"] + plot_files("af3_ensemble_contacts")
KINDS = {"salt": ("salt bridges", "salt_bridges", SALT), "hydrophobic": ("hydrophobic interactions", "hydrophobic", PAIR)}


def in_name(cutoff):
    """The cutoff as it is written in the names of columns: 4.0A, 3.6A, 3.75A"""
    return f"{cutoff:.1f}A" if round(cutoff, 1) == cutoff else f"{cutoff:g}A"


def shortest(x, one, two, rid, reach, cutoff, allowed):
    """Pairs of residues with atoms of `one` and `two` within reach: their residues, their two closest atoms, the distance
    between these, and the number of pairs of atoms within the cutoff. two = None: pairs within `one`"""
    if two is None:
        p, q = cKDTree(x[one]).query_pairs(reach, output_type="ndarray").T if len(one) > 1 else np.zeros((2, 0), int)
        p, q = one[p], one[q]
        swap = rid[p] > rid[q]
        p, q = np.where(swap, q, p), np.where(swap, p, q)
    else:
        m = cKDTree(x[one]).sparse_distance_matrix(cKDTree(x[two]), reach, output_type="ndarray") if len(one) and len(two) else np.zeros(0, [("i", int), ("j", int)])
        p, q = one[m["i"]], two[m["j"]]
    ok = allowed[rid[p], rid[q]]
    p, q = p[ok], q[ok]
    d = np.linalg.norm(x[p] - x[q], axis=1)
    order = np.lexsort((q, p, d, rid[q], rid[p]))
    p, q, d = p[order], q[order], d[order]
    _, first, group = np.unique(rid[p] * len(allowed) + rid[q], return_index=True, return_inverse=True)
    return rid[p][first], rid[q][first], p[first], q[first], d[first], np.bincount(group, d <= cutoff, len(first)).astype(int)


def protonated_his(ens, sources, threads):
    """{His residue: True for the models in which both ring nitrogens carry a hydrogen}, and whether the models have hydrogens"""
    at = {(rid, name): k for k, (rid, name) in enumerate(zip(ens.rid, ens.name))}
    rings = {i: [at[i, a] for a in ("ND1", "NE2")] for i, r in enumerate(ens.res) if r[2] == "HIS" and (i, "ND1") in at and (i, "NE2") in at}
    if not rings:
        return {}, False
    ens.index = {k: i for i, k in enumerate(dict.fromkeys(k[:3] for k in ens.keys))}  # residue numbers of the files, before --start

    def one(m):
        h, residue = hydrogens(sources[m], ens)
        return len(h) > 0, [all((np.linalg.norm(h[residue == i] - ens.X[m, k], axis=1) < 1.3).any() for k in ring) for i, ring in rings.items()]

    found = list(pmap(one, range(len(sources)), threads, 4))
    return {i: v for i, v in zip(rings, np.array([f[1] for f in found]).T) if v.any()}, any(f[0] for f in found)


def hbonded(folder, names, ens):
    """{(acid, base): models in which a hydrogen bond links the two charged groups}, from the results of af3_ensemble_hbonds.py"""
    report, models, table = load_result(folder, "af3_ensemble_hbonds", ["hbonds_per_model.csv"])
    if [list(r) for r in ens.res] != [list(r) for r in report["residues"]]:
        sys.exit(f"--hbonds: {folder} does not have the same residues and numbering; analyse both with the same --start or --offset.")
    lost = set(names) - {m["model"] for m in models}
    if lost:
        sys.exit(f"--hbonds: {len(lost)} of the {len(names)} models are not in {folder}, e.g. {sorted(lost)[0]}.")
    at, res = {m: k for k, m in enumerate(names)}, {tuple(r[:2]): i for i, r in enumerate(ens.res)}
    out, definition = collections.defaultdict(set), report["settings"]["definition"]
    for t in table:
        if t[definition] == "1" and t["model"] in at and (t["acceptor_residue"], t["acceptor_atom"]) in ACID and (t["donor_residue"], t["donor_atom"]) in BASE | HIS:
            out[res[t["acceptor_chain"], t["acceptor_number"]], res[t["donor_chain"], t["donor_number"]]].add(at[t["model"]])
    return out, definition


def analyse(args, log):
    files = find_models(args.input, args.only)
    names = {os.path.splitext(os.path.basename(f))[0] for f in files}
    double = [f for f in files if os.path.splitext(f)[0].endswith("_H") and plain(os.path.splitext(os.path.basename(f))[0]) in names]
    if double:
        print(f"{len(double)} models are there with and without hydrogens; those without are used. To count the protonated His, give the others only.")
        files = [f for f in files if f not in set(double)]
    print("Reading the models ...", flush=True)
    ens = Ensemble(files, args.offset, args.threads, args.start)
    names = [plain(n) for n in ens.names]
    n, N, rid = len(names), len(ens.res), ens.rid
    out = ens.parse(args.exclude) if args.exclude else set()
    print(f"{n} models, {N} residues" + (f"; excluded: {ens.ranges(out)}" if out else ""))
    bonded, bond_definition = hbonded(args.hbonds, names, ens) if args.hbonds else (None, None)

    atom = [(ens.res[r][2], a) for r, a in zip(rid, ens.name)]
    pick = lambda test: np.array([k for k, v in enumerate(atom) if rid[k] not in out and test(v)], int)
    acids, bases, rings = pick(ACID.__contains__), pick(BASE.__contains__), pick(HIS.__contains__)
    charged, with_h = ({}, False) if args.his else protonated_his(ens, ens.blocks or files, args.threads)
    charged = {i: v for i, v in charged.items() if i not in out}
    if with_h:
        print("Protonated His (hydrogens on both ND1 and NE2), counted as charged: "
              + (", ".join(f"{ens.label(i)} in {v.sum()} models" for i, v in charged.items()) or "none"))
    greasy = pick(lambda v: v[0] in APOLAR and v[1] not in BACKBONE and v[1][0] in "CS")
    chain = np.array([r[0] for r in ens.res])
    gap = np.abs(np.subtract.outer(np.arange(N), np.arange(N)))
    far = {"salt": gap > 0, "hydrophobic": (gap >= args.separation) & (gap > 0) | (chain[:, None] != chain)}
    cutoff = {"salt": args.salt_cutoff, "hydrophobic": args.hydrophobic_cutoff}
    reach = {k: max(cutoff[k], SECOND[k]) for k in KINDS}

    def one(m):
        x = ens.X[m]
        his = rings if args.his else np.array([k for k in rings if rid[k] in charged and charged[rid[k]][m]], int)
        return (shortest(x, acids, np.sort(np.concatenate([bases, his])), rid, reach["salt"], cutoff["salt"], far["salt"]),
                shortest(x, greasy, None, rid, reach["hydrophobic"], cutoff["hydrophobic"], far["hydrophobic"]))

    found = list(pmap(one, range(n), args.threads, 4))
    plddt = ens.residue_plddt(np.arange(n), "heavy")
    seeds, totals, report = [seed_of(m) for m in names], {}, {}
    for w, (kind, (what, stem, columns)) in enumerate(KINDS.items()):
        model = np.repeat(np.arange(n), [len(v[w][0]) for v in found])
        i, j, p, q, d, count = (np.concatenate(v) for v in zip(*(f[w] for f in found)))
        has, second = d <= cutoff[kind], d <= SECOND[kind]
        code = i * N + j
        used = in_name(cutoff[kind])
        other = [f"percent_{in_name(SECOND[kind])}"] if SECOND[kind] != cutoff[kind] else []
        rows, freq = [], []
        for c in np.unique(code[has]):
            all_ = np.where(code == c)[0]; ks = all_[has[all_]]
            a, b = divmod(int(c), N)
            row = [*ens.res[a], *ens.res[b], abs(a - b) if chain[a] == chain[b] else "", len(ks), percent(len(ks), n)] + ([percent(second[all_].sum(), n)] if other else []) + spread(d[ks])
            if kind == "salt":
                atoms = collections.Counter(f"{ens.name[q[k]]}-{ens.name[p[k]]}" for k in ks)
                row += [" ".join(t for t, _ in atoms.most_common())]
                if bonded is not None:
                    row += [percent(len(bonded[a, b] & set(model[ks].tolist())), n)]
            else:
                row += [f"{count[ks].mean():.1f}"]
            rows.append(row + [f"{min(plddt[a], plddt[b]):.1f}" if plddt is not None else ""])
            freq.append(len(ks) / n)
        write_csv(os.path.join(args.out, stem + ".csv"), columns + ["separation", f"n_models_{used}", f"percent_{used}"] + other
                  + [f"distance_{s}" for s in ("mean", "sd", "min", "max")]
                  + ((["closest_atoms"] + (["percent_with_hbond"] if bonded is not None else [])) if kind == "salt" else ["atom_pairs_mean"]) + ["lowest_plddt"], rows)
        write_csv(os.path.join(args.out, stem + "_per_model.csv"), ["model"] + columns + ["atom_1", "atom_2", "distance", "atom_pairs"],
                  ([names[model[k]], *ens.res[i[k]], *ens.res[j[k]], ens.name[p[k]], ens.name[q[k]], f"{d[k]:.3f}", count[k]] for k in np.where(has)[0]))
        if kind == "salt":
            listed = [divmod(int(c), N) for c in np.unique(code[has])]
            positive = np.concatenate([bases, rings])
            D = [np.min([np.linalg.norm(ens.X[:, u] - ens.X[:, v], axis=1) for u in acids[rid[acids] == a] for v in positive[rid[positive] == b]], axis=0) for a, b in listed]
            write_csv(os.path.join(args.out, stem + "_distances_per_model.csv"), ["model"] + ["-".join(":".join(ens.res[t]) for t in p) for p in listed],
                      ([m] + [f"{v[k]:.3f}" for v in D] for k, m in enumerate(names)))
        totals[kind] = t = np.bincount(model[has], minlength=n)
        f = np.array(freq)
        print(f"\n{what.capitalize()}, {cutoff[kind]:g} A: {t.mean():.1f} ± {t.std(ddof=1) if n > 1 else 0:.1f} per model (mean ± SD); "
              f"{second.sum() / n:.1f} at {SECOND[kind]:g} A")
        print(f"{len(rows)} different ones: {(f >= .9).sum()} in 90% of the models or more, {((f >= .1) & (f < .9)).sum()} in 10-90%, {(f < .1).sum()} in fewer than 10%")
        report[stem] = {"different": len(rows), "per_model": float(t.mean())}
    write_csv(os.path.join(args.out, "models.csv"), ["model", "seed", *(f"n_{stem}_{in_name(cutoff[k])}" for k, (_, stem, _) in KINDS.items())],
              [[m, s or "", int(totals["salt"][k]), int(totals["hydrophobic"][k])] for k, (m, s) in enumerate(zip(names, seeds))])
    settings = {"salt_cutoff": args.salt_cutoff, "his": args.his, "hydrophobic_cutoff": args.hydrophobic_cutoff, "separation": args.separation,
                "excluded": ens.ranges(out) if out else None}
    save_report(args.out, {"program": PROGRAM, "kind": "ensemble", "n_models": n, "n_seeds": len({s for s in seeds if s}), "settings": settings,
                           "hbonds": {"folder": args.hbonds, "definition": bond_definition} if args.hbonds else None, "residues": ens.res,
                           "hydrogens": with_h, "protonated_his": {":".join(ens.res[i]): int(v.sum()) for i, v in charged.items()}, **report})


def compare(args, log):
    tables = [stem + "_per_model.csv" for _, stem, _ in KINDS.values()]
    both = Comparison(args, PROGRAM, tables)
    s = both.ra["settings"]
    print(f"Cutoffs: {s['salt_cutoff']:g} A for salt bridges, {s['hydrophobic_cutoff']:g} A for hydrophobic interactions")
    if bool(both.ra.get("hydrogens")) != bool(both.rb.get("hydrogens")) and (both.ra.get("protonated_his") or both.rb.get("protonated_his")):
        print("Careful: protonated His are counted in one ensemble, and the other was analysed without hydrogens, so its His are not counted.")
    both.explain()
    show = lambda k: f"{k[0]}:{k[2]}{k[1]} - {k[3]}:{k[5]}{k[4]}"
    for (what, stem, columns), ta, tb, cutoff in zip(KINDS.values(), both.ta, both.tb, (s["salt_cutoff"], s["hydrophobic_cutoff"])):
        key = lambda t: tuple(t[c] for c in columns)
        both.table(presence(both.ma, ta, key), presence(both.mb, tb, key), 3, what, columns, f"compare_{stem}.csv", show, f"_{in_name(cutoff)}")
    both.save()


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", nargs="*", help="folder, glob or files (.cif/.pdb), or one multi-model .pdb")
    p.add_argument("-o", "--out", default="contacts_out", help="output folder (default contacts_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder")
    p.add_argument("--compare", nargs=2, metavar=("A", "B"), help="instead of analysing models: compare two output folders of this program")
    p.add_argument("--names", nargs=2, metavar=("A", "B"), help="with --compare, what to call the two ensembles (default: the names of the folders)")
    p.add_argument("--only", metavar="WHAT", help="analyse only these models of the input: a folder that holds models of the same names, such as "
                   "dedup_out/models, or a text file with one name per line. A final _H in the names does not matter")
    p.add_argument("--salt-cutoff", type=float, default=4.0, metavar="A", help="longest N...O distance of a salt bridge (default 4.0)")
    p.add_argument("--his", action="store_true", help="count every His (ND1, NE2) as charged, whatever its hydrogens; without it, only those that carry a "
                   "hydrogen on both ring nitrogens, in models with hydrogens")
    p.add_argument("--hydrophobic-cutoff", type=float, default=5.0, metavar="A", help="longest distance between side-chain C or S atoms of a hydrophobic interaction (default 5.0)")
    p.add_argument("--separation", type=int, default=2, metavar="N", help="hydrophobic interactions: the residues must be at least N apart in the sequence "
                   "(default 2, which leaves out neighbours; 1 keeps them)")
    p.add_argument("--hbonds", metavar="FOLDER", help="results of af3_ensemble_hbonds.py for the same models: adds the percentage of models in which "
                   "a salt bridge is also a hydrogen bond between the two charged groups")
    p.add_argument("--exclude", metavar="RANGES", help="residues left out, PyMOL style, e.g. A:190-206 for a tag")
    number = p.add_mutually_exclusive_group()
    number.add_argument("--start", metavar="N", help="number given to residue 1 of the files, for input ranges and all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does")
    number.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    add_options(p)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, os.cpu_count() or 1), help=f"processes (default: all cores, {MAX_THREADS} at most)")
    args = parse(p, argv, "contacts")
    if bool(args.input) == bool(args.compare):
        p.error("give either models to analyse, or --compare and two output folders")
    if args.names and not args.compare:
        p.error("--names goes with --compare")
    if not (0 < args.salt_cutoff <= 20 and 0 < args.hydrophobic_cutoff <= 20):
        p.error("the cutoffs must be above 0 and at most 20 A")
    if args.separation < 1:
        p.error("--separation must be 1 or more")
    check_options(p, args)
    began = time.time()
    prepare(args, PROGRAM, OUTPUTS)
    os.makedirs(args.out, exist_ok=True)
    for f in OUTPUTS:
        if os.path.exists(os.path.join(args.out, f)):
            os.remove(os.path.join(args.out, f))
    log.open(os.path.join(args.out, "run.log"))
    (compare if args.compare else analyse)(args, log)
    draw(args, "af3_ensemble_contacts")
    print(f"\nResults in {args.out}/ ({time.time() - began:.0f} s)")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    with Log(argv) as log:
        run(argv, log)


if __name__ == "__main__":
    main()
