#!/usr/bin/env python3
"""
Sorts and renames the models that AlphaFold 3 wrote for one job: those that reach the cutoffs on ranking_score, pTM, ipTM and
pLDDT are put in one folder, the others in another. The files of AlphaFold 3 are copied, never changed.

  1. The models are those of the seed-*_sample-* folders. Their scores come from filename_summary_confidences.json, the ranking_score
     with all its decimals from <job>_ranking_scores.csv, and the global pLDDT from the .cif file.
  2. They are ranked by ranking_score. Rank 1 is checked against <job>_model.cif, the best model according to AlphaFold 3.
  3. A model is selected when it reaches all the cutoffs given. A score without a cutoff is not used, so without any cutoff all the
     models are selected. The ipTM cutoff is not applied to a model without ipTM (a single chain).
     A model with a ranking_score below 0 is always discarded, whatever the cutoffs: AlphaFold 3 found a clash in it (has_clash),
     which takes 100 off its ranking_score. The statistics, printed and on the plot, do not include the models with has_clash = 1.
  4. Each model is copied with its two .json files, under a new name. --naming chooses what it holds:
         scores  (default) rank, seed, sample and scores    tLRAT_0001_s021-03_rs88_ptm79_iptmNA_plddt84.cif
         seed    rank, seed and sample                      tLRAT_0001_s021-03.cif
     The rank is that by ranking_score among all the models, selected or not. The scores are multiplied by 100, except pLDDT.
     models.csv gives the seed, sample and scores of each model, whatever its name.
     The other programs recognise a model by its name: give another --name to each job that will be compared, or different models
     could be taken as the same.

Without the ions (--discard-ions)
  Ions (chains made of a single atom) are removed from the global pTM, ipTM and ranking_score, which are then used for the cutoffs,
  the ranks and the names, and written in the copied filename_summary_confidences.json. With the definitions of AlphaFold 3:
  1 chain left    pTM = chain_ptm of this chain (exact), and no ipTM
  2 chains left   ipTM = chain_pair_iptm of the two chains (exact), pTM estimated from the PAE
  3 or more       pTM and ipTM estimated from the PAE
  ranking_score = 0.8 ipTM + 0.2 pTM (pTM alone without ipTM) + 0.5 fraction_disordered - 100 has_clash
  AlphaFold 3 computes fraction_disordered and has_clash on the polymer chains only, so the ions are never in them.
  Estimates: AlphaFold 3 computes pTM and ipTM from the probability distributions of the PAE, which it does not save. They are computed
  here from the expected PAE (same formula and d0), with and without the ions, and the difference is added to the value of
  AlphaFold 3. This cancels most of the bias of using the expected PAE.

Input : the output folder of an AlphaFold 3 job, which holds the folders seed-*_sample-* (AlphaFold 3.0.1 or later; the older
        file names, without the name of the job, also work)
Output: in the folder <job>_models, unless --out is given
        all/               all the models, each with its two .json files
        selected/          relative links to the files of the models that reach the cutoffs
        discarded/         the same for the others
        models.csv         one line per model, by rank: its new name, folder, seed, sample and scores, and whether it reaches each cutoff
        ranking_scores.csv a copy of <job>_ranking_scores.csv, if there is one; with --discard-ions, a link to the next file
        ranking_scores_discard_ions.csv  with --discard-ions, the new ranking scores as they were computed, not rounded, laid out as in
                           <job>_ranking_scores.csv. AlphaFold 3 gives the pTM and the other values they come from with 2 or 3 decimals
        report.json, run.log   settings, and all that the program printed
        --png, --svg, --pdf add a plot: scores (distribution of each score, with its cutoff)
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plot, and af3_ensemble_dedup.py, af3_ensemble_hbonds.py and af3_ensemble_plots.py in the same folder

Examples
  af3_ensemble_sort.py af3_job/ --name tLRAT --dry-run
  af3_ensemble_sort.py af3_job/ --name tLRAT --ranking-score 0.80 --ptm 0.70 --iptm 0.80 --plddt 75 -o tLRAT_sorted
  af3_ensemble_sort.py af3_job/ --name tLRAT --naming seed -o tLRAT_sorted
  af3_ensemble_sort.py af3_job/ --name tLRAT --ranking-score 0.80 --plddt 75 --discard-ions --png -o tLRAT_sorted --overwrite
"""
import argparse, collections, csv, glob, json, os, re, shutil, sys, time
from af3_ensemble_config import parse
from af3_ensemble_dedup import JSONS, Log, MAX_THREADS, _cif_columns, pmap
from af3_ensemble_hbonds import prepare, read_csv, save_report, write_csv
from af3_ensemble_plots import MAD_SCALE, add_options, check_options, draw, plot_files
import numpy as np

PROGRAM = "af3_ensemble_sort"
ALL, SELECTED, DISCARDED = FOLDERS = ["all", "selected", "discarded"]
RANKING, RANKING_NO_IONS = "ranking_scores.csv", "ranking_scores_discard_ions.csv"
OUTPUTS = ["models.csv", RANKING, RANKING_NO_IONS, "report.json", "run.log"] + plot_files("af3_ensemble_sort")
NAMINGS = ["scores", "seed"]
OURS = re.compile(r".+_\d{3,}_s-?\d+-\d+(_rs-?\d+_ptm\d+_iptm(\d+|NA)_plddt\d+)?(\.cif|_confidences\.json|_summary_confidences\.json)")  # the names given here
SCORES = ["ranking_score", "ptm", "iptm", "plddt"]  # those that can have a cutoff
IPTM_WEIGHT, DISORDER_WEIGHT, CLASH_WEIGHT = .8, .5, 100  # of the ranking_score, in confidences.py of AlphaFold 3


def warn(text):
    print(text, file=sys.stderr)


# ---------------------------------------------------------------- the files of AlphaFold 3
def global_plddt(path):
    with open(path) as fh:
        text = fh.read()
    m = re.search(r"^\s*_ma_qa_metric_global\.metric_value[ \t]+(\S+)", text, re.M)
    if m:
        return float(m[1])
    m = re.search(r"^\s*loop_\s*\n((?:\s*_ma_qa_metric_global\.\S+[ \t]*\n)+)(.*)", text, re.M)  # as a table: its columns, and its first line
    columns = re.findall(r"_ma_qa_metric_global\.(\S+)", m[1]) if m else []
    if "metric_value" not in columns:
        raise ValueError(f"{path} has no _ma_qa_metric_global.metric_value")
    return float(m[2].split()[columns.index("metric_value")])


def find_job(folder):
    """The name of the job, from the files that AlphaFold 3 writes beside the seed-*_sample-* folders"""
    for end in ("_ranking_scores.csv", "_model.cif"):
        hits = sorted(glob.glob(os.path.join(glob.escape(folder), f"*{end}")))
        if len(hits) > 1:
            sys.exit(f"{folder} holds several *{end} files; give the name of the job with --job.")
        if hits:
            return os.path.basename(hits[0])[:-len(end)]
    sys.exit(f"The name of the job was not found in {folder}, which has no *_ranking_scores.csv and no *_model.cif; give it with --job.")


def find_samples(folder):
    """(seed, sample, folder) of each model"""
    found = [(re.fullmatch(r"seed-(-?\d+)_sample-(\d+)", d), d) for d in sorted(os.listdir(folder))]
    return [(int(m[1]), int(m[2]), os.path.join(folder, d)) for m, d in found if m and os.path.isdir(os.path.join(folder, d))]


def find_file(folder, job, seed, sample, end):
    """With the name of the job, or without it as in older versions, or else with the name of another job"""
    for name in (f"{job}_seed-{seed}_sample-{sample}_{end}", end):
        if os.path.isfile(os.path.join(folder, name)):
            return os.path.join(folder, name)
    hits = glob.glob(os.path.join(glob.escape(folder), f"*seed-{seed}_sample-{sample}_{end}"))
    if len(hits) != 1:
        raise FileNotFoundError(f"no *{end} found in {folder}")
    return hits[0]


def read_model(job, seed, sample, folder):
    """The files and scores of one model, or the reason why it cannot be used"""
    try:
        cif, summary = (find_file(folder, job, seed, sample, e) for e in ("model.cif", "summary_confidences.json"))
        try:
            full = find_file(folder, job, seed, sample, "confidences.json")
        except FileNotFoundError:
            full = None
        with open(summary) as fh:
            values = json.load(fh)
        number = lambda key: None if values.get(key) is None else float(values[key])
        return {"seed": seed, "sample": sample, "cif": cif, "summary": summary, "full": full, "values": values, "ranking_score": float(values["ranking_score"]),
                "ptm": float(values["ptm"]), "iptm": number("iptm"), "fraction_disordered": number("fraction_disordered"), "has_clash": number("has_clash"),
                "plddt": global_plddt(cif)}
    except KeyError as e:
        return f"{os.path.basename(folder)}: {os.path.basename(summary)} has no {e}"
    except (OSError, ValueError, TypeError) as e:
        return f"{os.path.basename(folder)}: {e}"


def coordinates(path):
    return np.array(_cif_columns(path)[1][:3], float).T


# ---------------------------------------------------------------- scores without the ions
def ranking_score(ptm, iptm, disordered, clash):
    """As get_ranking_score() of AlphaFold 3; without ipTM (a single chain), pTM alone"""
    return (ptm if iptm is None else IPTM_WEIGHT * iptm + (1 - IPTM_WEIGHT) * ptm) + DISORDER_WEIGHT * disordered - CLASH_WEIGHT * clash


def tm_estimate(pae, aligned, scored, chains, interface):
    """predicted_tm_score() of AlphaFold 3, with the expected PAE instead of its distribution: the best aligned token, by its mean
    over the scored tokens (those of the other chains for ipTM) of 1 / (1 + (PAE / d0)^2)"""
    d0 = 1.24 * (max(len(scored), 19) - 15) ** (1 / 3) - 1.8
    tm = 1 / (1 + (pae[np.ix_(aligned, scored)] / d0) ** 2)
    use = chains[aligned][:, None] != chains[scored][None] if interface else np.ones(tm.shape, bool)
    count = use.sum(1)
    return ((tm * use).sum(1)[count > 0] / count[count > 0]).max()


def without_ions(model):
    """New ptm, iptm and ranking_score, then how they were obtained, the ions and the chains left; or what is wrong"""
    where, values = f"seed {model['seed']} sample {model['sample']}", model["values"]
    if model["full"] is None:
        return f"{where}: --discard-ions needs the *_confidences.json file, which is missing."
    try:
        with open(model["full"]) as fh:
            full = json.load(fh)
        chains = np.array(full["token_chain_ids"])
        order = values.get("chain_ids") or list(dict.fromkeys(full["token_chain_ids"]))  # that of the values given per chain
        tokens, atoms = collections.Counter(full["token_chain_ids"]), collections.Counter(full["atom_chain_ids"])
        ions = [c for c in order if tokens[c] == 1 and atoms[c] == 1]
        kept = [c for c in order if c not in ions]
        ptm, iptm = model["ptm"], model["iptm"]
        if not kept:
            return f"{where}: there are only ions in this model."
        if not ions:
            how = "nothing to remove"
        elif len(kept) == 1:
            ptm, iptm, how = float(values["chain_ptm"][order.index(kept[0])]), None, "pTM exact (chain_ptm), no ipTM"
        else:
            pae = np.array(full["pae"], float)
            every, left = np.arange(len(chains)), np.where(~np.isin(chains, ions))[0]  # an ion is never an aligned token in AlphaFold 3
            shifted = lambda value, interface: float(np.clip(value + tm_estimate(pae, left, left, chains, interface) - tm_estimate(pae, left, every, chains, interface), 0, 1))
            ptm = shifted(ptm, False)
            if len(kept) == 2:
                iptm, how = float(values["chain_pair_iptm"][order.index(kept[0])][order.index(kept[1])]), "ipTM exact (chain_pair_iptm), pTM estimated from the PAE"
            else:
                iptm, how = shifted(iptm, True), "pTM and ipTM estimated from the PAE"
        score = ranking_score(ptm, iptm, float(values.get("fraction_disordered", 0)), float(values.get("has_clash", 0)))
        return ptm, iptm, score, how, tuple(ions), tuple(kept)
    except KeyError as e:
        return f"{where}: the .json files have no {e}."
    except (OSError, ValueError, IndexError, TypeError) as e:
        return f"{where}: {e}"


# ---------------------------------------------------------------- output
def clear(out):
    """Removes the results of an earlier run, unless files that this program did not write are among them"""
    table = os.path.join(out, "models.csv")
    written = {t["model"] + end for t in read_csv(table) for end in (".cif", *JSONS)} if os.path.isfile(table) else None  # None: that run was stopped
    for d in FOLDERS:
        path = os.path.join(out, d)
        if os.path.isdir(path) and not os.path.islink(path):
            other = [f for f in sorted(os.listdir(path)) if not (OURS.fullmatch(f) if written is None else f in written) and not f.startswith(".")]
            if other:
                sys.exit(f"{path} holds other files than those of this program, e.g. {other[0]}; move them, or choose another output folder.")
        elif os.path.lexists(path):
            sys.exit(f"{path} is not a folder; choose another output folder.")
    for f in OUTPUTS:
        if os.path.lexists(os.path.join(out, f)):  # lexists: one of them can be a link to another, already removed
            os.remove(os.path.join(out, f))
    for d in FOLDERS:
        if os.path.isdir(os.path.join(out, d)):
            shutil.rmtree(os.path.join(out, d))


def text(value, places=4):
    return "" if value is None else f"{value:.{places}f}"


def new_name(model, name, width, naming):
    part = lambda v, scale=100: "NA" if v is None else f"{round(scale * v):02d}"
    short = f"{name}_{model['rank']:0{width}d}_s{model['seed']:03d}-{model['sample']:02d}"
    if naming == "seed":
        return short
    return f"{short}_rs{part(model['ranking_score'])}_ptm{part(model['ptm'])}_iptm{part(model['iptm'])}_plddt{part(model['plddt'], 1)}"


def link(target, path):
    """A relative link, or a copy where the file system has no links"""
    try:
        os.symlink(target, path)
    except (OSError, NotImplementedError):
        shutil.copy2(os.path.join(os.path.dirname(path), target), path)


def copy_model(model, out, ions):
    """The files of one model in all/, and the links to them in selected/ or discarded/"""
    written = [(model["cif"], ".cif"), (model["full"], JSONS[0]), (model["summary"], JSONS[1])]
    for source, end in written:
        if source is None:
            continue
        f = model["model"] + end
        target = os.path.join(out, ALL, f)
        if ions and source == model["summary"]:
            values = {**model["values"], **{k: None if model[k] is None else round(model[k], 4) for k in ("ptm", "iptm", "ranking_score")}}
            with open(target, "w") as fh:
                json.dump(values, fh, indent=1); fh.write("\n")
        else:
            shutil.copy2(source, target)
        link(os.path.join("..", ALL, f), os.path.join(out, model["folder"], f))


def show_table(rows):
    """In columns: numbers to the right, text to the left"""
    number = [all(re.fullmatch(r"-?[\d.]+|", r[k]) for r in rows[1:]) for k in range(len(rows[0]))]
    wide = [max(len(r[k]) for r in rows) for k in range(len(rows[0]))]
    try:
        for r in rows:
            print("  ".join(c.rjust(w) if right else c.ljust(w) for c, w, right in zip(r, wide, number)).rstrip())
        sys.stdout.flush()
    except BrokenPipeError:  # the table was sent to head or less, which stopped reading
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.__stdout__.fileno())


def statistics(groups):
    """Three tables, one line per group of models, without those that have a clash: 100 is taken off their ranking_score"""
    clashes = sum(m["has_clash"] == 1 for m in groups[0][1])
    groups = [(g, [m for m in models if m["has_clash"] != 1]) for g, models in groups]
    def cell(v, kind):
        v = np.array([x for x in v if x is not None])
        if not len(v):
            return "NA"
        if kind == "mean":
            return f"{v.mean():.3f} ± " + (f"{v.std(ddof=1):.3f}" if len(v) > 1 else "NA")
        if kind == "median":
            return f"{np.median(v):.3f} ± {MAD_SCALE * np.median(abs(v - np.median(v))):.3f}"
        return f"{v.min():.3f} - {v.max():.3f}"

    for title, kind in (("Mean ± SD", "mean"), ("Median ± scaled MAD", "median"), ("Range", "range")):
        rows = [[title, "ranking_score", "pTM", "ipTM", "fraction_disordered"]]
        rows += [[g] + [cell([m[k] for m in models], kind) for k in ("ranking_score", "ptm", "iptm", "fraction_disordered")] for g, models in groups]
        wide = [max(len(r[k]) for r in rows) for k in range(5)]
        print()
        for r in rows:
            print(r[0].ljust(19) + "".join("    " + c.rjust(w) for c, w in zip(r[1:], wide[1:])))
    if clashes:
        print(f"\nThese statistics (all and discarded) do not include {clashes} {'model' if clashes == 1 else 'models'} with has_clash=1")
    print(f"\nscaled MAD: {MAD_SCALE} x the median absolute deviation, close to the SD when the values are normal; an SD much larger than it tells of outliers")


# ---------------------------------------------------------------- main
def sort_models(args, log):
    tell = (lambda *a, **k: None) if args.dry_run else print  # --dry-run prints the table only
    job = args.job.rstrip("_") if args.job else find_job(args.input)
    name = (args.name or job).rstrip("_")
    if not name or re.search(r"[/\\\s]", name):
        sys.exit(f"--name: '{name}' cannot be used in the names of files.")
    samples = find_samples(args.input)
    if not samples:
        sys.exit(f"{args.input} holds no seed-*_sample-* folder; give the output folder of an AlphaFold 3 job.")
    args.out = args.out or f"{job}_models"
    if not args.dry_run:
        prepare(args, PROGRAM, OUTPUTS + FOLDERS)
        clear(args.out)
        os.makedirs(args.out, exist_ok=True)
        log.open(os.path.join(args.out, "run.log"))
    tell(f"Job: {job}\nReading the models ...", flush=True)
    read = list(pmap(lambda s: read_model(job, *s), samples, args.threads, 4))
    for reason in (r for r in read if isinstance(r, str)):
        warn(f"Warning: skipped {reason}")
    models = [r for r in read if not isinstance(r, str)]
    if not models:
        sys.exit("No model could be read.")
    n, n_seeds = len(models), len({m["seed"] for m in models})
    tell(f"{n} models, {n_seeds} seeds")
    lacking = sum(m["full"] is None for m in models)
    if lacking:
        warn(f"Warning: {lacking} models have no *_confidences.json")

    table = os.path.join(args.input, f"{job}_ranking_scores.csv")
    if os.path.isfile(table):
        with open(table, newline="") as fh:
            exact = {(int(t["seed"]), int(t["sample"])): float(t["ranking_score"]) for t in csv.DictReader(fh)}
        for m in models:
            if (m["seed"], m["sample"]) in exact:
                m["ranking_score"] = exact[m["seed"], m["sample"]]
            else:
                warn(f"Warning: seed {m['seed']} sample {m['sample']} is not in {table}; its rounded ranking_score is used")
    else:
        warn(f"Warning: there is no {table}; the rounded ranking scores of the *_summary_confidences.json files are used")
    for m in models:
        m["ranking_score_af3"] = m["ranking_score"]

    if args.discard_ions:
        new = list(pmap(without_ions, models, args.threads, 4))
        wrong = [r for r in new if isinstance(r, str)]
        if wrong:
            sys.exit(wrong[0])
        for m, r in zip(models, new):
            m["ptm"], m["iptm"], m["ranking_score"] = r[:3]
        for (how, ions, kept), count in collections.Counter(r[3:] for r in new).items():
            warn(f"Without the ions: {count} models, ions {', '.join(ions) or 'none'}, chains left {', '.join(kept)}; {how}")
    alone = sum(m["iptm"] is None for m in models)
    if alone and args.iptm is not None:
        warn(f"{alone} models have no ipTM (a single chain): the ipTM cutoff is not applied to them")

    # rank 1 must be the model that AlphaFold 3 put beside the folders; its own ranking includes the ions
    best = None
    if not args.discard_ions:
        models.sort(key=lambda m: (-m["ranking_score"], m["seed"], m["sample"]))
        ties = [m for m in models if m["ranking_score"] == models[0]["ranking_score"]]
        if len(ties) > 1:
            warn(f"{len(ties)} models have the best ranking_score ({ties[0]['ranking_score']})")
        top = os.path.join(args.input, f"{job}_model.cif")
        if os.path.isfile(top):
            x = coordinates(top)
            same = lambda y: x.shape == y.shape and (abs(x - y) <= 1e-3).all()
            best = next((m for m in models if same(coordinates(m["cif"]))), None)
            if best is None:
                warn(f"Warning: no model is the same as {top}")
            elif best in ties:
                tell(f"Rank 1 confirmed: same coordinates as {top}")
            else:
                warn(f"Warning: {top} is seed {best['seed']} sample {best['sample']}, which does not have the best ranking_score")
        else:
            warn(f"Warning: there is no {top}, so rank 1 was not checked")
    models.sort(key=lambda m: (-m["ranking_score"], m is not best, -m["ranking_score_af3"], m["seed"], m["sample"]))

    cutoffs = {k: getattr(args, k) for k in SCORES if getattr(args, k) is not None}
    for r, m in enumerate(models, 1):
        m["rank"] = r
        m["model"] = new_name(m, name, max(3, len(str(n))), args.naming)
        m["reaches"] = {k: m[k] is None or m[k] >= c for k, c in cutoffs.items()}
        m["folder"] = SELECTED if m["ranking_score"] >= 0 and all(m["reaches"].values()) else DISCARDED
    negative = [m for m in models if m["ranking_score"] < 0]
    if negative:
        warn(f"{len(negative)} models have a ranking_score below 0 and are discarded, whatever the cutoffs")
        odd = [m for m in negative if not m["has_clash"]]
        if odd:
            warn(f"Warning: {len(odd)} of them have no clash according to AlphaFold 3, e.g. seed {odd[0]['seed']} sample {odd[0]['sample']}; check their files")
    header = ["model", "folder", "rank", "seed", "sample", *SCORES] + ["ranking_score_af3"] * args.discard_ions
    rows = [[m["model"], m["folder"], str(m["rank"]), str(m["seed"]), str(m["sample"]), *(text(m[k], 2 if k == "plddt" else 4) for k in SCORES)]
            + [text(m["ranking_score_af3"])] * args.discard_ions for m in models]
    if args.dry_run:
        show_table([header] + rows)
        return

    for d in FOLDERS:
        os.makedirs(os.path.join(args.out, d))
    for m in models:
        copy_model(m, args.out, args.discard_ions)
    write_csv(os.path.join(args.out, "models.csv"), header + ["fraction_disordered", "has_clash"] + [f"reaches_{k}_{c:g}" for k, c in cutoffs.items()],
              [r + [text(m["fraction_disordered"]), text(m["has_clash"], 0)] + ["" if m[k] is None else "yes" if ok else "no" for k, ok in m["reaches"].items()] for r, m in zip(rows, models)])
    if args.discard_ions:
        write_csv(os.path.join(args.out, RANKING_NO_IONS), ["seed", "sample", "ranking_score"],
                  [[m["seed"], m["sample"], float(m["ranking_score"])] for m in sorted(models, key=lambda m: (m["seed"], m["sample"]))])
        link(RANKING_NO_IONS, os.path.join(args.out, RANKING))
    elif os.path.isfile(table):
        shutil.copy2(table, os.path.join(args.out, RANKING))
    selected, discarded = ([m for m in models if m["folder"] == d] for d in (SELECTED, DISCARDED))
    tell(f"\n{len(selected)} selected, {len(discarded)} discarded (" + (", ".join(f"{k} >= {c:g}" for k, c in cutoffs.items()) or "no cutoff given") + ")")
    tell(f"Rank 1: seed {models[0]['seed']} sample {models[0]['sample']}, ranking_score {models[0]['ranking_score']:.3f}, {'selected' if models[0] in selected else 'discarded'}")
    statistics([("all", models), ("selected", selected), ("discarded", discarded)])
    save_report(args.out, {"program": PROGRAM, "kind": "sorted", "job": job, "name": name, "n_models": n, "n_seeds": n_seeds, "n_selected": len(selected), "n_negative_ranking_score": len(negative),
                           "settings": {"naming": args.naming, "cutoffs": cutoffs, "discard_ions": args.discard_ions}})


def run(argv, log):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", help="output folder of an AlphaFold 3 job, which holds the folders seed-*_sample-*")
    p.add_argument("-o", "--out", help="output folder (default: the name of the AlphaFold 3 job followed by _models)")
    p.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the output folder")
    p.add_argument("-n", "--dry-run", action="store_true", help="write nothing, only show how the models would be sorted")
    p.add_argument("--name", help="how the new names begin (default: the name of the AlphaFold 3 job)")
    p.add_argument("--naming", choices=NAMINGS, default="scores", help="what the new names hold after --name: scores (default) for the rank, seed, sample and "
                   "scores, seed for the rank, seed and sample only, see above")
    p.add_argument("--job", help="name of the AlphaFold 3 job (default: taken from <job>_ranking_scores.csv)")
    p.add_argument("--ranking-score", type=float, metavar="MIN", help="lowest ranking_score of a selected model (default: no cutoff)")
    p.add_argument("--ptm", type=float, metavar="MIN", help="lowest pTM, 0 to 1 (default: no cutoff)")
    p.add_argument("--iptm", type=float, metavar="MIN", help="lowest ipTM, 0 to 1 (default: no cutoff)")
    p.add_argument("--plddt", type=float, metavar="MIN", help="lowest global pLDDT, 0 to 100 (default: no cutoff)")
    p.add_argument("--discard-ions", action="store_true", help="remove the ions from the global pTM, ipTM and ranking_score, see above")
    add_options(p)
    p.add_argument("--threads", type=int, default=min(MAX_THREADS, os.cpu_count() or 1), help=f"processes (default: all cores, {MAX_THREADS} at most)")
    args = parse(p, argv, "sort")
    args.compare = None  # the functions shared with the measurement programs look at it
    if not os.path.isdir(args.input):
        p.error(f"{args.input} is not a folder")
    for k, top in (("ptm", 1), ("iptm", 1), ("plddt", 100)):
        if getattr(args, k) is not None and not 0 <= getattr(args, k) <= top:
            p.error(f"--{k} must be 0 to {top}")
    check_options(p, args)
    began = time.time()
    sort_models(args, log)
    if not args.dry_run:
        draw(args, "af3_ensemble_sort")
        print(f"\nResults in {args.out}/ ({time.time() - began:.0f} s)")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    with Log(argv) as log:
        run(argv, log)


if __name__ == "__main__":
    main()
