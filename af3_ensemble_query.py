#!/usr/bin/env python3
"""
Looks up the results of af3_ensemble_hbonds.py, af3_ensemble_contacts.py, af3_ensemble_asa.py and af3_ensemble_phipsi.py:
all that they hold on one residue, on a pair or on several residues, in one ensemble or compared between two.

What is given decides what is shown, in any order:
  47 results_full                      one residue: exposure, phi/psi, and all its interactions
  47 67 results_full                   the interactions between two residues, with their distances
  47-55 results_full                   several residues, one line each; also 47,49,60-65
  47 results_full results_reduced      the same three, compared between two ensembles
  results_full results_reduced         what differs most between two ensembles, residue by residue
  results_full                         what the folder holds, and the interactions that vary most

A residue is written 47, D47, ASP47 or A:47; without a chain, it is the first chain that has this number.
An ensemble is one folder that holds the output folders of the four programs, whatever their names. Missing ones are reported.
When they are not together, give them with commas and no space: hb_full,ct_full,asa_full,pp_full

--split separates the models of one ensemble in two groups, and compares these as if they were two ensembles:
  --split 47 67                        the models with an interaction between residues 47 and 67, and those without. It is the
                                       salt bridge if there is one, else the hydrogen bonds, else the hydrophobic interaction;
                                       add salt, hbond, hydrophobic or any (one of the three) to choose
  --split 53 A                         residue 53 in region A of the Ramachandran plot, or not; also B, G and E
  --split 47 exposed                   residue 47 exposed, or not

Everything is computed from the per-model tables of the results; the models are not read again.
  * marks a large change: 10 points or more (--change), 30 degrees for a mean angle, 0.5 for an entropy.
  Two ensembles that share no model get a 95% interval, by resampling whole seeds 1000 times, and * then also needs an
  interval that excludes 0. With many values, about 1 interval in 20 excludes 0 by chance alone.
  Change of region: the percentage of models that would have to change region for the two ensembles to agree.
  Only interactions within the cutoffs are in the results: for two residues that never touch, there is no distance to give.

--pymol MODELS writes a script to open in PyMOL (pymol query_out/NAME.pml), and --chimerax MODELS one for ChimeraX; MODELS is the folder of
the .cif or .pdb files. It shows one typical model of each ensemble or group, superposed: the residues asked and their partners as sticks, and
the interactions of that model as dashed lines (salt bridges vermillion, other hydrogen bonds blue, hydrophobic green). The typical model is the one
whose interactions and phi/psi region are nearest to the percentages of its group. Without a residue, the cartoon is coloured by the change of
each residue, from white (none) to vermillion (100 points), and the interactions that change most are drawn.

Output: printed. With --csv, --models, --pymol, --chimerax, --png, --svg or --pdf, files are also written in the output folder; their names say
what was asked.
Needs : Python 3.9+, numpy, scipy >= 1.9, matplotlib >= 3.5 for the plots, and the other af3_ensemble_*.py in the same folder

Examples
  af3_ensemble_query.py 47 results_full
  af3_ensemble_query.py 47 67 results_full results_reduced --png --title "Asp47 and Arg67"
  af3_ensemble_query.py results_full --split 47 67
  af3_ensemble_query.py 53 results_full --split 47 67
  af3_ensemble_query.py results_full --split 47 67 --models
  af3_ensemble_query.py 47 results_full --split 47 67 --pymol models/
  af3_ensemble_query.py 76 results_full --offset 29
"""
import argparse, collections, csv, json, os, re, shutil, sys, textwrap
from af3_ensemble_config import parse
from af3_ensemble_dedup import (BLACK, BLUE, Ensemble, GREEN, ORANGE, SCREEN, STYLE, VERMILLION, _cif_columns, _pdb_columns, _protein_atoms,
                                page_title)
from af3_ensemble_hbonds import EQUIVALENT, plain, read_csv, resample, write_csv
from af3_ensemble_phipsi import REGIONS, circular, entropy, regions, wrap
from af3_ensemble_plots import FIRST, SECOND, add_options, check_options, dot, grid, legend, patch, percentages, rama_axes
import numpy as np

PROGRAMS = {"af3_ensemble_asa": "ASA", "af3_ensemble_phipsi": "phi/psi", "af3_ensemble_contacts": "contacts", "af3_ensemble_hbonds": "H-bonds"}
KINDS = {"salt": "Salt bridges", "hbond": "Hydrogen bonds", "hydrophobic": "Hydrophobic interactions"}
SHORT = {"salt": "salt bridge", "hbond": "H-bond", "hydrophobic": "hydrophobic"}
COLOURS = {"salt": VERMILLION, "hbond": BLUE, "hydrophobic": GREEN}
ANGLE, ENTROPY = 30, .5   # changes that are marked, besides --change for the percentages
RESIDUE = re.compile(r"(?:([^:\s]+):)?([A-Za-z]{3}|[A-Za-z])?(-?\d+[A-Za-z]?)")
SPAN = re.compile(r"(?:([^:\s]+):)?(-?\d+)-(-?\d+)")
THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "E": "GLU", "Q": "GLN", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU",
         "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


# ---------------------------------------------------------------- the results
class Part:
    """The output folder of one program"""
    def __init__(self, folder, report):
        self.folder, self.report, self.settings = folder, report, report["settings"]
        rows = self.read("models.csv")
        self.models, self.seeds = [t["model"] for t in rows], [t["seed"] for t in rows]
        self.at = {m: k for k, m in enumerate(self.models)}

    def read(self, name):
        path = os.path.join(self.folder, name)
        try:
            return read_csv(path)
        except OSError:
            sys.exit(f"{path} is missing; run the program that makes it again.")

    def matrix(self, name, number):
        """A table with one line per model -> {residue: values}"""
        path = os.path.join(self.folder, name)
        try:
            with open(path, newline="") as fh:
                lines = list(csv.reader(fh))
        except OSError:
            sys.exit(f"{path} is missing; run the program that makes it again.")
        X = np.array([[float(v or "nan") for v in line[1:]] for line in lines[1:]]).reshape(len(lines) - 1, -1)
        return {number(*c.split(":")[:2]): X[:, k] for k, c in enumerate(lines[0][1:])}


class Interaction:
    """One interaction: which models have it, and its distances in these"""
    def __init__(self, kind, a, b, atoms, n):
        self.kind, self.a, self.b, self.atoms = kind, a, b, atoms  # a, b: the residues; for a hydrogen bond, donor and acceptor
        self.has, self.strict = np.zeros(n, bool), np.zeros(n, bool)
        self.distance, self.angle = np.full(n, np.nan), np.full(n, np.nan)
        self.pairs = collections.defaultdict(list)                 # {model: atoms at both ends}
        self.always = None                                         # the distance in all models, known for salt bridges


def find_results(text):
    """{program: folder} for one ensemble, from a folder that holds them or a list with commas"""
    found = collections.defaultdict(list)
    for top in filter(None, text.split(",")):
        if not os.path.isdir(top):
            sys.exit(f"There is no folder {top}." + ("" if "," in text or os.sep in top else " A residue is written 47, D47, ASP47 or A:47."))
        places = [top] if os.path.isfile(os.path.join(top, "report.json")) else \
            [d for d, below, files in os.walk(top, followlinks=True) if "report.json" in files and os.path.relpath(d, top).count(os.sep) < 3]
        for d in places:
            try:
                with open(os.path.join(d, "report.json")) as fh:
                    report = json.load(fh)
                program, kind = report.get("program"), report.get("kind")
            except (OSError, ValueError, AttributeError):
                continue
            if program in PROGRAMS and kind == "ensemble":
                found[program].append((d, report))
    if not found:
        sys.exit(f"{text} holds no results of an ensemble. Give the folder that holds the output folders of {', '.join(p + '.py' for p in PROGRAMS)}.")
    for program, v in found.items():
        if len(v) > 1:
            sys.exit(f"{text} holds {len(v)} results of {program}.py: {', '.join(sorted(d for d, _ in v))}.\nPut those of each ensemble in a folder of "
                     "its own, or name the ones to use with commas and no space, e.g. hb_full,ct_full,asa_full,pp_full")
    return {p: found[p][0] for p in PROGRAMS if p in found}


class Results:
    """All the results of one ensemble"""
    def __init__(self, text, args, notes):
        self.text = text
        self.parts = {p: Part(*v) for p, v in find_results(text).items()}
        first = next(iter(self.parts.values()))
        listed = [tuple(r) for r in first.report["residues"]]
        for p in self.parts.values():
            if [tuple(r) for r in p.report["residues"]] != listed:
                sys.exit(f"{first.folder} and {p.folder} do not have the same residues and numbering; run them again with the same --start or --offset.")
        chains = list(dict.fromkeys(r[0] for r in listed))
        shift = Ensemble.start_shift(args.start, chains) if args.start else {c: args.offset for c in chains}

        def number(chain, num):
            m = re.fullmatch(r"(-?\d+)(.*)", num)
            return chain, f"{int(m[1]) + shift.get(chain, 0)}{m[2]}"
        self.number = number
        self.res = {number(c, q): name for c, q, name in listed}
        self.order = {r: k for k, r in enumerate(self.res)}
        self.chains = chains
        sizes = {p: set(v.models) for p, v in self.parts.items()}
        if len({frozenset(v) for v in sizes.values()}) > 1:
            notes.append(f"in {text}, the results do not come from the same models: " + ", ".join(f"{PROGRAMS[p]} {len(v)}" for p, v in sizes.items())
                         + f" models, {len(set.intersection(*sizes.values()))} in all of them")
        self.models = list(dict.fromkeys(m for p in self.parts.values() for m in p.models))
        self.seed = {m: s for p in self.parts.values() for m, s in zip(p.models, p.seeds)}
        lost = [PROGRAMS[p] for p in PROGRAMS if p not in self.parts]
        if lost:
            notes.append(f"{text} has no results for {', '.join(lost)}")
        asa, pp = (self.parts.get(p) for p in ("af3_ensemble_asa", "af3_ensemble_phipsi"))
        self.rsa, self.asa = (asa.matrix(f"{k}_per_model.csv", number) if asa else {} for k in ("rsa", "asa"))
        self.exposed = {}
        for t in asa.read("asa.csv") if asa else ():
            k = number(t["chain"], t["number"])
            v = self.exposed[k] = self.rsa[k] > self.limit()
            # the table is rounded: of the models written as exactly at the limit, the most exposed ones are above it, as many as asa.csv counts
            more = round(float(next(x for c, x in t.items() if c.startswith("percent_exposed_rsa"))) / 100 * len(v)) - int(v.sum())
            edge = np.flatnonzero(self.rsa[k] == self.limit())
            if 0 < more <= len(edge):
                v[edge[np.argsort(-self.asa[k][edge])[:more]]] = True
        self.phi, self.psi = (pp.matrix(f"{k}_per_model.csv", number) if pp else {} for k in ("phi", "psi"))
        self.cis = {number(t["chain"], t["number"]): float(t["percent_cis"] or 0) for t in pp.read("phipsi.csv")} if pp else {}
        self.plddt = {number(t["chain"], t["number"]): t["plddt"] for p, f in ((asa, "asa.csv"), (pp, "phipsi.csv")) if p for t in p.read(f)}
        self.found = {}
        if "af3_ensemble_contacts" in self.parts:
            self.contacts(self.parts["af3_ensemble_contacts"])
        if "af3_ensemble_hbonds" in self.parts:
            self.hbonds(self.parts["af3_ensemble_hbonds"])
        self.of = collections.defaultdict(list)
        for key, v in self.found.items():
            for r in {v.a, v.b}:
                self.of[r].append(key)

    def contacts(self, part):
        for kind, stem, one, two in (("salt", "salt_bridges", "acid", "base"), ("hydrophobic", "hydrophobic", "", "")):
            ends = [(f"{one}_chain", f"{one}_number"), (f"{two}_chain", f"{two}_number")] if one else [("chain_1", "number_1"), ("chain_2", "number_2")]
            for t in part.read(stem + "_per_model.csv"):
                a, b = (self.number(t[c], t[q]) for c, q in ends)
                v = self.found.get((kind, a, b)) or self.found.setdefault((kind, a, b), Interaction(kind, a, b, None, len(part.models)))
                k = part.at[t["model"]]
                v.has[k], v.distance[k] = True, float(t["distance"])
                v.pairs[k].append((t["atom_1"], t["atom_2"]))
        name = "salt_bridges_distances_per_model.csv"
        if os.path.exists(os.path.join(part.folder, name)):  # older results have none
            with open(os.path.join(part.folder, name), newline="") as fh:
                lines = list(csv.reader(fh))
            for k, c in enumerate(lines[0][1:], 1):
                m = re.fullmatch(r"([^:]+):([^:]+):\w+-([^:]+):([^:]+):\w+", c)
                v = self.found.get(("salt", self.number(m[1], m[2]), self.number(m[3], m[4]))) if m else None
                if v:
                    v.always = np.array([float(line[k]) for line in lines[1:]])

    def hbonds(self, part):
        table, definition = part.read("hbonds_per_model.csv"), part.settings["definition"]
        together = part.settings["equivalent_atoms"] == "together"
        ends = {(t[f"{w}_chain"], t[f"{w}_number"]) for t in table for w in ("donor", "acceptor") if t[f"{w}_atom"] == "OXT"}

        def atom(t, w):
            name = t[f"{w}_atom"]
            if not together:
                return name
            return "O*" if name in ("O", "OXT") and (t[f"{w}_chain"], t[f"{w}_number"]) in ends else EQUIVALENT.get((t[f"{w}_residue"], name), name)
        for t in table:
            if t[definition] != "1":
                continue
            a, b = (self.number(t[f"{w}_chain"], t[f"{w}_number"]) for w in ("donor", "acceptor"))
            atoms = atom(t, "donor"), atom(t, "acceptor")
            v = self.found.get(("hbond", a, b, *atoms)) or self.found.setdefault(("hbond", a, b, *atoms), Interaction("hbond", a, b, atoms, len(part.models)))
            k, d = part.at[t["model"]], float(t["DA_distance"])
            v.strict[k] |= t["strict"] == "1"
            if not v.has[k] or d < v.distance[k]:  # the shorter one of two equivalent bonds
                v.distance[k], v.angle[k] = d, float(t["DHA_angle"])
            v.has[k] = True
            v.pairs[k].append((t["donor_atom"], t["acceptor_atom"]))

    def part_of(self, kind):
        return self.parts.get("af3_ensemble_hbonds" if kind == "hbond" else "af3_ensemble_contacts")

    def name(self, r):
        return f"{self.res[r]} {r[1]}" if len(self.chains) == 1 else f"{r[0]}:{self.res[r]} {r[1]}"

    def limit(self):
        p = self.parts.get("af3_ensemble_asa")
        return p.settings["exposed"] if p else 25


class Group:
    """An ensemble, or some of its models"""
    def __init__(self, results, label, keep=None):
        self.r, self.label, self.keep = results, label, keep
        self.rows = {p: np.array([k for k, m in enumerate(v.models) if keep is None or m in keep], int) for p, v in results.parts.items()}
        self.n = len(results.models if keep is None else keep)

    def seeds(self, program):
        p = self.r.parts[program]
        return [{"model": p.models[k], "seed": p.seeds[k]} for k in self.rows[program]]

    def per_residue(self, what, r):
        """The values of one residue, one per model of the group; None when the results do not have it"""
        program = "af3_ensemble_asa" if what in ("rsa", "asa", "exposed") else "af3_ensemble_phipsi"
        v = getattr(self.r, what).get(r)
        return None if v is None else v[self.rows[program]]

    def program(self, kind):
        return "af3_ensemble_hbonds" if kind == "hbond" else "af3_ensemble_contacts"

    def take(self, v, values="has"):
        """The values of an interaction (zeros where the results do not list it)"""
        rows = self.rows[self.program(v.kind)]
        return getattr(v, values)[rows]

    def interaction(self, key):
        """Which models have it; None when this kind of interaction was not analysed"""
        program = self.program(key[0])
        if program not in self.rows:
            return None
        v = self.r.found.get(key)
        return np.zeros(len(self.rows[program]), bool) if v is None else v.has[self.rows[program]]


# ---------------------------------------------------------------- what is shown
class Row:
    """One line of a table: a value for each group, and their difference"""
    def __init__(self, section, label, kind, values, **more):
        self.section, self.label, self.kind = section, label, kind  # kind: percent, mean, points, angle, entropy, number
        self.values = values                                        # for each group: None, or (value, SD or None)
        self.detail, self.key, self.low, self.high = more.get("detail", ""), more.get("key"), None, None
        a = [v for v in values if v is not None and v[0] == v[0]]
        self.change = None
        if len(values) == 2 and len(a) == 2:
            d = a[1][0] - a[0][0]
            self.change = float(wrap(d)) if kind == "angle" else d
        self.flag = False

    def text(self, v):
        if v is None or v[0] != v[0]:
            return "-"
        places = {"percent": 1, "points": 1, "mean": 1, "angle": 0, "entropy": 2, "number": 2}[self.kind]
        return f"{v[0]:.{places}f}" + (f" ± {v[1]:.{places}f}" if v[1] is not None and v[1] == v[1] else "")

    def signed(self, d):
        return f"{d:+.{ {'angle': 0, 'entropy': 2, 'number': 2}.get(self.kind, 1)}f}"


class View:
    """The groups that are shown side by side, one or two"""
    def __init__(self, groups, args):
        self.groups, self.args = groups, args
        self.first = groups[0].r
        self.order = {**{r: k + 1e6 for k, r in enumerate(groups[-1].r.res)}, **self.first.order}
        self.two = len(groups) == 2
        self.rng = np.random.default_rng(0)
        self.shared = len(set(self.first.models) & set(groups[1].r.models)) if self.two and groups[1].r is not self.first else None
        several = [len({g.r.seed[m] or m for m in g.r.models}) > 1 for g in groups]
        self.interval = self.shared == 0 and all(several)

    def name(self, r):
        return next(g.r.name(r) for g in self.groups if r in g.r.res)

    def judge(self, row, samples=None, program=None):
        """Marks a large change, with its interval when it has one. samples: the values of each group, one per model"""
        if row.change is None:
            return row
        least = {"angle": ANGLE, "entropy": ENTROPY, "number": np.inf, "mean": np.inf}.get(row.kind, self.args.change)
        row.flag = abs(row.change) >= least
        if self.interval and samples is not None and row.kind in ("percent", "points", "mean", "number"):
            scale = 1 if row.kind == "percent" else .01
            a, b = (scale * resample(g.seeds(program), np.asarray(s, float)[None], self.rng)[0] for g, s in zip(self.groups, samples))
            row.low, row.high = np.percentile(b - a, [2.5, 97.5])
            row.flag = row.flag and (row.low > 0 or row.high < 0)
        return row

    def measured(self, section, label, kind, samples, program, **more):
        """A row from one value per model and group; None for a group that has none"""
        spread = kind in ("points", "mean", "number") and more.pop("sd", True)
        scale = 100 if kind == "percent" else 1
        values = [None if s is None or not len(s) else (scale * float(np.mean(s)), float(np.std(s, ddof=1)) if spread and len(s) > 1 else None) for s in samples]
        whole = all(v is not None and v[0] == v[0] for v in values)
        return self.judge(Row(section, label, kind, values, **more), samples if whole else None, program)

    def known(self, kind):
        return any(g.r.part_of(kind) for g in self.groups)

    def heading(self, kind):
        """The title of a kind of interaction, with the definition or cutoff"""
        if kind == "hbond":
            used = [g.r.part_of(kind).settings["definition"] for g in self.groups if g.r.part_of(kind)]
        else:
            used = [f"{g.r.part_of(kind).settings[kind + '_cutoff']:g} A" for g in self.groups if g.r.part_of(kind)]
        return f"{KINDS[kind]} ({' / '.join(dict.fromkeys(used))}), % of models"

    # ------------------------------------------------ one residue
    def exposure(self, r, section="Exposure", prefix=""):
        rsa, asa = ([g.per_residue(k, r) for g in self.groups] for k in ("rsa", "asa"))
        if all(v is None for v in rsa):
            return []
        limits = [g.r.limit() for g in self.groups]
        names = "/".join(dict.fromkeys(f"{v:g}" for v in limits))
        p = "af3_ensemble_asa"
        return [self.measured(section, prefix + "relative ASA, %", "points", rsa, p), self.measured(section, prefix + "ASA, A2", "mean", asa, p),
                self.measured(section, f"{prefix}exposed (>{names}%), % of models", "percent", [g.per_residue("exposed", r) for g in self.groups], p)]

    def backbone(self, r, section="Backbone", prefix="", short=False):
        phi, psi = ([g.per_residue(k, r) for g in self.groups] for k in ("phi", "psi"))
        if all(v is None for v in phi):
            return []
        p, rows = "af3_ensemble_phipsi", []
        if not short:
            for name, v in (("phi", phi), ("psi", psi)):
                values = [None if x is None or np.isnan(x).any() or not len(x) else self.mean_angle(x) for x in v]
                rows.append(self.judge(Row(section, f"{name}, degrees (circular mean)", "angle", values)))
        where = [None if a is None else regions(a, b) for a, b in zip(phi, psi)]
        if any(w is not None and len(w) and (w >= 0).all() for w in where):
            share = [None if w is None else [float((w == q).mean()) for q in range(4)] for w in where]
            for q, letter in enumerate(REGIONS):
                if any(s and s[q] for s in share):
                    rows.append(self.measured(section, f"{prefix}region {letter}, % of models", "percent", [None if w is None else w == q for w in where], p))
            if self.two and all(share):
                change = 50 * sum(abs(a - b) for a, b in zip(*share))
                row = Row(section, prefix + "change of region, % of models", "percent", [None, None])
                row.change = change; row.flag = change >= self.args.change and (not self.interval or any(v.flag for v in rows if " region " in f" {v.label}"))
                rows.append(row)
        rows.append(self.judge(Row(section, prefix + "phi/psi entropy, nats", "entropy", [self.entropy(g, r) for g in self.groups])))
        cis = [g.r.cis.get(r, 0) for g in self.groups]
        if any(cis) and all(g.keep is None for g in self.groups):
            rows.append(self.judge(Row(section, prefix + "cis peptide bond before it, % of models", "percent", [(c, None) for c in cis])))
        return rows

    @staticmethod
    def mean_angle(x):
        mean, sd = (float(q[0]) for q in circular(x[:, None]))
        return mean, abs(sd) if len(x) > 1 else None

    def entropy(self, g, r):
        phi, psi = g.per_residue("phi", r), g.per_residue("psi", r)
        if phi is None or not len(phi):
            return None
        width = g.r.parts["af3_ensemble_phipsi"].settings["entropy_bin"]
        return float(entropy([phi[:, None], psi[:, None]], width)[0]), None

    def keys(self, r=None, other=None, kind=None):
        """The interactions of a residue, or between two, or all"""
        out = dict.fromkeys(k for g in self.groups for k in (g.r.found if r is None else g.r.of.get(r, ())))
        return [k for k in out if (kind is None or k[0] == kind) and (other is None or other in k[1:3])]

    def label(self, key, seen_from=None):
        """How an interaction is written; seen_from: the residue of the page, which is not repeated"""
        a, b = key[1:3]
        if key[0] == "hbond":
            return f"{'' if a == seen_from else self.name(a) + ' '}{key[3]} -> {'' if b == seen_from else self.name(b) + ' '}{key[4]}"
        return self.name(b if a == seen_from else a) if seen_from else f"{self.name(a)} - {self.name(b)}"

    def bond(self, key, section, label):
        """The row of one interaction"""
        samples = [g.interaction(key) for g in self.groups]
        row = self.measured(section, label, "percent", samples, self.groups[0].program(key[0]), key=key)
        if not self.two:
            g = self.groups[0]; v = g.r.found[key]; has = g.take(v)
            if has.any():
                d = g.take(v, "distance")[has]
                row.detail = f"{d.mean():.2f}" + (f" ± {d.std(ddof=1):.2f}" if len(d) > 1 else "") + " A"
                if key[0] == "hbond":
                    row.detail += f", {g.take(v, 'angle')[has].mean():.0f} deg, strict in {100 * g.take(v, 'strict').mean():.1f}%"
        return row

    def common(self, rows):
        """Leaves out the interactions that are rare in all groups"""
        kept = [q for q in rows if q.key is None or max((v[0] for v in q.values if v), default=0) >= self.args.min]
        return kept, len(rows) - len(kept)

    def residue(self, r):
        """All about one residue: (rows, remarks)"""
        rows, remarks = self.exposure(r) + self.backbone(r), []
        for kind in KINDS:
            if not self.known(kind):
                continue
            section = self.heading(kind)
            found = [self.bond(k, section, self.label(k, r)) for k in self.keys(r, kind=kind)]
            found.sort(key=lambda q: -max(v[0] for v in q.values if v))
            found, rare = self.common(found)
            if found:
                program = self.groups[0].program(kind)
                total = [None if program not in g.rows else np.sum([g.interaction(k) for k in self.keys(r, kind=kind)], axis=0, dtype=float) for g in self.groups]
                found.append(self.measured(section, "number per model", "number", total, program))
            rows += found or [Row(section, "none" + (f" in {self.args.min:g}% of the models or more" if rare else ""), "number", [None] * len(self.groups))]
            if rare:
                remarks.append(f"{rare} {KINDS[kind].lower() if rare > 1 else KINDS[kind].lower()[:-1]} in fewer than {self.args.min:g}% of the models not shown; --min 0 shows all")
        return rows, remarks

    # ------------------------------------------------ two residues
    def pair(self, r, q):
        rows, remarks = [], []
        for kind in KINDS:
            if not self.known(kind):
                continue
            section, program = self.heading(kind), self.groups[0].program(kind)
            keys = sorted(self.keys(r, q, kind), key=lambda k: -max(np.mean(v) for v in (g.interaction(k) for g in self.groups) if v is not None and len(v)))
            if not keys:
                rows.append(Row(section, "none in any model", "number", [None] * len(self.groups)))
                p = next(g.r.part_of(kind) for g in self.groups if g.r.part_of(kind))
                if kind == "hydrophobic" and r[0] == q[0] and abs(self.order[r] - self.order[q]) < p.settings["separation"]:
                    remarks.append("residues this close in the sequence were left out of the hydrophobic interactions (--separation of af3_ensemble_contacts.py)")
                continue
            for k in keys:
                label = self.label(k) if kind == "hbond" else "formed"
                rows.append(self.bond(k, section, label)); rows[-1].detail = ""
                if kind == "hbond":
                    rows.append(self.measured(section, "  by the strict limits", "percent", [self.values(g, k, "strict") for g in self.groups], program))
                rows.append(self.when_formed(section, "  distance when formed, A", k, "distance"))
                if kind == "hbond":
                    rows.append(self.when_formed(section, "  angle D-H...A when formed, degrees", k, "angle"))
                always = [self.values(g, k, "always") for g in self.groups]
                if any(v is not None for v in always):
                    rows.append(self.measured(section, "  distance in all models, A", "number", always, program))
            if len(keys) > 1:
                rows.append(self.measured(section, "at least one", "percent", [self.any_of(g, keys) for g in self.groups], program))
        for s in (r, q):
            rows += self.exposure(s, self.name(s))[::2] + self.backbone(s, self.name(s), short=True)
        return rows, remarks

    def values(self, g, key, what):
        v = g.r.found.get(key)
        if g.program(key[0]) not in g.rows:
            return None
        if v is None:
            return np.zeros(len(g.rows[g.program(key[0])]), bool) if what == "strict" else None
        return None if getattr(v, what) is None else g.take(v, what)

    def when_formed(self, section, label, key, what):
        out = []
        for g in self.groups:
            v = self.values(g, key, what)
            v = None if v is None else v[~np.isnan(v)]
            out.append(None if v is None or not len(v) else (float(v.mean()), float(v.std(ddof=1)) if len(v) > 1 else None))
        return Row(section, label, "mean" if what == "angle" else "number", out)

    @staticmethod
    def any_of(g, keys):
        found = [v for v in map(g.interaction, keys) if v is not None]
        return np.any(found, axis=0) if found else None

    # ------------------------------------------------ many residues
    def summary(self, r):
        """What the one-line tables give for a residue, for each group"""
        out = []
        for g in self.groups:
            rsa, phi = g.per_residue("rsa", r), g.per_residue("phi", r)
            where = None if phi is None else regions(phi, g.per_residue("psi", r))
            share = None if where is None or not len(where) or (where < 0).any() else [100 * float((where == q).mean()) for q in range(4)]
            count = {k: None if g.program(k) not in g.rows else float(sum(g.interaction(q).mean() for q in g.r.of.get(r, ()) if q[0] == k)) for k in KINDS}
            none = rsa is None or not len(rsa)
            out.append({"rsa": None if none else float(rsa.mean()), "sd": None if none or len(rsa) < 2 else float(rsa.std(ddof=1)),
                        "exposed": None if none else 100 * float(g.per_residue("exposed", r).mean()), "region": share, "entropy": (self.entropy(g, r) or [None])[0], **count})
        return out

    def changes(self):
        """{interaction: change in points} for all interactions analysed in both groups"""
        out = {}
        for k in self.keys():
            a, b = (g.interaction(k) for g in self.groups)
            if a is not None and b is not None and len(a) and len(b):
                out[k] = 100 * float(b.mean() - a.mean())
        return out


# ---------------------------------------------------------------- the terminal
def paint(text, code):
    return f"\033[{code}m{text}\033[0m" if sys.stdout.isatty() and "NO_COLOR" not in os.environ else text


def note(text):
    print("\n".join(textwrap.wrap("Note: " + text, max(60, min(140, shutil.get_terminal_size().columns)), subsequent_indent="      ")))


def table(header, lines, flags=None, left=1):
    """Columns as wide as they need; the first ones to the left, the others to the right"""
    wide = [max(len(str(v[k])) for v in [header, *lines]) for k in range(len(header))]
    line = lambda v: "  " + "  ".join(f"{str(x):<{w}}" if k < left else f"{str(x):>{w}}" for k, (x, w) in enumerate(zip(v, wide)))
    print(paint(line(header).rstrip(), 1))
    for v, flag in zip(lines, flags or [False] * len(lines)):
        print(paint(line(v).rstrip(), "1;33") if flag else line(v).rstrip())


def show_rows(view, rows):
    """The tables of one residue or of a pair, one per section"""
    names = [f"{g.label} ({g.n})" for g in view.groups]
    wide = max(len(q.label) for q in rows) + 2
    cols = [max(len(t), *(len(q.text(q.values[k])) for q in rows)) for k, t in enumerate(names)]
    interval = lambda q: f"{q.signed(q.low)} to {q.signed(q.high)}" if q.low is not None else ""
    range_ = max([len("95% interval")] + [len(interval(q)) for q in rows]) if view.interval else 0
    head = f"  {'':<{wide}}" + "".join(f"  {t:>{w}}" for t, w in zip(names, cols))
    if view.two:
        head += "  difference" + (f"  {'95% interval':>{range_}}" if view.interval else "")
    print("\n" + paint(head, 1))
    section = None
    for q in rows:
        if q.section != section:
            print(paint(q.section, 1)); section = q.section
        if q.label.startswith("none"):
            print(f"  {q.label}")
            continue
        line = f"  {q.label:<{wide}}" + "".join(f"  {q.text(v):>{w}}" for v, w in zip(q.values, cols))
        if view.two:
            change = "" if q.change is None else f"{q.change:.1f}" if q.values == [None, None] else q.signed(q.change)
            line += f"  {change:>10}" + (f"  {interval(q):>{range_}}" if view.interval else "") + (" *" if q.flag else "")
        else:
            line += f"   {q.detail}"
        line = line.rstrip()
        print(paint(line, "1;33") if q.flag else line)


def value(v, places=1, sign=""):
    return "-" if v is None or v != v else f"{v:{sign}.{places}f}"


def main_region(share):
    return "-" if share is None else f"{REGIONS[int(np.argmax(share))]} {max(share):.0f}%"


def show_list(view, wanted):
    """One line per residue"""
    data = [(r, view.summary(r)) for r in wanted]
    print()
    if not view.two:
        table(["residue", "rel. ASA %", "exposed %", "region", "entropy", "salt bridges", "H-bonds", "hydrophobic"],
              [[view.name(r), value(s["rsa"]) + (f" ± {s['sd']:.1f}" if s["sd"] is not None else ""), value(s["exposed"]), main_region(s["region"]), value(s["entropy"], 2),
                *(value(s[k], 2) for k in KINDS)] for r, (s,) in data])
        print("Region: the most frequent one, and the percentage of models in it. Interactions: mean number per model.")
        return data
    changes = view.changes()
    lines, flags = [], []
    arrow = lambda a, b, k, p: f"{value(a[k], p)} -> {value(b[k], p)}"
    for r, (a, b) in data:
        most = max((k for k in changes if r in k[1:3]), key=lambda k: abs(changes[k]), default=None)
        lines.append([view.name(r), arrow(a, b, "rsa", 1), f"{main_region(a['region'])} -> {main_region(b['region'])}", arrow(a, b, "entropy", 2), arrow(a, b, "hbond", 2),
                      f"{SHORT[most[0]]} {view.label(most, r)}  {changes[most]:+.1f}" if most and changes[most] else "-"])
        flags.append(largest(view, r, a, b, changes)[0] >= view.args.change)
    table(["residue", "rel. ASA %", "main region", "entropy", "H-bonds/model", "largest change of an interaction (points)"], lines, flags)
    print(f"{view.groups[0].label} -> {view.groups[1].label}. In colour on a terminal: a change of {view.args.change:g} points or more.")
    return data


def largest(view, r, a, b, changes):
    """The largest change of a residue in points, and what it is"""
    found = [(abs(changes[k]), f"{SHORT[k[0]]} {view.label(k, r)}", changes[k]) for k in changes if r in k[1:3]]
    if a["region"] and b["region"]:
        found.append((sum(abs(x - y) for x, y in zip(a["region"], b["region"])) / 2, "region of phi/psi", None))
    if a["exposed"] is not None and b["exposed"] is not None:
        found.append((abs(b["exposed"] - a["exposed"]), "exposed", b["exposed"] - a["exposed"]))
    return max(found, key=lambda v: v[0], default=(0., "-", None))


def show_ranking(view):
    """What differs most between the two groups"""
    changes, args = view.changes(), view.args
    touched = collections.Counter(r for k, d in changes.items() if abs(d) >= args.change for r in set(k[1:3]))
    both = [r for r in view.first.res if r in view.groups[1].r.res]
    data = [(r, *view.summary(r)) for r in both]
    data = sorted(((largest(view, r, a, b, changes), r, a, b) for r, a, b in data), key=lambda v: -v[0][0])
    top = [v for v in data if v[0][0] > 0][:args.top]
    bonds = [view.bond(k, KINDS[k[0]], f"{SHORT[k[0]]:<11}  {view.label(k)}") for k in sorted(changes, key=lambda k: -abs(changes[k]))[:args.top] if changes[k]]
    A, B = (g.label for g in view.groups)
    if not top:
        print("\nNo difference.")
        return data, bonds, changes
    print(f"\nThe {len(top)} residues that change most from {A} to {B}, by their largest change in points")
    lines = []
    for (size, what, signed), r, a, b in top:
        moved = sum(abs(x - y) for x, y in zip(a["region"], b["region"])) / 2 if a["region"] and b["region"] else None
        diff = lambda k: None if a[k] is None or b[k] is None else b[k] - a[k]
        lines.append([view.name(r), what, f"{size if signed is None else signed:{'' if signed is None else '+'}.1f}", value(moved), value(diff("rsa"), 1, "+"), value(diff("entropy"), 2, "+"), touched[r]])
    table(["residue", "largest change", "points", "region", "rel. ASA", "entropy", f"interactions >= {args.change:g}"], lines, left=2)
    if bonds:
        print(f"\nThe {len(bonds)} interactions that change most, % of models")
        extra = ["95% interval"] if view.interval else []
        table(["interaction", A, B, "difference", *extra], [[q.label, q.text(q.values[0]), q.text(q.values[1]), q.signed(q.change) + (" *" if q.flag else "  "),
              *([f"{q.signed(q.low)} to {q.signed(q.high)}"] if view.interval else [])] for q in bonds])
    total = sum(v[0][0] >= args.change for v in data)
    print(f"\nIn all, {total} of {len(data)} residues and {sum(abs(d) >= args.change for d in changes.values())} of {len(changes)} interactions change by {args.change:g} points or more.")
    if view.interval:
        clear = sum(view.bond(k, "", "").flag for k, d in changes.items() if abs(d) >= args.change)
        print(f"For {clear} of these interactions the 95% interval excludes 0; for the others, two sets of seeds could differ as much by chance.")
    return data, bonds, changes


def show_folder(view):
    """What one folder holds"""
    r, g = view.first, view.groups[0]
    print(f"\n{len(r.res)} residues: " + ", ".join(f"{c}:{v[0][1]}-{v[-1][1]}" for c, v in ((c, [k for k in r.res if k[0] == c]) for c in r.chains)))
    table(["results", "folder", "models", "settings"], [[PROGRAMS[p], v.folder, str(len(v.models)), ", ".join(f"{k} {q}" for k, q in v.settings.items() if q is not None)]
                                                        for p, v in r.parts.items()], left=4)
    share = {k: 100 * float(g.interaction(k).mean()) for k in r.found}
    rows = [view.bond(k, "", f"{SHORT[k[0]]:<11}  {view.label(k)}") for k in sorted(share, key=lambda k: abs(share[k] - 50)) if 10 <= share[k] <= 90][:view.args.top]
    if rows:
        print(f"\nThe {len(rows)} interactions that vary most (nearest to 50% of the models)")
        table(["interaction", "% of models", "when formed"], [[q.label, q.text(q.values[0]), q.detail] for q in rows])
    print("\nGive a residue (47), two (47 67), a range (47-55), a second folder to compare with, or --split 47 67 to see what changes with an interaction.")
    return rows


# ---------------------------------------------------------------- what is asked
def is_folder(text):
    return "," in text and not re.match(r"^[^/]*\d", text.split(",")[0]) or os.path.isdir(text.split(",")[0]) and not re.fullmatch(r"-?\d+", text.split(",")[0])


def is_residue(text):
    return bool(RESIDUE.fullmatch(text) or SPAN.fullmatch(text))


def one_residue(text, all_):
    """A residue as the user writes it -> (chain, number)"""
    m = RESIDUE.fullmatch(text)
    if not m:
        sys.exit(f"Cannot read the residue '{text}'; write 47, D47, ASP47 or A:47.")
    chain, name, num = m[1], m[2], m[3]
    hit = [r for v in all_ for r in v.res if r[1] == num and chain in (None, r[0])]
    if not hit:
        ends = ", ".join(f"{c}:{v[0]} to {v[-1]}" for c, v in ((c, [q for d, q in all_[0].res if d == c]) for c in all_[0].chains))
        sys.exit(f"There is no residue {text}; the results have {ends}.")
    if name:
        name = THREE.get(name.upper(), name.upper())
        right = [r for r in hit if any(v.res.get(r) == name for v in all_)]
        if not right:
            has = next(v.res[hit[0]] for v in all_ if hit[0] in v.res)
            sys.exit(f"Residue {hit[0][0]}:{hit[0][1]} is {has}, not {name}. " + "If the numbering of the results is not yours, --offset or --start changes it.")
        return right[0]
    return hit[0]


def many_residues(text, all_):
    """47-55 or 47,49,60-65 -> residues in order"""
    out = []
    for part in filter(None, text.split(",")):
        m = SPAN.fullmatch(part)
        if not m:
            out.append(one_residue(part, all_))
            continue
        lo, hi = int(m[2]), int(m[3])
        chain = m[1] or next((c for c, q in all_[0].res if lo <= int(re.match(r"-?\d+", q)[0]) <= hi), None)
        hit = [r for v in all_ for r in v.res if r[0] == chain and lo <= int(re.match(r"-?\d+", r[1])[0]) <= hi]
        if not hit:
            sys.exit(f"There is no residue in {part}." + (" Write the smaller number first." if hi < lo else ""))
        out += hit
    return list(dict.fromkeys(out))


def sort_out(p, args):
    """Tells the residues from the folders, also those that followed --split"""
    given, rest = args.what, []
    if args.split is not None:
        left, args.split = list(args.split), []
        while left and is_residue(left[0]) and not is_folder(left[0]) and len(args.split) < 2:
            args.split.append(left.pop(0))
        states = [*REGIONS, "exposed"]
        if len(args.split) == 2 and left and left[0].lower() in [*KINDS, "any"]:
            args.split.append(left.pop(0).lower())
        elif len(args.split) == 1 and left and (left[0].upper() in REGIONS or left[0].lower() == "exposed"):
            args.split.append(left.pop(0))
        elif len(args.split) != 2:
            p.error(f"--split takes two residues, e.g. --split 47 67, or one residue and one of {', '.join(states)}, e.g. --split 53 A")
        given = given + left
    folders, residues = [], []
    for text in given:
        pieces = [t for t in text.split(",") if t]
        (folders if is_folder(text) or not pieces or not all(map(is_residue, pieces)) else residues).append(text)
    if not folders:
        p.error("give the folder that holds the results" + (f"; there is no folder {given[-1]}" if len(given) > 1 else ""))
    if len(folders) > 2:
        p.error(f"at most two ensembles can be compared, and these were taken for folders: {' '.join(folders)}")
    return residues, folders


def label_of(text):
    names = [os.path.basename(os.path.abspath(t)) for t in text.split(",") if t]
    ends = {n.split("_", 1)[-1] for n in names}
    return names[0] if len(names) == 1 else ends.pop() if len(ends) == 1 else "ensemble"


def compare_settings(a, b, notes):
    """Warns when two ensembles were not analysed in the same way"""
    for p in PROGRAMS:
        if p in a.parts and p in b.parts:
            s, t = a.parts[p].settings, b.parts[p].settings
            diff = [k for k in dict.fromkeys([*s, *t]) if s.get(k) != t.get(k)]
            if diff:
                notes.append(f"{PROGRAMS[p]} were analysed with different settings, so a difference may come from these: "
                             + "; ".join(f"{k} {s.get(k)} in {a.text}, {t.get(k)} in {b.text}" for k in diff))
    both = [r for r in a.res if r in b.res]
    other = [r for r in both if a.res[r] != b.res[r]]
    if not both or len(other) > len(both) / 4:
        sys.exit(f"{a.text} and {b.text} do not have the same numbering: {len(other)} of the {len(both)} residues with the same number are not of the same type.")
    if other:
        notes.append(f"{len(other)} residues are not of the same type in both: " + ", ".join(f"{a.res[r]}{r[1]}{b.res[r]}" for r in other[:8]) + (" ..." if len(other) > 8 else ""))
    if len(both) < max(len(a.res), len(b.res)):
        notes.append(f"{len(a.res)} residues in {a.text} and {len(b.res)} in {b.text}; {len(both)} are in both")


def split_models(results, split):
    """The two groups of --split: (what it means, models that have it, models that do not, short name)"""
    all_ = [results]
    r = one_residue(split[0], all_)
    tag = lambda q: q[0] + q[1]
    if len(split) == 2 and (split[1].upper() in REGIONS or split[1].lower() == "exposed"):
        exposed = split[1].lower() == "exposed"
        program = "af3_ensemble_asa" if exposed else "af3_ensemble_phipsi"
        values = (results.exposed if exposed else results.phi).get(r)
        if values is None:
            sys.exit(f"--split: there are no {PROGRAMS[program]} results for {results.name(r)}.")
        has = values if exposed else regions(values, results.psi[r]) == REGIONS.index(split[1].upper())
        what = f"{results.name(r)} {'exposed' if exposed else 'in region ' + split[1].upper()}"
        short = f"{tag(r)}_{split[1].lower() if exposed else split[1].upper()}"
    else:
        q = one_residue(split[1], all_)
        if r == q:
            sys.exit("--split: the two residues are the same.")
        found = {k: [v for key, v in results.found.items() if key[0] == k and {v.a, v.b} == {r, q}] for k in KINDS}
        kinds = [k for k in KINDS if found[k]]
        asked = split[2] if len(split) == 3 else None
        if not kinds or asked in KINDS and not found[asked]:
            sys.exit(f"--split: {results.name(r)} and {results.name(q)} have no {'interaction' if not kinds else SHORT[asked]} in any model"
                     + (f"; they have: {', '.join(SHORT[k] for k in kinds)}." if kinds else "."))
        use = kinds if asked == "any" else [asked or kinds[0]]
        if asked == "any" and len({results.part_of(k) for k in use}) == 2:
            a, b = (results.part_of(k) for k in ("salt", "hbond"))
            names = [m for m in a.models if m in b.at]
            has = np.array([any(v.has[results.part_of(k).at[m]] for k in use for v in found[k]) for m in names])
        else:
            names, has = results.part_of(use[0]).models, np.any([v.has for k in use for v in found[k]], axis=0)
        what = f"{results.name(r)} - {results.name(q)} {'interaction' if asked == 'any' else SHORT[use[0]]}"
        short = f"{tag(r)}-{tag(q)}_{asked or use[0]}"
        program = None
    if program:
        names = results.parts[program].models
    return what, {m for m, h in zip(names, has) if h}, {m for m, h in zip(names, has) if not h}, short


def show_models(results, what, groups, paths):
    for g, path, word in zip(groups, paths, ("with", "without")):
        names = [m for m in results.models if m in g.keep]
        with open(path, "w") as fh:
            fh.writelines(f"{m}\n" for m in names)
        seeds = len({results.seed[m] or m for m in names})
        print(f"\n{len(names)} models {word} {what}, from {seeds} seeds" + (":" if names else ""))
        few = names if len(names) <= 20 else names[:10]
        print("\n".join(f"  {m}" for m in few) + (f"\n  ... all are in {path}" if len(few) < len(names) else ""))
    print(f"\nFull lists: {paths[0]} and {paths[1]}. --only of the other programs takes such a file.")


# ---------------------------------------------------------------- the files
def save_csv(path, view, rows):
    """The rows of one residue or a pair"""
    names = [g.label for g in view.groups]
    head = ["section", "what", *(f"{n}{s}" for n in names for s in ("", "_sd"))] + (["difference", "large_change"] if view.two else []) \
        + (["difference_low95", "difference_high95"] if view.interval else []) + ([] if view.two else ["detail"])
    f = lambda v: "" if v is None or v != v else f"{v:.3f}"
    write_csv(path, head, [[q.section, q.label.strip(), *(f(x) for v in q.values for x in (v or (None, None)))] + ([f(q.change), "yes" if q.flag else "no"] if view.two else [])
                           + ([f(q.low), f(q.high)] if view.interval else []) + ([] if view.two else [q.detail]) for q in rows if not q.label.startswith("none")])


def save_list_csv(path, view, data):
    f = lambda v: "" if v is None or v != v else f"{v:.3f}"
    get = lambda s: [s["rsa"], s["sd"], s["exposed"], *(s["region"] or [None] * 4), s["entropy"], *(s[k] for k in KINDS)]
    what = ["rsa_mean", "rsa_sd", "percent_exposed", *(f"percent_{q}" for q in REGIONS), "phipsi_entropy", "salt_bridges_per_model", "hbonds_per_model", "hydrophobic_per_model"]
    write_csv(path, ["chain", "number", "residue", *(f"{w}_{g.label}" for g in view.groups for w in what)],
              [[*r, next(g.r.res[r] for g in view.groups if r in g.r.res), *(f(x) for s in v for x in get(s))] for r, v in data])


def save_ranking_csv(paths, view, data, changes):
    save_list = [(v[1], v[2:]) for v in data]
    save_list_csv(paths[0], view, save_list)
    def ends(k):
        return [SHORT[k[0]], *k[1], view.name(k[1]).split()[0].split(":")[-1], k[3] if k[0] == "hbond" else "", *k[2], view.name(k[2]).split()[0].split(":")[-1], k[4] if k[0] == "hbond" else ""]
    A, B = view.groups
    write_csv(paths[1], ["kind", "chain_1", "number_1", "residue_1", "atom_1", "chain_2", "number_2", "residue_2", "atom_2", f"percent_{A.label}", f"percent_{B.label}", "difference"],
              [[*ends(k), f"{100 * A.interaction(k).mean():.1f}", f"{100 * B.interaction(k).mean():.1f}", f"{changes[k]:+.1f}"] for k in sorted(changes, key=lambda k: -abs(changes[k]))])


# ---------------------------------------------------------------- the plots
class Canvas:
    """One 16:9 page"""
    def __init__(self, view, args, below):
        from matplotlib.figure import Figure
        self.view, self.args = view, args
        self.fig = Figure(figsize=SCREEN, layout="constrained")
        page_title(self.fig, args.title, "\n".join(textwrap.wrap(re.sub(r"(?<![\d.])1 models", "1 model", below), int(13.5 * SCREEN[0]))))
        self.styles = [(FIRST, "o"), (SECOND, "D")] if view.two else [(BLUE, "o")]

    def who(self):
        return [dot(c, f"{g.label} ({g.n})", m, **({"mec": BLACK, "mew": .6} if c == SECOND else {})) for g, (c, m) in zip(self.view.groups, self.styles)]

    def histogram(self, ax, samples, step, low, xlabel, least=None):
        """Percentage of the models of each group along a value"""
        from matplotlib.ticker import MaxNLocator
        full = [v for v in samples if v is not None and len(v)]
        if not full:
            return self.empty(ax, "no data")
        low, top = min([low] + [step * np.floor(v.min() / step) for v in full]), max(max(v.max() for v in full), least or 0)
        bins = np.arange(low, top + step * 1.01, step)
        for v, (colour, _), k in zip(samples, self.styles, range(2)):
            if v is not None and len(v):
                weights = np.full(len(v), 100 / len(v))
                ax.hist(v, bins, weights=weights, color=colour, alpha=.3 if self.view.two else .75, lw=0)
                if self.view.two:
                    ax.hist(v, bins, weights=weights, histtype="step", color=colour, lw=1.8, ls=("-", (0, (4, 1.5)))[k])
        ax.set_xlabel(xlabel); ax.set_ylabel("Models (%)"); grid(ax, "y")
        ax.set_xlim(bins[0], bins[-1]); ax.xaxis.set_major_locator(MaxNLocator(6))

    @staticmethod
    def empty(ax, text):
        ax.text(.5, .5, text, transform=ax.transAxes, ha="center", va="center")
        ax.set_xticks([]); ax.set_yticks([])

    def frequencies(self, ax, rows, title, names):
        """Bars for one group, two linked marks for two"""
        if not rows:
            self.empty(ax, "no interaction")
            return ax.set_title(title)
        y = np.arange(len(rows))[::-1]
        values = np.array([[np.nan if v is None else v[0] for v in q.values] for q in rows])
        if self.view.two:
            ax.hlines(y, values.min(1), values.max(1), color=BLACK, alpha=.35, lw=2)
            for k, (colour, mark) in enumerate(self.styles):
                ax.plot(values[:, k], y, mark, color=colour, ms=7 if k else 8, mec=BLACK, mew=.6)
        else:
            ax.barh(y, values[:, 0], color=[COLOURS[q.key[0]] for q in rows], height=.65)
        ax.set_yticks(y); ax.set_yticklabels(names)
        ax.set_ylim(-.7, max(len(rows), 8) - .3) if len(rows) >= 8 else ax.set_ylim(len(rows) - 8.3, len(rows) - .3)
        percentages(ax, "x"); ax.set_xlim(-3 if self.view.two else 0, 103); ax.set_xlabel("Models (%)"); grid(ax, "x"); ax.set_title(title)

    def kinds(self, rows):
        used = dict.fromkeys(q.key[0] for q in rows)
        return [] if self.view.two else [patch(COLOURS[k], SHORT[k]) for k in KINDS if k in used]

    def save(self, stem, handles):
        if handles:
            legend(self.fig, self.fig.axes[0], handles)
        for f in self.args.formats:
            self.fig.savefig(f"{stem}.{f}", dpi=300)


def pretty(text):
    return re.sub(r"\b([A-Z]{3}) (-?\d)", lambda m: m[1].capitalize() + m[2], text).replace("->", "→")


def groups_text(view):
    return " and ".join(f"{g.label} ({g.n} models)" for g in view.groups)


def bars_of(view, rows, most):
    """The interactions of a page, the most frequent ones, or those that change most"""
    rows = [q for q in rows if q.key]
    size = (lambda q: -abs(q.change or 0)) if view.two else (lambda q: -q.values[0][0])
    keep = sorted(rows, key=size)[:most]
    return sorted(keep, key=lambda q: (list(KINDS).index(q.key[0]), size(q))), len(rows)


def draw_residue(view, args, stem, r, rows):
    name = pretty(view.name(r))
    shown, total = bars_of(view, rows, 18)
    page = Canvas(view, args, f"{name}, {groups_text(view)}. Left: φ and ψ, one point per model. Middle: relative ASA. Right: its interactions"
                  + (f", the {len(shown)} of {total} that {'change most' if view.two else 'are the most frequent'}." if len(shown) < total else "."))
    a, b, c = page.fig.subplots(1, 3, gridspec_kw={"width_ratios": [1.15, .85, 1]})
    rama_axes(a); a.set_xlabel("φ (°)"); a.set_ylabel("ψ (°)"); a.set_title("Backbone")
    points = [(g.per_residue("phi", r), g.per_residue("psi", r)) for g in view.groups]
    if any(p is not None and len(p) and not np.isnan(p + q).all() for p, q in points):
        for k, ((phi, psi), (colour, mark)) in enumerate(zip(points, page.styles)):
            if phi is not None and len(phi):
                a.scatter(phi, psi, s=(38, 14)[k], color=colour, marker=mark, alpha=float(np.clip(6 / len(phi) ** .5, .15, .8)), lw=0, rasterized=True, zorder=2)
    else:
        a.text(0, 0, "no φ/ψ", ha="center", va="center")
    page.histogram(b, [g.per_residue("rsa", r) for g in view.groups], 5, 0, "Relative ASA (%)", 30)
    limit = view.first.limit()
    b.axvline(limit, color=BLACK, lw=1, ls=(0, (2, 2))); b.set_title(f"Exposure (dotted: {limit:g}%)")
    page.frequencies(c, shown, "Interactions", [("" if not view.two else {"salt": "salt: ", "hbond": "", "hydrophobic": "hydrophobic: "}[q.key[0]]) + pretty(view.label(q.key, r)) for q in shown])
    page.save(stem, page.who() if view.two else page.kinds(shown))


def draw_pair(view, args, stem, r, q, rows):
    names = [pretty(view.name(s)) for s in (r, q)]
    shown, total = bars_of(view, rows, 14)
    where = next((k for kind in KINDS for k in [x.key for x in shown] if k[0] == kind), None)
    always = where and any(view.values(g, where, "always") is not None for g in view.groups)
    page = Canvas(view, args, f"{names[0]} and {names[1]}, {groups_text(view)}. Left: the interactions between them. Middle: "
                  + (f"distance of the {SHORT[where[0]]}{' ' + pretty(view.label(where)) if where[0] == 'hbond' else ''}, {'in all models' if always else 'in the models that have it'}." if where else "no distance, as they do not interact.")
                  + " Right: relative ASA of each.")
    grid_ = page.fig.add_gridspec(2, 3, width_ratios=[1.1, 1, .9])
    a, b = page.fig.add_subplot(grid_[:, 0]), page.fig.add_subplot(grid_[:, 1])
    page.frequencies(a, shown, "Interactions", [pretty(view.label(x.key)) if x.key[0] == "hbond" else SHORT[x.key[0]] for x in shown])
    if where:
        data = [view.values(g, where, "always" if always else "distance") for g in view.groups]
        data = [None if v is None else v[~np.isnan(v)] for v in data]
        full = [v for v in data if v is not None and len(v)]
        span = max(v.max() for v in full) - min(v.min() for v in full)
        step = next(s for s in (.05, .1, .2, .5, 1, 2, 5) if span / s <= 40 or s == 5)
        page.histogram(b, data, step, step * np.floor(min(v.min() for v in full) / step), "Distance (Å)")
        if where[0] != "hbond":
            limit = view.groups[0].r.part_of(where[0]).settings[where[0] + "_cutoff"]
            if b.get_xlim()[0] < limit < b.get_xlim()[1]:
                b.axvline(limit, color=BLACK, lw=1, ls=(0, (2, 2)))
                b.set_title(f"Distance (dotted: cutoff, {limit:g} Å)")
        if not b.get_title():
            b.set_title("Distance")
    else:
        page.empty(b, "no interaction"); b.set_title("Distance")
    for k, (s, name) in enumerate(zip((r, q), names)):
        ax = page.fig.add_subplot(grid_[k, 2])
        page.histogram(ax, [g.per_residue("rsa", s) for g in view.groups], 5, 0, "Relative ASA (%)", 30); ax.set_title(name)
    page.save(stem, page.who() if view.two else page.kinds(shown))


def draw_list(view, args, stem, data):
    page = Canvas(view, args, f"{len(data)} residues, {groups_text(view)}. Top: relative ASA, mean and SD. Middle: entropy of φ and ψ. Bottom: hydrogen bonds per model.")
    axes = page.fig.subplots(3, 1, sharex=True)
    x = np.arange(len(data))
    get = lambda k, name: np.array([np.nan if v[k][name] is None else v[k][name] for _, v in data], float)
    for k, (colour, mark) in enumerate(page.styles):
        move = (k - .5) * .25 if view.two else 0
        edge = dict(mec=BLACK, mew=.6) if colour == SECOND else {}
        axes[0].errorbar(x + move, get(k, "rsa"), get(k, "sd"), fmt=mark, color=colour, ms=6, lw=1.2, **edge)
        axes[1].plot(x + move, get(k, "entropy"), mark, color=colour, ms=6, **edge)
        axes[2].plot(x + move, get(k, "hbond"), mark, color=colour, ms=6, **edge)
    for ax, label in zip(axes, ("Relative ASA (%)", "Entropy (nats)", "H-bonds")):
        ax.set_ylabel(label); grid(ax, "y"); ax.set_ylim(min(0, ax.get_ylim()[0]), None)
    step = int(np.ceil(len(data) / 26))
    axes[2].set_xticks(x[::step]); axes[2].set_xticklabels([pretty(view.name(r)) for r, _ in data[::step]], rotation=0 if len(data) <= 18 else 60)
    axes[2].set_xlim(-.7, len(data) - .3)
    page.save(stem, page.who() if view.two else [])


def draw_ranking(view, args, stem, data, bonds):
    top = [v for v in data if v[0][0] > 0][:20]
    bonds = bonds[:20]
    page = Canvas(view, args, f"What differs most between {groups_text(view)}. Left: the {len(top)} residues with the largest change, and what changes. Right: the {len(bonds)} interactions that change most.")
    a, b = page.fig.subplots(1, 2)
    y = np.arange(len(top))[::-1]
    a.barh(y, [v[0][0] for v in top], color=BLUE, height=.65)
    a.set_yticks(y); a.set_yticklabels([pretty(view.name(v[1])) for v in top])
    a.set_ylim(-.7, max(len(top), 8) - .3); grid(a, "x")
    for k, v in zip(y, top):
        inside = v[0][0] > 45
        a.annotate(pretty(v[0][1]), (v[0][0], k), (-4 if inside else 4, 0), textcoords="offset points", va="center", ha="right" if inside else "left", fontsize=8.5, color="#FFFFFF" if inside else BLACK)
    a.set_xlim(0, 100); a.set_xlabel("Largest change (points)"); a.set_title("Residues")
    page.frequencies(b, bonds, "Interactions", [f"{SHORT[q.key[0]]}: {pretty(view.label(q.key))}" if q.key[0] != "hbond" else pretty(view.label(q.key)) for q in bonds])
    page.save(stem, page.who())


# ---------------------------------------------------------------- PyMOL and ChimeraX
def find_models(text, groups):
    """For each group, {model: path}. One folder serves both groups; two folders, with a comma, are for the first and the second"""
    folders = [t for t in text.split(",") if t]
    if not folders or len(folders) > len(groups):
        sys.exit(f"--pymol and --chimerax take the folder of the models{', or two with a comma and no space' if len(groups) == 2 else ''}.")
    out = []
    for top in folders:
        found = {}
        for d, _, files in os.walk(top, followlinks=True):
            for f in sorted(files):
                name, kind = os.path.splitext(f)
                if kind.lower() in (".cif", ".pdb") and (plain(name) not in found or name.endswith("_H")):  # with hydrogens when there are both
                    found[plain(name)] = os.path.abspath(os.path.join(d, f))
        out.append(found)
    return out * (len(groups) // len(out))


def typical(view, g, keys, residues, files):
    """The model whose interactions and phi/psi regions are nearest to the percentages of its group; the first one when several are"""
    names = [m for m in g.r.models if all(m in p.at for p in g.r.parts.values()) and (g.keep is None or m in g.keep) and m in files]
    if not names:
        sys.exit(f"--pymol, --chimerax: none of the models of {g.label} is there; a file must have the name of its model, e.g. "
                 f"{next(m for m in g.r.models if g.keep is None or m in g.keep)}.cif")
    score, tie = np.zeros(len(names)), np.zeros(len(names))
    for k in keys:
        v = g.r.found.get(k)
        if v is not None:
            has = v.has[[g.r.part_of(k[0]).at[m] for m in names]]
            score += abs(has - has.mean())
    for r in residues:
        if r in g.r.phi:
            rows = [g.r.parts["af3_ensemble_phipsi"].at[m] for m in names]
            where = regions(g.r.phi[r][rows], g.r.psi[r][rows])
            score += 1 - np.array([(where == q).mean() for q in range(-1, 4)])[where + 1]
        if r in g.r.rsa:
            x = g.r.rsa[r][[g.r.parts["af3_ensemble_asa"].at[m] for m in names]]
            tie += abs(x - np.median(x))
    return names[np.lexsort((tie, score.round(6)))[0]]


def common_core(a, b):
    """Residues whose CA superpose best in two models: the half that fits best, found by iteration, then all those within 2 A"""
    both = [r for r in a if r in b]
    if len(both) < 4:
        sys.exit("--pymol, --chimerax: the two models have fewer than 4 residues in common, too few to superpose them.")
    X, Y = np.array([a[r] for r in both]), np.array([b[r] for r in both])

    def apart(use):
        x, y = X[use].mean(0), Y[use].mean(0)
        u, _, v = np.linalg.svd((Y[use] - y).T @ (X[use] - x))
        turn = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ v))]) @ v
        return np.linalg.norm((Y - y) @ turn - (X - x), axis=1)
    best = None
    for k in range(0, len(both), max(1, len(both) // 20)):  # from each stretch of the chain, to not depend on one start
        use = np.arange(k, min(k + max(4, len(both) // 10), len(both)))
        if len(use) < 4:
            continue
        for _ in range(20):
            d = apart(use)
            new = np.sort(np.argsort(d)[:max(4, len(both) // 2)])
            if np.array_equal(new, use):
                break
            use = new
        if best is None or np.sort(d)[:len(both) // 2].sum() < best[0]:
            best = np.sort(d)[:len(both) // 2].sum(), d
    core = np.flatnonzero(best[1] < 2)
    return [both[k] for k in core] if len(core) >= 4 else both


def read_model(path, results):
    """What to add to the residue numbers of a file to have those shown, for each chain, and the CA positions"""
    try:
        if path.lower().endswith(".cif"):
            ident, xyz = _cif_columns(path)
        else:
            with open(path) as fh:
                ident, xyz = _pdb_columns(fh)
        ok, atoms = _protein_atoms(ident)
        there = {(c, q): name for c, q, name, _ in atoms}
        ca = {(c, q): x for (c, q, _, name), x in zip(atoms, np.array(xyz[:3]).T[ok].astype(float)) if name == "CA"}
    except (ValueError, KeyError, OSError) as e:
        sys.exit(f"{path} cannot be read: {e}")
    split = lambda q: re.fullmatch(r"(-?\d+)(.*)", q).groups()
    out = {}
    for c in results.chains:
        mine = [(*split(q), name) for (d, q), name in results.res.items() if d == c]
        starts = [int(split(q)[0]) for d, q in there if d == c]
        tries = sorted({int(mine[0][0]) - s for s in starts}, key=abs)
        out[c] = next((s for s in tries if all(there.get((c, f"{int(q) - s}{x}")) == name for q, x, name in mine)), None)
        if out[c] is None:
            sys.exit(f"--pymol, --chimerax: chain {c} of {path} does not have the residues of the results.")
    renumbered = {(c, "".join([str(int(split(q)[0]) + out[c]), split(q)[1]])): x for (c, q), x in ca.items() if c in out}
    return out, {r: x for r, x in renumbered.items() if r in results.res}


class Scene:
    """What PyMOL or ChimeraX is to show"""
    def __init__(self, view, args, wanted, keys, colour_by=None):
        self.view, self.wanted, self.by = view, wanted, colour_by
        self.items = []
        files = find_models(args.pymol or args.chimerax, view.groups)
        for g, there in zip(view.groups, files):
            model = typical(view, g, keys, wanted, there)
            if self.items and self.items[0][3] == there[model]:
                print(f"\n{model} is the typical model of both, so it is shown once.")
                continue
            lines, partners, salt = [], [], set()
            for k in keys:
                v = g.r.found.get(k)
                at = g.r.part_of(k[0]).at[model] if v is not None else None
                if v is not None and v.has[at]:
                    ends = {frozenset([(k[1], a), (k[2], b)]): (k[0], k[1], a, k[2], b) for a, b in v.pairs[at]}
                    lines += [q for e, q in ends.items() if e not in salt]  # one line where a salt bridge is also a hydrogen bond
                    salt |= set(ends) if k[0] == "salt" else set()
                    partners += k[1:3]
            print(f"\nTypical model of {g.label}: {model}")
            shift, ca = read_model(there[model], g.r)
            self.core = common_core(self.ca, ca) if self.items else None
            self.ca = ca
            self.items.append((re.sub(r"\W+", "_", g.label) + "_model", g, model, there[model], shift, lines, list(dict.fromkeys([*wanted, *partners]))))
        self.sticks = list(dict.fromkeys(r for q in self.items for r in q[6]))

    def label(self, r):
        return pretty(self.view.name(r))

    def pymol(self, path, distances):
        rgb = lambda c: [int(c[k:k + 2], 16) / 255 for k in (1, 3, 5)]
        pick = lambda name, v: " or ".join(f"({name} and chain {c} and resi " + "+".join(q.replace("-", "\\-") for d, q in v if d == c) + ")" for c in dict.fromkeys(d for d, _ in v))
        atom = lambda name, r, a: f"{name} and chain {r[0]} and resi {r[1].replace('-', chr(92) + '-')} and name {a}"
        out = [f"# {' '.join(['af3_ensemble_query.py', *sys.argv[1:]])}".replace("\n", " "), "# Residue numbers are those of the query, also where the files have others", "bg_color white",
               *(f"set_color q_{k}, {[round(x, 3) for x in rgb(c)]}" for k, c in {**COLOURS, "second": ORANGE}.items())]
        for n, (name, g, model, file, shift, lines, _) in enumerate(self.items):
            out += ["", f"# {g.label}: {model}", f"cmd.load({json.dumps(file)}, {json.dumps(name)})"]
            out += [f"alter {name} and chain {c}, resi = str(resv + {s}) + resi.lstrip('-0123456789')" for c, s in shift.items() if s]
            out += [f"sort {name}"] if any(shift.values()) else []
            if n:
                out += ["# superposed on the residues that are alike in both", *(f"select {which}_fit, ({pick(which, self.core)}) and name CA" for which in (name, self.items[0][0])),
                        f"align {name}_fit, {self.items[0][0]}_fit, cycles=0", f"delete {name}_fit", f"delete {self.items[0][0]}_fit"]
            out += [f"hide everything, {name}", f"show cartoon, {name} and polymer", f"color {('grey80', 'q_second')[n]}, {name} and elem C"]
            if n or not self.by:
                out.append(f"set cartoon_transparency, 0.6, {name}")
            if self.by:
                out += [f"alter {name}, b = 0", *(f"alter {pick(name, [r])}, b = {v:.1f}" for r, v in self.by.items() if v >= .05),
                        f"spectrum b, white q_salt, {name} and name CA, minimum=0, maximum=100"]
            if self.sticks:
                here = [r for r in self.sticks if r in g.r.res]
                out += [f"show sticks, {pick(name, here)}", f"hide sticks, {name} and elem H and (neighbor elem C)", f"color {('grey40', 'q_second')[n]}, elem C and ({pick(name, here)}) and not name CA" if self.by
                        else f"color {('grey40', 'q_second')[n]}, elem C and ({pick(name, here)})", f"util.cnc({json.dumps(pick(name, here))})"]
            for kind in KINDS:
                for q in lines:
                    if q[0] == kind:
                        out.append(f"distance {name}_{kind}, ({atom(name, q[1], q[2])}), ({atom(name, q[3], q[4])}), mode=0")
                if any(q[0] == kind for q in lines):
                    out += [f"color q_{kind}, {name}_{kind}"] + ([] if distances else [f"hide labels, {name}_{kind}"])
        done = set()
        out.append("")
        for name, *_, shown in self.items:
            for r in shown if not self.by else ():
                if r not in done:
                    done.add(r); out.append(f"label {atom(name, r, 'CA')}, {json.dumps(self.label(r))}")
        out += ["set label_color, black", "set label_size, 18", "set dash_width, 3", "set dash_gap, 0.25", "set stick_radius, 0.15", "set float_labels, 1", "set ray_shadows, 0"]
        looked = self.sticks or [r for r, v in (self.by or {}).items() if v >= self.view.args.change]
        near = " or ".join(pick(q[0], [r for r in looked if r in q[1].r.res]) for q in self.items) if looked else ""
        out += [f"orient {near}", f"zoom {near}, 4"] if near else [f"orient {self.items[0][0]}"]
        with open(path, "w") as fh:
            fh.write("\n".join(out) + "\n")

    def chimerax(self, path, distances):
        out = ["# Residue numbers are those of the files; the labels have those of the query", "# Open it in a new ChimeraX window: the models are #1 and #2", "set bgColor white"]
        old = lambda r, shift: re.sub(r"^-?\d+", lambda m: str(int(m[0]) - shift[r[0]]), r[1])
        done, near = set(), []
        for n, (name, g, model, file, shift, lines, _) in enumerate(self.items, 1):
            pick = lambda v: f"#{n}" + "".join(f"/{c}:" + ",".join(old(r, shift) for r in v if r[0] == c) for c in dict.fromkeys(r[0] for r in v))
            out += ["", f"# {g.label}: {model}", f"open {json.dumps(file)} name {name}"]
            if n == 2:
                fit = [f"#{k}" + "".join(f"/{c}:" + ",".join(old(r, q[4]) for r in self.core if r[0] == c) for c in dict.fromkeys(r[0] for r in self.core)) + "@CA" for k, q in enumerate(self.items, 1)]
                out.append(f"align {fit[1]} toAtoms {fit[0]}")
            out += [f"hide #{n} atoms", f"show #{n} cartoons", f"color #{n} {('light gray', ORANGE)[n - 1]}"]
            if n == 2 or not self.by:
                out.append(f"transparency #{n} 60 target c")
            if self.by:
                low, high = (255, 255, 255), [int(VERMILLION[k:k + 2], 16) for k in (1, 3, 5)]
                for r, v in self.by.items():
                    if v >= .5:
                        mix = "".join(f"{round(a + (b - a) * min(v, 100) / 100):02x}" for a, b in zip(low, high))
                        out.append(f"color {pick([r])} #{mix} target c")
            if self.sticks:
                here = pick([r for r in self.sticks if r in g.r.res]); near.append(here)
                out += [f"show {here} atoms", f"style {here} stick", f"color {here} {('dim gray', ORANGE)[n - 1]} target a", f"color {here} byhetero target a", f"hide #{n} & HC atoms"]
            for kind, a, x, b, y in lines:
                out.append(f"distance {pick([a])}@{x} {pick([b])}@{y} color {COLOURS[kind]} radius 0.06 dashes 8")
            for r in self.items[n - 1][6] if not self.by else ():
                if r not in done:
                    done.add(r); out.append(f"label {pick([r])} residues text {json.dumps(self.label(r))} color black")
        out += ["", "view " + (" ".join(near) if not self.by else "")]
        if not distances:
            out.append("label delete pseudobonds")
        with open(path, "w") as fh:
            fh.write("\n".join(out).rstrip() + "\n")


def write_scene(view, args, stem, wanted, keys, colour_by=None, distances=False):
    scene = Scene(view, args, wanted, keys, colour_by)
    if args.pymol:
        scene.pymol(stem + ".pml", distances)
        print(f"Open it with: pymol {stem}.pml")
    if args.chimerax:
        scene.chimerax(stem + ".cxc", distances)
        print(f"Open it with: chimerax {stem}.cxc")


# ---------------------------------------------------------------- main
def run(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("what", nargs="*", help="residues and folders, in any order: 47, D47, A:47, 47-55 or 47,49; and one or two folders of results")
    p.add_argument("--split", nargs="+", metavar="WHAT", help="separate the models of one ensemble in two groups and compare them: --split 47 67 [salt|hbond|hydrophobic|any], "
                   "--split 53 A (or B, G, E), --split 47 exposed; see above")
    p.add_argument("--models", action="store_true", help="with --split: list the models of the two groups, and write them in two text files that --only of the other programs can read")
    p.add_argument("--names", nargs=2, metavar=("A", "B"), help="what to call the two ensembles, or the two groups of --split (default: the names of the folders; with, without)")
    p.add_argument("--change", type=float, default=10, metavar="POINTS", help="a change of this many points, or more, is large (default 10)")
    p.add_argument("--min", type=float, default=1, metavar="PERCENT", help="on the page of one residue, leave out the interactions in fewer than this percentage of the models (default 1)")
    p.add_argument("--top", type=int, default=15, metavar="N", help="how many residues and interactions are listed when no residue is given (default 15)")
    number = p.add_mutually_exclusive_group()
    number.add_argument("--start", metavar="N", help="number given to residue 1 of the results, for what is asked and all output: 25 renumbers chain A only, "
                        "A:25,B:3 the chains named; --start 25 does what --offset 24 does. Not needed when the results were already renumbered")
    number.add_argument("--offset", type=int, default=0, help="instead of --start: added to the residue numbers of all chains (default 0)")
    p.add_argument("--csv", action="store_true", help="also write what is shown as .csv")
    p.add_argument("--pymol", metavar="MODELS", help="write a PyMOL script (.pml) that shows a typical model of each ensemble or group; MODELS is the folder of the models. "
                   "When the two ensembles are in two folders, give both with a comma and no space")
    p.add_argument("--chimerax", metavar="MODELS", help="the same for ChimeraX (.cxc)")
    p.add_argument("-o", "--out", default="query_out", help="output folder of all files (default query_out)")
    p.add_argument("--overwrite", action="store_true", help="replace the files of an earlier run that asked the same")
    add_options(p)
    args = parse(p, argv, "query")
    if not args.what and not args.split:
        p.print_usage()
        sys.exit("Give a residue and a folder of results, e.g. af3_ensemble_query.py 47 results_full; --help explains the rest.")
    asked, folders = sort_out(p, args)
    if args.split and len(folders) == 2:
        p.error("--split goes with one ensemble")
    if args.models and not args.split:
        p.error("--models goes with --split, which says how to separate the models")
    if args.names and not args.split and len(folders) == 1:
        p.error("--names goes with two ensembles or --split")
    if args.names and args.names[0] == args.names[1]:
        p.error("--names: the two names must differ")
    if args.top < 1 or args.change <= 0 or not 0 <= args.min <= 100:
        p.error("--top must be 1 or more, --change above 0, and --min between 0 and 100")
    check_options(p, args)
    for top in filter(None, f"{args.pymol or ''},{args.chimerax or ''}".split(",")):
        if not os.path.isdir(top):
            p.error(f"--pymol and --chimerax take the folder of the models; there is no folder {top}")

    notes = []
    results = [Results(f, args, notes) for f in folders]
    if len(results) == 2:
        compare_settings(*results, notes)
    many = len(asked) > 2 or any("," in t or SPAN.fullmatch(t) for t in asked)
    wanted = list(dict.fromkeys(r for t in asked for r in many_residues(t, results))) if many else [one_residue(t, results) for t in asked]
    if len(asked) == 2 and not many and wanted[0] == wanted[1]:
        sys.exit("The two residues are the same.")
    short, split_name = [label_of(f) for f in folders], None
    if len(short) == 2 and short[0] == short[1]:
        short = ["A", "B"]
    if args.split:
        what, has, lacks, split_name = split_models(results[0], args.split)
        if not args.models and not (has and lacks):
            sys.exit(f"{'All' if has else 'None'} of the models have this: {what}. There is nothing to compare.")
        names = args.names or ("with", "without")
        groups = [Group(results[0], n, v) for n, v in zip(names, (has, lacks))]
        view = View(groups, args)
    else:
        names = args.names or short
        view = View([Group(r, n) for r, n in zip(results, names)], args)

    # the files, checked before the work
    tag = lambda r: r[0] + r[1]
    page = "-".join(map(tag, wanted)) if wanted and not many else re.sub(r"[^\w,-]+", "", ",".join(asked)) if many else "changes"
    name = re.sub(r"[^\w.,+-]+", "_", "_".join([page, "_vs_".join(short)] + ([f"split_{split_name}"] if split_name else [])))
    stem = os.path.join(args.out, name)
    overview = not wanted and not view.two
    scripts = [stem + e for e, v in ((".pml", args.pymol), (".cxc", args.chimerax)) if v]
    only_models = args.models and not wanted
    if overview or only_models:  # the plots and tables that the configuration file asks for are for the questions that have some
        args.formats = [f for f in args.formats if f not in args.from_config]
        args.csv = args.csv and not (only_models and "csv" in args.from_config)
    if overview and (args.formats or scripts):
        p.error("there is nothing to draw for a whole folder; give a residue, a second folder or --split")
    if only_models and (args.csv or args.formats or scripts):
        p.error("--models alone only lists the models; use --csv, --pymol, --chimerax and the plots without it, or give a residue")
    lists = [os.path.join(args.out, f"{'_vs_'.join(short)}_{split_name}_{w}.txt") for w in ("with", "without")] if args.models else []
    tables = [] if not args.csv else [stem + ".csv"] if wanted or overview else [stem + "_residues.csv", stem + "_interactions.csv"]
    if not args.overwrite:  # what the configuration file asks for does not stop a question that was asked before
        old = [f"{stem}.{f}" for f in args.formats if f in args.from_config and os.path.exists(f"{stem}.{f}")]
        args.formats = [f for f in args.formats if f"{stem}.{f}" not in old]
        if "csv" in args.from_config and any(map(os.path.exists, tables)):
            old, tables, args.csv = old + tables, [], False
        if old:
            notes.append(f"already written by an earlier run, and left as they were: {', '.join(old)}; --overwrite replaces them")
    files = lists + tables + scripts + [f"{stem}.{f}" for f in args.formats]
    there = [f for f in files if os.path.exists(f)]
    if there and not args.overwrite:
        sys.exit(f"{there[0]} exists already; add --overwrite, or choose another folder with -o.")
    if files:
        os.makedirs(args.out, exist_ok=True)

    # what is shown first
    if args.split:
        print(f"{folders[0]}, split by: {what} ({len(has)} models with it, {len(lacks)} without)")
        if 0 < min(len(has), len(lacks)) < 10:
            notes.append(f"one group has only {min(len(has), len(lacks))} models")
    elif view.two:
        print(f"{names[0]}: {folders[0]}, {len(results[0].models)} models\n{names[1]}: {folders[1]}, {len(results[1].models)} models")
        print(f"{view.shared} models are in both, so only the differences are given" if view.shared else
              "No model in common: 95% intervals from whole seeds resampled 1000 times" if view.interval else "A single seed: no interval can be computed")
    else:
        print(f"{folders[0]}, {len(results[0].models)} models")
    for t in notes:
        note(t)
    if args.models:
        show_models(results[0], what, view.groups, lists)

    if only_models:
        return
    if overview:
        rows = show_folder(view)
        if args.csv:
            save_csv(tables[0], view, rows)
    elif not wanted:
        data, bonds, changes = show_ranking(view)
        if args.csv:
            save_ranking_csv(tables, view, data, changes)
    elif many:
        data = show_list(view, wanted)
        if args.csv:
            save_list_csv(tables[0], view, data)
    else:
        plddt = [", ".join(dict.fromkeys(g.r.plddt.get(r) or "" for g in view.groups)).strip(", ") if not args.split else view.first.plddt.get(r) for r in wanted]
        print("\n" + paint("  and  ".join(view.name(r) + f" (chain {r[0]}{', pLDDT ' + v if v else ''})" for r, v in zip(wanted, plddt)), 1), end="")
        rows, remarks = view.residue(*wanted) if len(wanted) == 1 else view.pair(*wanted)
        show_rows(view, rows)
        if view.two:
            print(f"* {args.change:g} points or more ({ANGLE} degrees, {ENTROPY:g} nats)" + (", and an interval that excludes 0" if view.interval else ""))
        for t in remarks:
            note(t)
        if args.csv:
            save_csv(tables[0], view, rows)
    if scripts:
        if not wanted:
            write_scene(view, args, stem, [], [q.key for q in bonds], {v[1]: v[0][0] for v in data})
        elif many:
            size = view.changes() if view.two else {k: 100 * view.groups[0].interaction(k).mean() for k in view.first.found}
            write_scene(view, args, stem, wanted, [k for k in size if set(k[1:3]) & set(wanted) and abs(size[k]) >= (args.change if view.two else 50)])
        else:
            write_scene(view, args, stem, wanted, [q.key for q in rows if q.key], distances=len(wanted) == 2)
    if args.formats:
        import matplotlib
        with matplotlib.rc_context(STYLE):
            if not wanted:
                draw_ranking(view, args, stem, data, bonds)
            elif many:
                draw_list(view, args, stem, data)
            elif len(wanted) == 1:
                draw_residue(view, args, stem, wanted[0], rows)
            else:
                draw_pair(view, args, stem, *wanted, rows)
    if tables or scripts or args.formats:
        print("\nWritten: " + ", ".join(f for f in files if f not in lists))


def main(argv=None):
    try:
        run(sys.argv[1:] if argv is None else list(argv))
        sys.stdout.flush()
    except BrokenPipeError:  # the output was cut by head, or less was closed
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())


if __name__ == "__main__":
    main()
