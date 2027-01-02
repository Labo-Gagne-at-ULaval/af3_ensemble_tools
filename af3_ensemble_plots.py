#!/usr/bin/env python3
"""
The plots of af3_ensemble_sort.py, af3_ensemble_hbonds.py, af3_ensemble_contacts.py, af3_ensemble_asa.py, af3_ensemble_phipsi.py
and af3_ensemble_plddt.py.
It is not run by itself: these programs call it when --png, --svg or --pdf is given.

Every plot is drawn from the .csv files of the output folder, so it shows what these files hold. Colours are those of the
Okabe-Ito palette, or shades of its blue where a colour stands for a quantity.

Needs : matplotlib >= 3.5, and af3_ensemble_dedup.py and af3_ensemble_hbonds.py in the same folder
"""
import csv, json, os, re, sys, textwrap
from af3_ensemble_dedup import BLACK, BLUE, CORE_AREA, FORMATS, GREEN, ORANGE, OUT_AREA, SCREEN, SKY, STYLE, VERMILLION, YELLOW, page_title, runs
import numpy as np

STABLE, VARIABLE, RARE = BLUE, ORANGE, SKY  # in 90% of the models or more, in 10-90%, in fewer than 10%
CLASSES = [(90, 101, STABLE, "in 90% of the models or more"), (10, 90, VARIABLE, "in 10–90%"), (0, 10, RARE, "in fewer than 10%")]
FIRST, SECOND = BLACK, ORANGE  # the two ensembles of a comparison
PER_ROW = 100     # residues in one row of a plot along the sequence, unless that takes more than 4 rows
MODELS = "Models (%)"
MAD_SCALE = 1.4826  # makes the median absolute deviation equal to the SD when the values are normal
ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L",
       "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}
PLOTS = {"af3_ensemble_sort": ["scores"],
         "af3_ensemble_hbonds": ["hbonds_map", "hbonds_amides", "hbonds_variable", "hbonds_fingerprint", "compare_hbonds", "compare_residues"],
         "af3_ensemble_contacts": ["salt_bridges_arcs", "salt_bridges_distances", "salt_bridges_combinations", "hydrophobic_network", "hydrophobic_map",
                                   "hydrophobic_fingerprint", "compare_salt_bridges", "compare_hydrophobic"],
         "af3_ensemble_asa": ["asa_relative", "asa_raw", "asa_variable", "compare_asa"],
         "af3_ensemble_phipsi": ["phipsi_entropy", "ramachandran", "ramachandran_variable", "phipsi_map", "phipsi_regions", "compare_phipsi", "compare_ramachandran"],
         "af3_ensemble_plddt": ["plddt_mean", "plddt_median", "top_bottom"]}  # with several chains, followed by _ and the chain


# ---------------------------------------------------------------- the options of the programs
def plot_files(program):
    return [f"{n}.{e}" for n in PLOTS[program] for e in FORMATS]


def add_options(p):
    p.add_argument("--png", action="store_true", help="write the plots as PNG; without --png, --svg or --pdf there are no plots")
    p.add_argument("--svg", action="store_true", help="write the plots as SVG, with the text editable in Inkscape or Illustrator")
    p.add_argument("--pdf", action="store_true", help="write the plots as PDF; several of these options write several formats")
    p.add_argument("--title", help="title written on top of every plot, in quotes")


def check_options(p, args):
    """Stops before the work, not after, when the plots cannot be drawn"""
    args.formats = [f for f in FORMATS if getattr(args, f)]
    if args.title and not args.formats and "title" not in args.from_config:
        p.error("--title goes with --png, --svg or --pdf")
    if args.formats:
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            sys.exit("matplotlib is needed for --png, --svg and --pdf: pip install matplotlib")


def draw(args, program):
    """All the plots of one output folder"""
    if not args.formats:
        return
    import matplotlib
    done = []
    with matplotlib.rc_context(STYLE):
        page = Page(args, done)
        {"af3_ensemble_sort": scores, "af3_ensemble_hbonds": hbonds, "af3_ensemble_contacts": contacts, "af3_ensemble_asa": asa, "af3_ensemble_phipsi": phipsi,
         "af3_ensemble_plddt": plddt}[program](page)
    print(f"\nPlots ({', '.join(args.formats)}): {', '.join(done) or 'none'}")


# ---------------------------------------------------------------- what the plots share
class Page:
    """The output folder to draw, and the figures made of it"""
    def __init__(self, args, done):
        self.args, self.out, self.done = args, args.out, done
        with open(os.path.join(args.out, "report.json")) as fh:
            self.report = json.load(fh)
        folder = args.compare[0] if args.compare else args.out
        with open(os.path.join(folder, "report.json")) as fh:
            self.res = json.load(fh).get("residues", [])  # af3_ensemble_sort.py has none
        self.at = {tuple(r[:2]): k for k, r in enumerate(self.res)}
        self.chains = list(dict.fromkeys(r[0] for r in self.res))
        self.n = self.report["n_models"]

    def read(self, name, folder=None):
        with open(os.path.join(folder or self.out, name), newline="") as fh:
            return list(csv.DictReader(fh))

    def matrix(self, name, folder=None):
        """A table with one line per model: (names of the columns, values as models x columns)"""
        with open(os.path.join(folder or self.out, name), newline="") as fh:
            lines = list(csv.reader(fh))
        return lines[0][1:], np.array([[float(v or "nan") for v in line[1:]] for line in lines[1:]]).reshape(len(lines) - 1, -1)

    def figure(self, text, size=SCREEN):
        from matplotlib.figure import Figure
        fig = Figure(figsize=size, layout="constrained")
        text = re.sub(r"(?<![\d.])1 models", "1 model", text)
        page_title(fig, self.args.title, "\n".join(textwrap.wrap(text, int(13.5 * size[0]))))
        return fig

    def save(self, fig, name):
        for f in self.args.formats:
            fig.savefig(os.path.join(self.out, f"{name}.{f}"), dpi=300)
        self.done.append(name)

    def name(self, k, short=False):
        chain, number, res = self.res[k]
        return (f"{chain}:" if len(self.chains) > 1 else "") + (ONE.get(res, res) if short else res.capitalize()) + number

    def where(self, t, chain="chain", number="number"):
        return self.at[t[chain], t[number]]

    def rows(self, fig, shown, ylabel, below=1, shareheight=True):
        """Axes that follow the sequence, on as many rows as it takes. shown: the residues to cover. Gives (axes, residues of the row)"""
        lo, hi = min(shown), max(shown) + 1
        count = min(4, int(np.ceil((hi - lo) / PER_ROW)))
        long = int(np.ceil((hi - lo) / count))
        axes = fig.subplots(count, 1, squeeze=False, sharey=shareheight)[:, 0]
        out = []
        for k, ax in enumerate(axes):
            start = lo + k * long
            self.sequence(ax, start, start + long, label=k == count - 1)
            ax.set_ylabel(ylabel)
            out.append((ax, range(start, min(start + long, hi))))
        return out

    def sequence(self, ax, lo, hi, label=True, axis="x"):
        """Residue numbers on an axis, and a line between chains"""
        inside = range(lo, min(hi, len(self.res)))
        num = [int(re.sub(r"[A-Za-z]", "", self.res[k][1])) for k in inside]
        step = next(s for s in (5, 10, 20, 50, 100, 200, 500, 1000) if len(num) / s <= (14 if axis == "x" else 10) or s == 1000)
        ticks = [k for k, v in zip(inside, num) if v % step == 0]
        room = len(num) / 22 if len(self.chains) > 1 else 0
        ticks = [k for q, k in enumerate(ticks) if not any(0 < k - t < room for t in ticks[:q])]  # where a chain starts, two could overlap
        text = [":".join(self.res[k][:2]) if len(self.chains) > 1 else self.res[k][1] for k in ticks]
        if axis == "x":
            ax.set_xlim(lo - 1, hi); ax.set_xticks(ticks); ax.set_xticklabels(text)
        else:
            ax.set_ylim(lo - 1, hi); ax.set_yticks(ticks); ax.set_yticklabels(text)
        if label:
            (ax.set_xlabel if axis == "x" else ax.set_ylabel)("Residue")
        for k in inside:
            if k > lo and self.res[k][0] != self.res[k - 1][0]:
                (ax.axvline if axis == "x" else ax.axhline)(k - .5, color=BLACK, lw=.8, alpha=.5)


def legend(fig, ax, handles=None, ncols=6):
    """Below the plots"""
    import matplotlib
    if handles is None:
        handles = ax.get_legend_handles_labels()[0]
    if matplotlib.__version_info__ >= (3, 7):
        fig.legend(handles=handles, loc="outside lower center", ncols=ncols)
    else:
        ax.legend(handles=handles)


def patch(colour, label, **more):
    from matplotlib.patches import Patch
    return Patch(facecolor=colour, label=label, **more)


def dot(colour, label, marker="o", size=7, **more):
    from matplotlib.lines import Line2D
    return Line2D([], [], ls="none", marker=marker, ms=size, label=label, **{"mfc": colour, "mec": colour, **more})


def shades():
    """White to the blue of the palette, then to black: how many models"""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("blue", ["#FFFFFF", SKY, BLUE, BLACK])


def grid(ax, axis):
    ax.grid(axis=axis, color=BLACK, alpha=.12, lw=.6)
    ax.set_axisbelow(True)


def percentages(ax, axis="y", top=100):
    (ax.set_ylim if axis == "y" else ax.set_xlim)(0, top)
    (ax.set_yticks if axis == "y" else ax.set_xticks)([0, 25, 50, 75, 100])


def class_of(percent):
    return next(k for k, (low, high, *_) in enumerate(CLASSES) if low <= percent < high)


def column(table, start):
    """The full name of the column that begins so, e.g. percent_4.0A"""
    return next(c for c in table[0] if c.startswith(start))


def coupled(M, most):
    """The rows of M (interactions x models) that come and go together with others the most, at most `most`, in the order of a tree,
    and the order of the models"""
    from scipy.cluster.hierarchy import leaves_list, linkage
    share = M.mean(1)
    rows = np.where((share >= .03) & (share <= .97))[0]
    if len(rows) < 2 or M.shape[1] < 3:
        return None
    C = np.nan_to_num(np.corrcoef(M[rows].astype(float))) ** 2
    np.fill_diagonal(C, 0)
    rows = rows[np.sort(np.argsort(-C.sum(1), kind="stable")[:most])]
    X = M[rows].astype(float)
    if len(rows) > 2:
        rows = rows[leaves_list(linkage(np.clip(1 - np.corrcoef(X) ** 2, 0, None)[np.triu_indices(len(rows), 1)], "average", optimal_ordering=True))]
    models = leaves_list(linkage(M[rows].T.astype(float), "average", metric="cityblock", optimal_ordering=M.shape[1] <= 1500))
    return rows, models


def fingerprint(page, name, what, labels, M):
    """Interactions x models, filled where a model has the interaction"""
    found = coupled(M, 40)
    if found is None:
        print(f"{name}: fewer than two {what} change between the models, so this plot was skipped")
        return
    from matplotlib.colors import ListedColormap
    rows, models = found
    fig = page.figure(f"The {len(rows)} {what} that come and go together the most, among those in 3–97% of the models. Each column is a model; models "
                      "with the same interactions are side by side, so a block is a group of models that share a conformation.")
    ax, bar = fig.subplots(1, 2, gridspec_kw={"width_ratios": [6, 1]}, sharey=True)
    ax.imshow(M[np.ix_(rows, models)], aspect="auto", cmap=ListedColormap(["#FFFFFF", BLUE]), vmin=0, vmax=1, interpolation="nearest")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([labels[k] for k in rows], fontsize=min(9, 300 / len(rows)))
    ax.set_xlabel(f"Models ({M.shape[1]}), grouped by similarity"); ax.set_xticks([])
    for side in ("top", "right"):
        ax.spines[side].set_visible(True)
    for k in range(1, len(rows)):
        ax.axhline(k - .5, color=BLACK, alpha=.15, lw=.5)
    bar.barh(range(len(rows)), 100 * M[rows].mean(1), color=BLUE, height=.7)
    percentages(bar, "x"); bar.set_xlabel(MODELS); bar.tick_params(axis="y", length=0, labelleft=False); grid(bar, "x")
    legend(fig, ax, [patch(BLUE, "formed"), patch("#FFFFFF", "not formed", edgecolor=BLACK, lw=.6)])
    page.save(fig, name)


def incidence(page, table, key):
    """{interaction: row}, and which models (columns) have each"""
    at = {t["model"]: k for k, t in enumerate(page.read("models.csv"))}
    keys, pairs = {}, []
    for t in table:
        k = key(t)
        pairs.append((keys.setdefault(k, len(keys)), at[t["model"]]))
    M = np.zeros((len(keys), len(at)), bool)
    if pairs:
        M[tuple(np.array(pairs).T)] = True
    return keys, M


# ---------------------------------------------------------------- two ensembles
def frequencies_compared(page, name, what, label):
    """The frequencies of the interactions in both ensembles: one against the other, then the largest differences"""
    table = page.read(name + ".csv")
    if not table:
        return
    A, B = page.report["ensembles"]
    a, b = (np.array([float(t[c]) for t in table]) for c in [c for c in table[0] if c.startswith("percent_")])
    change = b - a
    low = np.array([[float(t["difference_low95"]), float(t["difference_high95"])] for t in table]) if "difference_low95" in table[0] else None
    top = [k for k in np.argsort(-np.abs(change), kind="stable")[:20] if change[k]]
    fig = page.figure(f"{what}: percentage of the models that have each one, {A} ({page.n[0]} models) against {B} ({page.n[1]} models)."
                      + (" Bars: 95% intervals, whole seeds resampled." if low is not None else
                         f" {page.report['shared_models']} models are in both ensembles." if page.report["shared_models"] else ""))
    parts = fig.add_gridspec(1, 3 if low is not None else 2, width_ratios=[1.15, 1, .6] if low is not None else [1, 1.05])
    ax = fig.add_subplot(parts[0])
    ax.plot([0, 100], [0, 100], color=BLACK, lw=.8, alpha=.5)
    ax.fill_between([0, 100], [-20, 80], [20, 120], color=BLACK, alpha=.06, lw=0)
    far = np.abs(change) >= 20
    ax.scatter(a[~far], b[~far], s=22, color=BLUE, alpha=.5, lw=0)
    ax.scatter(a[far], b[far], s=34, color=VERMILLION, marker="D", lw=0)
    ax.set_xlim(-3, 103); ax.set_ylim(-3, 103); ax.set_aspect("equal")
    ax.set_xlabel(f"{A}: models (%)"); ax.set_ylabel(f"{B}: models (%)")
    ax.set_title(f"All {len(table)}")
    ax = fig.add_subplot(parts[1])
    y = np.arange(len(top))[::-1]
    ax.hlines(y, a[top], b[top], color=BLACK, alpha=.35, lw=2)
    ax.plot(a[top], y, "o", color=FIRST, ms=7)
    ax.plot(b[top], y, "D", color=SECOND, ms=7, mec=BLACK, mew=.6)
    ax.set_yticks(y); ax.set_yticklabels([label(table[k]) for k in top])
    ax.set_ylim(-.7, max(len(top), 8) - .3)
    percentages(ax, "x"); ax.set_xlim(-3, 103); ax.set_xlabel(MODELS); grid(ax, "x")
    ax.set_title(f"The {len(top)} largest differences" if top else "No difference")
    if low is not None:
        q = fig.add_subplot(parts[2], sharey=ax)
        q.axvline(0, color=BLACK, lw=.8)
        q.hlines(y, low[top, 0], low[top, 1], color=BLUE, lw=2)
        q.plot(change[top], y, "o", color=BLUE, ms=6)
        q.tick_params(axis="y", labelleft=False, length=0); grid(q, "x")
        q.set_xlabel(f"{B} − {A} (points)"); q.set_title("Difference")
    legend(fig, ax, [dot(BLUE, "differs by less than 20 points", alpha=.6), dot(VERMILLION, "20 points or more", "D"), dot(FIRST, A), dot(SECOND, B, "D", mec=BLACK, mew=.6)])
    page.save(fig, name)


def profile_axes(page, fig, shown, heights):
    axes = fig.subplots(len(heights), 1, sharex=True, gridspec_kw={"height_ratios": heights})
    for k, ax in enumerate(axes):
        page.sequence(ax, min(shown), max(shown) + 1, label=k == len(heights) - 1)
        grid(ax, "y")
    return axes


def whole(page, table, name):
    """A column of a table, on the numbering of all residues, nan where there is none"""
    v = np.full(len(page.res), np.nan)
    for t in table:
        v[page.where(t)] = float(t[name] or "nan")
    return v


# ---------------------------------------------------------------- hydrogen bonds
def hbonds(page):
    from matplotlib.ticker import MaxNLocator
    if page.args.compare:
        end = lambda t, w: page.name(page.at[t[w + "_chain"], t[w + "_number"]]) + " " + t[w + "_atom"]
        frequencies_compared(page, "compare_hbonds", "Hydrogen bonds", lambda t: f"{end(t, 'donor')} → {end(t, 'acceptor')}")
        frequencies_compared(page, "compare_residues", "Pairs of residues linked by a hydrogen bond",
                             lambda t: f"{page.name(page.where(t, 'chain_1', 'number_1'))} – {page.name(page.where(t, 'chain_2', 'number_2'))}")
        return
    table, definition = page.read("hbonds.csv"), page.report["settings"]["definition"]
    if not table:
        print("No hydrogen bond, so no plot")
        return
    used = f"percent_{definition.replace('-', '_')}"
    don = [page.where(t, "donor_chain", "donor_number") for t in table]
    acc = [page.where(t, "acceptor_chain", "acceptor_number") for t in table]
    label = lambda t: f"{page.name(page.where(t, 'donor_chain', 'donor_number'))} {t['donor_atom']} → {page.name(page.where(t, 'acceptor_chain', 'acceptor_number'))} {t['acceptor_atom']}"

    # which residues are bonded
    fig = page.figure(f"Hydrogen bonds of {page.n} models ({definition} definition). Above the diagonal: between two backbones; helices run along the diagonal, "
                      "parallel strands beside it, antiparallel strands across it. Below: bonds of a side chain.")
    ax, right = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.5, 1]})
    best = {}
    for t, i, j in zip(table, don, acc):
        lower = t["type"] != "backbone-backbone"
        k = (max(i, j), min(i, j)) if lower else (min(i, j), max(i, j))
        best[k] = max(best.get(k, 0), float(t[used]))
    pairs_on_map(ax, page, best)
    totals = page.read("models.csv")
    v = np.array([int(t[f"n_{definition.replace('-', '_')}"]) for t in totals])
    right.hist(v, bins=np.arange(v.min(), v.max() + 2) - .5 if np.ptp(v) < 60 else 40, color=BLUE)
    right.set_xlabel("Hydrogen bonds in a model"); right.set_ylabel("Number of models"); grid(right, "y")
    right.set_title(f"{v.mean():.1f} ± {v.std(ddof=1) if len(v) > 1 else 0:.1f} hydrogen bonds per model (mean ± SD)")
    right.set_box_aspect(.8)
    right.xaxis.set_major_locator(MaxNLocator(8, integer=True)); right.yaxis.set_major_locator(MaxNLocator(6, integer=True))
    legend(fig, ax, class_handles())
    page.save(fig, "hbonds_map")

    # backbone N-H
    names = {t["model"]: k for k, t in enumerate(totals)}
    detail = [t for t in page.read("hbonds_per_model.csv") if t[definition] == "1"]
    kind = np.full((len(page.res), len(names)), 9)
    for t in detail:
        if t["donor_atom"] == "N":
            i, j = page.where(t, "donor_chain", "donor_number"), page.where(t, "acceptor_chain", "acceptor_number")
            near = page.res[i][0] == page.res[j][0] and 2 <= i - j <= 5
            q = 2 if t["acceptor_atom"] not in ("O", "OXT") else 0 if near else 1
            m = names[t["model"]]
            kind[i, m] = min(kind[i, m], q)
    parts = [(BLUE, "to a C=O 2 to 5 residues before (helix, turn)"), (ORANGE, "to another C=O (sheet and others)"), (GREEN, "to a side chain only")]
    share = np.array([(kind == q).mean(1) * 100 for q in range(3)])
    fig = page.figure(f"Backbone N–H: percentage of the {page.n} models in which it is the donor of a hydrogen bond ({definition} definition), by kind of acceptor. "
                      "Open bars are amides that are free in every model; Pro has no N–H (x). To set beside amide exchange or NMR data.")
    for ax, row in page.rows(fig, range(len(page.res)), MODELS):
        base = np.zeros(len(row))
        for (colour, text), v in zip(parts, share[:, row]):
            ax.bar(row, v, bottom=base, width=.85, color=colour, label=text); base += v
        pro = [k for k in row if page.res[k][2] == "PRO"]
        ax.plot(pro, [3] * len(pro), "x", color=BLACK, ms=4, mew=1, label="Pro")
        free = [k for k, b in zip(row, base) if b == 0 and page.res[k][2] != "PRO"]
        ax.bar(free, [3] * len(free), width=.6, color="#FFFFFF", edgecolor=BLACK, lw=.6, label="never bonded")
        percentages(ax); ax.set_ylim(0, 103); grid(ax, "y")
    legend(fig, ax)
    page.save(fig, "hbonds_amides")

    # the bonds that change most
    some = sorted((t for t in table if 10 <= float(t[used]) < 90), key=lambda t: abs(float(t[used]) - 50))[:36]
    if some:
        some.sort(key=lambda t: float(t[used]))
        fig = page.figure(f"The {len(some)} hydrogen bonds nearest to 50% of the {page.n} models. Where the two symbols lie far apart, most models that have the bond are outside "
                          "the published limits. †: the position of the hydrogen was a choice of the program that added it. " + ("NH*, OD*, OE*, O*: equivalent atoms taken together." if any("*" in t["donor_atom"] + t["acceptor_atom"] for t in some) else "") + "")
        axes = fig.subplots(1, 2)
        half = (len(some) + 1) // 2
        for ax, part in zip(axes, (some[-half:], some[:-half])):
            y = np.arange(len(part))
            strict, relaxed = (np.array([float(t[c]) for t in part]) for c in ("percent_strict", "percent_relaxed"))
            ax.hlines(y, strict, relaxed, color=BLACK, alpha=.35, lw=2)
            ax.plot(strict, y, "D", color=ORANGE, mec=BLACK, mew=.6, ms=8)
            ax.plot(relaxed, y, "o", color=BLUE, ms=6)
            if definition == "baker-hubbard":
                ax.plot([float(t[used]) for t in part], y, "s", color=GREEN, ms=7)
            ax.set_yticks(y); ax.set_yticklabels([label(t) + (" †" if t["donor_class"] != "fixed" else "") for t in part])
            ax.set_ylim(-.7, max(half, 6) - .3)
            percentages(ax, "x"); ax.set_xlim(-3, 103); ax.set_xlabel(MODELS); grid(ax, "x")
            ax.set_visible(bool(part))
        legend(fig, axes[0], [dot(BLUE, "relaxed limits"), dot(ORANGE, "strict limits of Mills & Dean", "D", mec=BLACK, mew=.6)]
               + ([dot(GREEN, "Baker–Hubbard", "s")] if definition == "baker-hubbard" else []))
        page.save(fig, "hbonds_variable")
    else:
        print("hbonds_variable: no bond is in 10-90% of the models, so this plot was skipped")

    # pairs of residues, so that a flip of a carboxylate or of a hydroxyl does not count as a change
    key = lambda t: tuple(sorted((page.where(t, "donor_chain", "donor_number"), page.where(t, "acceptor_chain", "acceptor_number"))))
    keys, M = incidence(page, detail, key)
    fingerprint(page, "hbonds_fingerprint", "pairs of residues linked by a hydrogen bond", [f"{page.name(i)} – {page.name(j)}" for i, j in keys], M)


def pairs_on_map(ax, page, percent):
    """A square of residues x residues with a dot for each pair {(x, y): %}, coloured by class"""
    n = len(page.res)
    ax.plot([-1, n], [-1, n], color=BLACK, lw=.8, alpha=.4)
    for q, (_, _, colour, _) in reversed(list(enumerate(CLASSES))):
        at = [k for k, v in percent.items() if class_of(v) == q]
        if at:
            ax.scatter(*np.array(at).T, s=(16, 16, 7)[q] * min(1.5, 180 / n), marker="so."[q] if q < 2 else "o", color=colour, lw=0, zorder=3)
    page.sequence(ax, 0, n); page.sequence(ax, 0, n, axis="y")
    ax.set_aspect("equal"); grid(ax, "both")
    for side in ("top", "right"):
        ax.spines[side].set_visible(True)


def class_handles():
    return [dot(colour, text, "soo"[q], (6, 6, 4)[q]) for q, (_, _, colour, text) in enumerate(CLASSES)]


# ---------------------------------------------------------------- salt bridges and hydrophobic interactions
def contacts(page):
    pair = lambda t, one="chain_1", two="number_1", three="chain_2", four="number_2": (page.where(t, one, two), page.where(t, three, four))
    acid = lambda t: pair(t, "acid_chain", "acid_number", "base_chain", "base_number")
    text = lambda ij: f"{page.name(ij[0])} – {page.name(ij[1])}"
    if page.args.compare:
        s = page.report["settings"]
        frequencies_compared(page, "compare_salt_bridges", f"Salt bridges ({s['salt_cutoff']:g} Å)", lambda t: text(acid(t)))
        frequencies_compared(page, "compare_hydrophobic", f"Hydrophobic interactions ({s['hydrophobic_cutoff']:g} Å)", lambda t: text(pair(t)))
        return
    salt_bridges(page, acid, text)
    hydrophobic(page, pair, text)


def salt_bridges(page, ends, text):
    from matplotlib.patches import Arc
    table, cutoff = page.read("salt_bridges.csv"), page.report["settings"]["salt_cutoff"]
    if not table:
        print("No salt bridge, so no plot of them")
        return
    pairs = [ends(t) for t in table]
    share = np.array([float(t[column(table, "percent_")]) for t in table])

    # arcs over the sequence
    n = len(page.res)
    fig = page.figure(f"Salt bridges of {page.n} models (cutoff {cutoff:g} Å) along the sequence. Above the line: in half of the models or more; below: in fewer than half. "
                      "The wider the arc, the more models have the bridge.")
    ax = fig.subplots()
    span = {True: 1., False: 1.}
    for (i, j), v in sorted(zip(pairs, share), key=lambda q: q[1]):
        up = v >= 50; span[up] = max(span[up], abs(i - j))
        ax.add_patch(Arc(((i + j) / 2, .0), abs(i - j), 2 * abs(i - j) ** .6, theta1=0 if up else 180, theta2=180 if up else 360,
                         color=CLASSES[class_of(v)][2], lw=.8 + 3.2 * v / 100, zorder=2 + v / 100))
    ax.axhline(0, color=BLACK, lw=1.2, zorder=4)
    used = sorted({k for p in pairs for k in p})
    negative = {p[0] for p in pairs}
    for group, colour, mark in (([k for k in used if k in negative], VERMILLION, "v"), ([k for k in used if k not in negative], BLUE, "^")):
        ax.plot(group, [0] * len(group), mark, color=colour, ms=8, mec="#FFFFFF", mew=.6, zorder=5, ls="none")
    page.sequence(ax, 0, n)
    high, deep = span[True] ** .6 * 1.05 + .6, span[False] ** .6 * 1.05 + .6
    room = .062 * (high + deep)
    spots = []  # the names, on several levels where residues are close to each other
    for k in used:
        level = next(q for q in range(12) if all(k - x > n / (32 if len(page.chains) == 1 else 24) for x, y in spots if y == q))
        spots.append((k, level))
    levels = max(q for _, q in spots) + 1
    ax.set_ylim(-deep - room * (levels + .6), high)
    for k, q in spots:
        y = -deep - room * (q + .3)
        ax.plot([k, k], [0, y], color=BLACK, lw=.4, alpha=.25, zorder=1)
        ax.text(k, y, page.name(k), ha="center", va="top", fontsize=9, color=BLACK, bbox=dict(fc="#FFFFFF", ec="none", pad=.6), zorder=2)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    from matplotlib.lines import Line2D
    legend(fig, ax, [Line2D([], [], color=c, lw=3.5 if q == 0 else 2.2 if q == 1 else 1.2, label=t) for q, (_, _, c, t) in enumerate(CLASSES)]
           + [dot(VERMILLION, "acid (−)", "v"), dot(BLUE, "base (+)", "^")])
    page.save(fig, "salt_bridges_arcs")

    # distances in all the models
    names, D = page.matrix("salt_bridges_distances_per_model.csv")
    order = np.argsort(-share, kind="stable")[:32]
    longest, step = 14., .25
    edges = np.arange(2, longest + step / 2, step)
    H = np.array([np.histogram(np.minimum(D[:, k], longest - 1e-6), edges)[0] for k in order]) * 100 / len(D)
    fig = page.figure(f"Distance between the charged groups, in all of the {page.n} models, whether they form a salt bridge or not. "
                      + (f"The {len(order)} most frequent of the {len(share)} bridges. " if len(share) > len(order) else "") + f"The last column holds all that is beyond {longest - step:g} Å. "
                      "Two separate dark areas are two conformations; one that lies on the cutoff is a bridge that is a matter of definition.")
    ax, bar = fig.subplots(1, 2, gridspec_kw={"width_ratios": [4, 1]}, sharey=True)
    image = ax.imshow(H, aspect="auto", cmap=shades(), extent=(2, longest, len(order) - .5, -.5), vmin=0, vmax=max(20, np.percentile(H[H > 0], 98)), interpolation="nearest")
    ax.axvline(cutoff, color=VERMILLION, lw=1.4, ls=(0, (4, 2)), label=f"cutoff, {cutoff:g} Å")
    ax.set_yticks(range(len(order))); ax.set_yticklabels([text(pairs[k]) for k in order], fontsize=min(9, 270 / len(order)))
    for k in range(1, len(order)):
        ax.axhline(k - .5, color=BLACK, alpha=.12, lw=.5)
    ax.set_xticks(range(2, int(longest) + 1, 1)); ax.set_xlabel("Shortest N···O distance (Å)")
    bar.barh(range(len(order)), share[order], color=[CLASSES[class_of(v)][2] for v in share[order]], height=.7)
    percentages(bar, "x"); bar.set_xlabel(f"Models within {cutoff:g} Å (%)"); bar.tick_params(axis="y", labelleft=False, length=0); grid(bar, "x")
    fig.colorbar(image, ax=ax, label="Models in each 0.25 Å step (%)", pad=.01, extend="max")
    legend(fig, ax, [ax.get_lines()[0]] + [patch(c, t) for _, _, c, t in CLASSES])
    page.save(fig, "salt_bridges_distances")

    # which bridges are there at the same time
    keys, M = incidence(page, page.read("salt_bridges_per_model.csv"), ends)
    f = 100 * M.mean(1)
    rows = [k for k in np.argsort(np.abs(f - 50), kind="stable") if 5 <= f[k] <= 95][:12]
    if len(rows) < 2:
        print("salt_bridges_combinations: fewer than two bridges are in 5-95% of the models, so this plot was skipped")
        return
    rows = sorted(rows, key=lambda k: f[k])
    kinds, count = np.unique(M[rows].T, axis=0, return_counts=True)
    order = np.argsort(-count, kind="stable")[:30]
    kinds, some = kinds[order], 100 * count[order] / page.n
    labels = [text(k) for k in keys]
    fig = page.figure(f"Which salt bridges are formed at the same time: the {len(rows)} bridges that vary most among the {page.n} models. Each column is a combination found in the models. "
                      f"The {len(order)} most frequent of {len(count)} combinations are shown; they cover {some.sum():.0f}% of the models.")
    parts = fig.add_gridspec(2, 2, width_ratios=[5, 1], height_ratios=[1, 1.4])
    ax = fig.add_subplot(parts[1, 0]); top = fig.add_subplot(parts[0, 0], sharex=ax); side = fig.add_subplot(parts[1, 1], sharey=ax)
    x, y = np.meshgrid(range(len(order)), range(len(rows)))
    on = kinds.T
    for k in range(0, len(rows), 2):
        ax.axhspan(k - .5, k + .5, color=BLACK, alpha=.05, lw=0)
    ax.plot(x[~on], y[~on], "o", color=BLACK, alpha=.15, ms=5, mew=0)
    for k, v in enumerate(kinds):
        there = np.where(v)[0]
        if len(there) > 1:
            ax.plot([k, k], [there[0], there[-1]], color=BLUE, lw=1.5, zorder=2)
    ax.plot(x[on], y[on], "o", color=BLUE, ms=8)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([labels[k] for k in rows]); ax.set_xticks([]); ax.tick_params(length=0)
    for q in ("left", "bottom"):
        ax.spines[q].set_visible(False)
    ax.set_xlim(-.7, len(order) - .3); ax.set_ylim(-.6, len(rows) - .4)
    top.bar(range(len(order)), some, color=BLUE, width=.7); top.set_ylabel("Models with\nthis combination (%)"); top.tick_params(axis="x", labelbottom=False, length=0); grid(top, "y")
    side.barh(range(len(rows)), f[rows], color=ORANGE, height=.6); percentages(side, "x"); side.set_xlabel("Models with\nthis bridge (%)")
    side.tick_params(axis="y", labelleft=False, length=0); grid(side, "x")
    legend(fig, ax, [dot(BLUE, "formed", size=8), dot(BLACK, "not formed", size=5, alpha=.2)])
    page.save(fig, "salt_bridges_combinations")


def spread_out(D, times=200):
    """Places on a page for nodes at graph distances D from each other (stress majorization)"""
    n = len(D)
    W = np.where(D > 0, 1 / np.where(D > 0, D, 1) ** 2, 0)
    J = np.eye(n) - 1 / n
    w, v = np.linalg.eigh(-J @ D ** 2 @ J / 2)
    X = v[:, -2:][:, ::-1] * np.sqrt(np.maximum(w[-2:][::-1], 1e-6)) + 1e-3 * np.random.default_rng(0).normal(size=(n, 2))
    V = np.linalg.pinv(np.diag(W.sum(1)) - W)
    for _ in range(times):
        d = np.linalg.norm(X[:, None] - X[None], axis=2)
        B = -W * D / np.where(d > 1e-9, d, 1)
        np.fill_diagonal(B, 0); np.fill_diagonal(B, -B.sum(1))
        X = V @ B @ X
    X -= X.mean(0)
    X = X @ np.linalg.svd(X, full_matrices=False)[2].T  # the longest direction across the page
    return X - X.min(0)


def lay_out(n, edges, wide, high):
    """Places for the nodes of a network: its separate parts side by side, the small ones above each other"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components, shortest_path
    i, j = np.array(edges).T
    G = coo_matrix((np.ones(len(i)), (i, j)), (n, n))
    D = shortest_path(G, directed=False, unweighted=True)
    count, part = connected_components(G, directed=False)
    X, columns = np.zeros((n, 2)), []  # columns: [left, width, height used]
    tall = None
    for p in np.argsort(-np.bincount(part), kind="stable"):
        at = np.where(part == p)[0]
        Y = spread_out(D[np.ix_(at, at)])
        w, h = Y.max(0)
        tall = tall or max(h, 1)
        c = next((c for c in columns[1:] if c[2] + h <= tall and w <= 1.3 * c[1]), None)
        if c is None:
            c = [columns[-1][0] + columns[-1][1] + .9 if columns else 0, w, 0]; columns.append(c)
        X[at] = Y + [c[0], c[2]]
        c[1], c[2] = max(c[1], w), c[2] + h + .9
    return (X - X.min(0)) / np.maximum(np.ptp(X, axis=0), 1e-9) * [wide, high]


def clear_up(X, room, times=400):
    """Moves apart the nodes that lie on each other. room: (width, height) of a node"""
    X = X.copy()
    i, j = np.triu_indices(len(X), 1)
    for _ in range(times):
        d = (X[i] - X[j]) / room
        gap = np.linalg.norm(d, axis=1)
        close = gap < 1
        if not close.any():
            break
        push = (d[close] / np.maximum(gap[close], 1e-6)[:, None] * (1 - gap[close])[:, None] / 2 + 1e-4) * room
        np.add.at(X, i[close], push); np.add.at(X, j[close], -push)
    return X


def hydrophobic(page, ends, text):
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    table, cutoff = page.read("hydrophobic.csv"), page.report["settings"]["hydrophobic_cutoff"]
    if not table:
        print("No hydrophobic interaction, so no plot of them")
        return
    pairs = [ends(t) for t in table]
    share = np.array([float(t[column(table, "percent_")]) for t in table])
    size = np.array([float(t["atom_pairs_mean"]) for t in table])
    partners = np.zeros(len(page.res))
    for (i, j), v in zip(pairs, share):
        partners[[i, j]] += v / 100

    # network
    links = [k for k in range(len(pairs)) if share[k] >= 10]
    if links:
        nodes = sorted({q for k in links for q in pairs[k]}); at = {q: k for k, q in enumerate(nodes)}
        edges = [(at[pairs[k][0]], at[pairs[k][1]]) for k in links]
        wide, high = 24., 11.2
        X = lay_out(len(nodes), edges, wide, high)
        X = clear_up(X, np.array([1.3, 1.05]) * min(1, (80 / len(nodes)) ** .5))
        ring = np.array([page.res[q][2] in ("PHE", "TYR", "TRP") for q in nodes])
        fig = page.figure(f"Network of the hydrophobic interactions of {page.n} models (cutoff {cutoff:g} Å). A line links two residues in contact in 10% of the models or more. Residues are "
                          "placed by their links, not by their position in space; the larger the symbol, the more partners the residue has.")
        ax = fig.subplots()
        for q, z in ((0, 1), (1, 2)):
            chosen = [e for e, k in zip(edges, links) if class_of(share[k]) == q]
            ax.add_collection(LineCollection([X[list(e)] for e in chosen], colors=CLASSES[q][2], lw=(1.6, 2)[q], linestyles=("solid", (0, (2, 1)))[q], alpha=(.55, .95)[q], zorder=z))
        area = 330 + 420 * partners[nodes] / partners.max()
        area = area * min(1, 80 / len(nodes))
        letters = max(len(page.name(q, short=True)) for q in nodes)
        for mask, mark, colour in ((~ring, "o", "#FFFFFF"), (ring, "s", YELLOW)):
            ax.scatter(*X[mask].T, s=area[mask], marker=mark, color=colour, edgecolor=BLACK, lw=.9, zorder=3)
        for (x, y), q in zip(X, nodes):
            ax.text(x, y, page.name(q, short=True), ha="center", va="center", fontsize=8 * min(1, (80 / len(nodes)) ** .5) * min(1, 4.5 / letters), zorder=4)
        (x0, y0), (x1, y1) = X.min(0), X.max(0)
        ax.set_xlim(x0 - 1, x1 + 1); ax.set_ylim(y0 - .8, y1 + .8); ax.axis("off")
        legend(fig, ax, [Line2D([], [], color=STABLE, lw=1.6, alpha=.6, label=CLASSES[0][3]), Line2D([], [], color=VARIABLE, lw=2, ls=(0, (2, 1)), label=CLASSES[1][3]),
                         dot("#FFFFFF", "aliphatic", mec=BLACK, size=9), dot(YELLOW, "aromatic", "s", mec=BLACK, size=9)])
        page.save(fig, "hydrophobic_network")

    # map
    fig = page.figure(f"Hydrophobic interactions of {page.n} models (cutoff {cutoff:g} Å). Above the diagonal: how often two residues are in contact. Below: how large the contact is, as the mean number of "
                      "pairs of atoms within the cutoff in the models that have it.")
    ax, right = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.5, 1]})
    pairs_on_map(ax, page, dict(zip(pairs, share)))
    i, j = np.array(pairs).T
    order = np.argsort(size)
    from matplotlib.colors import LinearSegmentedColormap
    ramp = LinearSegmentedColormap.from_list("size", ["#D6ECF9", SKY, BLUE, BLACK])
    points = ax.scatter(j[order], i[order], c=size[order], cmap=ramp, vmin=1, vmax=max(2, np.percentile(size, 98)), s=16 * min(1.5, 180 / len(page.res)), marker="s", lw=0, zorder=3)
    fig.colorbar(points, ax=ax, label="Below the diagonal: mean pairs of atoms", pad=.02, extend="max", shrink=.7)
    top = [k for k in np.argsort(-partners, kind="stable")[:25] if partners[k] > 0][::-1]
    firm = np.zeros(len(page.res))
    for p, v in zip(pairs, share):
        if v >= 90:
            firm[list(p)] += v / 100
    right.barh(range(len(top)), firm[top], color=STABLE, height=.72)
    right.barh(range(len(top)), (partners - firm)[top], left=firm[top], color=VARIABLE, height=.72)
    right.set_yticks(range(len(top))); right.set_yticklabels([page.name(k) for k in top]); right.set_ylim(-.6, len(top) - .4)
    right.set_xlabel("Partners in a model (mean)"); right.set_title("The residues with the most partners"); grid(right, "x")
    legend(fig, ax, class_handles() + [patch(STABLE, "partners in 90% or more"), patch(VARIABLE, "other partners")])
    page.save(fig, "hydrophobic_map")

    keys, M = incidence(page, page.read("hydrophobic_per_model.csv"), ends)
    fingerprint(page, "hydrophobic_fingerprint", "hydrophobic interactions", [text(k) for k in keys], M)


# ---------------------------------------------------------------- sorted models
def scores(page):
    """Each score in its own plot, from 0 to 1 with bins of 0.01 (pLDDT: 0 to 100, bins of 1), and up to the number of models, so that
    the plots of several jobs can be compared"""
    table, settings = page.read("models.csv"), page.report["settings"]
    groups = [(BLUE, "selected"), (ORANGE, "discarded")]
    folder, clash = np.array([t["folder"] for t in table]), np.array([float(t["has_clash"] or 0) == 1 for t in table])  # a clash: always discarded
    fig = page.figure(f"Scores of {page.n} models{', without the ions' if settings['discard_ions'] else ''}. A model is selected when it reaches all the cutoffs (dashed lines)"
                      + (f"; a ranking_score below 0 is always discarded ({page.report['n_negative_ranking_score']} here)" if page.report["n_negative_ranking_score"] else "")
                      + (f". The discarded statistics do not include {clash.sum()} models with has_clash=1" if clash.any() else "") + f". MAD_scaled: median absolute deviation × {MAD_SCALE}.")
    axes = fig.subplots(1, 5, sharey=True)
    axes[0].set_ylim(0, page.n)
    for ax, (key, label) in zip(axes, [("ranking_score", "ranking_score"), ("ptm", "pTM"), ("iptm", "ipTM"), ("plddt", "pLDDT"), ("fraction_disordered", "fraction_disordered")]):
        top = 100 if key == "plddt" else 1
        v = np.array([float(t[key] or "nan") for t in table])
        known = v[~np.isnan(v)]
        ax.set_xlabel(label); grid(ax, "y")
        ax.set_xlim(0, top); ax.set_xticks(np.linspace(0, top, 6))
        if not len(known):
            ax.text(.5, .5, "no value\n(single chain)" if key == "iptm" else "no value", transform=ax.transAxes, ha="center", va="center")
            continue
        edges = (np.arange(102) - .5) * top / 100  # a value with 2 decimals is in the middle of a bin
        ax.hist([v[(folder == g) & ~np.isnan(v)] for _, g in groups], edges, stacked=True, color=[c for c, _ in groups])
        cut = settings["cutoffs"].get(key)
        if cut is not None:
            inside = 0 <= cut <= top
            if inside:
                ax.axvline(cut, color=BLACK, lw=1.2, ls=(0, (4, 2)))
            ax.set_title(f"cutoff {cut:g}" + ("" if inside else " (outside the plot)"))
        out = int(((known < 0) | (known > top)).sum())
        white = dict(facecolor="#FFFFFF", alpha=.85, edgecolor="none", pad=1)  # keeps the text readable over a high bar or a cutoff
        y = .985
        for colour, g in groups:
            w = v[(folder == g) & ~np.isnan(v) & ~clash]
            without = clash.sum() if g == "discarded" else 0
            if not len(w) and not without:
                continue
            places = 2 if key == "plddt" else 3
            sd = f" ± {w.std(ddof=1):.{places}f}" if len(w) > 1 else ""
            mad = f" ± {MAD_SCALE * np.median(abs(w - np.median(w))):.{places}f}" if len(w) > 1 else ""
            ax.plot(.035, y - .012, "s", color=colour, ms=6, transform=ax.transAxes, clip_on=False, zorder=6)
            ax.text(.075, y, f"{g} ({len(w) + without})", transform=ax.transAxes, va="top", fontsize=8, weight="bold", bbox=white, zorder=5)
            lines = [f"Mean ± SD: {w.mean():.{places}f}{sd}", "Median ± MAD_scaled:", f"    {np.median(w):.{places}f}{mad}"] if len(w) else []
            lines += [f"without {without} with has_clash=1"] if without else []
            ax.text(.02, y - .03, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=8, linespacing=1.3, bbox=white, zorder=5)
            y -= .04 + .03 * len(lines)
        if out:  # a ranking_score goes from -100 to 1.5
            ax.text(.02, y, f"{out} outside the plot", transform=ax.transAxes, va="top", fontsize=8, style="italic", bbox=white, zorder=5)
    axes[0].set_ylabel("Models")
    legend(fig, axes[0], [patch(c, f"{g} ({(folder == g).sum()})") for c, g in groups])
    page.save(fig, "scores")


# ---------------------------------------------------------------- pLDDT
def plddt(page):
    """One page with the means and one with the medians, for each chain: all atoms, backbone, side chain"""
    table = page.read("per_residue_plddt.csv")
    for chain in page.chains:
        shown = np.array([k for k, r in enumerate(page.res) if r[0] == chain])
        for name, middle, spread in (("plddt_mean", "mean", "SD"), ("plddt_median", "median", "MAD_scaled")):
            note = f"; median absolute deviation × {MAD_SCALE}" if spread != "SD" else ""
            fig = page.figure(f"{middle.capitalize()} pLDDT (line) ± {spread} (gray{note}) of each residue{f' of chain {chain}' if len(page.chains) > 1 else ''} over {page.n} models. "
                              "Dotted lines: 90, 70 and 50. Values below 30 are not shown.")
            axes = fig.subplots(3, 1, sharex=True)
            for ax, (atoms, text) in zip(axes, [("pLDDT", "All heavy atoms"), ("backbone_pLDDT", "Backbone (N, CA, C)"), ("sidechain_pLDDT", "Side chain heavy atoms ; Gly use backbone pLDDT (o)")]):
                v, s = (whole(page, table, f"{q}_per_residue_{atoms}")[shown] for q in (middle, spread))
                if atoms == "sidechain_pLDDT":
                    gly = np.array([page.res[k][2] == "GLY" for k in shown])
                    v, s = (np.where(gly, whole(page, table, f"{q}_per_residue_backbone_pLDDT")[shown], t) for q, t in ((middle, v), (spread, s)))
                    seen = gly & (v >= 30)
                    ax.plot(shown[seen], v[seen], "o", mfc="#FFFFFF", mec=BLUE, mew=1.1, ms=4.5, zorder=3, clip_on=False)
                s = np.nan_to_num(s)  # a single model has none
                ax.fill_between(shown, v - s, v + s, color=BLACK, alpha=.17, lw=0)
                ax.plot(shown, v, color=BLUE, lw=1.4)
                for y in (90, 70, 50):
                    ax.axhline(y, color=BLACK, lw=.9, ls=":", alpha=.7, zorder=1)
                page.sequence(ax, shown[0], shown[-1] + 1, label=ax is axes[-1])
                ax.set_ylim(30, 100); ax.set_yticks([30, 50, 70, 90, 100])
                ax.set_ylabel("pLDDT"); ax.set_title(text)
            page.save(fig, name + (f"_{chain}" if len(page.chains) > 1 else ""))


    if page.report["top_bottom"]:
        top_bottom(page)


def top_bottom(page):
    """The best and the worst ranked models, or all of them, for each chain: RMSF with the core, and backbone pLDDT with the residues proposed for --exclude"""
    from matplotlib.lines import Line2D
    table, groups = page.read("top_bottom.csv"), page.report["top_bottom"]
    part, cutoff, low = f"{groups['percent']:g}", page.report["settings"]["core_cutoff"], page.report["settings"]["exclude_below"]
    lines = [(groups["columns"][g], colour, text) for g, colour, text in (("top", BLUE, f"{part}% top-ranked"), ("bottom", VERMILLION, f"{part}% bottom-ranked"), ("all", BLUE, "all models"))
             if g in groups["columns"]]
    what = f"All {page.n} models" if "all" in groups["columns"] else f"Top- and bottom-ranked {part}% of {page.n} models ({groups['n_models']} each)"
    marked = lambda start: {page.where(t) for t in table if t[column(table, start)] == "yes"}
    top = page.report["settings"]["rmsf_max"]
    core, out = marked("core_"), marked("exclude_backbone_") | marked("exclude_sidechain_")
    for chain in page.chains:
        shown = np.array([k for k, r in enumerate(page.res) if r[0] == chain])
        cut = top and any(np.nanmax(whole(page, table, f"RMSF_backbone_{name}")[shown], initial=0) > top for name, *_ in lines)
        fig = page.figure(f"{what}{f', chain {chain}' if len(page.chains) > 1 else ''}: backbone RMSF "
                          f"after superposition on the core, and mean backbone pLDDT (dotted lines: 90, 70 and 50).")
        axes = fig.subplots(2, 1, sharex=True)
        for ax, start, area, idx, title in ((axes[0], "RMSF_backbone", CORE_AREA, core, f"Backbone RMSF (N, CA, C) ; core: RMSF below {cutoff:g} Å over all models" + (f" ; values above {top:g} Å are cut" if cut else "")),
                                            (axes[1], "mean_per_residue_backbone_pLDDT", OUT_AREA, out, f"Mean backbone pLDDT (N, CA, C) ; exclude: backbone or side chain below {low} over all models")):
            stretches = runs(idx & set(shown.tolist()))
            for r in stretches:
                ax.axvspan(r[0] - .5, r[-1] + .5, **area, lw=0, zorder=0)
            for name, colour, _ in lines:
                ax.plot(shown, whole(page, table, f"{start}_{name}")[shown], color=colour, lw=1.5)
            page.sequence(ax, shown[0], shown[-1] + 1, label=ax is axes[-1])
            ax.set_title(title, pad=5 + 11 * limits(page, ax, stretches, len(shown)))
        if not core & set(shown.tolist()):
            axes[0].text(.5, .5, "no core found", transform=axes[0].transAxes, ha="center", va="center")
        axes[0].set_ylabel("RMSF (Å)"); axes[0].set_ylim(0, top); grid(axes[0], "y")
        for y in (90, 70, 50):
            axes[1].axhline(y, color=BLACK, lw=.9, ls=":", alpha=.7, zorder=1)
        axes[1].set_ylabel("pLDDT"); axes[1].set_ylim(30, 100); axes[1].set_yticks([30, 50, 70, 90, 100])
        legend(fig, axes[0], [Line2D([], [], color=c, lw=1.8, label=t) for _, c, t in lines] + [patch(a["color"], t, alpha=a["alpha"]) for a, t in ((CORE_AREA, "core"), (OUT_AREA, "exclude"))])
        page.save(fig, "top_bottom" + (f"_{chain}" if len(page.chains) > 1 else ""))


def limits(page, ax, stretches, length):
    """The first and last residue numbers of each stretch, above the axes, on as many levels as it takes. Returns how many"""
    number = lambda k: page.res[k][1]
    width = lambda text: (len(text) + 1) * length / 190
    wanted = []
    for r in stretches:
        a, b = number(r[0]), number(r[-1])
        if len(r) > 1 and r[-1] - r[0] > (width(a) + width(b)) / 2:
            wanted += [(r[0], a), (r[-1], b)]
        else:
            wanted.append(((r[0] + r[-1]) / 2, a if len(r) == 1 else f"{a}–{b}"))
    ends = []  # of the last text on each level
    for x, text in wanted:
        level = next((q for q, e in enumerate(ends) if x - width(text) / 2 > e), len(ends))
        ends[level:level + 1] = [x + width(text) / 2]
        ax.annotate(text, (x, 1), xycoords=("data", "axes fraction"), xytext=(0, 2 + 11 * level), textcoords="offset points", ha="center", va="bottom", fontsize=9)
    return len(ends)


# ---------------------------------------------------------------- ASA
def asa(page):
    limit = page.report["settings"]["exposed"]
    if page.args.compare:
        table = page.read("compare_asa.csv")
        A, B = page.report["ensembles"]
        shown = [page.where(t) for t in table]
        a, b, d = (whole(page, table, c) for c in (f"rsa_mean_{A}", f"rsa_mean_{B}", "rsa_difference"))
        sure = "rsa_difference_low95" in table[0]
        fig = page.figure(f"Relative ASA of each residue, mean of {A} ({page.n[0]} models) and of {B} ({page.n[1]} models)." + (" Bars: 95% intervals, whole seeds resampled." if sure else ""))
        axes = profile_axes(page, fig, shown, [1.5, 1])
        x = np.arange(len(a))
        axes[0].axhline(limit, color=VERMILLION, lw=1, ls=(0, (4, 2)), label=f"exposed above {limit:g}%")
        axes[0].plot(x, a, color=FIRST, lw=1.4, label=A); axes[0].plot(x, b, color=SECOND, lw=1.6, ls=(0, (4, 1.5)), label=B)
        axes[0].set_ylabel("Relative ASA (%)"); axes[0].set_ylim(0, max(100, np.nanmax([a, b]) * 1.04))
        far = np.abs(np.nan_to_num(d)) >= 10
        axes[1].bar(x, np.nan_to_num(d), color=np.where(far, VERMILLION, BLUE), width=.8)
        axes[1].axhline(0, color=BLACK, lw=.8)
        if sure:
            axes[1].vlines(x, whole(page, table, "rsa_difference_low95"), whole(page, table, "rsa_difference_high95"), color=BLACK, lw=.8)
        name_bars(page, axes[1], d, 8, 10, (whole(page, table, "rsa_difference_low95"), whole(page, table, "rsa_difference_high95")) if sure else (d, d))
        axes[1].set_ylabel(f"{B} − {A} (points)")
        legend(fig, axes[0], axes[0].get_legend_handles_labels()[0] + [patch(VERMILLION, "differs by 10 points or more"), patch(BLUE, "by less")])
        page.save(fig, "compare_asa")
        return
    table = page.read("asa.csv")
    shown = [page.where(t) for t in table]
    v = {c: whole(page, table, c) for c in ("rsa_mean", "rsa_min", "rsa_max", "asa_mean", "asa_sd", "asa_backbone_mean", "asa_sidechain_mean")}
    out = whole(page, table, column(table, "percent_exposed"))

    fig = page.figure(f"Relative solvent accessible surface area over {page.n} models: mean (bar) and range (line). Exposed: relative ASA above {limit:g}%.")
    groups = [(BLUE, "exposed in fewer than 10% of the models (buried)", out < 10), (ORANGE, "exposed in 10–90%", (out >= 10) & (out < 90)), (SKY, "exposed in 90% or more", out >= 90)]
    for ax, row in page.rows(fig, shown, "Relative ASA (%)"):
        x = np.array(row)
        for colour, text, mask in groups:
            q = x[mask[x]]
            ax.bar(q, v["rsa_mean"][q], width=.8, color=colour, label=text)
        ax.vlines(x, v["rsa_min"][x], v["rsa_max"][x], color=BLACK, lw=.8, label="range over the models")
        ax.axhline(limit, color=VERMILLION, lw=1, ls=(0, (4, 2)), label=f"{limit:g}%"); grid(ax, "y")
        ax.set_ylim(0, max(100, np.nanmax(v["rsa_max"]) * 1.03))
    legend(fig, ax, [patch(c, t) for c, t, _ in groups] + [q for q in ax.get_legend_handles_labels()[0] if q.get_label() in ("range over the models", f"{limit:g}%")])
    page.save(fig, "asa_relative")

    fig = page.figure(f"Solvent accessible surface area over {page.n} models: mean of the backbone and of the side chain, and SD of the whole residue (line).")
    for ax, row in page.rows(fig, shown, "ASA (Å²)"):
        x = np.array(row)
        ax.bar(x, v["asa_backbone_mean"][x], width=.8, color=ORANGE, label="backbone")
        ax.bar(x, v["asa_sidechain_mean"][x], bottom=v["asa_backbone_mean"][x], width=.8, color=BLUE, label="side chain")
        ax.vlines(x, np.maximum(v["asa_mean"] - v["asa_sd"], 0)[x], (v["asa_mean"] + v["asa_sd"])[x], color=BLACK, lw=.8, label="± SD")
        grid(ax, "y"); ax.set_ylim(0, np.nanmax(v["asa_mean"] + np.nan_to_num(v["asa_sd"])) * 1.05)
    legend(fig, ax)
    page.save(fig, "asa_raw")

    names, S = page.matrix("rsa_per_model.csv")
    if len(S) < 3:
        return
    where = [page.at[tuple(c.split(":")[:2])] for c in names]
    ends = {page.where(t) for t in table if t["chain_end"] == "yes"}
    order = [k for k in np.argsort(-np.nan_to_num(S.std(0)), kind="stable") if where[k] not in ends and S[:, k].std() > 0][:24]
    if not order:
        return
    order.sort(key=lambda k: where[k])
    fig = page.figure(f"The {len(order)} residues whose relative ASA varies most over {page.n} models, chain ends aside. The wider the shape, the more models; two bulges are two conformations.")
    ax = fig.subplots()
    shapes = ax.violinplot([S[:, k] for k in order], range(len(order)), widths=.9, showextrema=False, points=200)
    for q in shapes["bodies"]:
        q.set(facecolor=BLUE, alpha=.75, lw=0)
    ax.plot(range(len(order)), np.median(S[:, order], axis=0), "o", color="#FFFFFF", mec=BLACK, ms=6, label="median")
    ax.axhline(limit, color=VERMILLION, lw=1.2, ls=(0, (4, 2)), label=f"exposed above {limit:g}%")
    ax.set_xticks(range(len(order))); ax.set_xticklabels([page.name(where[k]) for k in order], rotation=45, ha="right")
    ax.set_ylim(0, None); ax.set_xlim(-.7, len(order) - .3); ax.set_ylabel("Relative ASA (%)"); grid(ax, "y")
    legend(fig, ax)
    page.save(fig, "asa_variable")


def name_bars(page, ax, values, most, least, tips):
    """Names on the tallest bars, those next to each other left out. tips: where a name goes when the bar points down, and up"""
    named = []
    for k in np.argsort(-np.abs(np.nan_to_num(values)), kind="stable"):
        if len(named) == most or not abs(np.nan_to_num(values[k])) >= least:
            break
        if all(abs(k - q) > len(values) / 22 for q in named):
            up = values[k] > 0
            ax.annotate(page.name(k), (k, tips[int(up)][k]), (0, 3 if up else -3), textcoords="offset points", ha="center", va="bottom" if up else "top", fontsize=9)
            named.append(k)
    ax.margins(y=.18)


# ---------------------------------------------------------------- phi and psi
def rama_axes(ax, labels=True):
    """The plot of phi and psi, with the limits of the four regions"""
    ax.set_xlim(-180, 180); ax.set_ylim(-180, 180); ax.set_aspect("equal")
    ax.set_xticks(range(-180, 181, 90)); ax.set_yticks(range(-180, 181, 90))
    line = dict(color=BLACK, lw=.8, alpha=.45, zorder=1)
    ax.plot([0, 0], [-180, 180], **line)
    for x, ys in (([-180, 0], (-75, 50)), ([0, 180], (-100, 100))):
        for y in ys:
            ax.plot(x, [y, y], **line)
    if labels:
        for text, x, y in (("A", -172, -68), ("B", -172, 168), ("G", 172, -93), ("E", 172, 168)):
            ax.text(x, y, text, ha="left" if x < 0 else "right", va="bottom" if y < 0 else "top", fontsize=10, fontweight="bold", alpha=.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(True)


def phipsi(page):
    if page.args.compare:
        phipsi_compared(page)
        return
    table = page.read("phipsi.csv")
    names, P = page.matrix("phi_per_model.csv")
    _, Q = page.matrix("psi_per_model.csv")
    where = np.array([page.at[tuple(c.split(":")[:2])] for c in names])
    kind = np.array([page.res[k][2] for k in where])
    wide = f"{page.report['settings']['entropy_bin']:g}"
    phi, psi, both = (whole(page, table, f"{a}_entropy_{wide}deg") for a in ("phi", "psi", "phipsi"))
    top = np.log(360 / float(wide))

    fig = page.figure(f"Entropy of φ and ψ over {page.n} models ({wide}° bins). 0: a single conformation; {np.log(2):.2f}: two, equally frequent; {top:.2f}: all angles alike.")
    for ax, row in page.rows(fig, where, "Entropy (nats)"):
        x = np.array(row)
        ax.axhline(np.log(2), color=BLACK, lw=.8, ls=(0, (4, 2)), alpha=.6, label="two equal conformations")
        ax.bar(x - .22, np.nan_to_num(phi[x]), width=.44, color=BLUE, label="φ"); ax.bar(x + .22, np.nan_to_num(psi[x]), width=.44, color=ORANGE, label="ψ")
        ax.set_ylim(0, max(1, 1.05 * np.nanmax([phi, psi]))); grid(ax, "y")
    legend(fig, ax)
    page.save(fig, "phipsi_entropy")

    # all residues of all models
    ok = ~np.isnan(P) & ~np.isnan(Q)
    glycine, proline = kind == "GLY", kind == "PRO"
    odd = ok & (P >= 0) & ~glycine
    fig = page.figure(f"φ and ψ of every residue in {page.n} models. A, B, G and E: the regions of the ABEGO classification. Highlighted: residues other than Gly with a positive φ.")
    ax, right = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.35, 1]})
    rama_axes(ax); ax.set_xlabel("φ (°)"); ax.set_ylabel("ψ (°)")
    faint = float(np.clip(12 / page.n ** .75, .06, .6))
    shown = [(ok & ~odd & ~glycine & ~proline, "o", BLUE, 14, faint, "other residues"), (ok & glycine, "^", GREEN, 24, min(1, 2 * faint), "Gly"),
             (ok & proline & ~odd, "s", ORANGE, 18, min(1, 2 * faint), "Pro"), (odd, "o", VERMILLION, 20, min(1, 3 * faint), "φ ≥ 0, not Gly")]
    for mask, mark, colour, s, alpha, _ in shown:
        ax.scatter(P[mask], Q[mask], s=s, marker=mark, color=colour, alpha=alpha, lw=0, rasterized=True, zorder=2)
    often = 100 * odd.mean(0)
    order = [k for k in np.argsort(-often, kind="stable") if often[k] > 0]
    listed = order[:25][::-1]
    right.barh(range(len(listed)), often[listed], color=VERMILLION, height=.7)
    right.set_yticks(range(len(listed))); right.set_yticklabels([page.name(where[k]) for k in listed])
    right.set_ylim(-.6, max(len(listed), 8) - .4); percentages(right, "x"); grid(right, "x"); right.set_xlabel("Models with φ ≥ 0 (%)")
    for y, k in enumerate(listed):
        if often[k] < 5:
            right.text(often[k] + 1, y, f"{often[k]:.2g}%", va="center", fontsize=9)
    right.set_title(f"Residues other than Gly with a positive φ ({len(order)}" + (f", the {len(listed)} most frequent)" if len(order) > len(listed) else ")"))
    legend(fig, ax, [dot(c, t, m, 7, mew=0, alpha=.8) for _, m, c, _, _, t in shown])
    page.save(fig, "ramachandran")

    # the residues that vary most, one plot each
    h = both[where]
    order = [k for k in np.argsort(-np.nan_to_num(h), kind="stable") if ok[:, k].all() and h[k] > 0][:8]
    if order:
        fig = page.figure(f"The {len(order)} residues whose φ and ψ have the highest entropy together, one point per model ({page.n} models). A, B, G and E: percentage of the models in each region.")
        small_ramas(page, fig, [(page.name(where[k]) + f"   S = {h[k]:.2f}", [(P[:, k], Q[:, k], BLUE, "o", float(np.clip(6 / page.n ** .5, .12, .8)), 12)]) for k in order])
        page.save(fig, "ramachandran_variable")

    # each angle along the sequence
    fig = page.figure(f"Where φ and ψ of each residue lie in {page.n} models: percentage of the models in each 5° step. A residue with two marks has two conformations; the scale goes round, so the top meets the bottom.")
    axes = fig.subplots(2, 1, sharex=True)
    lo, hi = where.min(), where.max() + 1
    for ax, V, name in zip(axes, (P, Q), "φψ"):
        H = np.full((72, hi - lo), np.nan)
        for k, q in enumerate(where):
            H[:, q - lo] = np.histogram(V[:, k][~np.isnan(V[:, k])], 72, (-180, 180))[0] * 100 / page.n
        image = ax.imshow(np.sqrt(H), aspect="auto", origin="lower", extent=(lo - .5, hi - .5, -180, 180), cmap=shades(), vmin=0, vmax=10, interpolation="nearest")
        page.sequence(ax, lo, hi, label=ax is axes[1])
        ax.set_yticks(range(-180, 181, 90)); ax.set_ylabel(f"{name} (°)"); ax.axhline(0, color=BLACK, lw=.5, alpha=.4)
    bar = fig.colorbar(image, ax=list(axes), pad=.01, label="Models in each 5° step (%), square root scale")
    ticks = [0, 1, 5, 10, 25, 50, 100]
    bar.set_ticks(np.sqrt(ticks)); bar.set_ticklabels([str(t) for t in ticks])
    page.save(fig, "phipsi_map")

    # regions
    fig = page.figure(f"Region of the Ramachandran plot, as the percentage of {page.n} models. A bar of several colours is a residue that changes conformation.")
    share = [whole(page, table, f"percent_{q}") for q in "ABGE"]
    for ax, row in page.rows(fig, where, MODELS):
        x, base = np.array(row), np.zeros(len(row))
        for v, (colour, text) in zip(share, REGION):
            v = np.nan_to_num(v[x])
            ax.bar(x, v, bottom=base, width=.9, color=colour, label=text); base += v
        percentages(ax)
    legend(fig, ax)
    page.save(fig, "phipsi_regions")


REGION = [(BLUE, "A, right-handed helix"), (SKY, "B, extended"), (VERMILLION, "G, left-handed helix"), (YELLOW, "E, extended, φ ≥ 0")]


def about(percent):
    """A percentage of the models without decimals, that does not say 0 or 100 when it is not"""
    return "<1" if 0 < percent < 1 else ">99" if 99 < percent < 100 else f"{percent:.0f}"


def small_ramas(page, fig, plots):
    """One Ramachandran plot per residue, with the percentage of the models of each layer in each region.
    plots: (title, [(phi, psi, colour, marker, alpha, size), ...])"""
    from af3_ensemble_phipsi import regions
    axes = fig.subplots(2, 4, sharex=True, sharey=True)
    for k, ax in enumerate(axes.ravel()):
        if k >= len(plots):
            ax.set_visible(False)
            continue
        title, layers = plots[k]
        rama_axes(ax, labels=False)
        for x, y, colour, mark, alpha, s in layers:
            ax.scatter(x, y, s=s, color=colour, marker=mark, alpha=alpha, lw=0, rasterized=True, zorder=2)
        found = [regions(*v[:2]) for v in layers]
        for q, (letter, x, y) in enumerate((("A", -174, -71), ("B", -174, -176), ("G", 174, -96), ("E", 174, -176))):
            if any((r == q).any() for r in found):
                ax.text(x, y, f"{letter} " + " → ".join(about(100 * (r == q).mean()) for r in found) + "%", ha="left" if x < 0 else "right", va="bottom", fontsize=9,
                        bbox=dict(fc="#FFFFFF", ec="none", alpha=.7, pad=.8), zorder=3)
        ax.set_title(title)
        if k % 4 == 0:
            ax.set_ylabel("ψ (°)")
        if k + 4 >= len(plots):
            ax.set_xlabel("φ (°)"); ax.tick_params(labelbottom=True)


def phipsi_compared(page):
    table = page.read("compare_phipsi.csv")
    A, B = page.report["ensembles"]
    wide = f"{page.report['settings']['entropy_bin']:g}"
    shown = [page.where(t) for t in table]
    get = lambda name: whole(page, table, name)
    fig = page.figure(f"φ and ψ of {A} ({page.n[0]} models) and {B} ({page.n[1]} models). Entropies with {wide}° bins. Bottom: percentage of the models that would have to change region of the Ramachandran plot for the two to agree.")
    axes = profile_axes(page, fig, shown, [1.4, 1, 1])
    x = np.arange(len(page.res))
    axes[0].plot(x, get(f"phipsi_entropy_{wide}deg_{A}"), color=FIRST, lw=1.4, label=A)
    axes[0].plot(x, get(f"phipsi_entropy_{wide}deg_{B}"), color=SECOND, lw=1.6, ls=(0, (4, 1.5)), label=B)
    axes[0].set_ylabel("Entropy of φ and ψ\ntogether (nats)"); axes[0].set_ylim(0, None)
    for name, sign, colour, move in (("phi", "φ", BLUE, -.22), ("psi", "ψ", ORANGE, .22)):
        axes[1].bar(x + move, np.nan_to_num(get(f"{name}_entropy_{wide}deg_difference")), width=.44, color=colour, label=sign)
    axes[1].axhline(0, color=BLACK, lw=.8); axes[1].set_ylabel(f"Entropy,\n{B} − {A}")
    change = get("region_change")
    axes[2].bar(x, np.nan_to_num(change), width=.8, color=GREEN); axes[2].set_ylabel("Change of\nregion (%)")
    axes[2].set_ylim(0, None); name_bars(page, axes[2], change, 8, 5, (change, change)); axes[2].set_ylim(0, max(10, axes[2].get_ylim()[1]))
    legend(fig, axes[0], [q for ax in axes[:2] for q in ax.get_legend_handles_labels()[0]])
    page.save(fig, "compare_phipsi")

    order = [k for k in np.argsort(-np.nan_to_num(change), kind="stable") if np.nan_to_num(change[k]) > 0][:8]
    if not order:
        print("compare_ramachandran: no residue changes region, so this plot was skipped")
        return
    data = []
    for folder in page.args.compare:
        names, P = page.matrix("phi_per_model.csv", folder)
        data.append(({page.at[tuple(c.split(":")[:2])]: k for k, c in enumerate(names)}, P, page.matrix("psi_per_model.csv", folder)[1]))
    fig = page.figure(f"The {len(order)} residues whose region of the Ramachandran plot changes most from {A} to {B}, one point per model. A, B, G and E: percentage of the models in each region, {A} → {B}.")
    small_ramas(page, fig, [(f"{page.name(k)}   {change[k]:.0f}% change", [(P[:, at[k]], Q[:, at[k]], colour, mark, float(np.clip(6 / len(P) ** .5, .15, .8)), s)
                                                                    for (at, P, Q), colour, mark, s in zip(data, (FIRST, SECOND), "oD", (30, 7 if page.report["shared_models"] else 16))]) for k in order])
    legend(fig, fig.axes[0], [dot(FIRST, A), dot(SECOND, B, "D")])
    page.save(fig, "compare_ramachandran")
