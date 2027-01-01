#!/usr/bin/env python3
"""Draws the figures of docs/ that explain the methods (method_*.png), from the results of the tutorial.

    python make_method_figures.py FOLDER    FOLDER is where the commands of docs/tutorial.md were run: it holds models/, models_H/,
                                            results_full/ and reduced/. Residues are numbered with --start 30.

The other pictures of this folder were written by the programs themselves.
"""
import csv, glob, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from af3_ensemble_asa import MAX_ASA
from af3_ensemble_dedup import BLACK, BLUE, Ensemble, GREEN, ORANGE, SKY, STYLE, VERMILLION, superpose

GREY = "#6B6B6B"
ELEMENT = {"C": "#8C8C8C", "N": BLUE, "O": VERMILLION, "S": ORANGE}
plt.rcParams.update({**STYLE, "font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11, "legend.fontsize": 10, "xtick.labelsize": 10, "ytick.labelsize": 10})


def read(*path):
    with open(os.path.join(ROOT, *path), newline="") as fh:
        return list(csv.DictReader(fh))


def save(fig, name):
    fig.savefig(os.path.join(HERE, name + ".png"), dpi=150, facecolor="white")
    plt.close(fig)


def bare(ax):
    ax.set_aspect("equal"); ax.axis("off")


def workflow():
    fig, ax = plt.subplots(figsize=(11, 5.0)); ax.set_xlim(0, 110); ax.set_ylim(0, 50); ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)

    def box(x, y, w, h, head, text, colour, fill="#FFFFFF"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fill, ec=colour, lw=1.6))
        ax.text(x + w / 2, y + h - 2.6, head, ha="center", va="center", fontsize=10.5, weight="bold")
        ax.text(x + w / 2, y + (h - 4) / 2, text, ha="center", va="center", fontsize=9.5, linespacing=1.4)

    def arrow(a, b, bend=0):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=15, lw=1.4, color=BLACK, connectionstyle=f"arc3,rad={bend}", shrinkA=2, shrinkB=2))

    box(2, 36, 19, 10, "AlphaFold 3 output", "seed-*_sample-*/", BLACK)
    box(2, 20, 19, 10, "models/", "models of one protein", BLACK)
    box(2, 4, 19, 10, "models_H/", "with hydrogens", BLACK)
    arrow((11.5, 36), (11.5, 30)); ax.text(13, 33, "af3_ensemble_sort.py", fontsize=9, va="center")
    arrow((11.5, 20), (11.5, 14)); ax.text(13, 17, "chimerax_addh_hbonds.py", fontsize=9, va="center")
    box(33, 4, 27, 42, "Measure", "", BLUE, "#EAF4FB")
    for k, (name, what) in enumerate((("af3_ensemble_asa.py", "solvent exposure"), ("af3_ensemble_phipsi.py", "backbone angles"),
                                      ("af3_ensemble_contacts.py", "salt bridges, hydrophobic"), ("af3_ensemble_hbonds.py", "hydrogen bonds"))):
        y = 32.5 - 9 * k
        ax.add_patch(Rectangle((35, y), 23, 7.6, fc="#FFFFFF", ec=BLUE, lw=.8))
        ax.text(46.5, y + 5.2, name, ha="center", va="center", fontsize=9.3); ax.text(46.5, y + 2.2, what, ha="center", va="center", fontsize=8.8, color=GREY)
    arrow((21, 25), (33, 25)); arrow((21, 9.3), (35, 9.3))
    box(72, 30, 34, 16, "Reduce", "af3_ensemble_dedup.py\nthe fewest models that represent all;\nmeasured interactions are kept", ORANGE, "#FDF5E3")
    arrow((60, 38), (72, 38)); ax.text(66, 39.2, "--keep-\ninteractions", fontsize=8.8, ha="center", va="bottom")
    box(72, 4, 34, 16, "Look up and compare", "af3_ensemble_query.py, --compare\na residue, a pair, two ensembles,\nor two groups of models", GREEN, "#E6F5F0")
    arrow((60, 12), (72, 12))
    arrow((89, 30), (89, 20)); ax.text(90.3, 25, "measure again with\n--only reduced/models", fontsize=9, va="center")
    save(fig, "method_workflow")


def reduction(ens):
    label = [int(r[1]) for r in ens.res]
    core = [i for i, q in enumerate(label) if 38 <= q <= 54 or 58 <= q <= 76 or 103 <= q <= 178]
    ca = {ens.rid[k]: k for k in np.where(ens.name == "CA")[0]}
    fit = np.array([ca[i] for i in core])
    pick = np.r_[np.linspace(0, len(ens.names) - 60, 14).astype(int), np.linspace(len(ens.names) - 50, len(ens.names) - 1, 14).astype(int)]
    X = superpose(ens.X[pick], fit)
    X = X[0] if isinstance(X, tuple) else X
    trace = X[:, [ca[i] for i in range(len(label))]]
    seen = trace[:, 5:150].reshape(-1, 3); mid = seen.mean(0)
    _, _, V = np.linalg.svd(seen - mid, full_matrices=False)
    P = (trace - mid) @ V[:2].T
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.9), width_ratios=[1.05, 1, 1.0]); fig.subplots_adjust(.01, .13, .99, .89, .07)
    ax = axes[0]; bare(ax)
    ax.set_title("1. Superpose on the core, compare the measured residues")
    q = np.array(label)
    for tr in P:
        for lo, hi, colour, w in ((38, 178, VERMILLION, .8), (38, 54, BLUE, 1), (58, 76, BLUE, 1), (103, 178, BLUE, 1)):
            s = (q >= lo) & (q <= hi)
            ax.plot(*tr[s].T, color=colour, lw=w, alpha=.6, solid_capstyle="round")
    ax.margins(.03)
    ax.legend(handles=[plt.Line2D([], [], color=BLUE, lw=2, label="core: superposed and measured"), plt.Line2D([], [], color=VERMILLION, lw=2, label="measured only")],
              loc="upper center", bbox_to_anchor=(.5, .02), ncols=2, columnspacing=1.2, handlelength=1.5)
    rng = np.random.default_rng(4)
    pts = np.concatenate([rng.normal((0, 0), (.42, .36), (60, 2)), rng.normal((2.2, .5), (.3, .4), (22, 2)), [[1.2, 1.9], [3.3, -1.0]]])
    D = np.linalg.norm(pts[:, None] - pts[None], axis=2); eps = .75
    kept, left = [], set(range(len(pts)))
    from af3_ensemble_dedup import select
    kept = list(select(D / eps, "cover", None)); kept = list(kept[0]) if np.ndim(kept[0]) else kept
    assert (D[:, kept].min(1) <= eps + 1e-9).all()
    ax = axes[1]; bare(ax); ax.set_title("2. Keep the fewest models that cover all the others")
    for k in kept:
        ax.add_patch(Circle(pts[k], eps, fc=SKY, ec=BLUE, alpha=.18, lw=1))
    ax.plot(*np.delete(pts, kept, 0).T, "o", color="#8C8C8C", ms=4.5, label="model, represented by a kept one"); ax.plot(*pts[kept].T, "o", color=BLUE, ms=8, mec="white", label="kept model")
    k = max(kept, key=lambda k: pts[k][0] - pts[k][1])
    ax.annotate("", pts[k] + [0, -eps], pts[k], arrowprops=dict(arrowstyle="-|>", color=BLACK, lw=1.2)); ax.text(pts[k][0] + .08, pts[k][1] - eps * .55, "eps", fontsize=11)
    ax.set_xlim(pts[:, 0].min() - 1, pts[:, 0].max() + 1); ax.set_ylim(pts[:, 1].min() - 1, pts[:, 1].max() + .95)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, .02), ncols=2, columnspacing=1.2, handletextpad=.4)
    ax = axes[2]; bare(ax); ax.set_title("3. Add back models for the states that were lost")
    grid = np.array([[1, 1, 1, 1, 1, 1], [1, 0, 1, 1, 0, 1], [0, 0, 0, 1, 0, 0], [1, 1, 1, 1, 0, 1]])
    names = ["H-bond 1", "salt bridge 2", "H-bond 3", "hydrophobic 4"]
    state = {0: BLUE, 2: BLUE, 3: VERMILLION, 4: VERMILLION}
    for r, row in enumerate(grid):
        for c, v in enumerate(row):
            ax.add_patch(Rectangle((c, -r), .86, .8, fc=BLACK if v else "white", ec="#8C8C8C", lw=.8, alpha=.75 if v else 1))
        ax.text(-.2, -r + .4, names[r], ha="right", va="center")
    for c in range(6):
        ax.text(c + .43, 1.0, "ABCDEF"[c], ha="center", weight="bold" if c in state else "normal", color=state.get(c, GREY))
        if c in state:
            ax.add_patch(Rectangle((c - .07, -3.08), 1, 3.96, fc="none", ec=state[c], lw=2.2))
    ax.text(1.85, -3.45, "Kept for their shape: A and C. Interaction 3 is then never formed,\nand 4 always is: D and E are added back.", ha="center", va="top", fontsize=10, linespacing=1.4)
    ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=BLACK, alpha=.75, label="formed"), Rectangle((0, 0), 1, 1, fc="white", ec="#8C8C8C", label="not formed"),
                       Rectangle((0, 0), 1, 1, fc="none", ec=BLUE, lw=2, label="kept"), Rectangle((0, 0), 1, 1, fc="none", ec=VERMILLION, lw=2, label="added back")],
              loc="upper center", bbox_to_anchor=(.45, .02), ncols=4, columnspacing=1, handlelength=1.1, handletextpad=.4)
    ax.set_xlim(-2.9, 6.6); ax.set_ylim(-4.7, 1.6)
    save(fig, "method_reduction")


def hbond():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5), width_ratios=[1, 1.15]); fig.subplots_adjust(.02, .13, .985, .9, .16)
    bare(ax); ax.set_title("What is measured")
    N, H, O, C = np.array([0, 0]), np.array([.97, .28]), np.array([2.88, .1]), np.array([3.85, -.65]); prev = np.array([-1.15, .65])
    for p, q in ((prev, N), (N, H)):
        ax.plot(*zip(p, q), color="#8C8C8C", lw=5, zorder=1, solid_capstyle="round")
    d = np.array([-(C - O)[1], (C - O)[0]]); d = d / np.linalg.norm(d) * .07
    for s in (-1, 1):
        ax.plot(*zip(O + s * d, C + s * d), color="#8C8C8C", lw=3, zorder=1)
    ax.plot(*zip(H, O), color=BLACK, lw=1.6, ls=(0, (3, 2)), zorder=1)
    for p, t, colour, r in ((prev, "C", ELEMENT["C"], .27), (N, "N", ELEMENT["N"], .3), (H, "H", "white", .19), (O, "O", ELEMENT["O"], .3), (C, "C", ELEMENT["C"], .27)):
        ax.add_patch(Circle(p, r, fc=colour, ec=BLACK, lw=1, zorder=3)); ax.text(*p, t, color=BLACK if t in "HC" else "white", ha="center", va="center", weight="bold", zorder=4)
    ax.annotate("", N + [0, -.75], O + [0, -.85], arrowprops=dict(arrowstyle="<|-|>", color=BLACK, lw=1.2)); ax.text(1.4, -.98, "donor–acceptor distance", ha="center", va="top")
    ax.text(1.72, .06, "H···acceptor", ha="center", va="top")
    a1, a2 = (np.degrees(np.arctan2(*(v - H)[::-1])) for v in (N, O))
    t = np.radians(np.linspace(a2, a1 + (360 if a1 < a2 else 0), 60)); ax.plot(H[0] + .5 * np.cos(t), H[1] + .5 * np.sin(t), color=VERMILLION, lw=2)
    ax.text(.95, .95, "angle donor–H···acceptor", color="#A84700", ha="center")
    t1, t2 = (np.degrees(np.arctan2(*(v - O)[::-1])) for v in (H, C))
    t = np.radians(np.linspace(t2, t1 - 360 if t1 > 0 else t1, 60)); ax.plot(O[0] + .52 * np.cos(t), O[1] + .52 * np.sin(t), color=VERMILLION, lw=2)
    ax.text(3.2, .62, "angle at the acceptor", color="#A84700", ha="left")
    ax.text(-.5, -.35, "donor", ha="center", va="top", color=GREY); ax.text(3.45, .27, "acceptor", ha="left", va="center", color=GREY)
    ax.set_xlim(-1.6, 5.1); ax.set_ylim(-1.6, 1.5)

    rows = [t for t in read("results_full", "hbonds", "hbonds_per_model.csv") if t["donor_atom"] == "N" and t["acceptor_atom"] == "O" and t["donor_number"] != "30"]
    rows = [rows[k] for k in np.random.default_rng(0).choice(len(rows), 12000, replace=False)]
    x, y = (np.array([float(t[c]) for t in rows]) for c in ("HA_distance", "DHA_angle"))
    strict, relaxed = (np.array([t[c] == "1" for t in rows]) for c in ("strict", "relaxed"))
    for s, colour, mark, text in ((~relaxed, "#8C8C8C", "x", ""), (relaxed & ~strict, ORANGE, "^", "bond by the relaxed limits only"), (strict, BLUE, "o", "bond by the strict limits too")):
        bx.plot(x[s], y[s], mark, color=colour, ms=3.2, alpha=.35, mew=.6 if mark == "x" else 0, rasterized=True)
    lines = ((2.23, 146, "#00527F", "-", "strict limits: 2.23 Å and 146°"), (2.63, 126, "#8A5F00", "--", "relaxed limits: 2.63 Å and 126°"))
    for d, a, colour, ls, _ in lines:
        bx.plot([d, d, 1.6], [180, a, a], color=colour, lw=1.8, ls=ls)
    bx.set_xlim(1.6, 3.6); bx.set_ylim(110, 180); bx.set_xlabel("H···O distance (Å)"); bx.set_ylabel("Angle N–H···O (°)")
    bx.set_title("Backbone N–H to backbone O, 12,000 bonds of the example")
    bx.legend(handles=[plt.Line2D([], [], marker=m, color=c, ls="none", ms=7, label=t) for m, c, t in (("o", BLUE, "strict bond"), ("^", ORANGE, "relaxed bond only"), ("x", "#8C8C8C", "Baker–Hubbard only"))]
              + [plt.Line2D([], [], color=c, ls=ls, lw=1.8, label=t) for _, _, c, ls, t in lines],
              loc="center right", bbox_to_anchor=(1.02, .5), handletextpad=.5)
    save(fig, "method_hbond")


BONDS = {"ASP": "CA-CB CB-CG CG-OD1 CG-OD2", "ARG": "CA-CB CB-CG CG-CD CD-NE NE-CZ CZ-NH1 CZ-NH2", "LEU": "CA-CB CB-CG CG-CD1 CG-CD2",
         "PHE": "CA-CB CB-CG CG-CD1 CG-CD2 CD1-CE1 CD2-CE2 CE1-CZ CE2-CZ"}


def contacts(ens):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.9)); fig.subplots_adjust(.02, .1, .98, .9, .05)
    number = {int(r[1]): i for i, r in enumerate(ens.res)}
    m = 0
    for ax, (one, two), title, usable, cutoff in ((axes[0], (76, 96), "Salt bridge: closest O and N of the charged groups, up to 4.0 Å", lambda r, a: a in ("OD1", "OD2", "NE", "NH1", "NH2"), 4.),
                                                  (axes[1], (79, 151), "Hydrophobic interaction: closest side-chain C or S, up to 5.0 Å", lambda r, a: a != "CA", 5.)):
        bare(ax); ax.set_title(title)
        at, sets = {}, []
        for q in (one, two):
            i = number[q]; mine = {ens.name[k]: ens.X[m, k] for k in np.where(ens.rid == i)[0]}
            use = {a for b in BONDS[ens.res[i][2]].split() for a in b.split("-")}
            sets.append((ens.res[i][2], {a: mine[a] for a in mine if a in use}))
        both = np.array([p for _, s in sets for p in s.values()]); mid = both.mean(0)
        _, _, V = np.linalg.svd(both - mid, full_matrices=False)
        flat = lambda p: (np.asarray(p) - mid) @ V[:2].T
        best = min(((np.linalg.norm(p - q), a, b) for a, p in sets[0][1].items() if usable(0, a) for b, q in sets[1][1].items() if usable(1, b)))
        for (res, s), q in zip(sets, (one, two)):
            for b in BONDS[res].split():
                u, v = (flat(s[a]) for a in b.split("-")); ax.plot(*zip(u, v), color="#8C8C8C", lw=4, zorder=1)
            for a, p in s.items():
                ax.add_patch(Circle(flat(p), .27, fc=ELEMENT[a[0]] if usable(0, a) or a[0] != "C" else "white", ec=BLACK, lw=1, zorder=3))
                if a[0] != "C":
                    ax.text(*flat(p), a[0], color="white", ha="center", va="center", fontsize=9.5, weight="bold", zorder=4)
            c, b = flat(s["CA"]), flat(s["CB"]); left = c[0] <= b[0]
            ax.text(c[0] + (-.4 if left else .4), c[1], f"{res.capitalize()}{q}", ha="right" if left else "left", va="center", weight="bold")
        u, v = flat(sets[0][1][best[1]]), flat(sets[1][1][best[2]])
        ax.plot(*zip(u, v), color=VERMILLION if cutoff == 4 else GREEN, lw=2.4, ls=(0, (2, 1.2)), zorder=2)
        w = (v - u) / np.linalg.norm(v - u); side = np.array([-w[1], w[0]]); side *= np.sign(side[1]) or 1
        ax.text(*((u + v) / 2 + side * .55), f"{best[0]:.1f} Å", ha="center", va="center", weight="bold", bbox=dict(fc="white", ec="none", pad=1), zorder=5)
        P = np.array([flat(p) for p in both]); lo, hi = P.min(0) - 1.9, P.max(0) + 1.9
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1] + 1.1, hi[1] - 1.1)
    fig.text(.5, .03, "Filled circles: the atoms that count for hydrophobic interactions (grey, carbon) or salt bridges (N, O). White: other atoms. Atoms of one model of the example, seen in projection.",
             ha="center", fontsize=9.5, color=GREY)
    save(fig, "method_contacts")


def asa():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8), width_ratios=[1.25, 1]); fig.subplots_adjust(.02, .22, .97, .9, .22)
    bare(ax); ax.set_title("Raw ASA: the surface traced by the centre of a probe")
    P = np.array([[0, 0], [2.4, .9], [4.7, .1], [7.1, .8], [2.1, -1.9], [5.0, -2.2], [3.6, -4.0]]); R = np.array([1.88, 1.64, 1.88, 1.46, 1.88, 1.88, 1.64]); w = 1.4
    colours = [SKY, SKY, SKY, SKY, "#D9D9D9", SKY, SKY]
    t = np.linspace(0, 2 * np.pi, 1440); exposed = []
    for k, (p, r) in enumerate(zip(P, R)):
        c = p + (r + w) * np.c_[np.cos(t), np.sin(t)]
        free = np.all([np.linalg.norm(c - q, axis=1) >= s + w - 1e-9 for j, (q, s) in enumerate(zip(P, R)) if j != k], axis=0)
        exposed.append(free); c = np.where(free[:, None], c, np.nan); ax.plot(*c.T, color=VERMILLION, lw=2.4, zorder=4)
    for k, (p, r) in enumerate(zip(P, R)):
        ax.add_patch(Circle(p, r, fc=SKY if exposed[k].any() else "#BFBFBF", ec=BLACK, lw=1, alpha=.9, zorder=2))
    hidden = [k for k in range(len(P)) if not exposed[k].any()]
    for k, a in ((0, 2.5), (1, 1.75), (3, .55), (5, -.3)):
        c = P[k] + (R[k] + w) * np.array([np.cos(a), np.sin(a)])
        ax.add_patch(Circle(c, w, fc="white", ec=GREY, lw=1, ls="--", zorder=3, alpha=.75)); ax.plot(*c, "o", color=VERMILLION, ms=5, zorder=5)
    for k in hidden:
        ax.text(*P[k], "buried", ha="center", va="center", fontsize=9.5, zorder=6)
    ax.set_xlim(-5.6, 13.6); ax.set_ylim(-8.2, 6.4)
    c = P[5] + (R[5] + w) * np.array([np.cos(-.3), np.sin(-.3)]); ax.text(c[0] + 1.7, c[1], "probe (water),\nradius 1.4 Å", va="center")
    ax.text(-5.4, -5.6, "atom", color=BLACK, va="center"); ax.annotate("", P[6] + [-1.5, -.5], (-3.7, -5.6), arrowprops=dict(arrowstyle="-", color=GREY, lw=1))
    ax.text(-5.4, -7.4, "surface that is counted", color="#A84700", va="center")
    ax.annotate("", (P[6] + (R[6] + w) * np.array([np.cos(-2), np.sin(-2)])), (.9, -7.35), arrowprops=dict(arrowstyle="-", color=GREY, lw=1))
    rows = {t["number"]: t for t in read("results_full", "asa", "asa.csv")}
    show = ["83", "96", "88", "76"]
    for k, q in enumerate(show):
        r = rows[q]; top, mean = MAX_ASA[r["residue"]], float(r["asa_mean"])
        bx.barh(k, top, .55, fc="white", ec=GREY, lw=1.2); bx.barh(k, mean, .55, color=SKY, ec=BLACK, lw=.8)
        bx.text(top + 5, k, f"{mean:.0f} of {top} Å²: {float(r['rsa_mean']):.0f}%", va="center")
    bx.set_yticks(range(len(show)), [f"{rows[q]['residue'].capitalize()}{q}" for q in show]); bx.invert_yaxis(); bx.set_xlim(0, 400); bx.set_xticks(range(0, 301, 100))
    bx.set_xlabel("ASA (Å²), mean over the 1000 models"); bx.set_title("Relative ASA: percentage of the residue's maximum")
    bx.legend(handles=[Rectangle((0, 0), 1, 1, fc=SKY, ec=BLACK, label="raw ASA"), Rectangle((0, 0), 1, 1, fc="white", ec=GREY, label="maximum (Tien et al. 2013)")], loc="upper center", bbox_to_anchor=(.4, -.17), ncols=2)
    save(fig, "method_asa")


def phipsi():
    psi = read("results_full", "phipsi", "psi_per_model.csv"); table = {t["number"]: t for t in read("results_full", "phipsi", "phipsi.csv")}
    fig = plt.figure(figsize=(12, 5)); g = fig.add_gridspec(3, 2, width_ratios=[1, 1.25], left=.065, right=.985, top=.89, bottom=.12, wspace=.2, hspace=.6)
    ax = fig.add_subplot(g[:, 0]); ax.set_aspect("equal")
    for x, y, w, h, colour in ((-180, -180, 180, 105, SKY), (-180, 50, 180, 130, SKY), (-180, -75, 180, 125, BLUE), (0, -100, 180, 200, VERMILLION), (0, -180, 180, 80, "#F0E442"), (0, 100, 180, 80, "#F0E442")):
        ax.add_patch(Rectangle((x, y), w, h, fc=colour, alpha=.3, lw=0))
    ax.axvline(0, color=BLACK, lw=1)
    for y, a, b in ((-75, -180, 0), (50, -180, 0), (-100, 0, 180), (100, 0, 180)):
        ax.plot([a, b], [y, y], color=BLACK, lw=1)
    for x, y, t, s in ((-90, 125, "B", "extended"), (-90, -12, "A", "right-handed helix"), (90, 0, "G", "left-handed helix"), (90, 140, "E", "extended,\nmostly Gly"), (-90, -130, "B", ""), (90, -140, "E", "")):
        ax.text(x, y, t, ha="center", va="bottom" if s else "center", fontsize=17, weight="bold"); ax.text(x, y - 4, s, ha="center", va="top", fontsize=10)
    ax.set(xlim=(-180, 180), ylim=(-180, 180), xticks=range(-180, 181, 90), yticks=[-180, -100, -75, 0, 50, 100, 180], xlabel="φ (°)", ylabel="ψ (°)"); ax.set_title("The four regions of the Ramachandran plot")
    for k, (q, text) in enumerate((("63", "one conformation"), ("82", "a second, rare conformation"), ("56", "several conformations"))):
        t = table[q]; name = f"A:{q}:{t['residue']}"; v = np.array([float(r[name]) for r in psi])
        bx = fig.add_subplot(g[k, 1]); bx.hist(v, np.arange(-180, 181, 15), weights=np.full(len(v), 100 / len(v)), color=BLUE, ec="white", lw=.5)
        bx.set(xlim=(-180, 180), xticks=range(-180, 181, 90), ylim=(0, 100)); bx.set_ylabel("Models (%)")
        bx.set_title(f"{t['residue'].capitalize()}{q}, {text}: entropy of ψ = {float(t['psi_entropy_15deg']):.2f}")
        bx.tick_params(labelbottom=k == 2)
    bx.set_xlabel("ψ (°), in bins of 15°")
    save(fig, "method_phipsi")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    ROOT = sys.argv[1]
    files = sorted(glob.glob(os.path.join(ROOT, "models", "*.cif")))
    ens = Ensemble(files, 0, 4, "30")
    workflow(); reduction(ens); hbond(); contacts(ens); asa(); phipsi()
