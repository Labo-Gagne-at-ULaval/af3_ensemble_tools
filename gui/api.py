"""
The Python side of the graphical interface. The page (page.template) runs it in the browser, beside the unchanged scripts, and calls:
  scan(slot)                what result folders were chosen for ensemble A or B
  load(slot, folders, ...)  reads them
  ask(question)             the same tables as af3_ensemble_query.py, as data
  figure, table_csv, models_txt, pymol   the files to save
Everything is computed by the functions of af3_ensemble_query.py, so the numbers are those of the command line.
"""
import argparse, base64, contextlib, io, json, math, os, re, shutil, zlib
import af3_ensemble_query as Q
import numpy as np

ROOT, OUT = "/ensembles", "/out"
RESULTS, ASKED = {}, {}  # the ensembles; the last questions, with their answers
DEFAULTS = dict(change=10., min=1., top=15, title="", names=None, start=None, offset=0)


class Problem(Exception):
    """Something to tell the user"""


def clean(v):
    if isinstance(v, dict):
        return {str(k): clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, np.generic):
        v = v.item()
    return None if isinstance(v, float) and not math.isfinite(v) else v


def call(name, text):
    """What the page calls: arguments and answer are JSON"""
    try:
        return json.dumps({"ok": clean(CALLS[name](**json.loads(text)))})
    except Problem as e:
        return json.dumps({"error": str(e)})
    except SystemExit as e:  # the scripts stop with a message
        return json.dumps({"error": wording(str(e))})


def wording(text):
    """The messages of the command line, in the words of the page"""
    text = text.replace(ROOT + "/", "").replace("--pymol, --chimerax: ", "").replace("--split: ", "").replace("--start: ", "").replace("--start gives", "The first residue number gives")
    text = text.replace("If the numbering of the results is not yours, --offset or --start changes it.", "If the numbering of the results is not yours, change it under Residue numbers.")
    return text.replace("--min 0 shows all", "set the minimum to 0 to see all")


# ---------------------------------------------------------------- the results
def scan(slot):
    """{program: folders} among the chosen files"""
    top, found = f"{ROOT}/{slot}", {}
    compared = 0
    for d, _, files in os.walk(top):
        if "report.json" in files:
            try:
                with open(os.path.join(d, "report.json")) as fh:
                    report = json.load(fh)
                program, kind = report.get("program"), report.get("kind")
            except (OSError, ValueError, AttributeError):
                continue
            if program in Q.PROGRAMS and kind == "ensemble":
                found.setdefault(program, []).append({"folder": d, "label": os.path.relpath(d, top), "models": report.get("n_models")})
            compared += program in Q.PROGRAMS and kind != "ensemble"
    if not found:
        raise Problem("This folder holds " + ("only comparisons of two ensembles, not the results of one." if compared else
                      "no results of af3_ensemble_hbonds.py, af3_ensemble_contacts.py, af3_ensemble_asa.py or af3_ensemble_phipsi.py.")
                      + " Choose the folder that contains their output folders.")
    return [{"program": p, "name": Q.PROGRAMS[p], "folders": sorted(found[p], key=lambda v: v["label"])} for p in Q.PROGRAMS if p in found]


def options(q):
    return argparse.Namespace(**{**DEFAULTS, **{k: v for k, v in q.items() if v is not None}})


def load(slot, folders, label, start=None, offset=0):
    notes, args = [], options(dict(start=start or None, offset=offset or 0))
    unload(slot)
    r = Q.Results(",".join(folders), args, notes)
    for old in {r.text, *folders}:
        notes = [t.replace(old, label) for t in notes]
    r.text = label
    RESULTS[slot] = r
    return {"models": len(r.models), "seeds": len({s or m for m, s in r.seed.items()}), "notes": notes, "chains": r.chains,
            "residues": [{"id": f"{c}:{n}", "chain": c, "number": n, "name": name, "plddt": r.plddt.get((c, n))} for (c, n), name in r.res.items()],
            "settings": [{"name": Q.PROGRAMS[p], "folder": os.path.relpath(v.folder, f"{ROOT}/{slot}"), "models": len(v.models),
                          "settings": ", ".join(f"{k.replace('_', ' ')} {x}" for k, x in v.settings.items() if x is not None)} for p, v in r.parts.items()]}


def unload(slot):
    RESULTS.pop(slot, None)
    ASKED.clear()


# ---------------------------------------------------------------- the question
def understand(q):
    """The question of the page -> what the script needs. The page and its files ask the same thing several times, so the last ones are kept"""
    key = json.dumps({k: v for k, v in q.items() if k != "title"}, sort_keys=True)
    if key in ASKED:
        ASKED[key]["args"].title = q.get("title") or ""
        return ASKED[key]
    slots = q["slots"]
    if any(s not in RESULTS for s in slots):
        raise Problem("Choose a folder of results first.")
    args, results, notes = options({k: q.get(k) for k in DEFAULTS}), [RESULTS[s] for s in slots], []
    if len(results) == 2:
        Q.compare_settings(*results, notes)
    names = [t.strip() for t in q.get("names") or []] or [r.text for r in results]
    if len(names) == 2 and names[0] == names[1]:
        names = ["A", "B"]
    split, lists = q.get("split"), None
    if split:
        what, has, lacks, short = Q.split_models(results[0], split)
        if not (has and lacks):
            raise Problem(f"{'All' if has else 'None'} of the models have this: {what}. There is nothing to compare.")
        groups = [Q.Group(results[0], n, v) for n, v in zip(("with", "without"), (has, lacks))]
        lists = {"what": what, "short": short, "with": [m for m in results[0].models if m in has], "without": [m for m in results[0].models if m in lacks]}
        if min(len(has), len(lacks)) < 10:
            notes.append(f"one group has only {min(len(has), len(lacks))} models")
    else:
        groups = [Q.Group(r, n) for r, n in zip(results, names)]
    view = Q.View(groups, args)
    asked = [t for t in re.split(r"\s+|\s*,\s*(?=\s)", (q.get("residues") or "").strip()) if t]
    for t in asked:
        if not all(Q.is_residue(p) for p in t.split(",") if p):
            raise Problem(f"Cannot read the residue '{t}'. Write 47, D47, ASP47 or A:47; two residues as 47 67; a range as 47-55; several as 47,49,60-65.")
    many = len(asked) > 2 or any("," in t or Q.SPAN.fullmatch(t) for t in asked)
    wanted = list(dict.fromkeys(r for t in asked for r in Q.many_residues(t, results))) if many else [Q.one_residue(t, results) for t in asked]
    if len(wanted) == 2 and wanted[0] == wanted[1]:
        raise Problem("The two residues are the same.")
    kind = "list" if many else ["changes" if view.two else "overview", "residue", "pair"][len(wanted)]
    tag = lambda r: r[0] + r[1]
    page = "-".join(map(tag, wanted)) if kind in ("residue", "pair") else re.sub(r"[^\w,-]+", "", ",".join(asked)) if many else "changes" if view.two else "overview"
    stem = re.sub(r"[^\w.,+-]+", "_", "_".join([page, "_vs_".join(names if len(names) == len(results) else [r.text for r in results])] + ([f"split_{lists['short']}"] if split else [])))
    while len(ASKED) >= 8:
        ASKED.pop(next(iter(ASKED)))
    ASKED[key] = dict(args=args, view=view, wanted=wanted, kind=kind, stem=stem, notes=notes, lists=lists)
    return ASKED[key]


def compute(s):
    """The values of the page, once for the screen and the files"""
    if "data" in s:
        return
    view, wanted, text = s["view"], s["wanted"], io.StringIO()
    s["remarks"], s["bonds"], s["changes"] = [], None, None
    with contextlib.redirect_stdout(text):  # these functions print too; only the sentences below are used
        if s["kind"] == "overview":
            s["data"] = Q.show_folder(view)
        elif s["kind"] == "changes":
            s["data"], s["bonds"], s["changes"] = Q.show_ranking(view)
        elif s["kind"] == "list":
            s["data"] = Q.show_list(view, wanted)
        else:
            s["data"], s["remarks"] = view.residue(*wanted) if len(wanted) == 1 else view.pair(*wanted)
    s["said"] = [t for t in text.getvalue().splitlines() if t.startswith(("In all, ", "For ", "No difference"))]


def rid(r):
    return f"{r[0]}:{r[1]}"


def units(text):
    """A, A2 and deg of the terminal -> Å, Å² and °"""
    return re.sub(r" deg\b", "°", re.sub(r"(?<=[\d,] )A(2?)(?=$|[,)])", lambda m: "Å²" if m[1] else "Å", text))


def row_out(view, q):
    out = {"section": units(q.section), "label": units(Q.pretty(q.label)), "values": [q.text(v) for v in q.values], "numbers": [None if v is None else v[0] for v in q.values],
           "kind": q.kind, "flag": bool(q.flag), "detail": units(q.detail), "none": q.label.startswith("none"),
           "change": "" if q.change is None or not view.two else f"{q.change:.1f}" if q.values == [None, None] else q.signed(q.change),
           "interval": f"{q.signed(q.low)} to {q.signed(q.high)}" if q.low is not None else ""}
    if q.key:
        out.update(interaction=q.key[0], ends=[rid(q.key[1]), rid(q.key[2])])
    return out


def summary_out(view, r, groups):
    return {"id": rid(r), "name": Q.pretty(view.name(r)), "groups": [None if g is None else {**{k: g[k] for k in ("rsa", "sd", "exposed", "entropy", "region")}, "main": Q.main_region(g["region"]),
            **{k: g[k] for k in Q.KINDS}} for g in groups]}


def ask(**q):
    s = understand(q)
    compute(s)
    view, kind = s["view"], s["kind"]
    out = {"kind": kind, "two": view.two, "stem": s["stem"], "notes": [wording(t) for t in s["notes"] + s["remarks"]], "interval": view.interval, "said": s["said"],
           "groups": [{"label": g.label, "n": g.n} for g in view.groups], "wanted": [rid(r) for r in s["wanted"]], "asks": [f"{g.label}: {g.n} models" for g in view.groups],
           "split": s["lists"] and {"what": Q.pretty(s["lists"]["what"]), "with": len(s["lists"]["with"]), "without": len(s["lists"]["without"])},
           "shared": view.shared, "limits": {"change": view.args.change, "angle": Q.ANGLE, "entropy": Q.ENTROPY}}
    if kind in ("residue", "pair"):
        out["title"] = " and ".join(Q.pretty(view.name(r)) for r in s["wanted"])
        out["about"] = [{"name": Q.pretty(view.name(r)), "chain": r[0], "plddt": [g.r.plddt.get(r) for g in view.groups[:1 if q.get("split") else 2]]} for r in s["wanted"]]
        out["rows"] = [row_out(view, r) for r in s["data"]]
    elif kind == "list":
        out["title"] = f"{len(s['data'])} residues"
        changes = view.changes() if view.two else {}
        out["rows"] = []
        for r, groups in s["data"]:
            row = summary_out(view, r, groups)
            if view.two:
                size, what, signed = Q.largest(view, r, *groups, changes)
                row.update(change=size if signed is None else signed, what=Q.pretty(what), signed=signed is not None, flag=size >= view.args.change)
            out["rows"].append(row)
    elif kind == "changes":
        out["title"] = "What differs most"
        touched = lambda r: sum(abs(d) >= view.args.change for k, d in s["changes"].items() if r in k[1:3])
        out["rows"] = []
        for (size, what, signed), r, a, b in s["data"]:
            if size > 0 and len(out["rows"]) < view.args.top:
                moved = sum(abs(x - y) for x, y in zip(a["region"], b["region"])) / 2 if a["region"] and b["region"] else None
                diff = lambda k: None if a[k] is None or b[k] is None else b[k] - a[k]
                out["rows"].append({"id": rid(r), "name": Q.pretty(view.name(r)), "what": Q.pretty(what), "change": size if signed is None else signed, "signed": signed is not None,
                                    "moved": moved, "rsa": diff("rsa"), "entropy": diff("entropy"), "touched": touched(r), "flag": size >= view.args.change})
        out["bonds"] = [row_out(view, b) for b in s["bonds"]]
    else:
        out["title"] = "Overview"
        out["bonds"] = [row_out(view, b) for b in s["data"]]
    return out


def strip(**q):
    """One value per residue, to colour the sequence"""
    s = understand({**q, "residues": ""})
    compute(s)
    view = s["view"]
    if view.two:
        return {"two": True, "values": {rid(v[1]): {"size": v[0][0], "what": Q.pretty(v[0][1]), "signed": v[0][2]} for v in s["data"]}}
    return {"two": False, "values": {rid(r): {k: g[k] for k in ("rsa", "entropy", *Q.KINDS)} for r in view.first.res for g in view.summary(r)}}


# ---------------------------------------------------------------- the files
def draw(s, path, formats, **style):
    import matplotlib
    view, args, kind, data = s["view"], s["args"], s["kind"], s["data"]
    args.formats = formats
    with matplotlib.rc_context({**Q.STYLE, **style}):
        if kind == "changes":
            Q.draw_ranking(view, args, path, data, s["bonds"])
        elif kind == "list":
            Q.draw_list(view, args, path, data)
        elif kind == "residue":
            Q.draw_residue(view, args, path, s["wanted"][0], data)
        elif kind == "pair":
            Q.draw_pair(view, args, path, *s["wanted"], data)


def packed(name, data):
    return {"name": name, "data": base64.b64encode(data).decode()}


def figure(q, format=None):
    """The figure as a file (png, svg, pdf), or for the screen when no format is given"""
    s = understand(q)
    compute(s)
    if s["kind"] == "overview":
        return None
    shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
    # on the screen, letters are drawn as shapes: the page may not have the font
    draw(s, f"{OUT}/figure", [format or "svg"], **({} if format else {"svg.fonttype": "path"}))
    with open(f"{OUT}/figure.{format or 'svg'}", "rb") as fh:
        return packed(f"{s['stem']}.{format or 'svg'}", fh.read())


def table_csv(q):
    s = understand(q)
    compute(s)
    shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
    names = [f"{s['stem']}_residues.csv", f"{s['stem']}_interactions.csv"] if s["kind"] == "changes" else [s["stem"] + ".csv"]
    paths = [os.path.join(OUT, f"{k}.csv") for k in range(len(names))]
    if s["kind"] == "changes":
        Q.save_ranking_csv(paths, s["view"], s["data"], s["changes"])
    elif s["kind"] == "list":
        Q.save_list_csv(paths[0], s["view"], s["data"])
    else:
        Q.save_csv(paths[0], s["view"], s["data"])
    out = []
    for name, path in zip(names, paths):
        with open(path, "rb") as fh:
            out.append(packed(name, fh.read()))
    return out


def models_txt(q):
    s = understand(q)
    if not s["lists"]:
        raise Problem("There are no groups of models to list.")
    return [packed(f"{s['view'].first.text}_{s['lists']['short']}_{w}.txt", "".join(f"{m}\n" for m in s["lists"][w]).encode()) for w in ("with", "without")]


def pymol(q, models):
    """One .pml that holds the script and the models, so that it opens on any computer. models: the folders that the page has mounted"""
    s = understand(q)
    compute(s)
    view, wanted, kind = s["view"], s["wanted"], s["kind"]
    if kind == "overview":
        raise Problem("Choose a residue, a second ensemble or a split first.")
    if kind == "list":
        size = view.changes() if view.two else {k: 100 * view.groups[0].interaction(k).mean() for k in view.first.found}
        keys = [k for k in size if set(k[1:3]) & set(wanted) and abs(size[k]) >= (view.args.change if view.two else 50)]
    else:
        keys = [r.key for r in (s["bonds"] if kind == "changes" else s["data"]) if r.key]
    args = argparse.Namespace(**{**vars(view.args), "pymol": ",".join(models), "chimerax": None})
    said = io.StringIO()
    with contextlib.redirect_stdout(said):
        scene = Q.Scene(view, args, wanted, keys, {v[1]: v[0][0] for v in s["data"]} if kind == "changes" else None)
    shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
    scene.pymol(f"{OUT}/scene.pml", distances=kind == "pair")
    with open(f"{OUT}/scene.pml") as fh:
        lines = fh.read().split("\n")
    lines[0] = f"# {s['stem']}, made with the graphical interface of af3_ensemble_query.py. The models are inside this file."
    for name, _, _, file, *_ in scene.items:
        with open(file, "rb") as fh:
            text = base64.b64encode(zlib.compress(fh.read(), 9)).decode()
        kept = [f'_af3 += "{text[k:k + 1000]}"' for k in range(0, len(text), 1000)]
        at = lines.index(f"cmd.load({json.dumps(file)}, {json.dumps(name)})")
        lines[at:at + 1] = ["python", "import base64, zlib", '_af3 = ""', *kept,
                            f"cmd.load_raw(zlib.decompress(base64.b64decode(_af3)).decode(), {json.dumps(os.path.splitext(file)[1][1:].lower())}, {json.dumps(name)})", "python end"]
    return {"file": packed(s["stem"] + ".pml", "\n".join(lines).encode()), "models": [t.strip() for t in said.getvalue().splitlines() if t.strip()]}


CALLS = dict(scan=scan, load=load, unload=unload, ask=ask, strip=strip, figure=figure, table_csv=table_csv, models_txt=models_txt, pymol=pymol)
