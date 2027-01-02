"""
Reads the configuration file of the programs, af3_ensemble.toml, which changes their default options.
It is not run by itself: each program looks for this file in the folder where it is started.

The file has one section per program, named after it without af3_ensemble_, and [shared] for the options that several have:

  [shared]
  start = 30
  png = true

  [contacts]
  salt-cutoff = 4.0

An option has the name that it has on the command line, without the dashes. The command line wins over the file, and the section
of a program wins over [shared]. af3_ensemble_example.toml lists all the options that can be used.

Needs : Python 3.11+, or the package tomli with an older one
"""
import argparse, os, sys

NAME = "af3_ensemble.toml"
SECTIONS = ["sort", "hbonds", "contacts", "asa", "phipsi", "plddt", "dedup", "query", "chimerax_addh_hbonds", "all"]  # [all] is read by af3_ensemble_all.sh itself
SHARED = ["start", "offset", "exclude", "title", "png", "svg", "pdf", "threads"]
NUMBERING = {"start", "offset"}        # only one of the two can be given, so one replaces the other
ONE_RUN = ["overwrite", "dry-run", "compare", "names", "only", "check", "distance", "split", "models", "pymol", "suggest", "sweep", "every"]  # what a single run does
VIEWERS = {"query": ["chimerax"]}      # in af3_ensemble_query.py, --chimerax is such an option too
NOT_SHARED = {"query": NUMBERING}      # it reads results, which have their final numbers: [shared] would renumber them twice
WITH_COMPARE = {"out", "title", "png", "svg", "pdf", "threads"}  # the others concern the models, which --compare does not read
PATHS = {"out", "hbonds", "keep-interactions", "chimerax"}


def read(path):
    try:
        import tomllib
    except ModuleNotFoundError:
        try:
            import tomli as tomllib
        except ModuleNotFoundError:
            sys.exit(f"Python {sys.version_info[0]}.{sys.version_info[1]} needs the package tomli to read {path}: pip install tomli (or add --noconfig)")
    try:
        with open(path, encoding="utf-8-sig") as fh:
            return tomllib.loads(fh.read())
    except OSError as e:
        sys.exit(f"{path} cannot be read: {e.strerror}")
    except ValueError as e:  # not TOML, or not UTF-8
        sys.exit(f"{path} is not written correctly: {e}\nText goes between straight quotes, e.g. exclude = \"A:194-211\", and yes or no is written true or false.")


def words(action, name, value, where):
    """An option of the file as it would be typed"""
    def fail(what):
        sys.exit(f"{where}: {name} must be {what}, not {value!r}")
    if action.nargs == 0:
        if not isinstance(value, bool):
            fail("true or false")
        return [f"--{name}" if value else f"--no{name}"]
    if action.choices == ["true", "false"] and isinstance(value, bool):     # an option that takes true or false as its value
        value = str(value).lower()
    many = isinstance(action.nargs, int)
    if many and not (isinstance(value, list) and len(value) == action.nargs):
        fail(f"a list of {action.nargs}, such as [\"...\", \"...\"]")
    out = []
    for v in value if many else [value]:
        if isinstance(v, bool) or not isinstance(v, (str, int, float)):
            fail("a number" if action.type else "a number or a text between quotes")
        text = os.path.expanduser(str(v)) if name in PATHS else str(v)
        try:
            checked = (action.type or str)(text)
        except ValueError:
            fail("a whole number" if action.type is int else "a number")
        if action.choices is not None and checked not in action.choices:
            fail("one of " + ", ".join(action.choices))
        out.append(text)
    return [f"--{name}", *out] if many else [f"--{name}={out[0]}"]


def typed(p, argv):
    """The options that are on the command line"""
    found = set()
    for w in argv:
        if w == "--":
            break
        w = w.split("=")[0] if w.startswith("--") else w[:2]
        if w in p._option_string_actions:
            found.add(p._option_string_actions[w].dest)
    return found


def parse(p, argv, section):
    """What p.parse_args does, with the options of the configuration file as defaults. The result also has from_config, the options
    that come from the file, and given, those that come from the file or the command line."""
    known = {s[2:]: q for q in p._actions for s in q.option_strings if s.startswith("--")}
    once = [*ONE_RUN, *VIEWERS.get(section, ())]
    allowed = {n: q for n, q in known.items() if n not in once and n != "help"}
    g = p.add_argument_group("configuration file", f"{NAME}, in the folder where the program is started, changes the defaults of these options. The command line wins over it")
    which = g.add_mutually_exclusive_group()
    which.add_argument("--config", metavar="FILE", help=f"use this configuration file instead of {NAME}")
    which.add_argument("--noconfig", action="store_true", help=f"do not read {NAME}")
    for n, q in allowed.items():
        if q.nargs == 0:
            g.add_argument(f"--no{n}", dest=q.dest, action="store_false", default=q.default, help=f"turn off --{n}, when the configuration file has it")
    cli = typed(p, argv)
    first = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    first.error = p.error
    first.add_argument("--config")
    path = first.parse_known_args(argv)[0].config or NAME
    extra, used, unused = [], {}, []
    if not cli & {"help", "noconfig"} and ("config" in cli or os.path.lexists(path)):
        data = read(path)
        for n, v in data.items():
            if n not in ["shared", *SECTIONS] or not isinstance(v, dict):
                sys.exit(f"{path}: " + (f"there is no section [{n}]" if isinstance(v, dict) else f"{n} is not in a section") + f". The sections are {', '.join(f'[{s}]' for s in ['shared', *SECTIONS])}.")
        options = {}
        for s in ("shared", section):
            table = {n.replace("_", "-"): v for n, v in data.get(s, {}).items()}
            if NUMBERING <= set(table):
                sys.exit(f"{path}, [{s}]: give start or offset, not both")
            if NUMBERING & set(table):
                options = {n: v for n, v in options.items() if n not in NUMBERING}
            for n, v in table.items():
                if s == "shared" and n not in SHARED:
                    sys.exit(f"{path}: {n} cannot be in [shared], which takes {', '.join(SHARED)}. Put it in the section of its program.")
                if s != "shared" and n not in allowed:
                    sys.exit(f"{path}, [{s}]: " + (f"{n} can only be given on the command line." if n in once and n in known else
                                                   f"there is no option {n}. The options are {', '.join(allowed)}."))
                if n not in allowed or s == "shared" and n in NOT_SHARED.get(section, ()):
                    unused.append(n)
                else:
                    options[n] = v, f"{path}, [{s}]"
        for n, (v, where) in options.items():
            w = words(allowed[n], n, v, where)
            if allowed[n].dest in cli or n in NUMBERING and cli & NUMBERING:
                continue
            if "compare" in cli and n not in WITH_COMPARE or "suggest" in cli and n in ("core", "measure-rmsd"):
                unused.append(n)
                continue
            extra += w
            used[n] = v
        text = ", ".join(f"{n} {' '.join(map(str, v)) if isinstance(v, list) else str(v).lower() if isinstance(v, bool) else v}" for n, v in used.items())
        print(f"Options from {path}: {text or 'none'}" + (f" (not used here: {', '.join(unused)})" if unused else ""))
    args = p.parse_args(extra + argv)
    args.from_config = sorted(allowed[n].dest for n in used)
    args.given = sorted({*args.from_config, *cli})
    return args
