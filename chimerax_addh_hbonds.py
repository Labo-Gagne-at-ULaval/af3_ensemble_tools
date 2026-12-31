#!/usr/bin/env python3
"""
Adds hydrogens (addh) and lists H-bonds (hbonds, Mills & Dean criteria) with UCSF ChimeraX, one AlphaFold 3 model at a time.

Run it with python: it finds ChimeraX and starts it by itself.

  python chimerax_addh_hbonds.py models                 results in models_H/
  python chimerax_addh_hbonds.py models other_folder    results in other_folder/
  python chimerax_addh_hbonds.py models models_H 50     one model in 50 only, in name order

For each model NAME.cif, the output folder receives:
  NAME_H.cif               the model with hydrogens (heavy atoms are not moved), for af3_ensemble_hbonds.py
  NAME_hbonds.txt          H-bonds, precise criteria
  NAME_hbonds_relaxed.txt  H-bonds, criteria relaxed by 0.4 A and 20 degrees

Ions are deleted first: the analysis ignores them, and addh can leave out hydrogens near a metal.
Models that already have a complete set of results are skipped, so an interrupted run can be resumed with the same command.

ChimeraX is looked for in the PATH and where it is usually installed. If it is not found, give it with --chimerax, or once and
for all in the environment variable CHIMERAX.
"""
import argparse, glob, json, os, re, shutil, subprocess, sys, time

ENDS = "_hbonds.txt", "_hbonds_relaxed.txt", "_H.cif"  # the last one written marks the model as finished
HANDOVER = "AF3_ADDH_ARGUMENTS"                         # how this program, started by python, gives its arguments to itself in ChimeraX
PLACES = {"darwin": ["/Applications/ChimeraX*.app/Contents/MacOS/ChimeraX", "~/Applications/ChimeraX*.app/Contents/MacOS/ChimeraX"],
          "win32": [r"C:\Program Files\ChimeraX*\bin\ChimeraX-console.exe", r"~\AppData\Local\Programs\ChimeraX*\bin\ChimeraX-console.exe"]}
LINUX = ["/opt/UCSF/ChimeraX*/bin/ChimeraX", "/opt/[cC]himera[xX]*/bin/[cC]himera[xX]", "/usr/lib/ucsf-chimerax*/bin/ChimeraX", "~/[cC]himera[xX]*/bin/[cC]himera[xX]"]


def models(source, every):
    return [f for f in sorted(glob.glob(os.path.join(glob.escape(source), "*.cif"))) if not f.endswith("_H.cif")][::every]


def results(path, out):
    base = os.path.join(out, os.path.splitext(os.path.basename(path))[0])
    return [base + end for end in ENDS]


def finished(path, out):
    return all(os.path.isfile(t) and os.path.getsize(t) for t in results(path, out))


def in_chimerax(session, source, out, every):
    """The work itself, in the Python of ChimeraX"""
    from chimerax.core.commands import StringArg, run
    quote = StringArg.unparse
    files = models(source, every)
    start, done = time.time(), 0
    for k, path in enumerate(files, 1):
        if finished(path, out):
            continue
        precise, relaxed, model = results(path, out)
        run(session, "close")
        run(session, f"open {quote(path)}")
        run(session, "delete ions")
        run(session, "addh hbond true")
        common = "intraRes false namingStyle simple log false"
        run(session, f"hbonds {common} relax false saveFile {quote(precise)}")
        run(session, f"hbonds {common} relax true distSlop 0.4 angleSlop 20 saveFile {quote(relaxed)}")
        run(session, f"save {quote(model)} format mmcif")
        done += 1
        print(f"{k}/{len(files)} {os.path.basename(path)}  {(time.time() - start) / done:.1f} s per model", flush=True)
    run(session, "close")


def find_chimerax(given):
    """The ChimeraX to start: the one given, or that of the environment, or the first in the PATH, or the latest installed"""
    given = given or os.environ.get("CHIMERAX")
    if given:
        found = shutil.which(os.path.expanduser(given))
        if not found:
            sys.exit(f"{given} is not a program that can be started.")
        return found
    for name in ("chimerax", "ChimeraX", "ChimeraX-console", "chimerax-daily"):
        if shutil.which(name):
            return shutil.which(name)
    version = lambda p: [int(v) for v in re.findall(r"\d+", p)]
    found = [f for p in PLACES.get(sys.platform, LINUX) for f in glob.glob(os.path.expanduser(p)) if os.access(f, os.X_OK) and os.path.isfile(f)]
    if not found:
        sys.exit("ChimeraX was not found. Give its path with --chimerax, e.g. --chimerax /opt/chimerax/bin/ChimeraX, or in the environment variable CHIMERAX.")
    return max(found, key=version)


def arguments(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", help="folder that holds the AlphaFold 3 .cif models")
    p.add_argument("out", nargs="?", help="output folder (default: the name of the input folder followed by _H)")
    p.add_argument("every", nargs="?", type=int, default=1, help="use one model in EVERY, in name order (default 1: all of them)")
    p.add_argument("--chimerax", metavar="PATH", help="the ChimeraX program, when it is not found by itself")
    args = p.parse_args(argv)
    if args.every < 1:
        p.error("EVERY must be 1 or more")
    args.input = os.path.abspath(os.path.expanduser(args.input))
    args.out = os.path.abspath(os.path.expanduser(args.out)) if args.out else args.input + "_H"
    return args


def main(argv):
    args = arguments(argv)
    files = models(args.input, args.every)
    if not files:
        sys.exit(f"No .cif models in {args.input}")
    todo = [f for f in files if not finished(f, args.out)]
    print(f"{len(files)} models, {len(files) - len(todo)} already done in {args.out}")
    if not todo:
        return
    program = find_chimerax(args.chimerax)
    os.makedirs(args.out, exist_ok=True)
    print(f"Starting {program} ...", flush=True)
    script = os.path.abspath(__file__).replace(os.sep, "/")
    # only the path of this file goes through the command line of ChimeraX, which has quoting rules of its own
    environment = dict(os.environ, **{HANDOVER: json.dumps([args.input, args.out, args.every])})
    try:
        status = subprocess.run([program, "--nogui", "--exit", "--script", f'"{script}"'], env=environment).returncode
    except KeyboardInterrupt:
        sys.exit("\nStopped. The same command resumes where it was.")
    left = [f for f in todo if not finished(f, args.out)]
    if left or status:
        sys.exit(f"ChimeraX stopped with an error (status {status}): {len(left)} of {len(todo)} models are not done, the first being "
                 f"{os.path.basename(left[0])}. The same command resumes from there." if left else f"All the models are done, but ChimeraX ended with status {status}.")
    print(f"{len(todo)} models done, in {args.out}")


if "session" in globals():      # ChimeraX defines it for the scripts that it runs
    if HANDOVER in os.environ:
        in_chimerax(session, *json.loads(os.environ[HANDOVER]))  # noqa: F821
    else:                       # started by hand: chimerax --nogui --exit --script "chimerax_addh_hbonds.py models models_H"
        given = arguments(sys.argv[1:])
        os.makedirs(given.out, exist_ok=True)
        in_chimerax(session, given.input, given.out, given.every)  # noqa: F821
elif __name__ == "__main__":
    main(sys.argv[1:])
