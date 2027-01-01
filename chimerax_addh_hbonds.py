#!/usr/bin/env python3
"""
Adds hydrogens (addh) and lists H-bonds (hbonds, Mills & Dean criteria) with UCSF ChimeraX, one AlphaFold 3 model at a time.

Run it with python: it finds ChimeraX and starts it by itself.

  python chimerax_addh_hbonds.py models                 results in models_H/
  python chimerax_addh_hbonds.py models other_folder    results in other_folder/
  python chimerax_addh_hbonds.py models models_H 50     one model in 50 only, in name order
  python chimerax_addh_hbonds.py models --jobs 4        4 ChimeraX at the same time (default: one per core, 8 at most)

For each model NAME.cif, the output folder receives:
  NAME_H.cif               the model with hydrogens (heavy atoms are not moved), for af3_ensemble_hbonds.py
  NAME_hbonds.txt          H-bonds, precise criteria
  NAME_hbonds_relaxed.txt  H-bonds, criteria relaxed by 0.4 A and 20 degrees

Ions are deleted first: the analysis ignores them, and addh can leave out hydrogens near a metal.
Models that already have a complete set of results are skipped, so an interrupted run can be resumed with the same command.

ChimeraX is looked for in the PATH and where it is usually installed. If it is not found, give it with --chimerax, or once and
for all in the environment variable CHIMERAX.
"""
import argparse, glob, json, os, re, shutil, subprocess, sys, tempfile, time

ENDS = "_hbonds.txt", "_hbonds_relaxed.txt", "_H.cif"  # the last one written marks the model as finished
UNFINISHED = "_H_unfinished.cif"                        # its name while it is being written
FAILED = "Failed: "                                     # how a line about a model that failed begins
HANDOVER = "AF3_ADDH_MODELS"                            # the file by which this program, started by python, tells itself in ChimeraX what to do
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


def in_chimerax(session, files, out):
    """The work itself, in the Python of ChimeraX"""
    from chimerax.core.commands import StringArg, run
    quote = StringArg.unparse

    def one(path):
        precise, relaxed, model = results(path, out)
        unfinished = model[:-len(ENDS[2])] + UNFINISHED
        run(session, "close")
        run(session, f"open {quote(path)}")
        run(session, "delete ions")
        run(session, "addh hbond true")
        common = "intraRes false namingStyle simple log false"
        run(session, f"hbonds {common} relax false saveFile {quote(precise)}")
        run(session, f"hbonds {common} relax true distSlop 0.4 angleSlop 20 saveFile {quote(relaxed)}")
        run(session, f"save {quote(unfinished)} format mmcif")
        os.replace(unfinished, model)

    failed, in_a_row = 0, 0
    for path in files:
        if finished(path, out):
            continue
        print(f"Model {os.path.basename(path)}", flush=True)
        try:
            one(path)
            in_a_row = 0
        except Exception as e:
            failed += 1; in_a_row += 1
            print(f"{FAILED}{os.path.basename(path)}: {type(e).__name__}: {e}", flush=True)
            if in_a_row == 3:   # the models are not to blame: a full disk, for instance
                break
    run(session, "close")
    if failed:
        raise SystemExit(1)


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


def cores():
    return len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1


def arguments(argv, parse=None):
    """parse: how the configuration file is read, when it is"""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("input", help="folder that holds the AlphaFold 3 .cif models")
    p.add_argument("out", nargs="?", help="output folder (default: the name of the input folder followed by _H)")
    p.add_argument("every", nargs="?", type=int, default=1, help="use one model in EVERY, in name order (default 1: all of them)")
    p.add_argument("--jobs", type=int, default=min(8, cores()), metavar="N", help="how many ChimeraX run at the same time, each on its share of the models "
                   "(default: one per core, 8 at most); use fewer if the memory is short")
    p.add_argument("--chimerax", metavar="PATH", help="the ChimeraX program, when it is not found by itself")
    args = parse(p, argv, "chimerax_addh_hbonds") if parse else p.parse_args(argv)
    if args.every < 1:
        p.error("EVERY must be 1 or more")
    if args.jobs < 1:
        p.error("--jobs must be 1 or more")
    args.input = os.path.abspath(os.path.expanduser(args.input))
    args.out = os.path.abspath(os.path.expanduser(args.out)) if args.out else args.input + "_H"
    return args


def clean(files, out):
    """Removes what an interrupted run was writing"""
    for path in files:
        half = results(path, out)[2][:-len(ENDS[2])] + UNFINISHED
        if os.path.exists(half):
            os.remove(half)


def follow(running, todo, out):
    """Waits for all the ChimeraX, and shows how many models are done"""
    start, left, shown = time.time(), list(todo), -1
    live = sys.stdout.isatty()
    while True:
        over = all(r.poll() is not None for r in running)
        left = [f for f in left if not finished(f, out)]
        done, spent = len(todo) - len(left), time.time() - start
        if live and (done or over) or done * 10 // len(todo) > shown:
            shown = done * 10 // len(todo)
            rest = f", about {spent / done * len(left) / 60:.0f} min left" if done and spent / done * len(left) >= 90 else ""
            print(f"\r{done}/{len(todo)} models, {spent:.0f} s{rest}".ljust(60), end="" if live else "\n", flush=True)
        if over:
            if live:
                print()
            return left, spent
        time.sleep(0.5)


def main(argv):
    from af3_ensemble_config import parse  # not at the top: ChimeraX also runs this file, and does not see the others
    args = arguments(argv, parse)
    files = models(args.input, args.every)
    if not files:
        sys.exit(f"No .cif models in {args.input}")
    todo = [f for f in files if not finished(f, args.out)]
    print(f"{len(files)} models, {len(files) - len(todo)} already done in {args.out}")
    if not todo:
        return
    program = find_chimerax(args.chimerax)
    os.makedirs(args.out, exist_ok=True)
    clean(todo, args.out)
    jobs = min(args.jobs, len(todo))
    print(f"Starting {program}" + (f", {jobs} at the same time" if jobs > 1 else "") + " ...", flush=True)
    script = os.path.abspath(__file__).replace(os.sep, "/")
    running, logs = [], []
    with tempfile.TemporaryDirectory(prefix="af3_addh_") as folder:
        try:
            for k in range(jobs):
                share = os.path.join(folder, f"models_{k}.json")
                with open(share, "w") as fh:
                    json.dump([todo[k::jobs], args.out], fh)
                logs.append(os.path.join(folder, f"log_{k}.txt"))
                # only the path of this file goes through the command line of ChimeraX, which has quoting rules of its own
                with open(logs[-1], "w") as log:
                    running.append(subprocess.Popen([program, "--nogui", "--exit", "--script", f'"{script}"'], env=dict(os.environ, **{HANDOVER: share}),
                                                    stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT))
            left, spent = follow(running, todo, args.out)
        except BaseException as e:
            for r in running:
                r.terminate()
            for r in running:
                try:
                    r.wait(10)
                except subprocess.TimeoutExpired:
                    r.kill(); r.wait()
            clean(todo, args.out)
            if isinstance(e, KeyboardInterrupt):
                sys.exit("\nStopped. The same command resumes where it was.")
            raise
        failed = [k for k, r in enumerate(running) if r.returncode]
        if left or failed:
            clean(left, args.out)
            texts = []
            for f in logs:
                with open(f, errors="replace") as fh:
                    texts.append(fh.read().rstrip().splitlines())
            errors = [t[len(FAILED):] for text in texts for t in text if t.startswith(FAILED)]
            if errors:
                print("\n".join(["", "ChimeraX could not do these models:"] + ["  " + t for t in errors[:10]] + ([f"  and {len(errors) - 10} others"] if len(errors) > 10 else [])))
            else:
                k = (failed or [0])[0]
                print("\n".join(["", f"The last lines of a ChimeraX that stopped (status {running[k].returncode}):"] + ["  " + t for t in texts[k][-15:]]))
            sys.exit(f"{len(left)} of {len(todo)} models are not done. The same command tries them again." if left else "All the models are done, but ChimeraX ended with an error.")
    print(f"{len(todo)} models done in {spent:.0f} s, in {args.out}")


if "session" in globals():      # ChimeraX defines it for the scripts that it runs
    if HANDOVER in os.environ:
        with open(os.environ[HANDOVER]) as fh:
            in_chimerax(session, *json.load(fh))  # noqa: F821
    else:                       # started by hand: chimerax --nogui --exit --script "chimerax_addh_hbonds.py models models_H"
        given = arguments(sys.argv[1:])
        os.makedirs(given.out, exist_ok=True)
        in_chimerax(session, models(given.input, given.every), given.out)  # noqa: F821
elif __name__ == "__main__":
    main(sys.argv[1:])
