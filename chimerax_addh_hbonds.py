#!/usr/bin/env python3
"""
Adds hydrogens (addh) and lists H-bonds (hbonds, Mills & Dean criteria) with UCSF ChimeraX, one AlphaFold 3 model at a time.

Run it with python: it finds ChimeraX and starts it by itself.

  python chimerax_addh_hbonds.py models                 results in models_H/
  python chimerax_addh_hbonds.py models other_folder    results in other_folder/
  python chimerax_addh_hbonds.py models --every 50     one model in 50 only, in name order
  python chimerax_addh_hbonds.py models --jobs 4        4 ChimeraX at the same time (default: one per core, 8 at most)
  python chimerax_addh_hbonds.py models --hbond false   another setting of addh (also --in-isolation, --metal-dist, --template)

For each model NAME.cif, the output folder receives:
  NAME_H.cif               the model with hydrogens (heavy atoms are not moved), for af3_ensemble_hbonds.py
  NAME_hbonds.txt          H-bonds, precise criteria
  NAME_hbonds_relaxed.txt  H-bonds, criteria relaxed by 0.4 A and 20 degrees
and, for all the models:
  run.log                  the date, the command, the version of ChimeraX, the exact commands that it ran for the first model (they
                           are the same for the others) and all that was printed. A run that resumes another adds to it
  report.json              the settings of the latest run
  chimerax.log             all that ChimeraX printed, with the exact commands of every model (--log false: not written)

Ions are deleted first: the analysis ignores them, and addh can leave out hydrogens near a metal.
Models that already have a complete set of results are skipped, so an interrupted run can be resumed with the same command.
Models made with different addh settings are never mixed in one folder: the program stops instead.

ChimeraX is looked for in the PATH and where it is usually installed. If it is not found, give it with --chimerax, or once and
for all in the environment variable CHIMERAX.
"""
import argparse, glob, json, math, os, re, shlex, shutil, subprocess, sys, tempfile, time

ENDS = "_hbonds.txt", "_hbonds_relaxed.txt", "_H.cif"  # the last one written marks the model as finished
UNFINISHED = "_H_unfinished.cif"                        # its name while it is being written
FAILED = "Failed: "                                     # how a line about a model that failed begins
MODEL, RAN, VERSION = "Model ", "Ran: ", "ChimeraX version: "   # the same for the model, a command that was run, and the version
ADDH = {"hbond": "true", "inIsolation": "true", "metalDist": "3.95", "template": "false"}   # the options of addh, and their defaults in ChimeraX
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


def addh_command(addh):
    return " ".join(["addh", *(f"{n} {v}" for n, v in addh.items())])


def in_chimerax(session, files, out, addh):
    """The work itself, in the Python of ChimeraX"""
    from chimerax.core import version
    from chimerax.core.commands import StringArg, run as execute
    quote = StringArg.unparse
    print(f"{VERSION}{version}", flush=True)

    def run(session, command):
        print(f"{RAN}{command}", flush=True)
        execute(session, command)

    def one(path):
        precise, relaxed, model = results(path, out)
        unfinished = model[:-len(ENDS[2])] + UNFINISHED
        run(session, "close")
        run(session, f"open {quote(path)}")
        run(session, "delete ions")
        run(session, addh_command(addh))
        common = "intraRes false namingStyle simple log false"
        run(session, f"hbonds {common} relax false saveFile {quote(precise)}")
        run(session, f"hbonds {common} relax true distSlop 0.4 angleSlop 20 saveFile {quote(relaxed)}")
        run(session, f"save {quote(unfinished)} format mmcif")
        os.replace(unfinished, model)

    failed, in_a_row = 0, 0
    for path in files:
        if finished(path, out):
            continue
        print(f"{MODEL}{os.path.basename(path)}", flush=True)
        try:
            one(path)
            in_a_row = 0
        except Exception as e:
            failed += 1; in_a_row += 1
            print(f"{FAILED}{os.path.basename(path)}: {type(e).__name__}: {e}", flush=True)
            if in_a_row == 3:   # the models are not to blame: a full disk, for instance
                break
    execute(session, "close")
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
    p.add_argument("--every", type=int, default=1, metavar="N", help="use one model in N only, in name order, e.g. to try the program (default 1: all of them)")
    p.add_argument("--jobs", type=int, default=min(8, cores()), metavar="N", help="how many ChimeraX run at the same time, each on its share of the models "
                   "(default: one per core, 8 at most); use fewer if the memory is short")
    p.add_argument("--chimerax", metavar="PATH", help="the ChimeraX program, when it is not found by itself")
    p.add_argument("--log", choices=["true", "false"], default="true", help="keep all that ChimeraX prints, in chimerax.log (default true)")
    g = p.add_argument_group("options of the addh command of ChimeraX", "The defaults are those of ChimeraX")
    g.add_argument("--hbond", choices=["true", "false"], default=ADDH["hbond"], help="consider hydrogen bonds to place the hydrogens, and not only clashes (default true)")
    g.add_argument("--in-isolation", choices=["true", "false"], default=ADDH["inIsolation"], help="inIsolation: ignore the other open models (default true). "
                   "No effect here, as each model is opened alone")
    g.add_argument("--metal-dist", type=float, default=float(ADDH["metalDist"]), metavar="D", help="metalDist: an O or N closer than this to a metal, in A, can be left without a "
                   "hydrogen that points to it (default 3.95). No effect on free ions, which are deleted first")
    g.add_argument("--template", choices=["true", "false"], default=ADDH["template"], help="find the atom types of nonstandard residues, such as ligands, from their ideal "
                   "coordinates in the PDB and not from those of the model (default false)")
    args = parse(p, argv, "chimerax_addh_hbonds") if parse else p.parse_args(argv)
    if args.every < 1:
        p.error("--every must be 1 or more")
    if args.jobs < 1:
        p.error("--jobs must be 1 or more")
    if not 0 <= args.metal_dist < math.inf:
        p.error("--metal-dist must be 0 or more")
    args.addh = {"hbond": args.hbond, "inIsolation": args.in_isolation, "metalDist": f"{args.metal_dist:.10g}", "template": args.template}
    args.input = os.path.abspath(os.path.expanduser(args.input))
    args.out = os.path.abspath(os.path.expanduser(args.out)) if args.out else args.input + "_H"
    return args


def check_settings(args):
    """Stops if the output folder holds models that were made with other addh settings"""
    if not glob.glob(os.path.join(glob.escape(args.out), "*" + ENDS[2])):
        return
    try:
        with open(os.path.join(args.out, "report.json"), encoding="utf-8") as fh:
            before = json.load(fh)["addh"]
    except FileNotFoundError:
        before = ADDH       # made before this program wrote a report, always with the defaults
    except (ValueError, KeyError, TypeError):
        sys.exit(f"{os.path.join(args.out, 'report.json')} does not give the addh settings of the models in this folder. Use another output folder.")
    if before != args.addh:
        sys.exit(f"The models in {args.out} were made with other settings:\n  there: {addh_command(before)}\n  asked: {addh_command(args.addh)}\n"
                 "Give another output folder, or delete this one to make them again.")


def save_report(args, files, program, version):
    report = {"program": "chimerax_addh_hbonds", "date": time.strftime("%Y-%m-%d %H:%M:%S %z"), "input": args.input, "out": args.out, "every": args.every,
              "n_models": len(files), "chimerax": program, "chimerax_version": version, "addh": args.addh, "addh_command": addh_command(args.addh)}
    with open(os.path.join(args.out, "report.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1); fh.write("\n")


def lines(path):
    with open(path, errors="replace") as fh:
        return fh.read().rstrip().splitlines()


def first_commands(text, over):
    """The commands that a ChimeraX ran for its first model, once it has done it"""
    at = [k for k, t in enumerate(text) if t.startswith(MODEL)]
    if not at or len(at) < 2 and not over:
        return None, []
    return text[at[0]][len(MODEL):], [t[len(RAN):] for t in text[at[0]:at[1] if len(at) > 1 else None] if t.startswith(RAN)]


def version_in(text):
    return next((t[len(VERSION):] for t in text if t.startswith(VERSION)), None)


def clean(files, out):
    """Removes what an interrupted run was writing"""
    for path in files:
        half = results(path, out)[2][:-len(ENDS[2])] + UNFINISHED
        if os.path.exists(half):
            os.remove(half)


def follow(running, logs, todo, out):
    """Waits for all the ChimeraX, and shows the commands of the first model and how many models are done"""
    start, left, shown, told = time.time(), list(todo), -1, False
    live = sys.stdout.isatty()
    screen = getattr(sys.stdout, "stream", sys.stdout)  # the line that is written over and over does not go in run.log
    while True:
        over = all(r.poll() is not None for r in running)
        if not told:
            text = lines(logs[0])
            model, commands = first_commands(text, over or running[0].poll() is not None)
            if model:
                told = True
                if live:
                    print("\r" + " " * 60, end="\r", file=screen)
                print("\n".join([f"ChimeraX {version_in(text)} ran these commands for {model}, and the same for each model:"] + ["  " + c for c in commands]), flush=True)
        left = [f for f in left if not finished(f, out)]
        done, spent = len(todo) - len(left), time.time() - start
        if live and (done or over) or done * 10 // len(todo) > shown:
            shown = done * 10 // len(todo)
            rest = f", about {spent / done * len(left) / 60:.0f} min left" if done and spent / done * len(left) >= 90 else ""
            text = f"{done}/{len(todo)} models, {spent:.0f} s{rest}"
            print("\r" + text.ljust(60) if live else text, end="" if live else "\n", file=screen if live else None, flush=True)
        if over:
            if live:
                print(file=screen)
            return left, spent
        time.sleep(0.5)


def main(argv):
    from af3_ensemble_dedup import Log      # not at the top: ChimeraX also runs this file, and does not see the others
    with Log(argv) as log:
        work(argv, log)


def work(argv, log):
    from af3_ensemble_config import parse
    args = arguments(argv, parse)
    files = models(args.input, args.every)
    if not files:
        sys.exit(f"No .cif models in {args.input}")
    check_settings(args)
    todo = [f for f in files if not finished(f, args.out)]
    print(f"{len(files)} models, {len(files) - len(todo)} already done in {args.out}")
    if not todo:
        return
    program = find_chimerax(args.chimerax)
    os.makedirs(args.out, exist_ok=True)
    log.open(os.path.join(args.out, "run.log"), add=True)
    save_report(args, files, program, None)     # now, so that an interrupted run leaves its settings too
    clean(todo, args.out)
    jobs = min(args.jobs, len(todo))
    script = os.path.abspath(__file__).replace(os.sep, "/")
    # only the path of this file goes through the command line of ChimeraX, which has quoting rules of its own
    command = [program, "--nogui", "--exit", "--script", f'"{script}"']
    print("Starting ChimeraX" + (f", {jobs} at the same time" if jobs > 1 else "") + f":\n  {shlex.join(command)}", flush=True)
    running, logs = [], []
    with tempfile.TemporaryDirectory(prefix="af3_addh_") as folder:
        try:
            for k in range(jobs):
                share = os.path.join(folder, f"models_{k}.json")
                with open(share, "w") as fh:
                    json.dump([todo[k::jobs], args.out, args.addh], fh)
                logs.append(os.path.join(folder, f"log_{k}.txt"))
                with open(logs[-1], "w") as printed:
                    running.append(subprocess.Popen(command, env=dict(os.environ, **{HANDOVER: share}), stdin=subprocess.DEVNULL, stdout=printed, stderr=subprocess.STDOUT))
            left, spent = follow(running, logs, todo, args.out)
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
        finally:
            texts = [lines(f) for f in logs if os.path.exists(f)]
            save_report(args, files, program, next(filter(None, map(version_in, texts)), None))
            if args.log == "true":
                with open(os.path.join(args.out, "chimerax.log"), "a", encoding="utf-8") as fh:
                    for k, text in enumerate(texts):
                        fh.write("\n".join([f"# {time.strftime('%Y-%m-%d %H:%M:%S %z')}, ChimeraX {k + 1} of {jobs}", *text, "", ""]))
        failed = [k for k, r in enumerate(running) if r.returncode]
        if left or failed:
            clean(left, args.out)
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
        check_settings(given)
        os.makedirs(given.out, exist_ok=True)
        from chimerax.core import version
        chosen = models(given.input, given.every)
        save_report(given, chosen, sys.executable, version)
        with open(os.path.join(given.out, "run.log"), "a", encoding="utf-8") as fh:
            fh.write(f"# {time.strftime('%Y-%m-%d %H:%M:%S %z')}, in ChimeraX {version}, started by hand\n{given.input}, {len(chosen)} models\n{addh_command(given.addh)}\n\n")
        in_chimerax(session, chosen, given.out, given.addh)  # noqa: F821
elif __name__ == "__main__":
    main(sys.argv[1:])
