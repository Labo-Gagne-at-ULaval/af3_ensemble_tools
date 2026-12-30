"""Add hydrogens (addh) and list H-bonds (hbonds, Mills & Dean criteria) with UCSF ChimeraX, one AF3 model at a time.

    chimerax --nogui --exit --script "chimerax_addh_hbonds.py IN_FOLDER OUT_FOLDER [EVERY]"

IN_FOLDER   folder holding the AF3 .cif models
OUT_FOLDER  receives, for each model NAME.cif:
              NAME_H.cif              the model with hydrogens (heavy atoms are not moved)
              NAME_hbonds.txt         H-bonds, precise criteria
              NAME_hbonds_relaxed.txt H-bonds, criteria relaxed by 0.4 A and 20 degrees
EVERY       use one model in EVERY, in name order (default 1: all of them)

Ions are deleted first: the analysis ignores them, and addh can leave out hydrogens near a metal.
Models that already have a complete set of results are skipped, so an interrupted run can be resumed.
"""
import glob
import os
import sys
import time

from chimerax.core.commands import StringArg, run


def main(session, argv):
    if len(argv) not in (3, 4):
        raise SystemExit(__doc__)
    source, out = (os.path.abspath(os.path.expanduser(a)) for a in argv[1:3])
    every = int(argv[3]) if len(argv) == 4 else 1
    files = [f for f in sorted(glob.glob(os.path.join(source, "*.cif"))) if not f.endswith("_H.cif")][::every]
    if not files:
        raise SystemExit(f"No .cif models in {source}")
    os.makedirs(out, exist_ok=True)
    quote = StringArg.unparse
    start, done = time.time(), 0
    for k, path in enumerate(files, 1):
        base = os.path.join(out, os.path.splitext(os.path.basename(path))[0])
        targets = [base + "_hbonds.txt", base + "_hbonds_relaxed.txt", base + "_H.cif"]
        if all(os.path.isfile(t) and os.path.getsize(t) for t in targets):
            continue
        run(session, "close")
        run(session, f"open {quote(path)}")
        run(session, "delete ions")
        run(session, "addh hbond true")
        common = "intraRes false namingStyle simple log false"
        run(session, f"hbonds {common} relax false saveFile {quote(targets[0])}")
        run(session, f"hbonds {common} relax true distSlop 0.4 angleSlop 20 saveFile {quote(targets[1])}")
        run(session, f"save {quote(targets[2])} format mmcif")    # last: its presence marks the model as finished
        done += 1
        print(f"{k}/{len(files)} {os.path.basename(path)}  {(time.time() - start) / done:.1f} s per model", flush=True)
    run(session, "close")
    print(f"{done} models done, {len(files) - done} already present, in {out}")


main(session, sys.argv)    # noqa: F821  (ChimeraX defines session)
