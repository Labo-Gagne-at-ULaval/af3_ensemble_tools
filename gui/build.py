#!/usr/bin/env python3
"""
Makes af3_ensemble_query.html, the graphical interface of af3_ensemble_query.py, in the folder of the scripts.
Run it after any change to the scripts, to api.py or to page.template:  python gui/build.py
page.template does not work when it is opened by itself: open af3_ensemble_query.html.
The .html holds a copy of the scripts. With --check, nothing is written: it says whether the .html is up to date.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.dirname(HERE)
SCRIPTS = ["af3_ensemble_config.py", "af3_ensemble_dedup.py", "af3_ensemble_plots.py", "af3_ensemble_hbonds.py", "af3_ensemble_phipsi.py", "af3_ensemble_query.py"]


def read(*path):
    with open(os.path.join(*path), encoding="utf-8") as fh:
        return fh.read()


def main():
    files = {**{n: read(TOP, n) for n in SCRIPTS}, "api.py": read(HERE, "api.py")}
    page = read(HERE, "page.template").replace("/*SCRIPTS*/", json.dumps(files, ensure_ascii=False).replace("</", "<\\/").replace("<!--", "<\\!--"))
    out = os.path.join(TOP, "af3_ensemble_query.html")
    if "--check" in sys.argv[1:]:
        same = os.path.exists(out) and read(out) == page
        sys.exit(0 if same else "af3_ensemble_query.html is not up to date: run python gui/build.py")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(page)
    print(f"{out} written ({len(page.encode()) / 1000:.0f} kB)")


if __name__ == "__main__":
    main()
