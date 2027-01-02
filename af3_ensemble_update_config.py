#!/usr/bin/env python3
"""
Brings an af3_ensemble.toml written for an earlier version up to date with the current af3_ensemble_example.toml.

  python af3_ensemble_update_config.py                          # af3_ensemble.toml of the current folder
  python af3_ensemble_update_config.py */af3_ensemble.toml      # those of several folders
  python af3_ensemble_update_config.py --dry-run                # only tell what would change

The options that you use keep their values, and your own comments are kept. The rest is that of the example: its new options are added,
turned off by a #, and its explanations replace the earlier ones. Options that no longer exist are turned off.
The earlier file is kept beside the new one, as af3_ensemble.toml.bak (then .bak2, .bak3, ...).

Needs : Python 3.11+, or the package tomli with an older one
"""
import argparse, os, re, shutil, sys
from af3_ensemble_config import NAME, SECTIONS, SHARED, read

try:
    import tomllib
except ModuleNotFoundError:
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        sys.exit(f"Python {sys.version_info[0]}.{sys.version_info[1]} needs the package tomli: pip install tomli")

EXAMPLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "af3_ensemble_example.toml")
# Lines that earlier versions of the example had and that were changed or removed since. Without them here, the lines left
# in the file of a user would be taken for their own.
EARLIER = """
#naming = "scores"              # scores, seed or rank: what the new names hold
#out = "sort_out"
#plot-range = 0.5               # width of the horizontal axes of the plot, 100 times more for pLDDT
#phipsi = 90                    # example: add back lost backbone states
"""
COLUMN = 32    # where the explanations begin


def option(text):
    """(name, value as written, comment) of an option that is complete in this text, otherwise None"""
    m = re.match(r"""\s*(["']?)([A-Za-z0-9_-]+)\1\s*=\s*(.+)""", text, re.S)
    if not m:
        return None
    rest = m[3].rstrip()
    try:
        value = tomllib.loads("v = " + rest)
    except ValueError:
        return None
    for i in [i for i, c in enumerate(rest) if c == "#"]:    # the comment begins at the first # that leaves the same value
        try:
            if tomllib.loads("v = " + rest[:i]) == value:
                return m[2].replace("_", "-"), rest[:i].rstrip(), rest[i + 1:].strip()
        except ValueError:
            pass
    return m[2].replace("_", "-"), rest, ""


def items(text):
    """The lines of a file as (kind, text, parts). The kind is section, on (an option in use), off (one behind a #), note or blank"""
    lines = text.splitlines()
    while lines:
        line = lines.pop(0)
        s = line.strip()
        if not s:
            yield "blank", "", None
        elif s.startswith("#"):
            o = option(s.lstrip("# \t"))
            yield ("off", s, o) if o else ("note", s, None)
        elif s.startswith("["):
            m = re.match(r"""\[\s*["']?([^"'\]]+?)["']?\s*\]\s*#?\s*(.*)""", s)
            yield "section", s, (m[1], m[2]) if m else ("", "")
        else:
            while not (o := option(line)) and lines:    # a list can take several lines
                line += "\n" + lines.pop(0)
            yield "on", line, o


def same(a, b):
    return tomllib.loads("v = " + a) == tomllib.loads("v = " + b)


def with_comment(text, comment):
    last = text.rsplit("\n", 1)[-1]
    return text + " " * max(1, COLUMN - len(last)) + "# " + comment if comment else text


def update(old, example):
    """The new text, and what there is to tell: new options, options that no longer exist"""
    # what the example holds, now and before
    options, comments, notes, section = {}, {""}, set(), None
    for kind, text, parts in items(example):
        if kind == "section":
            section = parts[0]
            options[section] = {}
            comments.add(parts[1])
        elif kind == "off":
            options[section][parts[0]] = [parts[1]]
            comments.add(parts[2])
        elif kind == "note":
            notes.add(text)
    earlier = [parts for kind, _, parts in items(EARLIER) if kind == "off"]
    comments |= {c for _, _, c in earlier}

    # what the user has: values, and lines of their own with the place where they go
    used, seen, gone, own, headers = {}, set(), [], {}, {}
    section, previous, waiting = None, None, []

    def place(where):
        own.setdefault((section, where), []).extend(waiting)
        waiting.clear()

    for kind, text, parts in items(old):
        if kind == "section":
            header_notes = waiting[:]
            waiting.clear()
            section, previous = parts[0], None
            own.setdefault((section, "before"), []).extend(header_notes)
            if parts[1] not in comments:
                headers[section] = parts[1]
        elif kind == "blank":
            place(previous)          # notes before an empty line belong to what is above them
        elif kind == "note":
            if text not in notes:
                waiting.append(text)
        elif kind == "off":
            name, value, comment = parts
            known = options.get(section, {}).get(name, []) + [v for n, v, _ in earlier if n == name]
            if name in options.get(section, {}):
                place((name, "above"))
                seen.add((section, name))
                previous = name
            if comment not in comments or not any(same(value, v) for v in known):
                if name in options.get(section, {}):
                    own.setdefault((section, name), []).append(text)    # a value put aside stays with its option
                else:
                    waiting.append(text)
        elif parts:
            name, value, comment = parts
            if name in options.get(section, {}) or name in SHARED:
                place((name, "above"))
                used[section, name] = value, comment
                seen.add((section, name))
                previous = name
            else:
                gone.append((section, name, value))
                waiting.append("# no longer an option: " + " ".join(f"{name} = {value}".split("\n")))
    place(previous)

    # the example, with these values and lines
    out, new, section = [], [], None

    def finish():
        """End of a section: its lines without a place, and the options of [shared] that were put in it"""
        blank = []
        while out and not out[-1]:
            blank.append(out.pop())
        for (s, name), (value, comment) in used.items():
            if s == section and name not in options.get(section, {}):
                out.extend(own.pop((s, (name, "above")), []))
                out.append(with_comment(f"{name} = {value}", comment))
                out.extend(own.pop((s, name), []))
        out.extend(own.pop((section, None), []))
        out.extend(blank)

    for kind, text, parts in items(example):
        if kind == "section":
            finish()
            section = parts[0]
            out.extend(own.pop((section, "before"), []))
            out.append(with_comment(f"[{section}]", headers[section]) if section in headers else text)
        elif kind == "off":
            name, _, comment = parts
            if (section, name) not in seen:
                new.append((section, text))
            out.extend(own.pop((section, (name, "above")), []))
            if (section, name) in used:
                value, mine = used[section, name]
                spelling = re.match(r"#\s*([\w-]+)", text)[1]
                out.append(with_comment(f"{spelling} = {value}", comment if mine in comments else mine))
            else:
                out.append(text)
            out.extend(own.pop((section, name), []))
        else:
            out.append(text)
    finish()
    left = [line for lines in own.values() for line in lines]
    return "\n".join(out).rstrip("\n") + "\n", new, gone, left


def plain(data, without=()):
    """The options of a file, to compare two files"""
    return {(s, n.replace("_", "-")): v for s, table in data.items() for n, v in table.items() if (s, n.replace("_", "-")) not in without}


def backup_name(path):
    k = 1
    while os.path.lexists(name := path + ".bak" + (str(k) if k > 1 else "")):
        k += 1
    return name


def one_file(path, example, dry_run):
    data = read(path)
    for n, v in data.items():
        if n not in ["shared", *SECTIONS] or not isinstance(v, dict):
            sys.exit(f"{path}: " + (f"there is no section [{n}]" if isinstance(v, dict) else f"{n} is not in a section") +
                     f". The sections are {', '.join(f'[{s}]' for s in ['shared', *SECTIONS])}. Nothing was changed.")
    with open(path, encoding="utf-8-sig", newline="") as fh:
        raw = fh.read()
    old = raw.replace("\r\n", "\n")
    text, new, gone, left = update(old, example)
    try:
        kept = plain(tomllib.loads(text)) == plain(data, {(s, n) for s, n, _ in gone})
    except ValueError:
        kept = False
    if not kept or left:
        sys.exit(f"{path} is written in a way that this program does not follow. Nothing was changed: copy your values by hand into a new copy of {os.path.basename(EXAMPLE)}.")
    if text == old:
        print(f"{path}: already up to date")
        return
    if not dry_run:
        backup = backup_name(path)
        shutil.copy2(path, backup)
        with open(path, "w", encoding="utf-8", newline="\r\n" if "\r\n" in raw else "\n") as fh:
            fh.write(text)
    print(f"{path}: " + ("would be updated" if dry_run else "updated"))
    print(f"  Your options, kept: {len(plain(tomllib.loads(text)))}")
    if gone:
        print("  Turned off, because this version has no such option there. Check their names:")
        for s, n, v in gone:
            print(f"    [{s}] {n} = {v}")
    if new:
        print("  New options, turned off. Remove the # of those that you want to use:")
        for s, line in new:
            print(f"    [{s}] {line}")
    if not (gone or new):
        print("  Only the explanations or the layout change")
    if not dry_run:
        print(f"  Earlier file: {backup}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="*", default=[NAME], metavar="FILE", help=f"configuration files to update (default: {NAME} in the current folder)")
    p.add_argument("-n", "--dry-run", action="store_true", help="write nothing, only tell what would change")
    args = p.parse_args()
    for path in args.files:
        if not os.path.isfile(path):
            sys.exit(f"{path} not found. To begin a new one, copy {EXAMPLE} under the name {NAME}.")
    with open(EXAMPLE, encoding="utf-8") as fh:
        example = fh.read()
    for path in args.files:
        one_file(path, example, args.dry_run)


if __name__ == "__main__":
    main()
