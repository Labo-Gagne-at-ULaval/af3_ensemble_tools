#!/usr/bin/env bash
# Runs all the analysis programs on an ensemble of AlphaFold 3 models. --help explains it.
# It only starts the other programs, which must be in the same folder. Written for bash 3.2 or later, which macOS has.

usage() {
    cat <<'END'
usage: af3_ensemble_all.sh MODELS [options]

Runs all the analysis programs on an ensemble of AlphaFold 3 models, one after the other:

  1. chimerax_addh_hbonds.py     adds the hydrogens, in MODELS_H/ (models that already have them are skipped)
  2. af3_ensemble_hbonds.py      hydrogen bonds                            results_full/hbonds/
  3. af3_ensemble_contacts.py    salt bridges, hydrophobic interactions    results_full/contacts/
  4. af3_ensemble_asa.py         solvent accessible surface area           results_full/asa/
  5. af3_ensemble_phipsi.py      backbone angles                           results_full/phipsi/
  6. af3_ensemble_plddt.py       pLDDT of the models and of the residues   results_full/plddt/

and, with --reduce:

  7. af3_ensemble_dedup.py       reduces the ensemble, without losing any measured interaction    reduced/
  8. the five measurements on the reduced ensemble                         results_reduced/
  9. the comparison of the full and reduced ensembles, except the pLDDT    compare/

MODELS is the folder that holds the models (.cif).

What to do
  --reduce            also do steps 7 to 9
  --nohbonds          leave out the hydrogens and the hydrogen bonds; ChimeraX is then not needed
  --hydrogens FOLDER  the models with hydrogens are already in this folder: do not start ChimeraX
  --results FOLDER    folder of the results, instead of results_full
  --results-reduced FOLDER  with --reduce, that of the reduced ensemble, instead of results_reduced
  --comparison FOLDER       with --reduce, that of the comparison, instead of compare
  -o, --out FOLDER    folder in which all these folders are written (default: the current one)
  --resume            keep the results that are already there, and do only what is missing
  --overwrite         replace the results that are already there
  --dry-run           only show the commands

Given to the programs that have them
  --start N           number of the first residue, e.g. 30, or A:30,B:3
  --offset N          instead of --start: added to all residue numbers
  --exclude RANGES    residues left out of the measurements, except the pLDDT, e.g. A:194-211
  --title TEXT        title on top of the plots
  --png --svg --pdf   write the plots in this format. Without them, only the reduction has plots
  --nopng --nosvg --nopdf  do not, when the configuration file asks for it
  --threads N         number of processes
  --config FILE       use this configuration file instead of af3_ensemble.toml
  --noconfig          do not read af3_ensemble.toml

The other options, such as the cutoffs, go in the configuration file, af3_ensemble.toml, in the current folder: every program reads it.
There, the out of a program is the name of its folder in results_full/, results_reduced/ and compare/, instead of hbonds, contacts, ...,
and that of [dedup] is used instead of reduced. Only the last part of a path is used. The section [all] is for this script: results,
results-reduced, comparison and out.
All that is printed is also kept in run.log, in the folder of the results. --resume adds to it.
A measurement that fails does not prevent the others, but the reduction needs them all.
The Python used is the first of $PYTHON, python and python3 that has numpy, scipy and matplotlib.

Examples
  af3_ensemble_all.sh models --start 30 --png
  af3_ensemble_all.sh models --start 30 --png --reduce --resume
  af3_ensemble_all.sh models --nohbonds -o tLRAT
  af3_ensemble_all.sh models --results results_msa2
END
}

stop() { echo "af3_ensemble_all.sh: $*" >&2; exit 2; }

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd) || exit 2
shown=$here/                                    # the folder of the programs, in the commands that are printed
[ "$here" != "$(pwd -P)" ] && [ "$here" != "$PWD" ] || shown=""
command=$(printf '%q ' "$0" "$@")
models="" hydrogens="" reduce="" hbonds=1 resume="" overwrite="" dry="" numbered=""
folders_given=() config=() common=() numbering=() exclude=()     # what is given to the programs, by which ones take it

while [ $# -gt 0 ]; do
    case $1 in --?*=*) option=${1%%=*}; value=${1#*=}; shift; set -- "$option" "$value" "$@"; joined=1 ;; *) joined="" ;; esac
    case $1 in
        -o|--out|--results|--results-reduced|--comparison|--hydrogens|--start|--offset|--exclude|--title|--threads|--config) [ $# -ge 2 ] || stop "$1 needs a value" ;;
        -*) [ -z "$joined" ] || stop "$1 takes no value, or does not exist; see --help" ;;
    esac
    case $1 in
        -h|--help) usage; exit 0 ;;
        -o|--out) folders_given+=("out=$2"); shift ;;
        --results|--results-reduced|--comparison) folders_given+=("${1#--}=$2"); shift ;;
        --hydrogens) hydrogens=$2; shift ;;
        --start|--offset) [ -z "$numbered" ] || stop "give --start or --offset once, not both"
                          numbered=1; numbering=("$1=$2"); shift ;;     # with =, as the value can begin with -
        --exclude) exclude=("$1=$2"); shift ;;
        --title|--threads) common+=("$1=$2"); shift ;;
        --config) config=("$1=$2"); shift ;;
        --noconfig) config=("$1") ;;
        --png|--svg|--pdf|--nopng|--nosvg|--nopdf) common+=("$1") ;;
        --reduce) reduce=1 ;;
        --nohbonds) hbonds="" ;;
        --resume) resume=1 ;;
        --overwrite) overwrite=1 ;;
        --dry-run) dry=1 ;;
        -*) stop "there is no option $1; see --help" ;;
        *) [ -z "$models" ] || stop "give one folder of models only ($models, $1)"
           models=$1 ;;
    esac
    shift
done

[ -n "$models" ] || { usage >&2; exit 2; }
[ -d "$models" ] || stop "$models is not a folder"
[ -z "$resume" ] || [ -z "$overwrite" ] || stop "give --resume or --overwrite, not both"
[ -z "$hydrogens" ] || [ -n "$hbonds" ] || stop "give --hydrogens or --nohbonds, not both"
[ -z "$hydrogens" ] || [ -d "$hydrogens" ] || stop "$hydrogens is not a folder"

case $models in *[!/]*) while [ "${models%/}" != "$models" ]; do models=${models%/}; done ;; esac
case ${models##*/} in .|..) models=$(cd "$models" && pwd) ;; esac
case $models in -*) models=./$models ;; esac    # not an option of the programs
case $hydrogens in -*) hydrogens=./$hydrogens ;; esac

kinds=(contacts asa phipsi plddt)
[ -z "$hbonds" ] || kinds=(hbonds "${kinds[@]}")

# ---------------------------------------------------------------- before any work
python=""
for p in "$PYTHON" python python3; do
    if [ -n "$p" ] && "$p" -c 'import numpy, scipy, matplotlib' >/dev/null 2>&1; then python=$p; break; fi
done
[ -n "$python" ] || stop "no Python with numpy, scipy and matplotlib was found. Activate the environment where they are installed, or: pip install -r $here/requirements.txt"

# the output folders, and whether the contacts use the hydrogen bonds: from the configuration file, which is also checked
settings=$("$python" -c '
import os, sys
sys.path.insert(0, sys.argv[1])
from af3_ensemble_config import NAME, read
reduce, given = sys.argv[2], sys.argv[3]
typed = dict(a.split("=", 1) for a in sys.argv[4:])
path = given[len("--config="):] or NAME
data = read(path) if given != "--noconfig" and (given or os.path.lexists(path)) else {}
section = lambda s: data[s] if isinstance(data.get(s), dict) else {}
safe = lambda v: os.path.join(".", v) if v.startswith("-") else v      # not an option of the programs
own = {n.replace("_", "-"): v for n, v in section("all").items()}
top = {"out": ".", "results": "results_full", "results-reduced": "results_reduced", "comparison": "compare"}
for n in own:
    if n not in top:
        sys.exit(f"{path}, [all]: there is no option {n}. The options are " + ", ".join(top) + ".")
for n in top:
    v = typed.get(n, own.get(n, top[n]))
    if not isinstance(v, str) or not v or "\n" in v or "," in v:         # the other programs take a comma as the end of a name
        sys.exit(f"{n} must be the name of a folder, in text and without comma, not {v!r}")
    top[n] = v if n in typed else os.path.expanduser(v)
base = top.pop("out")
names = {}
for s, default in dict(hbonds="hbonds", contacts="contacts", asa="asa", phipsi="phipsi", plddt="plddt", dedup="reduced").items():
    out = section(s).get("out", default)
    name = os.path.basename(out.rstrip("/")) if isinstance(out, str) else ""
    if name in ("", ".", "..") or "\n" in name:
        sys.exit(f"{path}, [{s}]: out must be the name of a folder, between quotes, not {out!r}")
    if name in names.values():
        sys.exit(f"{path}, [{s}]: out = {name!r} is already the name of another folder of results")
    names[s] = name
top["dedup"] = names.pop("dedup")
top = {n: safe(os.path.normpath(os.path.join(base, v))) for n, v in top.items()}
real = {n: os.path.realpath(v) for n, v in top.items() if reduce or n == "results"}
for a in real:
    for b in real:
        if a != b and os.path.join(real[a], "").startswith(os.path.join(real[b], "")):
            sys.exit("The folder of {}, {}, must not be that of {}, {}, nor be inside it".format(*(w for n in (a, b) for w in (n.replace("dedup", "the reduction"), top[n]))))
for n, v in {**names, **top}.items():
    print(n.replace("-", "_") + "=" + v)
print("use_hbonds=" + ("1" if section("contacts").get("hbonds") else ""))
' "$here" "$reduce" "${config[0]}" ${folders_given[@]+"${folders_given[@]}"}) || exit 2
while IFS= read -r line; do printf -v "name_${line%%=*}" '%s' "${line#*=}"; done <<< "$settings"
full=$name_results results_reduced=$name_results_reduced compare=$name_comparison reduced=$name_dedup

finished() { [ -f "$1/report.json" ]; }         # the programs write it last

named() { local v=name_$1; printf '%s' "${!v}"; }   # KIND: the name of its folder

# a second result of the same kind, under another name, would stop the reduction and the query program
twice=()
for top in "$full" ${reduce:+"$results_reduced"}; do
    for k in "${kinds[@]}"; do
        for f in "$top"/*/report.json; do
            d=${f%/report.json}
            if [ -f "$f" ] && [ "${d##*/}" != "$(named "$k")" ] && grep -q "\"program\": *\"af3_ensemble_$k\"" "$f"; then
                twice+=("$(printf '%q  ->  %q' "$d" "$top/$(named "$k")")")
            fi
        done
    done
done
if [ ${#twice[@]} -gt 0 ]; then
    echo "There are results of an earlier run under other names than those asked now:" >&2
    printf '  %s\n' "${twice[@]}" >&2
    stop "rename them as shown (mv) and add --resume to keep them, or delete them, or use --results or -o to write elsewhere"
fi

if [ -z "$resume$overwrite" ]; then
    there=()
    for k in "${kinds[@]}"; do
        n=$(named "$k")
        folders=("$full/$n")
        [ -z "$reduce" ] || folders+=("$results_reduced/$n")
        [ -z "$reduce" ] || [ "$k" = plddt ] || folders+=("$compare/$n")
        for f in "${folders[@]}"; do ! finished "$f" || there+=("$f"); done
    done
    [ -z "$reduce" ] || ! finished "$reduced" || there+=("$reduced")
    if [ ${#there[@]} -gt 0 ]; then
        echo "There are already results in:" >&2
        printf '  %s\n' "${there[@]}" >&2
        stop "add --resume to keep them and do only what is missing, --overwrite to replace them, or --results or -o to write elsewhere"
    fi
fi

# ---------------------------------------------------------------- the steps
outcome=() failed=0

run() {     # NAME PROGRAM ARGUMENTS...: starts a program, and notes how it ended
    local name=$1 program=$2 begin=$SECONDS status
    shift 2
    echo
    echo "=== $name"
    printf '%q' "$python"; printf ' %q' "$shown$program" "$@"; echo
    [ -z "$dry" ] || return 0
    "$python" "$here/$program" "$@"
    status=$?
    if [ $status -eq 0 ]; then
        outcome+=("done    $name ($((SECONDS - begin)) s)")
    else
        outcome+=("FAILED  $name"); failed=$((failed + 1))
    fi
    return $status
}

step() {    # NAME FOLDER AGAIN PROGRAM ARGUMENTS...: the same, unless the results are in FOLDER. AGAIN: they are out of date
    local name=$1 folder=$2 again=$3 program=$4 replace=()
    shift 4
    did=""
    if finished "$folder"; then
        if [ -n "$resume" ] && [ -z "$again" ]; then
            outcome+=("kept    $name, already in $folder/")
            return 0
        fi
        replace=(--overwrite)
    fi
    did=1
    run "$name" "$program" "$@" -o "$folder" ${replace[@]+"${replace[@]}"} ${config[@]+"${config[@]}"} ${common[@]+"${common[@]}"}
}

measure() { # NAME FOLDER AGAIN ARGUMENTS...: the five measurements. fresh_KIND tells which ones were made now
    local name=$1 folder=$2 again=$3 k input without also
    shift 3
    for k in "${kinds[@]}"; do
        input=$models without=(${exclude[@]+"${exclude[@]}"})
        also=()
        # the hbonds of [contacts] says that they are wanted; those to use are the ones measured here, which hold the reduced ensemble too
        [ "$k" != contacts ] || [ -z "$hbonds" ] || [ -z "$name_use_hbonds" ] || also=(--hbonds "$full/$name_hbonds")
        [ "$k" != plddt ] || without=()         # it has no --exclude: it proposes what to give to the others
        if [ "$k" = hbonds ]; then
            [ -n "$with_h" ] || { outcome+=("FAILED  $name: hbonds, as there are no hydrogens"); failed=$((failed + 1)); continue; }
            input=$with_h
        fi
        step "$name: $k" "$folder/$(named "$k")" "$again" "af3_ensemble_$k.py" "$input" "$@" ${also[@]+"${also[@]}"} \
            ${numbering[@]+"${numbering[@]}"} ${without[@]+"${without[@]}"}
        [ -z "$did" ] || eval "fresh_$k=1"
    done
}

finish() {
    echo
    if [ -n "$dry" ]; then echo "Nothing was run (--dry-run)."; exit 0; fi
    echo "=== Summary ($((SECONDS / 60)) min $((SECONDS % 60)) s)"
    printf '  %s\n' "${outcome[@]}"
    if [ $failed -gt 0 ]; then
        echo
        echo "$1"
        exit 1
    fi
    echo
    echo "Next, for example:"
    if [ -n "$reduce" ]; then
        printf '  %q %q %q %q\n' "$python" "${shown}af3_ensemble_query.py" "$full" "$results_reduced"
    else
        printf '  %q %q %q\n' "$python" "${shown}af3_ensemble_query.py" "$full"
    fi
    exit 0
}

work() {
    trap 'echo; echo "Stopped. The same command with --resume continues."; exit 130' INT
    with_h=$hydrogens
    if [ -n "$hbonds" ] && [ -z "$hydrogens" ]; then
        with_h=${models}_H
        # not needed when --resume finds all the hydrogen bonds
        if [ -z "$resume" ] || ! finished "$full/$name_hbonds" || { [ -n "$reduce" ] && ! { finished "$reduced" && finished "$results_reduced/$name_hbonds"; }; }; then
            run "hydrogens" chimerax_addh_hbonds.py "$models" "$with_h" ${config[@]+"${config[@]}"} || with_h=""
        fi
    fi

    measure "full ensemble" "$full" ""
    advice="See the messages of what failed, above. Then the same command with --resume does only what is missing."
    [ -n "$with_h" ] || [ -z "$hbonds" ] || advice="$advice
Without ChimeraX: --nohbonds leaves out the hydrogen bonds, and --hydrogens FOLDER uses hydrogens added by another program."
    [ -n "$reduce" ] || finish "$advice"
    [ $failed -eq 0 ] || finish "The ensemble was not reduced, as this uses the measurements. $advice"

    for k in contacts asa hbonds; do
        v=fresh_$k
        if [ -n "$resume" ] && finished "$reduced" && [ -n "${!v}" ]; then
            outcome+=("note    $reduced/ was made before the $k of the full ensemble, and so without them. --overwrite makes it again")
        fi
    done
    step "reduction" "$reduced" "" af3_ensemble_dedup.py "$models" --keep-interactions "$full" ${numbering[@]+"${numbering[@]}"} \
        || finish "The reduced ensemble was not measured. $advice"
    again=$did

    full_hbonds=$fresh_hbonds full_contacts=$fresh_contacts full_asa=$fresh_asa full_phipsi=$fresh_phipsi
    fresh_hbonds="" fresh_contacts="" fresh_asa="" fresh_phipsi=""
    measure "reduced ensemble" "$results_reduced" "$again" --only "$reduced/models"

    for k in "${kinds[@]}"; do
        [ "$k" != plddt ] || continue               # it has no --compare
        n=$(named "$k")
        if [ -z "$dry" ] && ! finished "$results_reduced/$n"; then continue; fi     # it has just failed
        a=full_$k b=fresh_$k
        step "comparison: $k" "$compare/$n" "${!a}${!b}" "af3_ensemble_$k.py" --compare "$full/$n" "$results_reduced/$n" --names full reduced
    done
    finish "$advice"
}

if [ -n "$dry" ]; then work; fi

# all that is printed also goes in run.log
mkdir -p "$full" || stop "$full cannot be made"
log=$full/run.log
[ -n "$resume" ] && [ -s "$log" ] && echo >> "$log" || : > "$log" || stop "$log cannot be written"
printf '# %s, in %s\n$ %s\n' "$(date '+%Y-%m-%d %H:%M:%S %z')" "$PWD" "${command% }" >> "$log"
export PYTHONUNBUFFERED=1                       # show the text as it comes, although it does not go straight to a terminal
work 2>&1 | tee -ia "$log"                      # -i: tee goes on after Ctrl-C, to keep the last lines
exit "${PIPESTATUS[0]}"
