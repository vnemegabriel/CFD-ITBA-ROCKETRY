#!/bin/bash
# ./continueCase.sh [--np <N>] <run-dir> [<run-dir> ...]
#
# Runs existing runs further, one after the other, until the convergence
# criterion accepts each one or it reaches maxIter.  A converged run only gets
# its check recorded in run.info.  First it puts the current Allrun,
# Allcontinue, machineLog.py and convergence.py in the run, adds the
# "convergence" block of its template's config.json if the run has none, and
# empties system/FOs/FOrunTimeControl of a run made before the criterion.
# See docs/guide, "Convergence criterion".
set -u
ROOT=$(cd "$(dirname "$0")" && pwd)
NP=()
[ "${1:-}" = --np ] && { NP=("$2"); shift 2; }
[ $# -ge 1 ] || { sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "source the OpenFOAM bashrc first"; exit 1; }

for RUN in "$@"; do
    RUN=$(cd "$RUN" && pwd) || continue
    APP=$(cat "$RUN/system/controlDictBase" "$RUN/system/controlDict" 2>/dev/null |
          awk '$1 == "application" {gsub(";", "", $2); print $2; exit}')
    case "$APP" in
        rhoCentralFoam) T=central ;;
        rhoPimpleFoam)  T=pimple ;;
        *) echo "!! $RUN: no template for application '$APP', skipping"; continue ;;
    esac
    echo "== $(basename "$RUN")  ($T)"
    cp "$ROOT/common/Allrun" "$ROOT/common/Allcontinue" "$ROOT/common/machineLog.py" \
       "$ROOT/post/convergence.py" "$RUN/"
    chmod +x "$RUN/Allrun" "$RUN/Allcontinue"
    python3 -I "$RUN/convergence.py" "$RUN" --merge "$ROOT/case-$T/config.json" || continue
    [ -s "$RUN/system/FOs/FOrunTimeControl" ] &&
        echo "// replaced by the convergence criterion (Allcontinue)" > "$RUN/system/FOs/FOrunTimeControl"
    printf '\ncontinue_%s\n{\n    commit      "%s";\n}\n' "$(date +%Y%m%d-%H%M%S)" \
        "$(git -C "$ROOT" describe --always --dirty 2>/dev/null || echo unknown)" >> "$RUN/run.info"
    ( cd "$RUN" && ./Allcontinue "${NP[@]}" < /dev/null )
    echo "== $(basename "$RUN")  exit $?"
done
