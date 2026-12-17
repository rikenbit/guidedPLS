#!/usr/bin/env bash
# Old-vs-new comparison of guidedPLS, each version installed in its own
# temporary library and run in its own `Rscript --vanilla` process.
#
# Usage: dev/compare_versions/run_compare.sh [BASE_REF] [WORKDIR]
#   BASE_REF : git ref of the old version (default: ab5a14e = v1.2.1)
#   WORKDIR  : scratch directory (default: mktemp -d); nothing is written
#              into the repository
# Environment: RSCRIPT / RCMD (default: Rscript / R from PATH). Both
# versions use the same R, BLAS/LAPACK and thread settings.
set -euo pipefail
BASE_REF=${1:-ab5a14ebba10231fefc1c4d10a108841498f434b}
WORK=${2:-$(mktemp -d)}
RSCRIPT=${RSCRIPT:-Rscript}
RCMD=${RCMD:-R}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
mkdir -p "$WORK"/{old_src,lib_old,lib_new,out}

echo "# old source: $BASE_REF ($(git -C "$REPO" rev-parse "$BASE_REF"))"
git -C "$REPO" archive "$BASE_REF" | tar -x -C "$WORK/old_src"
echo "# new source: working tree of $REPO (HEAD $(git -C "$REPO" rev-parse HEAD))"
git -C "$REPO" status --short
"$RCMD" CMD INSTALL --no-test-load --library="$WORK/lib_old" "$WORK/old_src" > "$WORK/install_old.log" 2>&1
"$RCMD" CMD INSTALL --no-test-load --library="$WORK/lib_new" "$REPO" > "$WORK/install_new.log" 2>&1

"$RSCRIPT" --vanilla "$HERE/make_inputs.R" "$WORK/inputs.rds"
"$RSCRIPT" --vanilla "$HERE/run_fit.R" "$WORK/lib_old" "$WORK/inputs.rds" "$WORK/old.rds" old
"$RSCRIPT" --vanilla "$HERE/run_fit.R" "$WORK/lib_new" "$WORK/inputs.rds" "$WORK/new.rds" new
"$RSCRIPT" --vanilla "$HERE/compare.R" "$WORK/inputs.rds" "$WORK/old.rds" "$WORK/new.rds" "$WORK/out"
"$RSCRIPT" --vanilla "$HERE/controls.R" "$WORK/inputs.rds" "$WORK/old.rds" "$WORK/out"
echo "# results in $WORK/out"
