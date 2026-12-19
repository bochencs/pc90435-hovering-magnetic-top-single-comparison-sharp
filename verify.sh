#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
cd "$(dirname "$0")"
outdir="${1:-build}"
mkdir -p "$outdir"
compiler="${CXX:-c++}"
"$compiler" --version | sed -n '1,2p'
pids=()
for name in root outside local field; do
    (
        "$compiler" -std=c++20 -O3 -ffp-contract=off -fno-fast-math -Wall -Wextra ${EXTRA:-} "$name.cpp" -o "$outdir/$name"
        "$outdir/$name" > "$outdir/$name.log"
        grep '^PASS ' "$outdir/$name.log"
    ) &
    pids+=("$!")
done
failed=0
for job in "${pids[@]}"; do wait "$job" || failed=1; done
if [[ "$failed" == 1 ]]; then echo 'FAILED';exit 1;fi
echo 'ALL FOUR CHECKS PASSED'
