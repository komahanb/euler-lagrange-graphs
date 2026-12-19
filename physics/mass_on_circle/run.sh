#!/bin/bash
# Build the library and run the mass on a circle: the body and the
# closure summed in either order and declared in either order, the
# objectives as pieces and fused, their gradient and hessian; then the
# refusals of a row declared twice and of a row declared by no unknown.
set -e

problem_dir="$(cd "$(dirname "$0")" && pwd)"

if [ "${ELGRAPH_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$problem_dir/../.." && ./build.sh >/dev/null )
fi

make -C "$problem_dir" clean >/dev/null 2>&1 || true
make -C "$problem_dir" >/dev/null

cd "$problem_dir"
./mass_on_circle
declare -A reason=([twice]="two laws are in the row of the unknown" [count]="one component for each" \
    [derivative]="each an unknown of")
for case in twice count derivative; do
    if ./mass_on_circle "$case" > refusal.out 2>&1; then echo " FAIL : '$case' accepted"; exit 1; fi
    grep -q "${reason[$case]}" refusal.out && echo " PASS : a row declared '$case' is refused, loudly" \
        || { cat refusal.out; exit 1; }
done
rm -f refusal.out
