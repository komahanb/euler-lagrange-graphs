#!/bin/bash
# Build the library and run the laws of a network (operation_network):
# the members, the two forms, the layers given, the weights shared, the
# training and the law learned from its residual; then the refusals.
set -e

suite_dir="$(cd "$(dirname "$0")" && pwd)"

if [ "${ELGRAPH_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$suite_dir/../.." && ./build.sh >/dev/null )
fi

make -C "$suite_dir" clean >/dev/null 2>&1 || true
make -C "$suite_dir" >/dev/null

cd "$suite_dir"
./run
declare -A reason=([start]="one value is required per weight" [inputs]="one field is required per input" \
    [width]="one unit a layer" [name]="longer than a design coordinate" [given]="connected by its constructor")
for case in start inputs width name given; do
    if ./run "$case" > refusal.out 2>&1; then echo " FAIL : '$case' accepted"; exit 1; fi
    grep -q "${reason[$case]}" refusal.out && echo " PASS : '$case' is refused, loudly" || { cat refusal.out; exit 1; }
done
rm -f refusal.out
