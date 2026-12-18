#!/bin/bash
# Build and run the learner's continuous adjoint against its discrete
# one. The learner of van_der_pol_neural, its dissipation the
# perceptron of cosh - 1 units, of their normalization, of products of
# normalized factors or of products of shapes one at unit distance, has
# its adjoint formed before the
# discretization and solved with the motions as one two-point block,
# and its gradient is compared with kappa = -dJ/dw of the discrete
# Lagrangian as the instants are refined, for each unit:
#
#     learner_continuous_adjoint
#
# The training itself, van_der_pol_neural, runs for minutes and is run
# by hand; its header lists its arguments.
set -e

dir="$(cd "$(dirname "$0")" && pwd)"
if [ "${ELGRAPH_SKIP_LIBRARY_BUILD:-0}" != 1 ]; then
    ( cd "$dir/../.." && ./build.sh >/dev/null )
fi
make -C "$dir" learner_continuous_adjoint >/dev/null

cd "$dir"
echo "== learner_continuous_adjoint"
./learner_continuous_adjoint
