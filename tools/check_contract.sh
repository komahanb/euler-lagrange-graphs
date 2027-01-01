#!/bin/bash
# Compiles the contract, folder by folder, decides the axioms of the
# manifold, and runs its tests. Nothing that names a manifold is
# compiled for use when an axiom is false. The folders are enforced by
# what each file is given to read:
#
#   maths/abstract     reads maths/abstract alone
#   maths/concrete     reads maths/abstract, and the concretions that
#                      the table below names for that file
#   physics/concrete   its modules read the abstractions alone; a main
#                      program reads everything, since it chooses.
#
#   usage: tools/check_contract.sh
set -e -o pipefail

here="$(cd "$(dirname "$0")/.." && pwd)"
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT

# The functions of a field have the names of the intrinsic ones, by intent
compiler="${FC:-gfortran-15} -std=f2023 -Wall -Wno-unused-dummy-argument -Wno-intrinsic-shadow"

# compile <folder> <file> [<concretion>...]: the file sees the
# abstractions of mathematics, and the concretions named after it
compile() {
    local folder="$1" file="$2" given="-I$build/maths/abstract"
    shift 2
    for concretion in "$@"; do given="$given -I$build/$concretion"; done
    mkdir -p "$build/$file"
    $compiler $given -J "$build/$file" -c "$here/$folder/$file.f90" -o "$build/$file.o"
}

# The errors of the axioms of the manifold, as the type reads them. The
# bodies that compute them are compiled as if they were zero; then the
# type is compiled again with what was computed, and is refused when one
# is not zero
mkdir -p "$build/maths/abstract" "$build/proved"
cat > "$build/maths/abstract/manifold_axioms.f90" << 'ASSUMED'
module manifold_axioms
  implicit none
  integer, parameter :: axiom_error(9) = 0
end module manifold_axioms
ASSUMED
$compiler -J "$build/maths/abstract" -c "$build/maths/abstract/manifold_axioms.f90" -o "$build/manifold_axioms.o"

# The abstractions of mathematics, in dependency order
for file in graph_incidence operation_cost operation_memory operation_field \
            operation_matrix operation_hardware operation_lagrangian \
            operation_network operation_field_arithmetic operation_field_functions operation_linear_solver; do
    $compiler -J "$build/maths/abstract" -c "$here/maths/abstract/$file.f90" -o "$build/$file.o"
done
echo " PASS : maths/abstract compiles alone"

# The concretions of mathematics that name no other
for file in graph_structure operation_dense \
            operation_sparse operation_machine operation_newton operation_minimum_cut \
            operation_expression; do
    compile maths/concrete $file
done

# The kernels, and the fields and the Lagrangian that are bound to them
compile maths/concrete operation_discrete_field operation_expression
compile maths/concrete operation_discrete_lagrangian
compile maths/concrete operation_polynomial operation_discrete_field operation_sparse
compile maths/concrete operation_continuous_field operation_expression operation_polynomial operation_sparse
compile maths/concrete operation_continuous_evaluation operation_continuous_field operation_expression \
        operation_polynomial operation_sparse
compile maths/concrete operation_continuous_integral operation_continuous_field operation_expression
compile maths/concrete operation_law_structure operation_continuous_field operation_expression graph_structure
compile maths/concrete operation_continuous_lagrangian operation_continuous_field operation_expression \
        operation_polynomial operation_sparse graph_structure
compile maths/concrete operation_lagrangian_fields operation_continuous_lagrangian operation_continuous_field \
        operation_expression operation_polynomial
compile maths/concrete operation_network_units operation_continuous_field operation_expression operation_polynomial

# The bodies that make a concretion for an abstraction
compile maths/concrete operation_discrete_field_prolongation operation_discrete_field operation_continuous_field
compile maths/concrete operation_continuous_field_restriction operation_continuous_field operation_discrete_field
compile maths/concrete operation_law_values operation_continuous_field operation_continuous_lagrangian
compile maths/concrete operation_field_product operation_continuous_field operation_continuous_lagrangian operation_discrete_lagrangian
compile maths/concrete operation_lagrangian_partition graph_structure

# The default choices, the one place that names what it chooses among
compile maths/concrete operation_least_time operation_dense operation_sparse operation_machine
compile maths/concrete operation_lagrangian_minimization operation_machine operation_least_time \
        operation_newton operation_minimum_cut
echo " PASS : a concretion names no other, except those listed here"

# The link between a program and the page that runs it
mkdir -p "$build/telemetry"
$compiler -fcoarray=single -J "$build/telemetry" -c "$here/telemetry/telemetry_link.f90" -o "$build/telemetry_link.o"

# The main programs and the tests read everything
everything="$(find "$build" -mindepth 1 -maxdepth 1 -type d ! -name maths -printf '-I%p ')-I$build/maths/abstract"
objects="$(find "$build" -maxdepth 1 -name '*.o')"
# A comparison with a number that is not one is never true, so that a
# test would pass on it: the program stops where it arises
program() {
    mkdir -p "$build/programs/$2"
    $compiler -ffpe-trap=invalid $everything -J "$build/programs/$2" "$here/$1/$2.f90" $objects -o "$build/programs/$2/$2"
}
# Runs a program, without the lines of its solvers, two for each step
run() {
    "$build/programs/$1/$1" | sed -E '/^ (newton|linear)  /d'
}
# Compiles and runs the programs of a folder, as many at a time as there
# are processors, and prints what each writes, in the order of the
# names. One that fails fails the check, after all have run
export -f program run
export build here compiler everything objects
check() {
    local folder="$1" failures=0
    shift
    printf '%s\n' "$@" | xargs -P "$(nproc)" -I NAME bash -e -o pipefail -c '
        mkdir -p "$build/programs/$2"
        { program "$1" "$2"; run "$2"; } > "$build/programs/$2/output" 2>&1
        touch "$build/programs/$2/passed"' check "$folder" NAME || true
    for name in "$@"; do
        cat "$build/programs/$name/output"
        [ -e "$build/programs/$name/passed" ] || { echo " FAIL : $name"; failures=$((failures + 1)); }
    done
    [ "$failures" -eq 0 ]
}

# The axioms, decided by the bodies above. The type is then compiled
# again with the errors that they gave, and the programs read that one
program maths/concrete axioms
"$build/programs/axioms/axioms" "$build/proved/manifold_axioms.f90" | sed -E '/^ (newton|linear)  /d' \
    || { echo " FALSE : an axiom that the bodies do not decide"; exit 1; }
$compiler -J "$build/proved" -c "$build/proved/manifold_axioms.f90" -o "$build/manifold_axioms.o"
$compiler -I"$build/proved" -I"$build/maths/abstract" -J "$build/proved" -c "$here/maths/abstract/operation_field.f90" -o "$build/operation_field.o" \
    || { echo " FALSE : there is no manifold, since an axiom above is not true"; exit 1; }
mv "$build"/proved/*.mod "$build/maths/abstract"
echo " PASS : the axioms of the manifold are true"

program physics/concrete front_end
echo " PASS : the front end links"
check physics/concrete decay forced_oscillator pais_uhlenbeck mass_on_circle van_der_pol van_der_pol_pendulum \
      euler_bernoulli_beam_optimization stochastic_van_der_pol flower_stem triple_pendulum orbiting_satellite \
      satellite_attitude rigid_aircraft elastic_beams elastic_hypotheses taylor_green_vortex airfoil_wake gas_stream \
      van_der_pol_learner rotor_blade rotor_flight cantilever_sheet hinge_load lifting_wing airplane
check maths/concrete test_structure test_expression test_kernels test_lagrangian
