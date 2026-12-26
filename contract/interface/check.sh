#!/bin/bash
# Compiles the interface of the contract, every module in dependency
# order, and links the front end. The bodies are stubs that stop; the
# check is that the interface compiles.
#
#   usage: contract/interface/check.sh
set -e

here="$(cd "$(dirname "$0")" && pwd)"
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT

files="graph_incidence \
       operation_cost \
       operation_memory \
       operation_field \
       operation_storage \
       operation_hardware \
       operation_lagrangian \
       operation_field_arithmetic \
       operation_field_functions \
       material_body \
       operation_linear_solver \
       operation_newton \
       operation_partitioner \
       operation_lagrangian_minimization \
       operation_discrete_lagrangian \
       operation_continuous_lagrangian \
       front_end"

sources=""
for f in $files; do
    sources="$sources $here/$f.f90"
done

# The functions of a field have the names of the intrinsic ones, by intent
${FC:-gfortran-15} -std=f2023 -Wall -Wno-unused-dummy-argument -Wno-intrinsic-shadow -J "$build" $sources -o "$build/front_end"
echo " PASS : the interface compiles"
