# Progress of the integration

One line per step: what was done, which mains build, which numbers match.

## Rules in force (Komahan, 2026-12-19)

- No compatibility shims. The old minimize forms (estimate, by=, checkpoint, snapshots, converged, continued, start), minimize_on_points, minimize_on_parts, minimize_together and discretize on a Lagrangian, a residual or a field go.
- Every call site of CALL_SITES.md is converted to the one call. A converted main is the contract, and its interface is then fixed.
- A main that picks its own minimizer keeps the pick through the internal minimizer interface, not the front-end minimize; each is logged below as open item 2.
- No knobs, flags or defaults on the front end; the elimination is chosen by the cost model of operation_execution_lagrangian (settles open item 1).
- Each part of an assembly keeps its own scheme; ties are laws with multipliers.
- Tests are converted at their call sites alone; no check and no expected number is edited.
- Anything that needs the interface of a converted main changed is recorded under Stopped, and the work moves on.

## Steps

1. Set-up: master 44937037 checked out apart for the baseline, the branch in a worktree of its own; gfortran 15 is what Makefile.in selects.
2. Probe: the old minimize(estimate, solution) and the locked minimize(solution, from=) are ambiguous in one generic under gfortran 15, so the old form is removed, not kept beside the new one. The generic restriction, sharing its name with the type, extends across modules and compiles.
3. Library: the discrete manifold carries the chain, the method and the placement; restriction(L, onto=omega_h) for a Lagrangian, a residual and a field replaces discretize; one minimize(solution[, from=]) on each; assembly([L1, L2]) replaces minimize_together; the scheduled march and the join form the multipliers of the design by the one procedure, with the rate of the instants. Every module passes the syntax check of gfortran 15. Not built or run yet: no number is checked.
4. Newton: leading_derivative, and leading_jacobian on an operation, the whole jacobian by default. Syntax check alone.
5. The solution's component verdict, and its type, are renamed outcome: the vocabulary check refuses verdict. van_der_pol_locked.f90, HANDOFF.md and CALL_SITES.md follow. The local arrays of the contract tests that the check refused are renamed retained.
6. Converted, syntax check alone: rotorcraft-dynamics, satellite-dynamics, flight-dynamics, forced_oscillator, mass_on_circle, pais_uhlenbeck, image_ranks.
7. Converted, syntax check alone: airfoil, beam, cantilever, stem, taylor_green, constraint_tiers, van_der_pol. stochastic_van_der_pol reads modules the library has not and cannot be checked; it is not in its Makefile.
8. Library: the estimate of a solution is not formed where a family of the chain has no enrichment (dirk(4), bdf(6), Newmark), in place of stopping the program.
9. Converted, syntax check alone: van_der_pol_neural, learner_continuous_adjoint, test/finite-element, test/graph-scheme, test/graph-network, test/graph-execution. No check and no expected number is edited.
10. The optimised build of the branch is begun from the sources of step 9.

## Decisions

- The name of what a minimization reached is outcome (solution % outcome % converged, stationarity, estimate), by the rule that check_naming.sh decides names. No commit passes the hook by.
- The start of a block. A setting nearer_start, which chose between the estimate and the history by their residuals, was added at step 3 and removed: no flags or defaults. Open: the chain, family_at and the placement's reach do not decide it, since none tells a constant estimate from a solution given as the estimate. The behaviour is the one of master, the estimate unless continued is stated, and a main that stated continued states it through the internal minimizer.
- discrete_minimizer holds checkpoint, snapshots, continued, start and start_of_space, for the mains of open item 2 alone; the front-end call reads none.
- A solution that is not converged is returned with outcome % converged false and a line printed, where the old call without converged= stopped the program.
- In the tests a solve that does not converge still stops the program, stated after each call: their estimate is often the exact solution, so that a failed solve would have read as an error of zero.
- partition_lagrangian: against= and quiet are stated on the Lagrangian; its solution is the type image_partition.
- The worktree of the branch is ~/git/euler-lagrange-graphs-contract.

## Open item 2: mains that pick their own minimizer

"Elimination" is elimination(dense_direct()).

- triple_pendulum, triple_pendulum_sensitivity: elimination, 1e-13, chord, continued
- blade_on_hub: elimination, equilibrated for the beam, 1e-13, chord, continued
- rotor_wake_inflow: elimination, 1e-10
- rotorcraft_dynamics: from the setup file, with continued, start and start_of_space
- planet_gravity: elimination, 1e-12, continued
- satellite_dynamics: elimination, 1e-12, chord, the design stops, continued, a predictor minimizer at 1e-6; one site from the setup file
- flight_dynamics: elimination, 1e-10, chord, 50 design iterations at one site, continued at the other
- forced_oscillator: elimination, 1e-14
- mass_on_circle: elimination(gmres(1e-14)), 1e-13, the matrix-free form the program tests
- distribution_lagrangian: newton(dense_direct()), 100 design iterations
- pitching_plunging_airfoil: elimination, equilibrated, block triangular, chord, design iterations; dense_direct equilibrated, block triangular
- shed_wake, wake_share: elimination, 1e-12
- euler_bernoulli_beam, the hub: continued alone
- euler_bernoulli_beam_optimization: the default gmres, design iterations
- cantilever_topology, flower_stem: dense_direct equilibrated, block triangular, design iterations
- taylor_green_vortex, taylor_green_vortex_3d: gmres by gauss_seidel(4), 1e-3; the gauge reaction makes the default an elimination, 906 s against 10.8 s
- constraint_tiers: elimination, 1e-20, continued
- van_der_pol: tolerance and elimination by its arguments 6 and 8
- van_der_pol_studies: tolerance and design stops from the setup
- van_der_pol_stiff: tolerance by its argument 10, 1e-12
- van_der_pol_pendulum: continued alone
- van_der_pol_neural, test/graph-network: the design options of the training
- taylor_green_study, van_der_pol_study: checkpoint, snapshots
- bdf_blend: continued=.false.; march_estimates: monitors, continued, one Newton step, predictors, a measure, gmres

## Stopped
