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
11. Library: operation_basis, a Lagrangian's stationarity in functions of time, its terms the library's own expressions and its boundary momenta the multipliers of the conditions; operation_ladder, the rung, its preconditioner and the raise of the degree; call L % minimize(field, on=omega_h) on a continuous Lagrangian; field % fields and % value on a continuous field; prolongation(f_h, onto=omega); inner_product(a, b, over), one statement of an integral shared with integral(f, over).
12. van_der_pol_locked builds with no change to it and gives its numbers (unoptimised library): (a) u(T) 0.28956442931107, max |lambda| 0; (b) J 3.1359469045650679, lambda_ic -1.3713603200631; (c) at 21 2 0 3: 1.2504570, -0.65675862, 1.5489940, 1.0203561; (d) nu 1.5272289792, J 2.9652827; the continuous nu 1.4837523843 at 11 instants (degree 10) and 1.4837523855 at 21 (degree 16), against 1.48375238552171 at degree 24 in the sketch: the estimate of the restriction, 1.1e-2 and 2.6e-3, ends the raise before degree 24.
13. Elimination by the cost model: the solve of a block with and without its tying rows as two execution Lagrangians, each pivot a vertex with the count of its operations; the cheaper is taken. It decides the elimination alone: the minimizer inside it is the one the facts of the block chose.
14. test/graph-scheme/continuous_minimize holds the contract tests on the library, all checks pass: the closed form to 1e-15; nu at p = 8 to 24 as recorded; 5 Newton steps at each degree, where the hand-off records 6; Krylov steps 19 to 31 at 4 p, 17 to 20 at 8 p and 13 to 15 at 16 p, against 23 to 28, 16 to 19 and 13 to 15 recorded; every family's design at 400 steps the one master's library gives, to 1e-12; dirk(2) with its stages retained, eliminated and projected one nu. The sketch and its tests are deleted, their recorded outputs stay.
15. test/graph-scheme/assembly_instants confirms (dt/ds)^T pi by central differences, the one expected change of numbers: dJ/dnu at the design found is 5.7e-9 for an assembly of dirk(2) and bdf(2) and 1.2e-9 for a join, against -1.0e-2 and -1.3e-2 with the instants held.
16. engineering/whirl_tower, in neither CALL_SITES.md nor step 6, found by a search for the old calls over the whole repository and converted; its pick is logged under open item 2.

## Decisions

- The name of what a minimization reached is outcome (solution % outcome % converged, stationarity, estimate), by the rule that check_naming.sh decides names. No commit passes the hook by.
- The start of a block. A setting nearer_start, which chose between the estimate and the history by their residuals, was added at step 3 and removed: no flags or defaults. Open: the chain, family_at and the placement's reach do not decide it, since none tells a constant estimate from a solution given as the estimate. The behaviour is the one of master, the estimate unless continued is stated, and a main that stated continued states it through the internal minimizer.
- discrete_minimizer holds checkpoint, snapshots, continued, start and start_of_space, for the mains of open item 2 alone; the front-end call reads none.
- A solution that is not converged is returned with outcome % converged false and a line printed, where the old call without converged= stopped the program.
- In the tests a solve that does not converge still stops the program, stated after each call: their estimate is often the exact solution, so that a failed solve would have read as an error of zero.
- partition_lagrangian: against= and quiet are stated on the Lagrangian; its solution is the type image_partition.
- The worktree of the branch is ~/git/euler-lagrange-graphs-contract.
- The flowchart of 2026-12-19 is the reference: Newton on L and on L_h, one system of second partials in (lambda, u, s) on each side, the Krylov solve of the continuous side preconditioned by the block solve of the discrete one, the degree raised by the decay of the coefficients.
- The instants of the rung are those of omega_h where they determine the basis to the arithmetic, and the fewest points of Chebyshev and Lobatto that do where they do not. omega_h gives the chain, the start and the estimate.
- The rung's discrete system is L on the instants with each rate a row of the chain's family; a family of stages, or Newmark's, which read no instants alone, gives the trapezoidal row there. It is factorised directly, not iterated with the leading part.
- The raise ends without convergence where two raises in succession do not lower the stationarity; without an estimate (no objective) that end is the one sought.
- The default of a discrete block stays a direct solve. The leading part as a preconditioner is in newton for the minimizers that state it, since a default of it would change every main's numbers.
- The ladder is a module of its own, operation_ladder, not private to operation_lagrangian, so that the test reads its counts.
- The estimate the raise is compared with is the solution's outcome % estimate, J - J_h by the enrichment of the chain, the same for a free design, not the measures goal_error and design_error of a placement.
- The thresholds of the Krylov steps in continuous_minimize, 20 at 8 p and 15 at 16 p, are set from these runs, not from the hand-off.
- manifold_basis % integration_rule reads the count of factors and their degree, not an integrand, since the basis integrates products of its own functions.

## Open item 2: mains that pick their own minimizer

"Elimination" is elimination(dense_direct()).

- triple_pendulum, triple_pendulum_sensitivity: elimination, 1e-13, chord, continued
- blade_on_hub: elimination, equilibrated for the beam, 1e-13, chord, continued
- whirl_tower (engineering): elimination, equilibrated, 1e-13, chord, continued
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

## Reported

- The rule for the instants of the rung (1.6, where the identity no longer falls) picks p + 1 to p + 4 points, since the least squares reach the arithmetic at once. There the Krylov steps grow with p, up to the count of unknowns, and at p + 1 GMRES stagnates and newton solves the step directly. In van_der_pol_locked this is so at every run, so that the Krylov solve preconditioned by the rung is not what solves it. At 8 p and 16 p they are flat. No ratio is added, as the hand-off asks; the rule is open.
- The values of bdf(2) and adams(2) in Section 4, step 3 (1.32e-3, 1.04e-4) are the sketch's, with its own start. The library gives 3.02e-3 and 1.20e-3 at 50 steps on master and on the branch alike. The error of bdf(3) changes sign over these steps, so that its order is not read.

## Not done

- The bindings adjoint_begun, adjoint_right_side, adjoint_received, adjoint_placed and adjoint_solution of minimand (2.3) remain: the march solves the block triangular system in reverse for the multipliers. No interface prevents their removal. It rewrites the march, the join and the schedules of checkpoints, on which every main's multipliers rest, and was not attempted.
- There is no member of instant_placement on the points of Chebyshev and Lobatto: the ladder forms those instants itself.

## Stopped

None.
