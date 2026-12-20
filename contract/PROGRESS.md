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
17. Cost model, an iterative solve (2026-12-20): a vertex of the execution Lagrangian may iterate, its cost its iterations times one apply; least_solve weighs the elimination, the retained direct solve and GMRES by Gauss-Seidel(4), the iterations the points between the two farthest by the block's coupling. Taylor-Green chooses GMRES with no pick of its own: the errors 2.2239E-02, 2.9777E-03 and 7.7899E-02 as before; the march 2.2 s where it took 2.1 s, 12.0 s where 8.2 s in three dimensions, Newton one or two steps further to the library's tolerance. beam, beam_opt, beam_opt_bound, cantilever, airfoil and placement digit for digit; beam prints no tree. Commits 5d13a5c7, a1d6b9f5, 524c1c50.
18. Cost model, memory (2026-12-20): each vertex states the bytes of its value, and M_r + sum of m_i <= M is the constraint beside the count; M is an image's share of the least of MemTotal, the control groups' memory.max and the limits on address space and data (util_tally, memory_of_an_image). A solve that does not meet it is no candidate; where none does, the program stops before the allocation. dense_direct and the blocks of gauss_seidel check before they allocate, for a minimizer a program states. Measured: 31.2 GiB on this machine, 2.86 GiB under ulimit -v 3000000; the three-dimensional vortex forced to newton(dense_direct()) stops with "the solve takes 50.8 GiB, and an image may take 31.2 GiB" before any allocation. graph-execution: the iterated vertex and the memory law pass, its other failures master's. Commits fb0d1da8, 008bcdaf.
19. The start of a block as one object (2026-12-20): starting_guess with given_estimate, history_start(of_time=, of_space=) and predicted_start(P_h, solver=, restrictions=, prolongations=, from=); the extensions polynomial_extension, taylor_extension, taylor_top_extension and last_instant of operation_start in place of START_HISTORY, START_TAYLOR, START_TAYLOR_TOP and START_COPY. discrete_minimizer takes start= in place of continued, start, start_of_space, predictor, predictor_minimizer, restrictions and prolongations; the march asks the object for each block's start and does not read its kind. Every call site converted; rotorcraft_dynamics maps its setup words to the objects. march_estimates passes with every refusal as before (unoptimised).
20. The network kind (2026-12-20): network_extension (operation_network), a linear dense network of the library trained at each block by the one minimize on the march's last steps, the weights its design and the misfit an unknown with its law; it reads each stage's own past. test/graph-scheme/network_start: the oscillator of Van der Pol over 201 instants takes 458 to 461 Newton steps begun by the polynomial under dirk(2), dirk(3), dirk(4), 402 under bdf(2); begun by the network 207 and 210, one a block from the twelfth instant; two masses on a stiff spring 81 against 50 to 53; the solutions agree to 2.2e-10.
21. The activation of the neural closure as the stationarity of an unknown convex potential (2026-12-20): operation_potential, the slope of a potential the integral of P(q + b s)^2, its coefficients design; van_der_pol_neural unit=potential raises the degree of P from 0 until the misfit is the one the instants leave. Width 4: degree 1, J = 5.5903E-11 after 40 design iterations, 24.9 s at -O0. operation_basis integrates a polynomial integrand exactly at any degree, the cap of 8 differentiations removed.
22. Duplicates removed (2026-12-20, at Komahan's word): degree_in_unknowns, a copy of polynomial_degree, is one kernel with it in operation_expression (degree_of_leaves); the binomial of operation_discrete_minimand and of operation_potential are the one of operation_reference_element; the potential reads the Legendre polynomials' coefficients from polynomial_basis; network_extension is a type of operation_network, not a module of its own; network_start counts its steps by util_tally, not a solver of its own. Commits 930d6b80, 0b7e73ba.
23. Each solve states its own cost (2026-12-20): minimizer % cost(linear_system), bound by dense_direct, elimination, gauss_seidel (none where its sweeps do not relax the system) and gmres; execution_costs % least(within=) evaluates itself; minimizer % cheaper(other, system) returns the cheaper object, and the block's solve is newton(least) with least = eliminating % cheaper(eliminating % inner, system), then least % cheaper(krylov, system): no integer of a solve, no select case. The bytes and operations of a pivot and of a dense matrix are stated once, in util_factorisation. Unoptimised: Taylor-Green 2.2239E-02, three dimensions 7.7899E-02, by the iterated solve; the beam's nine errors as master with 520 sparse solves; graph-execution as before.
24. Every procedure written today spaced into paragraphs, a banner each, in the style of the repository's author.

## Decisions

- The name of what a minimization reached is outcome (solution % outcome % converged, stationarity, estimate), by the rule that check_naming.sh decides names. No commit passes the hook by.
- The start of a block. A setting nearer_start, which chose between the estimate and the history by their residuals, was added at step 3 and removed: no flags or defaults. Open: the chain, family_at and the placement's reach do not decide it, since none tells a constant estimate from a solution given as the estimate. The behaviour is the one of master, the estimate unless continued is stated, and a main that stated continued states it through the internal minimizer.
- discrete_minimizer holds checkpoint, snapshots and the start of a block (start=, a starting_guess object), for the mains of open item 2 alone; the front-end call reads none. Its design_* entries (design_convexity, design_trust, design_penalty, design_refusal, bfgs_start, design_elimination, design_splits) remain keywords: not done, by the answer on open item 2 they are to become objects as the start did.
- Open item 2 is settled by Komahan's answer (2026-12-20): the one minimize with the cost model choosing is the default, and a study may swap in its own minimizer as an object, through discrete_minimizer, not by keyword flags or a second path. L_h % minimize and M_h % minimize both reach data % minimized(..., by), so that the swapped object takes no path of its own. The Taylor-Green mains no longer pick (step 17).
- The memory of an image is MemTotal, not MemAvailable, so that a choice is the same on every run and every image. Not counted: the march's stored states and the factors of the block before. block_triangular and nested-dissection solves, whose storage only an upper bound gives before the factorisation, are not checked. With today's candidates the arithmetic and the memory order the direct solves alike, so the law mostly refuses before an allocation rather than redirects.
- The kinds of the start (D3, open at step 3) are now objects: given_estimate, history_start, predicted_start; their defaults, the polynomial for time and the last instant for space, are those measured fastest, stated where they are chosen (begun_from_history), not a flag. Which kind a main takes is its own statement. Not derived from the chain, family_at or the reach: left as stated by each main.
- The network kind is linear: a layer with a nonlinearity had nothing to add that the weights do not follow at a window of the last steps alone, and would make each training nonconvex. Its weight of |W|^2 is the rounding of the sums of products, the precision times the count of inputs: at the precision alone the training of the masses under dirk(3) stopped short of its tolerance at 12 of 41 blocks. Where the training does not converge, the start is the polynomial's.
- The network reads each stage's own past (reads_stages), the polynomial and Taylor the block's last instant as before, so that every main's numbers stay.
- The convex potential (step 21): the slope a = int_0^p P(q + b s)^2 ds is the activation, convex in p by construction, the square the curvature; the default unit of van_der_pol_neural stays squares. Width 1 ends at a local minimum J = 0.244 from the generic starts, the teacher found from a start near it; the warm start between degrees is kept, since J cannot rise there. unit=squares was polynomial all along (formal degree 61) and fell back to quadrature only by the cap of 8: it now integrates with 153 points in place of 18, 2.4 s against 0.67 s, its stationarity changing in the eighth digit. Question for Komahan: whether unit=potential should be the default. dense_network still defaults to tanh.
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

Settled (see Decisions): each pick below is an object swapped in through discrete_minimizer, which the answer of 2026-12-20 allows. "Elimination" is elimination(dense_direct()); "continued" is now start=history_start().

- triple_pendulum, triple_pendulum_sensitivity: elimination, 1e-13, chord, continued
- blade_on_hub: elimination, equilibrated for the beam, 1e-13, chord, continued
- whirl_tower (engineering): elimination, equilibrated, 1e-13, chord, continued
- rotor_wake_inflow: elimination, 1e-10
- rotorcraft_dynamics: from the setup file, its words continued, extrapolation and extrapolation_of_space mapped to a history_start of the extensions they name
- planet_gravity: elimination, 1e-12, continued
- satellite_dynamics: elimination, 1e-12, chord, the design stops, continued, a predicted_start whose solver is elimination at 1e-6; one site from the setup file
- flight_dynamics: elimination, 1e-10, chord, 50 design iterations at one site, continued at the other
- forced_oscillator: elimination, 1e-14
- mass_on_circle: elimination(gmres(1e-14)), 1e-13, the matrix-free form the program tests
- distribution_lagrangian: newton(dense_direct()), 100 design iterations
- pitching_plunging_airfoil: elimination, equilibrated, block triangular, chord, design iterations; dense_direct equilibrated, block triangular
- shed_wake, wake_share: elimination, 1e-12
- euler_bernoulli_beam, the hub: continued alone
- euler_bernoulli_beam_optimization: the default gmres, design iterations
- cantilever_topology, flower_stem: dense_direct equilibrated, block triangular, design iterations
- constraint_tiers: elimination, 1e-20, continued
- van_der_pol: tolerance and elimination by its arguments 6 and 8
- van_der_pol_studies: tolerance and design stops from the setup
- van_der_pol_stiff: tolerance by its argument 10, 1e-12
- van_der_pol_pendulum: continued alone
- van_der_pol_neural, test/graph-network: the design options of the training
- taylor_green_study, van_der_pol_study: checkpoint, snapshots
- bdf_blend: given_estimate(); march_estimates: monitors, history_start, one Newton step, predicted_start, a measure, gmres; network_start: a counted direct solve

## Reported

- The rule for the instants of the rung (1.6, where the identity no longer falls) picks p + 1 to p + 4 points, since the least squares reach the arithmetic at once. There the Krylov steps grow with p, up to the count of unknowns, and at p + 1 GMRES stagnates and newton solves the step directly. In van_der_pol_locked this is so at every run, so that the Krylov solve preconditioned by the rung is not what solves it. At 8 p and 16 p they are flat. No ratio is added, as the hand-off asks; the rule is open.
- The values of bdf(2) and adams(2) in Section 4, step 3 (1.32e-3, 1.04e-4) are the sketch's, with its own start. The library gives 3.02e-3 and 1.20e-3 at 50 steps on master and on the branch alike. The error of bdf(3) changes sign over these steps, so that its order is not read.

## Not done

- The bindings adjoint_begun, adjoint_right_side, adjoint_received, adjoint_placed and adjoint_solution of minimand (2.3) remain: the march solves the block triangular system in reverse for the multipliers. No interface prevents their removal. It rewrites the march, the join and the schedules of checkpoints, on which every main's multipliers rest, and was not attempted.
- There is no member of instant_placement on the points of Chebyshev and Lobatto: the ladder forms those instants itself.
- The tying-free blocks and the blocks without space are not weighed by the cost model: their defaults stand (direct, or GMRES with space).
- The network kind trains on one unknown's own chain: coupled unknowns (the masses) read each other through it only. A network of every unknown of time alone at once is not stated.
- The memory of the march's stored states (checkpoint, snapshots) is not in the law.

## Stopped

None.
