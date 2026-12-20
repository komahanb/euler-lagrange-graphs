# Call sites in the front ends that change

Two calls change: minimize (Part 1) and discretize on a Lagrangian, a residual or a field, which becomes restriction (Part 2). discretize on a manifold stays.

# Part 1. Minimize

Every call of minimize, minimize_on_points, minimize_on_parts and minimize_together under physics/, test/ and application/ on master 44937037: 170 sites in 53 files. Each is rewritten to the one call of HANDOFF.md Section 1.7. The 'after' column is generated mechanically and is checked by hand at each site; a site whose dropped argument carries a fact (a predictor, monitors, units) moves that fact onto the Lagrangian as Section 1.7 says. The sites in physics/image_ranks minimize a partition Lagrangian against target loads: the targets are data of that problem and are stated on it.

## physics/airfoil/pitching_plunging_airfoil.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 1165 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |
| 1519 | `call R_sh % minimize(estimate_s, solution_s, by=M_sh)` | `call R_sh % minimize(solution_s, from=estimate_s)` | by |

## physics/airfoil/shed_wake.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 191 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |

## physics/airfoil/wake_share.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 184 | `call L_h % minimize(estimates, solutions, by=M_h)` | `call L_h % minimize(solutions, from=estimates)` | by |

## physics/beam/euler_bernoulli_beam.f90 (3)

| Line | Before | After | Dropped |
|---|---|---|---|
| 307 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |
| 429 | `call R_h % minimize(estimate, solution, by=M_h)` | `call R_h % minimize(solution, from=estimate)` | by |
| 516 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h)` | `call R_h % minimize(solution, from=estimate)` | continued, by |

## physics/beam/euler_bernoulli_beam_optimization.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 225 | `call minimize_together(L_hs, estimates, solutions, by=M_h, converged=converged)` | `A = assembly(L_hs); call A % minimize(solutions, from=estimates)` | by, converged |
| 247 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |

## physics/cantilever/cantilever_topology.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 518 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |

## physics/constraint_tiers/constraint_tiers.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 212 | `call L_bar % minimize(estimate, solution, continued=.true., by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | continued, by |

## physics/flight-dynamics/flight_dynamics.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 407 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |
| 516 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h)` | `call R_h % minimize(solution, from=estimate)` | continued, by |

## physics/forced_oscillator/forced_oscillator.f90 (4)

| Line | Before | After | Dropped |
|---|---|---|---|
| 232 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 322 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 419 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 523 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |

## physics/image_ranks/distribution_lagrangian.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 219 | `call minimize_together(L_h, estimates, solutions, by=M_h, converged=met)` | `A = assembly(L_h); call A % minimize(solutions, from=estimates)` | by, converged |

## physics/image_ranks/dynamic_balance.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 149 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |

## physics/image_ranks/partition_incidence.f90 (17)

| Line | Before | After | Dropped |
|---|---|---|---|
| 153 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[(real(k, dp) * N / real(P, dp), k = 1, P - 1)])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 160 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 168 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[240.0_dp, 240.0_dp, 480.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 174 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 183 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 189 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[150.0_dp, 320.0_dp, 510.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 197 | `if (chosen(L_rho % name)) call L_rho % minimize(against=L_rho % cuts_after_migration([100.0_dp, 300.0_dp, 500.0_dp]))` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 204 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 209 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 215 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 221 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[240.0_dp, 400.0_dp, 560.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 229 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[225.0_dp, 395.0_dp, 557.5_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 234 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[135.0_dp, 330.0_dp, 525.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 240 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[60.0_dp, 280.0_dp, 500.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 248 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 255 | `if (chosen(L_rho % name)) call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 276 | `call L_rho % minimize(cuts=cuts, shares=plan, quiet=.true.)` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | cuts, shares, quiet |

## physics/image_ranks/partition_physics.f90 (3)

| Line | Before | After | Dropped |
|---|---|---|---|
| 81 | `call L_rho % minimize(against=[(real(k, dp) * N / 4.0_dp, k = 1, 3)])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 86 | `call L_rho % minimize(against=[(real(k, dp) * N / 4.0_dp, k = 1, 3)])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 92 | `call L_rho % minimize(against=N * [1.0_dp, 3.0_dp, 4.0_dp] / 5.0_dp)` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |

## physics/image_ranks/rank_distribution.f90 (16)

| Line | Before | After | Dropped |
|---|---|---|---|
| 105 | `call L_rho % minimize(against=[(real(k, dp) * N / real(P, dp), k = 1, P - 1)])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 114 | `call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 120 | `call L_rho % minimize(against=[240.0_dp, 400.0_dp, 560.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 126 | `call L_rho % minimize(against=[225.0_dp, 395.0_dp, 557.5_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 132 | `call L_rho % minimize(against=[60.0_dp, 280.0_dp, 500.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 138 | `call L_rho % minimize(against=[150.0_dp, 320.0_dp, 510.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 144 | `call L_rho % minimize(against=[135.0_dp, 330.0_dp, 525.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 151 | `call L_rho % minimize(against=L_rho % cuts_after_migration(before))` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 158 | `call L_rho % minimize(against=[240.0_dp, 240.0_dp, 480.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 167 | `call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 176 | `call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 197 | `call L_rho % minimize(against=chosen)` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 207 | `call L_rho % minimize(against=chosen)` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 231 | `call L_rho % minimize(against=chosen)` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 250 | `call L_rho % minimize(against=given)` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |
| 273 | `call L_rho % minimize(against=L_rho % cuts_by_capacity_share())` | `state the targets (against=, cuts=, shares=, quiet=) on the partition Lagrangian; call L_rho % minimize(partition)` | against |

## physics/mass_on_circle/mass_on_circle.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 275 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |

## physics/pais_uhlenbeck/pais_uhlenbeck.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 127 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 182 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |

## physics/rotorcraft-dynamics/blade_on_hub.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 176 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h)` | `call R_h % minimize(solution, from=estimate)` | continued, by |

## physics/rotorcraft-dynamics/rotor_wake_inflow.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 197 | `call L_joined % minimize(estimates, solutions, by=M_h)` | `call L_joined % minimize(solutions, from=estimates)` | by |

## physics/rotorcraft-dynamics/rotorcraft_dynamics.f90 (4)

| Line | Before | After | Dropped |
|---|---|---|---|
| 1772 | `call R_h(j) % minimize(estimates(:, j), solutions(:, j), continued=continued, start=extrapolation, start_of_space=extrapolation_of_space, by=M_h)` | `call R_h(j) % minimize(solutions(:, j), from=estimates(:, j))` | continued, start, start_of_space, by |
| 1806 | `call minimize_together(L_h(1:ns), scenario_estimates, scenario_solutions, continued=continued, start=extrapolation, start_of_space=extrapolation_of_space, by=M_h, converged=design_converged)` | `A = assembly(L_h(1:ns)); call A % minimize(scenario_solutions, from=scenario_estimates)` | continued, start, start_of_space, by, converged |
| 1822 | `call L_h(j) % minimize(estimates(:, j), solutions(:, j), continued=continued, start=extrapolation, start_of_space=extrapolation_of_space, by=M_h)` | `call L_h(j) % minimize(solutions(:, j), from=estimates(:, j))` | continued, start, start_of_space, by |
| 1825 | `call R_h(j) % minimize(estimates(:, j), solutions(:, j), continued=continued, start=extrapolation, start_of_space=extrapolation_of_space, by=M_h)` | `call R_h(j) % minimize(solutions(:, j), from=estimates(:, j))` | continued, start, start_of_space, by |

## physics/rotorcraft-dynamics/triple_pendulum.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 112 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h)` | `call R_h % minimize(solution, from=estimate)` | continued, by |

## physics/rotorcraft-dynamics/triple_pendulum_sensitivity.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 130 | `call L_h % minimize(estimate, solution, continued=.true., by=M_h)` | `call L_h % minimize(solution, from=estimate)` | continued, by |

## physics/satellite-dynamics/planet_gravity.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 202 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h)` | `call R_h % minimize(solution, from=estimate)` | continued, by |

## physics/satellite-dynamics/satellite_dynamics.f90 (3)

| Line | Before | After | Dropped |
|---|---|---|---|
| 676 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |
| 797 | `call L_h % minimize(estimate, solution, continued=.true., by=M_h, converged=design_converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |
| 964 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)` | `call R_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |

## physics/stem/flower_stem.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 429 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |
| 484 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |

## physics/taylor_green/taylor_green_vortex.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 205 | `call R_h % minimize(estimate, solution, by=M_h)` | `call R_h % minimize(solution, from=estimate)` | by |

## physics/taylor_green/taylor_green_vortex_3d.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 138 | `call R_h % minimize(estimate, solution, by=M_h)` | `call R_h % minimize(solution, from=estimate)` | by |

## physics/van_der_pol/coupled_van_der_pol.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 312 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |

## physics/van_der_pol/stochastic_van_der_pol.f90 (5)

| Line | Before | After | Dropped |
|---|---|---|---|
| 343 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |
| 390 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |
| 417 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |
| 437 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |
| 465 | `call L_h % minimize(estimate_y, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate_y)` | by |

## physics/van_der_pol/van_der_pol.f90 (11)

| Line | Before | After | Dropped |
|---|---|---|---|
| 533 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 564 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 614 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 632 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 656 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 674 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 696 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 713 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 747 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 797 | `call L_join % minimize(estimates, solutions, by=M_join)` | `call L_join % minimize(solutions, from=estimates)` | by |
| 888 | `call L_m_bar % minimize(guess, found, by=M_bar)` | `call L_m_bar % minimize(found, from=guess)` | by |

## physics/van_der_pol/van_der_pol_cost.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 122 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |

## physics/van_der_pol/van_der_pol_pendulum.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 158 | `call L_bar % minimize(estimate, solution, continued=.true., by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | continued, by |

## physics/van_der_pol/van_der_pol_placement.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 166 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 221 | `call L_fine % minimize(start, fine_solution, by=M_fine)` | `call L_fine % minimize(fine_solution, from=start)` | by |

## physics/van_der_pol/van_der_pol_schemes.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 254 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |

## physics/van_der_pol/van_der_pol_stiff.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 106 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |

## physics/van_der_pol/van_der_pol_studies.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 524 | `call L_bar % minimize(estimate, solution, by=M_bar)` | `call L_bar % minimize(solution, from=estimate)` | by |
| 677 | `call L_bar % minimize(estimate, solution, by=M_bar, converged=converged)` | `call L_bar % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |

## physics/van_der_pol_neural/learner_continuous_adjoint.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 258 | `call two_point_h % minimize(estimate, solution)` | `call two_point_h % minimize(solution, from=estimate)` | – |
| 328 | `call L_h % minimize(estimate, solution, by=M_h)` | `call L_h % minimize(solution, from=estimate)` | by |

## physics/van_der_pol_neural/van_der_pol_neural.f90 (11)

| Line | Before | After | Dropped |
|---|---|---|---|
| 363 | `call st % L_h % minimize(st % estimate, solution, by=M_h)` | `call st % L_h % minimize(solution, from=st % estimate)` | by |
| 419 | `call st_d % L_h % minimize(st_d % estimate, solution, by=M_h)` | `call st_d % L_h % minimize(solution, from=st_d % estimate)` | by |
| 447 | `call st % L_h % minimize(st % estimate, solution, by=M_h, converged=converged)` | `call st % L_h % minimize(solution, from=st % estimate)   ! converged -> solution % verdict % converged` | by, converged |
| 592 | `call st % L_h % minimize(st % estimate, solution, by=M_h, converged=converged)` | `call st % L_h % minimize(solution, from=st % estimate)   ! converged -> solution % verdict % converged` | by, converged |
| 819 | `call sts(i) % L_h % minimize(sts(i) % estimate, solutions(i), by=minimizer)` | `call sts(i) % L_h % minimize(solutions(i), from=sts(i) % estimate)` | by |
| 1157 | `call L_hs(1) % minimize(estimates(1), solutions(1), by=minimizer, converged=converged)` | `call L_hs(1) % minimize(solutions(1), from=estimates(1))   ! converged -> solutions(1) % verdict % converged` | by, converged |
| 1159 | `call minimize_together(L_hs(1:scenarios), estimates(1:scenarios), solutions(1:scenarios), by=minimizer, converged=converged)` | `A = assembly(L_hs(1:scenarios)); call A % minimize(solutions(1:scenarios), from=estimates(1:scenarios))` | by, converged |
| 1252 | `call st_p % L_h % minimize(st_p % estimate, point_found, by=M_p, converged=found)` | `call st_p % L_h % minimize(point_found, from=st_p % estimate)   ! converged -> point_found % verdict % converged` | by, converged |
| 1512 | `call st_s % L_h % minimize(st_s % estimate, found, by=M_s_h, converged=solved)` | `call st_s % L_h % minimize(found, from=st_s % estimate)   ! converged -> found % verdict % converged` | by, converged |
| 1520 | `call st_s % L_h % minimize(st_s % estimate, found, by=M_s_h)` | `call st_s % L_h % minimize(found, from=st_s % estimate)` | by |
| 1606 | `call st_b % L_h % minimize(st_b % estimate, found, by=M_b)` | `call st_b % L_h % minimize(found, from=st_b % estimate)` | by |

## test/finite-element/flow_elements.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 161 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |
| 235 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |

## test/finite-element/fourth_order.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 460 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |
| 578 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |

## test/finite-element/second_order.f90 (8)

| Line | Before | After | Dropped |
|---|---|---|---|
| 372 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |
| 511 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |
| 678 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |
| 743 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |
| 790 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |
| 857 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |
| 906 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |
| 989 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |

## test/finite-element/sixth_order.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 198 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |

## test/graph-execution/execution_integration_propositions.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 39 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |

## test/graph-network/test.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 393 | `call L_h % minimize(estimate, solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | by, converged |
| 536 | `call L_h % minimize(rest % discretize(omega_h), solution, by=M_h, converged=converged)` | `call L_h % minimize(solution, from=rest % discretize(omega_h))   ! converged -> solution % verdict % converged` | by, converged |

## test/graph-scheme/bdf_blend.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 158 | `call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)` | `call R_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |

## test/graph-scheme/dirk_coefficients.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 86 | `call r_h % minimize(estimate, solution)` | `call r_h % minimize(solution, from=estimate)` | – |

## test/graph-scheme/euler_bernoulli_beam_grid.f90 (1)

| Line | Before | After | Dropped |
|---|---|---|---|
| 163 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |

## test/graph-scheme/heat_conduction_study.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 181 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |
| 184 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |

## test/graph-scheme/march_estimates.f90 (21)

| Line | Before | After | Dropped |
|---|---|---|---|
| 203 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)` | `call R_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |
| 219 | `call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)` | `call R_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |
| 222 | `call R_h % minimize(estimate, again, continued=.true., by=M_h, converged=converged)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 232 | `call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)` | `call R_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |
| 235 | `call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=from_rest)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 237 | `call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=without)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 239 | `call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=with_nodes)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 260 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)` | `call R_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |
| 262 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=extrapolated)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 265 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 328 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 343 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 357 | `call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)` | `call R_h % minimize(solution, from=estimate)   ! converged -> solution % verdict % converged` | continued, by, converged |
| 365 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=measured)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 370 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=extrapolated)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 374 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 382 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=prolonged)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 390 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=relatively)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 401 | `call R_h % minimize(estimate, centred, continued=.true., by=M_one, converged=begun_alike)` | `call R_h % minimize(centred, from=estimate)   ! converged -> centred % verdict % converged` | continued, by, converged |
| 407 | `call tiered_h % minimize(estimate, again, continued=.true., by=M_one, converged=chained)` | `call tiered_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |
| 426 | `call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=corrected)` | `call R_h % minimize(again, from=estimate)   ! converged -> again % verdict % converged` | continued, by, converged |

## test/graph-scheme/pairing_and_stationarity.f90 (3)

| Line | Before | After | Dropped |
|---|---|---|---|
| 277 | `call two_point_h % minimize(estimate, solution)` | `call two_point_h % minimize(solution, from=estimate)` | – |
| 290 | `call forward_h % minimize(estimate_u, solution_u)` | `call forward_h % minimize(solution_u, from=estimate_u)` | – |
| 377 | `call L_dh % minimize(estimate_d, solution_d)` | `call L_dh % minimize(solution_d, from=estimate_d)` | – |

## test/graph-scheme/taylor_green_study.f90 (6)

| Line | Before | After | Dropped |
|---|---|---|---|
| 162 | `call L_h % minimize(estimate, solution, checkpoint=checkpoint)` | `call L_h % minimize(solution, from=estimate)` | checkpoint |
| 164 | `call L_h % minimize(estimate, solution, snapshots=snapshots)` | `call L_h % minimize(solution, from=estimate)` | snapshots |
| 166 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |
| 170 | `call R_h % minimize(estimate, solution, checkpoint=checkpoint)` | `call R_h % minimize(solution, from=estimate)` | checkpoint |
| 172 | `call R_h % minimize(estimate, solution, snapshots=snapshots)` | `call R_h % minimize(solution, from=estimate)` | snapshots |
| 174 | `call R_h % minimize(estimate, solution)` | `call R_h % minimize(solution, from=estimate)` | – |

## test/graph-scheme/van_der_pol_continuous_adjoint.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 142 | `call two_point_h % minimize(estimate, solution)` | `call two_point_h % minimize(solution, from=estimate)` | – |
| 176 | `call L_dh % minimize(estimate_d, solution_d)` | `call L_dh % minimize(solution_d, from=estimate_d)` | – |

## test/graph-scheme/van_der_pol_design_audit.f90 (2)

| Line | Before | After | Dropped |
|---|---|---|---|
| 105 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |
| 158 | `call R_h % minimize(estimate, zero)` | `call R_h % minimize(zero, from=estimate)` | – |

## test/graph-scheme/van_der_pol_study.f90 (3)

| Line | Before | After | Dropped |
|---|---|---|---|
| 167 | `call L_h % minimize(estimate, solution, checkpoint=checkpoint)` | `call L_h % minimize(solution, from=estimate)` | checkpoint |
| 169 | `call L_h % minimize(estimate, solution, snapshots=snapshots)` | `call L_h % minimize(solution, from=estimate)` | snapshots |
| 171 | `call L_h % minimize(estimate, solution)` | `call L_h % minimize(solution, from=estimate)` | – |


# Part 2. Discretize on a Lagrangian, a residual or a field becomes restriction

191 sites in 51 files. A Lagrangian or residual restricted with time=, space= or placement= gives those arguments to the discrete manifold it is restricted onto: `scheme=` (the chain), `method=` (the space approximation) and `placement=` on `omega % discretize(...)`. Where one front end restricts onto the same discrete manifold with different chains or methods, it states one discrete manifold per chain or method. The two sites marked '?' are restrictions of objects whose type the script could not read; they are checked by hand.

## physics/airfoil/pitching_plunging_airfoil.f90 (5)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 1147 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(3), k = 1, num_instants)], from=[(k, k = 1, num_instants)]), space=isogeometric([patch], point_rate=rate))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([(dirk(3), k = 1, num_instants)], from=[(k, k = 1, num_instants)]), method=isogeometric([patch], point_rate=rate)` |
| 1150 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(3), k = 1, num_instants)], from=[(k, k = 1, num_instants)]), space=isogeometric(patch))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([(dirk(3), k = 1, num_instants)], from=[(k, k = 1, num_instants)]), method=isogeometric(patch)` |
| 1163 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 1513 | field | `estimate_s = rest_s % discretize(omega_sh)` | `estimate_s = restriction(rest_s, onto=omega_sh)` | – |
| 1517 | residual | `R_sh = r_s % discretize(omega_sh, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(solid))` | `R_sh = restriction(r_s, onto=omega_sh)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=isogeometric(solid)` |

## physics/airfoil/shed_wake.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 181 | lagrangian | `L_h = L % discretize(omega_h, time=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], from=[(j, j = 1, num_instants)]), space=finite_element(degree=1))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], from=[(j, j = 1, num_instants)]), method=finite_element(degree=1)` |
| 190 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |

## physics/airfoil/wake_share.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 171 | lagrangian | `L_bh = L_b % discretize(span_h, time=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], from=[(j, j = 1, num_instants)]), space=finite_element(degree=1))` | `L_bh = restriction(L_b, onto=span_h)` | `scheme=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], from=[(j, j = 1, num_instants)]), method=finite_element(degree=1)` |
| 173 | lagrangian | `L_wh = L_w % discretize(wake_h, time=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], from=[(j, j = 1, num_instants)]), space=finite_element(degree=1))` | `L_wh = restriction(L_w, onto=wake_h)` | `scheme=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], from=[(j, j = 1, num_instants)]), method=finite_element(degree=1)` |
| 179 | field | `estimates(1) = rest % discretize(span_h)` | `estimates(1) = restriction(rest, onto=span_h)` | – |
| 181 | field | `estimates(2) = rest % discretize(wake_h)` | `estimates(2) = restriction(rest, onto=wake_h)` | – |

## physics/beam/euler_bernoulli_beam.f90 (9)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 290 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=segment_trapezoid())` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=segment_trapezoid()` |
| 294 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=finite_difference(order=6))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=finite_difference(order=6)` |
| 304 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 401 | residual | `R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=segment_trapezoid())` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=segment_trapezoid()` |
| 405 | residual | `R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=finite_element(degree=3))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=finite_element(degree=3)` |
| 409 | residual | `R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=finite_difference(order=6))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=finite_difference(order=6)` |
| 426 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 508 | residual | `R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=finite_element(degree=3))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=finite_element(degree=3)` |
| 513 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |

## physics/beam/euler_bernoulli_beam_optimization.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 376 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=finite_element(degree=3))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=finite_element(degree=3)` |
| 379 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |

## physics/cantilever/cantilever_topology.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 505 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(body))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=isogeometric(body)` |
| 507 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |

## physics/constraint_tiers/constraint_tiers.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 203 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, count)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, count)])` |
| 210 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/flight-dynamics/flight_dynamics.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 402 | field | `estimate = speed % discretize(omega_h)` | `estimate = restriction(speed, onto=omega_h)` | – |
| 514 | field | `estimate = speed % discretize(omega_h)` | `estimate = restriction(speed, onto=omega_h)` | – |

## physics/forced_oscillator/forced_oscillator.f90 (8)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 227 | lagrangian | `L_bar = L % discretize(manifold_bar, time=families_of(kind, size(t)))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=families_of(kind, size(t))` |
| 230 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |
| 316 | lagrangian | `L_bar = L % discretize(manifold_bar, time=families_of('dirk', 11), placement=equidistribution(tolerance=1.0e-8_dp, pool=[dirk(4)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=families_of('dirk', 11), placement=equidistribution(tolerance=1.0e-8_dp, pool=[dirk(4)])` |
| 319 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |
| 415 | lagrangian | `L_bar = L % discretize(manifold_bar, time=families_of('dirk', size(times)))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=families_of('dirk', size(times))` |
| 417 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |
| 513 | lagrangian | `L_bar = L % discretize(manifold_bar, time=families_of('dirk', size(times)))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=families_of('dirk', size(times))` |
| 521 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/image_ranks/distribution_lagrangian.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 207 | lagrangian | `L_h(r) = L(r) % discretize(omega_h(r), time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))` | `L_h(r) = restriction(L(r), onto=omega_h(r))` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=finite_element(degree=1)` |
| 213 | field | `estimates(r) = rest % discretize(omega_h(r))` | `estimates(r) = restriction(rest, onto=omega_h(r))` | – |

## physics/image_ranks/dynamic_balance.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 146 | lagrangian | `L_h = L % discretize(omega_h, time=chain([(bdf(1), k = 1, last_instant)], from=[(k, k = 1, last_instant)]))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([(bdf(1), k = 1, last_instant)], from=[(k, k = 1, last_instant)])` |
| 148 | field | `estimate = start % discretize(omega_h)` | `estimate = restriction(start, onto=omega_h)` | – |
| 157 | field | `capacity_h = capacity_fields % discretize(omega_h)` | `capacity_h = restriction(capacity_fields, onto=omega_h)` | – |

## physics/image_ranks/partition_physics.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 146 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(2), k = 1, num_instants - 1)], from=[(k, k = 1, num_instants - 1)]), space=segment_trapezoid())` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, num_instants - 1)], from=[(k, k = 1, num_instants - 1)]), method=segment_trapezoid()` |
| 148 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |

## physics/mass_on_circle/mass_on_circle.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 264 | lagrangian | `L_h = L % discretize(omega_h, time=chain([(dirk(4), k = 1, instants)], from=[(k, k = 1, instants)]))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([(dirk(4), k = 1, instants)], from=[(k, k = 1, instants)])` |
| 268 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |

## physics/pais_uhlenbeck/pais_uhlenbeck.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 123 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, n)])` |
| 125 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |
| 178 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, n)])` |
| 180 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/rotorcraft-dynamics/blade_on_hub.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 160 | residual | `R_h = residual % discretize(omega_h, time=chain([dirk(2), (bdf(1), k = 2, num_instants)], from=[(k, k = 1, num_instants)]), space=finite_element(degree=3))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([dirk(2), (bdf(1), k = 2, num_instants)], from=[(k, k = 1, num_instants)]), method=finite_element(degree=3)` |
| 164 | residual | `R_h = residual % discretize(omega_h, time=chain([dirk(2), (bdf(1), k = 2, num_instants)], from=[(k, k = 1, num_instants)]))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([dirk(2), (bdf(1), k = 2, num_instants)], from=[(k, k = 1, num_instants)])` |
| 171 | field | `estimate = motion % discretize(omega_h)` | `estimate = restriction(motion, onto=omega_h)` | – |

## physics/rotorcraft-dynamics/rotor_wake_inflow.f90 (5)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 164 | lagrangian | `L_h(k) = L_blade(k) % discretize(omegas_h(k), time=march, space=finite_element(degree=1))` | `L_h(k) = restriction(L_blade(k), onto=omegas_h(k))` | `scheme=march, method=finite_element(degree=1)` |
| 166 | lagrangian | `L_h(5) = L_sheet % discretize(sheet_h, time=march, space=finite_element(degree=1))` | `L_h(5) = restriction(L_sheet, onto=sheet_h)` | `scheme=march, method=finite_element(degree=1)` |
| 173 | field | `kernel_h = kernel % discretize(sheet_h)` | `kernel_h = restriction(kernel, onto=sheet_h)` | – |
| 189 | field | `estimates(k) = rest % discretize(omegas_h(k))` | `estimates(k) = restriction(rest, onto=omegas_h(k))` | – |
| 194 | field | `estimates(5) = rest % discretize(sheet_h)` | `estimates(5) = restriction(rest, onto=sheet_h)` | – |

## physics/rotorcraft-dynamics/rotorcraft_dynamics.f90 (7)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 2926 | lagrangian | `lagrangian_parts(j) = statements(j) % discretize(omegas_h(j), time=march)` | `lagrangian_parts(j) = restriction(statements(j), onto=omegas_h(j))` | `scheme=march` |
| 2928 | residual | `residual_parts(j) = residuals(j) % discretize(omegas_h(j), time=march)` | `residual_parts(j) = restriction(residuals(j), onto=omegas_h(j))` | `scheme=march` |
| 2932 | lagrangian | `lagrangian_parts(j) = statements(j) % discretize(omegas_h(j), time=march, space=blade_mesh(j) % shape_functions)` | `lagrangian_parts(j) = restriction(statements(j), onto=omegas_h(j))` | `scheme=march, method=blade_mesh(j) % shape_functions` |
| 2950 | lagrangian | `lagrangian_parts(parts) = statements(parts) % discretize(sheet_h, time=march, space=finite_element(degree=1))` | `lagrangian_parts(parts) = restriction(statements(parts), onto=sheet_h)` | `scheme=march, method=finite_element(degree=1)` |
| 2954 | residual | `residual_parts(parts) = residuals(parts) % discretize(sheet_h, time=march, space=finite_element(degree=1))` | `residual_parts(parts) = restriction(residuals(parts), onto=sheet_h)` | `scheme=march, method=finite_element(degree=1)` |
| 2987 | field | `estimates(1 + j) = motion % discretize(omegas_h(j))` | `estimates(1 + j) = restriction(motion, onto=omegas_h(j))` | – |
| 2991 | field | `estimates(1 + parts) = motion % discretize(sheet_h)` | `estimates(1 + parts) = restriction(motion, onto=sheet_h)` | – |

## physics/rotorcraft-dynamics/triple_pendulum.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 102 | residual | `R_h = residual % discretize(omega_h, time=chain([dirk(2), bdf(1), (bdf(2), k = 3, num_instants)], from=[(k, k = 1, num_instants)]))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([dirk(2), bdf(1), (bdf(2), k = 3, num_instants)], from=[(k, k = 1, num_instants)])` |
| 108 | field | `estimate = motion % discretize(omega_h)` | `estimate = restriction(motion, onto=omega_h)` | – |

## physics/rotorcraft-dynamics/triple_pendulum_sensitivity.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 120 | lagrangian | `L_h = L % discretize(omega_h, time=chain([dirk(2), bdf(1), (bdf(2), k = 3, num_instants)], from=[(k, k = 1, num_instants)]))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([dirk(2), bdf(1), (bdf(2), k = 3, num_instants)], from=[(k, k = 1, num_instants)])` |
| 126 | field | `estimate = motion % discretize(omega_h)` | `estimate = restriction(motion, onto=omega_h)` | – |

## physics/satellite-dynamics/planet_gravity.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 198 | residual | `R_h = residual % discretize(omega_h, time=families % extension(n))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=families % extension(n)` |
| 200 | field | `estimate = motion % discretize(omega_h)` | `estimate = restriction(motion, onto=omega_h)` | – |

## physics/satellite-dynamics/satellite_dynamics.f90 (1)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 2278 | field | `guess = motion % discretize(omega_h)` | `guess = restriction(motion, onto=omega_h)` | – |

## physics/stem/flower_stem.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 377 | field | `estimate = start_field % discretize(omega_h)` | `estimate = restriction(start_field, onto=omega_h)` | – |
| 425 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=finite_element(degree=1)` |
| 481 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=finite_element(degree=1)` |

## physics/taylor_green/taylor_green_vortex.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 141 | residual | `R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, 10)], from=[(k, k = 1, 10)]), space=finite_volume(order=2))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, 10)], from=[(k, k = 1, 10)]), method=finite_volume(order=2)` |
| 195 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |

## physics/taylor_green/taylor_green_vortex_3d.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 126 | residual | `R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, num_instants)], from=[(k, k = 1, num_instants)]), space=finite_volume(order=2))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, num_instants)], from=[(k, k = 1, num_instants)]), method=finite_volume(order=2)` |
| 133 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |

## physics/van_der_pol/coupled_van_der_pol.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 152 | field | `estimate = rest % discretize(free_bar)` | `estimate = restriction(rest, onto=free_bar)` | – |
| 161 | field | `estimate = rest % discretize(alone_bar)` | `estimate = restriction(rest, onto=alone_bar)` | – |
| 188 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/van_der_pol/stochastic_van_der_pol.f90 (7)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 327 | ?? | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 338 | lagrangian | `L_h = L % discretize(omega_h, march)` | `L_h = restriction(L, onto=omega_h)` | – |
| 380 | lagrangian | `L_h = L % discretize(omega_h, march)` | `L_h = restriction(L, onto=omega_h)` | – |
| 416 | lagrangian | `L_h = L % discretize(omega_h, march)` | `L_h = restriction(L, onto=omega_h)` | – |
| 436 | lagrangian | `L_h = L % discretize(omega_h, march)` | `L_h = restriction(L, onto=omega_h)` | – |
| 463 | ?? | `estimate_y = rest % discretize(omega_y)` | `estimate_y = restriction(rest, onto=omega_y)` | – |
| 464 | lagrangian | `L_h = L % discretize(omega_y, march)` | `L_h = restriction(L, onto=omega_y)` | – |

## physics/van_der_pol/van_der_pol.f90 (5)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 505 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |
| 854 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain([(dirk(2), k = 1, 3), (blended, k = 4, num_instants)], from=[(k, k = 1, num_instants)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain([(dirk(2), k = 1, 3), (blended, k = 4, num_instants)], from=[(k, k = 1, num_instants)])` |
| 884 | field | `guess = rest_m % discretize(moved_bar)` | `guess = restriction(rest_m, onto=moved_bar)` | – |
| 886 | lagrangian | `L_m_bar = L_m % discretize(moved_bar, time=chain([(dirk(2), k = 1, 3), (blended, k = 4, num_instants)], from=[(k, k = 1, num_instants)]))` | `L_m_bar = restriction(L_m, onto=moved_bar)` | `scheme=chain([(dirk(2), k = 1, 3), (blended, k = 4, num_instants)], from=[(k, k = 1, num_instants)])` |
| 907 | lagrangian | `L_bar = L % discretize(image, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), placement=placement)` | `L_bar = restriction(L, onto=image)` | `scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), placement=placement` |

## physics/van_der_pol/van_der_pol_cost.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 116 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, n)])` |
| 118 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/van_der_pol/van_der_pol_pendulum.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 151 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, n)])` |
| 156 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/van_der_pol/van_der_pol_placement.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 137 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |
| 202 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)])` |
| 217 | field | `start = rest % discretize(fine)` | `start = restriction(rest, onto=fine)` | – |
| 218 | lagrangian | `L_fine = L % discretize(fine, time=chain([(dirk(3), k = 1, 3), (bdf(3), k = 4, 7), (adams(3), k = 8, n)], from=[(k, k = 1, n)]))` | `L_fine = restriction(L, onto=fine)` | `scheme=chain([(dirk(3), k = 1, 3), (bdf(3), k = 4, 7), (adams(3), k = 8, n)], from=[(k, k = 1, n)])` |

## physics/van_der_pol/van_der_pol_schemes.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 241 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, m)]), placement=equidistribution(tolerance=1.0e-6_dp, pool=pool))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, m)]), placement=equidistribution(tolerance=1.0e-6_dp, pool=pool)` |
| 244 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=firsts))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=firsts)` |
| 246 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, m)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, m)])` |
| 250 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/van_der_pol/van_der_pol_stiff.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 99 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]), placement=placed)` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, n)]), placement=placed` |
| 101 | lagrangian | `L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=chain(families, from=[(k, k = 1, n)])` |
| 104 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/van_der_pol/van_der_pol_studies.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 518 | lagrangian | `L_bar = L % discretize(manifold_bar, time=marched_chain())` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=marched_chain()` |
| 520 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |
| 668 | lagrangian | `L_bar = L % discretize(manifold_bar, time=marched_chain())` | `L_bar = restriction(L, onto=manifold_bar)` | `scheme=marched_chain()` |
| 670 | field | `estimate = rest % discretize(manifold_bar)` | `estimate = restriction(rest, onto=manifold_bar)` | – |

## physics/van_der_pol_neural/learner_continuous_adjoint.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 255 | residual | `two_point_h = two_point % discretize(omega_h, time=chain([dirk(2)], from=[1]))` | `two_point_h = restriction(two_point, onto=omega_h)` | `scheme=chain([dirk(2)], from=[1])` |
| 257 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 323 | lagrangian | `L_h = L % discretize(omega_h, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, n)], from=[(k, k = 1, n)]))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, n)], from=[(k, k = 1, n)])` |
| 326 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |

## physics/van_der_pol_neural/van_der_pol_neural.f90 (1)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 721 | field | `st % estimate = rest % discretize(omega_h)` | `st % estimate = restriction(rest, onto=omega_h)` | – |

## test/finite-element/flow_elements.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 159 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 160 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |
| 233 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 234 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |

## test/finite-element/fourth_order.f90 (7)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 452 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 454 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |
| 456 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patches, 1))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=isogeometric(patches, 1)` |
| 458 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patch))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=isogeometric(patch)` |
| 572 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 574 | residual | `R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=3))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=finite_element(degree=3)` |
| 576 | residual | `R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(patch))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=isogeometric(patch)` |

## test/finite-element/second_order.f90 (19)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 363 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 365 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |
| 509 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 510 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=schemes, space=finite_element(degree=2))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=2)` |
| 670 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 672 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patch))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=isogeometric(patch)` |
| 674 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patches))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=isogeometric(patches)` |
| 676 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |
| 741 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 742 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |
| 788 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 789 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_difference(order=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_difference(order=p)` |
| 855 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 856 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_difference(order=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_difference(order=p)` |
| 904 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 905 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |
| 983 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 985 | residual | `R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=finite_element(degree=p)` |
| 987 | residual | `R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(patch))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2)], from=[1, 2]), method=isogeometric(patch)` |

## test/finite-element/sixth_order.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 192 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 194 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=p)` |
| 196 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patch))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=isogeometric(patch)` |

## test/graph-execution/execution_integration_propositions.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 29 | residual | `R_h = R % discretize(omega_h)` | `R_h = restriction(R, onto=omega_h)` | – |
| 37 | field | `estimate = initial % discretize(omega_h)` | `estimate = restriction(initial, onto=omega_h)` | – |

## test/graph-network/test.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 379 | lagrangian | `L_h = L % discretize(omega_h, time=chain([dirk(2), dirk(2), (bdf(2), k = 3, instants)], from=[(k, k = 1, instants)]))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2), (bdf(2), k = 3, instants)], from=[(k, k = 1, instants)])` |
| 392 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 531 | lagrangian | `L_h = L % discretize(omega_h, time=chain([dirk(2), dirk(2), (bdf(2), k = 3, 61)], from=[(k, k = 1, 61)]))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([dirk(2), dirk(2), (bdf(2), k = 3, 61)], from=[(k, k = 1, 61)])` |

## test/graph-scheme/bdf_blend.f90 (1)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 157 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |

## test/graph-scheme/dirk_coefficients.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 77 | residual | `r_h = r % discretize(omega_h)` | `r_h = restriction(r, onto=omega_h)` | – |
| 82 | field | `estimate = crouzeix % discretize(omega_h)` | `estimate = restriction(crouzeix, onto=omega_h)` | – |

## test/graph-scheme/euler_bernoulli_beam_grid.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 158 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), space=segment_trapezoid())` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]), method=segment_trapezoid()` |
| 162 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |

## test/graph-scheme/heat_conduction_study.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 178 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |
| 180 | lagrangian | `L_h = Lagrangian % discretize(omega_h, time=schemes, space=finite_element(degree=1))` | `L_h = restriction(Lagrangian, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=1)` |
| 183 | residual | `R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=1))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=schemes, method=finite_element(degree=1)` |

## test/graph-scheme/march_estimates.f90 (8)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 201 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 218 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 231 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 259 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 324 | field | `estimate = masses_rest % discretize(pair_h)` | `estimate = restriction(masses_rest, onto=pair_h)` | – |
| 336 | field | `estimate = masses_rest % discretize(pair_h)` | `estimate = restriction(masses_rest, onto=pair_h)` | – |
| 356 | field | `estimate = masses_rest % discretize(pair_h)` | `estimate = restriction(masses_rest, onto=pair_h)` | – |
| 404 | residual | `tiered_h = masses_tiers % discretize(pair_h, time=march)` | `tiered_h = restriction(masses_tiers, onto=pair_h)` | `scheme=march` |

## test/graph-scheme/pairing_and_stationarity.f90 (6)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 274 | residual | `two_point_h = two_point % discretize(omega_h, time=chain([dirk(2)], from=[1]))` | `two_point_h = restriction(two_point, onto=omega_h)` | `scheme=chain([dirk(2)], from=[1])` |
| 276 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 287 | residual | `forward_h = forward % discretize(omega_h, time=chain([dirk(2)], from=[1]))` | `forward_h = restriction(forward, onto=omega_h)` | `scheme=chain([dirk(2)], from=[1])` |
| 289 | field | `estimate_u = rest_u % discretize(omega_h)` | `estimate_u = restriction(rest_u, onto=omega_h)` | – |
| 373 | lagrangian | `L_dh = L_d % discretize(omega_dh, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, n)], from=[(k, k = 1, n)]))` | `L_dh = restriction(L_d, onto=omega_dh)` | `scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, n)], from=[(k, k = 1, n)])` |
| 376 | field | `estimate_d = rest_d % discretize(omega_dh)` | `estimate_d = restriction(rest_d, onto=omega_dh)` | – |

## test/graph-scheme/taylor_green_study.f90 (5)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 143 | lagrangian | `L_h = L % discretize(omega_h, time=chain(schemes, from=from), space=finite_difference(order=order))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain(schemes, from=from), method=finite_difference(order=order)` |
| 145 | residual | `R_h = residual % discretize(omega_h, time=chain(schemes, from=from), space=finite_difference(order=order))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain(schemes, from=from), method=finite_difference(order=order)` |
| 149 | lagrangian | `L_h = L % discretize(omega_h, time=chain(schemes, from=from), space=finite_volume(order=order))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain(schemes, from=from), method=finite_volume(order=order)` |
| 151 | residual | `R_h = residual % discretize(omega_h, time=chain(schemes, from=from), space=finite_volume(order=order))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain(schemes, from=from), method=finite_volume(order=order)` |
| 158 | field | `estimate = exact % discretize(omega_h)` | `estimate = restriction(exact, onto=omega_h)` | – |

## test/graph-scheme/van_der_pol_continuous_adjoint.f90 (4)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 137 | residual | `two_point_h = two_point % discretize(omega_h, time=chain([dirk(2)], from=[1]))` | `two_point_h = restriction(two_point, onto=omega_h)` | `scheme=chain([dirk(2)], from=[1])` |
| 140 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 171 | lagrangian | `L_dh = L_d % discretize(omega_dh, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]))` | `L_dh = restriction(L_d, onto=omega_dh)` | `scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)])` |
| 174 | field | `estimate_d = rest_d % discretize(omega_dh)` | `estimate_d = restriction(rest_d, onto=omega_dh)` | – |

## test/graph-scheme/van_der_pol_design_audit.f90 (3)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 101 | lagrangian | `L_h = L % discretize(omega_h, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)])` |
| 104 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
| 155 | residual | `R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)]))` | `R_h = restriction(residual, onto=omega_h)` | `scheme=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], from=[(k, k = 1, num_instants)])` |

## test/graph-scheme/van_der_pol_study.f90 (2)

| Line | Kind | Before | After | Moves to the discrete manifold |
|---|---|---|---|---|
| 160 | lagrangian | `L_h = L % discretize(omega_h, time=chain(schemes, from=from))` | `L_h = restriction(L, onto=omega_h)` | `scheme=chain(schemes, from=from)` |
| 163 | field | `estimate = rest % discretize(omega_h)` | `estimate = restriction(rest, onto=omega_h)` | – |
