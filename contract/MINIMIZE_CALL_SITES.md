# Minimize call sites in the front ends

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
