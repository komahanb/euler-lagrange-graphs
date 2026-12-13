# Euler-Lagrange graphs

One graph, two views: physics and learning as the stationarity of a Lagrangian.

A problem is stated as a scalar, the Lagrangian: an objective $J$, and each law $r_k = 0$ paired with its multiplier
$\lambda_k$,

$$
\mathcal{L} = J + \sum_k \langle \lambda_k, r_k \rangle .
$$

Its stationarity gives the rest:

| Stationarity in | gives |
|---|---|
| the multipliers | the laws: motion, equilibrium, conservation, joints, boundary and initial data |
| the state | the adjoint equations |
| the design | the sensitivity of $J$ where the design is pinned, the optimal design where it is free |

The Lagrangian is discretized on graphs, whose members may themselves be graphs: instants and steps along time, cells
and faces along space, coordinates along the design, and images across a parallel machine.

The two views read the same graph:

- As **physics**, the laws are the equations of motion, the unknowns are the states, and the multipliers are the
  adjoints.
- As **learning**, the laws are the layers, the unknowns are the activations, and the multipliers are the
  backpropagated errors.

The physics view is the developed one. Learning is a direction of the project and is at an early stage: its first
example, `physics/van_der_pol_neural`, learns the damping of an oscillator from its motion.

## An example

The Van der Pol oscillator and its energy, abridged from `physics/van_der_pol/van_der_pol.f90`:

```fortran
manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', nu_0))
t        = manifold % coordinate('t')
nu       = manifold % coordinate('nu')
u        = manifold % unknown('u', [t, nu])

r_omega = continuous_residual(manifold, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u])
r_ic    = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
r_s     = continuous_residual(manifold % design(), [nu - nu_0])
J       = integral((u*u + u % derivative([t])**2)/2.0_dp, over=manifold % time())

L       = J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
```

The program discretizes `L` and calls `minimize`. With `nu` pinned, the multiplier `lambda_s` is the sensitivity
$-dJ/d\nu$. Without the pin, `nu` is found by the same call.

## Layout

| Directory | Contents |
|---|---|
| `src/` | the library: graphs and relations, fields and manifolds, discretizations, Lagrangians, solvers |
| `physics/` | programs that state a problem and minimize it: oscillators, beams, a cantilever's topology, flows, a rotor, an aircraft, a spacecraft |
| `engineering/` | measurements and their records, on the programs of `physics/` |
| `telemetry/` | the link between a program and the page that runs it |
| `application/` | demonstrations of the graph time integrator |
| `test/` | the suites |
| `doc/` | notes |

## Build

The code is Fortran 2023. It is built with gfortran 15, GNU make and bash; `Makefile.in` selects the compiler, and
`make F90=...` names another.

```bash
./build.sh                        # the library, into lib/
cd physics/van_der_pol
make van_der_pol
./van_der_pol
```

The first build of the library took about 26 minutes on the workstation where these steps were checked. Later builds
compile only what has changed. The oscillator runs in a few seconds.

Optional:

- **gmsh and Python 3**, for the meshes of some suites.
- **OpenCoarrays over MPICH**, for several images: `make COARRAY=lib`, then `mpiexec.mpich -np N`.
- **LLVM 15 and GLPK**, for the execution back ends described in `Makefile.in`.

## Tests

```bash
./test/graph-contract/run.sh      # one suite
./verify.sh                       # every suite; this takes hours
```

A clone enables the naming checks at each commit by `git config core.hooksPath githooks`.

## Origin

The project began as [unstructured-finite-volume](https://github.com/komahanb/unstructured-finite-volume), whose
history it contains. The finite volume is now one discretization among several.

## Licence

GNU General Public License, version 3 (`LICENSE`).
