# Couette DNS in MATLAB

A small direct numerical simulation of plane Couette flow, written to be read. The solver is one
function of about 100 lines, [`src/dns_couette.m`](src/dns_couette.m). The two walls at y = ±1 move
with ±1, the flow is periodic in x and z, and there is no mean pressure gradient.

The default case is the small box of Hamilton, Kim & Waleffe (1995) at Re = 400, which is just large
enough for one pair of streaks. They grow, break down and form again.

![A long run: wall stress and dissipation, mean profile, and U(y,z) at the end](validation/figures/long_run.png)

*A run of 2000 time units (seed 2). Left: wall stress and dissipation. Middle: mean profile. Right:
U(y,z) at the end. Turbulence is transient in this small box, and this run becomes laminar after
t ≈ 1450.*

It is plain MATLAB without toolboxes. It uses `pagemtimes`, so it needs R2020b or newer.

## Try it

Open one of the scripts in `examples/`, or type in MATLAB:

```matlab
cd examples
run_couette
```

| runner | what it shows | time steps |
|---|---|---|
| `run_couette.m` | turbulence from a random start field: history, mean profile, streaks | 15000 |
| `run_streaks.m` | your own start field: a pair of rolls lifts up streaks, which break down | 5000 |
| `run_transient_growth.m` | the disturbance of laminar flow which grows the most, at small and large amplitude | 7200 (small, fast) |
| `run_chaos.m` | two runs which start almost at the same point and separate. Also shows how to restart | 11500 |

With the default resolution (35 × 31 × 10 harmonics) one step takes about 26 ms on one core of an
Apple M1, so 1000 time units take about 11 minutes. For a first quick try, make the run shorter.

The parameters are at the top of every script. You can also set them from outside:

```matlab
p = struct('T',100,'seed',3); run_couette
clear p                                      % back to the defaults
```

`p.png = 'figure.png'` saves the figure. `run_couette` writes all fields to
`examples/output/couette.mat`, and the next run overwrites it. `savefile = ''` saves nothing.

## Use the solver directly

```matlab
addpath src
Lx = 7*pi/4;   Lz = 6*pi/5;   Re = 400;   dt = 0.04;
u0 = couette_random_start(35, 15, 9, Lx, Lz, 0.2, 1);
R  = dns_couette(u0, 0:2:100, Lx, Lz, Re, dt);
```

- **Units.** Lengths are in half-heights h, velocities in the wall speed U_w, time in h/U_w, and
  Re = U_w h/ν.
- **Fields.** `u0(:,n,c,m)` are the Fourier coefficients of component c (u, v, w) of the
  **deviation from the laminar flow** U = y. The harmonics are −K…K in z (index n) and 0…M in x
  (index m). The coefficients for m < 0 are the complex conjugates and are not stored. K and M must
  be at least 1.
- **Output.** `R.u` has one more index, the time. `R.t` holds the times. They must be evenly spaced.
- **Back to points.** The average in x is `U = y + real(R.u(:,:,1,1,i)*exp(1i*2*pi/Lz*(-K:K).'*z))`.
- **Your own start field** must be divergence free and zero at the walls. The solver only takes v and
  the wall-normal vorticity from it (and the plane averages), so a divergence would be dropped
  without a warning. `run_streaks.m` is an example.

## Method

With **N** = (**u**·∇)**u** of the total velocity, the equations of every harmonic (k_x, k_z) are

```math
\begin{aligned}
\partial_t v &= \nabla^{-2}\left[\tfrac{1}{Re}\nabla^4 v + k^2N_v + \partial_y\left(ik_xN_u+ik_zN_w\right)\right]\\
\partial_t \eta &= \tfrac{1}{Re}\nabla^2\eta - ik_zN_u + ik_xN_w
\end{aligned}
```

with k² = k_x² + k_z² and the wall-normal vorticity η = ∂u/∂z − ∂w/∂x. This removes the pressure. The
plane averages of u and w have their own equations.

- **Space:** Fourier in x and z, Chebyshev collocation in y. The products are computed on 3/2 as
  many points in x and z, so there is no aliasing in these directions. There is no dealiasing in y.
- **Time:** a two-stage exponential Runge–Kutta scheme of second order with a fixed step (ETD2RK,
  Cox & Matthews 2002). The viscous terms are integrated exactly, so viscosity does not limit the step.
- **Time step:** dt = 0.04 is right for the default box. If the solution blows up, the solver stops
  with an error and asks for a smaller step.

## Files

| file | what it does |
|---|---|
| `src/dns_couette.m` | the solver |
| `src/couette_random_start.m` | random smooth start field, divergence free |
| `src/couette_stats.m` | bulk velocity, wall shear, energy norm and dissipation of a field |
| `src/chebdif.m`, `src/cheb4c.m` | Chebyshev differentiation matrices (Weideman & Reddy) |
| `src/clencurt.m` | Clenshaw–Curtis weights (Trefethen) |
| `validation/validate_couette.m` | the checks against exact and published results, printed |
| `validation/plot_validation.m` | the same checks as a figure |

## Validation

The code is checked against exact solutions, a published growth rate, its own energy balance and
independent Channelflow runs. See [VALIDATION.md](VALIDATION.md).

## Good to know

- **Turbulence in this box is transient.** Any run can become laminar, sooner or later. Look at the
  history before you average.
- **The flow is chaotic.** Two runs with different time steps, or on different computers, agree for
  a while and then separate. Compare statistics over long times, not fields.
- **It is not made for large boxes or high Reynolds numbers.** The matrices are dense in y and are
  stored for every harmonic. [Channelflow](https://www.channelflow.ch) is the right tool there.

## References

- J. M. Hamilton, J. Kim & F. Waleffe, *Regeneration mechanisms of near-wall turbulence structures*,
  J. Fluid Mech. 287, 317–348 (1995).
- K. M. Butler & B. F. Farrell, *Three-dimensional optimal perturbations in viscous shear flow*,
  Phys. Fluids A 4, 1637–1650 (1992).
- S. M. Cox & P. C. Matthews, *Exponential time differencing for stiff systems*, J. Comput. Phys.
  176, 430–455 (2002).
- J. A. C. Weideman & S. C. Reddy, *A MATLAB differentiation matrix suite*, ACM Trans. Math. Softw.
  26, 465–519 (2000). Source of `chebdif.m` and `cheb4c.m`.
- L. N. Trefethen, *Spectral Methods in MATLAB*, SIAM (2000). Source of `clencurt.m`.
