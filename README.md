# NSE.m: Direct Numerical Simulation of Plane Couette Flow

NSE.m is a MATLAB code for the direct numerical simulation (DNS) of plane Couette flow. The flow is driven by two walls at y = ±1 moving with velocity ±1 in the absence of a mean pressure gradient, and the domain is periodic in the streamwise (x) and spanwise (z) directions. The code is spectral in all three directions and is intended for small domains at low Reynolds number. We use it to generate time-varying base flows for modal analysis.

The default parameters follow Hamilton, Kim & Waleffe (1995), who considered Re = 400 in a domain of size 7π/4 × 2 × 6π/5. This domain is just large enough to sustain a single pair of streaks, which repeatedly grow, break down, and regenerate.

![Wall stress and dissipation, mean velocity profile, and streamwise averaged velocity at the final time](validation/figures/long_run.png)

*Figure 1: Simulation at Re = 400 over 1200 time units, started from a random initial condition. Wall stress and dissipation normalized by their laminar values (left), mean velocity profile averaged over 200 < t < 1200 (middle), and streamwise averaged velocity U(y,z) at the final time (right).*

## Formulation

All quantities are nondimensionalized by the channel half height h and the wall speed U_w, such that Re = U_w h/ν and time is in units of h/U_w. The velocity is decomposed into the laminar solution U = y and a deviation, which is expanded in Fourier modes in x and z. For each wavenumber pair (k_x, k_z) the Navier-Stokes equations are written in terms of the wall-normal velocity v and vorticity η = ∂u/∂z − ∂w/∂x,

```math
\begin{aligned}
\frac{\partial v}{\partial t} &= \nabla^{-2}\left[\frac{1}{Re}\nabla^4 v + k^2N_v + \frac{\partial}{\partial y}\left(ik_xN_u+ik_zN_w\right)\right]\\
\frac{\partial \eta}{\partial t} &= \frac{1}{Re}\nabla^2\eta - ik_zN_u + ik_xN_w
\end{aligned}
```

where k² = k_x² + k_z² and N = (u·∇)u is the convective term of the total velocity. The pressure is eliminated in this formulation. The mode k_x = k_z = 0 is treated separately, and we solve directly for the plane averages of u and w.

## Numerical method

The wall-normal direction is discretized on a Chebyshev grid. The nonlinear terms are evaluated in physical space using the 3/2 rule, so that the products are free of aliasing errors in x and z. No dealiasing is applied in y.

Time integration is performed using a second-order exponential Runge-Kutta scheme (Cox & Matthews 2002) with a fixed time step. The viscous terms are integrated exactly by means of a matrix exponential, which is computed once for each wavenumber pair at the start of the simulation. The time step is therefore limited only by the convective terms, and Δt = 0.04 is sufficient for the default case. If the solution diverges the code stops with an error message.

The default resolution is 35 points in y, with harmonics |m| ≤ 9 in x and |n| ≤ 15 in z. At this resolution one time step takes about 26 ms on a single core of an Apple M1, or about 11 minutes per 1000 time units.

## Contents

| file | description |
|---|---|
| `src/dns_couette.m` | DNS solver |
| `src/couette_random_start.m` | random divergence-free initial condition |
| `src/couette_stats.m` | bulk velocity, wall shear, L2 norm, and dissipation of the deviation from laminar flow |
| `src/chebdif.m`, `src/cheb4c.m` | Chebyshev differentiation matrices (Weideman & Reddy 2000) |
| `src/clencurt.m` | Clenshaw-Curtis quadrature weights (Trefethen 2000) |
| `examples/` | example cases, described below |
| `validation/` | validation scripts and figures |

The code requires MATLAB R2020b or later and no additional toolboxes.

## Examples

Four example cases are included in the folder `examples`. The parameters of each case are defined at the top of the script.

- `run_couette.m` simulates turbulent flow from a random initial condition and plots the quantities shown in Figure 1, which corresponds to `T = 1200` and `seed = 5`. The velocity field is saved to `examples/output/couette.mat`.
- `run_streaks.m` starts from a pair of streamwise rolls with a small amount of random noise. The rolls generate streaks through the lift-up mechanism, which subsequently become unstable and break down. This case also illustrates how to prescribe an initial condition.
- `run_transient_growth.m` computes the optimal linear disturbance of the laminar flow and uses it to initialize the DNS at three different amplitudes. At the smallest amplitude the DNS recovers the linear transient growth, while at larger amplitudes the growth is reduced by the nonlinearity.
- `run_chaos.m` compares two simulations whose initial conditions differ by a small perturbation, and plots the growth of that difference in time. The first is started from the final state of a short preliminary run, and the second from the same state with the perturbation added.

For batch runs the parameters may also be passed through a structure `p`. For example, a shorter run with a different random seed is given by

```matlab
p = struct('T',100,'seed',3);
run_couette
```

The structure remains in the workspace and must be cleared to return to the default parameters.

## Input and output

The solver is called as

```matlab
R = dns_couette(u0, t, Lx, Lz, Re, dt);
```

The initial condition `u0` is an array of size Ny × (2K+1) × 3 × (M+1) containing the Fourier coefficients of the deviation from the laminar flow, where Ny = 35, K = 15, and M = 9 in the default case. The second index is the spanwise harmonic n = −K,...,K, the third is the velocity component (u, v, w), and the fourth is the streamwise harmonic m = 0,...,M. The coefficients for m < 0 follow from complex conjugation and are not stored. Both K and M must be at least 1. The vector `t` contains the times at which the solution is saved, which must be uniformly spaced. Its first entry is the time of the initial condition. If the spacing is not a multiple of `dt` the time step is reduced accordingly.

The solution is returned in `R.u`, which has the same format as `u0` with time as an additional fifth index. The corresponding times are given in `R.t`. For example, the streamwise averaged velocity U(y,z) at the i-th saved time is

```matlab
U = y + real(R.u(:,:,1,1,i)*exp(1i*2*pi/Lz*(-K:K).'*z));
```

where `y` is the column vector of Chebyshev points returned by `chebdif` and `z` is a row vector of spanwise locations.

The initial condition must be divergence free and vanish at the walls. Note that the code does not check these conditions. Since only v, η, and the plane averages of u and w are retained from `u0`, an initial condition which is not divergence free will be modified. In addition, the coefficients of `u0` with m = 0 must satisfy conjugate symmetry in n so that the velocity is real.

## Validation

The code has been validated against exact solutions, the optimal transient growth reported by Butler & Farrell (1992), and simulations performed with the open source code [Channelflow](https://www.channelflow.ch) (Gibson et al. 2019), as well as against a separate linearized code. The results are summarized in [VALIDATION.md](VALIDATION.md).

## Limitations

Turbulence in this domain is transient, and the flow can relaminarize after a long time. For example, the simulation with `seed = 2` relaminarizes after t ≈ 1450. The time history should therefore be inspected before computing statistics. Furthermore, since the flow is chaotic, simulations with different time steps or on different machines will eventually diverge from each other, and only their statistics can be compared over long times.

Since the matrices are dense in y and are stored for every wavenumber pair, the code is not suitable for large domains or high Reynolds numbers.

## License

The code is released under the MIT License, see [LICENSE](LICENSE). The files `src/chebdif.m` and `src/cheb4c.m` were written by J. A. C. Weideman and S. C. Reddy, and `src/clencurt.m` was written by L. N. Trefethen. These three files are not covered by this license.

## References

- Butler, K. M. & Farrell, B. F. 1992 Three-dimensional optimal perturbations in viscous shear flow. *Phys. Fluids A* **4**, 1637-1650. [doi:10.1063/1.858386](https://doi.org/10.1063/1.858386)
- Cox, S. M. & Matthews, P. C. 2002 Exponential time differencing for stiff systems. *J. Comput. Phys.* **176**, 430-455. [doi:10.1006/jcph.2002.6995](https://doi.org/10.1006/jcph.2002.6995)
- Gibson, J. F., Reetz, F., Azimi, S., Ferraro, A., Kreilos, T., Schrobsdorff, H., Farano, M., Yesil, A. F., Schütz, S. S., Culpo, M. & Schneider, T. M. 2019 Channelflow 2.0. Manuscript in preparation. [channelflow.ch](https://www.channelflow.ch)
- Hamilton, J. M., Kim, J. & Waleffe, F. 1995 Regeneration mechanisms of near-wall turbulence structures. *J. Fluid Mech.* **287**, 317-348. [doi:10.1017/S0022112095000978](https://doi.org/10.1017/S0022112095000978)
- Trefethen, L. N. 2000 *Spectral Methods in MATLAB*. SIAM.
- Weideman, J. A. C. & Reddy, S. C. 2000 A MATLAB differentiation matrix suite. *ACM Trans. Math. Softw.* **26**, 465-519. [doi:10.1145/365723.365727](https://doi.org/10.1145/365723.365727)
