# Validation

All numbers are for plane Couette flow with walls at y = ±1 which move with ±1. Unless stated
otherwise Re = 400, in the box of Hamilton, Kim & Waleffe (HKW), L_x × 2 × L_z = 7π/4 × 2 × 6π/5, with
35 points in y, harmonics up to 9 in x and 15 in z, and dt = 0.04.

| | check | compared with | result | in this repository |
|---|---|---|---|---|
| 1 | laminar flow stays laminar | exact | deviation 0 | yes |
| 2 | decay of a plane-averaged sin(πy) | exact | error 3 × 10⁻¹⁴ | yes |
| 3 | transient growth, Re = 1000 | published 1184.6 | 1184.56 | yes |
| 4 | energy balance of a turbulent field | dE/dt = 1.148 × 10⁻³ | production − dissipation = 1.147 × 10⁻³ | yes |
| 5 | order of the time step | second order: 4 | error falls by 3.95 when dt is halved | yes |
| 6 | divergence inside the channel | 0 | 3 × 10⁻¹⁶ | yes |
| 7 | a turbulent run, field by field | Channelflow | within 1 % for 78 time units | figures only |
| 8 | mean wall stress | twelve Channelflow runs | 2.83 against 2.89 | numbers only |
| 9 | small disturbances on moving streaks | an independent linear code | within 1.2 × 10⁻⁴ | figure only |

Checks 1 to 6 need nothing but this repository and take a few minutes:

```matlab
cd validation
validate_couette          % prints the numbers
plot_validation           % makes the figure below, output/checks.png
```

Checks 7 to 9 need Channelflow data or another code, which are not included here.

## Exact and published results (checks 1 to 6)

![The checks of plot_validation.m](validation/figures/checks.png)

**(a) Viscous decay.** The profile sin(πy), without x and z dependence, decays like exp(−π²t/Re). This
tests the plane-averaged equation. The time scheme is exact here, so only round-off is left.

**(b) Transient growth.** At Re = 1000, k_x = 0.035, k_z = 1.6 the energy of the best small disturbance
grows by 1184.6 until t = 117 (Butler & Farrell 1992). We compute this disturbance from the linear
problem and give it to the DNS with an amplitude of 10⁻⁶. The DNS gives 1184.56, the same as the matrix
exponential. This tests the linear part of the equations: the viscous terms, the shear and the lift-up.

**(c) Energy balance.** In turbulent flow the energy E of the deviation from laminar must obey
dE/dt = production − dissipation. The left side is a finite difference in time of the DNS, the right side
comes from single fields. This tests the nonlinear terms, which must neither make nor destroy energy.

**(d) Time step.** The error after 4 time units of turbulence, against a run with dt = 0.0025, follows
the second-order line.

## Against Channelflow (checks 7 and 8)

[Channelflow](https://www.channelflow.ch) is an independent C++ code. We had twelve runs of the same box
and Reynolds number, with the same number of harmonics.

**Field by field.** We started our DNS from two stored fields of one Channelflow run and compared with
what Channelflow did next. The table has the largest relative differences over the following 78 time
units, for velocities on two planes (u, v, w at x = 0 and u at y = 0) and for integral quantities.

| start | velocity on the planes | energy norm | dissipation | wall shear |
|---|---|---|---|---|
| t = 100 | 0.9 % | 3.3 × 10⁻⁴ | 2.0 × 10⁻³ | 2.2 × 10⁻³ |
| t = 1650 | 0.5 % | 6.2 × 10⁻⁴ | 2.4 × 10⁻³ | 2.0 × 10⁻³ |

The first window includes a full breakdown of the streaks.

![Dissipation and energy norm from t = 100, Channelflow and our DNS](validation/figures/channelflow_history.png)

*From t = 100. "Recovered" is our DNS.*

![u at x = 0 without its plane average, Channelflow above and our DNS below](validation/figures/channelflow_slices.png)

*From t = 1650: u at x = 0, without its plane average. Top: Channelflow. Bottom: our DNS.*

**What to keep in mind.** The stored fields did not contain their plane-averaged profile, and only 8 of
the 15 harmonics in z. We first had to find the profile, by a least squares fit to the Channelflow planes
2 time units after the start and to six integral numbers at the start. Everything later was not used in
the fit, and it is what the table compares. Next to the walls the profile is uncertain at the start,
where the dissipation is off by up to 5 %. This is gone after about 2 time units. A third stored field, in
the middle of a strong burst, gave a worse fit: there the planes drift apart by up to 8.5 %.

**Statistics.** The mean wall stress, divided by the laminar value, is 2.83 in one long run of our DNS
(seed 2, 200 < t < 1400). The twelve Channelflow runs give 2.89 on average, and between 2.78 and 3.00 in
single windows of 400 time units.

## Against an independent linear code (check 9)

We took a turbulent field, divided everything that depends on x by 10⁶ and ran the nonlinear DNS for 20
time units. The disturbance is then linear, and it lives on real streaks which move in time. A separate
MATLAB code for the linearized equations about a mean flow [U, V, W](y,z,t) marched the same disturbance.
It was written independently, with another time scheme. With the same 31 harmonics in z the fields differ
by at most 3.1 × 10⁻⁴ with its time step 0.1, and 1.2 × 10⁻⁴ with 0.05. With only 17 harmonics in the
linear code the difference is 1 %, because the disturbance itself is cut off.

![Energy of the disturbance, and difference of the two codes](validation/figures/linear_operator.png)

## Resolution

| | HKW (1995) | this DNS |
|---|---|---|
| grid (x, y, z) | 16 × 33 × 16 | 20 × 35 × 32 |
| Δx⁺ | 10.8–13.0 | 9.3 |
| Δz⁺ | 7.4–8.9 | 4.0 |
| Δy⁺ at the wall | 0.15–0.18 | 0.14 |
| Δy⁺ at the centre | 3.1–3.7 | 3.1 |

Our numbers in x and z are for the number of points which belongs to the harmonics. HKW do not say if
their 16 is before or after dealiasing. From the wall shear of our runs Re_τ = 33.9. In turbulent flow
the last harmonic in x holds 3 × 10⁻⁶ of the energy of the largest one, the last in z 2 × 10⁻⁷, and the
last Chebyshev coefficient 10⁻⁹. The direction x is the weakest.

## What has not been checked

- We have not repeated a turbulent run on a finer grid.
- All turbulent checks are at Re = 400 in this one box. For another case check the spectra and the
  time step again.
- The mean profile and the fluctuations have not been compared with published statistics.
