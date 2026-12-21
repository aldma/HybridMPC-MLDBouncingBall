# HybridMPC-MLDBouncingBall

Hybrid model predictive control (MPC) of a bouncing ball in MATLAB, written as a mixed logical dynamical (MLD) system. This branch (`nonlinear-cost-with-miso`) adds nonlinear objectives, solved with [MISO](https://doi.org/10.5281/zenodo.10007957).

## Model

State `x = (height, velocity)`, sampling time `Ts = 0.01`, horizon `N = 4`. A binary `rho` selects the mode:

| Mode | Active when | Update |
|---|---|---|
| Flow (`rho = 1`) | `x1 >= 0` | `x1+ = x1 + Ts*x2 - Ts^2*g`, `x2+ = x2 - Ts*g` |
| Jump (`rho = 0`) | `x1 <= 0` | `x1+ = x1 - Ts*x2`, `x2+ = -0.7*x2 + u` |

The extended (full discretizazion) formulation keeps the predicted states as variables. Each stage is `[z, w, rho, u, x_next]`, with `z = rho*x` and `w = rho*u`.

## Scripts

| Script | Objective | Solvers |
|---|---|---|
| `main_bb.m` | Quadratic | `miqp` (implicit and extended), MISO (extended) |
| `main_bb_energytracking.m` | Quartic: track the energy `W = g*x1 + x2^2/2` to a reference value | MISO (extended) |

Both run closed-loop steps and plot the trajectories.

## Requirements

- MATLAB with Optimization Toolbox (`intlinprog`, `fminunc`).
- [Hybrid Equations Toolbox](https://www.mathworks.com/matlabcentral/fileexchange/41372-hybrid-equations-toolbox-v2-04), for plotting (`plotflows`).
- [Hybrid Toolbox](http://cse.lab.imtlucca.it/~bemporad/hybrid/toolbox/), for `miqp` (`main_bb.m` only).

MISO is included in `miso/`, so there is nothing extra to download.

## Run

From the repository root:

```matlab
addpath('miso', 'miso_wrapper')
main_bb                  % quadratic cost, solver comparison
main_bb_energytracking   % energy tracking
```

Both scripts start with `clear all`.

## Layout

| Path | Contents |
|---|---|
| `AA.m`, `F1.m`, `b.m`, `costfunction.m` | Implicit formulation (fixed to `N = 4`) |
| `extended_*.m` | Extended formulation: constraints and quadratic cost |
| `energytracking_*.m` | Nonlinear cost with gradient, energy plot |
| `miso/` | MISO solver (v0.1.5) |
| `miso_wrapper/` | `misolver`, a `miqp`-like interface to MISO |

## Using MISO

```matlab
x = misolver(fun, A, b, Aeq, beq, ivar, lb, ub, x0, options);
```

`fun` returns `[f, grad]` (or is a struct with `eval` and `grad`), and `ivar` lists the binary indices. MISO solves a sequence of trust-region MILPs. It seeks critical points, which are not necessarily global minima.

## References

- Original repository: [HybridSystemsLab/HybridMPCMLDBouncingBall](https://github.com/HybridSystemsLab/HybridMPCMLDBouncingBall).
- I. Nodozi and R. G. Sanfelice, [A Mixed Integer Approach to Solve Hybrid Model Predictive Control Problems](https://doi.org/10.1109/CDC51059.2022.9992597), IEEE 61st Conference on Decision and Control (CDC), 2022, pp. 1956–1961.
- A. De Marchi, [Mixed-integer linearity in nonlinear optimization: a trust region approach](https://doi.org/10.1007/s11590-025-02190-9), *Optimization Letters* 19, 1883–1904, 2025.
- A. De Marchi, MISO code, [doi:10.5281/zenodo.10007957](https://doi.org/10.5281/zenodo.10007957), CC BY 4.0.
