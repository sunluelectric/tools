# Lagrangian Optimizer (MATLAB)

This folder contains a lightweight optimizer based on a primal-dual Lagrangian/KKT iteration.

## Files

- `LagrangianOptimizer.m` — class implementation.
- `run_lagrangian_example.m` — runnable demo + simple assertions.

## Problem form

The class solves the constrained problem:

- minimize: $f(x)$
- subject to equality constraints: $h(x) = 0$
- subject to inequality constraints: $g(x) \le 0$

KKT-style checks used for stopping:

- stationarity: $\nabla_x \mathcal{L}(x,\lambda,\mu) \approx 0$
- primal feasibility: $h(x)\approx 0$ and $g(x)\le 0$
- dual feasibility: $\mu \ge 0$
- complementarity: $\mu_i g_i(x) \approx 0$

## Quick start

1. Open this folder in MATLAB.
2. Run `run_lagrangian_example`.

The script prints convergence information and validates the result with `assert` checks.

## Main API

```matlab
optimizer = LagrangianOptimizer(costFn, eqFn, ineqFn);
result = optimizer.solve(x0, options);
```

### Function handle signatures

- Cost function (`costFn`) supports one of:
  - `f = costFn(x)`
  - `[f, grad] = costFn(x)`
  - `[f, grad, hess] = costFn(x)`
- Equality function (`eqFn`) supports:
  - `h = eqFn(x)`
  - `[h, jacH] = eqFn(x)`
- Inequality function (`ineqFn`) supports:
  - `g = ineqFn(x)`
  - `[g, jacG] = ineqFn(x)`

If gradients/Jacobians are not provided, finite differences are used.

### Options

- `maxIterations` (default `1000`)
- `tolerance` (default `1e-6`)
- `primalStepSize` (default `1e-2`)
- `dualStepSize` (default `5e-2`)
- `finiteDifferenceStep` (default `1e-6`)
- `verbose` (default `true`)

## Notes

- This is a practical educational solver (projected primal-dual), not a full interior-point/SQP replacement.
- For hard/non-convex problems, tune step sizes and initialization.
