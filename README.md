# Fourth-Order Orthogonal Spline Collocation for Two-Point BVPs with Interfaces

## Overview

This repository provides a MATLAB implementation of the fourth-order orthogonal spline collocation method (OSC) for solving two-point boundary value problems (BVPs) with interface conditions. The method is based on piecewise polynomial approximation using Hermite interpolation and Gaussian collocation, supporting both cubic (r = 3) and quartic (r = 4) spline bases.

**Reference:** Springer, DOI: [10.1007/s41478-022-00466-2](https://doi.org/10.1007/s41478-022-00466-2)

## Mathematical Formulation

The solver addresses problems of the general form:

```
(p(x) u')' + k² u = f(x),    x ∈ [x₀, xf]
```

with:
- Dirichlet, Neumann, or Robin boundary conditions at the endpoints
- Continuity and flux-jump interface conditions at interior points where the coefficient `p(x)` or `k²` is discontinuous

The collocation is performed at Gauss–Legendre points within each subinterval. The piecewise polynomial representation yields a banded linear system that is solved via direct factorization.

## Implementation

### File Structure

| File                     | Description                                            |
|--------------------------|--------------------------------------------------------|
| `osc_interface_solver.m` | Complete solver: problem definition, assembly, solve, error analysis, visualization |
| `README.md`              | This file                                              |
| `.gitignore`             | Standard MATLAB gitignore rules                        |

### Code Organization

The single MATLAB file is structured into clearly labeled sections:

1. **User Configuration** — Select example, spline order, and error metric
2. **Problem Definition** — Encapsulated problem data for each example (domain, coefficients, BCs, exact solutions)
3. **Mesh Generation** — Uniform mesh with Gauss–Legendre collocation points
4. **System Assembly** — Construction of the collocation matrix and right-hand side vector
5. **Boundary Conditions** — Application of Dirichlet, Neumann, or Robin BCs
6. **Interface Conditions** — Enforcement of solution continuity and flux-jump conditions
7. **Error Analysis** — Nodal, interior-point, L², and H¹ error computation
8. **Convergence Orders** — Numerical estimation of convergence rates via successive refinement
9. **Visualization** — Convergence plots, solution comparison, and pointwise error

## Examples

Four benchmark problems are included:

| ID | Equation | Domain | Interfaces | Exact Solution |
|----|----------|--------|------------|----------------|
| 1  | u'' + k²u = f | [−1, 1] | x = 0 | sin(πx) |
| 2  | u'' + k²u = f | [−1, 1] | x = 0 | sin(x) cos(2x) |
| 3  | (p(x)u')' + k²u = f | [0, 1] | x = 0.5 | sin(2x) / cos(x) |
| 4  | (p(x)u')' + k²u = f | [0, 1] | x = 0.2, 0.6 | sin(x) / exp(−x²) / cos(x) |

## Usage

### Quick Start

Open `osc_interface_solver.m` in MATLAB and modify the three parameters at the top of the file:

```matlab
example_id   = 1;           % 1, 2, 3, or 4
spline_order = 'cubic';     % 'cubic' or 'quartic'
error_type   = 'nodal';     % 'nodal', 'interior', or 'norms'
```

Run the file. The solver will:
1. Execute a mesh refinement study with successive halvings
2. Print the error at each refinement level
3. Compute and display numerical convergence orders
4. Generate diagnostic plots (convergence rate, solution comparison, pointwise error)

### Error Metrics

| Mode       | Description |
|------------|-------------|
| `nodal`    | Maximum absolute error at mesh nodes for u and u' |
| `interior` | Maximum absolute error evaluated at 10 interior points per element |
| `norms`    | Nodal errors plus discrete L² and H¹ semi-norm errors via 3-point Gauss quadrature |

## Output

- **Console:** Tabulated errors and convergence orders in scientific notation
- **Figure 1:** log(h) vs log(error) convergence plot
- **Figure 2:** Exact and numerical solution overlay
- **Figure 3:** Pointwise error distribution

## Dependencies

- MATLAB R2016b or later (no additional toolboxes required)

## License

See `LICENSE` for details.
