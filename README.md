# Numerical Dynamics in C++

A small C++ project for implementing and testing numerical methods for ordinary differential equations (ODEs).

The project implements three explicit ODE solvers: Forward Euler, classical fourth-order Runge–Kutta (RK4) with a fixed nominal step, and adaptive RK4 with local error estimation by step doubling.

The implementation focuses on a compact, testable numerical-solver foundation, with explicit interfaces, regression tests, and reproducible performance experiments.

---

## Overview

The project considers vector-valued initial-value problems of the form

```math
x'(t) = f(t,x), \qquad x(t_0) = x_0, \qquad x(t) \in \mathbb{R}^n.
```

When $n=1$, the problem reduces to a scalar ODE. A numerical solver takes an ODE system, an initial condition, a final time, and an initial or nominal step size, and returns the computed solution as a trajectory of time/state pairs.

The main components are:

- `OdeSystem` — interface for the right-hand side of an ODE;

- `EulerSolver` — Forward Euler implementation;

- `RK4Solver` — classical fourth-order Runge–Kutta implementation with a fixed nominal step;

- `RK4Step` — reusable implementation of a single classical RK4 step;

- `AdaptiveRK4Solver` — adaptive RK4 implementation using step doubling;

- concrete ODE systems used for testing;

- GoogleTest-based automated verification;

- a standalone benchmarking executable for runtime experiments and RHS evaluation counts.

The fixed-step solvers share the same basic interface. The adaptive solver adds an absolute local error tolerance and interprets the supplied step size as the initial step.

---

## Quick start

The following example integrates the scalar test problem $x'(t)=x(t)$, $x(0)=1$, from $t=0$ to $t=1$ using adaptive RK4:

```cpp
#include "AdaptiveRK4Solver.h"
#include "ExponentialGrowth.h"
int main() {
    ode::ExponentialGrowth system;
    ode::AdaptiveRK4Solver solver;
    ode::State x0(1);
    x0 << 1.0;
    ode::Trajectory solution = solver.solve(
        system,
        0.0,    // initial time
        x0,     // initial state
        1.0,    // final time
        0.2,    // initial step size
        1e-6    // absolute local error tolerance
    );
    double final_value = solution.back().x(0);
    (void)final_value; // use the computed value as needed
}
```

`solution` contains the initial state and all accepted integration points, each with a time `t` and a state vector `x`. This is a usage example, not a separate executable target configured in the supplied `CMakeLists.txt`.

---

## Project structure

The project uses a flat source layout at the repository root, rather than separate `src/`, `include/`, and `tests/` directories. The following is a grouped inventory of the relevant files (not a directory hierarchy):

```text
Core numerical API:
  OdeTypes.h
  OdeSystem.h / OdeSystem.cpp
  OdeValidation.h / OdeValidation.cpp
  EulerSolver.h / EulerSolver.cpp
  RK4Step.h / RK4Step.cpp
  RK4Solver.h / RK4Solver.cpp
  AdaptiveRK4Solver.h / AdaptiveRK4Solver.cpp
Test systems:
  ExponentialGrowth.h / ExponentialGrowth.cpp
  DoubleGrowth.h / DoubleGrowth.cpp
  TimeDependentSystem.h / TimeDependentSystem.cpp
  HarmonicOscillator.h / HarmonicOscillator.cpp
  DecaySystem.h
Automated tests:
  EulerSolverTests.cpp
  RK4SolverTests.cpp
  AdaptiveRK4SolverTests.cpp
Project and experiments:
  CMakeLists.txt
  README.md
  main.cpp
  Eigen_test.cpp
  SolverBenchmark.cpp
  Counter.h / Counter.cpp
  .gitignore
```

`Counter.*` is from the initial skeleton and is not part of the numerical solver targets.

| Component | Responsibility |
|---|---|
| `OdeTypes` | Defines `State`, `SolutionPoint`, and `Trajectory` |
| `OdeSystem` | Defines the interface for evaluating the ODE right-hand side |
| `OdeValidation` | Validates integration time parameters and checks the dimensions of ODE right-hand-side outputs |
| `EulerSolver` | Integrates the system using Forward Euler |
| `RK4Solver` | Integrates the system using classical RK4 with a fixed nominal step |
| `RK4Step` | Computes one RK4 step and returns a new state |
| `AdaptiveRK4Solver` | Selects steps using RK4 step doubling and an absolute error tolerance |
| Concrete ODE systems | Provide test problems for verifying numerical methods |

`State` is represented by `Eigen::VectorXd`. The `OdeSystem::rhs(double t, const State& x, State& dxdt)` interface writes the derivative into a caller-provided output vector. The Forward Euler solver reuses a derivative buffer during integration. The shared `rk4_step()` function allocates a local derivative buffer for each call. The output vector must have the dimension expected by the system.

`SolutionPoint` stores a time and its corresponding state; `Trajectory` is a sequence of solution points. All three solvers return a trajectory; the adaptive solver stores accepted points only.

`main.cpp` provides manual checks and examples; `Eigen_test.cpp` is an Eigen experimentation target. `SolverBenchmark.cpp` measures complete solver calls and contains a diagnostic counting wrapper for `rhs()` evaluations. Automated regression tests cover Euler, fixed-step RK4, the shared RK4 step, and adaptive RK4. The one-step RK4 test is part of the RK4 test source, not a separate test source file.

Generated build and test artifacts are not part of the project source code.

---

## Public API

### Core data types

The numerical solvers use the following types defined in `OdeTypes.h`:

- `State` — an alias for `Eigen::VectorXd`, representing the state vector.
- `SolutionPoint` — a structure containing the time `t` and the corresponding state `x`.
- `Trajectory` — a `std::vector<SolutionPoint>` containing the computed solution.

All solvers return a `Trajectory` that includes the initial point and the computed integration points.

### Defining an ODE system

To define a new ODE, derive a class from `ode::OdeSystem` and implement:

```cpp
void rhs(double t, const State& x, State& dxdt) const override;
```

The function evaluates the right-hand side of the ODE:

\[
x'(t) = f(t, x).
\]

The result must be written into `dxdt`, which must have the same dimension as `x`.

### Solver interfaces

**Forward Euler and fixed-step RK4**

Both solvers provide the same interface:

```cpp
Trajectory solve(
    const OdeSystem& system,
    double t0,
    const State& x0,
    double t_end,
    double h
) const;
```

Parameters:

- `system` — the ODE system to integrate.
- `t0` — initial time.
- `x0` — initial state vector.
- `t_end` — final integration time.
- `h` — nominal integration step size.

The final step is shortened when necessary to avoid exceeding `t_end`.

**Adaptive RK4**

```cpp
Trajectory solve(
    const OdeSystem& system,
    double t0,
    const State& x0,
    double t_end,
    double h_initial,
    double tol
) const;
```

Additional parameters:

- `h_initial` — initial proposed step size.
- `tol` — positive absolute tolerance for the estimated local error.

The adaptive solver changes the step size using RK4 step doubling. Only accepted integration points are stored in the returned trajectory.

### Input validation and error handling

All solvers require:

- finite values of `t0` and `t_end`;
- a finite, strictly positive step size;
- `t_end >= t0`.

The adaptive solver additionally requires a finite, strictly positive `tol`.

Invalid time parameters or tolerance values result in `std::invalid_argument`.

The solvers may throw `std::runtime_error` when floating-point time cannot advance or when the ODE right-hand side produces an incompatible state dimension. The adaptive solver also checks for a non-finite local error estimate.

The current implementation does not provide comprehensive validation of all state values or floating-point edge cases.

Only forward integration is supported.

---

## Mathematical foundation

### Problem formulation

The solver works with an initial-value problem

```math
x'(t) = f(t,x), \qquad x(t_0) = x_0,
```

where $x(t), x_0 \in \mathbb{R}^n$ and $f(t,x) \in \mathbb{R}^n$.

Here:

- $t$ is the independent variable;

- $x(t)$ is the state vector;

- $f(t,x)$ is the right-hand side of the differential equation;

- $t_0$ and $x_0$ define the initial condition.

The numerical solution is computed at a sequence of time points

```math
t_0,\ t_1,\ \ldots,\ t_N.
```

For fixed-step integration, the nominal step size is $h$. For adaptive RK4, $h$ is the initial step size and changes according to the estimated local error. In all solvers, a proposed step is shortened when necessary to avoid passing `t_end`.

### Primary test problem

The main test problem used throughout the project is

```math
x'(t)=x(t), \qquad x(0)=1.
```

Its exact solution is

```math
x(t)=e^t.
```

This problem is useful because the exact solution is known, allowing the numerical solution to be compared directly with the analytical one. It is also used for convergence experiments for both Euler and RK4.

### Additional test systems

The project also contains several other ODE systems:

- $x'(t)=2x(t)$, used to verify that the solvers work with a different growth rate.

**Time-dependent system:** $x'(t)=t$, $x(0)=1$, whose exact solution is

```math
x(t)=1+\frac{t^2}{2}.
```

This problem verifies correct handling of time-dependent right-hand sides.

**Two-dimensional harmonic oscillator:**

```math
\begin{cases}
q'(t)=v(t),\\
v'(t)=-q(t).
\end{cases}
```

with initial conditions

```math
q(0)=1, \qquad v(0)=0.
```

The exact solution is

```math
q(t)=\cos(t), \qquad v(t)=-\sin(t).
```

This system is used to verify that both fixed-step and adaptive RK4 handle vector-valued states and coupled ODEs.

**Decay system:** $x'(t)=-10x(t)$, $x(0)=1$, used for absolute stability experiments with Euler and RK4. The system is defined in `DecaySystem.h`.

Using several systems helps avoid testing the solver against only one specific form of $f(t,x)$.

---

## Numerical methods

### Forward Euler

The Forward Euler method evaluates the derivative at the beginning of each step:

```math
x_{n+1}=x_n+h f(t_n,x_n).
```

Here $h$ denotes the actual length of the step; the final step may be shorter than the nominal step size.

For the primary test problem $x'=x$, this becomes

```math
x_{n+1}=x_n+h x_n.
```

Under standard regularity assumptions, the method has first-order global convergence:

```math
E(h)\approx Ch.
```

### Classical RK4

The classical fourth-order Runge–Kutta method evaluates the right-hand side at four stages:

```math
\begin{aligned}
k_1 &= f(t_n,x_n),\\
k_2 &= f\left(t_n+\frac h2,\ x_n+\frac h2 k_1\right),\\
k_3 &= f\left(t_n+\frac h2,\ x_n+\frac h2 k_2\right),\\
k_4 &= f(t_n+h,\ x_n+h k_3).
\end{aligned}
```

The solution is then updated using

```math
x_{n+1}=x_n+\frac h6\left(k_1+2k_2+2k_3+k_4\right).
```

Here, too, $h$ is the actual length of the step. Under standard regularity assumptions and for sufficiently small steps, RK4 has fourth-order global convergence:

```math
E(h)\approx Ch^4.
```

Fixed-step RK4 uses the same solver interface as Euler, making the methods directly comparable on the same ODE systems. The four-stage calculation is implemented once in `rk4_step()` and reused by both RK4 solvers.

---

### Adaptive RK4 with step doubling

`AdaptiveRK4Solver` uses the classical RK4 step formula, but adapts the step size based on an estimate of the local error.

For each attempted step of length $h$, the solver computes:

- `x_full`: one RK4 step of length $h$;

- `x_half1`: one RK4 step of length $h/2$;

- `x_half2`: another RK4 step of length $h/2$, starting from `x_half1` at time $t+h/2$.

For sufficiently small steps, the estimate of the local error in the two-half-step approximation is

```math
e = \frac{\|x_{\mathrm{half2}}-x_{\mathrm{full}}\|_2}{15}.
```

The attempted step is accepted when $e \leq \mathrm{tol}$, where `tol` is a positive absolute local error tolerance. On acceptance, the solver advances time by the attempted step and stores `x_half2`. On rejection, the time and state remain unchanged and the step is retried with a smaller size. Rejected attempts are not stored in the trajectory.

The next proposed step size is calculated from the *actual attempted* step length:

```math
h_{\mathrm{new}} = s\,h_{\mathrm{used}}
\left(\frac{\mathrm{tol}}{e}\right)^{1/5},
\qquad s=0.9.
```

The multiplicative step-size factor is clamped to the range $[0.2, 5.0]$. When the error estimate is zero, the factor is set to $5.0$ instead of dividing by zero. The actual attempted step is also limited by the remaining integration interval.

The exponent $1/5$ follows from the leading-order local truncation error of classical RK4. The error control is based on an **absolute local estimate**, not a guarantee on the accumulated global error.

Each attempted adaptive step performs three RK4 steps, or **12 evaluations of `rhs()`**. A fixed RK4 step performs four. Rejected adaptive attempts also incur this cost.

---

## Verification and testing

Automated tests cover method-specific behavior as well as the reusable RK4 step and the adaptive controller.

The test suite contains **32 GoogleTest test cases** (14 Euler, 11 fixed-step RK4, 1 reusable RK4 step, and 6 adaptive RK4). All 32 passed in the latest reported run.

The tests cover:

- integration of the primary test problem;

- reaching the requested final time, including cases where floating-point rounding would otherwise add an extra step;

- different initial conditions and right-hand sides;

- time-dependent right-hand sides;

- numerical accuracy against known exact solutions;

- decreasing error with a smaller step size and observed convergence order;

- integration of a two-dimensional harmonic oscillator;

- rejection of invalid integration parameters;

- correct handling of a zero-length integration interval;

- adaptive rejection of a large initial step and increasing time at accepted points;

- zero-error step-size growth and a vector-valued adaptive oscillator test;

- invalid adaptive tolerances and inability to advance floating-point time;

- absolute stability experiments for Euler and RK4 using $x'=-10x$;

- comparison of absolute endpoint errors for two stable Euler step sizes;

- rejection of ODE right-hand-side outputs with dimensions inconsistent with the state vector.

### Convergence experiments

For a method with global error

```math
E(h)\approx Ch^p,
```

reducing the step size by a factor of two gives approximately

```math
\frac{E(h)}{E(h/2)}\approx 2^p.
```

The experimental order can therefore be estimated as

```math
p\approx\frac{\log(E(h)/E(h/2))}{\log 2}.
```

#### Euler

For the primary test problem $x'(t)=x(t)$, $x(0)=1$, the endpoint error was evaluated at $t=0.3$ for these nominal step sizes:

```text
h = 0.1
h = 0.05
h = 0.025
```

The measured absolute errors were approximately:

```text
h       E(h)
0.1     1.88588e-2
0.05    9.76317e-3
0.025   4.96998e-3
```

The corresponding experimental orders were approximately:

```text
0.1  → 0.05   : p ≈ 0.95
0.05 → 0.025  : p ≈ 0.97
```

The estimates approach the expected first-order behavior as the step size decreases.

#### RK4

For the same primary test problem, the endpoint error was evaluated at $t=0.3$ for:

```text
h = 0.2
h = 0.1
h = 0.05
h = 0.025
```

The measured absolute errors were approximately:

```text
h       E(h)
0.2     3.15174e-6
0.1     3.10513e-7
0.05    2.02313e-8
0.025   1.29105e-9
```

The corresponding experimental orders were approximately:

```text
0.2  → 0.1    : p ≈ 3.34
0.1  → 0.05   : p ≈ 3.94
0.05 → 0.025  : p ≈ 3.97
```

The first estimate is lower because the coarser step size is not yet fully in the asymptotic convergence regime. As the step size decreases, the measured order approaches the expected value of 4.

For $h=0.2$, the interval $[0,0.3]$ is not covered by an integer number of full steps, so the implementation uses a shortened final step. This is part of the solver's normal final-step handling.

The observed increase of these particular order estimates is a property of this experiment; it is not assumed to be a general requirement for every RK4 convergence experiment.

---

### Stability and stiff ODEs

#### Absolute stability

For the linear test equation

```math
x'(t)=\lambda x(t), \qquad \lambda<0,
```

the exact solution decays exponentially. When a one-step numerical method is applied with step size $h$, its amplification factor can be written as

```math
x_{n+1}=R(z)x_n, \qquad z=h\lambda.
```

The numerical solution decays asymptotically for this test equation when $|R(z)|<1$. This criterion concerns **absolute stability**, not the accuracy of the approximation.

**Forward Euler** has stability function

```math
R_{\mathrm{Euler}}(z)=1+z.
```

For real $\lambda<0$, the asymptotically stable step sizes satisfy

```math
0<h<\frac{2}{|\lambda|}.
```

**Classical RK4** has stability function

```math
R_{\mathrm{RK4}}(z)=1+z+\frac{z^2}{2}+\frac{z^3}{6}+\frac{z^4}{24}.
```

Its stability interval on the negative real axis is approximately $-2.785294<z<0$, giving

```math
0<h<\frac{2.785294}{|\lambda|}.
```

RK4 allows a larger stable step on this test equation, but a fixed RK4 step evaluates `rhs()` four times, compared with once for Euler.

#### Stability experiments

We used the test system $x'=-10x$, $x(0)=1$ (`DecaySystem.h`). The GoogleTest cases verify individual numerical states against $x_n=R(h\lambda)^n x_0$ for the constant-step experiments.

**Euler on $[0,2]$:**

| Nominal step $h$ | Amplification factor | Observed behavior |
|---:|---:|---|
| 0.10 | 0 | Becomes zero after the first step |
| 0.20 | -1 | Alternating signs with constant amplitude (stability boundary) |
| 0.25 | -1.5 | Alternating signs with growing amplitude |

**RK4 on $[0,3]$:**

| Nominal step $h$ | Amplification factor | Observed behavior |
|---:|---:|---|
| 0.25 | 0.6484375 | Stable decay |
| 0.30 | 1.375 | Unstable growth |

Both integration intervals are integer multiples of the corresponding nominal step sizes, so they do not require a substantial shortened final step.

#### Stability does not guarantee accuracy

We also compared two **absolutely stable** Euler step sizes on $[0,1]$. The exact endpoint value is $x(1)=e^{-10}\approx4.53999\times10^{-5}$.

| Nominal step $h$ | Numerical endpoint $x(1)$ | Absolute endpoint error |
|---:|---:|---:|
| 0.05 | $9.53674\times10^{-7}$ | $4.44463\times10^{-5}$ |
| 0.15 | Approximately $0$ | $4.53999\times10^{-5}$ |

At $h=0.15$, the final step is shortened to approximately $0.1$ to reach $t=1$; the near-zero endpoint reflects the resulting near-zero Euler amplification factor. Both calculations satisfy the absolute stability condition, but their endpoint errors are large compared with the exact value.

These observations do not by themselves establish a convergence order; that requires a step-refinement study.

#### Why stiffness matters

Stiff problems can force an explicit solver to use a much smaller step for **stability** than is needed to resolve the solution's slower, accuracy-relevant behavior. For example,

```math
\begin{cases}
x_1'=-x_1,\\
x_2'=-1000x_2
\end{cases}
```

contains a fast transient and a slower component. Explicit Euler requires $h<0.002$ for asymptotic stability of the full system, even after the fast component has almost decayed. Adaptive step-size control does not eliminate the stability restrictions of the underlying explicit RK4 method.

Implicit methods, such as backward Euler and BDF methods, can be more suitable for stiff problems because of their stability properties. However, they require additional computation per step, often including the solution of nonlinear or linear systems. **No implicit solver is implemented in this project.**

Selecting a method therefore requires considering **stability, accuracy, and computational cost** together.

---

### Adaptive RK4 accuracy and evaluation cost

For $x'(t)=x(t)$ with $x(0)=1$, integrated on $[0,1]$ with initial step $0.2$, the observed adaptive results were:

| Absolute tolerance | Accepted steps | Absolute endpoint error |
|---:|---:|---:|
| `1e-3` | 2 | `3.33360e-4` |
| `1e-6` | 5 | `3.85803e-6` |
| `1e-9` | 17 | `1.74269e-8` |

Tighter local tolerances increased the number of accepted steps and reduced the measured endpoint error in this experiment. The endpoint error may exceed `tol`, because `tol` controls an estimate of **local** rather than global error.

A separate exploratory comparison measured right-hand-side evaluations for the same equation and final time:

| Method | Step / tolerance | `rhs()` evaluations | Absolute endpoint error |
|---|---|---:|---:|
| Fixed RK4 | `h = 0.2` | 20 | `3.06919e-5` |
| Fixed RK4 | `h = 0.1` | 40 | `2.08432e-6` |
| Fixed RK4 | `h = 0.05` | 80 | `1.35803e-7` |
| Adaptive RK4 | `h_initial = 0.2`, `tol = 1e-6` | 60 | `3.85803e-6` |

In this short, smooth problem, fixed-step RK4 at $h=0.1$ achieved a smaller endpoint error with fewer `rhs()` evaluations than the adaptive solver. This does not imply that fixed steps are generally more efficient: step doubling has extra computational overhead, while adaptive stepping can be useful when solution behavior changes substantially over an interval.

The evaluation counts come from a temporary counting experiment, not a permanent regression test or a full runtime benchmark.

---

## Benchmarking and Profiling

This section documents performance experiments with the C++ ODE solvers. The experiments compare computational cost, examine the trade-off between runtime and accuracy, and use profiling evidence to evaluate a potential optimization. **The reported timings are measurements from one WSL2 environment, not general performance guarantees.**

### Environment and methodology

- **Environment:** Ubuntu under WSL2 (Linux kernel `6.18.33.2-microsoft-standard-WSL2`), GCC 15.2.0, CMake 4.2.3.
- **Test problem:** scalar exponential growth, `x' = x`, `x(0) = 1`, on `[0, 10]`. The exact endpoint is `x(10) = exp(10)`.
- **Benchmark executable:** `SolverBenchmark` (a separate CMake target), measured with `std::chrono::steady_clock`.
- **Timing procedure:** one warm-up call, followed by repeated complete `solve()` calls; elapsed time is divided by the number of repetitions. A checksum accumulates final-state values to make the computations observable. Solution diagnostics are evaluated outside the timed interval.
- **Build mode:** optimized CMake `Release` for runtime comparisons. An independent, instrumented build was used for GNU `gprof`; profiler measurements were **not** mixed with Release timings.
- **Work measured:** each `solve()` computes and returns the full `Trajectory`. Timings therefore include integration, trajectory storage, and associated allocation overhead—not merely arithmetic or `rhs()` execution.

Build and run the normal benchmark:

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release --target SolverBenchmark
./build-release/SolverBenchmark
```

The benchmark supports a configurable number of repetitions (default: 100). Five separate runs were collected for the fixed-step, equal-`h` comparison below; each run averaged 100 solver calls. Other timing rows in this section are illustrative measurements, not necessarily medians of equivalent runs.

### 1. Euler vs. RK4 at the same step size

Using `h = 0.01`, both fixed-step solvers take 1,000 steps over `[0, 10]`. Euler performs one right-hand-side (`rhs`) evaluation per step, whereas classical RK4 performs four.

| Metric | Euler | RK4 |
|---|---:|---:|
| Step size | 0.01 | 0.01 |
| Steps | 1,000 | 1,000 |
| RHS evaluations | 1,000 | 4,000 |
| Median solve time across five runs | **63.931 µs** | **183.115 µs** |

The ratio of the two medians is approximately **2.86**. RK4 costs more per fixed-size step, but it also provides much higher accuracy. Comparing only runtimes at identical `h` does **not** determine which solver is more efficient for an accuracy-constrained task.

### 2. Euler vs. RK4 at a required accuracy

We next required the **relative error in the final state** to satisfy:

```math
E_{\mathrm{rel}} = \frac{|x_{\mathrm{num}}(10)-e^{10}|}{e^{10}} \leq 10^{-3}.
```

For each fixed-step solver independently, the step-selection procedure started at `h = 1.0` and repeatedly halved `h` until the requirement was met. This selects the **first acceptable step from the tested sequence**, not the mathematically largest possible acceptable step. The exact endpoint solution is known for this test problem; this selection procedure is not a general-purpose error estimator for arbitrary ODEs.

| Metric | Euler | RK4 |
|---|---:|---:|
| Selected `h` | 0.0001220703125 | 0.25 |
| Steps | 81,920 | 40 |
| RHS evaluations | 81,920 | 160 |
| Relative endpoint error | 0.000610116 | 0.000264434 |
| Example time per `solve()` | 3,054.63 µs | 5.111 µs |

Both solvers meet the specified endpoint-error requirement. Their RHS evaluation counts differ by a factor of **512**. In the illustrated timing run, RK4 was approximately **598 times faster** than Euler; this ratio should not be interpreted as a statistically established speedup because runtime measurements varied across sessions.

The step-count comparison is unambiguous: for this smooth test problem, the higher-order RK4 method achieves the error target with far fewer steps. The measured runtimes are consistent with a large overall performance advantage, but its exact magnitude is not established by these exploratory timings.

### 3. Adaptive RK4: tolerance and computational work

The project's adaptive method estimates local **absolute** error through RK4 step doubling: one full step plus two half-steps, each involving four evaluations of `rhs`. Thus, each *attempted* step performs **12 RHS evaluations** in the current implementation. Rejected attempts also incur this cost, but do not add an accepted point to `Trajectory`.

The initial proposed step was `h = 1.0`; the following results were obtained for the same exponential-growth problem:

| Metric | Local tolerance `1e-3` | Local tolerance `1e-6` |
|---|---:|---:|
| Accepted steps | 30 | 122 |
| Rejected attempts | 5 | 1 |
| Total attempted steps | 35 | 123 |
| RHS evaluations | 420 | 1,476 |
| Observed relative endpoint error | 0.000641113 | 0.00000316721 |
| Example time per `solve()` | 11.147 µs | 39.865 µs |

RHS counts were collected using a diagnostic `CountingSystem` wrapper around `OdeSystem`, in **separate runs** from timing measurements. The counts support the reconstruction:

```math
N_{\mathrm{rejected}} = \frac{N_{\mathrm{rhs}}}{12} - N_{\mathrm{accepted}}.
```

In this experiment, tightening the tolerance increased computational work and reduced the *observed* global endpoint error. However, rejected attempts need not increase monotonically: here the stricter run produced **fewer** rejections. Critically, the adaptive solver's **local absolute tolerance is not a bound on global relative endpoint error**; the two should not be equated.

The fixed-step RK4 run above is faster than the `1e-3` adaptive run for this particular smooth problem. This does **not** establish that adaptive integration is generally inferior: it has different strengths when the appropriate step size varies significantly over the integration interval.

### 4. Profiling with GNU `gprof`

`perf` was not installed in the working WSL2 environment. GNU `gprof` (Binutils 2.46) was available and used for an initial function-level investigation.

A separate build was created with optimization, debug symbols, and profiling instrumentation:

```bash
cmake -S . -B build-profile \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="-O2 -g -pg" \
  -DCMAKE_EXE_LINKER_FLAGS="-pg"
cmake --build build-profile --target SolverBenchmark
./build-profile/SolverBenchmark
gprof ./build-profile/SolverBenchmark gmon.out > profile_euler.txt
```

To reproduce the Euler-only profile, configure `main()` to run only the Euler benchmark and pass `1000` repetitions to the benchmark function before rebuilding. The normal executable runs the fixed-step and adaptive experiments with the default 100 repetitions. The separate profiling configuration is achieved by temporarily selecting the Euler workload and increasing the repetition count; no dedicated profile target is defined in CMake.

For the longer **Euler-only** profiling workload (temporarily configured to use **1,000 benchmark repetitions**), `gprof` attributed approximately **1.21 s** of sampled self time, equivalent to roughly **121 samples** at a reported interval of 0.01 s. The main flat-profile entries were:

| Function | Share of sampled self time |
|---|---:|
| `EulerSolver::solve` | 41.32% |
| `std::vector<SolutionPoint>::_M_realloc_append` | 22.31% |
| `_init` | 21.49% |
| `main` | 9.09% |
| `ExponentialGrowth::rhs` | 5.79% |

The presence of `std::vector` reallocation-related work suggested that growing `Trajectory` might be costly. However, **these percentages belong to an instrumented binary**, are sensitive to sampling and attribution, and cannot be read as exact Release-mode bottleneck percentages. The large `_init` share is particularly difficult to interpret and was not treated as a verified optimization target. No independent allocation-count or peak-memory profile was collected.

### 5. An optimization hypothesis that did not hold

`EulerSolver::solve()` appends each point to `Trajectory` using `push_back()`. We tested preallocating the container with `std::vector::reserve()` when an estimate of the number of points was within a conservative limit. This leaves the numerical stepping and returned points unchanged; it reduces possible growth reallocations, but it does **not** preallocate dynamic storage inside each `Eigen::VectorXd`.

We compared ordinary **Release** builds using an A–B–A sequence, where A had no preallocation and B enabled it. Each stage contained three separate program runs; each run averaged **1,000 complete solves** of the 81,920-step Euler problem.

| Stage | Configuration | Median time per `solve()` |
|---|---|---:|
| A1 | Without `reserve()` | 3,284.30 µs |
| B | With `reserve()` | 4,596.87 µs |
| A2 | Without `reserve()` again | 3,027.07 µs |

The `reserve()` version was roughly **40% slower than A1** and **52% slower than A2**. Returning to the original implementation also returned performance to a similar range. All **30 GoogleTest tests** passed with the experimental change, and the recorded endpoint values, step count, and error were unchanged.

**Decision:** the preallocation change was **not retained**. These A–B–A results provide evidence of a repeatable regression for the tested setup, but do **not** establish its exact cause or imply that `reserve()` is generally harmful. The discrepancy between a reallocation-heavy `gprof` profile and slower Release measurements underlines why proposed optimizations must be validated empirically.

### Conclusions and limitations

- **Cost depends on the comparison criterion.** At equal step size, RK4 takes longer than Euler; at a fixed endpoint-error target on this problem, RK4 takes far fewer steps and is dramatically cheaper overall.
- **Accepted steps alone understate adaptive work.** Rejected attempts and repeated stage evaluations matter; instrumented RHS counting provides a useful algorithmic metric independently of timing noise.
- **Profiling yields hypotheses, not proof of speedup.** The tested `reserve()` optimization preserved correctness but slowed this workload, and was therefore rejected.
- **Representativeness is limited.** The task is scalar and smooth; WSL2 scheduling and CPU state affect timings; results may differ for larger state dimensions, expensive `rhs()` implementations, other systems, compilers, and hardware. Most timing comparisons were exploratory, not rigorously controlled statistical studies.

Further profiling of dynamic Eigen allocations, trajectory storage, and higher-dimensional systems has not yet been performed.

---

## Building

### Requirements

- CMake **3.16 or newer**.
- A compatible C++ compiler and build tool (the project enables `/W4` for MSVC or `-Wall -Wextra -Wpedantic` for other compilers).
- Network access on the first configuration so CMake `FetchContent` can download **Eigen 3.4.0** and **GoogleTest 1.14.0**.

**C++ standard:** the project explicitly requires **C++17** through `CMAKE_CXX_STANDARD 17`, `CMAKE_CXX_STANDARD_REQUIRED ON`, and `CMAKE_CXX_EXTENSIONS OFF`.

### Configure and build

Run these commands from the repository root. First, configure the project:

```bash
cmake -S . -B build-release \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=OFF
```

`BUILD_TESTING=OFF` disables Eigen's dependency tests in this configuration, while the project's own GoogleTest cases remain registered through gtest_discover_tests().

Then build:

```bash
cmake --build build-release --target ODESolverTests
```

The CMake configuration defines four executable targets: `main`, `ODESolverTests`, `Eigen_test`, and `SolverBenchmark`. The performance executable can be built separately with `cmake --build build-release --target SolverBenchmark`.

---

## Running tests

Run the project's ODE tests (excluding tests registered by the Eigen dependency):

```bash
ctest --test-dir build-release --output-on-failure
```

The test executable can also be run directly:

```bash
./build-release/ODESolverTests
```

To run a specific GoogleTest test:

```bash
./build-release/ODESolverTests --gtest_filter=RK4SolverTest.SolvesDoubleGrowth
```


### Continuous Integration

The project uses GitHub Actions for automated building and testing.

The CI workflow is defined in `.github/workflows/ci.yml` and is triggered by `push` and `pull_request` events.

The workflow runs on an Ubuntu runner and performs the following steps:

1. Configures a Release build using CMake with `BUILD_TESTING=OFF` to prevent Eigen's dependency tests from being registered.
2. Builds the `ODESolverTests` executable.
3. Runs the project's registered tests using CTest with `--output-on-failure`.

The current test suite contains **32 GoogleTest cases**. All 32 tests have passed successfully in GitHub Actions.

The workflow has been verified on `push`. The `pull_request` trigger is configured but has not been independently tested.

---

## Current limitations

The implementation has a deliberately limited scope. It supports:

- scalar and vector-valued ODE systems through `Eigen::VectorXd`;

- fixed nominal step sizes with explicit Euler and classical RK4;

- adaptive classical RK4 using step doubling and an absolute local error tolerance;

- forward integration with a shortened final step;

- automated verification with GoogleTest.

Current limitations include:

- Only forward integration is supported (`t_end >= t0`, `h > 0`).

- The entire computed trajectory is stored in memory.

- Adaptive RK4 currently uses only a scalar absolute local tolerance; relative and component-wise scaled tolerances are not implemented.

- Stiff ODE methods, event detection, and backward integration are not implemented.

- RHS output dimensions are checked during integration, but state-value finiteness and other numerical edge cases are not comprehensively validated.

- Time-step advancement is checked and a runtime error is raised if a proposed step cannot advance the floating-point time. Extreme floating-point scales, very small tolerances, and overflow or underflow in step-size control are not comprehensively handled.

- A production-level safeguard against excessive rejected attempts and comprehensive validation of error-controller intermediates are not implemented.

- A standalone benchmark and an initial function-level profiling study have been implemented, but comprehensive benchmarking across systems, state dimensions, and hardware has not been completed.

- API documentation is under development.

These features are intentionally outside the current implementation scope.

---

## Development direction

The project is being developed incrementally, with emphasis on:

- numerical correctness;

- reproducible verification;

- clear solver interfaces;

- maintainable C++ code;

- automated testing;

- progressively stronger software-engineering practices.

The Euler, fixed-step RK4, and adaptive RK4 implementations form the numerical foundation for later work on solver robustness, accuracy controls, and scientific-software engineering.
