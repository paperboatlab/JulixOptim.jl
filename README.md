> [!NOTE]
> Versions before 1.0.0 are pre-release software and may change.

# JulixOptim.jl

Linear, quadratic and nonlinear programs in Julia, solved by the
[Paperboat](https://github.com/paperboatlab/paperboat) optimization toolkit's own code. The toolkit's solves (OSQP
1.0.0 for LP and QP, NLopt 2.11.0 for nonlinear problems) are built as a WebAssembly module, `optimization.wasm`,
which JulixOptim runs in Wasmtime with the same engine settings as a Paperboat station. So Julix and Simplicial give
the same answers to the same problem
([paperboat#260](https://github.com/paperboatlab/paperboat/issues/260)).

```julia
using JulixOptim

# min ½xᵀHx + fᵀx  s.t.  A x ≤ b, Aeq x = beq, lb ≤ x ≤ ub   (MATLAB's names)
r = quadprog([2.0 0; 0 2], [-2.0, -1]; Aeq=[1.0 1], beq=[1.0], lb=[0, 0], ub=[1, 1])
r.x          # [0.75, 0.25]
r.status     # "solved"

linprog([-3.0, -2]; A=[2.0 1; 1 2; 1 1], b=[8.0, 8, 5], lb=[0, 0])

# min fun(x), also with nonlcon's c(x) ≤ 0 and ceq(x) = 0: expressions in x(1), x(2)…
r = fmincon("exp(x(1))*(4*x(1)^2 + 2*x(2)^2 + 4*x(1)*x(2) + 2*x(2) + 1)", [-1, 1];
            nonlcon=(c=["1.5 + x(1)*x(2) - x(1) - x(2)", "-x(1)*x(2) - 10"],))
r.x          # ≈ [-9.5474, 1.0474]
r.iterations # 12

# a problem file, as Simplicial's qp, lp and nlp blocks read it
quadprog("beam.qp.json")
```

- `quadprog(H, f; A, b, Aeq, beq, lb, ub, x0, options...)`, `linprog(f; A, b, Aeq, beq, lb, ub, options...)` and
  `fmincon(fun, x0; A, b, Aeq, beq, lb, ub, nonlcon, options...)`. A bound of `±Inf` is no bound. `x0` warm-starts a
  QP, and a nonlinear problem starts from it.
- Options of `quadprog` and `linprog`: `eps_abs`, `eps_rel` (1e-5), `max_iter` (4000), `polish` (true).
- Options of `fmincon`:
  - `algorithm` picks NLopt's method, `"slsqp"` when none is given. `"cobyla"` uses no derivatives; other names are
    `"mma"`, `"isres"` or NLopt's own (`"LD_SLSQP"`). Equality constraints need `"slsqp"`, `"cobyla"` or `"isres"`.
    `"ipopt"` needs a C++ station.
  - `max_iter` (500) is the most evaluations of the objective, not steps of the method.
  - `tol` (1e-7).
- `display`, for all three: `"off"` (the default), `"final"` or `"iter"`, the solver's table.
- Each returns a `Result`: `x`, `objective`, `status`, `iterations`, `solve_time`. The `iterations` of an `fmincon`
  count evaluations of the objective, as its `max_iter` does.
- `quadprog(file)`, `linprog(file)`, `fmincon(file)`: the toolkit's problem JSON (`*.qp.json`, `*.lp.json`,
  `*.nlp.json`).

In Paperboat, JulixOptim comes with the `optimization` package (`paperboat package install optimization`), which
also adds the toolkit to Simplicial and its examples.

## How it works

`Artifacts.toml` pins two things by hash:

- `optimization_wasm`: `optimization.wasm` from a
  [simplicial-toolkit-optimization](https://github.com/paperboatlab/simplicial-toolkit-optimization) release. Its
  `wasm/` builds the module in Paperboat's build image (pinned by digest, offline), so it is the same bytes on every
  machine. Its CI checks that the module gives the native toolkit's results.
- `wasmtime`: Wasmtime's C API, 48.0.11 (the version paperboat-station runs), from Wasmtime's own releases, for Linux
  and macOS on x86_64 and aarch64.

`src/wasm.jl` calls Wasmtime's C API with the station engine's config: no relaxed SIMD and no threads, exceptions on.
`ENV["JULIXOPTIM_MODULE"]` names another `optimization.wasm` (a build of the toolkit's `wasm/build.sh`) to try it
before it is released.

## Development

```sh
julia --project -e 'using Pkg; Pkg.test()'
```

The expected results in `test/runtests.jl` are those of the toolkit's released module, digit for digit. The toolkit's
CI requires its native build to give the same: digit for digit for LP and QP, and within 1e-9 for a nonlinear problem,
whose `exp`, `^`… are the C library's.

## Licence

GNU General Public License version 3 (see [LICENSE](LICENSE)), as the optimization toolkit whose code it runs.
