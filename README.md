> [!NOTE]
> Versions before 1.0.0 are pre-release software and may change.

# JulixOptim.jl

Linear and quadratic programs in Julia, solved by the [Paperboat](https://github.com/paperboatlab/paperboat)
optimization toolkit's own code. The toolkit's QP and LP solves (OSQP 1.0.0) are built as a WebAssembly module,
`optimization.wasm`, which JulixOptim runs in Wasmtime with the same engine settings as a Paperboat station. So
Julix and Simplicial give the same answers to the same problem
([paperboat#260](https://github.com/paperboatlab/paperboat/issues/260)).

```julia
using JulixOptim

# min ½xᵀHx + fᵀx  s.t.  A x ≤ b, Aeq x = beq, lb ≤ x ≤ ub   (MATLAB's names)
r = quadprog([2.0 0; 0 2], [-2.0, -1]; Aeq=[1.0 1], beq=[1.0], lb=[0, 0], ub=[1, 1])
r.x          # [0.75, 0.25]
r.status     # "solved"

linprog([-3.0, -2]; A=[2.0 1; 1 2; 1 1], b=[8.0, 8, 5], lb=[0, 0])

# a problem file, as Simplicial's qp and lp blocks read it
quadprog("beam.qp.json")
```

- `quadprog(H, f; A, b, Aeq, beq, lb, ub, x0, options...)` and `linprog(f; A, b, Aeq, beq, lb, ub, options...)`.
  A bound of `±Inf` is no bound. `x0` warm-starts a QP.
- Options: `eps_abs`, `eps_rel` (1e-5), `max_iter` (4000), `polish` (true), `display` (`"off"`, `"final"` or `"iter"`,
  OSQP's table).
- Each returns a `Result`: `x`, `objective`, `status` (OSQP's), `iterations`, `solve_time`.
- `quadprog(file)`, `linprog(file)`: the toolkit's problem JSON (`*.qp.json`, `*.lp.json`).
- `fmincon` isn't in this version. The toolkit's nonlinear solver (Ipopt) doesn't build for WebAssembly, and its
  replacement is still being chosen.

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

The expected results in `test/runtests.jl` are the toolkit's: its CI requires the module and the native build to give
them, digit for digit.

## Licence

GNU General Public License version 3 (see [LICENSE](LICENSE)), as the optimization toolkit whose code it runs.
