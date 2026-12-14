"""
    JulixOptim

Linear, quadratic and nonlinear programs in Julia, solved by the Paperboat optimization toolkit's own code (OSQP
1.0.0; NLopt 2.11.0, SLSQP unless asked) as `optimization.wasm`, the module simplicial-toolkit-optimization builds and releases, run in Wasmtime with the
station engine's config. So Julix and Simplicial give the same answers to the same problem.

    quadprog(H, f; A, b, Aeq, beq, lb, ub, x0, options...)   min ½xᵀHx + fᵀx
    linprog(f; A, b, Aeq, beq, lb, ub, options...)           min fᵀx
    fmincon(fun, x0; A, b, Aeq, beq, lb, ub, nonlcon, options...)  min fun(x), fun an expression in x(1), x(2)…
    quadprog(file), linprog(file), fmincon(file)             a toolkit problem file (*.qp.json, *.lp.json, *.nlp.json)

subject to `A*x ≤ b`, `Aeq*x = beq` and `lb ≤ x ≤ ub` (MATLAB's names). `options`: `eps_abs`, `eps_rel`,
`max_iter`, `polish` and `display` ("off", "final" or "iter"); fmincon's: `algorithm`, `tol`, `max_iter`,
`display`. Each returns a [`Result`](@ref).
"""
module JulixOptim

using Artifacts
using JSON

export quadprog, linprog, fmincon, Result

include("wasm.jl")

"""The solve's `x`, `objective`, `status` (OSQP's: "solved", "primal infeasible", …; fmincon's: "solved", "max iter",
"infeasible", …), `iterations` (fmincon's: objective evaluations) and `solve_time` (seconds, inside the module)."""
struct Result
    x::Vector{Float64}
    objective::Float64
    status::String
    iterations::Int
    solve_time::Float64
end

Base.show(io::IO, r::Result) =
    print(io, "Result(", r.status, ", objective = ", r.objective, ", x = ", r.x, ", ", r.iterations, " iterations)")

# The module's ABI: 1 solves LP and QP, 2 adds NLP (fmincon). Either loads; fmincon needs 2.
const ABIS = (1, 2)
const NLP_ABI = 2
const EXPORTS = ["_initialize", "pb_opt_abi", "pb_opt_alloc", "pb_opt_free", "pb_opt_solve", "pb_opt_result_size"]
const INSTANCE = Ref{Any}(nothing)
const LOCK = ReentrantLock()

libwasmtime() = begin
    root = artifact"wasmtime"
    dir = joinpath(root, only(filter(d -> isdir(joinpath(root, d)), readdir(root))))
    Sys.iswindows() ? joinpath(dir, "lib", "wasmtime.dll") :
    Sys.isapple() ? joinpath(dir, "lib", "libwasmtime.dylib") : joinpath(dir, "lib", "libwasmtime.so")
end

"""The module's path: the released one (Artifacts.toml), or `ENV["JULIXOPTIM_MODULE"]` to try a build of the
toolkit's `wasm/build.sh` before it is released."""
module_path() = haskey(ENV, "JULIXOPTIM_MODULE") ? ENV["JULIXOPTIM_MODULE"] : joinpath(artifact"optimization_wasm", "optimization.wasm")

function instance()
    INSTANCE[] === nothing || return INSTANCE[]
    it = instantiate(libwasmtime(), read(module_path()), EXPORTS)
    call(it, "_initialize"; results=0)  # a reactor: its constructors
    abi = call(it, "pb_opt_abi")
    abi in ABIS || error("optimization.wasm has ABI $abi, JulixOptim needs one of $(join(ABIS, ", "))")
    INSTANCE[] = (it, abi)
end

"""The loaded module's ABI."""
abi() = lock(() -> instance()[2], LOCK)

function solve(kind::Integer, problem::AbstractString)
    text = lock(LOCK) do
        it, abi = instance()
        kind == 2 && abi < NLP_ABI &&
            error("fmincon needs optimization.wasm with ABI $NLP_ABI (NLP); this one has ABI $abi: LP and QP only")
        bytes = codeunits(problem)
        ptr = call(it, "pb_opt_alloc", length(bytes))
        try  # the problem's memory goes on every path: a trap too, in the one shared instance
            GC.@preserve bytes unsafe_copyto!(memory_base(it) + ptr, pointer(bytes), length(bytes))
            out = call(it, "pb_opt_solve", kind, ptr, length(bytes))
            size = call(it, "pb_opt_result_size")
            unsafe_string(memory_base(it) + out, size)
        finally
            call(it, "pb_opt_free", ptr; results=0)
        end
    end
    result_of(text)
end

# A number of the result: the module writes NaN and ±Inf as null (JSON has neither), so null is NaN here.
number(v) = v === nothing ? NaN : Float64(v)

"""The module's result JSON as a [`Result`](@ref), or the error it says as an `ArgumentError`."""
function result_of(text::AbstractString)
    r = JSON.parse(text)
    haskey(r, "error") && throw(ArgumentError(r["error"]))
    Result(number.(r["x"]), number(r["objective"]), r["status"], round(Int, number(r["iterations"])), number(r["solve_time"]))
end

# A bound that is ±Inf is null in the toolkit's JSON; a right-hand side that is, OSQP's infinity.
bounds(v) = v === nothing ? nothing : [isinf(x) ? nothing : Float64(x) for x in v]
rhs(v) = v === nothing ? nothing : [isinf(x) ? copysign(1e30, x) : Float64(x) for x in v]
rows(M) = M === nothing ? nothing : [Float64.(collect(r)) for r in eachrow(M)]

function problem_json(; H=nothing, f, A=nothing, b=nothing, Aeq=nothing, beq=nothing, lb=nothing, ub=nothing,
                      x0=nothing, options...)
    doc = Dict{String,Any}("f" => Float64.(f))
    H === nothing || (doc["H"] = rows(H))
    A === nothing || (doc["A"] = rows(A); doc["b"] = rhs(b))
    Aeq === nothing || (doc["Aeq"] = rows(Aeq); doc["beq"] = rhs(beq))
    lb === nothing || (doc["lb"] = bounds(lb))
    ub === nothing || (doc["ub"] = bounds(ub))
    x0 === nothing || (doc["x0"] = Float64.(x0))
    isempty(options) || (doc["options"] = Dict{String,Any}(String(k) => v for (k, v) in options))
    JSON.json(doc)
end

"""
    quadprog(H, f; A, b, Aeq, beq, lb, ub, x0, options...) -> Result
    quadprog(file) -> Result

Minimise `½xᵀHx + fᵀx` subject to `A*x ≤ b`, `Aeq*x = beq`, `lb ≤ x ≤ ub`. `H` is symmetric (its upper triangle is
read). `x0` warm-starts the solve. From a file: the toolkit's QP problem JSON (`*.qp.json`).
"""
quadprog(H::AbstractMatrix, f::AbstractVector; kw...) = solve(1, problem_json(; H, f, kw...))
quadprog(file::AbstractString) = solve(1, read(file, String))

"""
    linprog(f; A, b, Aeq, beq, lb, ub, options...) -> Result
    linprog(file) -> Result

Minimise `fᵀx` subject to `A*x ≤ b`, `Aeq*x = beq`, `lb ≤ x ≤ ub`. From a file: the toolkit's LP problem JSON
(`*.lp.json`).
"""
linprog(f::AbstractVector; kw...) = solve(0, problem_json(; f, kw...))
linprog(file::AbstractString) = solve(0, read(file, String))

# An expression or a list of them, as the toolkit's JSON has it.
expressions(v) = v isa AbstractString ? [String(v)] : String[String(e) for e in v]

function nonlcon_json(nonlcon)
    nonlcon === nothing && return nothing
    get_(k) = nonlcon isa AbstractDict ? get(nonlcon, k, get(nonlcon, String(k), nothing)) :
              hasproperty(nonlcon, k) ? getproperty(nonlcon, k) : nothing
    doc = Dict{String,Any}()
    for k in (:c, :ceq)
        v = get_(k)
        v === nothing || (doc[String(k)] = expressions(v))
    end
    doc
end

function nlp_json(fun::AbstractString, x0; A=nothing, b=nothing, Aeq=nothing, beq=nothing, lb=nothing, ub=nothing,
                  nonlcon=nothing, options...)
    doc = Dict{String,Any}("fun" => String(fun), "x0" => Float64.(x0))
    A === nothing || (doc["A"] = rows(A); doc["b"] = rhs(b))
    Aeq === nothing || (doc["Aeq"] = rows(Aeq); doc["beq"] = rhs(beq))
    lb === nothing || (doc["lb"] = bounds(lb))
    ub === nothing || (doc["ub"] = bounds(ub))
    c = nonlcon_json(nonlcon)
    c === nothing || (doc["nonlcon"] = c)
    # the toolkit's display is "off" unless given, as quadprog's and linprog's
    doc["options"] = Dict{String,Any}("display" => "off", (String(k) => v for (k, v) in options)...)
    JSON.json(doc)
end

"""
    fmincon(fun, x0; A, b, Aeq, beq, lb, ub, nonlcon, options...) -> Result
    fmincon(file) -> Result

Minimise `fun(x)` from `x0` subject to `A*x ≤ b`, `Aeq*x = beq`, `lb ≤ x ≤ ub` and `nonlcon`'s `c(x) ≤ 0` and
`ceq(x) = 0` (MATLAB's names). `fun` and each of `c` and `ceq` are expressions in `x(1)`, `x(2)`… in the toolkit's
expression language (`^`, `exp`, `sin`, …), which the module evaluates: `nonlcon = (c = ["x(1)^2 + x(2)^2 - 1"],)`.
Options: `algorithm` (NLopt's: "slsqp" unless given, "cobyla", "mma", …), `tol` (1e-7), `max_iter` (500 objective
evaluations) and `display`. From a file: the toolkit's NLP problem JSON (`*.nlp.json`), which Simplicial's nlp block
reads. Needs optimization.wasm with ABI 2.
"""
fmincon(fun::AbstractString, x0::AbstractVector; kw...) = solve(2, nlp_json(fun, x0; kw...))
fmincon(file::AbstractString) = solve(2, read(file, String))
fmincon(fun::Function, args...; kw...) = throw(ArgumentError(
    "fmincon takes its objective as an expression in x(1), x(2)…, such as \"x(1)^2 + x(2)^2\": the module evaluates it"))

end  # module
