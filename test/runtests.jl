using JulixOptim
using Test

const P = joinpath(@__DIR__, "problems")

# The expected results are the toolkit's own: simplicial-toolkit-optimization's CI requires optimization.wasm and the
# native toolkit to give these, digit for digit, on the same problems (wasm/check.py, paperboat_optimization_abi).
@testset "JulixOptim" begin
    @testset "a QP file, as Simplicial's qp block reads it" begin
        r = quadprog(joinpath(P, "beam.qp.json"))
        @test r.status == "solved"
        @test r.x == [0.75, 0.25]
        @test r.objective == -1.125
        @test r.iterations == 50
    end

    @testset "an LP file" begin
        r = linprog(joinpath(P, "plan.lp.json"))
        @test r.status == "solved"
        @test r.x == [2.999999999999999, 2.000000000000001]
        @test r.objective == -13.0
        @test r.iterations == 400
    end

    @testset "Julia values: the same problem, the same bits" begin
        r = quadprog([2.0 0; 0 2], [-2.0, -1]; Aeq=[1.0 1], beq=[1.0], lb=[0, 0], ub=[1, 1])
        @test r.x == quadprog(joinpath(P, "beam.qp.json")).x
        r = linprog([-3.0, -2]; A=[2.0 1; 1 2; 1 1], b=[8.0, 8, 5], lb=[0, 0])
        @test r.x == [2.999999999999999, 2.000000000000001]
        @test r.iterations == 400
        r = quadprog([0.10 0.02 0.04; 0.02 0.08 0.01; 0.04 0.01 0.12], [-0.05, -0.06, -0.04];
                     Aeq=[1.0 1 1], beq=[1.0], lb=zeros(3), ub=fill(0.6, 3))
        @test r.x == [0.26315789473684204, 0.5906432748538012, 0.14619883040935686]
        @test r.objective == -0.030233918128654957
    end

    @testset "infinite bounds, a warm start, options" begin
        r = quadprog([4.0 1; 1 2], [1.0, 1]; A=[1.0 1], b=[1.0], lb=[0, -Inf], ub=[Inf, 0.7], x0=[0.3, 0.3],
                     eps_abs=1e-8, eps_rel=1e-8)
        @test r.status == "solved"
        @test r.x ≈ [0.0, -0.5] atol = 1e-12
        @test r.objective ≈ -0.25
        r = linprog([1.0, 1]; A=[1.0 1; -1 -1], b=[1.0, -3])
        @test r.status == "primal infeasible"
    end

    @testset "what doesn't fit is said, and the module keeps working" begin
        @test_throws ArgumentError quadprog([1.0 0; 0 1], [1.0])
        @test_throws ErrorException fmincon("x(1)^2", [1.0])
        @test quadprog(joinpath(P, "beam.qp.json")).x == [0.75, 0.25]
    end

    @testset "a result without a finite number reads it as NaN" begin
        r = JulixOptim.result_of("""{"status":"solved inaccurate","x":[null,1.5],"objective":null,"iterations":3.0,"solve_time":0.0}""")
        @test isnan(r.x[1]) && r.x[2] == 1.5
        @test isnan(r.objective)
        @test r.status == "solved inaccurate"
        @test_throws ArgumentError JulixOptim.result_of("""{"error":"problem: x"}""")
    end

    @testset "concurrent calls take turns" begin
        rs = fetch.([Threads.@spawn linprog(joinpath(P, "plan.lp.json")) for _ in 1:8])
        @test all(r -> r.x == [2.999999999999999, 2.000000000000001], rs)
    end
end
