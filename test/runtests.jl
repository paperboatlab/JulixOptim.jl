using JulixOptim
using Test

const P = joinpath(@__DIR__, "problems")

# The toolkit's problem files with its own results: what its wasm/check.py gives for the released module (v0.3.0). Its
# CI requires the native toolkit to give the same, digit for digit for QP and LP, and the NLPs within 1e-9 (the C
# library's pow, exp… differ natively); Simplicial's optimization plugin gives the NLPs' bits too.
const RESULTS = [
    (quadprog, "beam.qp.json", "solved", [0.75, 0.25], -1.125, 50),
    (quadprog, "portfolio.qp.json", "solved", [0.26315789473684204, 0.5906432748538012, 0.14619883040935686],
     -0.030233918128654957, 50),
    (linprog, "plan.lp.json", "solved", [2.999999999999999, 2.000000000000001], -13.0, 400),
    (fmincon, "design.nlp.json", "solved", [0.999831848360283, 1.0001681516397354], 0.9996637532704771, 64),
    (fmincon, "exp-constrained.nlp.json", "solved", [-9.547405032435861, 1.047405032435812],
     0.023550379472547785, 12),
    (fmincon, "hs071.nlp.json", "solved",
     [1.0000000000000435, 4.742996061942787, 3.8211546690750606, 1.3794076387475138], 17.014017245574333, 6),
    (fmincon, "infeasible.nlp.json", "infeasible", [1.0, 1.0], 2.0, 14),
    (fmincon, "linear-bounds.nlp.json", "solved", [1.999999999999974, 5.748820190339377e-14], 2.000000000000282, 3),
    (fmincon, "rosenbrock-circle.nlp.json", "solved", [0.7864151541513414, 0.6176983125891718],
     0.04567480871289223, 12),
    (fmincon, "rosenbrock-cobyla.nlp.json", "solved", [0.7864152310644441, 0.617698214632977],
     0.04567480872297221, 605),
]

@testset "JulixOptim" begin
    @testset "$(row[2]) gives the toolkit's result, digit for digit" for row in RESULTS
        solve, file, status, x, objective, iterations = row
        r = solve(joinpath(P, file))
        @test r.status == status
        @test r.x == x
        @test r.objective == objective
        @test r.iterations == iterations
    end

    @testset "every problem file has its result" begin
        @test sort(readdir(P)) == sort([row[2] for row in RESULTS])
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
        @test_throws ArgumentError fmincon(x -> x[1]^2, [1.0])
        @test quadprog(joinpath(P, "beam.qp.json")).x == [0.75, 0.25]
    end

    @testset "a result without a finite number reads it as NaN" begin
        r = JulixOptim.result_of("""{"status":"solved inaccurate","x":[null,1.5],"objective":null,"iterations":3.0,"solve_time":0.0}""")
        @test isnan(r.x[1]) && r.x[2] == 1.5
        @test isnan(r.objective)
        @test r.status == "solved inaccurate"
        @test_throws ArgumentError JulixOptim.result_of("""{"error":"problem: x"}""")
    end

    @testset "fmincon: Julia values, the same bits as the file" begin
        r = fmincon("exp(x(1))*(4*x(1)^2 + 2*x(2)^2 + 4*x(1)*x(2) + 2*x(2) + 1)", [-1, 1];
                    nonlcon=(c=["1.5 + x(1)*x(2) - x(1) - x(2)", "-x(1)*x(2) - 10"],))
        @test r.x == [-9.547405032435861, 1.047405032435812]
        @test r.iterations == 12
        r = fmincon("x(1)*x(4)*(x(1) + x(2) + x(3)) + x(3)", [1, 5, 5, 1]; lb=fill(1, 4), ub=fill(5, 4),
                    nonlcon=Dict("c" => "25 - x(1)*x(2)*x(3)*x(4)", "ceq" => "x(1)^2 + x(2)^2 + x(3)^2 + x(4)^2 - 40"))
        @test r.x == [1.0000000000000435, 4.742996061942787, 3.8211546690750606, 1.3794076387475138]
        r = fmincon("(x(1) - 3)^2 + (x(2) + 1)^2 + x(1)*x(2)", [0.5, 0.5]; A=[1.0 2; -1 1], b=[2.0, 1],
                    lb=[0, 0], ub=[2, 2])
        @test r.x == [1.999999999999974, 5.748820190339377e-14]
        r = fmincon("(x(1) - 1)^2 + (x(2) - 2)^2", [0.5, 1.5]; Aeq=[1.0 1], beq=[2.0], lb=[0, 0], ub=[2, 2],
                    nonlcon=(c="x(1)^2 + x(2)^2 - 2",))
        @test r.x == [0.999831848360283, 1.0001681516397354]
    end

    @testset "fmincon: another algorithm, and max_iter in evaluations of the objective" begin
        circle = (c=["x(1)^2 + x(2)^2 - 1"],)
        valley = "100*(x(2) - x(1)^2)^2 + (1 - x(1))^2"
        r = fmincon(valley, [0, 0]; nonlcon=circle, algorithm="cobyla", max_iter=2000)
        @test r.status == "solved"
        @test r.x == [0.7864152310644441, 0.617698214632977]
        @test r.iterations == 605
        r = fmincon(valley, [0, 0]; nonlcon=circle, algorithm="cobyla", max_iter=20)
        @test r.status == "max iter"
        @test r.iterations == 20
        @test_throws ArgumentError fmincon("x(1)^2", [1.0]; algorithm="no such solver")
        @test_throws ArgumentError fmincon("x(1)^2", [1.0]; algorithm="ipopt")  # in a C++ station only
        @test_throws ArgumentError fmincon("x(3)^2", [1.0])
        @test fmincon("x(1)^2", [1.0]).x[1] ≈ 0 atol = 1e-6
    end

    @testset "concurrent calls take turns" begin
        rs = fetch.([Threads.@spawn linprog(joinpath(P, "plan.lp.json")) for _ in 1:8])
        @test all(r -> r.x == [2.999999999999999, 2.000000000000001], rs)
    end
end
