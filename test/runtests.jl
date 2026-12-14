using JSON
using JulixOptim
using Test

const P = joinpath(@__DIR__, "problems")

# The expected results are the toolkit's own: simplicial-toolkit-optimization's CI requires optimization.wasm and the
# native toolkit to give these, digit for digit for QP and LP, and the NLPs within 1e-9 (the C library's pow, exp…
# differ natively); the module and Simplicial's optimization plugin give the NLPs' bits too.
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

    # NLP (simplicial-toolkit-optimization#19): optimization.wasm's ABI 2. The released module (Artifacts.toml) has ABI 1 until the toolkit's next
    # release; CI's "module" job builds ABI 2 from the toolkit and runs these with JULIXOPTIM_MODULE.
    if JulixOptim.abi() >= 2
        @testset "fmincon: an NLP file, as Simplicial's nlp block reads it" begin
            r = fmincon(joinpath(P, "exp-constrained.nlp.json"))
            @test r.status == "solved"
            @test r.x == [-9.547405032435861, 1.047405032435812]
            @test r.objective == 0.023550379472547785
            @test r.iterations == 12
            r = fmincon(joinpath(P, "hs071.nlp.json"))
            @test r.x == [1.0000000000000435, 4.742996061942787, 3.8211546690750606, 1.3794076387475138]
            @test r.objective == 17.014017245574333
            @test fmincon(joinpath(P, "infeasible.nlp.json")).status == "infeasible"
        end

        @testset "fmincon: Julia values, the same bits as the file" begin
            r = fmincon("exp(x(1))*(4*x(1)^2 + 2*x(2)^2 + 4*x(1)*x(2) + 2*x(2) + 1)", [-1, 1];
                        nonlcon=(c=["1.5 + x(1)*x(2) - x(1) - x(2)", "-x(1)*x(2) - 10"],))
            @test r.x == [-9.547405032435861, 1.047405032435812]
            r = fmincon("x(1)*x(4)*(x(1) + x(2) + x(3)) + x(3)", [1, 5, 5, 1]; lb=fill(1, 4), ub=fill(5, 4),
                        nonlcon=Dict("c" => "25 - x(1)*x(2)*x(3)*x(4)", "ceq" => "x(1)^2 + x(2)^2 + x(3)^2 + x(4)^2 - 40"))
            @test r.x == fmincon(joinpath(P, "hs071.nlp.json")).x
            r = fmincon("(x(1) - 3)^2 + (x(2) + 1)^2 + x(1)*x(2)", [0.5, 0.5]; A=[1.0 2; -1 1], b=[2.0, 1],
                        lb=[0, 0], ub=[2, 2])
            @test r.x == [1.999999999999974, 5.748820190339377e-14]
            @test r.objective == 2.000000000000282
            r = fmincon("(x(1) - 1)^2 + (x(2) - 2)^2", [0.5, 1.5]; Aeq=[1.0 1], beq=[2.0], lb=[0, 0], ub=[2, 2],
                        nonlcon=(c="x(1)^2 + x(2)^2 - 2",))
            @test r.x == [0.999831848360283, 1.0001681516397354]
            @test r.iterations == 64
        end

        @testset "fmincon: another algorithm, and options" begin
            r = fmincon("100*(x(2) - x(1)^2)^2 + (1 - x(1))^2", [0, 0]; nonlcon=(c=["x(1)^2 + x(2)^2 - 1"],),
                        algorithm="cobyla", max_iter=2000)
            @test r.status == "solved"
            @test r.x == [0.7864152310644441, 0.617698214632977]
            @test r.iterations == 605
            r = fmincon("100*(x(2) - x(1)^2)^2 + (1 - x(1))^2", [0, 0]; nonlcon=(c=["x(1)^2 + x(2)^2 - 1"],),
                        algorithm="cobyla", max_iter=20)
            @test r.status == "max iter"
            @test r.iterations == 20
            @test_throws ArgumentError fmincon("x(1)^2", [1.0]; algorithm="no such solver")
            @test_throws ArgumentError fmincon("x(3)^2", [1.0])
            @test fmincon("x(1)^2", [1.0]).x[1] ≈ 0 atol = 1e-6
        end

        # The toolkit's own results for the same files (its wasm/check.py, in CI): the same bits
        if haskey(ENV, "JULIXOPTIM_TOOLKIT_NLP")
            @testset "fmincon gives the toolkit's results" begin
                files = sort(filter(f -> endswith(f, ".nlp.json"), readdir(P; join=true)))
                lines = readlines(ENV["JULIXOPTIM_TOOLKIT_NLP"])
                @test length(lines) == length(files)
                for (file, line) in zip(files, lines)
                    want = JSON.parse(line)
                    r = fmincon(file)
                    @test r.status == want["status"]
                    @test r.x == Float64.(want["x"])
                    @test r.objective == Float64(want["objective"])
                    @test r.iterations == want["iterations"]
                end
            end
        end
    else
        @testset "fmincon says it needs ABI 2" begin
            @test_throws ErrorException fmincon("x(1)^2", [1.0])
            @test quadprog(joinpath(P, "beam.qp.json")).x == [0.75, 0.25]
        end
    end

    @testset "concurrent calls take turns" begin
        rs = fetch.([Threads.@spawn linprog(joinpath(P, "plan.lp.json")) for _ in 1:8])
        @test all(r -> r.x == [2.999999999999999, 2.000000000000001], rs)
    end
end
