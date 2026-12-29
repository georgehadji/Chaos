# Added at stage 04: the findings of the independent review (04-verify/output/forced-pendulum-verification.md).
@testset "stage 04: one orbit from forward and from tangent_forward" begin
    f = ForcedPendulum(3.0, 0.2)
    # methods that start and end a step with a kick: merged kicks would change last bits
    for m in (Leapfrog(Float64, :KDK), Leapfrog(Float64), SBAB(Float64, 2), SBABC(Float64, 2), PEFRL(Float64), Ruth3(Float64))
        P = PeriodMap(m, f, 0.3, 40); s = fp_section(3.1, 0.0)
        for _ in 1:20
            J, t = tangent_forward(P, s)
            @test t === forward(P, s) && J === tangent(P, s)
            r = inverse(P, t); @test abs(fp_lift(r) - fp_lift(s)) <= 1e-11 && abs(r[2] - s[2]) <= 1e-11
            s = t
        end
    end
end

@testset "stage 04: arguments of the period map" begin
    f = ForcedPendulum(3.0, 0.2); m = PEFRL(Float64); P = PeriodMap(m, f, 0.3, 40)
    for phi0 in (7.0, -7.0, 1e17, Inf)
        @test_throws ArgumentError PeriodMap(m, f, phi0, 40)
    end
    @test PeriodMap(m, f, 2pi, 40).phi0 == 2pi && PeriodMap(m, f, -2pi, 40).phi0 == -2pi
    @test_throws ArgumentError PeriodMap(PEFRL(Float32), ForcedPendulum(3.0f0, 0.2f0), 1e40, 40)         # finite, but not in the element type
    for omega in (1e308, 1e-310)
        @test_throws ArgumentError PeriodMap(m, ForcedPendulum(omega, 0.2), 0.3, 40)                      # step 0 or infinite
    end
    # a state of another element type is refused, not converted
    for s in (SVector(1, 0, 0, 0), SVector(0.5f0, 0.3f0, 0.0f0, 0.0f0)), g in (forward, inverse, tangent, inverse_tangent)
        @test_throws MethodError g(P, s)
    end
end

@testset "stage 04: a start has the element type of the flow" begin
    z, status = energy_start(ForcedPendulum(Double64(3), Double64(1) / 5), 0.1, 0.5, 0.3)
    @test status === :ok && z isa SVector{4, Double64}
end
