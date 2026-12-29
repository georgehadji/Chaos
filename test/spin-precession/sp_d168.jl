# Amendment D168 (code audit): a non-finite spin state propagates as NaN; `sincos` threw a DomainError.
@testset "D168 non-finite spin states" begin
    f = SpinPrecession(Float64, la2004_orbit(Float64); moon = true)
    for z in (SVector(Inf, 0.0, 0.0, 0.0), SVector(NaN, 0.0, 0.0, 0.0), SVector(1e200, 0.0, 1e200, 0.0))
        @test !all(isfinite, Chaoslab.Systems.kick(f, z, 1000.0))
        @test !all(isfinite, Chaoslab.Systems.kick_jacobian(f, z, 1000.0))
    end
end
