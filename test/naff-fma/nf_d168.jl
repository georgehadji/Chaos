# Amendment D168 (code audit): BigFloat samples outside the Float64 range, and an empty series.
@testset "D168 samples outside the Float64 range" begin
    N, nu = 64, big"0.1234"
    z = [cis(2 * big(pi) * nu * j) for j in 0:(N - 1)]
    ref = window_frequency(z).nu
    for e in (2000, -2000)
        @test window_frequency(z .* big(2.0)^e).nu == ref
    end
end
@testset "D168 frequency_map needs a plane" begin
    @test_throws ArgumentError frequency_map(Vector{ComplexF64}[], 16)
end
