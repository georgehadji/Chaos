# Amendment D168 (code audit): `advance_to` of the extended-space method follows the rules of the table methods.
@testset "D168 advance_to of TaoExtended refuses decreasing counts and compensated sums" begin
    m, flow, z = TaoExtended(Float64, 20.0), HenonHeilesFlow(), extend_state(SVector(0.0, 0.1, 0.3, 0.0))
    @test_throws ArgumentError advance_to(m, flow, z, 0.01, [100, 50])
    @test_throws ArgumentError advance_to(m, flow, z, 0.01, [10]; compensated = true)
    @test advance_to(m, flow, z, 0.01, [10, 10, 25]) == [advance_n(m, flow, z, 0.01, n) for n in (10, 10, 25)]
end
