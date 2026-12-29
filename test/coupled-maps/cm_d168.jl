# Amendment D168 (code audit): a state of the wrong length is refused by every allocating form of the chains.
@testset "D168 chain state length" begin
    c = StandardMapChain(2, 1.0, 0.1)
    w = WrappedStandardMapChain(2, 1.0, 0.1)
    for f in (forward, inverse), n in (3, 5, 6)
        @test_throws DimensionMismatch f(c, collect(1.0:n))      # n = 6 returned two uninitialised entries
        @test_throws DimensionMismatch f(w, collect(1.0:(n + 4)))
    end
    for f in (tangent, inverse_tangent)
        @test_throws DimensionMismatch f(c, SVector(1.0, 2.0, 3.0, 4.0, 5.0))
    end
    z = [1.0, 2.0, 3.0, 4.0]
    @test forward(c, z) == forward(c, SVector{4}(z)) && inverse(c, z) == inverse(c, SVector{4}(z))
end
