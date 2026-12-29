# Amendment D168 (code audit): a frame that starts along the contracting direction.
@testset "D168 contracting first direction" begin
    s, W0 = LinearSymplecticMap(SMatrix{2, 2}(0.5, 0.0, 0.0, 2.0)), SMatrix{2, 2}(1.0, 0.0, 0.0, 1.0)
    for N in (10, 200, 300, 1000, 100_000)            # the squares of the old form overflow from N = 256 on
        r = propagate(s, [SVector(1.0, 0.0)], N; k = 2, tau = 1, seed = 1, reducers = (SVDSpectrum(),), W0 = [W0]).finals[1][1]
        @test collect(r.lambda) ≈ [log(2.0), -log(2.0)] rtol = 1e-12
    end
end
