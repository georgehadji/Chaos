# Amendment D168 (code audit): a non-finite frame is never reported as a good factorisation.
@testset "D168 non-finite input" begin
    for alg in (HouseholderQR(), GivensQR()), v in (NaN, Inf, -Inf), i in 1:4, j in 1:2
        W = setindex(SMatrix{4, 2}(1.0, 2.0, 3.0, 4.0, 4.0, 3.0, -2.0, 1.0), v, LinearIndices((4, 2))[i, j])
        @test Chaoslab.Lyapunov.orthonormalize(alg, W)[4] != QR_OK
    end
end
