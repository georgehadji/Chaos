# Amendment D168 (code audit): orbits run on all threads with the serial results and failure rule; frames of any matrix type.
@testset "D168 propagate_cqr: frames, threads, first failing orbit" begin
    flow, im = cq_hh()
    cq, z = cq_cqr(im, flow; order = 4), cq_orbit_C()
    xs = [z .* (1 + j / 1000) for j in 1:9]
    Q0 = [initial_deviations(168, j, Val(4), Val(4), Float64) for j in eachindex(xs)]
    a = propagate_cqr(cq, xs, 200; k = 4, seed = 1, Q0 = Q0)
    b = propagate_cqr(cq, xs, 200; k = 4, seed = 1, Q0 = Matrix.(Q0))
    @test a.x == b.x && a.W == b.W && isequal(a.finals, b.finals)
    @test all(j -> a.x[j] == propagate_cqr_orbit(cq, xs[j], Q0[j], 200)[1], eachindex(xs))
    bad = [j in (3, 7) ? SVector(NaN, 0.0, 0.0, 0.0) : xs[j] for j in eachindex(xs)]
    e = try
        propagate_cqr(cq, bad, 200; k = 4, seed = 1)
    catch err
        err
    end
    @test e isa NumericalHealthError && e.orbit == 3
end
