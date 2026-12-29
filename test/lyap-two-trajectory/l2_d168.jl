# Amendment D168 (code audit): a device lost in the probe falls back to the CPU like one lost in a chunk.
struct l2_LostProbe <: l2_F.AbstractDevice end
l2_F.probe(::l2_LostProbe, ::Type) = throw(l2_FakeLost())
@testset "D168 device lost in the probe" begin
    sys, x0 = StandardMap(1.0), [SVector(1.0, 2.0), SVector(0.5, 0.1)]
    run(b) = propagate_shadow(sys, x0, 100; d0 = 1e-8, seed = 1, tau = 1, backend = b)
    l2_with_device(l2_LostProbe()) do
        r = run(:auto)
        @test r.provenance.backend === :cpu && r.provenance.backend_fallback_reason == "device lost"
        @test l2_F.DEVICE[] isa l2_F.NoDevice && isequal(r.finals, run(:cpu).finals)
    end
end
