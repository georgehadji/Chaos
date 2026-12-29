# Amendment D168 (step and tangent in one call): criteria D168a to D168c. Spec: tangent-core-spec.md, "Amendment D168".
# RED: UndefVarError for tangent_forward (D168a) and MethodError for the map without tangent and forward (D168b). Seeds: TC_SEED + 16800 + sub.

const TC168_SEED = TC_SEED + 16800

# A map that has only the shared form: the stream must not ask for tangent and forward separately.
struct Tc168Shared{M} <: Chaoslab.Systems.AbstractMap
    map::M
end
Chaoslab.Systems.dimension(s::Tc168Shared) = dimension(s.map)
@testset "D168 the name exists" begin
    Chaoslab.Systems.tangent_forward(s::Tc168Shared, z::SVector) = (tangent(s.map, z), forward(s.map, z))
    @test isdefined(Chaoslab, :tangent_forward)
end

function tc168_systems(::Type{T}) where {T}
    hh, fp = HenonHeilesFlow(), ForcedPendulum(T(1), exact(T, "0.1"))
    tau, z = exact(T, "0.05"), SVector{4, T}(T(1) / 8, T(1) / 4, T(3) / 8, T(1) / 16)
    maps = Any[(StandardMap(exact(T, "0.9")), SVector{2, T}(1, T(1) / 2)),
               (WrappedStandardMap(exact(T, "6.5")), torus_state(SVector{2, T}(1, T(1) / 2))),
               (FroeschleMap(exact(T, "0.5"), exact(T, "0.1"), exact(T, "0.01")), z),
               (StandardMapChain(2, exact(T, "0.5"), exact(T, "0.1")), z),
               (StandardMapChain(4, exact(T, "0.5"), exact(T, "-0.1"); boundary = :ring), vcat(z, z .+ 1)),
               (IntegratorMap(Gauss(T, 2), hh, tau), z),
               (IntegratorMap(TaoExtended(T, T(1)), TaoNonseparable(), tau), z)]
    for m in (Leapfrog(T), PEFRL(T), SABAC(T, 2))
        push!(maps, (IntegratorMap(m, hh, tau), z), (IntegratorMap(m, fp, tau), z))
        push!(maps, (PeriodMap(m, fp, T(1) / 2, 7), SVector{4, T}(1, T(1) / 2, 0, 0)))
    end
    f, c = WrappedFroeschleMap(exact(T, "0.5"), exact(T, "0.1"), exact(T, "0.01")), WrappedStandardMapChain(3, exact(T, "6.5"), exact(T, "0.1"))   # f: the default
    push!(maps, (f, torus_state(f, z)), (c, torus_state(c, SVector{6, T}(1, 2, 3, 0, T(1) / 2, 1))))
    return maps
end

@testset "D168a the pair equals tangent and forward" begin
    rng = StableRNG(TC168_SEED + 1)
    for T in (Float64, Double64, BigFloat), (sys, z0) in tc168_systems(T)
        z = z0
        for _ in 1:20
            M, zn = tangent_forward(sys, z)
            @test isequal(M, tangent(sys, z)) && typeof(M) == typeof(tangent(sys, z))
            @test isequal(zn, forward(sys, z)) && typeof(zn) == typeof(forward(sys, z))
            z = zn
        end
    end
    maps = (StandardMap(0.9), WrappedStandardMap(0.9), FroeschleMap(0.5, 0.1, 0.01), WrappedFroeschleMap(0.5, 0.1, 0.01))
    for sys in maps, s in (1.0, 1e3, 1e8, 1e300), _ in 1:500
        z = sys isa WrappedStandardMap ? torus_state(s * rand(rng, SVector{2, Float64})) :
            sys isa WrappedFroeschleMap ? torus_state(sys, s * rand(rng, SVector{4, Float64})) : s * (rand(rng, SVector{dimension(sys), Float64}) .- 0.5)
        @test isequal(tangent_forward(sys, z), (tangent(sys, z), forward(sys, z)))
    end
    for sys in maps, bad in (NaN, Inf, -Inf), i in 1:dimension(sys)   # non-finite in, non-finite out, no DomainError
        n = sys isa WrappedStandardMap ? 4 : sys isa WrappedFroeschleMap ? 8 : dimension(sys)
        z = SVector(ntuple(j -> j == i ? bad : 0.5, n))
        @test isequal(tangent_forward(sys, z), (tangent(sys, z), forward(sys, z)))
    end
end

@testset "D168b the stream uses the pair" begin
    for (sys, z) in tc168_systems(Float64)
        k = 2
        W0 = initial_deviations(TC168_SEED + 2, 1, Val(dimension(sys)), Val(k), Float64)
        x, W, _ = propagate_orbit(Tc168Shared(sys), z, W0, 50, 5, ())
        y, V = z, W0
        for _ in 1:50
            V = Chaoslab.Foundation.fused_product(tangent(sys, y), V)
            y = forward(sys, y)
        end
        @test isequal(x, y) && isequal(W, V)
        @test isequal(propagate_orbit(sys, z, W0, 50, 5, ())[1:2], (x, W))
        r = propagate(sys, [z], 50; k, W0 = [W0], seed = 1)
        @test isequal(r.x[1], y) && isequal(r.W[1], V)
    end
end

@testset "D168c no allocation" begin
    f(sys, z, W, n) = @allocated propagate_orbit(sys, z, W, n, 1, ())
    for (sys, z) in tc168_systems(Float64)
        sys isa IntegratorMap && sys.method isa Gauss && continue   # its tangent solves the stage equations with LAPACK, which allocates
        W = initial_deviations(1, 1, Val(dimension(sys)), Val(2), Float64)
        f(sys, z, W, 10)
        @test f(sys, z, W, 200) == f(sys, z, W, 10)
    end
end

# ------------------------------------------------------------------ faults found by the code audit
@testset "D168d a frame of the wrong shape is refused" begin
    x0 = [SVector(1.0, 2.0)]
    for W in ([1.0 2.0 3.0 4.0], [1.0 2.0; 3.0 4.0; 5.0 6.0], [1.0; 2.0;;])
        @test_throws DimensionMismatch propagate(StandardMap(1.0), x0, 1; k = 2, seed = 1, W0 = [W])
    end
    W = [1.0 2.0; 3.0 4.0]
    @test propagate(StandardMap(1.0), x0, 1; k = 2, seed = 1, W0 = [W]).W == propagate(StandardMap(1.0), x0, 1; k = 2, seed = 1, W0 = [SMatrix{2, 2}(W)]).W
end

struct Tc168Lost <: tc_F.AbstractDevice
    at::Symbol
end
tc_F.probe(d::Tc168Lost, ::Type) = d.at === :probe ? throw(tc_FakeLost()) : (loadable = true, functional = true, device = "FakeGPU", compiles = true, gpu_faster = true)
tc_F.gpu_step_ns(::Tc168Lost, ::Type) = throw(tc_FakeLost())
@testset "D168e a device lost before the first chunk" begin
    run(b) = propagate(StandardMap(1.0), [SVector(1.0, 2.0)], 50; k = 2, seed = 1, backend = b)
    for at in (:probe, :plan)
        tc_with_device(Tc168Lost(at)) do
            r = run(:auto)
            @test r.provenance.backend === :cpu && r.provenance.backend_fallback_reason == "device lost"
            @test tc_F.DEVICE[] isa tc_F.NoDevice && r.W == run(:cpu).W
        end
    end
end
