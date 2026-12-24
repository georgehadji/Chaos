using BenchmarkTools, Chaoslab, StableRNGs

const SUITE = BenchmarkGroup()

for N in (10^3, 10^4), k in (1, 5)
    s = rand(StableRNG(20261012), N)
    SUITE["wolf_exponent N=$N k=$k"] = @benchmarkable wolf_exponent($s, $k; tau = 1, evolve = 1, w = 9, dmin = 0, dmax = 0.05)
end
