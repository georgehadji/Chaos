using BenchmarkTools, Chaoslab, StableRNGs

const SUITE = BenchmarkGroup()

for N in (10^3, 10^4), k in (1, 5)
    s = rand(StableRNG(20261012), N)
    SUITE["kantz_curve N=$N k=$k"] = @benchmarkable kantz_curve($s, $k; tau = 1, w = 9, n = 20, radius = 0.1, min_neighbours = 1, ntasks = 1)
end
