using BenchmarkTools, Chaoslab, StableRNGs

const SUITE = BenchmarkGroup()

for N in (10^3, 10^4), k in (1, 5)
    s = rand(StableRNG(20261012), N)
    SUITE["rosenstein_curve N=$N k=$k"] = @benchmarkable rosenstein_curve($s, $k; tau = 1, w = 9, n = 20, ntasks = 1)
end
