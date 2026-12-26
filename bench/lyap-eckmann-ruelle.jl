using BenchmarkTools, Chaoslab, StableRNGs

const SUITE = BenchmarkGroup()

for N in (10^3, 10^4), k in (1, 5)
    s = rand(StableRNG(20261012), N)
    SUITE["eckmann_ruelle_spectrum N=$N k=$k"] = @benchmarkable eckmann_ruelle_spectrum($s, $k; tau = 1, w = 9, neighbours = $(k + 4), ntasks = 1)
end
