using BenchmarkTools, Chaoslab, StableRNGs

const SUITE = BenchmarkGroup()

for N in (10^3, 10^4), k in (1, 6)
    s = rand(StableRNG(20261012), N)
    SUITE["nearest_neighbours N=$N k=$k, 1 task"] = @benchmarkable nearest_neighbours($s, $k; tau = 1, w = 0, ntasks = 1)
end
SUITE["false_neighbours N=10^4 kmax=6, 1 task"] = @benchmarkable false_neighbours($(rand(StableRNG(20261012), 10^4));
    tau = 1, w = 0, kmax = 6, r_tol = 15, a_tol = 2, p = 0.01, ntasks = 1)
