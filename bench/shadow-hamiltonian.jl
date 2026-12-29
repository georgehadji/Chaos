using BenchmarkTools, Chaoslab, StaticArrays

const SUITE = BenchmarkGroup()

# Modified Hamiltonian on the forced pendulum (F7), binary64: coefficients of a method, one value, 100 steps with the deviation, one step on the effective system.
let f = ForcedPendulum(3.0, 0.2), z = SVector(0.5, 0.3, 0.3, 0.0), m = Leapfrog(Float64, :KDK)
    S = ModifiedHamiltonian(m, f, 0.02); g = effective_flow(m, f, 0.02)
    SUITE["coefficients", "leapfrog"] = @benchmarkable shadow_coefficients($m)
    SUITE["coefficients", "SABAC10"] = @benchmarkable shadow_coefficients($(SABAC(Float64, 10)))
    SUITE["energy"] = @benchmarkable hamiltonian($f, $z)
    SUITE["modified energy"] = @benchmarkable modified_hamiltonian($S, $z)
    SUITE["deviation, 100 steps"] = @benchmarkable energy_deviation($S, $z, 100)
    SUITE["step"] = @benchmarkable advance($m, $f, $z, 0.02)
    SUITE["step, effective system"] = @benchmarkable advance($m, $g, $z, 0.02)
end
