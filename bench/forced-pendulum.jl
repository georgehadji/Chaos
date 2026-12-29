using BenchmarkTools, Chaoslab, StaticArrays

const SUITE = BenchmarkGroup()

# Forced pendulum (F7): one step, one tangent step, one period map and its Jacobian at 100 steps per period, in binary64.
let f = ForcedPendulum(3.0, 0.2), z = SVector(0.5, 0.3, 0.3, 0.0), W = one(SMatrix{4, 4, Float64}), s = SVector(0.5, 0.3, 0.0, 0.0)
    for (name, m) in (("PEFRL", PEFRL(Float64)), ("KahanLi8", KahanLi(Float64, 8)))
        P = PeriodMap(m, f, 0.3, 100)
        SUITE["step", name] = @benchmarkable advance($m, $f, $z, 0.02)
        SUITE["tangent step", name] = @benchmarkable tangent_advance($m, $f, $z, $W, 0.02)
        SUITE["period map", name] = @benchmarkable forward($P, $s)
        SUITE["period Jacobian", name] = @benchmarkable tangent($P, $s)
    end
end
