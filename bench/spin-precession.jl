# spin-precession bench: one PEFRL step of the spin flow on a table and on the series of La2004.
using BenchmarkTools, Chaoslab, StaticArrays
const knots = [orbit_elements(la2004_orbit(Float64), 1000.0j) for j in 0:2000]
for (name, orbit) in (("table", TabulatedOrbit(0.0, 1000.0, knots)), ("series", la2004_orbit(Float64)))
    f = SpinPrecession(Float64, orbit; moon = true); z = spin_start(f, 0.4, 0.0, 0.0)
    println(name, ": ", @benchmark advance_n($(PEFRL(Float64)), $f, $z, 1000.0, 1000))
end
