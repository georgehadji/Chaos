"""
    TimeSeries

Methods that read a scalar series and no tangent map: delay vectors, nearest neighbours, false nearest neighbours,
largest Lyapunov exponent (Wolf; Rosenstein; Kantz), exponents from local linear fits (Eckmann and Ruelle).
"""
module TimeSeries

using ..Foundation
using LinearAlgebra

export delay_vectors, nearest_neighbours, false_neighbours, wolf_exponent, rosenstein_curve, curve_slope,
       kantz_curve, eckmann_ruelle_spectrum

include("embedding.jl")
include("wolf.jl")
include("rosenstein.jl")
include("kantz.jl")
include("eckmann_ruelle.jl")

end
