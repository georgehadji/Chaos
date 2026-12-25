"""
    TimeSeries

Methods that read a scalar series and no tangent map: delay vectors, nearest neighbours, false nearest neighbours,
largest Lyapunov exponent (Wolf; Rosenstein; Kantz).
"""
module TimeSeries

using ..Foundation

export delay_vectors, nearest_neighbours, false_neighbours, wolf_exponent, rosenstein_curve, curve_slope,
       kantz_curve

include("embedding.jl")
include("wolf.jl")
include("rosenstein.jl")
include("kantz.jl")

end
