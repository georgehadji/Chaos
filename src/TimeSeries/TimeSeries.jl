"""
    TimeSeries

Methods that read a scalar series and no tangent map: delay vectors, nearest neighbours, false nearest neighbours,
largest Lyapunov exponent (Wolf).
"""
module TimeSeries

using ..Foundation

export delay_vectors, nearest_neighbours, false_neighbours, wolf_exponent

include("embedding.jl")
include("wolf.jl")

end
