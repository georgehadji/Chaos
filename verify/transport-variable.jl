# Study p5, choice of the transport variable (D174): J = w read once per pass of the saddle. Does its mean square change grow linearly with the passes?
#   julia -t 8 --project verify/transport-variable.jl
using Chaoslab, StaticArrays, Printf, Random, Statistics
const M = PEFRL(Float64)
wof(z) = z[3]^2 / 2 - 2cos(z[1] / 2)^2
function run(om, ep, u, n, K)
    f = ForcedPendulum(om, ep); A = 2pi * ep * om^2 / sinh(pi * om / 2); h = 2pi / om / 64; rng = Xoshiro(7)
    out = fill(NaN, K, n); tm = fill(NaN, K, n); starts = [(rand(rng, (1, -1)), 2pi * rand(rng)) for _ in 1:n]
    Threads.@threads for i in 1:n
        b, ph = starts[i]; w0 = b * u * om * A                              # start at the saddle side: q = pi (rotation) or p = 0 (libration)
        z = w0 > 0 ? SVector(-pi + 0.0, ph, sqrt(2w0), 0.0) : SVector(-2acos(sqrt(-w0 / 2)), ph, 0.0, 0.0)
        k = 0; t = 0
        while k < K && t < 64 * 60 * K
            y = advance(M, f, z, h); t += 1
            if t > 4 && (floor((y[1] + pi) / 2pi) != floor((z[1] + pi) / 2pi) || y[3] * z[3] < 0)
                k += 1; out[k, i] = wof(y) - w0; tm[k, i] = t * h
            end
            z = SVector(y[1], mod(y[2], 2pi), y[3], y[4])
        end
    end
    @printf("omega %.1f eps %.2f A %.2e start |w| = %.2f omega A, unfinished %d\n", om, ep, A, u, count(isnan, out[K, :]))
    for k in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512); k <= K || continue
        d = filter(!isnan, out[k, :]) .^ 2
        @printf("  %4d passes  <dw^2>/(n A^2/2) %.3f +- %.3f   max |w|/(omega A) %.2f\n", k, mean(d) / (k * A^2 / 2), std(d) / sqrt(length(d)) / (k * A^2 / 2), maximum(abs, filter(!isnan, out[k, :])) / (om * A))
    end
end
for (om, ep, u) in ((3.0, 0.1, 0.1), (5.0, 0.1, 0.1), (8.0, 0.1, 0.1), (12.0, 0.1, 0.1)); run(om, ep, u, 1500, 512); end
