# Dump of a p3-higher-dimensions-2 run store for the Python oracle O33. No statistics here.
# julia --project=verify analysis-d136-export.jl <store dir> <panel.toml> <out dir>
using HDF5, TOML, SHA

const ROOT = ["cell", "arms", "method", "kind", "frame", "integrator", "step_time", "horizon",
    "precision", "status", "failure_reasons", "hist_lo", "hist_hi", "hist_bins", "thresholds",
    "transient_cap", "transient_factor"]
const ORB = ["flags", "class_label", "params", "ic", "n_star", "n_f", "unstable_count", "g_min"]

attrdict(obj, names) = Dict{String,Any}(n => read(attributes(obj)[n]) for n in names if haskey(attributes(obj), n))

function put!(bin, arrays, name, ds)
    a = read(ds)
    T = eltype(a) <: Integer ? Int64 : Float64
    b = convert(Array{T}, a)
    d = Dict{String,Any}("offset" => position(bin), "shape" => collect(size(b)), "int" => T == Int64)
    for n in ("columns", "threshold")
        haskey(attributes(ds), n) && (d[n] = read(attributes(ds)[n]))
    end
    write(bin, vec(b))  # column major; Python reshapes with order F
    arrays[name] = d
end

function main(store, panel, out)
    mkpath(out)
    chunks = Any[]
    open(joinpath(out, "data.bin"), "w") do bin
        for f in sort(filter(endswith(".h5"), readdir(store)))
            path = joinpath(store, f)
            c = Dict{String,Any}("file" => f, "sha256" => bytes2hex(open(sha256, path)))
            orbits = Any[]
            h5open(path) do h
                merge!(c, attrdict(h, ROOT))
                for name in (haskey(h, "orbits") ? keys(h["orbits"]) : String[])
                    o = h["orbits"][name]
                    arrays = Dict{String,Any}()
                    d = attrdict(o, ORB)
                    d["id"] = parse(Int, name)
                    haskey(o, "t") && put!(bin, arrays, "t", o["t"])
                    for g in ("lyap", "cost")
                        haskey(o, g) || continue
                        for n in keys(o[g]); put!(bin, arrays, "$g/$n", o[g][n]); end
                    end
                    haskey(o, "diagnostics") && haskey(o["diagnostics"], "pair") &&
                        put!(bin, arrays, "pair", o["diagnostics/pair"])
                    for g in ("indicators", "estimators")
                        haskey(o, g) || continue
                        for id in keys(o[g]), n in ("series", "theta_summary", "theta_hist", "lambda_fwd")
                            haskey(o[g][id], n) && put!(bin, arrays, "$n/$id", o[g][id][n])
                        end
                    end
                    d["arrays"] = arrays
                    push!(orbits, d)
                end
            end
            c["orbit"] = orbits
            push!(chunks, c)
        end
    end
    open(io -> TOML.print(io, Dict("chunk" => chunks)), joinpath(out, "index.toml"), "w")
    cp(panel, joinpath(out, "panel.toml"); force = true)
    println("chunks ", length(chunks))
end

main(ARGS...)
