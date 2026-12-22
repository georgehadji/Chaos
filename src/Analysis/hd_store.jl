# Study p3-higher-dimensions-2 (Amendment D136): the store reader of E90. `read_chunk` of Experiments does not return the `estimators` group, so the files are read here.

_hd_attrs(obj) = Dict{String, Any}(k => Experiments.HDF5.read_attribute(obj, k) for k in keys(Experiments.HDF5.attributes(obj)))

function _hd_item(o, key, ch)
    H5 = Experiments.HDF5
    lyap, series, columns = nothing, nothing, String[]
    tables, diagnostics, thresholds = Dict{String, Array}(), Dict{String, Vector{Float64}}(), Dict{String, Float64}()
    haskey(o, "lyap") && (lyap = read(o["lyap"][key.name]))
    if haskey(o, "diagnostics")
        for d in keys(o["diagnostics"])
            x = o["diagnostics"][d]
            diagnostics[d] = read(x)
            thresholds[d] = Float64(H5.read_attribute(x, "threshold"))
        end
    end
    for grp in ("indicators", "estimators")
        haskey(o, grp) || continue
        t = o[grp][key.name]
        if haskey(t, "series")
            series = read(t["series"])
            columns = H5.read_attribute(t["series"], "columns")
        end
        for k in ("lambda_fwd", "theta_hist", "theta_summary")
            haskey(t, k) && (tables[k] = read(t[k]))
        end
    end
    return (key = key, t = read(o["t"]), lyap = lyap, series = series, columns = columns, tables = tables, diagnostics = diagnostics, thresholds = thresholds,
            state = haskey(o, "state") ? read(o["state"]) : nothing, attrs = _hd_attrs(o), chunk = ch)
end

"The items of one chunk file in orbit order; `chunk` holds its root attributes."
function hd_chunk_items(file::AbstractString)
    return Experiments.HDF5.h5open(String(file), "r") do h
        ch = _hd_attrs(h)
        g = h["orbits"]::Experiments.HDF5.Group
        cell = String(first(split(ch["cell"], ':')))
        map(sort!([parse(Int, k) for k in keys(g)])) do id
            key = (cell = cell, orbit = id, name = String(ch["method"]), frame = String(get(ch, "frame", "")), integrator = String(get(ch, "integrator", "")),
                   precision = String(ch["precision"]), horizon = ch["horizon"])
            _hd_item(g[string(id)], key, ch)
        end
    end
end

_hd_key_text(k) = "orbit $(k.orbit), $(k.name), frame $(k.frame), integrator $(isempty(k.integrator) ? "-" : k.integrator), $(k.precision), horizon $(k.horizon), cell $(k.cell)"

"Index of items by identity (E90); two items with one identity refuse."
function hd_index(items)
    idx = Dict{Any, eltype(items)}()
    for it in items
        haskey(idx, it.key) && _fail("item stored twice: $(_hd_key_text(it.key))")
        idx[it.key] = it
    end
    return idx
end
