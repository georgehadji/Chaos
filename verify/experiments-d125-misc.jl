# Sections STORE (O35), HASH (O30), SRC (D125u), DOCS (D125v) of experiments-d125.jl.
using HDF5_jll

# ---- O35: an independent reader of the chunk files: HDF5.jl (not the module's read_chunk) and h5dump of HDF5_jll
function h5walk!(acc, g, path)
    for nm in keys(g)
        obj = g[nm]; p = isempty(path) ? nm : path * "/" * nm
        at = Dict{String, Any}(a => read_attribute(obj, a) for a in keys(attributes(obj)))
        if obj isa HDF5.Dataset
            acc[p] = (kind = :ds, shape = size(obj), T = eltype(obj), attrs = at)
        else
            acc[p] = (kind = :grp, shape = (), T = Nothing, attrs = at); h5walk!(acc, obj, p)
        end
    end
end
function h5dump_parse(file)
    out = read(`$(HDF5_jll.h5dump()) -H $file`, String)
    stack = Any[]; objs = Dict{String, Any}(); path = String[]
    for line in split(out, '\n')
        s = strip(line); isempty(s) && continue
        m = match(r"^(GROUP|DATASET|ATTRIBUTE) \"([^\"]*)\"", s)
        net = count(==('{'), s) - count(==('}'), s)
        if m !== nothing && net > 0
            kind, name = m.captures
            kind == "GROUP" && name == "/" && (push!(stack, ("root", "", Dict{String, Any}("attrs" => String[]))); continue)
            parent = stack[end]
            if kind == "ATTRIBUTE"
                push!(stack, ("attr", name, Dict{String, Any}("parent" => parent[3])))
            else
                full = isempty(parent[2]) ? name : parent[2] * "/" * name
                d = Dict{String, Any}("path" => full, "attrs" => String[], "kind" => kind)
                objs[full] = d; push!(stack, (kind, full, d))
            end
        elseif net > 0
            push!(stack, ("other", "", Dict{String, Any}()))
        elseif net < 0
            for _ in 1:(-net)
                t = pop!(stack)
                t[1] == "attr" && push!(t[3]["parent"]["attrs"], t[2])
                t[1] == "root" && continue
            end
        end
        if !isempty(stack)
            top = stack[end]
            if (m = match(r"^DATATYPE\s+(\S+)", s)) !== nothing && top[1] == "DATASET"
                top[3]["T"] = m.captures[1]
            elseif (m = match(r"^DATASPACE\s+SIMPLE \{ \( ([0-9, ]+) \)", s)) !== nothing && top[1] == "DATASET"
                top[3]["dims"] = parse.(Int, split(m.captures[1], ","))
            end
        end
    end
    return objs
end

function sec_store()
    run = get_all(); files = ex_chunk_files(run.store)
    checked = Dict{String, Int}(); viol = Dict{String, Int}(); msgs = String[]
    chk(item, ok, msg = "") = (checked[item] = get(checked, item, 0) + 1; ok || (viol[item] = get(viol, item, 0) + 1; length(msgs) < 12 && push!(msgs, "$item: $msg")))
    nds = 0; ndump = 0; nmis = 0
    for f in files
        acc = Dict{String, Any}(); root = Dict{String, Any}()
        h5open(f, "r") do h
            for a in keys(attributes(h)); root[a] = read_attribute(h, a); end
            h5walk!(acc, h, "")
        end
        o1 = first(keys(acc)); sysn = ""; for (p, v) in acc; v.kind == :grp && occursin(r"^orbits/\d+$", p) && (sysn = get(v.attrs, "system", ""); break); end; newk = sysn in ("froeschle", "chain", "henon_heiles"); base = basename(f)
        newk || continue
        flow = sysn == "henon_heiles"; kind = get(root, "kind", "")
        for a in ("frame", "cell", "exponent_unit"); chk("R40 root attributes", haskey(root, a), "$base lacks $a"); end
        chk("R40 root attributes", get(root, "exponent_unit", "") == (flow ? "time" : "step"), "$base exponent_unit $(get(root, "exponent_unit", "-"))")
        flow && for a in ("integrator", "step_time"); chk("R40 root attributes", haskey(root, a), "$base lacks $a"); end
        chk("R40 root attributes", occursin(":", string(get(root, "chunk_key", ""))) || get(root, "cell", "") == "controls", "$base chunk_key without cell:class")
        if kind == "cqr"
            for a in ("kind", "spec", "spec_sha256", "order", "form", "penalty_factor", "orthogonality_tol", "integrator_name", "integrator_order"); chk("R40 cqr attributes", haskey(root, a), "$base lacks $a"); end
        elseif kind == "clv"
            for a in ("kind", "spec", "spec_sha256", "storage", "block", "orthonormalizer", "window", "pilot_handoffs", "transient_c", "transient_factor", "transient_cap", "unstable_fraction", "store_angles")
                chk("R40 clv attributes", haskey(root, a), "$base lacks $a")
            end
            for pre in ("prob", "thres", "hist"); chk("R40 clv attributes", any(startswith(k, pre) for k in keys(root)), "$base has no attribute starting $pre"); end
        end
        orbs = sort(unique(parse(Int, split(p, "/")[2]) for p in keys(acc) if startswith(p, "orbits/") && length(split(p, "/")) >= 3))
        for o in orbs
            pre = "orbits/$o/"; t = acc[pre * "t"]; n = t.shape[1]; d = 4
            chk("R40 datasets", t.shape == (n,), "$base t shape $(t.shape)")
            chk("R40 datasets", acc[pre * "state"].shape == (n, d) && acc[pre * "state"].T == Float64, "$base orbit $o state $(acc[pre * "state"].shape) $(acc[pre * "state"].T)")
            !flow && get(root, "coordinate_mode", "") == "wrapped" && chk("R40 datasets", haskey(acc, pre * "winding") && acc[pre * "winding"].shape == (n, d), "$base orbit $o winding")
            flow && kind != "clv" && chk("R40 datasets", haskey(acc, pre * "diagnostics/energy") && acc[pre * "diagnostics/energy"].shape == (n,), "$base orbit $o diagnostics/energy")
            kind == "clv" && flow && !haskey(acc, pre * "diagnostics/energy") && chk("R40 clv items without diagnostics/energy (info)", true)
            if flow && haskey(acc, pre * "diagnostics/energy")
                at = acc[pre * "diagnostics/energy"].attrs
                chk("R40 datasets", isnan(get(at, "threshold", 0.0)) && get(at, "first_exceedance_step", -1) == 0, "$base orbit $o energy attrs $at")
            end
            for p in keys(acc)
                m = match(Regex("^orbits/$o/lyap/([^/]+)\$"), p)
                m === nothing && continue
                chk("R40 datasets", acc[p].shape[1] == n && acc[p].shape[2] in (1, d) && acc[p].T == Float64, "$base $p $(acc[p].shape)")
            end
            if kind == "cqr"
                s = first(v for (p, v) in acc if startswith(p, pre * "estimators/") && endswith(p, "/series")); k = s.shape[2] - 1
                chk("R40 datasets", s.shape == (n, k + 1) && s.T == Float64 && s.attrs["columns"] == [["lambda$j" for j in 1:k]..., "orth"], "$base series $(s.shape) $(get(s.attrs, "columns", nothing))")
            elseif kind == "clv"
                pe = pre * "estimators/" * root["method"] * "/"
                chk("R40 datasets", acc[pe * "lambda_fwd"].shape == (4,) && acc[pe * "lambda_fwd"].T == Float64, "$base lambda_fwd")
                ts = acc[pe * "theta_summary"]; cols = ts.attrs["columns"]
                chk("R40 datasets", ts.T == Float64 && ts.shape == (length(cols),) && cols[1:3] == ["count", "min", "max"], "$base theta_summary $(ts.shape) $cols")
                chk("R40 datasets", acc[pe * "theta_hist"].T == Int64 && acc[pe * "theta_hist"].shape == (Int(root["hist_bins"]) + 2,), "$base theta_hist $(acc[pe * "theta_hist"].shape) $(acc[pe * "theta_hist"].T)")
                has = haskey(acc, pe * "theta_min")
                chk("R40 datasets", has == (root["store_angles"] == "series") && (!has || acc[pe * "theta_min"].shape == (Int(root["window"]) + 1,)), "$base theta_min presence or shape")
                oa = acc["orbits/$o"].attrs
                for a in ("pilot_lambda", "g_min", "n_star", "n_f", "n_b", "unstable_count", "window_start_state", "window_end_state"); chk("R40 orbit attributes", haskey(oa, a), "$base orbit $o lacks $a"); end
                chk("R40 orbit attributes", length(get(oa, "pilot_lambda", [])) == d && length(get(oa, "window_end_state", [])) == d, "$base orbit $o lengths")
            end
        end
        # h5dump (HDF5_jll) against HDF5.jl: dataset set, element types, file extents (the reverse of the Julia shape), attribute names per object
        dd = h5dump_parse(f); dsj = Dict(p => v for (p, v) in acc if v.kind == :ds); dsd = Dict(p => v for (p, v) in dd if v["kind"] == "DATASET")
        nds += length(dsj); ndump += length(dsd)
        nmis += length(setdiff(keys(dsj), keys(dsd))) + length(setdiff(keys(dsd), keys(dsj)))
        for (p, v) in dsj
            haskey(dsd, p) || continue
            ty = v.T == Float64 ? "H5T_IEEE_F64LE" : v.T == Int64 ? "H5T_STD_I64LE" : nothing
            ok = (ty === nothing || get(dsd[p], "T", "") == ty) && (isempty(v.shape) || get(dsd[p], "dims", Int[]) == collect(reverse(v.shape)))
            ok && (sort(dsd[p]["attrs"]) == sort(collect(keys(v.attrs)))) || (nmis += 1; length(msgs) < 12 && push!(msgs, "h5dump vs HDF5.jl $base $p: $(get(dsd[p], "T", "-")) $(get(dsd[p], "dims", "-")) / $(v.T) $(v.shape)"))
        end
    end
    for (it, n) in sort(collect(checked))
        emit("O35", "$it: checks against the R40 / schema list through HDF5.jl on $(length(files)) chunk files, violations", get(viol, it, 0), "0 of $n checks", pf(get(viol, it, 0) == 0 || startswith(it, "R40 clv items without")))
    end
    emit("O35", "datasets read by HDF5.jl $nds, by h5dump -H $ndump; mismatches in names, element types, file extents (reversed Julia shape) and attribute names", nmis, "0", pf(nmis == 0 && nds == ndump && nds > 0))
    foreach(m -> info("O35", "detail: $m"), msgs)
end

# ---- O30: the platform's SHA-256 command line against the module's value of every stream text and of every item text
function sha_cli(text)   # the platform's sha256sum reads the exact bytes from stdin (a file name would add a backslash escape on Windows)
    return first(split(read(pipeline(IOBuffer(text), `sha256sum`), String)))
end
function sec_hash()
    seed = EX_SEED; nt = 0; nbad = 0
    function cmp(label, text, modval::UInt64)
        nt += 1; cli = parse(UInt64, sha_cli(text)[1:16]; base = 16)
        cli == modval || (nbad += 1; say("O30 | MISMATCH $label | $text | $cli | $modval"))
    end
    bp = joinpath(V, "d125w-block.toml")
    inputs = Any[(fx.seed, [c["id"] for c in fx.cells], collect(fx.classes)) for fx in (D125_FA, D125_FB)]
    if isfile(bp)
        B = TOML.parsefile(bp); push!(inputs, (B["seed"], [c["id"] for c in B["cell"]], collect(values(B["classes"]))))
    end
    for (seed, ids, classes) in inputs, id in ids
        cmp("E46 screen", "chaoslab-screen-md-1|$seed|$id", XP._seed64(XP.screen_stream_text(seed, id)))
        cmp("E48 dev", "chaoslab-screen-md-1|$seed|$id|dev", XP.screen_dev_seed(seed, id))
        for cl in classes
            cmp("E51 draw", "chaoslab-panel-md-1|$seed|$id|$cl", XP.systems_draw_seed(seed, id, cl))
            cmp("E53 D", "chaoslab-d-md-1|$seed|$id|$cl", XP.systems_d_seed(seed, id, cl))
        end
        cmp("R43 pilot", "chaoslab-pilot-md-1|pilot-label|$id", XP.pilot_stream_seed("pilot-label", id))
    end
    for orbit in (1, 7, 12345), label in ("a", "b", "est2-c")
        text = "chaoslab-frame-1|$orbit|$label"; nt += 1
        label == "a" && continue
        # E56: the frame of label x is the project's seeded rule applied to the run seed and the 64-bit identifier of the platform hash
        id = parse(UInt64, sha_cli(text)[1:16]; base = 16)
        fr = Chaoslab.initial_deviations(EX_SEED, id, Val(4), Val(4), Float64); fm = XP.seeded_frame(Float64, EX_SEED, orbit, label, Val(4), Val(4))
        fr == fm || (nbad += 1; say("O30 | MISMATCH E56 frame $orbit $label"))
    end
    emit("O30", "stream texts of E46, E48, E51, E53, E56 (two fixtures, all cells and classes) and the pilot text of R43: platform sha256sum equals the module's seed", "$nt texts, $nbad differ", "0", pf(nbad == 0 && nt > 0))
    run = get_all(); plan = run.plan; ni = 0; nib = 0
    for it in plan.items
        ni += 1; sha_cli(XP.item_text(it)) == it.hash || (nib += 1)
    end
    emit("O30", "item texts of E55 (every item of the v-all plan: spectra, cqr, clv, indicators): platform SHA-256 of the module's item text equals the item hash", "$ni items, $nib differ", "0", pf(nib == 0 && ni > 0))
    own = 0; ownbad = 0
    for it in plan.items
        (it.kind in ("est", "method") || it.method in ("L1", "L3", "L5")) && it.system in ("froeschle", "chain", "henon_heiles") || continue
        integ = it.system == "henon_heiles" ? d125_integ_text(d125_row(it)) : nothing
        own += 1; sha_cli(d125_item_text(it; integ = integ)) == it.hash || (ownbad += 1)
    end
    emit("O30", "item text rebuilt by the test helper from the spec lines (E55), hashed by the platform tool, equals the item hash (spectrum items on the new kinds)", "$own items, $ownbad differ", "0", pf(ownbad == 0 && own > 0))
end

# ---- D125u: the numeric values of the draft preregistration in the module source
function sec_src()
    vals = [("seed 20261012", r"20261012"), ("16384", r"\b16384\b|16_384"), ("204800", r"204800|204_800"), ("10240", r"\b10240\b"), ("1048576 / 2^20", r"1048576|1_048_576|2\^20"),
            ("4096", r"\b4096\b"), ("1e5 / 100000", r"\b1e5\b|\b100000\b|100_000"), ("study cell ids", r"Y3-a|Y3-b|Y4-N|F3-E8|F3-E12"), ("study names", r"p3-higher|higher-dimensions"),
            ("energies 1/8, 1/12", r"\"1/8\"|\"1/12\"|\b1/12\b"), ("control gate 1e-8", r"1e-8"), ("0.0087", r"0\.0087"), ("Y3-a parameters", r"FroeschleMap\(0\.5|FroeschleMap\(2\.0|\"0\.5\", \"0\.1\""),
            ("rule 50 / 0.25 / 0.9", r"ratio_weak_min\s*=\s*50|weak_fraction\s*=\s*0\.25|weak_quantile\s*=\s*\"?0\.9"), ("n_cls 40", r"n_cls\s*=\s*40|quota\s*=\s*40")]
    files = [joinpath(ROOT, "src", "Experiments", f) for f in readdir(joinpath(ROOT, "src", "Experiments")) if endswith(f, ".jl")]
    for (nm, rx) in vals
        hits = String[]
        for f in files, (i, l) in enumerate(eachline(f))
            occursin(rx, l) && push!(hits, "$(basename(f)):$i")
        end
        emit("D125u", "source search of src/Experiments ($(length(files)) files) for $nm", length(hits), "0 hits" * (isempty(hits) ? "" : " (" * join(first(hits, 8), ", ") * "; listed, judged by hand)"), isempty(hits) ? "PASS" : "INFO")
    end
end

# ---- D125v: stage 05 documents, checked early where they exist
function sec_docs()
    rd(p) = read(joinpath(ROOT, p), String)
    info("D125v", "schema/run-store.md has the section 'Added by Amendment D125': $(occursin("## Added by Amendment D125", rd("schema/run-store.md")))")
    dl = rd("_config/decision-log.md"); info("D125v", "_config/decision-log.md has a row D125: $(occursin(r"\| D125\b", dl)); D126: $(occursin(r"\| D126\b", dl))")
    info("D125v", "src/Experiments/CONTEXT.md names the scheme 'systems' and the file run_systems_estimators.jl: $(occursin("systems", rd("src/Experiments/CONTEXT.md")) && occursin("run_systems_estimators.jl", rd("src/Experiments/CONTEXT.md")))")
    info("D125v", "the draft p3-higher-dimensions open point P1 closed in the study's amendment: not checked (the preregistration is a draft with no amendment section yet)")
end
