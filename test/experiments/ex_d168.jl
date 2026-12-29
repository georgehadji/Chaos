# Amendment D168 (code audit of the runner). Spec: experiments-spec.md, "Amendment D168". Helpers: ex_run_helpers.jl, ex_review.jl, ex_d94_helpers.jl.

const D168_FX = Ref{Any}(nothing)
d168_fx() = D168_FX[] === nothing ? (D168_FX[] = ex_fix(:small; tag = "d168")) : D168_FX[]
d168_man(store) = EX.read_json(store * "-manifest.json")
d168_run(store; fx = d168_fx(), kw...) = ex_campaign(fx; store = store, threads = 2, kw...)

@testset "D168a a damaged run block is refused" begin
    text = replace(read(d168_fx().prereg, String), "\r\n" => "\n")
    rehash(t) = replace(t, r"(?m)^(\| SHA-256 of this file[^|\n]*\| *)[0-9a-f]{64}" => SubstitutionString("\\g<1>" * EX.prereg_hash(t)))
    function amended(tag, block)
        path = ex_path("d168-$tag.md")
        write(path, rehash(text * "\n## Amendment\n\n```toml\n$block\n```\n"))
        return path
    end
    @test EX.read_run_block(amended("good", "[run.health]\nfail_fraction = 0.5")).raw["health"]["fail_fraction"] == 0.5
    for (tag, block) in (("comma", "[run.health]\nfail_fraction = 0.5\ndrift_bound = 1e6,"), ("arm", "[[run.arm]]\nname = "))
        @test ex_rejects(() -> EX.read_run_block(amended(tag, block)), ["does not parse"])
    end
    # a block that is not a run table may be anything
    @test EX.read_run_block(amended("other", "a = b = c")).raw == EX.read_run_block(d168_fx().prereg).raw
end

@testset "D168b block values that the runner would ignore are refused" begin
    base = ex_rb(:small)
    @test ex_rejects(() -> EX.run_block(ex_rb_with(base, ("health", "rerun_attempts") => 2)), ["rerun_attempts"])
    for sub in ("D", "D_B")
        run = ex_rb_with(base, ("indicator",) => Any[d86_spec("stretching"; counts = sub)])
        @test ex_rejects(() -> EX.run_block(run), ["counts"])
    end
    grid = EX.record_grid(100, 1; points_per_decade = 5, first_steps = 10, extra_fractions = [0.001, 0.5])
    @test first(grid) == 1 && 50 in grid
end

@testset "D168c a truncated panel is refused" begin
    fx = d168_fx()
    panel = TOML.parsefile(fx.panel)
    panel["manifest"]["totals"] = Dict{String, Any}("orbits" => length(panel["orbit"]))
    path = ex_path("d168-panel.toml")
    EX._write_toml(path, panel)
    @test !ispath(path * ".partial") && length(EX.plan_run(fx.prereg, path; code_version = EX_CODE).panel.orbits) == length(panel["orbit"])
    pop!(panel["orbit"])
    EX._write_toml(path, panel)
    @test ex_rejects(() -> EX.plan_run(fx.prereg, path; code_version = EX_CODE), ["truncated"])
end

@testset "D168d a control over its bound on the rerun only stops the campaign" begin
    plan = ex_plan(d168_fx())
    c = ex_find_chunk(plan; method = "L5", cell = "controls", arm = "main")
    function mutate(info, orbits)
        info.ordinal == c.ordinal || return nothing
        info.attempt == 1 ? (orbits[1].state[1] = NaN) : (o = only(o for o in orbits if o.id == 14); first(values(o.lyap))[end, 1] += 1.0)
        return nothing
    end
    store = ex_store("d168-stop")
    res = d168_run(store; hooks = EX.RunHooks(mutate = mutate))
    @test res.status == "stopped: control bound" && isempty(res.failed)
    a = EX.read_chunk(EX.chunk_path(store, c.ordinal)).attrs
    @test a["control_stop"] === true && a["attempt"] == 2
    @test ex_rejects(() -> d168_run(store), ["control bound", "retry_control_stop"])
end

@testset "D168e chunks checked under other rules are stale" begin
    run = ex_rb(:small)
    fx = ex_fix_with(run, "d168-e1")
    fx2 = ex_fix_with(ex_rb_with(run, ("health", "control_scope") => "exact_start"), "d168-e2")
    store = ex_store("d168-rules")
    n = length(d168_run(store; fx = fx).ran)
    @test d168_run(store; fx = fx).ran == Int[]
    @test ex_rejects(() -> d168_run(store; fx = fx2), ["status rules"])
    @test length(d168_run(store; fx = fx2, stale = :move).ran) == n
end

@testset "D168f one campaign per store" begin
    store = ex_store("d168-lock")
    second = Ref{Any}(nothing)
    kill = (point, info) -> (point === :before_rename && second[] === nothing &&
                             (second[] = ex_rejects(() -> d168_run(store), ["in use"])); nothing)
    res = d168_run(store; hooks = EX.RunHooks(kill = kill))
    @test second[] === true && res.status == "complete" && !ispath(joinpath(store, "campaign.lock"))
    # the lock of a dead process is taken over (no process has the largest id), an exception releases the lock
    write(joinpath(store, "campaign.lock"), string(typemax(Int32)))
    @test d168_run(store).status == "complete" && !ispath(joinpath(store, "campaign.lock"))
end

@testset "D168g a chunk file that cannot be read stays where it is" begin
    store = ex_store("d168-held")
    d168_run(store)
    f = EX.chunk_path(store, 1)
    # Opening fails on Windows for a folder of that name, elsewhere for a file without read permission (Linux opens a folder without an error).
    Sys.iswindows() ? (rm(f); mkdir(f)) : chmod(f, 0o000)
    @test ex_rejects(() -> d168_run(store; stale = :move), ["cannot read"]) && ispath(f)
    rm(f)
    write(f, "not a chunk")                    # readable and damaged: stale, as before
    res = d168_run(store; stale = :move)
    @test res.stale == [basename(f)] && res.ran == [1]
end

@testset "D168h every session keeps its overrides, a partial run is not complete" begin
    store = ex_store("d168-sessions")
    r1 = d168_run(store; arms = ["tau"])
    @test r1.status == "partial: pending chunks" && EX.exit_status(r1.status) == 4 && d168_man(store)["status"] == r1.status
    d168_run(store; cap_override = ["main"])
    s = d168_man(store)["sessions"]
    @test length(s) == 2 && !haskey(s[1]["overrides"], "cap") && s[2]["overrides"]["cap"] == ["main"]
end

@testset "D168i the pilot and the rerun check take a round log" begin
    c = d94_campaign()
    log = d94_planlog(c, [d94_spec(1)])
    keys_ = (code_version = EX_CODE, threads = 1, thread_override = true, allow_dirty = true)
    @test ex_rejects(() -> EX.run_pilot(c.fx.prereg, c.fx.panel; out = ex_path("d168-p0"), keys_...), ["round log"])
    @test isfile(EX.run_pilot(c.fx.prereg, c.fx.panel; out = ex_path("d168-p1"), round_log = log, keys_...).path)
    chk = EX.rerun_check(c.fx.prereg, c.fx.panel, c.store; round_log = log, sample = 1, keys_...)
    @test !isempty(chk) && all(r -> r.bitwise, chk)
    io = IOBuffer()
    @test EX.cli(["pilot", "p.md", "q.toml", "--out", "d", "--stale", "move"]; io = io) == 1 && occursin("does not take --stale", String(take!(io)))
    @test EX.cli(["run", "p.md", "q.toml", "--out", "d"]; io = io) == 1 && occursin("does not take --out", String(take!(io)))
end

@testset "D168j a quotient of decimals is not an exact text" begin
    @test EX.exact_rational("1.5/3") === nothing && EX.exact_rational("3/0") === nothing && EX.exact_rational("-3/4") == -3 // 4
end
