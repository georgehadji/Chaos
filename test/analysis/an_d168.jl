# Amendment D168 (code audit): refusals name the fault instead of failing with an unrelated error.
@testset "D168 refusals" begin
    AN = Chaoslab.Analysis
    # a non-ASCII character before "=" in a line of a round log
    e = try
        AN._p3t_parse_entry(1, "round=1\nσημείωμα=x\n")
    catch err
        err
    end
    @test e isa ArgumentError && occursin("round log entry 1", e.msg)
    # a calibration row without `power`
    e = try
        AN._p3t_same_power("t.toml", :power_hb_planned, Dict("successes" => 1, "runs" => 2), 0.3, "row")
    catch err
        err
    end
    @test e isa ArgumentError && occursin("power_hb_planned", e.msg) && occursin("no power", e.msg)
    # the message for an unknown study lists every known one
    path = tempname()
    write(path, "| Study slug | no-such-study |\n")
    e = try
        analyze(; prereg = path, manifest = "", panel = "", params = "", store = "", out = "")
    catch err
        err
    end
    @test e isa ArgumentError && all(s -> occursin(s, e.msg), (AN.P1_SLUG, AN.P2_SLUG, AN.P3_SLUG, AN.HD_SLUG))
end
