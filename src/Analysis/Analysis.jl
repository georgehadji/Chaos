"""
    Analysis

Study analysis (decision D60, `workspaces/module-build/stages/01-spec/output/analysis-spec.md`): reads a finished study run (manifest, run
store, panel file, preregistration) and computes the preregistered tables, the decision of each hypothesis, the labels of D36 and D37 and the
numbers behind each figure. Reads only; owns no scientific threshold (they come from a parameter table). Plotting is a package extension.
"""
module Analysis

using ..Experiments: Experiments, read_chunk, read_json, check_prereg, read_run_block, default_store, git_state, package_version
using SHA
using StableRNGs
using TOML

export analyze, calibrate, count_round, read_params, read_store

include("params.jl")
include("stats.jl")
include("h1.jl")
include("sets.jl")
include("h4.jl")
include("labels.jl")
include("store.jl")
include("checks.jl")
include("orbits.jl")
include("figdata.jl")
include("pipeline.jl")
include("tables.jl")
include("p2_rules.jl")
include("p2_agree.jl")
include("p2_stat.jl")
include("p2_boot.jl")
include("p2_sets.jl")
include("p2_store.jl")
include("p2_params.jl")
include("p2_check.jl")
include("p2_orbits.jl")
include("p2_hyp.jl")
include("p2_report.jl")
include("p2_items.jl")
include("p2_hitems.jl")
include("p2_ritems.jl")
include("p2_render.jl")
include("p2_pipeline.jl")
include("p2_dispatch.jl")
include("p3_params.jl")
include("p3_rule.jl")
include("p3_sets.jl")
include("p3_select.jl")
include("p3_rng.jl")
include("p3_stat.jl")
include("p3_hb.jl")
include("p3_pp.jl")
include("p3_hc.jl")
include("p3_read.jl")
include("p3_label.jl")
include("p3_verdict.jl")
include("p3_c7.jl")
include("p3_json.jl")
include("p3_record.jl")
include("p3_tables.jl")
include("p3_pipeline.jl")
include("p3t_stats.jl")
include("p3t_params.jl")
include("p3t_store.jl")
include("p3t_log.jl")
include("p3t_inputs.jl")
include("p3t_count.jl")
include("p3t_data.jl")
include("p3t_run.jl")
include("p3t_figs.jl")
include("p3t_json.jl")
include("p3t_tables.jl")
include("p3t_pipeline.jl")
include("cli.jl")
include("hd_params.jl")
include("hd_rules.jl")
include("hd_stats.jl")
include("hd_store.jl")
include("hd_check.jl")
include("hd_reduce.jl")
include("hd_orbits.jl")
include("hd_decide.jl")
include("hd_h1.jl")
include("hd_h2.jl")
include("hd_h3.jl")
include("hd_tables.jl")
include("hd_tables2.jl")
include("hd_tables3.jl")
include("hd_figs.jl")
include("hd_render.jl")
include("hd_pipeline.jl")

end
