# O34 of Amendment D136: the preregistration and the parameter table of the dry run (study Amendment A2, item 1). The arms, cells and thresholds are those of the study; N_1, N_c and T_f are
# divided by 8, the panel is drawn with another seed, and the control bound is multiplied by 8 (the error of a control falls as 1 / N). The cells y4-n6 to y4-n9, which no arm runs, are not drawn.
# Run: julia --project=. verify/analysis-d136-dryrun.jl <out dir outside data/>; then chaoslab panel on panel-preregistration.md and chaoslab run on preregistration.md.
using SHA, TOML
const ROOT = joinpath(@__DIR__, "..")
const SEED = 20261012 + 136000
out = ARGS[1]; root = length(ARGS) > 1 ? ARGS[2] : ROOT
occursin(r"[\\/]data([\\/]|$)", abspath(out)) && error("the dry run writes nothing under data/")
study = joinpath(root, "workspaces/study/stages")
t = replace(read(joinpath(study, "01-design/output/p3-higher-dimensions-2-preregistration.md"), String), "\r\n" => "\n")
function once(t, a, b; n = 1)
    length(findall(a, t)) == n || error("expected $n times: $a")
    return replace(t, a => b)
end
t = once(t, "[panel]\nscheme = \"systems\"\n", "[panel]\nscheme = \"systems\"\nseed = $SEED\n")
for c in ("y4-n$(n)-$r" for n in 6:9 for r in ("w", "s"))
    global t = once(t, Regex("\\[\\[panel\\.cell\\]\\]\\nid = \"$c\"\\n(?:[^\\[\\n].*\\n|\\n)*"), "")
end
i = first(findfirst("[run]\npanel_prereg", t)); head, run = t[1:prevind(t, i)], t[i:end]
for (a, b) in ("[1048576]" => "[131072]", "[204800]" => "[25600]", "[500000]" => "[62500]", "[1000000]" => "[125000]", "[2000000]" => "[250000]")
    occursin("horizons = " * a, run) || error("no horizon $a")
    global run = replace(run, "horizons = " * a => "horizons = " * b)
end
t = head * once(run, "control_bound = 1e-4", "control_bound = 8e-4")
self = "| SHA-256 of this file | SELF |"
t = once(t, r"(?m)^\| SHA-256 of this file \|.*$", self)
mkpath(out)
# the panel is drawn from the first file and accepted by its hash in the second, as in the study
signed(name, t) = (h = bytes2hex(sha256(t)); write(joinpath(out, name), replace(t, self => "| SHA-256 of this file | $h |")); h)
h = signed("panel-preregistration.md", t)
signed("preregistration.md", once(t, r"(?m)^panel_prereg_sha256_accepted = .*$", "panel_prereg_sha256_accepted = [\"$h\"]"))
d = TOML.parsefile(joinpath(study, "04-analyze/references/p3-higher-dimensions-2-analysis-parameters.toml"))
for (k, v) in ("N_1" => 131072, "N_c" => 25600, "budgets" => [200 * 2^k for k in 0:7], "T_f_integrator" => 6250)
    haskey(d, k) || error("no key $k")
    d[k] = Dict{String, Any}("value" => v, "section" => d[k]["section"], "machine" => true)
end
open(io -> TOML.print(io, d; sorted = true), joinpath(out, "parameters.toml"), "w")
println("seed $SEED; files written")
