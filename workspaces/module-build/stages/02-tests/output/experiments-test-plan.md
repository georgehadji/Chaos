# Test plan: experiments

Spec: `workspaces/module-build/stages/01-spec/output/experiments-spec.md` (29 acceptance criteria, owner decisions P1 to P9 of 2026-10-17), with the preregistration `p1-le-benchmark-preregistration.md`, Amendment A1 (SELF hash rule, machine-readable panel block). Tests: `test/experiments/runtests.jl` including `ex_helpers.jl`, `ex_inputs.jl` (API, AC1, AC2, AC28), `ex_geometry.jl` (AC3, AC4), `ex_periodic.jl` (AC5 to AC9), `ex_screening.jl` (AC11, AC12, AC25, AC26), `ex_predicates.jl` (AC10), `ex_draw.jl` (AC14 to AC18), `ex_subsets.jl` (AC21), `ex_panel.jl` (build-level AC12, 13, 15 to 18, 21 to 24, 29, invariants I1 to I6, I10), `ex_determinism.jl` (AC19, AC20). Helpers are prefixed `ex_` / `EX_`; nothing in `src/`; no top-level call into `Chaoslab.Experiments` (`EX.name` resolves the module when called, so a missing module errors the testsets only).

Conventions. Fixture inputs are the suite's own (`ex_block_default`): K in {0, 1.5, 5}, grid side 8 (build) or 16/32 (unit), N_scr = 2000, w = 100, n_c = 3, q_max = 2, rho = 1e-10, delta_dup = 1e-8, synthetic thresholds. No study value is copied into a test; the real preregistration is read by one testset (AC2a) for the hash rule and the block. Fixture preregistrations are generated with the true SELF hash computed by the platform `sha256sum` (fallback `certutil`, `shasum`), independent of the module (O3). Seeds: `EX_BASE = 20261012 + 27000`, `ex_seed(ac, sub) = EX_BASE + 50 ac + sub` (sub < 50); run seed in builds is the default `seed` of `numerics-defaults.toml`. Every random draw uses StableRNGs with those seeds. Regression values: none from memory; analytic oracles are evaluated at 1024 bits (family A, B, C of E6, fixed points, K = 0 screening, Y5), O1 uses the benchmarks.md row "Island centre and unstable 4/9 orbit point" (ContopoulosHarsoula2008 Sec. 2 p.4), K_c = 0.971635406 the row "Golden-mean KAM torus breakup". ChaosTools comparison is stage 04 (see mapping).

## New API (all in `Chaoslab.Experiments`, exported through `Chaoslab`)

Any 2-indexable (tuple, SVector) is accepted where a point is passed. Names introduced by the tests, checked for collisions against the existing exports (none collide; `Experiments` has no existing names).

| Name | Contract tested |
|------|-----------------|
| `panel_inputs(dict)` | validates the E0 inputs (string keys, as in the TOML block), returns an object with the key names as fields (`K::Vector{Float64}`, `n_c`, `grid_side`, `N_scr`, `alpha`, `mu`, `w`, `theta_T`, `rho`, ...); `ArgumentError` naming the key. Optional keys `tau`, `seed`, `bigfloat_bits` (defaults from `numerics-defaults.toml`) |
| `prereg_hash(text)`, `check_prereg(path)`, `read_prereg(path)` | E18; `check_prereg` returns `(header_sha256, computed_sha256, amendments)` and throws `ArgumentError` on any mismatch, missing or duplicated row, non-hex value; `read_prereg` adds `.inputs` |
| `build_panel(prereg_path; out, chunk=nothing, ntasks=nothing, backend=:auto)` | writes the panel TOML file and `out * ".provenance.toml"` (keys `backend`, `backend_fallback_reason`); nothing written on a bad input |
| `portrait_content(panel_or_path; n_plot)` | one NamedTuple per K: `k_index, K, starts, iterates, periodic, notes` |
| `grid_centres(N_g)` | `Vector` of centres, index = id + 1, id = j N + i |
| `torus_delta(s)`, `torus_distance(u, v)` | E8 |
| `periodic_set(K; q_max, N_g, rho, newton_max, delta_dup, bits=256)` | `(orbits, lines, stats, min_separation)`; orbit fields `q, m, j, points (SVector{2,BigFloat}, representative first), trace, class (:elliptic/:parabolic/:hyperbolic), exponent, residual, grid_id`; `lines` = (a, b) pairs at K = 0 |
| `collect_orbits(K, sols; rho, delta_dup, bits=256)` | E9 on solutions `(q, z, id)` (id -1 = exact fixed point); returns the orbit vector; `ArgumentError` naming `delta_dup` when distinct points are closer than 10 delta_dup |
| `classify_trace(t, rho)`, `orbit_exponent(t, q)`, `accept_residual(res, rho)`, `newton_correction(J, F)` | E4, E3 acceptance, Newton step (`nothing` at tr J = 2) |
| `periodic_distance(z, pset; elliptic_only=false)` | E8 distance to the periodic set (lines at K = 0); parabolic counts as elliptic |
| `screen_buffer(N, w)`, `screen_point!(buf, K, x, p, N, w, alpha, tau)`, `screen_point(K, x, p; N_scr, w, alpha, tau)`, `screen_bytes(N, w)` | L5 screening; fields `lambda, blocks, S_tenth, S_N` |
| `block_median`, `stuck_length(blocks, f_S, w)`, `pred_T(lam, S10, SN, d; theta_T, g_T, r_T)`, `pred_C(lam, d; theta_C, r_C)`, `pred_S(lam, blocks; theta_S, w, f_S, L_S)` | E11 predicates |
| `cell_stream_seed(run_seed, i, class)`, `cell_rng(...)`, `orbit_seed(run_seed, id)` | E15, E16 (class as String or Symbol) |
| `draw_candidates(rng, cands, n_c)`, `place_X(rng, lo, hi)`, `place_R(rng, pts, delta_R)`, `place_R0(rng, q_max)` | E14, E12, E13 (`place_*` return NamedTuples `x, p, r, phi` / `index, phi, x, p` / `a, b, x, p`) |
| `y5_control(mu)` | `(sys::LinearSymplecticMap, x0, exponent)` |
| `select_subsets(members; s_D, cap_D, s_L, cap_L)` | E17 on `(id, cell, rank, control)`; returns `SD, SL, removed_D, removed_L` |
| `git_state(dir)`, `package_version()` | `(sha, dirty)`; version string of `Project.toml` |

Panel file layout fixed by the tests (the spec leaves layout to the build): `[manifest]` with `format_version, package_version, git_sha, git_dirty, stream_rule, draw_order, K_binary64, min_separation`, sub-tables `prereg (path, header_sha256, computed_sha256, amendments)`, `inputs.<key> (value, source)` including `seed`, `bigfloat_bits`, `tau` with source "default", `newton`, `subsets (capped_D, capped_L, removed_D, removed_L)`, `totals (orbits, drawn, controls)`, arrays of tables `cells (k_index, class, qualifying, drawn, status, reason)`, `periodic (id, k_index, q, m, j, class, trace, exponent, residual, points = [[x_dec, p_dec], ...])`, array `controls`; then one `[[orbit]]` per orbit with `id, class, control, control_kind (fixed/newton/y5), system, x0, p0, x0_dec, p0_dec, run_seed, orbit_seed, in_SD, in_SL` plus `k_index, K_text, K` (not for Y5), `cell_seed, draw_index` (drawn only), `a, b` (R at K = 0), `source_orbit, source_point, phi` (R at K > 0), `r, phi` (X), `period, wind_m, wind_j, stability, exponent` (controls), `mu` (Y5). 64-bit seeds are decimal strings. Starts are stored as formed (unwrapped sum for displaced R and X starts).

## Criterion to test

| AC | Test (file: testset) | Sample | Pass |
|----|---------------------|--------|------|
| 1 | inputs: "AC1 input validation" | 35 malformed dictionaries plus 3 malformed preregistration files through `build_panel` | each `ArgumentError` names the key; no panel or sidecar file |
| 2 | inputs: "AC2 preregistration hash" | (a) real frozen file (header = recomputed = independent, block parsed); (b) 20 seeded one-byte changes (3 forced: slug row, first and last hash digit); (c) no row, two rows, 63 digits, non-hex; (d) CRLF copy; (e) module value = `sha256sum` value | exact |
| 3 | geometry: "AC3 grid" | N_g in {1, 2, 3, 5, 32, 256} | ids, order, 0 ulp against 1024-bit value, neighbour distance within 2 ulp of 2 pi |
| 4 | geometry: "AC4 torus distance" | known pair, 2000 symmetric pairs, 10^4 triples, K = 0 lines, `torus_delta` | see ambiguity A4 for the first tolerance |
| 5 | periodic: "AC5 fixed points" | 8 K values, `q_max = 1`, N_g = 16 | class, trace to 64 eps_BF, exponent to 1e-60, listed once |
| 6 | periodic: "AC6 parabolic band ..." | synthetic traces and their negatives, `orbit_exponent`, trace and class at every point of every K = 5 orbit | exact classes |
| 7 | periodic: "AC7 period-2 families" | K in {0.5, 1, 1.5, 2, 2.5, 3, 5, 7, 10}, `q_max = 2`, N_g = 32 | families A, B, C vs 1024-bit closed forms, traces to 1e-16, O1 within 1e-4 unit, exponents |
| 8 | periodic: "AC8 no spurious periodic point" | all orbits at K = 1.5 and 5 recomputed at 1024 bits; synthetic acceptance and Newton cases | residual <= rho (1 + 2^-200), windings, primitive period, det bound at 256 bits |
| 9 | periodic: "AC9 deduplication" | (a) to (e) on synthetic solutions | as stated |
| 10 | predicates: "AC10 predicates" | 46 assertions, each threshold at the value and one step either side, median odd and even, e_med <= 0, parabolic as elliptic | hand computed |
| 11 | screening: "AC11 windowed estimate" | 51 seeded grid cells over K in {0, 1.5, 5} | blocks N/w, mean = lambda to 1e-12 |
| 12 | screening: "AC12 K = 0 ..." ; panel: "AC12 K = 0 cells" | all 64 cells; thresholds either side of the closed value in a K = 0 build | closed form, T cell full or empty (the [full] part with study inputs: stage 04) |
| 13 | panel: "AC13 K = 0 resonant class" | R starts of a K = 0 build | gcd 1, b <= q_max, p0 nearest, return within b ulp; C, S, X undefined |
| 14 | draw: "AC14 X starts" | 10^4 draws | log10 r range, KS <= 1.95 / 100 for log r and phi |
| 15 | draw: "AC15 R placement"; panel: "AC15 R starts at K > 0" | 20 + 30 seeded placements; build starts rebuilt from (point, phi) bit for bit; K = 10, q_max = 1 build for the empty cell | as stated |
| 16 | draw: "AC16 draw"; panel: "AC16 draw in the build" | reference partial Fisher-Yates, 2000 seeds with M = 1000, n_c = 10 (5 sd), short and empty, S/C disjoint, starts are screening points | as stated |
| 17 | draw: "AC17 streams and seeds"; panel: "AC17 seeds in the file" | 500 distinct stream seeds; E15 re-derived with the platform hash; per-orbit seed keys `initial_deviations` | see ambiguity A5 |
| 18 | draw: "AC18 Y5 control"; panel: "AC18 controls" | Y5 eigenvalues and exponent; order of controls, cut at n_ctrl_max (2, 4, 7), Newton controls ordered and checked at 1024 bits | as stated |
| 19 | determinism: "AC19 determinism" | rerun, `ntasks` 1, 2, 4, `chunk` 16 and 4096, forbidden keys | byte-identical, SHA-256 equal |
| 20 | determinism: "AC20 backend" | cpu, gpu and auto with a fake device present and absent | byte-identical panel; sidecar backend cpu, empty reason |
| 21 | subsets: "AC21 subsets (synthetic)"; panel: "AC21 subsets in the build" | the 202/200 population, ladder cap, short cells; capped build against the reference procedure | removed ids as stated |
| 22 | panel: "AC22 counts and file" | base build | counts, fields, round trip of decimals, inputs with source |
| 23 | panel: "AC23 seed fields and recorded reasons" | base build | seeds present; every cell populated or with a reason |
| 24 | panel: "AC24 portrait content" | `portrait_content` with `n_plot = 20` | markers, symbols, ranges, notes, no screening names |
| 25 | screening: "AC25 screening against L1" | 200 seeded cells, K in {0, 1.5, 5}, same orbit, W0 = (cos alpha, sin alpha) | within (B_S + B_S) / N_scr (S3 as amended); the K = 10 line vs L5 at 10 N_scr is printed, not asserted |
| 26 | screening: "AC26 zero allocation" | `@allocated` after warm-up; `screen_bytes` | 0 bytes; 48 + 16 + 8 N/w |
| 27 | stage 04 only | ChaosTools 3.5.4 needs its own environment (D27) | unit proxy: AC7 and AC5 give the analytic orbits and classes the oracle is compared with |
| 28 | inputs: "AC28 layering of src/Experiments" | scans `src/Experiments/*.jl` imports (only Foundation, Systems, Integrators, Tangent, Lyapunov, Diagnostics and declared `Project.toml` deps, so `SHA` must be declared) and that nothing else imports Experiments; the existing `layering.jl` checks the layer order | pass |
| 29 | panel: "AC29 provenance" | scratch git repo (head, dirty after edit); manifest git sha and dirty flag against `git`; package version against `Project.toml` | exact |

Invariants: I1 to I6 and I10 in "panel structure and invariants"; I7 is AC8; I8 is AC19; I9 is AC17 (cell stream independent of other cells); I4 is AC19 (forbidden keys) and AC24 (no screening names).

## Deviations and ambiguities (owner decisions needed)

A1. AC2(b) says "including inside the header row". Bytes of the header value's parenthetical are replaced by SELF before hashing, so changing them cannot be detected by the rule. The test forces changes in the slug row and in the digits, and excludes the parenthetical.
A2. AC12 "8 eps_53 relative" for the K = 0 closed form is below the rounding of the sum of 2000 logarithms (about N eps / S). The test uses an absolute 8 eps_53 on lambda_scr, the scale of the Householder suite (S(n) to 8 n eps).
A3. AC9(c) "at distance 10 delta_dup kept" sits on the refusal edge ("below 10 delta_dup"). The test uses 10.5 delta_dup (kept) and 5 delta_dup (refused).
A4. AC4 first bullet "4 eps_53 relative" is not reachable because the Float64 value of 2 pi - 0.1 is already off by 4.4e-16 (error 1e-15 measured on a reference). The test uses 4 eps_53 times 2 pi absolute.
A5. AC17 asks for a stored list of 20 uniforms. A list of generator output is not a benchmark row, so the test re-derives the stream from the E15 rule with the platform hash and compares the first 20 uniforms. Stage 03 may record a list in the 04 verify report.
A6. AC19 asks for runs at 1, 4 and all threads. The package suite varies `ntasks` (concurrency cap of `build_panel`) in one process; real `julia -t` runs go to stage 04.
A7. The manifest records the preregistration path, so panels from different paths differ; the determinism tests reuse one path. The spec says the file is a function of the preregistration bytes only; the owner may prefer a relative or no path.
A8. E13 does not fix the order of the reduced fractions (K = 0) or of the elliptic points (K > 0). Tests assume (b, a) ascending and the order of the supplied list.
A9. AC1 "q_max beyond the supported range": the range is not stated; the test uses 10^6. AC1 "a cap below the number of controls" is tested as cap_D < n_ctrl_max + 1.
A10. AC7 completeness depends on the seeds: the Newton search from a 32 x 32 grid must find every family C root at K = 5, 7, 10 with q_max = 2. If it misses one, N_g in the test is raised, not the tolerance.
A11. Starts of displaced R and X orbits are tested as stored unwrapped; the module may wrap instead if the owner prefers (the test then compares the wrapped value).
A12. The portrait test defines the first plotted point as the start itself.
A13. AC25 uses the S3 bound with the n^2 term as the spec states (loose at N_scr = 2000, K = 5: about 1e-7 per exponent).

## Time

Measured against throwaway stubs of the pure-function parts (scratchpad, not in the repo): unit parts about 30 s including compilation; AC7 about 12 s with a slow stub Newton search; the 9 builds of the panel tests are the unknown (fixture: 64 grid cells, 2 non-zero K, q_max = 2; about 12 builds including determinism and backend variants). Estimate for the real module: under 3 minutes (D35). Cut order if over: AC7 K list to {0.5, 2, 5, 10}, chunk 4096 build, `ntasks` 2.

## Not in the package suite (stage 04, `verify/`)

AC2(a) with the study inputs is present here (hash), the [full] runs of AC12 (T cell at K = 0), AC21 (full population) and the full-panel counts; AC27 (ChaosTools orders 1 to 3, sub-grid 64 x 64, class by automatic differentiation); O7 (separate-process re-evaluation); thread-count runs (`julia -t 1, 4, N`); the portrait rendering (verify script, CairoMakie).

## RED log

Command (as the earlier plans, suite alone; the module does not exist yet): `julia --project -t 4 -e 'using Test, Chaoslab; @testset "experiments" begin include("test/experiments/runtests.jl") end'` from the repository root. Result: 110 reported results, 0 Pass, 27 Fail, 83 Error, exit 1, 5 s. All 83 errors are `UndefVarError: Experiments not defined in Chaoslab`; the 27 Fail are 24 `@test_throws ArgumentError` that received that `UndefVarError`, `isdir(src/Experiments)` (AC28) and the two export checks. No parse error, no error inside a helper. (Counts are per assertion reached; most testsets stop at their first call into the module, so the full count appears at stage 03.) Static size: 51 testset blocks (plus 35 generated in AC1), 333 assertion lines.

Helper and test-logic checks done against throwaway stubs (not kept): the pure functions (grid, distance, draw, placement, predicates, subsets, streams, Y5, screening), a stub Newton search and `collect_orbits` pass AC3 to AC12, AC14 to AC18 (except build tests), AC21 (synthetic), AC25, AC26 with 1400 passing assertions after fixing three test errors found that way (a Newton check with det J != 1, the AC4 tolerance, the Y5 start direction). The build-level tests (`ex_panel.jl`, `ex_determinism.jl`, AC1, AC2, AC28) have not been run against any implementation.

Full suite: `julia --project -t 2 -e 'using Pkg; Pkg.test()'`: 49731 results: 49621 Pass, 27 Fail, 83 Error; the 27 Fail and 83 Error are exactly those of the experiments suite (110 results), so every other suite (quality, layering, diagnostics, lyap-*, precision, standard-map, tangent-core) passes with 0 Fail and 0 Error. Exit 1 from the experiments RED only. Log: scratchpad `red-full.log`.

## Checkpoint (2026-10-17)

Owner approved the tests and the gap choices above. The manifest records the preregistration path relative to the repository root, so the same file gives the same panel wherever the checkout lives (spec I8).

## Correction after stage 03 (2026-10-17)

`ex_panel.jl` I3 check: control starts are now keyed by K index before the uniqueness test. Unkeyed, it contradicted AC18, which requires the fixed point (0, 0) as a control at every K > 0 (and the Y5 control starts at (0, 0) too), so no conforming build could pass both.

## Amendment D51 (2026-10-17)

Spec Amendment D51 (decision D51) supersedes D50; preregistration Amendment A3 removes `sn_trace` from the panel block. The D50 tests are removed.

| Criterion | Test | Change |
|-----------|------|--------|
| D51b | ex_periodic.jl "D51 conditioning test" | new. `error_bound(J, F)` equals `||F||_2 ||J - I||_2 / |2 - t|` within 1e-12 relative on 200 seeded random 2 x 2 matrices of determinant 1; `tr J = 2` gives an infinite bound |
| D51a | same testset | new. Same residual 1e-12: `J` with `2 - t = -1e-6` has a bound above delta_dup / 10 and is not `well_conditioned`; `2 - t = -1` is; at 256 bits `_newton_seed` at K = 2 pi (binary64) from (pi/2 + 1e-7, 0) returns code 4 (ill-conditioned, small `|2 - t|`) and at K = 5, period 2, near the family A orbit returns code 0 |
| D51c | ex_panel.jl "D51 build at K = 2 pi (binary64)" | new small-grid proxy (K = ["2pi"], q_max 1, 16 x 16 grid, rho 1e-10): the build completes, `manifest.ill_conditioned` has a period-1 row with count > 0 and smallest `|2 - t|` < 1e-5, `newton.ill_conditioned` covers it, no accepted period-1 point lies within 1e-5 of (pi/2, 0) or (3 pi/2, 0), `min_separation` >= 10 delta_dup. Full study inputs: stage 04 |
| D51d | same testset | new. No `merged` table, no `sn_trace` input, periodic and control classes are elliptic, parabolic or hyperbolic only, no `SN_CLASS` or `MergedPair` in the module; the base build lists only ill-conditioned rows with count > 0 |
| input validation | ex_inputs.jl AC1 | the four D50 `sn_trace` cases are replaced by one: `sn_trace` is now an unknown key |
| fixtures | ex_helpers.jl `ex_block_default` | `sn_trace` removed again (net change against the stage 02 commit: none) |
| D50 tests | ex_periodic.jl, ex_panel.jl | the D50 merge testset and the D50 build proxy are deleted |

New API: `error_bound(J, F)`, `well_conditioned(J, F, delta_dup)` (exported); `_newton_seed(K, x, p, q, rho, nmax, delta_dup)` returns `(code, x, p, den)`; manifest `ill_conditioned` (`k_index, q, count, min_abs_2_minus_t`) and `newton.ill_conditioned`. The I3 correction of the earlier section stays.

## Amendment D52 (2026-10-17)

Stage 04 review findings (decision D52). Tests added, none of the existing assertions changed:

| Criterion | Test | Content |
|-----------|------|---------|
| D52a | ex_periodic.jl "D52 coordinates, duplicates, every point" | a 256-bit coordinate 2 pi - 1e-78 (and +1e-78) in a solution: stored coordinates all below the binary64 2 pi, the first one exactly 0 for the minus sign, the same orbit order for both signs |
| D52a | ex_panel.jl "D52 panel: ..." | in the base build no control or T, C, S start and no periodic point reaches the binary64 2 pi; no orbit coordinate equals it |
| D52b | ex_periodic.jl (same testset) | duplicate at 0.5 delta_dup refuses naming delta_dup and "period 1"; at delta_dup / 20 it is merged silently |
| D52c | same | period-2 orbit at K = 10 (found by a scan) whose first point meets rho and the second does not: not accepted; a genuine orbit still is |
| D52d | ex_inputs.jl "D52 input checks" | K negative, N_scr not a multiple of 10, N_scr / 10 not a multiple of tau: each rejected naming the key; K = 0 stays valid |
| D52d | ex_inputs.jl "D52 SELF rule keeps the padding..." | a header cell with extra blanks: the independent hash keeps them, the module agrees, differs from the fixed-padding hash, and a padding change refuses |
| D52e | ex_panel.jl "D52 panel: ..." | K = 0 R decimal text equals 2 pi a / b at 256 bits; manifest `stablerngs_version` and `julia_version`; a path outside the repository is stored as `<outside repository>/name` (no drive letter, no `\`), one inside as a relative path (`_repo_path`); a refusal names the K index (delta_dup = 0.5 gives "K index 2") |

L5 (conditioning at the primitive period) is covered by construction in `collect_orbits` (only reduced solutions are re-tested; the D51 tests are unchanged). Internal names used by the tests: `_repo_path`.

## Amendment D53 (2026-10-18)

Second scope of the module: the study runner and the run store (spec Amendment D53 with the owner decisions P10 to P25; preregistration Amendment A4). Tests are added; no existing assertion or helper is changed. Stage 02 for the amendment, RED.

### Files

New files in `test/experiments/`, registered at the end of `runtests.jl` in this order:

| File | Holds |
|------|-------|
| `ex_run_helpers.jl` | fixtures (panel, run blocks `:small`, `:full`, `:alt`, `:noref`, `:c20`, `:c40`, `:big`), TOML emitter with a chosen key order, hooks (`ExKill`, fake clock, fault injection), canonical read-back bytes, reference code written from the spec (recording grid at 1024 bits, Cartesian product with merge, backend table, direct estimator calls, c factor at 256 bits) |
| `ex_run_inputs.jl` | API export check, D53a (65 malformed blocks, 4 file-level refusals and a zero-item plan), D53r (real A4 block, source scan) |
| `ex_plan.jl` | D53b, D53c (hashes, 1000 seeded items, code version), D53d, D53g (planning part), D53h |
| `ex_chunks.jl` | deviation frame, D53e, D53f, D53g and D53i (three full-fixture campaigns), D53r (second block), D53s, D53t, D53v |
| `ex_store.jl` | D53m, D53n |
| `ex_resume.jl` | D53o |
| `ex_health.jl` | D53j, D53k, D53l |
| `ex_manifest.jl` | D53p, D53u, D53x (proxy) |
| `ex_pilot.jl` | D53q |

48 testsets (44 top-level at run time, D53a expands to 65 nested cases), about 380 `@test` expressions in the source before loops.

### Conventions

- Seeds: `ex_s53(letter, sub) = 20261012 + 28000 + 50 (letter index) + sub`, letter = the criterion letter; every random draw uses `StableRNG`.
- Fixtures are generated by the helpers, never copied from the study. The panel file is written by `ex_write_panel` (not by `build_panel`), so the suite does not pay for a panel build. Orbits: 12 drawn in cells (k1,T), (k2,C), (k3,S) at K in {0.5, 1.5, 2.5} (ids 1 to 12), three controls (13 elliptic fixed point at K = 1.5, 14 hyperbolic fixed point at K = 2.5, 15 Y5 with mu = (3 + sqrt 5) / 2), S_D = the first two of each cell plus the controls (9 orbits), S_L = orbit 1, two extra starts from the block (ids 16 and 17).
- Run blocks (dictionaries of the `[run]` table, written to a fixture preregistration by `ex_emit_run`, which fixes the textual key order):

| Block | Arms | Items | Chunks | Use |
|-------|------|-------|--------|-----|
| `:small` | main (P, L1, L5, h1_check), tau (S_D, L4, tau 1 and 2), h4f (L5), h4d (Double64 L5, horizon 40) | 52 | 18 (6 launch groups) | health, caps, resume, store, manifest, pilot |
| `:full` | all nine methods, merges (dup, dirs, epsw, tauw), wrapped, h4 Float64 and Double64, BigFloat on orbit 1; horizons 100 and 200 | 223 | 76 | series, direct call, thread independence, Y5, rerun |
| `:alt` | differs from `:small` in every value of R1 to R5 (tau 2, eps 1e-6, direction 0.3 + pi/5, other grid, fractions, bounds, backend, budget, k19, pilot) | 66 | 22 | D53r |
| `:noref` | main (L1) and Double64 on the extra starts without a Float64 counterpart | 17 | 5 | setup check "no reference" |
| `:c40`, `:c20` | 9 methods x 4 cells + 4 extra-start chunks; 5 methods x 4 cells | 143, 75 | 40, 20 | stop rule |
| `:big` | one cell of 40 orbits (panel `:big`, no control) | 40 | 1 | fail_fraction boundary |

- Control bound of the fixtures is 0.05 (study value 1e-8): at horizons of 100 to 200 steps the bias ln(c) / n of the K = 2.5 hyperbolic fixed point at direction pi/4 is 6e-4, so a bound of 1e-8 would stop every fixture campaign (this is P17 at fixture scale, not a defect). Injected control faults add 1.0.
- Launch capacity of all comparisons is 64 orbits unless a test sets it (the `chunk_size` attribute then does not depend on the free memory of the host); thread override and dirty-tree override are passed by the `ex_campaign` wrapper because the repository under test is dirty and the suite runs on 4 threads while a fixture block may name another k19 value.
- Reference code (independent of the module): the recording grid of R2 item 1 at 1024 bits (`ex_ref_grid`), the Cartesian product and merge of R1 items 2 and 3 (`ex_ref_items`), the backend table of R4 (`ex_expect_backend`), the direct estimator call of O9 (`ex_direct`, lower-layer API only: `propagate` with `W0`, `propagate_shadow_orbit`), direct iteration of the map (`ex_iter_states`), the exact finite-time exponent of a linear map at 256 bits and the factor c (`ex_lin_lambda`, `ex_c_factor`), the platform SHA-256 over many texts in one process (`ex_sha256_many`). All were run against throwaway stubs in the scratchpad (grid counts 201 and 221, fixture counts, TOML round trip of the emitter in both key orders, direct calls for all methods and precisions, Y5 error 0 against bound 2e-15).

### New dependencies

- `HDF5` (package, `[deps]` and `[compat]` of `Project.toml`): required by the store. The tests never `using HDF5`: they read and write only through `read_chunk`, `write_chunk` and `chunk_layout`, so the RED failure is a missing Chaoslab function. D53u asserts that `HDF5` is a declared dependency and that every package imported under `src/Experiments/` is declared.
- A JSON reader and writer for the manifest and the pilot report: a package (JSON3, JSON) or a small writer in the module, stage 03 chooses; the tests go through `read_json`. The hash library is `SHA` (already a dependency); `Dates` (UTC strings) must be declared if used.
- No test dependency is added: the suite uses `Test`, `StableRNGs`, `TOML`, `StaticArrays`, `LinearAlgebra`, the platform `sha256sum` (fallback `certutil`) and `git`.

### New API (all in `Chaoslab.Experiments`, exported through `Chaoslab`; checked for collisions against all exports of the lower layers: none)

| Name | Contract tested |
|------|-----------------|
| `run_block(dict)`, `read_run_block(prereg_path)` | validate the `[run]` table (string keys, as parsed from the TOML) and return an object; `ArgumentError` naming the key, before any computation. `read_run_block` first applies the E18 check, reads LF and CRLF files, takes the `run` table of the TOML block that has one |
| `block_text(rb)`, `block_hash(rb)` | canonical text of the parsed block (independent of the textual key order of the file) and its SHA-256 (hex) |
| `plan_run(prereg, panel; code_version=nothing, defaults=nothing, ntasks=nothing)` | the plan: `.items`, `.chunks`, `.counts (items, chunks)`, `.steps`, `.hash`. Errors: header hash, panel hash outside the accepted list, block errors, zero items. `code_version` defaults to `code_version()`; `defaults` is the path of `numerics-defaults.toml` (default: the repository file) |
| item (NamedTuple in `plan.items`) | `id, orbit, system, param, x0, p0, run_seed, orbit_seed, method, precision, horizon, tau, eps, direction, coordinate_mode, vectors, grid_sha256, code_version, hash_version, hash, arms, design_class, cell`. `precision` is the label with bits (`Float64`, `Double64`, `BigFloat(256)`); `x0, p0, param, direction` are texts; `eps` is `nothing` except for L2, else the text `string(Float64)`; `system` is `standard` or `linear` (`param` is K or mu); `arms` lists arm names in block order |
| `item_text(item)`, `item_hash(item)` | LF text of the 18 hashed fields, one `name=value` line each in the order `orbit, system, param, x0, p0, run_seed, orbit_seed, method, precision, horizon, tau, eps (L2 only), direction, coordinate_mode, vectors, grid_sha256, code_version, hash_version`; hash = SHA-256 of that text. Extra fields of the item are ignored |
| chunk (NamedTuple in `plan.chunks`) | `ordinal, key, hash, cell, run_type (method, precision, horizon, tau, eps, direction, coordinate_mode), items (item ids), orbits (orbit ids), arms`; cell is `k<k_index>:<class>`, `controls` or `h4` |
| `chunk_text(plan, ordinal)` | LF text whose SHA-256 is the chunk hash: the key, the sorted item hashes, the values that decide the status (the three health multipliers of the defaults, `fail_fraction`, `control_bound`, `drift_bound`, `setup_check_tol`) |
| `plan_text(plan)` | canonical bytes of the plan (counts, chunk table with hashes, panel SHA-256, block SHA-256, defaults, code version); no path, host, time or preregistration file hash; `plan.hash` is its SHA-256 |
| `plan.steps` | `arms[name] = (items_before, steps_before, steps_after)`, `precisions[label] = (steps_before, steps_after)`, `total_before`, `total_after`, `saving`; "after" assigns a merged item to its first arm |
| `record_grid(N, tau; points_per_decade, first_steps, extra_fractions)`, `grid_hash(grid)` | R2 item 1; hash is a 64-digit hex SHA-256 of the canonical grid text |
| `deviation_frame(T, direction_text, k)` | `SMatrix{2,k,T}`: first column (cos a, sin a) with a evaluated at 256 bits, second column the counterclockwise quarter turn `(-W[2,1], W[1,1])` exactly |
| `code_version(root=<package root>)` | content identifier (hex) of the files under `src/` and the lock `Manifest.toml`; not of other files |
| `launch_capacity(free_bytes; f, M, reducer, columns, grid_steps)` | `floor(f free / (M + reducer + 8 columns grid_steps))` |
| `launch_groups(plan; capacity)` | consecutive chunks of one run type up to the capacity: `(chunks, orbits, launches)`; a chunk larger than the capacity gives `launches > 1` |
| `resolve_run_backend(request, T, method; threads, record)` | `(backend, device, reason, note)`; `record` is `nothing` or `(threads, gpu_faster)`; the device is `Foundation.DEVICE[]` |
| `cpu_only_method(id)` | true for L6 (library Householder path) and false for the other ids tested |
| `backend_table(plan; threads, record)` | `Dict{(precision label, method) => (request, backend, device, reason, note)}` |
| `RunHooks(; clock, kill, mutate, observe)` | test hooks, see below |
| `run_campaign(prereg, panel; store, manifest, threads, thread_override=false, allow_dirty=false, repo=nothing, code_version=nothing, defaults=nothing, capacity=nothing, free_bytes=nothing, order=:plan, stale=:stop, retry_failed=false, cap_override=String[], device_record=nothing, prior_record=nothing, hooks=RunHooks())` | returns `(status, reasons, ran, skipped, failed, paused, stale, manifest, plan)`; refusals at start throw `ArgumentError` (nothing written); stops and pauses return a status |
| `read_chunk(path)`, `write_chunk(path, attrs, orbits)`, `chunk_layout(path)` | store reader and atomic writer, see "Store contract" |
| `read_json(path)` | parsed JSON (objects as `Dict{String,Any}`, integers as `Int`, other numbers as `Float64`) |
| `run_pilot(prereg, panel; out, threads, thread_override, allow_dirty, repo, code_version, capacity, device_record, prior_record, hooks)` | returns `(report, path, starts)`; writes `<out>/pilot-report.json` and the pilot store `<out>/store/chunk-NNNNN.h5` |
| `rerun_check(prereg, panel, store; code_version, threads, thread_override, allow_dirty, sample=nothing)` | CPU reference rerun of `[run.verify].rerun_sample` items per arm; vector of `(item, arm, backend, bitwise, max_abs_diff)` |
| `exit_status(status)`, `cli(args; io=stdout)` | `0` only for `complete`; `cli` returns the exit code of `panel`, `run`, `pilot` |
| `default_store(prereg; root=<repo>/data)` | `<root>/<study slug>` |
| `hot_loop_bytes(method; T=Float64)` | bytes allocated by the recording loop of one orbit after warm-up |

### Contracts fixed by the tests

- Status strings (campaign): `complete`, `complete with failed chunks`, `stopped: control bound`, `stopped: failed chunks`, `stopped: wall cap`, `stopped: preregistration changed`, `stopped: panel changed`, `paused arms`. Arm status in the manifest: `complete`, `paused: cost cap`. Chunk status in the manifest: `ok`, `failed`, `pending`, `paused`. Setup check in the manifest chunk entry: `ok`, `failed`, `no reference`, `not applicable`.
- Reasons (substrings): `non-finite` with `orbit <id>`, `diagnostics exceeded`, `setup check`, `control bound` with `orbit <id>` and the method id. Flags: `diagnostics exceeded`, `drift`, `excluded`. Exceedance and drift are strict (`>`); the failure fraction rule is a count strictly above `fail_fraction x n`.
- Exit codes: 0 complete, 1 refusal or usage error (message on `io`), 2 complete with failed chunks, 3 stopped, 4 paused arms. `cli`: `panel <prereg> --out <file>`; `run <prereg> <panel> --store <dir> --manifest <file>`; `pilot <prereg> <panel> --out <dir>`; options `--threads N`, `--thread-override`, `--allow-dirty`, `--repo <dir>`, `--code-version <text>`, `--capacity N`, `--cap-override a,b`, `--stale move`, `--retry-failed`. `bin/chaoslab.jl` is at most 12 code lines, calls `Chaoslab.Experiments.cli(ARGS)` and exits with its value.
- Directory names inside a store: `aside/` (a file replaced by a rerun or `retry_failed`), `stale/` (files moved by `stale = :move`); temporary files end in `.tmp` and sit in the store directory; they are listed in `manifest["removed_temporaries"]` at the next start and removed.
- Order of processing: the plan order; `order = :reverse` processes the chunks in reverse plan order; a launch group never mixes run types.

### Test hooks (D53l, D53n, D53o, injected faults)

`RunHooks(; clock=nothing, kill=nothing, mutate=nothing, observe=nothing)`; every field optional; the module calls a hook only through this struct.

| Hook | Call | Contract |
|------|------|----------|
| `clock(event, info) -> Float64` | events `:session_start`, `:group_start`, `:group_end`, `:session_end` | the only source of time (seconds since the Unix epoch, default `time()`); a group's wall seconds are `clock(:group_end) - clock(:group_start)`; UTC strings of the manifest come from it; for group events `info = (group, chunks, arms, orbits, steps, backend)` with `steps` the orbit-steps of the group and `arms` the union of the arm names of its chunks; the wall cap is checked before each group from the manifest's sessions plus the current session |
| `kill(point, info)` | `:group_start` with `info = (group, chunks)` before the input checks and the cap checks of that group; `:before_data`, `:during_data`, `:after_data`, `:before_rename`, `:after_rename`, `:chunk_done` with `info = (ordinal, path, chunks_done)` | called from the writer, which is the main task; temporary file created before `:before_data`, half of the orbit groups written at `:during_data`, closed and read back at `:after_data`, `complete` set at `:before_rename`; a thrown exception propagates unchanged (no catch, no cleanup, no wrapping); side effects are allowed (D53p changes an input file at `:group_start`) |
| `mutate(info, orbits)` | after a chunk attempt is computed, before the health checks | `info = (ordinal, attempt, backend, chunk, items, arms)` with `backend` the symbol of the attempt (`:cpu` on the rerun); `orbits` is the vector of orbit records below; arrays and dictionaries are mutated in place |
| `observe(info, attrs, orbits)` | after checks and flags, just before the write | `info = (ordinal, attempt)`; the file read back equals what was observed, bit for bit |

Orbit record (also returned by `read_chunk` and accepted by `write_chunk`): `(id, attrs, t, state, winding, lyap, diagnostics, thresholds, first_exceedance, cost)` with `t::Vector{Int64}`, `state::Matrix{Float64}` (n x 2), `winding::Union{Nothing,Matrix{Int64}}` (wrapped mode only), `lyap::Dict{String,Matrix{Float64}}` keyed by method, `diagnostics::Dict{String,Vector{Float64}}` running maxima keyed `det, symp, orth, sum, pair`, `thresholds::Dict{String,Float64}`, `first_exceedance::Dict{String,Int}` (0 = none), `cost::Dict{String,Vector{Float64}}` = `[steps, vectors, wall_seconds, thread_seconds, resident_bytes]` per method. Diagnostics present: L1 `det, symp`; QR family (L3, L4, L4b, L5, L5b, L6) `det, symp, orth, sum, pair`; L9 `det, symp, sum, pair`; L2 none. `resident_bytes` is per orbit and does not depend on the launch capacity (I12).

### Store contract (D53m)

`read_chunk(path)` returns `(attrs::Dict{String,Any}, orbits)`; string lists are `Vector{String}` (empty when none); `complete` and `pilot` are `Bool`. Root attributes: every name of the table "Root attributes" of `schema/run-store.md` except `python_version`; `perturbation` only for L2. `chunk_layout(path)` returns `Dict{path => (eltype = "Int64", size = (n,))}` read from the HDF5 file: `t` Int64 (n), `state` Float64 (n, 2), `winding` Int64 (n, 2) only in wrapped mode, `lyap/<method>` Float64 (n, k), `diagnostics/<name>` Float64 (n), `cost/<method>` Float64 (5), nothing under `/grid`. File names `chunk-NNNNN.h5` with the zero-padded ordinal of the plan. Orbit attributes: `system, params, ic, class_label, seed, item_hash, design_class, flags, steps_recorded`; `seed` is the per-orbit seed (text or integer).

### Manifest contract (D53p)

Top-level keys: `study, schema_version, plan_sha256, plan_counts (items, chunks, steps_before, steps_after), status, reasons, sessions (git_sha, clean, start_utc, end_utc, threads_used), git (sha, clean), versions (language, packages_sha256, hdf5, module), host (cpu, cores), threads (used, available), backend_table (precision, method, request, backend, reason, note), device, device_record, prior_record, prereg (sha256_start, sha256_end, header), panel (sha256_start, sha256_end, build_hash), block (text, sha256), defaults, launch (free_bytes, f, capacity), chunks, arms, wall (total_seconds, cap_hours), overrides, removed_temporaries`. `device_record` and `prior_record` are objects `(threads, cpu_ns_per_step, gpu_ns_per_step, gpu_faster, date)` or the text `absent`. Chunk entries: `ordinal, key, hash, arms, status, attempt, backend, fallback_reason, orbits, steps, wall_seconds, first_attempt_reasons, flags (diagnostics exceeded, drift, excluded), setup_check`. Arm entries: `steps, wall_seconds, thread_seconds, cost_ns_per_orbit_step, budget_ns, status`. Overrides: `dirty (paths, diff_sha256)`, `threads (used, k19)` only when the thread count differs from k19, `cap` (arm names).

### Criterion to test

| Criterion | Test (file: testset) | Sample | Pass |
|-----------|---------------------|--------|------|
| API | ex_run_inputs: "API exported through Chaoslab (D53)" | 30 names | exported by the submodule and by `Chaoslab` |
| D53a | ex_run_inputs: "D53a block validation" | 65 malformed blocks: missing sections and keys (16), unknown keys (4), unknown ids and requests (7), empty lists (4), duplicate arm name, horizon not a multiple of tau, N / 10 not a multiple of tau, extra fractions (4), grid integers (4), fail and stop fractions (4), safety, cost factor, wall cap, control_bound, drift_bound, setup_check_tol, k19 threads, rerun_sample, setup_check_steps (2), duplicate h4 label, pilot (2), accepted list (2), h1_check type, eps, tau, missing budget | each `ArgumentError` names the key |
| D53a | ex_run_inputs: "D53a refusals before any computation, nothing written" | preregistration hash not equal to its header, panel hash outside the accepted list, thread count differing from k19 without override, malformed block in a file, zero-item plan | each refused, no store directory, no manifest |
| D53b | ex_plan: "D53b plan on fixture small / alt / full" | hand counts 52 and 66, reference product with merge for three blocks | item and chunk counts, ids 1..M, key set and arm lists, order (precision, first arm, orbit), steps per arm before and after, saving, chunk membership, plan bytes identical for ntasks 1, 4 and all and for the reversed textual key order |
| D53b | ex_plan: "D53b merged items list every arm" | `:full` | items of four, two and three arms; chunk keys and hashes unchanged when arms are renamed |
| D53b | ex_plan: "D53b study block on a synthetic panel of the study caps" | the real A4 block, 1100 / 200 / 100 orbits, plan only | item count, steps per arm equal the reference, main arm 1100 x 9 x 10^7 |
| D53c | ex_plan: "D53c hashes" | alt fixture | hash equals the text hash, 25 items by the platform tool, 17 field cases plus eps, exclusions (backend, k19, arm names, ntasks), code version, chunk hash with four status values, chunk text |
| D53c | ex_plan: "D53c independent hash on 1000 seeded items" | 1000 random items | module hash = platform `sha256sum` of the module text (one process) |
| D53c | ex_plan: "D53c code version" | scratch tree | changes with `src/` and the lock only |
| D53d | ex_plan: "D53d recording grid" | N in {1e3 .. 1e7}, tau in {1, 2, 4, 8, 16} | 0 differences against 1024 bits, 201 and 221 points, distinct grid hashes |
| D53e | ex_chunks: "D53e series content" | `:full` campaign, 223 items | grid, shapes, diagnostics sets, monotone maxima, thresholds, finite, dtypes, lifted state 0 ulp, wrapped state and winding exact, cost record, attributes |
| D53f | ex_chunks: "D53f direct call (O9)" | 5 seeded grid steps per item, all items of the run with capacity 64, a third of the items of the runs with capacities 1 and 7 | lambda equal to the direct estimator call, 0 difference |
| D53g | ex_plan: "D53g chunk ids, keys and launch capacity" | 3 free-memory values, f = 1/2 and 1/4 | exact formula, halving, groups partition the plan, ids and hashes unchanged |
| D53g | ex_chunks: "D53g stored datasets bit-identical ..." | capacity 1 and reverse order; capacity 7 | canonical datasets equal the base campaign |
| D53h | ex_plan: "D53h backend resolution (R4)" | 3 precisions x 3 requests x 4 device states x 4 records x 2 reducers | equals the written table, no tenth reason, thread-count note, plan table |
| D53i | ex_chunks: "D53g ...; D53i threads" | 1, 2 and 4 threads, all threads on the small block | datasets bit-identical, thread count in the manifest |
| D53j | ex_health: "non-finite values", "diagnostics fraction", "exact-exponent controls", "setup check and drift" | NaN, Inf; 40 orbits at fail_fraction 0.05, 0.1, 0.25 (count at the limit and one above); controls in h1_check and another arm, exponent zero; setup check at 2 and 0.5 setup_check_tol, no reference; drift at bound and bound (1 + 1e-9) | as in the criterion |
| D53k | ex_health: "D53k failure and rerun" | transient and persistent fault, `:c40` with 2 and 3 failed chunks, `:c20` with 1 and 2 | attempt 2 on CPU, reasons, stop at the strict count, manifest statuses sum to the plan (I17) |
| D53l | ex_health: "D53l wall cap ...", "D53l first-chunk cost cap ..." | fake clock 150 s per group against 450 s; costs of 2.01 and 1.99 times the line | stop before the fourth group, resume adds the sessions; pause at 2.01, continue at 1.99, override resumes and is recorded |
| D53m | ex_store: "D53m store layout", "D53m write and read back bit for bit" | `:small` and `:alt` stores, observe hook, special values | every attribute and dataset of R10 with dtype, file names, schema document, read-back equals what was written |
| D53n | ex_store: "D53n atomic write killed at 20 seeded points" | 20 (chunk, point) pairs, each point four times | no incomplete final file, temporaries listed and removed, chunk recomputed, store equals the reference |
| D53o | ex_resume: (a), (b), (c), (d) | finished store; stale by code version and by fail_fraction; 10 seeded k with another thread count; failed chunk | 0 chunks and 0 files touched; stale refused and with the option moved to `stale/`; 0 differences and equal SHA-256; failed final, retried on request, old file in `aside/` |
| D53p | ex_manifest: three testsets | scratch repository, fake records, changed inputs | every field of R7, clean flag, refusals on tracked change and untracked file, override recorded, input change stops with a resumable store |
| D53q | ex_pilot: "D53q pilot" | `:small`, fake clock 150 ns per orbit-step | isolation, marked files, starts at least 1e-6 from panel starts and deterministic, report fields, projection equals steps x measured cost within 1e-9 relative, later study run bit-identical, dirty override recorded |
| D53r | ex_run_inputs: "D53r ..."; ex_chunks: "D53r the runner with the second fixture block" | real A4 block; two blocks differ in every value; `:alt` campaign (grid, direct call, diagnostics, 1 and 3 launch capacity) | the real block is accepted; no distinctive number or string of the study block in the new module files |
| D53s | ex_chunks: "D53s Y5 and exact exponents (O11)" | Y5 and the K = 2.5 hyperbolic fixed point, 8 and 7 methods, every grid step of horizon 200 | `abs(lambda - exact) <= B_S / n` (form of D35) with the exponent from 256 bits; asymptotic form ln mu + ln(c) / n for n >= 20 |
| D53t | ex_chunks: "D53t CPU reference rerun (O12)" | rerun sample 3 per arm, 2 and 1 threads | sample size, same sample for both thread counts, CPU items bitwise |
| D53u | ex_manifest: "D53u layering and declared dependencies", "D53u entry point" | Project.toml, imports, script inspection, `cli`, one subprocess | HDF5 declared and all imports declared; script is at most 12 lines without numerics; exit codes; the script with no arguments exits nonzero |
| D53v | ex_chunks: "D53v time and memory of the run itself" | nine methods; the largest chunk file | zero bytes after warm-up; writer allocation below series bytes + 64 MB |
| D53x | ex_manifest: "D53x isolation ..." | default store of the fixture | named `<data>/ex-fixture`, empty after the suite |

### Stage 04 mapping and unit proxies

| Criterion or part | Why not in the package suite | Unit proxy here |
|-------------------|------------------------------|-----------------|
| D53b [full]: Budget table rows and totals with the real panel | needs the real panel file | plan only with the real A4 block and a synthetic panel of the caps; counts equal the reference and 1100 x 9 x 10^7 |
| D53f: all nine methods at Double64 and BigFloat | suite time (D38 policy) | Double64 and BigFloat carry L5 only; L6 is Float64 only by construction; the full product runs in `verify/` with the same assertions |
| D53f chunk sizes 1, 3 and all | suite time | capacities 1, 7 and all on the full fixture, 3 on the second block |
| D53h with a real device | needs the GPU ([local]) | simulated devices; the record resolution on the local device in D53w |
| D53i at the process level (`julia -t 1/4/N`) | needs separate processes | task counts 1, 2, 4, all inside one process |
| D53m: the independent reader (O13) | Python or HDF5 tools outside the package | read-back through the module, dtypes through `chunk_layout` |
| D53q factor 2 against a measured run of the real arms | timing noise | injected clock: projection equals steps x measured cost within 1e-9 |
| D53s on the real arms at 1e7 | long run | the same form at horizon 200 |
| D53t on the device | [local] | CPU items only |
| D53u: script run as a subprocess for each command | compile time | `cli` calls plus one subprocess with no arguments |
| D53w reduced campaign, D53x on the real run | stage 04 by the spec | none (D53x: the default store is empty) |
| O14 independent plan and hash script in `verify/` | stage 04 | independent hashing here (platform tool) |

### Ambiguities and choices made by the tests

1. Run-type nesting (R1 item 4): the spec orders items by precision, arm and "run type in block order" without naming the nesting of horizon, mode, direction, tau, eps and method. The tests check precision-major, then the first arm, then the orbit order inside a run type, and the exact set of items.
2. Plan hash and the preregistration: I11 lists the preregistration bytes among the inputs, D53b requires equal plan bytes for another textual order of the tables. The tests require the plan text to hold the panel SHA-256 and the block SHA-256 but not the preregistration file hash (the manifest holds it).
3. Setup check span: "the first setup_check_steps grid steps" is read as grid entries with n <= setup_check_steps.
4. K19 gate: applied to the request `auto` only; an explicit `gpu` request on a functional device resolves to the device without a record.
5. Code version: a content identifier of the working-tree files under `src/` and the lock (the spec says "committed content"); the tests change files without committing.
6. Fixture size: three controls instead of two (an elliptic fixed point with exponent zero and a hyperbolic fixed point at K = 2.5 are both needed); Double64 and BigFloat arms carry L5 only.
7. Control bound 0.05 in the fixtures (see Conventions).
8. Exit codes other than 0 are fixed by the tests (2, 3, 4); the spec only requires nonzero.
9. Stop rule granularity: the failed-chunk stop is taken at a launch-group boundary; the tests put the failing chunks in different groups and bound the last chunk run by the end of the group that holds the third failure.
10. D53r source scan: the files of the first scope (panel builder) are excluded from the scan, because they hold the literal 1e9 for another purpose; numbers with at least four significant digits and values of at least 1e5 of the real block are searched as numeric literals in the other files of the module.
11. The thread override flag is required by `run_pilot` and `rerun_check` too, because they resolve the thread count by the same rule.
12. Existing suite: the AC2 testset "frozen p1-le-benchmark" (`ex_inputs.jl` line 82) errors in this working tree before any D53 test is reached: the working copy of the preregistration has CRLF line endings (index LF, `core.autocrlf = true`), and that test matches ```` ```toml\n ```` on the raw text. With an LF copy the same testset passes (35 passes in AC2 instead of 31 and one error, so the baseline 2632 is restored). Not changed here; `read_run_block` must read both line endings, as `check_prereg` does.
13. Suite time: not measurable before the module exists; the estimate is about 60 s of campaigns (three full-fixture campaigns of 76 chunks, about 120 small-fixture campaigns of at most 18 chunks) plus compile time of the nine methods at Float64 and of Double64 and BigFloat L5 already paid by the other suites; stage 03 measures it against the 120 s ceiling and moves cases to `verify/` (D38) if it is exceeded.

### RED log

Command: `julia --project -t 4 -e 'using Test, Chaoslab; @testset "experiments" begin include("test/experiments/runtests.jl") end'` (Julia 1.13.2, 4 threads, 1 min 23 s including the existing suites). Result: `experiments | Pass 2628 | Fail 12 | Error 61 | Total 2701`.

- Existing suites: 2628 passes and 1 error. The error is the pre-existing one of ambiguity 12 (CRLF in the working tree; unrelated to D53); with an LF copy of the preregistration the same testset passes and the count is the 2632 of the baseline. No other existing testset changed.
- New: 44 testsets (48 in the source, D53a counted once), Pass 0, Fail 12, Error 60.
- Errors (60): 59 `UndefVarError` in `Chaoslab.Experiments`, namely `run_campaign` (14), `plan_run` (14), `hot_loop_bytes` (9), `launch_capacity` (7), `RunHooks` (5), `read_chunk` (2) and once each `run_block`, `read_run_block`, `item_text`, `record_grid`, `deviation_frame`, `resolve_run_backend`, `code_version`, `default_store`; 1 `SystemError` opening the missing `bin/chaoslab.jl`.
- Fails (12): 2 export checks (names not defined, ex_run_inputs "API exported"), 8 `ex_rejects` expressions that are false because the call raises `UndefVarError` and not `ArgumentError` (D53a refusals 7, D53p clean tree 1), 1 `HDF5` not in `[deps]` (D53u layering), 1 `bin/chaoslab.jl` missing (D53u entry point).
- No parse errors, no errors inside helpers: every fixture, writer and hook builder ran (the fixtures and files are generated before the first missing name).
- Not run against an implementation: the code behind the first missing name of each testset (all campaign-level testsets). Checked in the scratchpad against throwaway stubs (not in the repository): `ex_ref_grid` (201 and 221 points, 77 assertions of D53d), the product with merge (counts 52, 66, 223, 17, 143, 75, 40, hand counts agree), the TOML emitter in both key orders (round trip equals the dictionaries), `ex_c_factor` and `ex_lin_lambda` against the direct `propagate` (Y5 error 0, fixed point within the bound), `ex_direct` and `ex_iter_states` for all nine methods at Float64, Double64 and BigFloat in lifted and wrapped mode, the deviation-frame testset (36 assertions), the code-version, launch-capacity and backend-matrix testsets against stubs built on `Foundation.resolve_backend` (matrix of 288 cases agrees with the written table), `ex_sha256_many` (1000 texts in one process).

### Correction during D53 stage 02 (2026-10-18)

`ex_inputs.jl` AC2 "frozen p1-le-benchmark": the real preregistration text is read with CRLF normalised to LF before the regex and hash helpers. A Windows checkout with `core.autocrlf` writes CRLF, and the block regex then found nothing; the module hash rule already normalises (E18).

### Corrections during D53 stage 03 (2026-10-19)

Four test defects found by the implementation, fixed in the tests (no src change):

- `ex_run_helpers.jl` `ex_sys_x` and `ex_chunks.jl` D53e: the Y5 control (linear map) has no torus; in wrapped mode it runs in plane coordinates with zero winding counts.
- `ex_health.jl` D53l: the wall-cap fixture sets `first_chunk_cost_factor` to 1e9 so the first-chunk cost cap (its own testset) does not pause the arm first.
- `ex_manifest.jl` D53p: the restore writes back a copy of the original bytes (`String(orig)` had emptied the buffer).
- `ex_pilot.jl` D53q: the injected clock starts at 0, since binary64 spacing at 1.7e9 s exceeds the injected durations and made rtol 1e-9 unreachable.

Result: experiments suite 4300 of 4300.

## D53 device path (return of the runner to stage 03, 2026-10-19)

The owner sent the D53 runner back to stage 03 to add the device path for the Float64 kernel methods. Stage 02 role first: new file `test/experiments/ex_device.jl` (registered in `runtests.jl`, last include); no existing assertion changed. The package suite has no GPU, so the device is simulated by `ExHookDev`, a device type whose backend is the KernelAbstractions CPU backend (the kernel CUDA would run executes in the test), with a hook before every launch (`Tangent._before_launch`), a one-wave record value, a free-memory figure and a compile flag. The real device is stage 04 (`verify/experiments-device.jl`).

New interface under test: `Chaoslab.Experiments.device_records(ctx, items; hook = true) -> (recs, prov)`; `recs === nothing` when the group falls back, and `prov` holds `backend`, `device`, `reason`, `gpu_chunks`, `chunk_size`, `launch_steps`, `launches`. Campaigns and pilots on a present device record these per chunk (`backend`, `device`, `backend_fallback_reason`, `gpu_chunks`, `chunk_size`, `steps_per_launch`, `launches_per_chunk`).

| Testset | Assertions | What it checks |
|---------|-----------|----------------|
| methods with a kernel path | 10 | the recorder state is isbits exactly for the methods that resolve to the device (L1, L3, L4, L4b, L5, L5b, L9; L2 through `ShadowEnd`); L6 (library QR) is the only CPU-only method |
| records equal the CPU loop on the KA CPU backend | 4 | every run type of the full fixture at Float64 for the eight kernel methods (lifted and wrapped, tau 1, 2, 4, directions, eps, the Y5 control in the group): the device records equal `compute_records` bit for bit (t, state, winding, lambda, diagnostics, thresholds, first exceedance, resident bytes); one launch of the full horizon |
| relaunch boundaries not aligned with grid steps | 6 | forced launch lengths 1, 7 and 13 (tau 1) and 28 (tau 1, 2, 4): records identical to the CPU loop, `launches == cld(N, L)`, the hook runs once per launch and batch; a length that is not a multiple of tau is refused (`ArgumentError`) |
| chunk size from free device memory | 3 | batches from the free memory (`free = 8000` gives batches smaller than the group, one batch per system type with plenty), records unchanged |
| a failing orbit is recorded, not thrown | 8 | a state corrupted between launches (launch 2: failure in a segment that ends on a grid step; launch 16: failure in the tail of a launch that holds no grid step, recorded at the next grid step): NaN rows from that grid row, finite and bit-equal rows before it, the message names the state and the step, the other orbits untouched |
| fallback reasons of a group | 5 | out of memory (fourth reason), compile error (third), lost device (ninth, the device is dropped), launch over the budget (eighth, `ns = 1e9`), an unclassified exception is rethrown |
| mixed backend table, records and provenance of a campaign | 236 | full fixture, device present, record at the run's thread count: Float64 rows of eight methods `gpu`, L6 `cpu` with "reducer is CPU-only", Double64 and BigFloat `cpu` with an empty reason; every chunk file equal bit for bit to the CPU campaign (`ex_store_canon`); per chunk `backend`, `device`, reason, `gpu_chunks`, `steps_per_launch`, `launches_per_chunk`, `chunk_size`; `rerun_check` on the device store (O12): bit for bit on the KA CPU backend |
| relaunch inside a campaign | 19 | forced launch 14 on the small fixture: store equal to the CPU campaign, `steps_per_launch == 14`, `launches_per_chunk == cld(N, 14)` |
| fallback reasons per pair in a campaign | 9 | out of memory in the first launch only (that group CPU with the fourth reason, later groups return to the device), lost device (ninth reason for every Float64 chunk), compile error, watchdog; the CPU records equal the reference store |
| K19 record thread count against the run thread count | 5 | record at 8 threads, run at 4: `cpu`, seventh reason, note names the mismatch; `gpu_faster` false: seventh reason; record at the run's thread count: `gpu`; an explicit `gpu` request needs no record |
| failed chunk reruns on the CPU, cost cap uses the device line | 6 | a fault on the device attempt: attempts logged `(1, :gpu)`, `(2, :cpu)`, file attempt 2 with `backend = cpu` and the fifth reason; 100 ns per orbit-step passes the CPU line and pauses the arm on the device line (`ns_gpu x safety`) |
| pilot on the device | 4 | cost rows `gpu` for Float64 and `cpu` for Double64, one worker for the device (thread seconds equal wall seconds), chunk files with `backend` `gpu` |

Choices: (1) bit equality on the KA CPU backend, the form the tangent-core tests use there; across the real device only backend_agreement holds (stage 04). (2) The simulated device omits hooks at the warm-up launch (`hook = false`), so a fault injected by a test hits a real group. (3) The Y5 control is a linear map and runs in its own batch (a kernel takes one system type), so `gpu_chunks` counts batches per system type. (4) A device fault falls back for that group only; a lost device keeps every later group on the CPU.

### RED log (before the code)

Command: `julia --project -t 4 -e 'using Test, Chaoslab; @testset "experiments" begin include("test/experiments/runtests.jl") end'` (Julia 1.13.2, 4 threads, 2 min 36 s). Result: `experiments | Pass 4349 | Fail 240 | Error 6 | Total 4595`. Existing suites: 4300 of 4300 pass. New part: 12 testsets, 49 passes (the isbits testset, which needs no new code, and the campaign assertions that hold on the CPU path), 240 fails (every chunk recorded as `cpu` where `gpu` is required, launch counts and reasons absent) and 6 errors: `UndefVarError: device_records not defined in Chaoslab.Experiments` in 5 testsets, and one test defect (a two-argument anonymous function over dictionary pairs in the backend-table check) fixed before the code was written. After the code: 4615 of 4615 (315 new assertions).

## Amendment D54 (per-method record on the recording chain, 2026-10-19)

New file `test/experiments/ex_record.jl` (registered in `runtests.jl`, last include); no existing assertion changed. Interface: a record NamedTuple with a `recorder` field (method id to `(threads, gpu_faster, ...)`) is read per method by `resolve_run_backend` and `backend_table`; `Experiments.gpu_record(root)` returns the field from the file.

| Testset | Assertions | Criterion |
|---------|-----------|-----------|
| resolution reads the per-method record | 8 | D54a, D54c: device only for the methods with an entry at the run's threads and `gpu_faster` true; top-level flag ignored; absent method, other thread count (note) and not faster give the seventh reason; L6 the sixth; explicit requests; Double64 and BigFloat; empty table |
| matrix of the resolution with per-method records | 1 (a list of mismatches that must be empty, 3 precisions x 3 requests x 4 device states x 4 record states x 3 methods) | D54b |
| gpu_record reads the layout of the file | 4 | D54d |
| campaign: backend table and chunks follow the per-method record | 21 | D54e |

### RED log

Before the code, `resolve_run_backend` ignored the field: `julia --project -t 4` on the quick runner (helpers plus ex_device.jl plus ex_record.jl): first testset Pass 3, Fail 5 (every case that reads a per-method entry or the absence of one); the remaining three testsets were not reached in that run because a failed top-level testset ends the runner. Running them against the unchanged code is not informative either: `gpu_record` returned no `recorder` field and the campaign used the single record. After the code: 34 of 34 (8, 1, 4, 21). D54f is the verify script.


## Amendment D53 review fixes (stage 03 rework after the stage 04 independent review, 2026-10-19)

Stage 02 role first: the findings H1, H2, M1 to M9 and the cheap LOW items of `experiments-runner-verification.md` ("Independent review") get tests before any code. New file `test/experiments/ex_review.jl` (12 testsets, 108 assertions), registered as the last include of `test/experiments/runtests.jl`. No existing assertion is changed. Two helper constants/calls in `ex_run_helpers.jl` change because the new behaviour makes them necessary (they are not assertions): `EX_ROOT_SKIP` gains `"session"` (the session index differs between a killed-and-resumed store and an uninterrupted one, like `created_utc`), and `ex_campaign` passes `manifest_reset = true` (D53o (a), (b) copy a finished store without its manifest and resume it; M4 now refuses that unless asked, and `ex_review.jl` calls `run_campaign` with `manifest_reset = false` to test the refusal).

New interface under test (all in `Chaoslab.Experiments`): `run_campaign` keywords `retry_control_stop`, `backend_override`, `manifest_reset`; root attributes `dirty`, `session`, `control_stop`; manifest keys `control_stops`, `sessions[i].index`, `overrides.retry_control_stop`, `overrides.backend_table`, `overrides.manifest_reset`; manifest backups `<manifest>.1` to `.3`; internal seams `_move_retry`, `_write_json(...; keep, mover)`, `_fsync`, `_attr_diff`, `_check_threads`; the group info gains `precision`; command-line flags `--retry-control-stop`, `--backend-override`, `--manifest-reset`.

| Finding | Test (ex_review.jl: testset) | Sample | Pass |
|---------|------------------------------|--------|------|
| H1 | "H1: a control-bound stop is not a result" | fixture small, control of chunk L5/controls bumped by 1.0 | file `control_stop = true`, status failed, no `excluded` flag; manifest `control_stops` record; plain resume refused and nothing touched; changed code version gives the stale refusal; `retry_control_stop = true` recomputes (file to `aside/`, override and `retried` recorded, status complete) |
| H2 | "H2: the backend table is compared at resume" | fake device with record, killed after 2 chunks, resumed without device / with the same device / without manifest | refusal naming the table, nothing written; `backend_override` goes on and records the changes; same table accepted; with no manifest the kept chunk written on `gpu` against a CPU table is refused |
| M1 | "M1: renames retry ..." | mover that throws EBUSY or EACCES twice, ENOENT, EBUSY always; four rewrites of a JSON file; two writes to one chunk name | retries 3 calls, ENOENT not retried, failure after `tries`; failed replace leaves the previous file whole; backups `.1` to `.3` newest first; taken chunk name moved to `.old1`, new content at the final name |
| M2 | "M2: root attributes in the read-back ..." | a string attribute with an embedded NUL character (HDF5 strings end at the NUL), `_attr_diff` cases, `_fsync` | write stops naming the attribute, no final file; fsync on a file and an error on a missing one |
| M3 | "M3: the session clock moves ..." | clock that ticks only on `:manifest_write`, killed after 2 chunks | `wall_seconds` of the manifest equals the number of manifest writes |
| M4 | "M4: chunk files without a manifest" | killed store with unreadable or missing manifest, with and without backups, first run on an empty store | refusal naming `manifest_reset`, nothing written; option goes on and is recorded; backup used (two sessions kept); no option needed on an empty store |
| M5 | "M5: code version covers the code and nothing else" | temporary root with `src`, `ext`, `Project.toml`, lock | `*.md`, `.cov`, `.txt`, `docs/` unchanged; CRLF content equal; `ext/` and `Project.toml` change it; no `ext/` defined |
| M6 | "M6: panel-derived values are part of the chunk hash" | control exponent changed by 1e-3, stability key removed (hyperbolic with positive exponent, elliptic with zero), panel file with one comment added | item hashes equal, chunk hash of the chunks holding the control differs; no-stability hyperbolic control is the same plan; elliptic one refused; kept files of another panel file are stale |
| M7 | "M7: the thread count must be the thread count of Julia" | `_check_threads` with k19 equal to `nthreads()` and to `nthreads() + 1`; `run_campaign` with `nthreads() + 1` | accepted when equal; refusal naming `Threads.nthreads()` and `thread_override`; override accepted; nothing written |
| M8 | "M8: a cost-cap pause is on disk ..." | clock at 2.01 times the line, killed before the first chunk file of the paused group | manifest says `paused: cost cap`; the resumed run does not start the arm |
| M9 | "M9: chunk files record the dirty tree and the session" | clean scratch repository, killed after 2 chunks, dirty tree, resume | files 1, 2: `dirty = false`, `session = 1`; the others `true`, `2`; sessions carry `index`; the schema table lists the three new attributes |
| LOW | "LOW: ..." | free device memory 0; arm with precisions Double64 and Float64; sha_start; stop fraction at the start of a resumed session; unknown `--cap-override` through the module and the CLI; L6 at Double64 | out-of-memory fallback (reason 4); pause by the Float64 group's line (200 ns); hashes equal the plan's; `stopped: failed chunks` at once; refusal naming the arm, exit code 1; plan refuses L6 at Double64 |

### RED log (review fixes)

Command: the new file against the tree at 05792a3 (`git archive HEAD` unpacked in the scratchpad, the helper files of 05792a3 and the helper definitions of `ex_chunks.jl`, `ex_store.jl`, `ex_manifest.jl`, `ex_device.jl`, `ex_review.jl` inside one outer testset; Julia 1.13.2, 4 threads). The copy of `ex_review.jl` used there drops the arguments `manifest_reset = false` (they restate the new default and the old `run_campaign` does not know the keyword; the remaining uses are the M4 and H2 calls that need the option). Result: `Pass 17, Fail 22, Error 30, Total 69`; a testset stops at its first error, so the totals count what ran. By finding (Pass/Fail/Error): H1 1/1/3 (no `control_stop` attribute, the plain resume is not refused, `retry_control_stop` is an unsupported keyword), H2 2/2/1 (no refusal, `backend_override` unsupported), M1 0/0/1 (`_move_retry` undefined), M2 2/2/3 (no attribute comparison, `_attr_diff` and `_fsync` undefined), M3 1/1/0 (the manifest wall time stops at the group boundary), M4 1/2/1 (no refusal, no backup), M5 2/7/0 (every file under `src/` enters the version, `ext/` and `Project.toml` do not), M6 2/3/0 (chunk hash blind to the exponent, a control without stability key accepted, a changed panel file kept), M7 2/2/0 (`nthreads()` never checked), M8 2/2/0 (pause not on disk), M9 2/0/20 (attributes missing), LOW 0/0/1 (`csize = 0` reaches `partition`). After the implementation: 108 of 108.


## Amendment D56 (preregistration A5 and runner support, 2026-10-19)

Stage 02 role first: `test/experiments/ex_a5.jl` (6 testsets, 48 assertions, registered as the last include of `runtests.jl`), then the code. Spec: `experiments-spec.md` Amendment D56, criteria D56a to D56g. Three existing places change because the real preregistration now has two run blocks: `ex_real_run()` (ex_run_inputs.jl) returns the A4 and A5 run tables merged by an independent merge written in the helper; D53r asserts the budget values of A5 (207.6, 6634.6) instead of 33.09 and 1553.8; D53b (ex_plan.jl) asserts the 9 methods as the sum of the arms `main` and `main_l2` (and `long`, `long_l2`) instead of one arm. No other assertion changes.

New interface under test: `merge_run`, `read_run_block` over several blocks; arm key `stop_exempt`; `[run.health]` key `control_scope`; work-item field `control_exact`; `breakdown_of`, `chunk_exempt`; orbit flag `breakdown_tau` with attributes `breakdown_step`, `breakdown_kind`; orbit attributes `control_scope`, `control_deviation`; manifest chunk entry keys `control_info` and the flag list entry `breakdown_tau`.

| Criterion | Test (ex_a5.jl: testset) | Sample | Pass |
|-----------|--------------------------|--------|------|
| D56a | "merge of the run tables of successive amendments" | fixture A4 block plus a partial A5 block (scope, one budget key, a replaced arm, a new arm) and three invalid A5 blocks | block hash equals the hand-merged table; arm order, replaced arm without its old `tau` list, `ns_gpu` kept; one-block file has no new keys; refusals name `control_scope`, `bogus`, `stop_exempt` |
| D56b | "the real preregistration: A5 over A4" | real file | 5 amendments, header hash equals computed; L2 only wrapped; main and long without L2; main_l2, long_l2; only tau_sweep exempt; scope; budget 207.6, 6634.6, 296311.3 with safety 2, 3, 3 and `ns_gpu` 2.468; panel hash of A4 accepted; equals the independent merge |
| D56c | "exactness of a control start is decided at plan time" | small panel with orbit 13 changed to a hyperbolic control at (pi, 0); a control at x0 = 0; a Newton control with winding (1, 1) at K = 10 | (0, 0) and Y5 true, (pi, 0) false, winding false, non-controls false; chunk hash changes with the flag |
| D56d | "control scope: the bound for exact starts, INFO for the others" | three campaigns on the small fixture | without the key the campaign stops at orbit 13; with `exact_start` it completes, orbit 13 `info` (deviation above 0.5), orbit 14 `bound` (below 0.05), manifest lists (13, L1) and (13, L5), also after a resume; a bump of orbit 14 stops |
| D56e | "orthonormalisation breakdown in an exempt arm" | one orbit at K = 10, L5, tau = 16, horizon 1600 | exempt: chunk ok, flag, step 48, kind, rows blank from the failure; not exempt: chunk failed; `breakdown_of` on three texts |
| D56f | "an exempt arm is outside the failed-chunk stop rule" | NaN injected in the L4 chunk of arm tau, stop fraction 0.01 | not exempt: `stopped: failed chunks`; exempt: `complete with failed chunks`, chunk still failed; a chunk shared with `main` is not exempt |

### RED log (D56)

Command: the new file against the tree at d787d25 (`git archive HEAD` in the scratchpad, with the new `ex_a5.jl` and `ex_run_inputs.jl`; the old tree has the A4-only preregistration and none of the code; Julia 1.13.2, 4 threads). Result: `Pass 4, Fail 6, Error 6, Total 16` (a testset stops at its first error): D56a 2/6/1, D56b 0/0/1 (no `main_l2` arm in the file), D56c 0/0/1 (`control_exact` missing), D56d 0/0/1 (key refused), D56e 0/0/1 (`stop_exempt` unknown key), D56f 2/0/1 (`chunk_exempt` undefined). After the implementation: 48 of 48. The control-exactness test first used the torus residual of the first return and marked control 881 exact; the plan-only check on the real panel showed it must be the lifted bit-for-bit return (the lifted state moves by the binary64 2 pi), which is the rule now in the spec and in the winding assertion of D56c.

## Amendment D57 (per-method control bound)

Spec: Amendment D57. New file `test/experiments/ex_a6.jl` (registered after `ex_a5.jl`); `ex_a5.jl` D56b reads the amendment count as at least 5 (A6 adds a sixth).

| ID | Property | Input | Expected |
|----|----------|-------|----------|
| D57a | block key read, merged and validated | single block, A4 plus a second block with the table, five bad tables | table kept; second block merges; a block without the key has none; refusals name `health.control_bound_method` and the method |
| D57b | method bound replaces `control_bound` for its method | exact control 14, deviation +0.01 injected in the L5 control chunk, table `L5 = 1e-3`; same without the table; the L1 chunk with the table; table `L5 = 2.0` with +1.0 | `stopped: control bound` naming method L5 and `above 0.001`; `complete`; `complete`; `complete` |
| D57c | table enters the chunk hash | plan with and without the table | hashes differ with the table, equal to the plan without the key when absent |
| D57d | real preregistration | `p1-le-benchmark-preregistration.md` | `check_prereg` accepts 6 amendments; `control_bound` 1e-8, `control_bound_method` `{L9 = 5e-8}`, scope `exact_start` |
| D57e | [local] real horizon | verify section CTRL | stage 04, not in the package suite |

## Amendment D58 (--prior-record)

Spec: Amendment D58. New file `test/experiments/ex_prior.jl` (registered after `ex_a6.jl`).

| ID | Property | Input | Expected |
|----|----------|-------|----------|
| D58a | record reader | fixture files in the format of `data/gpu-benchmark.toml`: the 4-thread record, a file with a per-method `recorder` table, a missing file, a text file, a file without the device, a device without Float64 | fields as in the file, empty recorder without a table, recorder entries with a table; four refusals naming the path or the device; `gpu_record` of a root without a file is `nothing` |
| D58b | option | `EX._cli_common` with and without the option and a given device name; `EX.cli(["pilot", ... "--prior-record", f])` in the test environment (no device) | `prior_record` key with threads 4 only when given; usage names the option; exit status 1 and a message naming `--prior-record` and the device |
| D58c | manifest | campaign with the record read from the fixture and `EX_REC` as device record; one without | `prior_record` has threads 4, cpu 8.254622999999999, date 2026-10-17 and `device_record` is `EX_REC`; without the option both stay as before |

## Amendment D59 (manifest backups)

Spec: Amendment D59. New file `test/experiments/ex_backup.jl` (registered after `ex_prior.jl`).

| ID | Property | Input | Expected |
|----|----------|-------|----------|
| D59a | retry | copier failing twice with EBUSY, EACCES, EPERM then copying; writer failing twice then writing | backups equal those of an undisturbed rotation; the file is written |
| D59b | best effort | copier always failing with EACCES; copier failing with ENOSPC | file replaced with the new content, older backups kept, one failure text per skipped copy; the ENOSPC error is raised |
| D59c | manifest | small campaign with the failing copier installed in `EX.BACKUP_COPIER`; one without | status `complete`, `backup_failures` non-empty; no such key without failures |
| D59d | no change | the tests of M1 in `ex_review.jl` | unchanged |


## Amendment D86 (stage 02, 2026-10-28)

Spec: `experiments-spec.md`, "Amendment D86" (E21 to E31, R11 to R21, I18 to I27, O16 to O22, criteria D86a to D86z, P26 to P39 approved). New files in `test/experiments/`, registered at the end of `runtests.jl` under the comment "Amendment D86": `ex_d86_helpers.jl` (fixtures, independent references), `ex_d86_grammar.jl` (D86a to D86d), `ex_d86_chains.jl` (D86e to D86h), `ex_d86_windows.jl` (D86i to D86m), `ex_d86_run.jl` (D86n to D86r), `ex_d86_store.jl` (D86s to D86v), `ex_d86_guards.jl` (D86w, D86x), `ex_d86_golden.jl` (golden values of D86b, generated, see below). One existing line changes: `allowed_internal` of "AC28 layering of src/Experiments" in `ex_inputs.jl` gains "Indicators" (D86x says Indicators is a declared import of Experiments; the change is harmless before the code and necessary after). Nothing under `src/`, `schema/`, `_config/` or the spec is touched.

Revision of the same day: the owner approved the corrections 1 to 7 appended to the spec ("Corrections at the D86 stage 02 checkpoint"); the tests and this section follow them (the items A1 to A7, A12, A16, A17, A19, A20 below are marked "resolved by correction N"). The corrections changed the fixtures (fraction 0.1 back in the grid), the D86a and D86d tests, and added two testset lines; the helper file now memoizes the reference runs and the campaigns are shared.

Fixtures. All values are the suite's own (no study value). The panel is `ex_panel_orbits(:std)`: 12 drawn orbits in 3 cells, controls 13 (elliptic fixed point), 14 (hyperbolic fixed point at (0, 0)), 15 (Y5), and two extra starts (16, 17). S_D = ids 1 2 5 6 9 10 13 14 15, S_L = id 1. The grid of the D86 blocks is `points_per_decade 5, first_steps 10, extra_fractions [0.1, 0.5]`; the fraction 0.1 is allowed for an arm with indicator specs only whatever the run length (correction 1), but still refused for an arm that names a catalog method, so the L1 twins of the window kinds run at a horizon with N / 10 a multiple of tau; the worked numbers of R17 use the preregistration grid (20, 100, [0.1, 0.5]). Window kinds: windows [16, 24, 40] for frequency and weighted Birkhoff (run length 80, with L1 twins at the horizon 80), [16, 24, 32] for phase advance (run length 65, no twin), [16, 32] in the all-kinds block (64, 65), tau 1 (tau 2 and 4 for the tangent chain with its L1 twins at the horizon 80); the K = 0 blocks use [32, 64] (frequency, phase advance) and [1000] (weighted Birkhoff, run length 2000; the one check that keeps the window 1000, correction 2). The panel has the 3 controls of the existing fixture (correction 6a). Spec dictionaries come from `d86_spec(kind; ...)` and every key is written (I27). Seeds: `d86_seed(letter, sub) = 20261012 + 29000 + 50 (letter - 'a' + 1) + sub` (sub < 50); testset D86<letter> draws only from `StableRNG(d86_seed(letter, k))` (D86d 1 items, D86f 1 directions, D86g 1 grid steps, D86h 1, D86i 1, D86k 1 K = 0 starts, D86m 1, D86t 1 kill points; helper starts `d86_seed('z', k)`). No reference value from memory: references are the stand-alone Indicators reducers and pure functions run on the identical orbit (`d86_stand_alone`, `d86_stretch_final`, `d86_pair_ref`, `d86_ref_freq`, `d86_ref_pa`, `d86_ref_bk`), a plain-array iteration of the map (`d86_points_T`), the independent enumeration of the items (`d86_ref_keys`), the independent bytes formula of E28 (`d86_ref_bytes`), independent text and hash of items, specs and chunk keys (`d86_item_text`, `d86_spec_text`, `d86_chunk_key`, hashed by the platform tool), BigFloat(256) closed forms, and hand counts derived in comments. The reference helpers were run in the scratchpad on the pre-amendment code against fabricated items: the independent bytes formula reproduces the worked numbers of R17 item 4 (18 864; 136 000 and, in Double64, B = 256 000; 16 896; 8 544; capacities 424 088, 58 823, 473 484, 936 329 at 16 GB and f = 1/2), and the independent enumeration of the all-kinds block gives 157 spec items with per-spec items and steps tg 38 / 2 756, st 36 / 2 628, prd 36 / 2 628, pr 18 / 1 476, fq 10 / 640, bk 10 / 640, pa 9 / 585, which are the literals asserted in D86c.

D86b golden values (code version before the amendment, commit 38eee93, fixture `ex_fix(:small)`, `EX_CODE`): `ex_d86_golden.jl` holds the block hash, the plan hash, 52 item hashes, 18 chunk keys and hashes, and the SHA-256 of the canonical read-back of each of the 18 chunk files (all datasets and root attributes except created_utc, cpu, threads, session, chunk_size, git_sha, dirty, julia_version, packages). It was produced by a scratchpad script: `include` of `ex_helpers.jl`, `ex_run_helpers.jl`, `ex_d86_helpers.jl`; `ex_fix(:small)`; `plan_run`; two campaigns (threads 4 / capacity 64 and threads 2 / capacity 7 / reverse order, which gave equal file hashes); then a print of the named tuple. The values are numbers of this tree and platform (they are a regression guard, not a published reference).

### Criterion to test

"@test" is the number of static `@test` statements of the testset; loops over orbits, cases and files multiply it (a green run reports more assertions than the RED log).

| Criterion | Tag | File: testset | Asserted | @test |
|-----------|-----|---------------|----------|-------|
| D86a | S | grammar: "D86a valid blocks read and give the canonical text" | the all-kinds block and one block per kind are read; canonical text lines and hash (platform tool); the arm `indicators` line; an arm without `methods` and an arm with `methods = []` (correction 7); key order of the file does not matter | 12 |
| D86a | S | grammar: "D86a the fraction 0.1: exempt for an indicator-only arm ..." | the horizon 8001 of phase advance with the windows 250, 1000, 4000 and the grid fraction 0.1 is accepted; an indicator-only arm with N / 10 not a multiple of tau is accepted; an arm with the catalog method L1 and the horizon 8001 is still refused naming `extra_fractions` (a guard that already passes), and so is an arm with a method and a spec together | 5 |
| D86a | S | grammar: "D86a malformed blocks are refused with the key path" | 69 malformed blocks (at least 2 per kind, covering every refusal class of R11 item 6, correction 6b; 14 common, 55 per kind or arm), each refused before computation with a message that holds the key path and the offending text; 6 file-level refusals through the campaign write 0 files and no manifest | 5 (+69 cases, +6 campaigns) |
| D86a | S | grammar: "D86a merge of two run blocks by id ..." | a replaced spec keeps its place and is replaced as a whole, a new spec is appended, the arm list merges (unknown keys and `control_methods` are in the malformed list) | 5 |
| D86b | S | grammar: "D86b absence of change ..." | block text and hash, plan hash and text hash, 52 item hashes, 18 chunk keys and hashes, 18 canonical file hashes equal the golden values; no `kind` in old items | 8 |
| D86b | [full] | not here | the real P1 plan hash and the 1363 chunk hashes: stage 04 | 0 |
| D86c | S | grammar: "D86c plan of the fixture block with all six kinds" | 159 items (157 spec items plus L1, L5), items per arm before the merge, direction multiplication (3 for tangent, stretching, pair with direction source; 1 for window kinds and seeded pair), omitted list `{fq: [15], bk: [15]}` and its presence in the plan text, merged item lists, order, per-spec step sums and totals (11 553 after, 12 553 before, saving 1 000), repeated planning for 1, 4 and all threads and reversed key order, chunk keys of the second form, chunk hashes | 27 |
| D86c | S | grammar: "D86c refusals ..." | window arm with two horizons or two tau refused; tau 2 with horizon tau L accepted; a subset in which the spec is undefined for every orbit is an error naming the spec | 5 |
| D86d | S | grammar: "D86d hashes ..." | one case per hashed field for each of 7 specs (more than 24 cases), 24 parameter edits each changing the item hash and the spec hash; budget, key order, arm name, backend request, thread count do not change them; old chunk key unchanged | 13 (+ about 150 in loops) |
| D86d | S | grammar: "D86d independent hashing (O19)" | 1000 items of each of 6 kinds built as NamedTuples from seeded values of every field of E27 (not plan items, correction 6c) and passed to `item_text` and `item_hash`; text equals the independent text and the hash equals `sha256sum`; spec hash and text from `EX.spec_*` equal the independent ones | 14 (+ 12 000 in loops) |
| D86e | S | chains: "D86e chains ..." | forms of all 13 chains, attributes `chain`, `members`, `spec`, `spec_sha256` of every file, a provenance group per member with no overwrite, package read-back equal; mutation check | 12 |
| D86f | S | chains: "D86f checks before the stream" | (a) dependent frame refused naming "initial frame" with 0 files; 10 000 seeded directions pass the frame checks; (b) unequal pair block frame fails its chunk naming the pair id; (c) plan-time refusals named by spec id and orbit id; run of the wrong length; Indicators-level index check; (d) separation outside [Dx/2, 2Dx] fails the chunk, the first rerun repeats it | 11 |
| D86g | S | chains: "D86g tangent family ..." | 7 tangent chains, lifted and wrapped, tau 1, 2, 4, Float64 and Double64: `t` equals the grid; columns equal E24; stored values at 5 seeded grid steps and the last equal the stand-alone member bitwise; orbit and monitor columns equal those of the L1 item; FLI nondecreasing; SALI in [0, sqrt 2 (1 + 2 eps)]; finite; no `lyap` | 3 (+ over 1 000 in loops) |
| D86g | S | chains: "D86g closed forms ..." (O18) | K = 0 shear, direction 0: FLI_1 and MEGNO column 1 exactly 0; FLI_B, SALI and MEGNO column 2 against their BigFloat closed forms within the bounds of the cited criteria | 5 (+ loops over the grid) |
| D86h | S | chains: "D86h pair ..." | 5 pair specs (RLI; RLI, MEGNO; MEGNO, RLI; direction source), both modes, 9 orbits: columns equal the stand-alone pair run bitwise at 6 steps; Dx_r; BigFloat(256) check (lifted); attributes `Dx`, `Dx_r`, `mode`, `xi0`, `frame_source`, `direction_rule`; xi0 unit and equal to the frame rule for the direction source; orbit equals the L1 item; RLI = 0 for Y5, lifted and wrapped bitwise equal; seeded and direction sources give different xi0 | 4 (+ loops, 90 items) |
| D86h | S | chains: "D86h pair on the K = 0 shear ..." | RLI and DL exactly 0 at every grid step, wrapped and lifted bitwise equal | 3 |
| D86i | S | windows: "D86i stretching: series, scalars, counts, ..." | D at 6 grid steps and the 18 orbit scalars equal the stand-alone final with workspace bitwise; range equals `stretching_range`; counts only for S_L, uint32 (bins+2) x 2, columns sum to the handoff count, equal stand-alone; pooled counts equal the exact integer sum over the chunk and are unchanged for reversed chunk order; an orbit recorded alone equals the same orbit in the group | 4 (+ loops) |
| D86i | S | windows: "D86i stretching closed forms ..." (O18) | Y5 in its eigenframe: single-cell counts (SN8b) and D = sqrt(2/h) within 4 eps; shear: column 1 in the central cell, D equals SN5 from the stored counts and lies in [0, sqrt(2/h)] | 4 |
| D86j | S | windows: "D86j frequency feed ..." (naff-fma criterion 16) | (a) manifest capacity equals floor(f free / bytes(orbit)) for 3 free values, B = 32 / 64 W_max, halving; (b) 96 bytes per window; (c) resident bytes after a chunk (full GC) at most the stored results plus 64 kB; (d) table equals `frequency_map` on the independent series, 2 observables, 3 windows, Float64 and Double64, flags decoded; (e) orbit points equal the L1 item; (f) no dataset holds the series | 11 |
| D86k | S | windows: "D86k frequency values ..." | (correction 6d: no Y5 rotation block; the Y5 origin start covers `undefined window` in D86l) K = 0 map, p_0 in {0.1, 1, 2, 3.3, 5, 6.1, pi, ...}: nu within 16 eps of p_0 / (2 pi) mod 1 (BigFloat), below_floor set; hyperbolic fixed point gives `degenerate` and an ok chunk counted in the manifest; island orbit: flags equal the pure function and the fixture shows mirror and near_zero; injected NaN sample fails the chunk naming orbit and sample | 4 |
| D86l | S | windows: "D86l phase advance ..." | table equals the stand-alone reducer bitwise (planar and lifted) and the pure functions on the independent series (planar); scalars `handoffs`, `near_pi`, `complete`; Y5 origin gives `undefined window`; K = 0 lifted observable gives p_0 / (2 pi) within 16 eps in both modes; wrong run length refused (D86f) | 3 |
| D86m | S | windows: "D86m weighted Birkhoff ..." | 31 accepted, 32 refused; K = 4, H = 3 table equals the pure functions bitwise; K = 31, H = 1 at 20 seeded starts; absdig and reldig bounds; constant observable gives delta 0 bitwise and below_floor; S = 0 gives zero and below_floor; K = 0 map (criterion 3, window 1000); cos / sin in lifted mode refused; observable names | 5 |
| D86n | S | run: "D86n sizes of the reducers and the worked numbers of R17" | Float64 sizes SALI 72, FLI 96, MEGNO 200, RLI 88, stretching 104 + 8 016, phase advance 96 + 64 per extra horizon, weighted Birkhoff 16 + 8 H (2 + 5 K), monitor 24, M 112 / 80 / 176; all four worked examples of R17 item 4 including (d) phase advance with three windows at the run length 8001: 141 grid steps, R = 248, bytes 8 224, capacity 972 762 | 16 |
| D86n | S | run: "D86n capacity equals the formula ..." | capacity equals the formula for the all-kinds plan at 3 free values and for each kind alone; chunk keys and hashes do not depend on the free memory; one orbit that does not fit refuses the start naming spec, bytes and free memory; stored data equal for capacities 1, 7, all and reversed order | 7 |
| D86o | S | run: "D86o backend matrix ..." | 7 specs x 3 precisions x 3 requests x 4 device states x 6 record states resolve as R16: sixth reason for stretching and frequency whatever the request, seventh reason for no record, other thread count, not faster, other spec hash (with the note), no tenth reason; backend table rows per (precision, spec id) | 5 |
| D86p | S | run: "D86p device path: records equal the CPU loop ..." | tangent, pair, phase_advance, birkhoff run types on the KA CPU backend: records bit-identical to the CPU loop; stretching and frequency never reach the device | 3 |
| D86p | S | run: "D86p injected faults ..." | out-of-memory and compile faults send groups to the CPU with reasons 4 and 3 and the data of a CPU run; the device batch size uses the real chain bytes (392 against the 256 allowance) | 6 |
| D86p | G | not here | local GPU, O21, GPU tag: stage 04 | 0 |
| D86q | S | run: "D86q determinism ..." | all-kinds block, Float64 and Double64: canonical read-back identical for 1, 2, 4 and all threads, capacities 1, 7, 64 and all, plan and reverse order, file by file; manifest thread count | 6 (+ files) |
| D86r | S | run: "D86r health: injected cases" | NaN in a tangent column fails; Inf in a window table fails naming orbit and column; NaN with its flag passes (degenerate, undefined window, reldig_undefined, zero) and is counted; without the flag it fails; complete false fails; status failed fails; all orbits below_floor passes; monitor exceedance 2 of 40 passes, 3 fails, flagged in both; CPU rerun after a device fault gives the data of a CPU run; the control rule does not read indicator items | 17 |
| D86s | S | store: "D86s store layout ..." | root attributes, dtypes, shapes and attribute lists of every dataset of every kind from the layout listing and the raw file; `lyap` absent; counts only for the subset; pooled group; pair orbit attributes; a version 2 old file reads; round trip | 5 (+ loops over files) |
| D86s | V | not here | independent reader of O20: stage 04 | 0 |
| D86t | S | store: "D86t atomic write killed at 20 seeded points ..." | 20 seeded kill points (5 write hooks) leave no incomplete final file and the resumed store equals the uninterrupted one; 10 seeded k with another thread count, canonical read-back and pooled counts equal; a changed spec parameter makes the old files stale; a final failed pair chunk is not retried | 13 (+ loops) |
| D86u | S | store: "D86u manifest ..." | `indicators` table (kind, spec, hash, chain, windows, run length, frame source, direction rule, observable names, budget, bytes terms), backend rows, arm cost lines, chunk `indicator_flags` recounted from the files, `not_applicable` lists, `transform_seconds`; a manifest without specs has the keys of R7 | 13 |
| D86v | S | store: "D86v pilot at the own run length ..." | pilot rows per spec with horizon (own run length for window kinds, pilot horizon for the others), bytes, capacity, flag shares, orbit pass and transform seconds for frequency; "not study data"; pilot files marked; cost cap on the spec line (2.01 pauses, 1.99 continues); CPU rerun bitwise; a simulated-device item is reported with its difference and not gated | 11 |
| D86w | S | guards: "D86w the suite runs with two fixture blocks ..." | generic checks (items equal the enumeration; tangent, stretching, pair, frequency, phase advance and birkhoff values equal the references) on the all-kinds block and on an alternative block whose specs differ in every value; no threshold, class or detection name in any new dataset or attribute; unknown keys refused | 6 (+ generic checks) |
| D86w | V | not here | `verify/` script that searches the source for the p2 values: stage 04 | 0 |
| D86x | S | guards: "D86x layering and entry point" | declared imports of Experiments include Indicators and nothing outside the layers and dependencies; nothing below imports Experiments; the usage text lists no new option; `run_cli.jl` holds no indicator or numerics name; every stop status has a nonzero exit status; a refused indicator block exits 1 naming the key | 8 |
| D86y | V, G, [full] | not here | stage 04 | 0 |
| D86z | stage 05 | not here | document checks at stage 05 | 0 |

### API assumed by the D86 tests

Stage 03 may adopt or rename these; the tests then change with them. Names with a `d86_` prefix are test helpers and are not API.

| Assumed name | Used in | Contract assumed |
|--------------|---------|------------------|
| `[[run.indicator]]` as `rb.raw["indicator"]` (list of normalized tables), arm key `indicators`, arm `methods` may be absent | a, c, all | as R11; the message of a refusal holds `indicator[i].<key>` or `arm[i].<key>` and the offending text |
| `EX.spec_text(rb, id)`, `EX.spec_hash(rb, id)` | d | canonical text of the spec without `budget`: lines `indicator.<key> = <value>`, keys sorted, lists in order, tables of a list as `key[i].name`, values as in `block_text`; the hash is its SHA-256 |
| plan item fields `kind`, `spec` (spec hash), `method` = spec id, `direction === nothing` for window kinds and seeded pairs, `eps === nothing`; `item_text` of E27 | c, d | `direction` printed only when not `nothing`, then `kind=` and `spec=` after `hash_version` |
| `plan.not_applicable::Dict{String, Vector{Int}}`; the plan text holds the list | c, w | omitted orbit ids per spec id |
| `plan.steps.specs[id]` with fields `items`, `steps` | c | unique items and horizon steps per spec |
| chunk key of a new kind | c, d | `method=<id> kind=<kind> spec=<16 hex> precision=... horizon=... tau=... eps=- direction=<d or -> mode=... cell=...` |
| orbit group layout | e to v | `orbits/<id>/indicators/<spec>/{series, final, flags, scalars, counts}`; attributes `columns` (series, final, scalars), `rows` (final), `bits` (flags); `pooled/<spec>/counts` with attribute `orbits`; orbit attributes `Dx`, `Dx_r`, `mode`, `xi0`; `provenance/<member>` as a group with the member's attributes; `scalars@range` for stretching |
| root attributes | e, s | `kind`, `method`, `spec`, `spec_sha256`, `chain` (strings such as `"FLI(replace=false)"`), `members`, `windows`, `run_length`, `frame_source`, `direction_rule` (`"u = xi_0"`), `separation`, `observable_names`; `schema_version` 2 |
| column names | e, g, h, i, s | `<member>.<field>`: `SALI.sali`, `SALI.L`, `FLI.fli`, `FLI.fli1`, `MEGNO.Y1`, `MEGNO.Ybar1`, `MEGNO.Ybar20_1`, `MEGNO.Y2` ..., `RLI.DL`, `RLI.RLI`, `stretching.D`; window tables as E25 (`nu1` ... `D`; `avg1` ... `dig`; scalars `handoffs`, `near_pi`, `complete` / `handoffs`, `complete`) |
| flag bit order | j to m, r | the order of E25 (`below_floor`, `degenerate`, `failed`, `tie1`, `tie2`, `near_zero1`, `near_zero2`, `mirror1`, `mirror2`, `refined1`, `refined2`; `below_floor`, `undefined window`; `below_floor`, `zero`, `reldig_undefined`); bit i is 2^(i-1), listed in `flags@bits` |
| stretching scalars | i | 18 values in `scalars` (handoffs; sum, comp, sum of squares, comp, mean, std, below, above for both columns; the first grid step with min_per_cell x bins handoffs); the test looks the values up, it does not assume their order |
| in-memory orbit record | r, t, v | `OrbitRecord.indicators::Dict{String, NamedTuple}` with mutable `series`, `final`, `flags`, `scalars`, `counts`; the `mutate` hook may edit them |
| `RunHooks(frame = (kind, info, W) -> W)`, kinds `:frame` and `:pair_frame` | f | a test seam applied to the frames before the frame checks |
| `RunHooks(series = (info, orbit, buffer) -> ...)` | k | called after the orbit pass of an orbit filled its series buffer (complex vector of 2 W_max entries), before the transforms |
| `EX.resolve_run_backend(request, T, id; threads, record, kind, spec_sha256)`; records `recorder[id] = (threads, gpu_faster, spec_sha256)` | o | CPU with the sixth reason for `stretching` and `frequency`; another `spec_sha256` gives the CPU, the seventh reason and a note containing "another chain" |
| `run_campaign(...; free_bytes, capacity = nothing)` reading the capacity of E28 (existing keywords); refusal as `ArgumentError` naming spec id, bytes(orbit) and the free memory | j, n | manifest `launch.capacity` |
| device batch size | p | `device_records(ctx, items).prov.chunk_size` from the real reducer bytes of the chain |
| manifest | u | `indicators[id]` with `kind`, `spec`, `spec_sha256`, `chain`, `windows`, `run_length`, `frame_source`, `direction_rule`, `observable_names`, `budget`, `bytes_per_orbit = (M, R, S, B, total)`; chunk entries `indicator_flags`, `not_applicable`, `transform_seconds`; `arms[i].specs[id] = (measured_ns_per_orbit_step, budget_line_ns)` |
| pilot report | v | cost rows for spec ids with `horizon`, `bytes_per_orbit`, `capacity`, `flag_shares`; `orbit_pass_seconds` and `transform_seconds` for frequency |
| `rerun_check` rows | v | field `gated::Bool` (false for device items) |
| existing internals used as in `ex_device.jl` | p, j, v | `EX.make_ctx`, `EX.compute_records`, `EX.device_records`, `ex_hdev`, `ExDev`, `ex_rec_same` |

### Mutation and negative cases

- D86a: 69 malformed blocks (the 45 required covering every class, at least two per kind): missing, malformed, duplicate and catalog-equal ids; unknown and missing kind; missing budget, budget without a precision of the arms, safety below 1, non-positive cost; keys named `threshold`, `class`, `detect`; per kind the refusal classes of R11 item 6 (members empty, unknown, repeated, SALI not last, key of another kind; separation zero, negative, NaN, missing; unknown frame source; pair member SALI; range with lo >= hi or one entry; bins; interval; interval not a multiple of tau; min_per_cell; counts not a subset; windows empty, not increasing, below the minimum, not integers; order, pad, mirror_ratio, floor_multiplier, observable, positions; exp_i_q and cos in lifted mode; birkhoff_order 0 and 5; 0 and 32 observables, unknown observable kind, frequency 0 or not an integer, coordinate 3); arm with neither methods nor indicators, with an empty list, with an unknown id; a spec used by no arm; window arm with two tau or another horizon; phase advance at the wrong run length; frequency window below 8 (order + 1); BigFloat; an id in `control_methods`. The fraction 0.1: accepted for an indicator-only arm at the horizon 8001, refused for an arm with a catalog method or with a method and a spec. A scratchpad run against the pre-amendment code confirmed that none of the 68 first cases passes for the wrong reason (all fail); the 69th was added afterwards and fails in the same way.
- D86c, D86d: window arm refused for horizon or two tau; every hashed field and parameter changed; the things that must not change the hash.
- D86e: sabotage chains computed in the test (SALI replacing and first; two replacing members) must change the values of the later members, so that the comparison of D86g catches them; the correct chain must not.
- D86f: dependent frame, unequal pair block frame, injected non-finite start, derived range for another system, Dx_r outside [Dx/2, 2 Dx], run of the wrong length.
- D86r: NaN, Inf, flagged and unflagged NaN, `complete` false, status failed, all-below_floor chunk, 2 and 3 exceeding orbits of 40, device fault, control rule.
- D86t: kills at the five write points, kills after k chunks, stale files, final failed pair chunk.
- D86v: 2.01 and 1.99 times the spec line.

### Not covered here

- D86b [full] (real P1 plan and 1363 chunk hashes), D86s (V) (O20), D86w (V) (script in `verify/`), D86p (G), D86y, D86z: stages 04 and 05, as the task states.
- D86f (c): "interval not a multiple of tau" is refused earlier, at block validation (D86a); "observable index beyond the dimension" cannot be written in the grammar (coordinates 1 and 2 only, the state has two coordinates), so only the Indicators-level `check_run` is asserted (it passes before the code); the run of the wrong length is tested through the horizon refusal.
- D86k: the Y5 rotation block of naff-fma criterion 7(a): the Y5 of the panel is the hyperbolic block (mu), not a rotation, and the panel format cannot express a rotation block (correction 6d, former A7). The Y5 origin start is used for the `undefined window` and `degenerate` bits instead. The elliptic fixed-point control is not exact in binary64 (sin(pi) is 1.2e-16 and p drifts), so only the hyperbolic one (exact) is used for constant series.
- D86h: Double64 pairs (the stored xi0 is two binary64, so the Double64 start cannot be rebuilt bitwise from the file); the seeded xi0 convention is not recomputed (A8).
- D86g: the Y5 closed forms of SALI, FLI and MEGNO and the second-column counts of the shear are not tested through the recorder; only the K = 0 shear forms of O18 and the Y5 and shear forms of stretching and RLI.
- D86i: the shear counts of the second column (closed form SN8c) are not recomputed; D is checked from the stored counts (SN5 algebra) and its bounds.
- D86n: the two launches (58 823 and 41 177) of worked example (b) are not asserted; example (d) is asserted for both weighted Birkhoff (8 544, 936 329) and phase advance (8 224, 972 762).
- D86p: only the four device kinds, Float64; the display-watchdog fault is not repeated for the new kinds.
- D86q: "alone and inside a group" is covered by capacity 1 against all orbits and, for stretching, by D86i.
- Suite time: the added time of at most 180 s on 4 threads cannot be measured at RED (the D86 testsets stop at their first error); measure at stage 03.
- tau in {2, 4} for the window kinds: only tau 1 (and tau 2 in the alternative block of D86w).

### RED log

Command (repository root, Julia 1.13.2, `-t 4 --check-bounds=yes`): the experiments folder only; `runtests.jl` is `include`d (with `@__DIR__` replaced by the path) inside one outer testset. "Before" is the same file cut at the line "Amendment D86" (the old D53 to D59 tests; the only change in them is the list of AC28); "after" is the full file. The scratchpad runner is `runner.jl` (reads `runtests.jl`, cuts or not, `include_string`). Final run, after the corrections of the checkpoint:

| Run | Pass | Fail | Error | Broken | Total | Time |
|-----|------|------|-------|--------|-------|------|
| before (old tests only) | 4 861 | 0 | 0 | 0 | 4 861 | 3 min 25 s |
| after (old tests plus D86) | 4 901 | 13 | 32 | 0 | 4 946 | 3 min 59 s (3 min 22 s to 4 min 12 s in the runs; the spread is machine noise) |

The first RED run (before the corrections) gave 4 899 / 12 / 30. The 40 passes of D86 are all guards that must hold before and after the code: D86b 8 (absence of change), D86a malformed 13 (the counts of cases and kinds, 6 "nothing written" checks of the file-level refusals), D86a fraction 0.1 2 (the grid holds the fraction; an arm with the catalog method L1 at the horizon 8001 is refused, which the existing code already does), D86n sizes 9 (the verified reducer sizes), D86f 2 (10 000 seeded frames pass the frame checks; no file written), D86x 6 (the declared imports are legal, nothing imports upward, no new option, no numerics in the entry point, stop statuses nonzero). Every old testset has the same pass count before and after, 4 861 in all, with 0 failures and 0 errors.

First error class of each D86 testset (all are missing functionality; 31 of the 32 errors are `ArgumentError: run block run.indicator: unknown key` from the block validation, one is a `MethodError` for the missing keyword):

| Testset | Outcome | First error |
|---------|---------|-------------|
| D86a valid blocks | Error | `ArgumentError`, unknown key `run.indicator` |
| D86a the fraction 0.1 | 2 Pass, 1 Fail, 2 Error | the accepted blocks error with the unknown key; the refusal of the mixed arm fails on the message |
| D86a malformed blocks | 7 Fail (13 Pass) | the list of cases not refused for the right reason holds all 69; 6 file-level refusals fail on the message |
| D86a merge | Error | `ArgumentError`, unknown key |
| D86b | 8 Pass | guard, passes before the code by design |
| D86c plan | Error | `ArgumentError`, unknown key |
| D86c refusals | 2 Fail, 1 Error | the message does not name `arm[i].horizons` and `tau`; then unknown key |
| D86d hashes; D86d independent hashing | Error; Error | unknown key |
| D86e | Error | unknown key |
| D86f | 1 Fail, 1 Error (2 Pass) | no refusal naming "initial frame" (the seam is absent); `MethodError: no method matching RunHooks(; clock, frame)` |
| D86g (2), D86h (2) | Error x 4 | unknown key |
| D86i (2), D86j, D86k, D86l, D86m | Error x 6 | unknown key |
| D86n sizes | 1 Error (9 Pass) | unknown key (the sizes of the verified reducers hold) |
| D86n capacity, D86o, D86p (2), D86q, D86r | Error x 6 | unknown key |
| D86s, D86t, D86u, D86v, D86w | Error x 5 | unknown key |
| D86x | 2 Fail (6 Pass) | `imports_indicators` is false; the refusal of the entry point reads "unknown key" instead of naming `indicator[1].members` |

No parse error, no error inside a helper, no `UndefVarError` of a test name. Defects of the tests themselves found and fixed earlier: a campaign that failed inside an `@test` followed by a read of a store that does not exist (reads are now guarded by `d86_files` and `d86_nofiles`, and campaigns are called outside `@test`); `pair_start` takes the lifted start (found by running the reference helper); the reference of the lifted phase advance uses the stand-alone reducer instead of a difference of rebuilt lifted values (different rounding); the golden file excludes `git_sha` and `dirty`. Defects caused by the return of the fraction 0.1: the L1 twins of the window kinds and of the tau 2 and 4 chain had to move to horizons with N / 10 a multiple of tau (80), the phase advance twins were dropped (run length 65 has no twin), and the D86d edit of `order` became 0 (the window 16 is below 8 (order + 1) for order 2).

Suite time. The D86 testsets sum to about 6 s in the RED runs (they stop at their first error), so the time of the green suite and the gain from the memoization cannot be measured here; measure at stage 03. The memoization (below) removes repeated reference runs and repeated campaigns, so the green time is expected to be lower than the same suite without it, but no number is claimed.

### Test economy (revision)

No assertion and no seed changed. In `ex_d86_helpers.jl`: the stand-alone reducer runs (`d86_stand_alone`, `d86_stretch_final`, `d86_pair_ref`), the pure-function references (`d86_ref_freq`, `d86_ref_pa`, `d86_ref_bk`) and the independent series (`d86_complex_series`) are memoized by the key (kind, orbit data, precision, mode, tau, direction, member or spec text, step); the raw read of a chunk file (`d86_raw`) is cached by (path, modification time, size); plans are cached by fixture tag (`d86_plan`). The all-kinds indicator-only campaign is run once (`d86_all_ind_run`, threads 4, capacity all) and shared by D86q, D86t, D86v and D86w; the chain and window campaigns are shared by D86e to D86h and D86j to D86m; D86p reads the plans of those campaigns instead of planning again.

### Resolution of the ambiguities

Resolved by the corrections 1 to 7 of the spec ("Corrections at the D86 stage 02 checkpoint"): the tests and comments follow them. The rest are test assumptions for stage 03 to confirm or change.

| Item | Status | Text |
|------|--------|------|
| A1 | resolved by correction 6a | 3 controls (elliptic fixed point, hyperbolic fixed point, Y5); the existing fixture is used and the hand counts use ids 13, 14, 15 |
| A2 | resolved by correction 1 | the 0.1 rule applies only to an arm with a catalog method; fixtures use `extra_fractions = [0.1, 0.5]`; phase advance at the run length 8001 has 141 grid steps, bytes 8 224, capacity 972 762, asserted |
| A3 | resolved by correction 7 | an arm with `indicators` may omit `methods` or give `methods = []`; both are tested |
| A4 | resolved by correction 7 | a window is at least 8 x (order + 1); a malformed block with order 2 and the window 16 is in the list |
| A5 | resolved by correction 3 | root path `indicator`, one line per key, keys sorted, 1-based list index, no `budget` |
| A6 | resolved by correction 4 | `provenance/<member>` is an HDF5 group, one attribute per key |
| A7 | resolved by correction 6d | no Y5 rotation block; exact fixed points and the K = 0 map; the Y5 origin start covers `undefined window` and `degenerate` |
| A8 | test assumption | the seed convention of the seeded xi_0 is not stated; the tests read the stored `xi0`, check that it is a unit vector, that the direction source equals the frame rule, and that the stand-alone pair run started from it gives the stored columns |
| A9 | test assumption | D86h: Dx_r is a rounded norm; one eps relative to the BigFloat norm in lifted mode, `pair_start` bitwise in both modes |
| A10 | test assumption | O18 / D86g: B_SALI(n) of sali A15 is taken as 8 eps Lambda_n + SALI_cf * 2 B_S + 4 eps with B_S(n) = 8 eps (n + 3) (G_first = 3 for the shear) and B_meas = the SALI floor 4 eps; the stage 04 B_meas is not known here |
| A11 | test assumption | D86k: the bound 16 eps of naff-fma criterion 7(b) is stated for N in {1000, 4096}; the fixture windows are 32 and 64 |
| A12 | resolved by correction 2 | the K = 0 weighted Birkhoff check uses the window 1000, birkhoff_order 1, run length 2000 |
| A13 | test assumption | E25: the bits `refined1` / `refined2` ("false only") are not compared; `undefined window` is assumed as the exact bit name |
| A14 | test assumption | the in-memory layout of an indicator result is not fixed; see the API table; D86r edits `final`, `flags`, `scalars`, `series` in place |
| A15 | test assumption | D86f (a), (b): the seam is `RunHooks(frame = ...)`; `ex_campaign` rebuilds hooks when `clock` is missing, so every D86 test with hooks also passes a clock |
| A16 | resolved by correction 6b | at least 45 blocks covering every refusal class, several per class allowed; 69 are used |
| A17 | resolved by correction 6c | D86d hashes 1000 items per kind built from seeded values of every field with `item_text` and `item_hash`; `item_text` accepts any value with the properties of E27, so no plan item is needed |
| A18 | test assumption | D86p capacity: free memory chosen so that 9 orbits fit with the old 256-byte allowance and 8 with the 392 bytes of FLI, MEGNO, SALI plus the monitor |
| A19 | resolved by correction 5 | the attribute `range` of `scalars`: two binary64, lo then hi (the test checks the element type) |
| A20 | resolved by correction 4 | the key `indicator` is not merged; three members show three values, each read from its own group |

New points found in this revision (test assumptions):

- B1. Correction 1 names "an arm with indicator specs only" as exempt; an arm that holds methods and specs is read as not exempt (the arm "names at least one catalog method"), and the test for the mixed arm assumes the refusal.
- B2. Because the 0.1 rule still holds for the L1 twins, a window kind with an odd run length (phase advance, 2 W + 1) has no L1 twin: the orbit points of the phase advance items are not compared with an L1 item (I21 for that kind rests on the stand-alone reducer).
- B3. The grid target round(0.1 N) is not a handoff when tau does not divide it; the tests' independent grid applies the rule of D53 R2 item 1 (the first handoff not before the target), as correction 1 states.


### Correction round (2026-10-28)

Source: `experiments-d86-impl-notes.md`, "Tests believed wrong or unreachable" (17 items), with "Deviations from the spec" read for context. The folder suite gave 6 763 pass, 29 fail, 18 error; the D86 part 1 902 / 29 / 18. Each item below was checked against the spec text and against the code (by running the test, a scratch script, or the Indicators source). In all 17 items the test was wrong or the fixture could not test the criterion, and none of them shows a deviation of the code from the spec, so none is left red and nothing goes back to the implementer. Two points of the corrections where the fix needed a basis beyond the criterion text are marked "basis".

| # | Test (old line) | Old claim and finding | Spec line | Fix |
|---|-----------------|-----------------------|-----------|-----|
| 1 | chains 142 | `check_run(WeightedPhaseAdvance(.., PlanarObservable(1, 3)), 1, 33; d = 2)` must throw. Code: the limit is `1 <= i <= 2d` (`naff_reducer.jl`: "observable indices must lie in 1:2d"), so 3 is valid for d = 2. The claim of the implementer holds. | D86f(c): "an observable index beyond the dimension is refused at plan time"; the state of a wrapped map has 2d entries | the refusal is asserted for index 5, and the acceptance of index 3 |
| 2 | chains 152-154 | D86f(d) depends on the seeded xi_0: with u = (-0.544, 0.839) the second coordinate separates by 8.4e-9, inside [Dx/2, 2 Dx]. The claim holds (A8). | D86f(d): "A pair with Dx_r outside [Dx / 2, 2 Dx] (injected start) fails its chunk with kind separation and the pair id; the first rerun repeats it (R18 item 5)" | the start has both lifted coordinates at 1e9 (ulp 1.2e-7 > 2 Dx = 2e-8): B rounds back to A in both coordinates whatever u is (Dx_r = 0); orbit id, "separation", attempt 2 and the repeated first-attempt reason are still asserted |
| 3 | chains 246 | MEGNO closed form used `prod j = 1..n`. Wrong. | megno-spec M10(a): "Y(n) = ln(n^2 + 1) - (1/n) ln prod_{i=0..n-1} (i^2 + 1)" | product over i = 0..n-1 |
| 4 | windows 57 | `t[findfirst(...)]` is `t[nothing]` for the tau = 4 items (25 handoffs against min_per_cell x bins = 40). The spec names the entry only when it exists. | E25: "the first grid step at which the handoff count reaches min_per_cell x bins" (silent when it never does; the code stores 0.0, deviation 6 of the notes) | that entry is compared only when the run reaches the count; the length 18 is still asserted |
| 5 | windows 107 | The "edge condition" fails for Y5 with the derived range: the range is the exact bound padded by 8 eps, so z = ln mu sits at its edge by construction. Two further defects found when this was fixed: the test used the default 20-bin spec for the reference counts, and the eigenframe (direction pi/4) cannot give single cells: the column along the contracting direction is rounded off it and the rounding grows like mu^k, so after about 20 handoffs the recorded column is the expanding one (the stand-alone reducer does the same). | SN8b: counts "equal those of the closed form ... tolerance 0 under the edge condition (otherwise within the certificate)", D "equal to the closed form within 4 eps" | given range [-2, 2] (allowed by correction 5), direction 0.3, the reference counts and D from the closed form z_k = ln(norm(A^k v) / norm(A^(k-1) v)) in BigFloat(256) with the margin to the cell edges checked (> 1e-9), the spec of the plan used for the reference |
| 6 | windows 149, 150 | `big(...)` used before the local `big` of the same testset. Test defect. | none | local renamed |
| 7 | windows 171 | The assertion needs a warm-up that includes the control orbits: the constant series allocate about 340 KB of one-time cache in the transform. The claim holds (growth of later calls is 41 KB < 103 KB). The conjunct "the buffers would exceed 64 kB" was false for the 8 items of the fixture (64 000 bytes). | D86j(c): "After a chunk the resident host bytes exceed those before it by at most the stored results plus 64 kB (the buffer is released; measured by the allocation counters after a full garbage collection)" | one full pass over the same items as warm-up, then the measured pass; the fixture has 40 orbits (320 kB of buffers if they were kept) |
| 8 | windows 208 | The loop over the keys of the file visited attributes (`final@columns` and others are vectors of strings). Test defect. | D86j(f): "No dataset of the chunk file holds the series" | attributes (keys with `@`) are skipped |
| 9 | windows 268, 288 | `f0` has `mean_removal = false`, so the constant series at the fixed point (0, 0) is not degenerate. The claim holds. | naff-fma 11(b): "A window is degenerate when its samples, after the optional removal of the window mean, are all equal, and either mean removal is on or the common value is zero ... A window of equal nonzero samples with mean removal off is a line at frequency 0: status ok" | `degenerate` is asserted for `fm` (mean removal on), a zero frequency with `near_zero1` and no `degenerate` for `f0`; the manifest count is read from the `fm` controls chunk |
| 10 | windows 310, 328 | Y5 in wrapped mode has a state of two components, so `LiftedAngleObservable(1, 3)` is out of range; `plan.panel.orbits[o]` fails for the extra starts 16 and 17. Test defects. | E26: lifted "is built from the state coordinate and its winding count in wrapped mode, or the lifted coordinate in lifted mode"; the torus-free control has no count | `LiftedAngleObservable(1)` for a linear system; `d86_pinfo` returns `nothing` for the extra starts |
| 11 | windows 342 | Lifted K = 0 map, orbit 6 (p_0 = 6.1): error 16.54 eps against 16 eps. The recorder equals the stand-alone reducer bitwise (the main D86l comparison passes for the lifted observable in both modes), so the recorder is right. Basis: naff-fma 7(b) gates 16 eps for the "wrapped state with winding counts ... lifted post-kick momentum rebuilt from the winding counts"; in the lifted mode the coordinate itself is rounded at each step and 7(c) says its error is "about |q| eps, not gated". | naff-fma 7(b), 7(c); D86l: "within the bound of naff-fma criterion 8" (criterion 8 gates the algebra, 7(b) the K = 0 answer) | wrapped mode 16 eps; lifted mode 16 eps + max abs(q) eps (q read from the stored state, up to 400); this is a widening with the basis of 7(c) only, stated here for the owner |
| 12 | windows 378 | `plan.panel.orbits[o]` for the extra starts. Test defect. | none | the unused line is removed |
| 13 | run 207, 212 | The canonical hash included `backend`, `backend_fallback_reason`, `device`, `gpu_chunks`, which differ by design. The claim holds; all datasets are bit-identical. | D86p: "records bit-identical to the CPU loop"; I24 (datasets and attributes independent of backend and capacity) | the comparison is strict on every dataset and on every attribute except `backend`, `backend_fallback_reason`, `device`, `gpu_chunks`, `attempt`, `first_attempt_reasons` (`D86_BACKEND_ATTRS`); I first added `steps_per_launch` and `launches_per_chunk` and removed them again: the strict comparison passes without them. Mutation check kept: a changed dataset value, and a changed attribute outside the list (`horizon`), change the hash; a changed `backend` does not |
| 14 | run 318 | same, plus the rerun attributes `attempt` 2 and `first_attempt_reasons` | D86r: "the CPU rerun after an injected device fault gives the data of a CPU run" | the same list; the rerun is asserted separately (attempt 2, backend cpu, reason 5, first-attempt reason recorded) |
| 15 | store 57 | `scalars` was read for every window kind; E25 gives none for `frequency`. The claim holds. | E25, table row `frequency`: "Orbit scalars: none (planes = 1)" | `scalars` is read for phase advance and Birkhoff only; absence is asserted for frequency |
| 16 | store 168 | iterating the pairs of a `Dict`. Test defect. | R19 | `values(...)` |
| 17 | store 228 | The arm `a` had one run type, so its four chunks formed one launch group and the pause could not leave a chunk unrun. The claim holds. The first rewrite also asked for the manifest status "pending"; the code (and D53l) records "paused". | D86v: "a first group at 2.01 times the line pauses the arm, at 1.99 continues, as D53l"; D53l: the later chunks are paused and not run | the arm has two run types (horizons 100 and 80); asserted: status "paused arms", later chunks "paused" and not in `ran`, arm status "paused: cost cap", the other arm complete, the first group ok; at 1.99 every chunk ok |

Speed (no assertion weakened, no seed changed). `ex_d86_grammar.jl`: the spec hash was computed with one external `sha256sum` per item (6 000 processes); it is now computed once per kind and memoized, and the 1 000 items per kind are hashed by one external process per kind (`ex_sha256_many`), the independent implementation staying external. `ex_d86_store.jl` D86t: the 20 kill points, the 10 resumes and the stale and failed-pair checks run on a fixture of the same six kinds, both precisions, the direction sweep and the pooled counts, on the orbit 1 (S_L) and the extra starts (about 23 chunks instead of 71); the uninterrupted reference is one campaign. The seeds are unchanged; because the number of chunks M changed, the same seeds now pick other kill points.

Results, D86 files only against the current `src/` (the loader evaluates the helper definitions of the old files and skips their testsets; each D86 file is one testset of an outer testset; Julia 1.13.2, `-t 4`, `--check-bounds=yes`):

| File | Before (pass / fail / error, s) | After (pass / fail / error, s) |
|------|--------------------------------|--------------------------------|
| `ex_d86_grammar.jl` | 468 / 0 / 0, 114.1 | 468 / 0 / 0, 33.0 |
| `ex_d86_chains.jl` | 833 / 20 / 0, 24.0 | 854 / 0 / 0, 21.1 |
| `ex_d86_windows.jl` | 15 / 4 / 16, 13.2 | 44 / 0 / 0, 17.1 |
| `ex_d86_run.jl` | 284 / 4 / 0, 40.2 | 292 / 0 / 0, 39.7 |
| `ex_d86_store.jl` | 277 / 1 / 2, 110.4 | 286 / 0 / 0, 43.9 |
| `ex_d86_guards.jl` | 25 / 0 / 0, 3.7 | 25 / 0 / 0, 3.3 |
| D86 total | 1 902 / 29 / 18, 305 | 1 969 / 0 / 0, 158 (2 min 36 s in the last run) |

The "before" counts reproduce the implementer's numbers (1 902 / 29 / 18). The first compilation of each campaign is inside these times. The windows file has fewer assertions than its code paths because most of its checks are collected in `bad` lists (one `@test isempty(bad)` per loop); the testsets now run to the end, which they did not before (the errors stopped them). Left red: none. The old tests were not rerun in this round (the coordinator runs the full suite).

New points (test assumptions): C1. Y5 with a symmetric hyperbolic block and the direction pi/4 cannot be used for SN8b in binary64 (item 5); the closed form is tested for a generic direction. C2. The lifted-mode bound of D86l (item 11) is wider than 16 eps by the scale of 7(c); if the owner wants the criterion 16 eps in the lifted mode, that cannot hold for a lifted coordinate of 400.

## Amendment D94 (stage 02, 2026-10-31)

Spec: `experiments-spec.md`, "Amendment D94" (E32 to E43, R22 to R27, I28 to I37, O23, criteria D94a to D94v, owner decisions P69 to P86 as drafted). New files in `test/experiments/`, registered at the end of `runtests.jl` under the comment "Amendment D94": `ex_d94_helpers.jl` (fixtures, independent references), `ex_d94_grammar.jl` (D94a, D94b, D94k, D94u), `ex_d94_streams.jl` (D94c, D94f, D94h, D94i at function level), `ex_d94_panel.jl` (D94c to D94j, D94p, D94t at builder level), `ex_d94_plan.jl` (D94i, D94l, D94m), `ex_d94_run.jl` (D94n, D94o), and `ex_d94_golden.jl` (D94b golden values, data). Nothing is written in `verify/` and nothing under `data/`.

Fixtures. All values are the suite's own (no study value). Builder: fixture A (K list `0, 1.5, 5`, seed 20261012, 64 random points per K, `r_max` 3, `gate_rounds` [1], sizes at most 3 per cell, `controls = "none"`, `db_size` 6, shares `0.4 ... 0.75`, one share `1/3`) and fixture B, which differs in every value (K list `0, 0.9, 3`, seed 777, 48 points, `r_max` 2, gate round 2, other sizes, shares and `db_size` 3). The other keys are those of `ex_block_default()` (`N_scr` 2000, `w` 100, `q_max` 2, `grid_side` 8). Runner: a hand panel of 16 orbits in 9 round cells (rounds 1 to 3; cells (1,T) 2, (2,T) 2, (2,C) 2 in round 1; (2,T) 2, (2,C) 1, (3,S) 2 in round 2; (2,T) 2, (2,C) 2, (3,S) 1 in round 3; ids in the order of E36), one D orbit per cell (ids 1, 3, 5, 7, 9, 10, 12, 14, 16), `db_size` 5, no controls; block with the arms `ref` (P, L1, each_round), `dd` (D, L5, closure), `db` (D_B, L4, closure), Float64, horizon 20. Hand tables of the plan (computed by hand, then confirmed by the independent reference in a guard testset that passes before the code exists): |D_R| = 3, 6, 9 for R = 1, 2, 3; D_R per K index = (1,2,0), (1,4,1), (1,6,2); D_B allocation for b = 5: R = 1 all of D_1 (3 <= 5), R = 2 and R = 3 both (1, 3, 1) (floors (0,3,0) and (0,3,1), remainders 5/6, 2/6, 5/6 and 5/9, 3/9, 1/9; the tie of R = 2 goes to K index 1 and 3). Plan counts: ref 6, 11, 16 items and 3, 6, 9 chunks for R_plan 1, 2, 3; closure at R = 3: dd 9 items in 9 chunks, db 5 items.

Golden values (D94b). `ex_d94_golden.jl` holds, for the four lattice builds of `ex_panel.jl` (tags `base`, `k0-full`, `noell`, `k0-empty`, the same builds), the SHA-256 of the canonical panel file (TOML parsed, manifest keys `git_sha`, `git_dirty`, `package_version`, `julia_version`, `stablerngs_version` removed, printed sorted), the orbit count, the manifest key list and the sidecar key list. Computed with the code before the amendment, commit `7f70aa793bee3ca8e1620d18a85adfe4045afdb9` (`git rev-parse HEAD` at the time; the file header says so), by the script that is the body of `d94_lattice_builds` and `d94_canon_sha` in the helpers. The run block and plan side of D94b and D94k reuse the D86b golden file (`ex_d86_golden.jl`, code before D86), which is the golden of the code before this amendment as well (D94 changes no byte for a block without a key of the amendment).

### Criterion to test

| Criterion | Tag | File: testset | Asserted |
|-----------|-----|---------------|----------|
| D94a | S | grammar: "D94a valid inputs are accepted and read back" | defaults (`screen_source` "lattice", `r_max` 1, `gate_rounds` [1], `controls` "standard", `newton_grid_side` = `grid_side`), each new key read back, closed form and float fractions, all keys together, raw values kept |
| D94a | S | grammar: "D94a malformed inputs are refused ..." | 39 malformed inputs (one per refusal class of R22 item 3: unknown source, `screen_points` with lattice / missing / 0 / 1.5 / text, `controls`, `newton_grid_side` x2, `r_max` x2, `gate_rounds` x6, `db_size` x2, `d_fraction` or `db_size` without `r_max`, `quota` with `n_c`, quota x8, fraction x5, seed 2^64, three threshold-like keys), each refused naming the key; 8 of them again through `build_panel`, which writes no file (panel, provenance sidecar, pool sidecar) |
| D94b | S | grammar: "D94b absence of change ..." | four lattice panels equal the golden canonical SHA-256, orbit counts, manifest and sidecar key lists, no pool sidecar, no `round`, `in_D`, `point_id`; D86b block hash, plan hash, 18 chunk keys and hashes unchanged; no round in a cell name, no `R_plan` in the plan text of a panel without rounds |
| D94b | [full] | not here | real P1 panel and the 1363 chunk hashes: stage 04 |
| D94c | S | streams: "D94c screening points ..." | first 1000 points of K index 1 to 3 for two seeds equal the reference bitwise (tolerance 0), in [0, 2 pi), distinct; another seed or K index changes them; prefix property in M; x first then p from 256 bits |
| D94c | S | panel: "D94p determinism" | points identical for `ntasks` 1, 4, 23 and chunk 7 (through the panel bytes and the pool sidecar bytes), count = `screen_points` (D94d) |
| D94d | S | panel: "D94d class bits ..." | sidecar bits equal the per-point evaluation with the verified screening and predicates (tolerance 0) for both fixtures, hash of the bit vector, run-length form, only ids and counts; K = 0 closed form of O2 for every random point; a lattice build with the key spelled out equals the base orbits, cells and periodic table |
| D94e | S | panel: "D94e draw on hand tables" | 14 fixtures (pool smaller than quota, runs out in round 2, S and C overlap, identical pools, C and T overlap, K = 0 gate in round 1, size 0 class, `r_max` 1, pool equal to quota, empty, shared points over two rounds, seeded 60 points, short stays short, C before T): pool, drawn, status of the hand cells, forced sets, not drawn; ids in draw order equal the reference; no id twice; class bit of the class; used set |
| D94e | S | panel: "D94e draw in the builder ..." | fixtures A and B: orbits (round, K index, class, draw index, id, point id, start bitwise for pool classes, X and R rules, D flag, seed) equal the independent reference built from the sidecar and the periodic table; no point id twice per K, no start twice; class bits; short or empty stays; one record per (round, K index, class); pool recorded = sidecar pool minus the used set |
| D94f | S | streams: "D94f stream seeds ..." | the four seed functions equal `sha256sum` for 1000 seeded tuples each (O23b); round 1 differs from the base text; 336 stream seeds of one seed are distinct |
| D94f | S | panel: "D94f prefix ..." | `r_max` 1 and 2 against `r_max` 3: start, class, id, seed, round, D flag bitwise; sidecar unchanged; a smaller size of C at K index 3 changes no start of another cell and keeps the first two draws of its round 1 |
| D94g | S | panel: "D94g K = 0 gates and ids" | K = 0 orbits only in the gate rounds (fixture A [1], B [2]), only T and R, `q` 0 outside the gates, C, S, X undefined; ids 1 to N in the order of E36; id and seed of rounds 1 and 2 equal for `r_max` 2 and 3; seeds equal E16 (in the generic check) |
| D94h | S | streams: "D94h D sizes ..." | `d_size` for all n up to 300 and 40 seeded fractions equals the exact integer form; 20 fixtures of `d_indices` equal the reference stream |
| D94h | S | panel: "D94h D in the panel ..." | number of D orbits per cell = floor(f n + 1/2); another share of the same cell changes no start and no flag of other cells; another cell's share, `db_size` and `controls` change no flag and no start; the drawn orbits are those of the base bit for bit |
| D94i | S | streams: "D94i D_B allocation and selection" | 2000 seeded allocations equal the exact rational reference; hand allocations; `db_subset` equals the reference for R = 1, 2, 3 on the hand D, independent of the order of the list, empty for b = 0, and on a seeded D of 240 for 5 sizes; allocation per K recounted; R in the stream |
| D94i | S | plan: "D94i D_B in the plan ..." | closed plans at R = 1, 2, 3: D_B = reference, size min(5, \|D_R\|), subset of D_R, per K index = hand allocation; D arm = D_R; open plan holds neither arm |
| D94j | S | panel: "D94j controls, counts ..." | totals recounted, `controls` list, round-cell counts equal orbits and statuses; no control and no `control` class with `"none"`; standard controls last, Y5 last; manifest keys of the amendment (source, points, `r_max`, gates, `db_size`, quota, fractions, extended stream rule text, pool counts only); no screening-value key in the panel or the sidecar |
| D94k | S | grammar: "D94k valid blocks ..." | text lines of `release` and the new subsets, hash = platform SHA-256, free arm without release, subsets allowed per release, key order, D86b block hash |
| D94k | S | grammar: "D94k malformed blocks ..." | 13 malformed blocks at block level (unknown, number, empty, list, bool, capital `release`, `D_B` with each_round, unknown subset, `release` in primary / health / a spec, `round_log`, `r_max` as keys) and 3 at plan level (release with a one-round panel, release without a log at run time, `D` with a panel without `in_D`; the dry plan of `check = true` is allowed and says that no round is released), each naming the key path, 0 files |
| D94l | S | plan: "D94l plan with rounds ..." | six cuts (empty log, continue at 1, at 1 and 2, close at 3, 2, 1): R_plan, closed flag, item and chunk counts by hand per phase and round, cell names with the round, no round beyond R_plan, no closure arm before closure, closure ordinals after all each_round ordinals; ordinal, key, hash and item hashes of the each_round chunks equal in every cut; plan text for 1, 4, 23 and all threads; reordered keys; log hash and `R_plan`, `closed` in the text; log unchanged (I37); a panel from the builder feeds the plan |
| D94m | S | plan: "D94m round log and guard" | 16 logs: empty, continue at 1, at 1 and 2, close at 2, at `r_max`, at 1, gap, repeated round, changed panel hash, changed preregistration hash, broken chain, changed ref digest, entry after close, continue at `r_max`, unknown decision, changed count (data); the stated R_plan and closed flag or the refusal naming the entry, 0 files through `run_campaign`; missing file and junk line; closure arm named without closure, round beyond R_plan; the entry point returns 1 naming the entry |
| D94n | S | run: "D94n no peeking ..." | campaign of 4 runs through the log: no closure chunk file exists in the stores of rounds 1 to 3, the hook reports reads of ref chunks only (datasets) and no read of a closure file (attributes included); round 1 files skipped in later runs; closure runs only at closure; manifest `rounds` table; log never written |
| D94o | S | run: "D94o resume across rounds ..." | rounds killed at seeded points (seed recorded) and resumed with another thread count equal one run of the closed plan in every dataset and attribute (canonical read-back, closure arms included, SHA-256 equal); round 1 files not stale; a changed panel file makes them stale and the run stops |
| D94p | S | panel: "D94p determinism" | panel and pool sidecar bytes equal for `ntasks` 1, 23, chunk 7, second build; thread count only in the provenance sidecar |
| D94q | V | not here | stage 04 (O23 on the fixture panel and the reduced real panel; generator check on 1000 numbers) |
| D94r | V | not here | stage 04 (O24, O25) |
| D94s | V, [full] | not here | stage 04 (the real test panel; O23 to O26 at full size; wall time, memory, empty data folder) |
| D94t | S | panel: "D94t the suite runs with a second fixture ..." | the generic checks of the helpers (`d94_check_panel`) on fixture B, which differs in every value but the source (both random: a lattice panel has no rounds) |
| D94t | V | not here | the `verify/` source search of the p3 values: stage 04 |
| D94u | S | grammar: "D94u layering and entry point" | no Analysis import in the Experiments source, no Experiments import in the layers below (code lines only), `--round-log` once in the usage text and known to the parser, unknown option still refused, no amendment name in `run_cli.jl`, a refused log exits 1 naming the entry with 0 files, stop statuses nonzero |
| D94v | stage 05 | not here | file checks at stage 05 |
| guards | S | grammar, panel, plan, run: five "D94 references ..." testsets | the helpers on today's code: hand tables of D_B and D sizes; the independent pool draw reproduces all 14 hand tables; the panel reference runs on the manifest of a lattice build; the log writer chain; expected counts; a campaign of the code that exists reads back with the helpers' readers and is thread-count independent |

### API assumed by the D94 tests (stage 03 implements these names)

Panel input (`panel_inputs` result fields, R22): `screen_source` (`String`), `screen_points`, `r_max`, `gate_rounds` (`Vector{Int}`), `quota` (`Dict{Int, Dict{String, Int}}` by K index then class), `d_fraction` (`Dict{Int, Dict{String, Rational}}`, compared with `==` to `7 // 20` and the like), `db_size`, `newton_grid_side`, `controls` (`String`). TOML keys are those of R22; `quota` and `d_fraction` are tables `{"1" = {T = 3, R = 2}, "2" = {...}}` (K index as text, class letter as key).

Functions of `Chaoslab.Experiments` (not necessarily exported; the tests call them through `EX`):
- `random_screen_points(seed, i, M)`: the first M points of K index i (E32), indexable pairs `(x, p)`.
- `screen_stream_seed(seed, i)`, `round_stream_seed(seed, i, class, r)`, `d_stream_seed(seed, r, i, class)`, `db_stream_seed(seed, R, i)`: `UInt64`; `class` a `String` or a `Symbol`.
- `draw_pool_rounds(seed, i, bits; quota, r_max, active = 1:r_max)`: the draw of the pool classes S, C, T of one K by round (E34, E35) from a class bit vector (`UInt8`, T 0x01, C 0x02, S 0x04, one entry per point id); `quota` a `Dict("T" => q, ...)`; `active` the rounds in which the cell is drawn (the gate rounds of K = 0); returns a vector with one `NamedTuple (round, class, pool, q, drawn, status, reason)` per (round, class), `drawn` the point ids in draw order, `status` one of "populated", "short", "empty", "not drawn".
- `d_size(f::Rational, n)`, `d_indices(seed, r, i, class, n, f)` (sorted draw indices of D of one round cell), `db_allocation(n::Vector{Int}, b)`, `db_subset(seed, R, DR, b)` with `DR` a vector of `(id, k_index)`; the result is the sorted ids of D_B.
- `plan_run(prereg, panel; code_version, ntasks, round_log = nothing, check = false)` and `run_campaign(...; round_log, arms, up_to)`; `plan.rounds` is a `NamedTuple (R_plan, closed, log_sha256, ...)`; the plan text gains the lines `R_plan=<n>`, `closed=<true|false>`, `log_sha256=<hex>` (and the words "no round released" when `check = true`). `arms` (names of the arms the caller wants run) and `up_to` (highest round wanted) are library-level keywords: the entry point has only the log option, so the refusals "a run that asks for a closure arm without a closed log" and "a run for a round beyond R_plan" can only be asked through the library (spec tension, see the pinned readings).
- `RunHooks(read = f)`: the runner calls `f(kind, path)` for every read of a chunk file, `kind` `:attrs` (root attributes only) or `:datasets` (any dataset).
- Entry point: option `--round-log <path>` (one occurrence in `CLI_USAGE`); a refusal prints the message and returns 1.
- Panel file: orbit keys `round`, `point_id` (pool classes only), `in_D`; manifest keys `screen_source`, `screen_points`, `r_max`, `gate_rounds`, `db_size`, `quota`, `d_fraction`, `stream_rule` (text holding `chaoslab-screen-1|<seed>|<K index>`, `chaoslab-panel-1|<seed>|<K index>|<class>|<round>`, `chaoslab-d-1|<seed>|<round>|<K index>|<class>`), `pools` (rows `k_index`, `class`, `count`), `round_cells` (one row per (round, K index, class), undefined and not drawn included: `round`, `k_index`, `class`, `pool`, `q`, `drawn`, `status`, `reason`); `totals` and `controls` as before. The plan reads `manifest.r_max` (a panel has rounds when it is present and above 1), `manifest.db_size`, the orbit keys `round`, `in_D`, `k_index`, `class`, `run_seed`.
- Pool sidecar `<out>.pools.toml`: tables `k.<i>` with `points`, `bits_sha256` (SHA-256 of the bytes of the class-bit vector, one `UInt8` per point id), and `T`, `C`, `S` as lists of `[first, last]` runs of consecutive point ids; no other key.
- Chunk cell in a plan with rounds: `k<i>:<class>:r<round>`; run manifest key `rounds` with `R_plan`, `closed`, `log_entries`, `log_sha256`, `D_size`, `DB_size`, `DB_allocation` (vector per K index), `release` (arm name to release).
- Run block: arm key `release` (`"each_round"` or `"closure"`), arm `orbits` values `"D"` and `"D_B"`; error text `run block \`arm[1].release\`: ...` (the path form of the existing reader).

### Readings pinned where the spec allows more than one

1. Recorded pool size of a round cell (E35 "at the start of the round, after removing the used set"): the candidate count M_c of E34 at the moment the cell is drawn, so the classes drawn earlier in the same round are already removed (fixtures 3, 4, 5, 14 depend on it).
2. The manifest holds a record for every (round, K index, class), also for undefined and not drawn cells (status words as E35).
3. TOML shape of `quota` and `d_fraction` (K index as text key, class letter as key); undefined classes at K = 0 may be absent or 0 in `quota`; `d_fraction` accepts decimal text, a TOML float, and `a/b` text (the closed form). `d_fraction` and `db_size` without `r_max` are refused (R22 item 3); combinations of the new keys with `screen_source = "lattice"` are not tested.
4. A seed above the generator's range is read as a seed of 2^64 or more.
5. Round log text (E40, no format is given): an entry is the lines `round=<r>`, `decision=<continue|close>`, one `count.<name>=<integer>` per count in name order, `panel_sha256=<hex>`, `prereg_sha256=<hex>`, `ref_digest=<hex>`, `prev_sha256=<hex>`, each ending in a newline; the log is the concatenation of the entries. `panel_sha256` is the SHA-256 of the panel file bytes, `prereg_sha256` the header hash of the preregistration, `prev_sha256` the SHA-256 of the text of the previous entry and, for the first entry, the SHA-256 of the empty text (e3b0c442...). "Entry N" in a refusal is the 1-based position in the file.
6. Ref arm and digest: the ref arm is the set of arms with `release = "each_round"`; the digest is the SHA-256 of the sorted chunk hashes of its chunks of the rounds 1 to r, each hash followed by a newline, the round read from the cell name `:r<round>`. The guard compares the digest of the entry with the digest of the plan's chunk hashes (reading A), and may in addition compare it with the `chunk_hash` root attribute of the ref chunk files present in the store. Reason: D94o runs the closed plan once on an empty store with the log already closed (I33), which needs a digest that does not require the files to exist; the test logs are written from the `chunk_hash` attributes of the files of the round-by-round store, which equal the plan's hashes.
7. `D` and `D_B` need `in_D` in the panel: the refusal comes at plan time whatever the log says (an open log plans no closure arm, yet the block is invalid).
8. The dry plan (`check = true`) holds no round: `R_plan` 0, closed false, the text says "no round released"; it is not an error that it has no chunk.
9. Plans of two blocks that list their keys in another order are equal but for the `log_sha256` line (the log carries the header hash of its preregistration, which differs).
10. Chunk order: each_round chunks first, round ascending; closure chunks after them; the order inside the closure phase is not tested (E41 says round ascending, P84 says block order).
11. The canonical read-back compared in D94o leaves out the root attribute `plan_sha256` besides the times and host fields of I14: a chunk file carries the hash of the plan that wrote it, which holds R_plan and the log hash.
12. A K = 0 stream of the screening and the round stream are indexed by K index, so K = 0 and K > 0 use the same rule; the tests give K = 0 as index 1 of both fixtures.
13. The panel of the random source with rounds does not need `in_SD`, `in_SL` (nothing in the builder-level tests reads them); the hand panels write both false because the existing plan reader requires them.

### Stage 04 items (nothing written in `verify/` now)

D94b [full] (real P1 panel byte-equal except host and time fields, plan hash and 1363 chunk hashes); D94q (O23 on the fixture panel and on the reduced real panel, generator check on 1000 numbers of the installed library); D94r (O24 screening classes on 200 random points per K, O25 overlap with P1 and p2 starts, smallest distances); D94s (the real test panel: orbit count at most 7430, |D| at most 1309, K = 0 orbits the 80 of round 1, every round cell record and pool size, O23 to O26, wall at most 2 hours on 23 threads, memory below 8 GB, empty study data folder); O26 (round log reader against a log written by an independent script, one altered byte per field); D94t source search of the p3 values; process-level thread counts (`julia -t 1/4/N`) for the panel and the plan bytes (here `ntasks` 1, 4, 23 stands in, as in AC19). D94v is a stage 05 file check.

### RED log

Run: a script (`d94-red-log.txt`, same folder as this text) that includes `ex_helpers.jl`, `ex_run_helpers.jl`, `ex_d86_helpers.jl`, one quick earlier file (`ex_subsets.jl`, 67 pass) and the D94 files, one testset per file, `julia --project -t 4`, 41 s. The whole experiments suite (`test/experiments/runtests.jl`, which the root `Pkg.test` runs among all modules; there is no switch to run one module) is far above the 30 minutes, so the full run was not made; `runtests.jl` was parsed (the appended includes are the same files in the same order). Totals of the D94 files: 238 pass, 52 fail, 28 error, 318 tests (the pass count holds the guards and the refusals the old reader already makes).

| File | Pass | Fail | Error |
|------|------|------|-------|
| ex_d94_grammar.jl | 106 | 52 | 5 |
| ex_d94_streams.jl | 0 | 0 | 9 |
| ex_d94_panel.jl | 51 | 0 | 9 |
| ex_d94_plan.jl | 9 | 0 | 3 |
| ex_d94_run.jl | 5 | 0 | 2 |

Causes. Every error is a missing function or keyword: `UndefVarError` for `random_screen_points`, `screen_stream_seed`, `d_size`, `db_allocation`, `draw_pool_rounds`; `ArgumentError: panel input screen_source: unknown key` (nine builder-level testsets); `ArgumentError: run block arm[1].release: unknown key`; `MethodError` for the keywords `check` and `round_log` of `plan_run` and for the field `read` of `RunHooks` (the campaign fixture of D94l, D94m, D94n, D94o, so these four testsets stop at their first line and their later code is not exercised in the RED run). The 52 fails are the refusals of D94a (the old reader refuses an input with the new keys, but names another key or does not refuse: 42), of D94k (7) and of D94u (3, the usage text and the option). Tests that pass today: the guards (hand tables of the references, the log writer, the expected counts, the readers on a campaign of today's code), D94b (absence of change, as D86b), the refusal cases of D94a, D94k and D94u whose key is unknown to the old reader, and the layering scans.

Checks of the test code itself, outside the suite (scripts in the scratchpad, not committed): (1) a stand-in builder written from the reference (the same reference that the tests use, so the test only shows that the code of the builder-level testsets runs and is consistent): 1396 assertions of the panel file pass, after one error in the stand-in was fixed (R starts depended on ids), and the two testsets that need the module (hand tables with `draw_pool_rounds`, the lattice build with the new key) are the only errors; (2) stand-ins for the function-level API (`random_screen_points`, seeds, `d_size`, `d_indices`, `db_allocation`, `db_subset`, `draw_pool_rounds`) defined from the reference: the testsets of the streams file and the hand tables pass (645 assertions). The plan and run testsets could not be exercised without the module; they were reviewed by reading, and their helpers (hand panel, block, fixtures, log writer, expected counts, readers, canonical read-back) are covered by the guards.

Audit. Coverage: every (S) criterion D94a to D94p, D94t (S part), D94u maps to at least one testset above; D94q, D94r, D94s, D94t (V part) and the [full] parts are stage 04 items; D94v is stage 05. RED: see the causes; the tests of the old reader that pass today are listed. Reproducible: every random draw is a StableRNG with a seed `EX_SEED + 31000 + 50 n + sub` (n = letter of the criterion, sub below 50), or the stream of the amendment itself recomputed by the platform SHA-256; the fixtures use the seeds 20261012 and 777 of the panel. No memory values: the only recorded values are the golden SHA-256 of D94b, generated with the code before the amendment (the script is in the helpers and the commit is named in the golden file); every other expected value is a hand table or computed by the independent reference from the spec text. Time: the D94 files run in 41 s in RED; the GREEN run is estimated at 90 to 130 s on 4 threads (12 panel builds of about 2 s, 16 campaign runs on at most 30 chunks, 4000 SHA-256 values in batches of 100); to be measured at stage 03.

### Rework at stage 03 (D94)

One line of an earlier test, owner decision 2026-10-31: `test/experiments/ex_d86_guards.jl` (D86x) lists the options of the usage text exactly; the list gains `--round-log`, which D94u and R26 require once in the usage text. The two assertions could not both hold. Precedent: D58 added `--prior-record` to the same list. No D94 test changed; no assertion weakened. D86x passes 8 of 8 after the change.

## Amendment D96 (stage 02, 2026-11-03)

Tests: `test/experiments/ex_d96.jl`, registered in `test/experiments/runtests.jl` after the D94 files. Reuses the D86 and D94 helpers; the only new helper is `d96_canon` (canonical `path = repr(value)` text of a nested table, keys sorted). No existing test or source file changed.

| Criterion | Test | Expected now |
|-----------|------|--------------|
| D96a, R28, P116 (first run completes, no table entry) | `D96a closure-only indicator specs`: block with ref (each_round, L1 and L5 on P) and closure arms tc (tg, D) and wc (fq, D_B, wrapped); first `ex_campaign` with an empty log has status complete, the manifest has no `indicators` entry for tg and fq, no closure arm chunk exists | RED |
| D96a (closure run lists the specs) | same testset: rounds 2 and 3 (log closes), then the closure run: `indicators` holds tg and fq with kind, spec (text), spec_sha256, budget, bytes_per_orbit (M, R, S, B, total), chain; fq has windows [16, 32] and run_length 64, tg has neither | RED (not reached) |
| D96b, I38 (spec in an each_round and a closure arm) | `D96b golden indicator tables`: block tr (each_round: tg, fq) and tc (closure: tg); `EX.indicator_manifest` of the plan before closure, SHA-256 of `d96_canon` | PASS |
| D96b, I38 (block without rounds) | same testset: `d86_all_block()` (six kinds), plan without rounds | PASS |
| D96c | unchanged full suite | no existing test edited |
| D96d, O27 | stage 04 (verify), not a package test | not in the suite |
| I39 (no other output changes) | covered by D94/D86 golden chunk hashes already in the suite (D86b, D94 plan hashes); no new test | existing |

RED result (experiments suite, `julia --project=verify -t 4`, 7m12s): 9246 pass, 1 fail, 1 error, 9248 total. The error is the new D96a: `ArgumentError: collection must be non-empty` from `first(i for i in plan.items if i.method == id)` in `_indicator_manifest` (src/Experiments/run_indicator_report.jl), reached from the first `ex_campaign`. D96b: 3 pass. The one fail is not new: `D86b absence of change: a block without specs` (ex_d86_grammar.jl:207, chunk file SHA-256 list differs from the golden, 17 of 18 entries) in this run environment (`--project=verify`); the D96 files load after it and cannot affect it. To be checked in the project environment.

Goldens (SHA-256 of `d96_canon(EX.indicator_manifest(plan))`, taken at commit 8c3bac0, before D96, by running the helpers outside the suite; the table is a pure function of the plan):

- both (`d96_block_both`, plan with an open empty log): `2d0bb10a68d859cdaa97c026f4d82ea7b20e0a4c1c7887a74df35e0e2e649d9a`
- no rounds (`d86_all_block()`, std panel): `331567fafe4b4d3dfbdc92ce6ce10f203daab261d73bbfffe5c4f5a212834f1e`

Not testable in the suite: O27 (real-runner fixture campaign through `bin/chaoslab.jl run --round-log` and byte-identity of the CLI and library logs) is stage 04. The golden covers the table (R19 terms), not the manifest bytes as a whole: the manifest also holds run-time fields, and I38 for the whole manifest rests on the existing golden manifests of D86 and D94.

RED confirmed by the whole package suite (`Pkg.test()`, default environment, 28 min 13 s): 1404601 pass, 1 error (D96a, `ArgumentError: collection must be non-empty` in `_indicator_manifest`), 1 broken (existing, weighted-birkhoff). D86b "a block without specs" fails under `--project=verify` (17 of 18 chunk hashes) and passes in the default environment: environmental, not a D96 effect. Approved by the owner on 2026-11-03.

Test correction found at stage 03 (owner decision 2026-11-03): D96a compared the manifest budget of each spec with the raw fixture budget (Float64 and Double64). The block keeps only the precisions of the arms holding the spec (D86 item 1, `run_indicator.jl`), and the fixture's arms use Float64 only, so the expectation was wrong, not the code. The check now compares with the Float64 line alone (`ex_d96.jl`, one line).

## Amendment D125 (stage 02, 2026-11-20)

Status: draft for the stage 02 checkpoint. Spec: `experiments-spec.md`, "Amendment D125" (approved at stage 01, commit 0ba20e1). No file under `src/` and none under `data/` is touched; no existing test is edited; `runtests.jl` gains one registration block at its end.

### Files

| File | Lines | Holds |
|------|-------|-------|
| `test/experiments/ex_d125_helpers.jl` | 388 | seeds, spec-text references (E46 to E56 streams, class bits, Lambda_q, floor, draw, exact control exponents), fixtures A and B, hand panel, run builders, lower-layer references |
| `test/experiments/ex_d125_ref.jl` | 118 | reference screening by the verified Benettin on the identical orbit, reference cell, panel and generic panel check |
| `test/experiments/ex_d125_golden_fn.jl`, `ex_d125_golden.jl` | 69, 75 | golden capture function (shared by the generating script and the test) and the generated values |
| `test/experiments/ex_d125_a.jl` | 73 | D125a (golden) and D125u |
| `test/experiments/ex_d125_grammar.jl` | 171 | D125b, D125i |
| `test/experiments/ex_d125_panel.jl` | 206 | D125d to D125h |
| `test/experiments/ex_d125_items.jl` | 261 | D125c, D125j, D125k, D125l, D125m |
| `test/experiments/ex_d125_est.jl` | 167 | D125n, D125o |
| `test/experiments/ex_d125_store.jl` | 174 | D125p to D125t |

Registered after the D96 line in `runtests.jl`, in the order helpers, ref, golden_fn, a, grammar, panel, items, est, store (comment "Amendment D125"). Every file is below 400 lines.

### Golden records (D125a, O28, I40)

Mechanism: `d125_golden_capture(study; plan, log)` reads the tracked preregistration and panel of a study (under `workspaces/study/`, never `data/`), builds the plan with the fixed code version `d125-golden-code` (the real chunk hashes and the round-log digest depend on the hash of `src/`, so they cannot be reproduced after any source change; the plan structure can), and records SHA-256 of: the preregistration and panel bytes, the plan hash and text, the item hashes, the chunk keys and chunk hashes, the item texts of a seeded sample of min(10^4, n) items, the block hash and the indicator manifest. The values were captured with the code of commit 0ba20e1 (before any D125 source change) and are stored in `ex_d125_golden.jl`. Study p2 runs on the p1 panel. For p3-abstention the tracked round log names the code version of its day, so the test writes a synthetic log for `d125-golden-code` (stored in the golden file as `p3_log`) and the plan is built against it. Counts: p1 15569 items in 1363 chunks, p2 26964 in 695, p3 45148 in 1080. The tests PASS now and must pass after stage 03. The rebuild of the real panels (37 minutes for p1) runs only with `CHAOSLAB_D125_FULL=1` (the criterion's `[full]` tag, stage 04). The fixture goldens of D86b, D94b and D96b stay asserted in their own files.

### Criterion to test

| Criterion | Test (file) | Expected now |
|-----------|-------------|--------------|
| D125a | `D125a golden records`, `real manifests ... agree`, `fixture goldens ... unchanged`, `rebuilt real panels (full)` (a) | PASS (4 testsets, 52 assertions) |
| D125b | `D125b valid panel inputs ...` (fixtures A and B, read back), `D125b malformed panel inputs ...` (59 cases through `EX.panel_inputs`, 8 through `build_panel` with 0 files) (grammar) | RED: `panel input classes: unknown key` |
| D125c | `D125c systems ...` (items): exact parameters at three precisions (0 ulp against 1024 bits), Y3 mu = 0 and chain eps = 0 against the standard map bitwise over 1000 steps, wrapped lift, flow loop of the integrator step bitwise for both fixture integrators, wrapped request on a flow refused | 16 PASS (lower layers), 1 FAIL (the refusal, RED) |
| D125d | `D125d screening points`, `D125d starts of the flow cell` (panel): `EX.systems_points`, `EX.systems_flow_starts`, KS bound, energy defect, empty window refused | RED: UndefVarError |
| D125e | `class predicates ...`, `Lambda_q by the nearest rank` (35 assertions), `class bits ... 200 points per cell kind` (panel) | RED: UndefVarError, unknown key |
| D125f | `draw and subset D ...`, `built panel equals the reference draw ...` (panel) | RED |
| D125g | `controls` (panel): `EX.control_exponents`, 1024-bit comparison, multiplicity, refusal, panel records | RED |
| D125h | `determinism of the panel and forbidden content` (panel): ntasks 1, 4, 23, chunk 64, 4096, 7, sidecars, fixture B | RED |
| D125i | `D125i valid blocks ...`, `D125i malformed blocks ...` (grammar): about 60 malformed blocks, at least 2 per estimator kind, merge by id | RED: `run.integrator: unknown key` |
| D125j | `D125j items, hashes, frames and plan` (items): hand count 54 items in 29 chunks, byte-exact item text, hash sensitivity (frame, step, cell), five frames and the same label merging, frame rule bitwise for k = 2, 4, d, plan for 1, 4 and all threads and key order, old items unchanged when an arm is added, unused estimator refused | RED |
| D125k | `D125k full spectrum ...` (items): (a) prefix at sampled grid steps, 0 difference for L1, L3, L4, L4b, L5; (b) spread over the QR family at most 16 d^2 eps / (tau h); (c) L1 against L5 at most 16 eps (N + G_1) / (N h); (d) identical orbit; (e) Double64 and BigFloat(256) against Float64 over the setup check steps; (f) `EX.hot_loop_bytes` 0 for four kind and dimension pairs | RED |
| D125l | `D125l diagnostics for d` (items): eps_pair and eps_sum on 1000 spectra (d = 4, 6, 10), thresholds with the factor d, flags above and below, drift reading momentum components | RED: UndefVarError (1000 errors) |
| D125m | `D125m indicators ...` (items): SALI, FLI, MEGNO, GALI, OFLI finals bitwise on the fixture orbits; six refused chain or key cases; OFLI frame parallel to the field | RED |
| D125n | `D125n continuous QR items` (est): library loop bitwise at every target (orders 2 and 4, k = 1, 2, d), targets, refusals (tau, horizon, map cell), state equals L5, unit, guard, sixth reason | RED |
| D125o | `transients of synthetic pilot spectra` (22 cases) and `items equal the library ...` (est): n*, n_f, n_b, U and the two error kinds; library equality; summary against the recomputation from the series; checkpoint equals store; threads 1 and 4; `clv_bytes`; failing orbit | RED |
| D125p | `D125p backend` (store): cpu, auto and gpu with and without a simulated device, byte-identical datasets, empty reason for cpu, sixth reason otherwise, no tenth reason | RED |
| D125q | `D125q store and resume` (store): two killed-and-resumed campaigns (resumed with 1 and 3 threads), stale panel, layout of R40 by the raw reader | RED |
| D125r | `D125r memory` (store): bytes(orbit) by hand for five items, capacity for three free-memory values, refusal naming kind, bytes and free memory, capacity independence | RED |
| D125s | `D125s health and controls` (store): non-finite value (both attempts and first attempt only), control rule for y5 at d = 4 and 6 and the chain origin, shifts at the first and last exponent, zero exponent | RED |
| D125t | `D125t manifest and pilot` (store): new keys, old keys unchanged for a plan without a new item, pilot starts on the pilot stream, cost rows per kind, rerun bitwise | RED |
| D125u | `D125u layering and entry point` (a): `Experiments.jl` imports `..Integrators` (RED), no study name in the module, no Analysis import, entry point free of D125 names (pass) | 3 PASS, 1 FAIL |
| D125v | stage 05 (documents) | not a package test |
| D125w, D125x | stage 04 (verify) | not in the suite |

Every criterion D125a to D125u is encoded. Limits of the encoding, stated: D125k(f) and D125e/D125k at the study's N are not run at full size (fixtures only); D125m uses the 3 orbits of each kind of the hand panel, not 50 per kind (the 50-orbit sample is a stage 04 item); D125o runs 22 synthetic pilot spectra and one chaotic F3 start per orbit of the fixture (3 orbits); D125t checks the CPU reference rerun by a second campaign into another store, not through `bin/` (stage 04).

### New API assumed by the tests

Submodule `Chaoslab.Experiments` (names are the tests'; stage 03 may rename them and the test-side amendment then changes the names only): `panel_inputs` with scheme `systems` and the keys `classes`, `rules`, `cell`, `control`; `systems_points`, `systems_flow_starts`, `screen_floor`, `class_bits`, `screen_ratio`, `cell_quantile`, `systems_draw`, `systems_dsubset`, `control_exponents`; `seeded_frame(T, run_seed, orbit, label, Val(d), Val(k))`; `eps_pair`, `eps_sum`, `diagnostic_thresholds(d, T; G_max, tau, M_max)`, `diagnostics_flag(name, values, threshold)`, `drift_flag(kind, states, bound)`; `check_ofli_frame(flow, start, frame)`; `clv_transients(lambda, spec, tau, h)` returning `(nstar, nf, nb, U)` or throwing; `hot_loop_bytes(kind, d)`; the run block tables `[[run.integrator]]`, `[[run.estimator]]` and the arm keys `cells`, `vectors`, `frames`, `integrators`, `estimators`; plan item fields `system`, `start` (comma-joined decimal texts), `frame`, `integrator` (canonical text), `kind`, `horizon`; `orbit_bytes` and `group_capacity` extended to exponent items and estimators; `run_pilot` report fields `starts[].cell`, `starts[].start`, `cost[].system_kind`; the chunk layout of R40 (`orbits/<id>/estimators/<spec>/series`, `.../lambda_fwd`, `.../theta_summary`, `.../theta_hist`, `.../theta_min`, root attributes `frame`, `integrator`, `step_time`, `exponent_unit`, `cell`, `kind`, `order`, `orthogonality_tol`, orbit attributes `n_star`, `n_f`, `n_b`, `unstable_count`, `pilot_lambda`, `window_start_state`, `window_end_state`).

Risk, stated: because every campaign-level testset stops at the first refusal of the run block today, the references of D125j to D125t after that point (item text order, dataset names, the clv summary recomputation, the manifest keys) have not run against an implementation. Only the lower-layer references (D125c, the library calls for cqr and clv, the screening reference of D125e on the identical orbit) were exercised. Test-side corrections at the stage 03 checkpoint are expected for names and layout, as in D86 and D94.

### Test-side readings (U-points, for the checkpoint)

1. Panel orbit keys and the pool sidecar are pinned by the tests: orbit keys `id, cell, class, system, param, start, start_dec, control, control_kind, point_id, draw_index, in_D, run_seed, orbit_seed` and for controls `dimension, exact_exponents`; the sidecar `<panel>.pools.toml` holds per cell `points`, `bits_sha256` and run-length lists `regular, chaotic, weak, strong`; a provenance sidecar exists.
2. `setup_check_steps` is keyed by the class ids of the panel and by `control` (the base keys were the study's cell kinds).
3. The binary64 `p1` of a flow start is evaluated in binary64 from the binary64 q2, p2 and E (E47 leaves the evaluation precision open); I49 then holds by the defect bound of 16 eps max(1, E).
4. Frame label "a" is `initial_deviations(run seed, orbit id)` with the run seed of the panel orbit; another label uses the first 8 bytes of SHA-256 of `chaoslab-frame-1|<orbit>|<label>` big-endian as the orbit argument.
5. Item text line order: the D53 lines with `start=` after `param=`, then `direction=seeded`, `frame=`, `integrator=` (flows only), then the closing lines of E27. E55 names the lines, not their order.
6. The `chaoslab-screen-md-1|<seed>|<cell>` streams are read with the D94 reading (256-bit uniforms, partial Fisher-Yates); the deviation seed of screening uses the text with the suffix `|dev` and the point index as orbit.
7. The pilot stream draws the first `orbits_per_k` starts per cell (the existing key serves the cells).
8. The wrapped-versus-lifted bound of D125c is a generous multiple of 16 eps per step and wrap count; the coupled-maps spec's own bound is not quoted in the criterion.
9. D125k(c): B_S of the Benettin spec as amended by D35 is read as 16 eps (N + G_1) with G_1 the growth of the first exponent.
10. E58: the sum and pair thresholds are the diagnostics spec's `sum_threshold(16, T, G_max, tau, M_max)` times d. See the calibration: the pair diagnostic cannot meet any threshold of that order (inconsistency 2).
11. The cqr guard default of the fixture is 1e-2 (the library's `E_max`); the realized defect of one leapfrog step at h = 1/16 is 9e-4.
12. The clv memory formula (E62) uses `n_b = transient_cap` as the worst case.
13. `l` of the library's cqr series is stored as the exponent per unit time (the series `n` counts map steps).
14. The estimator `vectors` key is the number of columns k; `vectors = "d"` on an arm sets k = d for exponent methods.

### Calibration (K24, verify-only seeds)

Samples: 200 starts per cell kind, seeds `EX_SEED + 65000 + j` (disjoint from the package seeds `EX_SEED + 63000 + ...`), N = 1000, kinds Y3 (two parameter sets), chain N = 2 open, N = 3 ring, N = 5 ring, F3 with leapfrog and with Kahan-Li order 8. Scratch scripts are in the session scratch folder `d125-red/` (not kept in the repository). Realized ratio = maximum over the 200 starts of the running maximum divided by the threshold.

| Kind | d | det | symp | orth | sum (factor d) | pair (factor d) | QR spread / (d eps) |
|------|---|-----|------|------|----------------|-----------------|---------------------|
| Y3 a | 4 | 0.376 | 0.0035 | 0.422 | 0.00042 | 4.6e10 | 11.5 |
| Y3 b | 4 | 0.435 | 0.0069 | 0.438 | 0.00043 | 2.5e10 | 16.6 |
| chain N=2 open | 4 | 0.379 | 0.0121 | 0.422 | 0.00062 | 3.5e10 | 17.5 |
| chain N=3 ring | 6 | 0.501 | 0.0068 | 0.312 | 0.00030 | 1.0e10 | 16.6 |
| chain N=5 ring | 10 | 0.643 | 0.0025 | 0.206 | 0.00026 | 6.1e9 | 45 |
| F3 leapfrog | 4 | 0.250 | 0.0156 | 0.406 | 0.00099 | 4.8e10 | 0.11 |
| F3 Kahan-Li 8 | 4 | 0.751 | 0.0627 | 0.406 | 0.00114 | 4.1e10 | 1.28 |

Mechanisms. det, symp, orth: rounding of the d x d products; ratios 0.2 to 0.75 of the thresholds, the factor (d/2)^2 of the symplecticity threshold is far from binding; the largest det ratio (0.751, F3 Kahan-Li) has the thinnest margin and is kept as it is. sum: the sum of the d exponents is a sum of d roundings; the ratio with the factor d is at most 0.0011 (without the factor 0.0046), so the factor d is generous and the test pins it as the spec proposes. pair: the finite-time pairing error of lambda_i(N) + lambda_(d+1-i)(N) is of order 1/N, not of order eps, so a rounding-level threshold is exceeded by 6e9 to 1.8e11 (ratios without the factor: 6.1e10 to 1.9e11); with the base rule "an exceedance fails the chunk" every chunk with d > 2 would fail (inconsistency 2, owner decision needed: record the pair diagnostic as data without a threshold for d > 2, or use a threshold of the 1/N form). The QR spread over L3, L4, L4b, L5 on the identical orbit is at most 45 d eps at d = 10, that is 0.28 of the bound 16 d^2 eps / (tau h) of D125k(b); for F3 it is below 2 d eps. D125k(c) is not calibrated beyond the Benettin bound of the lyap-benettin spec.

Finite-time controls (R42 item 4). Errors of the finite-time exponents of the exact-exponent controls against the exact list, panel orbit ids 1 to 12, k = d (QR): N = 100: y5 d = 4 0.0448, y5 d = 6 0.0298, chain N = 2 0.0417, chain with K = 0 (exact zero) 0.0460, L1 at most 0.0454; N = 160: 0.0280, 0.0186, 0.0260, 0.0317. The fixture `control_bound` is 0.05: the realized ratio is at most 0.92 at N = 100 and 0.63 at N = 160; the mechanism is the term ln(c) / N of the finite-time exponent (c depends on the frame), not rounding. The D125s tests use N = 160; the control arm of the shared fixture campaign uses N = 100. A 200-frame sample at N = 100 had errors up to 8 / N = 0.08, so a control bound below 16 / N is not met by every frame (inconsistency 1).

Not calibrated (stated): the study's N = 2^20 sample of 200 starts per cell kind is not feasible at stage 02 (wall time) and is a stage 04 item (D125w, D125x); the bounds above use N = 1000. The cqr and clv items have no numeric bound in the tests (bitwise equality with the library).

### Seeds

Testset D125<letter> draws from `StableRNG(d125_seed(letter, sub))` with `d125_seed = EX_SEED + 63000 + 50 (letter - 'a' + 1) + sub`, sub < 50 (block 63050 to 63999, a fresh block: the D53, D86 and D94 suites use 27000, 29000 and 31000 to 33000). The two panel fixtures carry their own seeds, `EX_SEED` (A) and 777 (B), stated in `ex_d125_helpers.jl`. The calibration samples are at `EX_SEED + 65000 + j` and `EX_SEED + 65500 + j` (verify-only, not used by any package test).

### Spec and code inconsistencies found

1. (Closed by D126.) Control bound: the spec's tolerance of 64 d eps_53 max(1, |exact|) for exact-exponent controls is not attainable for finite-time exponents (errors up to 8 / N at N = 100, about 1e12 times that value); the tests read the block's `control_bound` (R42 item 4) and calibrate it as above.
2. (Closed by D126.) E58 pair threshold: see the calibration; a rounding-level threshold with the factor d is exceeded by 6e9 to 1.8e11 on the start samples of every kind with d > 2.
3. E56 says "per-orbit run seed"; the panel carries the run seed per orbit, equal to the block seed (reading U4).
4. The Y3 force of the coupled-maps code is p - nu sin x1' while the standard map of the code is p' = p + K sin x; the decoupled-limit test uses K = -nu in the conjugation of item 6 of the coupled-maps spec. The criterion text of D125c does not name the sign.
5. `orbit_bytes` and `group_capacity` raise for non-indicator items today; D125r and D125k(f) rely on their extension (stage 03).

### RED log (experiments suite)

RED run of the D125 files (the three groups below ran in parallel, each inside a wrapping testset so that a failing testset does not stop the file; `julia -t 4`, scratch environment with the package as a path dependency):

| Group (files) | Pass | Fail | Error | Total | Time |
|---------------|------|------|-------|-------|------|
| A: `ex_d125_a.jl` | 55 | 1 | 0 | 56 | 3m18s |
| B: `ex_d125_grammar.jl`, `ex_d125_panel.jl`, `ex_d125_items.jl` | 19 | 4 | 1051 | 1074 | 6m16s |
| C: `ex_d125_est.jl`, `ex_d125_store.jl` | 1 | 0 | 8 | 9 | 2m55s |
| Total | 75 | 5 | 1059 | 1139 | |

Per testset (pass / fail / error): D125a golden 42 / 0 / 0, manifests 6 / 0 / 0, fixture goldens 3 / 0 / 0, rebuilt panels 1 / 0 / 0 (skipped by the flag, counts as one pass); D125u 3 / 1 / 0; D125b valid 0 / 0 / 1; D125b malformed 1 / 2 / 1; D125i valid 0 / 0 / 1; D125i malformed 2 / 1 / 1; D125d points 0 / 0 / 1; D125d flow starts 0 / 0 / 1; D125e predicates 0 / 0 / 2; D125e Lambda_q 0 / 0 / 35; D125e class bits 0 / 0 / 1; D125f draw 0 / 0 / 1; D125f built panel 0 / 0 / 1; D125g 0 / 0 / 1; D125h 0 / 0 / 1; D125c 16 / 1 / 0; D125j 0 / 0 / 1; D125k 0 / 0 / 1; D125l 0 / 0 / 1000; D125m 0 / 0 / 1; D125n 0 / 0 / 1; D125o transients 1 / 0 / 1; D125o items 0 / 0 / 1; D125p, D125q, D125r, D125s, D125t 0 / 0 / 1 each.

Error kinds (all are missing functionality; no error comes from a test bug that was visible):
- `ArgumentError: panel input classes: unknown key` (the reader of the panel block does not know scheme `systems`): D125b (2 testsets), D125e class bits, D125f built panel, D125h.
- `ArgumentError: run block run.integrator: unknown key` (the run block reader does not know the new tables): D125i (2), D125j, D125k, D125m, D125n, D125o items, D125p, D125q, D125r, D125s, D125t.
- `UndefVarError` of an `EX` name: `systems_points` (D125d), `systems_flow_starts` (D125d), `screen_floor` and `class_bits` (D125e), `cell_quantile` (35 in D125e), `systems_draw` (D125f), `control_exponents` (D125g), `eps_pair` (999) and `diagnostic_thresholds` (D125l), `clv_transients` (D125o).
- Failed assertions (a value is false, no exception): the malformed-input checks of D125b (2) and D125i (1) (the old reader refuses with another message, so the key is not named), the wrapped-flow refusal of D125c, and the `using ..Integrators` import of D125u.

Passing now (must pass before and after stage 03): the 52 assertions of D125a, the 16 lower-layer assertions of D125c (exact parameters at three precisions, Y3 and chain decoupled limits over 1000 steps, wrapped lift, flow loop of both fixture integrators), 3 of D125u and the case-count assertion of D125o (22 synthetic pilot spectra).

Pre-existing experiments suite: all 41 pre-existing experiments files (`runtests.jl` without the D125 block, run file by file inside one wrapping testset, `julia -t 4`): 9288 pass, 0 fail, 0 error, 148 min (the machine was loaded by another long Julia process; uncontended the base took about 7 minutes). A single run of the whole `runtests.jl` was started first and abandoned because it was too slow under that load; it gave no result.

Independence from `data/`: no D125 test, golden or helper reads or writes `data/` (the golden capture reads `workspaces/study/` only). The D125p backend test uses a simulated device (`ExDev`, `ExFakeDevice`) and no benchmark record; it asserts the reason strings of `Chaoslab.FALLBACK_REASONS`, not a record table. The pre-existing `ex_record.jl` writes its own `data/gpu-benchmark.toml` under a temporary root (not edited here). The package function `gpu_record` (`run_campaign.jl`) reads `<repo>/data/gpu-benchmark.toml` when a device probes non-empty, so the D125p cases with the simulated device `FakeGPU` can read the rewritten file through it; the new kinds run on the CPU whatever the record says (R41), so the asserted datasets, backend and reason do not depend on its content, but this was not run against the rewritten file.

### D126 (stage 02, 2026-11-20, owner: "Ναι, D126")

Spec: `experiments-spec.md`, "Amendment D126" (finite-time forms of the E58 pairing threshold for d > 2 and of the exact-exponent control tolerance). No file under `src/` or `data/` is touched.

Changed and new tests:

| File | Change |
|------|--------|
| `test/experiments/ex_d125_helpers.jl` | two constants, `D126_PAIR_CONST` = 37.0 and `D126_CTL_CONST` = 56.0, pinned from the table below (not changed after the data); 3 lines |
| `test/experiments/ex_d125_items.jl` (D125l) | `EX.diagnostic_thresholds(d, T; G_max, tau, M_max, n, h, pair_const)` (new keywords `n` = first recorded grid step, `h`, `pair_const`); `th.pair == pair_const / (n tau h) + d sum_threshold(16, T, G_max, tau, M_max)` for d = 4, 6, 10 and h = 1, 0.05; the flag test uses the same call. Still RED (`EX.diagnostic_thresholds` is undefined); `th.sum` stays the factor d form |
| `test/experiments/ex_d126_bounds.jl` (new, 64 lines) | D126a (pairing bound on lower-layer runs) and D126b (control tolerance on lower-layer runs), both pass before stage 03 |
| `test/experiments/runtests.jl` | one `include` after the D125 block |

D125g keeps its tests (exact values, multiplicity, panel records): the tolerance of the L5 item of a control is exercised by D126b, which supersedes the unattainable 64 d eps form. D125s keeps `control_bound` (0.05 in the fixture, unchanged). Registered seeds: D126a `d125_seed('x')` (64200 to 64249), D126b uses the fixture frames 1 to 12 (no random stream); the calibration samples are verify-only and disjoint from every package seed (`EX_SEED + 63000` to `EX_SEED + 64299`).

Calibration (K24). Pairing: C_pair = (|lambda_i + lambda_(d+1-i)| maximum over i - R_sum) N tau h, with R_sum = d `sum_threshold(16, Float64, G_max, 1, M_max)` of the run; per-step units (C is the same per unit time: both sides scale by 1 / h). Controls: C_ctl = (maximum over i of |lambda_i - exact_i| - 64 d eps_53 max(1, |exact_i|)) N. Samples: pairing seeds `EX_SEED + 65000 + j`; controls frame ids 5001 to 5000 + starts with `EX_RUN_SEED`. Scratch scripts `cal3.jl`, `ctl3.jl`, `ctlk0.jl`, `run_D126.jl` are in the session scratch folder `d126-cal/` (not kept in the repository). Worst C over the horizons run (N = 200, 1600, 1e4 at 200 starts per kind; N = 204800 at 200 starts for Y3 (both sets) and chain N = 2 and 24 for the others; N = 2^20 at 16 starts for the first three kinds, the rest did not finish in the time of this session):

| Kind | d | N run | tau h | starts | worst C_pair | pair_const | ratio |
|------|---|-------|-------|--------|--------------|------------|-------|
| Y3, set a | 4 | 200 to 204800, 2^20 | 1 | 200 (2^20: 16) | 9.104 | 37 | 0.246 |
| Y3, set b | 4 | same | 1 | 200 (2^20: 16) | 6.532 | 37 | 0.177 |
| chain N = 2 open | 4 | same | 1 | 200 (2^20: 16) | 7.217 | 37 | 0.195 |
| chain N = 3 ring | 6 | 200 to 204800 | 1 | 200 (204800: 24) | 7.43 | 37 | 0.201 |
| chain N = 5 ring | 10 | 200 to 204800 | 1 | 200 (204800: 24) | 8.63 | 37 | 0.233 |
| F3 leapfrog | 4 | 200 to 204800 | 1/16 | 200 (204800: 24) | 3.39 | 37 | 0.092 |
| F3 Kahan-Li 8 | 4 | 200 to 204800 | 1/16 | 200 (204800: 24) | 3.47 | 37 | 0.094 |

The worst C of a kind is the same at every N of the 200-start runs (same starts, same frames): 9.104 for Y3 a at N = 200, 1600, 1e4 and 204800, which confirms the 1 / N law (the maximum pair itself runs from 0.0455 at N = 200 to 4.45e-5 at N = 204800). The sum diagnostic needed no change: worst ratio of `eps_sum` to d times the sum threshold 0.0022 (hh-kl, N = 200), and `max(0, eps_sum - R_sum)` was 0 on every start.

| Control | d | N run | starts | worst C_ctl (L5, k = d) | L1 (k = 1) | control_const | ratio |
|---------|---|-------|--------|-------------------------|------------|---------------|-------|
| y5, mu = 3, 5/2 | 4 | 200 to 204800 (2^20: 24 starts) | 200 | 9.274 | 5.301 | 56 | 0.166 |
| y5, mu = 2, 3/2, 4 | 6 | 200 to 204800 | 200 | 8.38 | 6.245 | 56 | 0.150 |
| chain N = 2, K = 1.5 | 4 | 200 to 204800 | 200 | 4.653 | 2.118 | 56 | 0.083 |
| chain N = 2, K = 0 (exact zero) | 4 | 200 / 1600 / 1e4 / 204800 / 2^20 | 200 | 5.30 / 7.38 / 9.21 / 12.23 / 13.86 | 12.23 (204800) | 56 | 0.248 at 2^20 |

L3 equals L5 in every row. For the zero exponent the worst C grows by 1.0 per unit of ln N (the Jordan block of the K = 0 chain, mechanism in the spec), so the constant is calibrated at the largest study horizon N_1 = 2^20; the others are N-independent. The realized error at N_1 is 1.4e-5 (zero exponent) and 1e-5 (hyperbolic), 1.4e3 times the study's control gate of 1e-8 (finding 1 of the spec).

Smallest study N. The grid starts at n_1 = 200 in the draft (budget list B), so the pair threshold of a chunk is 0.185 per step; at N = 200 the realized pairing errors are 0.0098 to 0.0455 (ratio 0.05 to 0.25 of 0.185, rounding term included), so the bound is tight (4 x margin by construction) at the smallest N and, for the final value at N_1 = 2^20, loose by about 5e3. A study that wants the bound tight at N_1 would have to test the final value only, not the running maximum; D126 keeps the running maximum of D53 R2.

Not run: N = 2^20 at 200 starts per kind (too slow on the loaded session machine: three of the calibration processes ran at once), the F3 kinds and the chains N = 3 and 5 at N = 2^20 (stage 04 item, D126d). The constants use the 200-start samples at N <= 204800 and the ln N growth law, which the 2^20 control run (200 starts, zero exponent, 13.86) confirms.

Results of the files changed (`julia -t 4`, scratch environment `env05`):

| Run | Pass | Fail | Error | Total | Time |
|-----|------|------|-------|-------|------|
| `ex_d126_bounds.jl` (D126a, D126b) | 635 | 0 | 0 | 635 | 2m47s |
| `ex_d125_items.jl` (changed D125l; D125c, j, k, m as before) | 16 | 1 | 1003 | 1020 | 3m58s |
| `ex_d125_a.jl` (golden D125a, D125u) | 55 | 1 | 0 | 56 | 4m28s |

D126a and D126b pass in full (635 assertions: D126a 200 pair checks plus the final ratio and the exceedance check, D126b 12 frames x 3 methods x 4 controls x 3 horizons with k exponents each). The items file keeps its RED log counts of this section (D125c 16 / 1 / 0, D125j, k, m 0 / 0 / 1 each, D125l 0 / 0 / 1000): D125l still errors at `EX.eps_pair` (the call now reports `MethodError: no method matching eps_pair(::Vector{Float64})`, the `Diagnostics` function of the library, not the `UndefVarError` of the RED log; the experiments module has no `eps_pair` for a vector either way), so the new `th.pair` form is encoded and not yet exercised. The golden file is unchanged: D125a 42 + 6 + 3 + 1 pass (0 differences), D125u 3 pass and the same 1 RED failure (`using ..Integrators`).

Inconsistencies 1 and 2 above are closed by D126: the control tolerance and the pair threshold are the finite-time forms of the amendment, tested by D126a and D126b. U10 is superseded for `th.pair` (the pair threshold is no longer d times the sum threshold; the sum threshold keeps the factor d).

#### D126e negative controls (stage 02 checkpoint, owner: "Ναι πρόσθεσε")

| File | Testset | What it shows |
|------|---------|---------------|
| `test/experiments/ex_d126_bounds.jl` (+51 lines, `d126_blockmap`) | D126e | (a) blocks of y5 (mu = 3, 5/2) scaled by s = 1.01 and 1/s: determinant 1, planted pair defect 2 ln s = 0.0199 per step; measured defect within `D126_PAIR_CONST / N` of it, sum at rounding level, rejected by the D126a bound at N = 1e5 (bound 3.7e-4), accepted at N = 1000 (bound 0.037, below the detection limit, recorded); the unscaled map passes at both. (b) y5 with claimed exponents of mu = 301/100 (offset 3.3e-3): rejected by the D126b tolerance at N = 1e5 (5.6e-4), accepted at N = 1000 (0.056); the true exponents pass at both |

No random draw (linear maps, start 0, frames 1 to 4 from `EX_RUN_SEED`). Mechanism of the limit: a per-step defect delta is seen once delta > C / (N tau h); the bound is not changed after the data. Run (`julia -t 4`, env05, 2026-11-20): `ex_d126_bounds.jl` 683 pass, 0 fail, 0 error (635 D126a and D126b, 48 D126e), 1m47s.

D125m at full size (50 orbits per kind, criterion text) is a stage 04 [full] item of the verify script; the package test keeps 3 orbits per kind (limit of the encoding, above).

#### Correction round D125 (2026-11-23, owner: "Επιστροφή στο 02", "Εγκρίνω")

Source: `experiments-d125-impl-notes.md` (PARTIAL), "Tests believed wrong". Each item was checked against the test helpers and the library code; in items 1 to 5 the test was wrong, none shows a deviation of the code from the spec.

| # | Test (line) | Finding | Fix |
|---|-------------|---------|-----|
| 1 | helpers 360 | `d125_item_text` printed `join(it.start, ",")`; `it.start` is the comma-joined String (`d125_start` at 373 splits it, store `@ic` compares it), so `join` interleaved commas between characters (102 failures at items 76, 77) | `"start=", it.start` |
| 2 | items 188 | `symp_threshold(4.0, T, d)` takes a matrix M (`residuals.jl`: N = size(M, 1) / 2); an Int d gives N = 0 and threshold 0, unsatisfiable with the flag test at 193 to 196 (6 failures) | the formula written out: `4 eps_eff(T) (d/2)^2 (1 + M_max)^2`, M_max = d as in the fixture |
| 3 | items 84 | after the frame change of arm 1 the hash list also held the `ctl` arm items (chain, frame a), which correctly keep their hash | items with `frame == "b"` only |
| 4 | grammar 63 | `2^64` is 0 in Int64, a valid seed | `big(2)^64` |
| 5 | store 60, est 126, 131, 132 | `raw[pre * "@attr"]` reads `orbits/N/@attr`; `_d86_raw` keys group attributes `orbits/N@attr` (as store 58 already uses for `diagnostics/energy@threshold`) | `raw["orbits/$o@attr"]` |
| 6 | panel 201 | `lambda_q` asserted once per cell (3), but ref 99 requires the key absent when Lambda_q is undefined; the reference gives Lambda_q undefined for cell hh1 (no chaotic screening point), so 2 is the correct count | count of the cells whose reference Lambda_q is defined |

Run after the fixes (`julia -t 4`, env05, 2026-11-23; items 1 to 5 applied, 6 checked by the reference): grammar 33 / 0 / 0, panel 625 / 1 / 0 (item 6), items 1502 / 1 / 3, store 52 / 3 / 1. The remaining 4 failures and 4 errors are implementation gaps, not test defects: items 116 (`chunk_text` of a new-kind chunk), 119 (unused estimator not refused, R35), 123 (`"BigFloat(256)"` refused by the new-kind arm grammar, while the plan label with bits is the existing convention, plan table above and `ex_plan.jl` 182), 210 (an RLI spec built with k = 4), store 14 (backend stores differ, R41), store 143 (pilot for the new kinds absent). `ex_d125_est.jl` not run (cqr and clv not implemented).

#### Correction round D125, second (2026-12-02, owner: "Approve")

Source: `experiments-d125-impl-notes.md`, "Tests believed wrong" (stage 03 run of 2026-12-02: 2417 / 5 / 4). Each item was checked against the spec and the code; in every item the test was wrong, none shows a deviation of the code from the spec.

| # | Test (line) | Finding | Fix |
|---|-------------|---------|-----|
| 1 | grammar 132 | case "clv pilot window missing" refused at plan time; R43 item 2 puts the requirement at the pilot, and est 116 to 118 plan clv campaigns without `clv_window` | case removed; the refusal is asserted at the pilot at the end of the D125o items testset (`run_pilot` names `clv_window`) |
| 2 | store 7, 14 | the backend request changes the block, so `@backend_request` and the plan, config and prereg hashes differ by design; every dataset is equal | those four attributes join the skip list |
| 3 | store 157 | the pilot was given the fixture's old-style prereg; it reads the cells (energy, window) from the systems panel block | `ex_write_prereg_run(...; panel = d125_block(D125_FA))` |
| 4 | est 60 | `resolve_run_backend(req::String, "Float64", item; kind)` matches no method | `resolve_run_backend(Symbol(req), Float64, "cq2"; threads = 4, kind = "cqr")` |
| 5 | est 55 | one failing chunk of one exceeds `stop_failed_fraction`: status "stopped: failed chunks" | both statuses accepted (as est 165 already did) |
| 6 | est 112 | `d125_clv_ref` takes (lam, spec, tau, h), the cases are (spec, lam, tau, h) | arguments reordered in the call |
| 7 | est 115 to 166 | the hh1 panel starts at E = 1/12 are regular: their pilot spectra have non-positive gaps, so the items fail with "pilot" (correct by E60); the test assumed chaotic F3 starts | the D125o main runs take three chaotic hh1 starts at E = 1/12 from a seeded scan (StableRNG(20250101), 4000 draws, kept when lambda_1 over 16000 steps exceeds 0.02 and the pilot of ids 7, 8, 9 gives positive remaining gaps and U = {1}; long-run lambda_1 0.021 to 0.025), with `pilot_handoffs = 1000` (60 handoffs are 3.75 time units at h = 1/16, too short); the failure case keeps the regular panel orbits |
| 8 | est 153 | checkpoint and store runs differ by design in the spec text attributes, the identity hashes and the resident bytes of the cost row (the spec text carries `block` and `storage`) | per chunk file: every dataset and attribute equal except those identity attributes and the cost entries after the second (seconds and resident bytes); the `t1` full-file comparison stays |
| 9 | d86_grammar 92 | the "unknown member" case used GALI, a valid tangent member since D125 R37 | `XYZ` |

Run after the fixes (`julia -t 4`, scratch env, 2026-12-02): grammar 33 / 0 / 0, est 105 / 0 / 0, store 63 / 0 / 0, d86_grammar 468 / 0 / 0; items and panel unchanged (1574 / 0 / 0, 626 / 0 / 0).

Addendum (2026-12-02, owner: "Load via StableRNGs"): `ex_d125_helpers.jl` line 1 `using Random` failed the package run (Random is not in the test target, and `an_p3_dispatch.jl` 105 pins the target per D112). It now reads `using StableRNGs.Random: randperm, shuffle`: the same standard-library module that StableRNGs loads, so draws and golden records are unchanged; `Project.toml` is unchanged.

Addendum (2026-12-03, owner: "Ναι"): `ex_d125_golden_fn.jl` line 3 `using SHA, Random` failed the package run the same way (the experiments suite stopped at load: `Package Random not found in current path`). The line now reads `using SHA`; the file's one Random call (`randperm`, line 43, as `StableRNG` and `EX_SEED` there) resolves through `ex_d125_helpers.jl` (`using StableRNGs.Random: randperm, shuffle`), included before it in `runtests.jl` (50, 52). Full `Pkg.test` (`-t 4`, 2026-12-03, code at f8a3404): 1437783 pass, 0 fail, 0 error, 3 broken (earlier modules), experiments 12428 / 0 / 0.

#### Correction round D125, third (2026-12-03, owner: "Αλλάζει ο κώδικας")

Source: `experiments-d125-review.md` (C1, H1 to H5) and `experiments-d125-verification.md` (F1, owner decision: the spec stands, the code, the est test and `schema/run-store.md` follow it). RED tests only; `src/` is untouched. New file `test/experiments/ex_d125_fix3.jl` (included from `runtests.jl` after `ex_d125_store.jl`); C1 changes `ex_d125_est.jl` 10 to 20 and 39 to 44. No `d125_seed` letter is used (no random draws).

| Finding | Test (file:line) | Assertion | RED result (before stage 03) |
|---------|------------------|-----------|------------------------------|
| C1 (R38 item 1, E57) | est 42 | stored `lambda<j>` at every target equals the library series `l ./ (n h)` bitwise (the library's own `lambda = l / t` division with `t = N h`) | fails on 9 of 9 cqr items (stored value is the growth `l`) |
| C1 | est 43 | last row equals the run's `final.lambda` bitwise, last target equals the horizon | fails on 9 of 9 items |
| C1 | est 44 | `orth` at every target equals the running maximum of the defect `E` over the library's every-Q-step series up to that row, bitwise (the initial frame is not a Q-step) | fails on 9 of 9 items (stored value is the defect at that step) |
| H1 (E57, D126 item 2, R42 item 4) | fix3 13 | campaign with arms on the maps, the flow and the two controls at tau in 1, 2, 4 completes | `"stopped: control bound" == "complete"` (control read at 1/tau of its exact value) |
| H1 | fix3 22 | stored final control exponents (y5 and chain origin, L1 and L5, all tau) within `D126_CTL_CONST / N + 64 d eps max(1, abs(ex))` of the exact ones | fails for the tau > 1 controls |
| H1 | fix3 26, 35, 37 | 39 items stored; the final row at tau = 2 and 4 equals the tau = 1 row (same orbit, method, integrator) within 1e-8 on the maps, the chain and the flow | count and 20 of 20 comparisons fail by the factor tau (0.04 to 0.58 absolute); the campaign stops before the rest. Measured on the library alone, tau = 1 against 2 and 4 differ by at most 3.2e-15, so 1e-8 is a safe bound |
| H2 (R35 items 1 and 2) | fix3 48 | no chunk holds two items with the same (orbit, method, tau): arms `v2` (vectors 2) and `vd` (vectors "d") on y3a plan different chunks | `all(... allunique ...)` false |
| H2 | fix3 54, 57, 61 | the campaign completes; every orbit has both items stored, with `lyap/L5` of `vectors` columns | `threw: HDF5.API.H5Error: Error creating group //orbits/1 ... name already exists`; 0 of 6 items seen |
| H3 (R43 item 1, I40) | fix3 69 | the manifest `defaults` of an existing-kind campaign has neither `pairing_const` nor `control_const` (the `defaults` table itself is present) | `!(haskey(...))` false |
| H4 (E59, E62, R38 item 3) | fix3 83 | `@allocated` of `run_md_estimator_item` (after warm-up, minimum of three) at horizon 4000 exceeds that at 1000 by at most 100 kB (a record per Q-step adds at least 3000 x 176 bytes; the targets add a few kB) | 4 900 563 bytes of growth against 100 000 |
| H5 (R41 item 1) | fix3 97, 98 | `backend_table` with `backend.Float64 = "gpu"` and `ExDev(true, true, true)`: the row of a tangent spec used on y3a and hh1 is `:cpu` with `FALLBACK_REASONS[6]` | backend is not `:cpu`; reason `""` against `"reducer is CPU-only"` |

Run (`julia -t 4`, scratch env05 built for this round, helper chain plus the named files, 2026-12-03): fix3 39 passed / 32 failed / 0 errored (the passes are the structural preconditions and the tau = 1 rows); est 96 / 27 / 0 (the 27 are the three C1 assertions on the nine items; D125o 27 + 24 pass). The other test files are unchanged and were not rerun in this round (the helpers and golden files are untouched).

Notes for stage 03. (1) `schema/run-store.md` line about the `cqr` series (about 158) must change to "exponents per unit time, running maximum" (the file is stage 03's). (2) `ex_d125_items.jl` 139 still reads `direct ./ (it.tau * h)`; with tau = 1 in the fixture it holds under either rule, but after H1 the divisor is `h` (the comparison `direct ./ h` is the one the new fix3 test makes for tau > 1). (3) H4 is bounded on growth with the horizon, not on an absolute size, so a fix by the target sink or by `every = m g` passes if its allocation does not grow with the Q-step count; a uniform grid with a step growing with the horizon would not satisfy E59 anyway.

#### Correction round D125, fourth (2026-12-03, owner: "Στο 02: F1 και MEDIUM")

Source: `experiments-d125-review-2.md` (F1 to F8; the stage 04 report calls them R2-F1 to R2-F8). RED tests only; `src/` is untouched. New file `test/experiments/ex_d125_fix4.jl` (included from `runtests.jl` after `ex_d125_fix3.jl`). No `d125_seed` letter is used (no random draws); the three starts of F2 come from a seeded offline scan (StableRNG(20261203), q2 in [-0.3, 0.4], p2 in [-0.25, 0.25], energy 1/12, first draw per panel id 1 to 3 on which the library's `ofli_total` differs from the handoff-only reducer value at N = 160). Each finding was first checked against the spec and the library; classification (a) = the spec is clear and the code violates it (test written), (b) = spec silent or ambiguous (no test; owner decides).

| Finding | Class | Test (file:line) | Assertion and expected value (source) | RED result (before stage 03) |
|---------|-------|------------------|---------------------------------------|------------------------------|
| F1 (HIGH) OFLI member on an old-kind arm | (a) for OFLI, (b) for GALI | fix4 10 | `plan_run` of a block with a tangent spec `members = ["OFLI"]` and `["FLI", "OFLI", "SALI"]` on arm `S_D` of the standard map throws an `ArgumentError` naming `OFLI` or `members` (R34 item 3: "a tangent spec with OFLI selected on a map cell is refused naming the spec and the cell"; R37 item 1: OFLI on flow cells only; R34 item 4: validation before any computation) | 2 of 2 fail: the plan is accepted (the later start refusal of the OFLI frame check in a campaign is not the contract and is not asserted) |
| F2 (MEDIUM) s = 0 term | (a) | fix4 38, 39, 42, 43 | stored `OFLI.ofli` and `OFLI.ofli1` at the last row equal `Chaoslab.ofli_total(final, ofli_initial(flow, x0, W0))` bitwise, for three hh1 orbits (chain FLI, OFLI, SALI, N = 160); `ofli_total` is the library's series with the s = 0 term (R37 item 2 "definitions are those of the cited indicator specs"; ofli spec O2 "the sup includes the term s = 0"). Precondition: `ndiff == 3` orbits on which this differs from `reducer_final` (library values only) | 4 pass (n = 3, ndiff = 3, `ofli` of ids 1 and 3 which coincide), 4 fail: stored -0.019584 against -0.015501, -0.188234 against -0.184845 (both `ofli` and `ofli1`), -0.266301 against -0.255425 |
| F3 (MEDIUM) 1/h scaling of the sum threshold | (b) | none | see (b) list below | not tested |
| F4 (MEDIUM) d = 2 branch | (a) | fix4 52, 53 | `diagnostic_thresholds(2, Float64; G_max, tau = 1, M_max = 2, n = 200, h = 1, pair_const)` has `sum == pair == sum_threshold(16, Float64, G_max, 1, 2)` for G_max = 1.3 and 10 (D126 "items with d = 2 keep their thresholds and the rule of D53 R5"; D126c "returns for d = 2 the base rule"; the base rule is `run_record.jl` `_thresholds`: sum = pair = s) | 4 of 4 fail: sum is twice the base (2.34e-14 against 1.17e-14), pair 0.185 against 1.17e-14 |
| F5 (MEDIUM) uppercase class ids | (a) | fix4 71, 72 | a panel with class ids `W` and `P` (orbits on y3a and hh1) and `health.setup_check_steps.W = 3`, `.P = 3` plans, and the setup classes of the non-control items are `{W, P}` (R29 item 1: class ids are letters, digits and underscore starting with a letter, so uppercase is valid; reading U2, above: `setup_check_steps` is keyed by the class ids of the panel) | fails: `ArgumentError: run block health.setup_check_steps.W: unknown key` (1 fail; the second assertion is skipped) |
| F6 (MEDIUM) pilot window | (a) | fix4 89, 90 | `run_pilot` of a plan with a `clv` estimator (`store_angles = "series"`, `window = 40`) and `[run.pilot].clv_window = 12`: every pilot record has `estimators/cl/theta_min` of window + 1 = 13 entries (the series has window + 1 entries also on a failed orbit), R43 item 2: "for `clv` the pilot runs the whole item at a window that the pilot block names (the key `[run.pilot].clv_window`)" | 1 pass (records exist), 1 fail: lengths `[41, 41]` against 13 |
| F7 (MEDIUM) inherited wrapped on a flow arm | (a) | fix4 99, 102 | with `primary.coordinate_mode = "wrapped"` a flow arm without `coordinate_mode` is refused at plan time naming `coordinate_mode` (R34 item 2: "`coordinate_mode` `wrapped` is refused for a flow cell"; R34 item 4: refusals before any computation, naming the key path). The control (102): the same block with the flow arm listing `coordinate_mode = ["lifted"]` plans | 1 fail (accepted at plan time), 1 pass (control) |
| F8 (MEDIUM) `step_time` type | (a) | fix4 113, 114 | root attribute `@step_time` of every flow chunk (integrator step `"1/20"`, an inexact binary64 value) is a string equal to `"1/20"` (E57: "`step_time` = h as exact text"; `schema/run-store.md` section "Added by Amendment D125": string, "exact text of the step h"; R40) | 6 of 6 fail: the attribute is the number 0.05 (3 flow orbits, two assertions each); 1 pass (`n >= 1`) |

Run (`julia -t 4`, scratch env05, helper chain plus the named file, 2026-12-03): fix4 7 passed / 19 failed / 0 errored (F1 0/2, F2 4/4, F4 0/4, F5 0/1, F6 1/1, F7 1/1, F8 1/6 pass/fail). The existing D125 and D126 files were rerun with the new file excluded: see the result line below.

Spec-silent or ambiguous items, not tested (class (b)), for the owner.

1. F3. E58: "their thresholds are those of the diagnostics spec evaluated for d ... with, for sum and pair, the factor of the number of exponents entering the residual (... d ...)"; D126 item 1: "`R_sum` the rounding term of E58 (d times the `sum_threshold` of the diagnostics spec evaluated for the item) ... The exponents are in the item's unit (E57)"; E57: flows are per unit time. No text says that the rounding term is divided by h when the exponents are. The existing test D125l (`ex_d125_items.jl` 187 to 189, reading U10) pins the opposite: `th.sum == d * sum_threshold(...)` and `th.pair == D126_PAIR_CONST / (200 tau h) + d * sum_threshold(...)` at h = 1 and 1/20. The mechanism argument of the review (the per-unit-time series is the per-handoff one divided by h, so its rounding error scales with 1/h) is sound but is a new reading, and if adopted D125l 187 to 189 change (sum and the rounding part of pair multiplied by 1/h). It needs a stage 01 amendment (E58 and D126 item 1) and a K24 recalibration statement at h <= 1/64. Not tested.
2. F1, GALI half. R34 item 3: "`tangent` is defined on every cell (OFLI members only on a flow cell ...)"; R37 item 1: `members` may hold ... "the single member `GALI`". The spec does not say whether GALI (K = 2, d = 2) is allowed on an arm of the existing kinds (standard map, Y5); the code's own refusal says "OFLI and GALI are defined on the new system kinds only", and a GALI spec on such an arm is accepted today and fails later with a `KeyError` in `ind_series_columns`. Either it is refused at plan time (then I40 "a run block without a key of this amendment" is read to include a GALI member) or it is supported on d = 2; the owner decides. Not tested.

Proposed edits to existing tests (not applied).

- `ex_d125_items.jl` 140 (D125k (a)): `@test lam[r, :] == direct ./ (it.tau * h)` becomes `@test lam[r, :] == direct ./ h` (E57: the exponent is divided once by h, never by tau; the line holds today only because the fixture has tau = 1; the comparison `direct ./ h` is the one the fix3 test H1 makes for tau > 1).
- `ex_d125_items.jl` 234 (D125m): `@test col("OFLI.ofli")[end] == Float64(fo.ofli) && col("OFLI.ofli1")[end] == Float64(fo.ofli1)` pins the omission of the s = 0 term (F2) and passes today; after stage 03 fixes F2 it is RED whenever the s = 0 term wins. It should compare with `Chaoslab.ofli_total(fo, Chaoslab.ofli_initial(Chaoslab.HenonHeilesFlow(), x, W))` (the same expected value as fix4 F2). Both assertions cannot hold together.

Owner decision on the proposals (2026-12-03, "Εγκρίνω την πρόταση"): the RED tests, both proposed edits, GALI refused at plan time and F3 resolved by a stage 01 amendment, Amendment D127 (criteria D127a, D127b). Changes, tests only:

| Change | File:line | Content | Result before stage 03 |
|--------|-----------|---------|------------------------|
| D125k (a), proposed edit 1 | `ex_d125_items.jl` 140 | `lam[r, :] == direct ./ h` (E57, divisor h never tau) | green (fixture has tau = 1; the fix3 H1 test covers tau > 1) |
| D125m, proposed edit 2 | `ex_d125_items.jl` 235 to 236 | OFLI columns compared with `ofli_total(fo, ofli_initial(HenonHeilesFlow(), x, W))` | green: on the three fixture orbits the s = 0 term does not win, so both rules agree; the fix4 F2 test is the discriminating one |
| D125l, D127a | `ex_d125_items.jl` 187 to 191 | `th.sum == R`, `th.pair == C / (200 tau h) + R` with `R = d sum_threshold / h`, d in 4, 6, 10, h in 1 and 1/20 | RED: 6 fail (the three d at h = 1/20), 1026 pass |
| F1 extended, D127b | `fix4` 6 to 14 | `plan_run` refuses a tangent spec on a standard-map arm naming `OFLI` (members `["OFLI"]`, `["FLI","OFLI","SALI"]`) or `GALI` (`["GALI"]`, `gali_k = 2`) | RED: 3 of 3 fail (accepted) |
| D127a | `fix4` 16 to 30 | `diagnostic_thresholds` at h = 1/20 and 1/40, d = 4, 6: `sum = d sum_threshold / h`, `pair = C / (n tau h) + R`; a map item (h = 1, d = 4) and a d = 2 item unchanged | RED: 1 pass (map item `th.sum`/`th.pair` and the d = 2 item hold: counts 1 pass, 9 fail) |

Run 2026-12-03 (scratch env05, `-t 4`): fix4 (now 8 testsets) and items together: D127b 0 pass / 3 fail, D127a 1 / 9, F2 4 / 4, F4 0 / 4, F5 0 / 1, F6 1 / 1, F7 1 / 1, F8 1 / 6, D125l 1026 / 6; D125c 17, D125j 135, D125k 325, D125m 65 all pass. Every other D125 and D126 file passes (D125a 42 + 6 + 3 + 1, D125u 4, D125b 20 + 4, D125i 5 + 4, D125d 26 + 12, D125e 288 + 35 + 82, D125f 74 + 44, D125g 14, D125h 51, D125n 72, D125o 27 + 24, D125p 16, D125q 8, D125r 10, D125s 13, D125t 16, fix3 H1 80, H2 10, H3 2, H4 1, H5 2, D126a 202, D126b 433, D126e 48). The `D53m store layout` error in `ex_store.jl` is a scratch-runner gap: `UndefVarError: ex_item_of not defined` (a helper from a test file the runner does not include), not a defect.

#### Correction round D125, fifth (2026-12-03, owner: "Στο 02: MEDIUM")

Source: stage 04 review 3 (`experiments-d125-review-3.md`), the four MEDIUM findings F1 to F4 (the stage 04 report calls them R3-F1 to R3-F4). Tests in `test/experiments/ex_d125_fix5.jl`, included in `runtests.jl` after `ex_d125_fix4.jl`. Expected values come from the spec, never from the runner code. The key names of the manifest are the implementation's (spec, Compute), so the F4 tests pin the content by value (a leaf search in the entry of the id), and only the keys `s`, `kind`, `d` (as D125t).

| Finding | Test (file:line) | Class | Expected value and source | RED before stage 03 |
|---------|------------------|-------|---------------------------|---------------------|
| F1 `systems_panel.jl` 40 (`falses(M)` written from tasks) | `fix5` 17 to 33, "D125F5 F1" | (a) | I42 and R30 item 1: the panel (here the `failed` count of the manifest cell entry) does not depend on the thread count. Cell `henon_heiles` with a Leapfrog step of 2, 30 000 starts, 40 steps: almost every start fails with a health error. `ntasks` 1 gives the reference (29 998, above M/2 so the test is not vacuous); 4 (twice) and 8 (four times) must equal it. Behavioural, not a container-type check: a type check would pin the fix, the count is the contract. | RED by a race, not by construction: 3 pass, 4 fail (29 994 to 29 997 against 29 998) in the run of record; another run 5 pass, 2 fail. Needs at least 2 threads (`-t 4`); with 1 thread the tasks cannot race and the test is green before the fix. |
| F2 `systems_panel.jl` 22 (blanket `catch`) | `fix5` 36 to 54, "D125F5 F2" | (a) | R30 item 3 (restated by D128 item 1, criterion D128a) lists what is a failed point: "a non-finite value, a health error of the stream". A start with NaN or Inf is failed (probe: `NumericalHealthError`), ids 2 and 4 of 6, the rest finite. A start of 3 components for d = 4 (`DimensionMismatch`) is none of these and must propagate (root exception of the `CompositeException` for 4 tasks). The spec does not say "rethrow", but it defines the failure set; "never stops the build" is read as qualifying a failed start, not a programming error. Direct call of `EX._screen_points!` (no public path injects a non-health exception). | RED: 2 fail (the wrong-length start is swallowed, 1 and 4 tasks), 4 pass (the non-finite half passes: guards against catching too little) |
| F3 `run_backend.jl` 7 (note never recorded) | `fix5` 57 to 80, "D125F5 F3" | (a) | R41 item 1: a request `auto` or `gpu` on a new kind resolves to the CPU with the sixth reason and the note "no device recorder path for the system kind". Function level: `resolve_run_backend(:auto or :gpu, Float64, "cq2"; kind = "md", "cqr", "clv")`; table level: `backend_table` of a tangent-spec plan on a map arm and a flow arm (the manifest `backend_table` rows carry `note`); control: kind `stretching` (old kind) has the sixth reason and no such note (I40). | RED: 8 fail (6 function-level notes empty, 2 table rows), 7 pass (backend, reason and the control) |
| F4a `run_systems_record.jl` 238 to 251, `systems` lack `s` | `fix5` 89 to 95, "D125F5 F4a" | (a) | R43 item 1 as restated by D128 item 2 (criterion D128b): `s` of a cell is a table per mode run on the cell, E44 values (wrapped 2 d, lifted d). Fixture "n-cqr" runs lifted only, so `{lifted: 4}` for y3a, ch2, hh1. | RED: 3 fail (no key `s`), 0 pass |
| F4b `integrators` lack canonical text and nominal order | `fix5` 96 to 106, "D125F5 F4b" | (a) | R43 item 1 and R40: canonical text `Leapfrog,DKD,0.0625` (the chunk attribute `integrator`) and the nominal order 2 of Leapfrog (the chunk attribute `integrator_order` of the cqr chunk, asserted in the test too) appear in the entry of id `lf`. | RED: 2 fail (the entry holds only method, scheme, step, id as separate values), 2 pass (the chunk attributes) |
| F4c `estimators` lack hash, canonical text, bytes(orbit), fallback reason | `fix5` 108 to 124, "D125F5 F4c" | (a) | R43 item 1 and R41 item 2, for cq2, cq4, cq1: kind `cqr`; canonical text and hash equal the chunk attributes `spec`, `spec_sha256` (R40), checked as `spec_sha256 == SHA-256(spec)` (E27); `EX.orbit_bytes(plan, it).total` (2544, 1512, 1216; D125r pins the formula to the byte); the sixth reason "reducer is CPU-only". | RED: 9 fail (3 per estimator: text and hash, bytes, reason), 6 pass |
| F4d clv failure counts per chunk | `fix5` 127 to 158, "D125F5 F4d" | (a) | R43 item 1 and R39 item 3 as restated by D128 item 3 (criterion D128c): every clv chunk entry holds `pilot`, `unstable set`, `run`, 0 when none. Fixture "o-bad" (zero gap, `gap_exclude` empty): the failed chunk has `pilot` >= 1, the other two 0. Fixture "o-okcnt" (the three chaotic hh1 starts of D125o, `pilot_handoffs` 1000): at least one chunk not failed, all three counts 0. | RED: 2 fail (no such dictionary, failed and ok chunk), 1 pass (an ok chunk exists) |

Run 2026-12-03 (scratch env05, `-t 4`), `ex_d125_fix5` alone: 22 pass, 21 fail, 0 error (F1 3 / 4, F2 4 / 2, F3 7 / 8, F4a 0 / 3, F4b 2 / 2, F4c 6 / 9, F4d 0 / 1). No error comes from a helper.

Existing tests (ex_store, D125 a to fix4, D126, same runner): 3495 pass, 0 fail, 1 error (`D53m store layout`, `ex_item_of` not defined, the known scratch-runner gap).

Rerun after Amendment D128 (2026-12-03, owner: "εγκρίνω"; F4a and F4d adapted), scratch env05, `-t 4`: 22 pass, 31 fail, 0 error (F1 2 / 5, F2 4 / 2, F3 7 / 8, F4a 0 / 3, F4b 2 / 2, F4c 6 / 9, F4d 1 / 2). Every failure is on R3-F1 to R3-F4.

Owner items of this round, settled by Amendment D128: F2 (only a non-finite value or a health error is a failed point; other exceptions propagate, as tested), F4a (`s` per cell and mode), F4d (keys `pilot`, `unstable set`, `run`, always present, 0 when none).

Proposed edits to existing tests: none.

#### Correction round D125, sixth (2026-12-03, owner: "τα MEDIUM πίσω στο 02")

Source: stage 04 review 4 (`experiments-d125-review-4.md`), the six MEDIUM findings F1 to F6 (the LOW findings F7 to F13 are not in this round). Tests in `test/experiments/ex_d125_fix6.jl`, testsets "D125F6R4 F<n> ...", included in `runtests.jl` right after `ex_d125_fix5.jl`. Expected values come from the spec (R29, R34, R35, E47, E57, I49, D128) and from the library, never from the runner. The key names of the manifest and of the panel are the implementation's, so F3 and F5 search by value or by the three keys D128c names.

| Finding | Test (file:line) | Class | Expected value and source | RED before stage 03 |
|---------|------------------|-------|---------------------------|---------------------|
| F1 `run_block_systems.jl` 9 (`_RB_ID` for `cells`) | `fix6` 16 to 32, "D125F6R4 F1" | (a) | R29 item 1 (cell ids: lowercase letters, digits, hyphen, underscore) and R34 item 2 (`cells`: list of cell ids): a panel with cells `y3-a` and `ch2`; an arm `cells = ["y3-a"]` is accepted and selects the 3 orbits of `y3-a` only (L5 chunks all `y3-a:*`); an arm `cells = ["ch2", "y3-a"]` selects 6. An unknown hyphenated cell `y3-b` is still refused naming `cells` and `y3-b` (R34 item 4). Frame labels are not tested with a hyphen: E56 allows lowercase letters and digits only. | RED: 1 error (`ArgumentError` from the reader, "arm[1].cells[1]: must be lowercase letters, digits and underscore ... got y3-a"); the rest of the testset does not run |
| F2 `systems_panel.jl` 26 (raw `rethrow()`) | `fix6` 35 to 53, "D125F6R4 F2" | (a) | D128 item 1 (criterion D128a): an exception that is no failure of a point stops the build "naming the cell and the point". Direct call of `EX._screen_points!` (as D125F5 F2) with 8 starts, the point 5 of 3 components for d = 4, at 1 and 4 tasks. The exception type is not pinned. With 4 tasks the error is a `CompositeException` or `TaskFailedException` (the form of an exception out of `_par`); that wrapper is read as the documented form, and the message tested is the one of the root exception (unwrapped as D125F5). It must contain `y3a` and the point id 5 (a number token not part of a longer number; no other number of the message is a 5). The builder-level path cannot inject a non-health exception. | RED: 4 fail (cell and point missing, 1 and 4 tasks), 2 pass |
| F3 `run_store.jl` 208, `run_systems_record.jl` 239 to 248, `run_manifest.jl` 94 to 99 | `fix6` 64 to 100, "D125F6R4 F3" | (a) | D128 item 3 (criterion D128c): every chunk entry of a clv item holds `pilot`, `unstable set`, `run`. Fixture: estimator `cl` with `gap_exclude` empty and a zero gap (as D125F5 F4d) on `hh1` (ordinal 1) and `y3a` (2 chunks, left pending, since a failed chunk stops the campaign). Uninterrupted: the failed entry has `pilot` >= 1, `unstable set` 0, `run` 0; every clv entry has the three keys, pending ones 0, 0, 0. Killed after chunk 1, resumed (manifest rebuilt from the files; `ex_campaign` passes `manifest_reset`): the failed entry has the same triple as the uninterrupted one, and all three clv entries have the three keys. | RED: 3 fail, all after the resume (failed entry (0, 0, 0) against (2, 0, 0); the two pending entries lack the keys). The uninterrupted manifest passes (11 pass): the live manifest already writes the keys for pending entries |
| F4 `run_systems_record.jl` 94 to 95 (`Float64(lam[j]) / scale`) | `fix6` 107 to 161, "D125F6R4 F4a", "F4b" | (a) | E57 as restated by D129 item 1 (criterion D129a): the stored exponent of a flow item is `Float64(G(n) / (n tau h))`, one division in the element type T with h exact in T, from the library run of the same orbit and frame (`propagate`, finals `sum + comp`). Fixture: hh1, Leapfrog step 0.05 (not dyadic: with 1/16 both readings coincide), methods L1, L4, L5, precisions Float64, Double64, BigFloat(256); rows first, middle, last. F4a Double64 and BigFloat, F4b Float64. | RED: F4a 2 fail (one per precision), F4b 1 fail |
| F5 `systems_panel.jl` (`_sys_orbit`, `_sys_cell_manifest`) | `fix6` 163 to 189, "D125F6R4 F5" | (a) | E47 and I49: the panel records the energy defect `abs(H(z) - E)` per flow start, at most `16 eps_53 max(1, E)`. Cell `hh1` with 60 start points, quota 6 for class `reg`; the panel built by `build_panel`. Independent value: the stored binary64 start widened to 256 bits, H of the henon-heiles spec by hand (as D125d), rounded to Float64. By value: some numeric (or numeric text) leaf of the orbit entry (without `start`, `start_dec`), of the manifest cell entry or of the pools sidecar equals it to 1e-6 relative. The bound and the section condition (q1 = 0, p1 > 0) are asserted from the stored starts (guard). The key name is the implementation's. | RED: 1 fail (0 of 6 starts have a record); the 7 guard asserts pass |
| F6 `run_plan.jl` 213 to 215 (`_chunk_key`) | `fix6` 192 to 207, "D125F6R4 F6" | (a) | R35 item 2: the key of a chunk of an item on a new kind carries `frame=<label>` and `integrator=<canonical integrator text or ->`. Plan of the standard fixture block (`d125_block_spectra`): every chunk of a map cell (y3a, ch2, controls) has `frame=a` and ` integrator=-` (followed by a space or the end of the key); every chunk of `hh1` has its integrator text (`Leapfrog,DKD,0.0625` or `KahanLi,8,0.125`) and no `integrator=-`; keys pairwise different. `vectors=<k>` is not tested either way (owner item c). | RED: 23 fail (the ` integrator=-` part of the 23 map chunks), 37 pass |

Run 2026-12-03 (scratch env05, `-t 4`), `ex_d125_fix6` alone: 115 pass, 36 fail, 1 error (F1 0 / 0 and 1 error, F2 2 / 4, F3 11 / 3, F4a 38 / 4, F4b 11 / 0, F4c 9 / 1, F5 7 / 1, F6 37 / 23). Every failure is on the finding it targets; no error comes from a helper (the F1 error is the reader refusing the hyphen, the defect).

Existing tests, same runner: `ex_d125_fix5` and `ex_d125_a` 110 pass, 0 fail (the earlier rounds' rerun of the other D125 files is not repeated here).

Rerun after Amendment D129 (2026-12-03, owner: "Εγκρίνω"; F4 adapted: the old F4b guard on the per-step reading is removed, F4a and the former F4c compare with `G(n) / (n tau h)`), scratch env05, `-t 4`: 87 pass, 34 fail, 1 error (F1 0 / 0 and 1 error, F2 2 / 4, F3 11 / 3, F4a 20 / 2, F4b 10 / 1, F5 7 / 1, F6 37 / 23). Every failure is on R4-F1 to R4-F6.

Owner items of this round, settled by Amendment D129: E57 reading (item 1: `G(n) / (n tau h)` in one division, every estimator); `vectors=` and `integrator=-` in the key (item 2); the wrapper form of a screening error and the clv counts derived from `failure_reasons` so they survive a resume, no schema change (item 3). Kept as before: no existing test pins a value that D129 changes (golden `ex_d125_a.jl`, `ex_d125_golden.jl`: plan-level records of p1, p2, p3-abstention only; `ex_d125_items.jl:139` uses h = 1/16, where both readings coincide); F5 tests the record only, since a defect above the I49 bound cannot be reached through the builder.

Proposed edits to existing tests: none.

#### Correction round D125, seventh (2026-12-04, owner at the fifth stage 04 checkpoint: "Στο 02: F1 και MEDIUM")

Source: stage 04 review 5 (`experiments-d125-review-5.md`), F1 (HIGH), F2 and F3 (MEDIUM); the LOW findings F4 to F13 are not in this round. Tests in `test/experiments/ex_d125_fix7.jl`, testsets "D125F7R5 F<n> ...", included in `test/experiments/runtests.jl` right after `ex_d125_fix6.jl`. Expected values come from the library run directly on the item's system, start and frame in the element type (`propagate`, `ClvGinelli` with `propagate_clv_orbit`) and from the spec, never from the runner. Amendment D130 (spec section "Amendment D130", approved 2026-12-04, owner: "Εγκρίνω") covers the points the spec left open.

| Finding | Test (file:line) | Class | Expected value and source | RED before stage 03 | Depends on D130 draft |
|---------|------------------|-------|---------------------------|---------------------|-----------------------|
| F1 `_clv_pilot`, `_md_clv_orbit` (`h` from `_md_setup`, a Float64) | `fix7` 77 to 85, "F1a" | (b) | E57 by D129 item 1 (one division in T by n tau h, h the exact step rounded once to T, rounded once to binary64), applied to the pilot (E60: exponents per unit time). Fixture: hh1, Leapfrog step 0.05, tau = 3, pilot 300 handoffs, the three recorded chaotic starts of `ex_d125_est.jl`, Float64 and Double64. Reference: library `propagate` of the same orbit and frame, finals `sum + comp`, divided by `(n_p tau) h`. Non-vacuity asserted: the two-rounding form differs from the reference in at least one value per precision (the stored values equal the two-rounding form in all 12 per precision). | RED: 2 fail (5 of 12 stored `pilot_lambda` differ per precision; the stored values equal the two-rounding form in all 12 per precision, checked in a probe) | item 1 (D129 names QR, Benettin, `cqr`, not the clv pilot) |
| F1 `ClvGinelli(...; h = h)` | `fix7` 87 to 95, "F1b" | (b) | E57 by D129 item 1 for the stored `lambda_fwd`: library `propagate_clv_orbit` with the stored n_f, n_b, U, h = the exact step in T; the same run with the binary64 step shown to differ above binary64 (non-vacuity). Float64: the two steps are the same number, the check passes (guard). BigFloat is not offered for a `clv` estimator (R39, run block validation), so the three precisions of the lead's brief reduce to Float64 and Double64. | RED: 1 fail (Double64, 3 of 12 values differ) | item 2 (library keeps its own total / (n_s tau) / h form; owner alternative noted) |
| F2 `check_systems_plan` (`dmin = 4` for `orbits = "controls"`) | `fix7` 131 to 150, "F2" | (a) | R34 item 2 and R37 (vectors up to d): panels with controls of d = (4), (6, 6), (4, 6), (2, 4) (the d = 2 control is a chain of one site; planned through `plan_run`). Guard: `vectors = "d"` accepted on d4, d6, d4d6. Within: d6 with `vectors` 5 and 6 accepted. Above: d4d6 with 5 refused naming `vectors`, 5, d = 4 (refused today, guard); d2d4 with 3 refused naming `vectors`, 3, d = 2; d2d4 with 2 accepted. The message must name a control and not say "selected cell". | RED: 4 fail (two accepted values refused "of a selected cell"; the d = 4 refusal names no control; the d = 2 case is accepted at plan time); 5 pass | item 3 (which d applies to a controls arm; also the words of the message) |
| F3 `prime_frames!` (`is_md_item(it) && continue`) | `fix7` 162 to 182, "F3" | (a) | R37 item 1 and R5 item 4(e): the OFLI frame check refuses before the first chunk, 0 chunk files. A frame parallel to the field cannot be built from a block (the frames are seeded), so the fixture starts one hh1 orbit at the origin of the flow, an equilibrium: the field is zero and the check refuses every column; the truly parallel column stays tested on the function (`ex_d125_items.jl`). The plan has an earlier arm (L5 on y3a), so a late refusal leaves a chunk written. The error is read from `run_campaign` at 1 thread. Assertions: the plan is accepted; the error is an `ArgumentError` naming OFLI and "parallel" (guard); names the spec id; names the orbit id; the store holds 0 chunk files. | RED: 3 fail (no spec id, no orbit id, 1 chunk file written before the refusal); 3 pass | the timing part (0 chunk files, refusal before the first chunk) needs no D130; the spec id and the orbit id in the message are item 4 |

Run 2026-12-04 (scratch env05, `-t 4`), `ex_d125_fix7` alone: 28 pass, 10 fail, 0 error (F1a 10 / 2, F1b 10 / 1, F2 5 / 4, F3 3 / 3). Every failure is on the finding it targets; no error comes from a helper (a first draft errored on a BigFloat clv, refused by the run block, and on `d125_row`, which knows only the two standard integrators; both fixed in the test). `ex_d125_fix6` alone, same runner: 125 pass, 0 fail.

Tests that depend on the D130 draft: F1a, F1b (items 1 and 2), the "within", "above" and "d = 2" assertions of F2 (item 3), the spec-id and orbit-id assertions of F3 (item 4). If the owner rejects an item, these tests are the ones to drop or adapt; the guards pass before stage 03.

Proposed edits to existing tests: none.

#### Correction round D125, eighth (2026-12-04, owner at the sixth stage 04 checkpoint: "Στο 02: F1 και MEDIUM")

Source: stage 04 review 6 (`experiments-d125-review-6.md`), F1 (HIGH), F2, F3 and F4 (MEDIUM); the LOW findings F5 to F7 are not in this round. Tests in `test/experiments/ex_d125_fix8.jl`, testsets "D125F8R6 F<n> ...", included in `test/experiments/runtests.jl` right after `ex_d125_fix7.jl`; the file is self-contained (it needs only the helpers of the D125 chain). Expected values come from the library run directly on the item's system, start and frame (`propagate`, `ClvGinelli` with `propagate_clv_orbit`, the Benettin run of the screening) and from the spec, never from the runner. Amendment D131 (spec section "Amendment D131", approved 2026-12-04, owner: "Εγκρίνω") covers the points the spec left open.

| Finding | Test (file:line) | Class | Expected value and source | RED before stage 03 | Depends on D131 |
|---------|------------------|-------|---------------------------|---------------------|-----------------------|
| F1 `_clv_transients` (U) and `_md_clv_orbit` (`angle_sets` = prefix and suffix) | `fix8` 59 to 87, "F1" (criterion D131a) | (b) | E60, E61: angles between the CLVs of U and of {d + 1 - i : i in U}, ascending. Fixture: hh1, Leapfrog DKD 0.05, tau = 3, pilot 400 handoffs, window 40, `unstable_fraction` 0.1, Float64; the starts of ids 7, 8, 9 found offline by a seeded scan (StableRNG(20250101), 1500 draws): U = {1, 3}, {1, 3}, {1}. Reference: library `propagate_clv_orbit` with the stored n_f, n_b and `angle_sets` (U, mirror), first row of `angles` against the stored `theta_min` (41 values, bitwise). Fixture checks: the stored pilot equals the library pilot (D130 form), U from the library pilot equals the recorded set, `unstable_count` = |U|, the prefix sets give other angles on both non-prefix orbits (non-vacuity). | RED: 1 fail (orbits 7 and 8 differ: stored min 0.5895 and 0.0903, spec sets 0.6131 and 0.0934; orbit 9, the prefix, agrees: guard); 18 pass | item 1 (the sets; the alternative of a refusal for a non-prefix U is noted, not adopted) |
| F2 `_screen_G` (`Float64(lambda) * n`) and `screen_cell` (`lam = G ./ (N h)`) | `fix8` 102 to 133, "F2" (criterion D131b) | (b) | E48 by D129 item 1: the screening totals are the compensated totals of the library Benettin run (k = 1, seeded deviation of E48) on the identical orbit, rounded once; lambda = G / (N h), r = G(N) / G(N / `scr_back`). Fixture: 120 starts of hh1 (the library start rule), h = 1/20, N = 3000, tau = 3, `scr_back` 10, Float64, at 1 and 4 tasks; `EX._screen_points!` returns G and Gb, the builder divides. Non-vacuity: the per-step form differs from the total in at least one point (17 of 120 for G). | RED: 8 fail (4 per task count: G 17 of 120 differ, G at N / 10 14, lambda 14, r 24); the guards pass (no failed point, non-vacuity) | item 2 (G is the compensated total, not the per-step value times n) |
| F3 `check_systems_plan` (`dmin = 4` for the `gali_k` check) | `fix8` 165 to 182, "F3" (criterion D131c) | (a) | R34 item 4, D130 item 3 applied to `gali_k`. Panels with controls of d = (4), (6, 6), (4, 6), (2, 4) as in the F2 of fix7; the arm `ctl` has `orbits = "controls"` and a `tangent` spec `ga` (member GALI). Within: d6 with `gali_k` 5 and 6 accepted. Above: d4d6 with 5 refused naming `gali_k`, 5, d = 4 and the control (orbit 10); d2d4 with 3 refused naming d = 2 and the control; d2d4 with 2 accepted. The message must not say "selected cell". Guards: d4 with `gali_k` 4 and d2d4 with 2 accepted, d4d6 with 5 refused naming `gali_k`, 5, d = 4. | RED: 6 fail (two valid values refused "exceeds d = 4 of a selected cell"; the d = 4 refusal names no control and no orbit; the d = 2 case is accepted at plan time, two assertions); 3 pass | item 3 (`gali_k` against the d of each control; the words of the message) |
| F4 `orthonormalizer` L6 of a clv estimator (`run_plan.jl` sees `it.method` only) | `fix8` 190 to 212, "F4" (criterion D131d) | (a) | R34 item 4 (refusal before any computation), base rule "L6 runs in Float64 only" (`lyap-householder-qr-spec.md`, library path versus kernel path; the plan refusal for the method L6 exists). Fixture: the F1 orbits, a `clv` estimator with L6 (pilot 400, window 40) on an arm with Float64 and Double64. Assertions: `plan_run` throws an `ArgumentError` naming `cl`, L6 and Double64; `run_campaign` (1 thread) throws the same `ArgumentError` with 0 chunk files. Guards: Float64 only plans, an L5 clv estimator at Double64 plans, the method L6 on a QR item at Double64 is refused naming L6 and Double64. | RED: 4 fail (the plan is accepted; the message names no estimator id, orthonormalizer or precision; the store holds the Float64 chunk written before the failure); 4 pass (the campaign does stop today with an `ArgumentError` from `reducer_init` inside the task) | item 4 (refusal placement and what it names) |

Run 2026-12-04 (scratch env05, `-t 4`), `ex_d125_fix8` alone: 29 pass, 19 fail, 0 error (F1 18 / 1, F2 4 / 8, F3 3 / 6, F4 4 / 4). Every failure is on the finding it targets. `ex_d125_fix7` alone, same runner: 38 pass, 0 fail (the seventh round is green on code 0b294c5, as intended). Two fixture corrections during the round: the F4 pilot first had 100 handoffs, so the pilot of two orbits failed and the stop rule ended the campaign before the Double64 chunk (the fixture now takes the pilot of F1); the file first used `D125_HH_RUN` and `d125f7_panel` from other test files and is now self-contained.

Tests that depend on D131: all four (F1 item 1, F2 item 2, F3 item 3, F4 item 4). If the owner rejects an item, its testset is the one to drop or adapt; if the owner prefers the alternative of item 1 (refuse a non-prefix U with a health error of kind `unstable set`), F1 changes to expect that failure on orbits 7 and 8 and the stored angles on orbit 9.

Proposed edits to existing tests: `ex_d125_ref.jl` `d125_ref_screen` (`G(n)` there is `Float64(lambda) * n`, the form D131 item 2 replaces). It feeds the class-bit and `Lambda_q` references of the flow cell (`ex_d125_panel.jl`, tolerance 0); once stage 03 implements item 2 it should take the compensated total `sum + comp` for a flow cell (a map cell is unchanged in the review sample), or a flow point within one ulp of a threshold could flip a bit between code and reference. Not changed in this round (it passes today); to be adapted at stage 03 if a reference test fails.

### Amendment D133 (2026-12-22, owner: "Εγκρίνω")

Tests in `test/experiments/ex_d133.jl`, included in `test/experiments/runtests.jl` after `ex_d126_bounds.jl`. Expected values are the spec formulas or a library run (`propagate` with `orthogonality_tol = Inf`), never the runner. Seeds: StableRNG 20261012 + 133 and + 134.

| Criterion | Testset | What it checks | RED cause |
|-----------|---------|----------------|-----------|
| D133a | "D133a ..." | `det_threshold` and `diagnostic_thresholds` for d = 4, 6, 10, 20, three M, Float64 and Double64; d = 2 unchanged (guard) | old formula (48 fail) |
| D133b | "D133b ..." | chain N = 2 and 10, K = 3: the tangent passes, one entry changed by 1e-6 (the one with the largest cofactor) is flagged | none: a guard, passes before and after |
| D133c | "D133c QRSpectrum ..." | keyword `gw_power` (default 1), sixth positional argument of `orthogonality_threshold`, rule chosen by method and d; d = 2, MGS and Householder unchanged (guards) | keyword and method missing, old formula |
| D133c | "D133c a campaign ..." | chain N = 5, K = 3, tau = 3, 90 steps, three orbits, L3, L4, L5 and a `tangent` spec: the library run shows the loss above the G_w rule and below a tenth of the G_w^2 rule; the campaign ends with every chunk ok at the first attempt | L3 stopped by the orthogonality health error, as in the study |
| D133f | "D133f ..." | pilot report rows and warnings, default multipliers and `det_residual_tol = 1e-9` | key `diagnostics_cells` missing |
| D133d | none (stage 04) | orbits 724, 848, 931, 1045 to 2^20 steps | |
| D133e | existing `ex_d125_a.jl`, `ex_d125_golden.jl`, `lyap-gram-schmidt` AC6(c) | golden records and the default rule unchanged | guards |

Added for the LOW findings L1 to L3 of the stage 04 review (2026-12-22, owner: "Πρώτα τα 3 LOW"):

| Finding | Testset | What it checks |
|---------|---------|----------------|
| L1 | "D133f rows count starts ..." | hand-made records: 18 of 36 starts exceeded in one of 10 variants, 2 health errors alone, a share equal to `fail_fraction` |
| L2 | "D133c the pilot spectrum ..." and "D133c a campaign ..." | `_clv_pilot` with L3 on orbits the default rule stops; the stored `orth` threshold of the L3 chunks; `diagnostic_thresholds` with k = 4 on d = 10 |
| L3 | "D133c QRSpectrum ..." | the provenance names `gw_power` when it is 2 and is unchanged when it is 1 |

Only the L3 test failed before the code change; L1 and L2 cover code that was already right. Each was shown to fail on a scratch copy with the defect put in (`_clv_pilot` without the column count, `>=` for `>`, health errors dropped, runs counted instead of starts, power 1 in the recorded threshold).

Assumed interface (not named in the spec): the third row's positional argument, and the item texts of `diagnostics_warnings` hold method, precision and cell.

Edit to an existing test: `ex_d125_items.jl`, D125l, passed the scalar M = d to `det_threshold`, which has size 1 and would keep the d = 2 rule; it now passes the d x d matrix. It passes before stage 03 (1574 pass, 0 fail in the file).

### Amendment D138 (2026-12-23, owner: "Εγκρίνω, commit, 02")

Tests in `test/experiments/ex_d138.jl`, included in `test/experiments/runtests.jl` after `ex_d133.jl`. Seed: StableRNG 20261012 + 138. No existing test is edited.

| Criterion | Testset | What it checks | RED cause |
|-----------|---------|----------------|-----------|
| D138a | "D138a ..." | R of a `clv` item, d = 4 and 10, windows 40 and 200, equals the size of the arrays of a library run with k angle rows; B unchanged and the sum (guards) | R is 0 (4 fail) |
| D138b | "D138b, D138c a clv group ..." | 9 orbits, 8 threads requested, free memory for 1, 2, 5 and 1000 orbits: the largest number of items at work is 1, 2, 5 and 8, apart for the warm-up, the measured run and the rerun | hook missing |
| D138c | same testset | the four stores are equal by the store hash of D86 | hook missing |
| D138b, P2 | "D138b the limit holds for every item ..." | L5 and a `tangent` spec on the chain, each with its own bytes | hook missing |
| D138b, pilot | "D138b the pilot ..." | warm-up and measured run of `run_pilot`, free memory for 1 and 1000 orbits | hook missing |
| D138b, P2, D138a | "D138b the count ..." (added at stage 04, review M1, M2, L1) | a group with d = 4 and d = 10 in both orders, an indicator item of a d = 2 study, R in Double64 against Float64 | guards; each fails on its altered copy |
| Item 3 | "D138 item 3 ..." | thread seconds over wall seconds is the number of tasks | 8 instead of 2 (1 fail) |
| D138d | existing `ex_d125_a.jl`, `ex_d125_golden.jl` | golden records and plan hashes | guards |
| D138e | none (stage 04) | arm `clv_d20` at 23 threads, peak memory | |

Assumed interface (not named in the spec): `RunHooks(item = f)`, with `f(:start, item)` and `f(:end, item)` called in the task that runs the item, and the keyword `free_bytes` of `run_pilot`, as `run_campaign` has it. The hook is the only way to see how many orbits are at work; it sleeps 0.05 s, so tasks that may overlap do, at any number of Julia threads.

RED on the code of `fa04749`: 14 pass, 5 fail, 3 error (`MethodError` of `RunHooks`, a testset stops there). On a scratch copy with the hook and the keyword alone, the counts were 8 in every phase in place of 1, 2 and 5. On the same copy with a throwaway implementation: 29 of 29, and `ex_d125_est.jl` (123) and `ex_d125_store.jl` (63) pass unchanged.
