# regnans — developer guide for Claude

R package for **assembling ecological communities with the `plant` model**: it
repeatedly invades empty/occupied trait space, solves each community to
demographic equilibrium, computes invasion-fitness landscapes, and finds
evolutionary attractors (selection gradients, singular strategies).

It is a thin evolutionary-assembly layer **on top of `plant`**. `plant` provides
the demographic model (the SCM — Size- and Patch-structured Cohort Model);
`regnans` orchestrates many `plant` runs.

## What is verified

- The **core path**: `community_start` → `community_add` →
  `community_demography()` (the harness's default solver: `equilibrium_iteration` for FF16, `equilibrium_solve_newton` for TF24) →
  `community_selection_gradient()`. At equilibrium resident fitness ≈ 0 and the
  selection gradient is finite — matches overstorey's
  `theory/adaptive-dynamics/solving_attractors.qmd`.
- **Viable-bounds path works** and is reimplemented on the community machinery: `community_viable_fitness(community)` / `community_viable_bounds()` use an empty community's `fitness_function` as the fundamental-fitness function (no dependency on plant's removed `fundamental_fitness()`/`viable_fitness()`), in any number of traits.
- See **Known issues** below for what is *not* yet working.

### Fitness and equilibrium code lives here, not in plant

plant has no `fitness_landscape()`, `solve_max_fitness()`, `viable_fitness()`,
`fundamental_fitness()`, `equilibrium_birth_rate()`, `positive_1d()` or
`max_growth_rate()`. Their counterparts here are written on the community
machinery, which runs the SCM through the community's `fitness_function` and
`community_demography`, rather than copied from plant's old code:

- equilibrium is `community_demography()`;
- viable bounds are `community_viable_fitness()`;
- `positive_1d()`/`positive_1d_bracket()` are pure numeric helpers in
  `R/community_fitness_viable.R`;
- `max_fitness()`/`max_growth_rate()` are in `R/community_fitness_solve_max.R`
  and operate on `community$fitness_function`.

Port anything else the same way. `codetools::findGlobals` shows whether any
removed plant symbol is still referenced.

## Dev commands

```r
devtools::load_all(".")     # load package (works)
devtools::document()        # regenerate man/ + NAMESPACE from roxygen
devtools::test()            # run testthat suite (see baseline below)
```

The canonical end-to-end exercises are the pages under
`theory/adaptive-dynamics/` in the overstorey repository:
`solving_attractors.qmd`, `assembly_fitmax.qmd`, `assembly_stochastic.qmd`, plus
`assembly.qmd` and one page per reference model. Rendered at
<https://traitecoevo.github.io/overstorey/theory/adaptive-dynamics.html>.

Record each user-visible change in `NEWS.md` under a `# regnans (development version)` heading above the last release's, in the PR that makes it: API changes, changed defaults or results, and migrations to a new plant interface.

## Architecture

### The `community` object (`R/community.R`)

A list with class `community`. Built by `community_start(bounds, ...)`, then
mutated through a pipeline. Key fields:

- `bounds`, `trait_names`, `traits` (matrix), `birth_rate` (per resident)
- `demography_control` — how to solve demographic equilibrium (see controls)
- `model_support` — the bridge to `plant`: `list(p = <plant Parameters>,
  plant_control = <plant control()>)`, optionally `environment = list(soil =, drivers =)`, plain data that `plant_community_environment()` builds into a fresh plant `Environment` for each run (`soil` goes to `plant::set_tf24_soil()`; a driver is a constant or `list(x, y)`; an `Environment` itself is an external pointer the parallel map refuses). Also caches `node_schedule_times` /
  `node_schedule_ode_times` between solves.
- `fitness_control`, `fitness_function`, `fitness_points`, `resident_fitness`,
  `selection_gradient` — populated by the fitness/gradient functions.

The typical pipeline (see overstorey's `solving_attractors.qmd`):

```r
community_start(bounds, model_support = list(p = ..., plant_control = ...)) |>
  community_add(trait_matrix(x, "lma"), birth_rate = 200) |>
  community_demography() |>            # solve to equilibrium birth rates
  community_selection_gradient()       # fitness gradient at residents
```

### plant bridge (`R/community_plant.R`)

All direct `plant` coupling lives here, in the `plant_community_*` functions.
`harness_plant()` (in `R/harness.R`) points the model-agnostic connectors at
them; the plant layer is one harness among several, and the connectors dispatch
through `community$harness` (see **Model harnesses** below).

- `plant_default_assembly_pars(hmat, max_patch_lifetime, fixed_RA, model)` — base FF16
  or TF24 `Parameters` (FF16's leaf allometry is set for FF16 only). **Important:** it regenerates `node_schedule_times_default` to
  match `max_patch_lifetime` (otherwise the default schedule spans the original
  ~105 and the SCM errors with "time_max must be greater than current time").
- `plant_default_assembly_control(...)` — wrapper around `plant::control()`, on the birth-date coordinate (`node_density_coordinate = "birth_date"`) unless overridden: plant's gradients exist only there.
- `plant_community_discretisation()` / `plant_community_freeze_discretisation()` — the harness's `community_discretisation()` and `community_freeze_discretisation()`: a solved community's node schedule and ODE steps as plain numbers, and a community solved on them (`model_support$frozen`, which `community_reset()` keeps, so stencil points built by `community_add()` replay it; the runner never refines under it; plant's `offspring_height_tol`, the tolerance of its root-finds for a newborn's height and the light compensation point, goes to the cube of the step; a community with another `max_patch_lifetime` than the discretisation spans refines its own; with `replay_steps = FALSE`, an equilibrium solve's rounds, only the node schedule is frozen and each run integrates freely on it). `stencil_community()` applies it to every finite difference across equilibria. ⚠️ Without it, plant's resident Jacobian changes sign with the step (plant#653).
- `plant_mutant_gradient()` — with `harness_plant(fitness_gradient = "model")`, the fitness gradient from `plant::stand_gradient()` on the mutants' replay, through `hyperpar`, mutants numbered by row; a refused point falls back to the finite difference. The default for TF24, not for FF16, where a sweep costs about 10 fitness evaluations whatever the number of traits and the difference about `1 + 1.65k` for `k` traits, so the sweep only wins from about six traits (ROADMAP Phase 1 item 4; plant#729).
- `harness_plant("TF24")` defaults to `equilibrium_solve_newton`: TF24's one-generation map overcompensates, and fixed-point iteration settles on a two-cycle. Its environment comes from `model_support$environment` (below), or plant's default.
- `plant_community_parameters(community)` — builds a `plant` `Parameters` from
  the community (strategies via `plant::generate_strategy`, restores cached schedule
  times).
- `plant_community_make_demography_runner(community)` — returns a closure
  `runner(birth_rates) -> offspring_production` that runs the SCM once. It
  stashes `last_schedule_times` / `last_offspring_production` / `history` in its
  environment for the cleanup step. Resets the integration schedule to defaults
  when birth rates jump by more than
  `demography_control$equilibrium_large_birth_rate_change`.
- `plant_community_demography_runner_cleanup(community, runner, converged)` —
  reads the runner's environment and writes the equilibrium `birth_rate`,
  schedule times, and `converged`/`progress` attrs back onto the community.

### Demography / equilibrium (`R/community_demography.R`)

`community_demography(community)` dispatches on
`demography_control$equilibrium_solver_name`:

- `model` — the equilibrium the harness supplies itself, analytic or from the
  model's own internal solver (the reference models; their default). plant has
  none.
- `single_step` — one demography step, no iteration.
- `equilibrium_iteration` — **FF16's default, working**. Fixed-point iteration of
  incoming→outgoing offspring until `equilibrium_eps` is reached. Not TF24's: its
  map overcompensates and iteration settles on a two-cycle, so TF24 defaults to
  `equilibrium_solve_newton`.
- `equilibrium_solve_newton` — the package's own Newton–Broyden iteration in
  `util_nlsolve(solver = "newton")`: one finite-difference Jacobian, Broyden
  rank-one updates between refreshes, backtracking line search, the step capped
  at a factor e² in log density, and the final Jacobian of a converged solve
  kept in `community$demography_state` so the next solve of a nearby community
  starts from it (only when the residual it describes matches: same residents
  in the search, same `keep` flags, same density scale; `community_reset()`
  clears it, so a caller carrying it across `community_add()` re-attaches it,
  as `canonical_rhs()` does). On GM99 it needs a third of the iteration's
  evaluations where the one-generation map's multiplier nears one (#56).
  On a model that re-chooses its discretisation at every run (plant, `community_discretisation_adaptive()`), this and the other root finders search in rounds (`equilibrium_discretisation_rounds`, default 5): each round solves on the node schedule the last refining run chose, each run integrating freely on it (`community_freeze_discretisation(replay_steps = FALSE)`), and one refining run at the round's root checks it; the solve is accepted only on that check, and the rounds stop when one fails to reduce the refined residual. Refining at every run cost the refinement each time and gave the finite-difference Jacobian a residual that jumps between evaluations. Only the schedule is frozen: ODE steps chosen at one birth rate and replayed at another sent a TF24 round from 54 to 149.
- `demographic_step_control(equilibrium_common_schedule = TRUE)` — a second pass for two or more plant residents, on the union of their node schedules (`demography_common_schedule()`, `plant_common_discretisation()`). plant integrates an invader on that union and each resident on its own, so without the pass a resident's fitness as an invader of its own stand is off zero by up to 5×10⁻³. Needed wherever the level of invasion fitness near zero is read in a stand of several residents; a selection gradient does not need it. Off by default.
- `equilibrium_solve_nleqslv` / `equilibrium_solve_dfsane` — root-finding via
  `util_nlsolve` (`R/util_nlsolve.R`). Verified against a known fixed point and
  against the SCM; worth reaching for when the iteration converges slowly.
- `equilibrium_hybrid` — iterate then root-find, alternating solvers, rejecting
  any solution that drove a still-viable species extinct.

In `util_nlsolve()`, `converged` means every residual component is within `tol` (for `dfsane`, its root-mean-square residual). A step shorter than `xtol` (default `tol * 1e-3`; relative for `nleqslv`, absolute for `newton`) ends the search but is not convergence: on a steep residual the step can shrink one iteration before the root, and a backtracked `newton` step can stall far from it, both with the residual well above `tol`.

After solving, `plant_community_update_fitness_function()` builds the mutant
invasion-fitness closure on the community.

### Fitness, gradients, assembly

- `R/community_fitness_landscape.R`, `community_fitness_viable.R`,
  `community_fitness_solve_max.R` — invasion-fitness landscapes (some use
  `mlr3`/Gaussian-process surrogates) and viable trait bounds.
- `R/derivatives.R` — the only source of derivatives: `derivative_control()`,
  `community_fitness_gradient()`, `community_fitness_hessian()`,
  `community_selection_gradient_jacobian()` (of every resident's gradient with
  respect to every resident's traits), `community_boundary_jacobian()` (internal: #60's augmented residual, residents and the free parameter by the same stencil workers as the resident and parameter Jacobians, the boundary's marginal quantities riding along as a `probe`, the marginal mutant exactly). Consumers never build their own
  stencils; the finite-difference machinery (`gradient_points()`,
  `util_hessian()`, `util_jacobian()`) in `R/util_gradient.R` is reached only
  from here, so model-supplied derivatives can slot in later (#50).
  A finite difference across equilibrium solves (the resident and parameter Jacobians, and through the former the canonical equation's RODAS Jacobian) solves each stencil point to the cube of the stencil's relative step, or to `equilibrium_eps` where that is tighter (`util_jacobian()` hands its `evaluate` the step; `stencil_community()` sets the tolerance), so the solves add no more than the difference's own truncation error and the derivative's error is set by its step; the same stencil gives the residents' densities' Jacobian; a point whose solve stops short warns (`stencil_check_converged()`) (#80).
- `R/solve_attractors.R` — `community_selection_gradient()` (a thin wrapper over
  `community_fitness_gradient()`).
- `R/singularity.R` — `community_solve_singularity()` (root-find on the
  selection gradients of one resident or of a coalition of several, in any
  dimension; `nleqslv` or Newton with the resident Jacobian from
  `R/derivatives.R`, `dfsane`, or a `uniroot` bracket for one resident with one
  trait; a coalition that merges or loses a resident is reported lost) and
  `community_classify_singularity()` (CSS / branching point / repeller /
  Garden of Eden, per-resident Hessians and the full resident Jacobian, with
  eigen-decompositions). See **Singular strategies** below.
- `R/continuation.R` — how singular points move with model parameters: `community_parameter_sensitivity()` (`dx*/dp = −J⁻¹ ∂g/∂p`, one resident or a coalition) and `community_continue_singularity()` (natural-parameter continuation: sensitivity predictor, `community_solve_singularity(jacobian = )` corrector started from the last point's Jacobian, classification at each point, `changes` where it flips, a warning and a stop where the corrector fails). A parameter enters through a function `p -> community`; `community_parameter_map()` builds one for an explicit harness (it rebuilds the harness via `h$rebuild(pars)`, since `harness_explicit()` closes `pars` into the model functions and editing `h$pars` does nothing). A map records only the names it varies; `p` defaults to the community's own values (`community_parameter_values()`), never to values stored on the map. `∂g/∂p` is `community_selection_gradient_parameter_jacobian()` in `R/derivatives.R`. Worked examples, each on a test's oracle: overstorey `DD99.qmd`, `GM99.qmd` and `JJ12.qmd`.
- `R/pip.R` — `community_pip()` (resident sweep → fitness surface + exact zero
  contours, with `pip_control()` for seeding/refinement), `pip_mutual()`,
  `community_tep()`, and their `plot()` methods.
- `R/boundary.R` — coexistence in parameter space (#60): `boundary_control()`, `community_label()` (the size of the evolutionarily stable community a parameter value supports, assembled by the assembler with `evolve` on, with a status: `stable`, or censored as `capped`, `edge` or `unresolved`), `boundary_design()` (a deterministic low-discrepancy design in a parameter box), `boundary_scout()` (the label at every point of a design, each on a worker through `regnans_map()`, only numbers returning), `boundary_bisect()` (rays bisected on their label changes, one ray per worker job), `boundary_sweep()` (a path labelled cold and carried both ways, flagging hysteresis) and `community_solve_boundary()` (Newton on the augmented system, invasion or branching type, one parameter free; its Jacobian is `community_boundary_jacobian()` in `R/derivatives.R`, through `util_jacobian()`'s evaluate hook and `stencil_community()`). See ROADMAP "Decided for #60" for what the label is and why DD99 has one boundary while GK98 is the oracle for nested regions.
- `R/boundary_branch.R` — #60 stages 4–5: `community_continue_boundary()` (pseudo-arclength continuation of the augmented system in two parameters, the two directions as two map jobs; steps adapt and are rejected when the tangent turns; test functions `density`, `resident_curvature`, `peak_curvature`, `separation`, `other_peak`, `bordered`, each positive while the boundary means what it says, an event located by false position in the step (trial points without the Jacobian, which only `bordered` needs) and ending the branch, unless it lies beyond the box or the trait bounds, where the branch leaves first; cold verification afterwards through the map), the `regnans_branch` object with `print`/`plot`/`as.data.frame` (cubic Hermite), `boundary_switch()` (the start of the branch an event seeds) and `boundary_diagram()`.
- `R/parallel.R` — the one `future`-backed map (`regnans_map()`, contiguous `regnans_chunks()`, `regnans_workers()`) that every independent model evaluation goes through: the PIP's residents, the TEP's pairs, the resident-Jacobian stencil (`util_jacobian()` takes an `evaluate` hook and the gradient closure supplies `attr(gradient, "points")`, so the classifier, the singularity solver, sensitivity, continuation and the canonical equation's RODAS Jacobian all route), the parameter Jacobian, protected coexistence's leave-one-out solves, the canonical branch rate's invade-back tests, and #60's scouting points, bisected rays, sweep chains, boundary-Jacobian stencils, the two directions of a continuation and its verified points. Sequential without a plan, and the same answer bit for bit under any plan: every stencil point starts from the centre's densities and solver state, never from the previous point. Rules (ROADMAP, "Decided for #59"): only a community without its solve crosses to a worker, which solves it and returns numbers, since a solved plant community's fitness function holds the SCM (an external pointer); worker functions are top-level with their data as arguments, because a closure would carry its frame (the linear trait transform is `identity` for the same reason); under a plan that does not fork, the map refuses a payload holding an external pointer (`regnans_pointers()`); each element gets a seeded stream and the caller's RNG state is restored (`preserve_seed()`), so a plan never moves the caller's stream; a stencil point whose solve fails is reported after the others finish, with their solves counted; only `pip_control()` has a `parallel` field, since only the PIP's chunked warm starts make the answer depend on the plan.
- `R/canonical.R` — `community_canonical_equation()`: the canonical equation of
  adaptive dynamics with branching after a kernel-dependent waiting time
  (expected, stochastic or immediate), immigration from a pool, extinction, merging (of two residents within two finite-difference steps of each other the rarer goes extinct, the converse of a branching, so the resident Jacobian is always defined) and
  the stationary coalition solved by `community_solve_singularity()`; `canonical_control()` picks the
  odelia stepper (the linearly implicit `rodas`, `rkck` or `dopri`), rate,
  mutational kernel, immigration and limits. RODAS gets the right-hand side's Jacobian from `canonical_jacobian()`, which carries the resident Jacobian and the densities' Jacobian (`attr(J, "birth_rate_jacobian")`, one stencil) through the speed's density weight and the trait scale, and passes it to odelia as `jac`; odelia's own forward difference of a solve defeated its step-size control on any iterated equilibrium (#80). `canonical_community(ce, time)` rebuilds the
  community at a recorded time; `plot(ce, type = "landscapes")` shows the
  fitness landscape before, at and after each branching.
- `R/assembler.R` — `assembler_start`/`assembler_run`/`assembler_control` drive
  full assembly (births → demography → deaths, then with `evolve = "newton"` or `"canonical"` the residents' evolution to their singular coalition, solved and classified or integrated by the canonical equation) over many steps; `max_residents` and `edge_tol` refuse a birth, `$evaluations` counts the equilibrium solves.
- `R/births*.R`, `R/deaths.R` — add/remove strategies (maximum-fitness or
  stochastic births; inviable-strategy removal).

### Control objects — keep them straight

| Object | Built by | Purpose |
|---|---|---|
| `demography_control` | `demographic_step_control()` | Equilibrium solving: `equilibrium_solver_name`, `equilibrium_eps`, `equilibrium_nsteps`, `equilibrium_large_birth_rate_change`, `equilibrium_extinct_birth_rate`, etc. Lives at `community$demography_control`. |
| `plant_control` | `plant_default_assembly_control()` / `plant::control()` | Passed straight to `run()`. A plant `Control` S4 object — **cannot** hold extra fields, so all equilibrium params go in `demography_control`. Lives at `community$model_support$plant_control`. |
| `fitness_control` | `fitness_landscape_control()` | How fitness landscapes are sampled (`method`, `n_evals`, …). |
| `derivative_control` | `derivative_control()` | Finite-difference steps and Richardson levels for every derivative (`d_gradient`, `eps_gradient`, `d_second`, `eps_second`, `d_parameter`, `eps_parameter`, `r_*`). Lives at `community$derivative_control`. |
| `assembler_control` | `assembler_control()` | Assembly loop: birth/death type, tolerances. |

Control field names follow plant's terminology (`birth_rate`/`offspring`, not
the older `seed_rain`).

## plant dependency and interface

- `.plant-interface-version` records which of plant's breaking changes this
  package has absorbed. plant's `NEWS.md` "Breaking changes" section has the
  old→new maps. `DESCRIPTION` pins plant by release tag in `Remotes:` and gives the same version as the `Imports` floor; between releases plant's version does not change across its develop commits, so compare `packageDescription("plant")$RemoteSha` to tell two such builds apart.
- Key migrated calls: `scm_base_control()`→`control()`; `build_schedule(p, ctrl)` + `attr(., "offspring_production")` → `run(p, control = ctrl, refine_schedule = TRUE)` then `res$scenario$p` / `res$offspring_production`; `run_scm(p, ctrl = ctrl)` → `run(p, control = ctrl)$solver`; `p$node_schedule_ode_times` (Parameters field) → `p$ode_times`.
- ⚠️ **`run()` replays any ODE schedule `p` carries** (plant#648; `use_ode_times` is gone). `p$ode_times` with `p$ode_step_sizes` and the soil's substep records (`p$ode_soil_input_slopes`, `p$ode_soil_substep_ends`) replays a recorded run exactly. Times alone let the controller sub-step, so they do not reproduce the run; sizes without the two records are refused by plant's `SCM` constructor, empty as the records are for FF16. To integrate freely, carry none of the four (`plant_clear_ode_schedule()`). The equilibrium runner clears the four before each `refine_schedule` run, and `model_support` carries the four for the resident-fitness replay. Keep them together, or resident fitness at equilibrium stops being 0.
- `run()` returns a `plant_run` (`res$scenario$p`, `res$offspring_production`, `res$net_reproduction_ratios`), with the live **SCM** at `res$solver` (`scm$run_mutant()`, `scm$keep_states`, `plant::stand_gradient(scm)`). ⚠️ On the SCM the fitness values are read off its patch, `scm$patch$net_reproduction_ratios`: `scm$net_reproduction_ratios` is gone and reads as `NULL` without an error.
- After future plant updates, run the `plant-update-interface` skill that ships
  in plant's `.claude/skills/` — it reads plant's NEWS and updates
  `.plant-interface-version`.
- ⚠️ **Do not pin odelia in `Remotes:`.** regnans calls odelia's R solver but does not compile against it, so it takes odelia from plant's `Remotes:`; the `Imports` floor is the only constraint it needs. A pin of its own has to equal plant's exactly (pak refuses two refs to one package, with a "dependency conflict" error that never names it), and every odelia bump in plant would break regnans' install until this file caught up (traitecoevo/plant#656).

## Test baseline

`devtools::test()` is green, with nothing skipped or warning. Tests run in
parallel (`Config/testthat/parallel: true`); the `test-plant-smoke*.R` files
dominate the wall-clock as they are the only ones that run the real SCM. The
`test-harness-*.R` and `test-singularity.R` files run no SCM and are fast.

A change should add passes and move nothing to FAIL.

Note: the testthat parallel workers may fail to find `plant` on startup in some
shells; run `TESTTHAT_PARALLEL=FALSE Rscript -e 'devtools::test()'` if so.

- `test-community.R` — covers the community interface: `trait_matrix`,
  `bounds`, `demographic_step_control`, `community_start/add/drop`,
  `length.community`, the `max_patch_lifetime` schedule regression, and
  integration tests for `community_demography` (empty + single resident,
  reference birth rate ≈ 0.06846) and `community_selection_gradient`.
- `test-support-fitness.R` — `positive_1d`, `bounds`/`check_bounds`/`check_point`, and `max_fitness` in one and two traits against the DD99 ESS and `community_viable_fitness` against a quadratic-bowl oracle (1-D on both scales, a tilted 2-D ellipse whose bounding box differs from its axis slices, clipping, nothing viable); the SCM case is in `test-plant-smoke.R`.
- `test-fitness-landscape.R` — `community_fitness_landscape`: the grid method (resident flagged, fitness ~0 at the equilibrium resident, auto-solves demography, rejects unknown methods) and the bayesopt method (samples equal the true fitness, the surrogate interpolates them, linear and log trait scales, the `bounds` argument, reproducible from a caller's seed; skipped without `mlr3mbo`/`DiceKriging`/`nloptr`).
- `test-assembler.R` — `assembler_control` defaults/validation,
  `mutational_vcv_proportion` (diagonal log-scale vcv), the maximum-fitness and
  stochastic assembly loops (`assembler_start`/`assembler_run`), and
  `tidy_assembly` output shape; an assembler saved before the evolution and refusal controls restored with their defaults.
- `helper-assembly.R` — shared `assembly_model_support(max_patch_lifetime
  = 30)` used by the integration tests.
- `test-singularity.R` — `community_solve_singularity` (1-D, 2-trait, every solver, trait scales, edge/validation branches; coalitions: the DD99 pair in closed form, the DD99 triple and GK98 pair from their closed-form gradients, a two-trait DD99 pair checking the trait-by-trait stacking, the asymmetric GM99 pair on a log scale against an independent coding of the model, a pair that cannot coexist reported lost) and `community_classify_singularity` (one resident and coalitions, speed-weighted convergence stability on unequal densities, protected coexistence against closed-form invasion fitness, a priority-effects pair classified unprotected, a resident left out tested against where the others settle rather than an infeasible equilibrium, an undetermined test reported `NA`, the warnings on a non-converged solve, on a point away from a singularity and on a near-merged coalition; a starting Jacobian handed to the solver, good or poor; a start merged by clamping refused), against the analytic oracles tabulated under **Singular strategies** below and in `helper-coalition.R`.
- `test-continuation.R` — `community_parameter_map()`, the parameter Jacobian against DD99 in closed form, `community_parameter_sensitivity()` against JJ12 (`dx*/dσ² = −a` through a caller-written map), DD99 (`dx*/dx0 = 1`, kernels `0`, the two-trait identity), the DD99 pair (`dd99_pair_root_gradient()` in `helper-coalition.R`, the closed form differentiated by hand) and the GM99 pair on a log scale; a singular Jacobian refused; continuation of JJ12 (predictor exact), DD99 through its branching-point-to-CSS change, the DD99 pair along `σ_K` and stopping where it merges, and the GM99 pair through its second branching. The SCM case (along `hmat`) is in `test-plant-smoke-singularity.R`.
- `test-demography-solvers.R` — all five equilibrium solvers on DD99, plus the
  genuine fixed-point tests and the `equilibrium_hybrid` extinct-species
  accept/reject branches built on `helper-harness-map.R`, and the rounds on a
  frozen discretisation against `harness_map_adaptive()`, whose replayed map
  is off by the distance from its discretisation, so a solve accepted without
  the refined check stops at the wrong root.
- `helper-harness-map.R` — a test-only harness whose demography runner is an
  arbitrary map `n -> map(n)` with a real, tunably-slow fixed point, which is
  what tests the root finders. (The shipped toy harnesses default to the
  `"model"` solver — their own equilibrium — but their demography runner
  is the model's one-generation map, so any other solver genuinely iterates on
  them — `test-demography-model-solver.R`.)
- `test-pip.R` — `community_pip()` against the closed-form DD99 zero contours
  (`y2(x) = (x(σ_K² + σ_C²) − 2x0σ_C²)/(σ_K² − σ_C²)`), the near-diagonal
  root at a resident beside the singular strategy, refinement landing only at
  contour exits and the singular strategy, seeding strategies agreeing on an
  iterated GM99 while costing fewer evaluations, `pip_mutual()`,
  `community_tep()` mirror symmetry, the plots, and multicore and multisession
  runs matching the sequential surface.
- `test-parallel.R` — the parallel map: the routed paths' values pinned to 1e-12 (resident Jacobian, singularity solve, classification, parameter Jacobian, branch rate, on DD99 with the Newton equilibrium solver, where each solve starts matters); two-worker plans being separate processes running the source under test; the caller's RNG untouched by a plan and draws on workers reproducible and plan-independent; the external-pointer refusal under multisession and not under multicore; every routed path, a stochastic canonical run included, bit-identical with identical solve counts under multicore and multisession, with the model's own equilibrium and with an iterated one; refusals and failed solves under a plan, the finished solves counted.
- `helper-parallel.R` — `with_two_workers(type, code)`: a two-worker `multicore` plan, or a two-process cluster (what `multisession` builds) whose workers `load_all()` this source tree, since a fresh process would otherwise load the installed regnans; it asserts the map sees both workers, so a test cannot pass by falling back to `lapply()`.
- `test-community-plots.R` — `community_plot_fitness_landscape` and `plot_community` (one and two traits, log and linear scales, step selection), forcing `ggplot_build()` so the aesthetics are actually evaluated and checking each plotted point against the residents.
- `test-derivatives.R` — `derivative_control`, the dispatch functions in
  `R/derivatives.R` against the DD99 slope/curvature oracles, model-supplied vs
  finite-difference sources, `harness_fd`, `harness_provides`.
  Finite differences across iterated equilibria (Newton and fixed-point, default `equilibrium_eps`): each stencil point solved to the cube of the relative step, never looser than `equilibrium_eps`; the resident Jacobian and the densities' Jacobian against the DD99 and GM99 closed forms (`helper-coalition.R`) to the stencil's truncation error, the parameter Jacobian against DD99's, and the warning when a point stops short of its tolerance.
- `test-derivatives-contract.R` — `harness_check_derivatives` over every shipped
  harness that advertises a derivative, plus a deliberately wrong provider.
- `test-canonical.R` — the canonical equation on JJ12 (CSS, rate scaling,
  explicit and RODAS steppers agree), DD99 (stable when σ_C > σ_K; branching at x0 into
  mirror-image daughters when σ_C < σ_K, polished rather than integrated to the
  coalition), GK98 (the dimorphic coalition the trait-evolution plot shows).
  The right-hand side's Jacobian against closed-form speeds (DD99 on a linear scale with and without the density weight, GM99 on a log scale), asked for by RODAS and not by the explicit pairs; two residents too close to tell apart merge.
- `test-boundary.R` — `boundary_control()`, `community_label()` on GK98 (one, two or three species as the patches move apart, residents at the closed-form pair and triple, by Newton and by the canonical equation; capped; unresolved on a Garden of Eden, whose dynamics the fallback integrates), DD99 (one species above the diagonal, `edge` below, a first immigrant into the empty community exempt), bounds not finite on the trait scale refused (and no edge on an unbounded trait), `boundary_design()`, `boundary_scout()` (the DD99 plane by the diagonal, the one-parameter case, a design's columns matched to the map's by name, input validation and a failing point named, bit-identical in answer and cost under multicore and multisession), `boundary_bisect()` (DD99's diagonal to 1e-6; GK98's pitchfork and transversal boundaries against their closed forms, with the offset `fitness_tol` predicts; an unresolved bracket left unrefined; bit-identical under both plans) `boundary_sweep()` (the bistable band `|q| < 1/3` of a two-peaked Lotka–Volterra model flagged exactly; none on GK98; an unresolved route leaving the flag `NA`; every route searching the box a narrowing harness gives the cold label) and `community_solve_boundary()` (GK98's 2→3 point from a bisected seed to 1e-9 in two iterations; every Jacobian column against a finer difference of the residual, invasion and branching; the branching type on DD99's and GK98's pitchforks; labels 1e-3 either side; a marginal mutant at a resident refused; merged residents outside the residual's domain and a start there refused; a minimum warned; bit-identical under both plans). Oracles in `helper-boundary.R`.
- `test-boundary-branch.R` — continuation: DD99's branching locus through a map that makes it the unit circle (closure, radius to 1e-8, Hermite to 1e-6, labels either side), GK98's 2→3 boundary against `c2(κ)` to its `separation` event at the closed form, the switch to the 1→2 locus against `√((2+κ)/2)` and its `other_peak` event where the pitchfork turns subcritical, an event beyond the box not recorded, the other-peak search keeping every neighbourhood's edges, the rectangular Jacobian's columns against a finer difference, tangent rejection, bit-identical under both plans, a failed verification warned, the switch for each kind of event, validation. Oracles in `helper-boundary.R`.
- `test-plant-smoke-boundary.R` — the label on the SCM's lma community (reference-free: the resident singular, the status agreeing with the classification), a two-point `hmat` scout identical under multisession, and the square Newton solve for the lma boundary along `hmat` from a bracketed seed, through plant's mutant gradient (held inside the bracket, every residual to 1e-3, the labels 2% either side two species and one).
- `test-plant-smoke-singularity.R` — the SCM anchor for the above: the resident Jacobian's stencil on its centre's discretisation (one sign and size at two steps), plant's own mutant gradient against the finite difference and the contract check, the
  alternative equilibrium solvers agreeing with the iteration, and the N-D
  solver plus classifier running on the real model (under multicore and
  multisession plans too: the same Jacobian, cost and verdict bit for bit; a
  solved community holding the SCM's pointer, the community without its solve
  holding none). Deliberately
  **reference-free** (internal consistency, not pinned trait values) so it
  survives changes to the plant parameterisation; the pinned references stay in
  `test-plant-smoke.R`.

## Known issues / TODO

What is *planned* — every method, its status, what regnans needs from plant, and
the order of work — lives in **[`ROADMAP.md`](ROADMAP.md)**; keep that the single
source of truth and list only live defects here.

- `plant_community_check_for_inviable_strategies` still has a TODO to drop its
  direct plant dependency and reuse the community fitness functions.
- **A plant resident at very low density is integrated on a node schedule that
  refinement does not reach** (found 2026-12-23, FF16, two residents). After the
  schedule is rebuilt from its defaults (a birth rate that jumps by more than
  `equilibrium_large_birth_rate_change`, or the canonicalising pass), a resident
  at a birth rate of 1e-3 to about 1 grew 15% an iteration where its invasion
  fitness from the community's fitness function is -0.039, and only declined
  again once it had become commoner. So the one-step growth of a rare resident
  is not its invasion fitness, the equilibrium density of a rare coexisting
  species depends on the route (7.3 before the rebuild, 11.6 after, in one
  pair), and at such an equilibrium the rare resident's own fitness is not zero
  (+0.004 there). The exclusion test (`equilibrium_exclusion_check`) asks the
  fitness function and returns an exact zero, so it is not exposed to this; a
  rare species that persists is. The cause is in how plant refines a schedule
  for a species that contributes little, and is not addressed here.
- **Richardson extrapolation was wrong beyond two levels until 2026-12-23**: the
  Hessian and the Jacobians used the factor 4 at every level. Fixed in
  `util_richardson()`; results at the default levels (2, 1, 1) never depended
  on it.
- **`test-parallel.R` errors when the suite is run serially through
  `devtools::test()`** (`TESTTHAT_PARALLEL=false`): its multisession workers
  stop with "cycles in parent chains are not allowed". It passes in testthat's
  parallel mode, which is how `devtools::test()` runs by default. Seen
  2026-12-23, before and after that day's changes; not investigated.
- `equilibrium_extinct_birth_rate` (`demographic_step_control()`, default `1e-3`)
  is an **absolute** birth rate, and it now decides who counts as extinct in
  `equilibrium_hybrid` as well as in the inviable-strategy check. Its meaning
  depends entirely on the model's units, so it needs re-tuning when the plant
  parameterisation changes the scale of equilibrium birth rates.

## Singular strategies: solving and classifying (`R/singularity.R`)

Two dimension-agnostic functions; both go through the harness connectors only, so they run on the toy harnesses exactly as on the plant SCM.

- **`community_solve_singularity(community, x0, bounds, solver, ...)`** — root-find on the selection gradients of the residents in `x0` (by default the community's own; a matrix with one row per resident, while a bare vector is always one resident, one value per trait, so the same call cannot mean a coalition in a one-trait model and a single resident in a two-trait one), jointly, the equilibrium re-solved at each evaluation: one resident is a singular strategy, several a singular coalition (#53). `nleqslv` (default) or the package's `newton` via `util_nlsolve`, both taking the Jacobian from `community_selection_gradient_jacobian()`'s machinery (or, for the first request, a nearby point's passed as `jacobian =`, as continuation does); `dfsane`; or `"bracket"` (`uniroot` between the bounds, one resident with one trait; needs a sign change but cannot then miss the root). Searches on the community's trait scale (for `"log"` traits the residual is the gradient w.r.t. `log(x)`, far better conditioned). Returns the community *at* the root, with `attr(., "singularity")` and the equilibrium solves in `attr(., "evaluations")`. Candidates are clamped to `bounds`; landing on a bound (or, for the bracket, no sign change) warns, or errors with `edge_ok = FALSE`. Residents closer than the resident Jacobian's finite-difference step have merged: the residual is non-finite there (no solve), and a coalition that ends merged or with a resident at zero density is reported lost (warning, `converged = FALSE`).
- **`community_solve_singularity(frozen_rounds = )`** solves in rounds on a model that re-chooses its discretisation at every solve (plant): each round freezes the discretisation of an ordinary solve at its starting point (`singularity_solve_frozen()`) and runs the root-find on it. Converged means a round's root is within `frozen_tol` of the point its discretisation was read at, which is convergence on one discretisation: read `attr(., "rounds")` and report the spread. The community returned is thawed (`community_thaw_discretisation()`).
- **`community_walk(community, x0, scale, ...)`** (`R/walk.R`) — residents replaced by their best invading neighbour that is not invaded back, for a model whose invasion fitness steps at the resident's own strategy, where there is no gradient to solve on. One function for one resident or several. Its end is local and about one start; `attr(., "ended_by")` names it and only `"nothing invades"` counts as converged. With several residents it turns on `equilibrium_common_schedule`.
- **`community_classify_singularity(community, ...)`** — the second-order
  conditions, covering 1-D and N-D and any number of residents with one code
  path (a 1-D result is just 1x1 matrices; for a coalition `hessian` is a list
  with one matrix per resident, `resident_evolutionarily_stable` says which
  residents are at a fitness maximum, and `jacobian` is `mk × mk`). Returns a
  `singularity_classification` object:
  - `hessian` — curvature of invasion fitness in the *mutant* direction, with
    the resident held fixed. Negative definite = ESS. Computed by
    `util_hessian()` in one vectorised call to `fitness_function`
    (`1 + 4k^2` mutant evaluations, cheap).
  - `jacobian` — derivative of the selection gradients w.r.t. the *residents*. Convergence stability is decided on `diag(speeds) J` (`jacobian_weighted_eigen`): for a coalition the residents evolve at different speeds, by default their equilibrium densities as in the canonical equation (`speeds = "density"`, or `"equal"`, or a vector), and a coalition stable at equal speeds can be unstable at the speeds its densities give; for one resident the speed only rescales `J`. A negative definite symmetric part = *strong* convergence stability (any mutational covariance, any speeds). Computed by `util_jacobian()`, `2mk` full equilibrium solves — this dominates the cost. `community_selection_gradient_jacobian()` errors when two residents are within the finite-difference step of each other (the stencil cannot tell them apart).
  - `protected_coexistence` (coalitions): each resident, made rare, invades the community the others settle at without it (`invasion_fitness`, threshold `invasion_tol`), `m` more equilibrium solves; without it the classification is `unprotected`. For two Lotka–Volterra residents this is exactly the stability of their equilibrium (priority effects give positive densities at an unstable one); for three or more it is *stronger* than stability, since a stable coalition can have a resident that, once lost, stays lost. Where the others settle is their equilibrium with any non-positive density removed and the rest re-solved (`community_invasion_when_rare()`): a model's own equilibrium can be infeasible once a resident is left out, and invasion fitness against negative densities can have either sign. A failed solve, or a removed resident that could invade back, makes the test undetermined: `NA`, a warning, and the verdict falls to the second-order conditions. `canonical_branch_rate()` uses the same helper for its invade-back test.
  - the four-way `classification`: CSS / branching point / repeller / Garden of Eden, plus `degenerate` when an eigenvalue is within `tol` of zero and `unprotected` as above. A community marked as not converged (by the singularity or the equilibrium solve) is classified with a warning, and so is one whose residents a Newton step on the gradients would move by more than 1e-3 of the bounds' width (`newton_reach`): the classifier does not otherwise check that it was handed a singularity. A coalition with two residents within 1e-3 of the bounds' width of each other also warns: at a pitchfork it shrinks to a point and passes as a root with any verdict.
  - the full eigen-decompositions and, where the point is invadable,
    `branching_direction` — the leading Hessian eigenvector, i.e. the direction
    in trait space the population splits along. In a multi-trait problem that
    direction *is* the result, so it is returned, not just the verdict.

Analytic oracles used in `test-singularity.R` (all reproduced to 1e-4):

| model | Hessian | Jacobian | verdict |
|---|---|---|---|
| DD99 | `r(1/σ_C² − 1/σ_K²)` | `−r/σ_K²` | branching iff `σ_C < σ_K` |
| GK98 (symmetric 3-patch) | `−1/σ² + 2d²/(3σ⁴)` | `−1/σ²` | branching iff `d/σ > √(3/2)` |
| JJ12 | `< 0` | `< 0` | CSS at `x* = x_opt − aσ²` |
| `harness_dd99_nd` | `diag(r(1/σ_C,d² − 1/σ_K,d²))` | `diag(−r/σ_K,d²)` | branches along the narrow-kernel axis |

The two-trait DD99 case is the one that matters for multi-trait work: with
`σ_C = (0.4, 1.5)`, `σ_K = (1, 1)` the Hessian is `diag(5.25, −0.556)` and the
branching direction is `(1, 0)` — the classifier picks out *which* trait
disruptive selection acts on.

## Model harnesses: plant vs fast toy models (#33)

Running the full `plant` SCM for every fitness/equilibrium evaluation is slow and
has no closed-form answer to validate algorithms against. The pipeline is
**model-agnostic**: a community carries a `harness` (`community$harness`) that
wires it to a backend. The pipeline only ever calls six connectors (defined in
`R/harness.R`), each forwarding to the harness's own implementation:

| connector | builds |
|---|---|
| `community_parameters()` | model parameters |
| `community_make_demography_runner()` | closure `birth_rates -> offspring` |
| `community_demography_runner_cleanup()` | writes equilibrium state back |
| `community_viable_bounds()` | viable trait region (empty community) |
| `community_check_for_inviable_strategies()` | residents to drop |
| `community_update_fitness_function()` | the invasion-fitness closure |

`harness_plant(model, version)` (the default) forwards these to the existing
`plant_community_*` code, so callers passing only `model_support` are unchanged.
It is identified by the plant physiological model (`FF16`, the current default,
or `TF24`) and the plant package `version` — a hook for supporting different
plant models/interfaces side by side. (The plant `Parameters` themselves still
come from `community_start(model_support = ...)`; `model`/`version` are recorded
metadata for now.)

`harness_explicit(fitness, equilibrium, ...)` implements all six connectors
generically from two primitives — a vectorised **invasion-fitness** function and
an **equilibrium solve** — plus optional `fitness_gradient` / `fitness_hessian`
primitives that make the harness advertise those derivatives (`h$provides`;
every shipped model supplies them, closed form in C++ — GM99's from the same
Poisson odometer pass as its fitness). `community_start()` passes
every harness through `harness_fd()`, which fills any missing derivative with
finite differences, so a model never has to provide them to work;
`harness_check_derivatives()` is the contract that what it does provide agrees
with a finite difference of its own fitness. Each backed by C++ in its own file under `src/`
(`DD99.cpp`, `GK98.cpp`, `GM99.cpp`, `JJ12.cpp`; the package's first C++, Rcpp via
`LinkingTo`, `@useDynLib` in `R/zzz.R`, `src/Makevars` C++17). "Explicit" is about
the mechanism (fitness/equilibrium computed directly, not via the SCM), **not** a
claim that every quantity is closed-form. For these backends `community$birth_rate`
holds resident **abundance/density**, not a plant offspring rate. Four models
ship (named by author/year), each with test oracles: The harness also keeps `rebuild(pars)`, the same model at other parameter values: `pars` are closed into the primitives when the harness is built, so editing `h$pars` afterwards does nothing (`community_parameter_map()` uses it).

- **`harness_dd99()`** — Dieckmann & Doebeli 1999 Gaussian competition. `x* = x0`;
  branches iff `σ_C < σ_K`, else ESS. (fitness is a per-capita rate, ~0 at resident)
- **`harness_gk98()`** — Geritz, Kisdi, Meszéna & Metz 1998 soft-selection
  (Levene) model. `x* =` capacity-weighted mean optimum (0 for the symmetric
  3-patch default); branches iff `d/σ > √(3/2) ≈ 1.2247`.
- **`harness_gm99()`** — Geritz, van der Meijden & Metz 1999 seed-size safe-site
  model (Poisson sites, size-asymmetric seedling competition; the model in
  Daniel's MATLAB at
  `OneDrive/.../Offspring-SmithFretwellReview/models/Geritz/`). Only `α·R` and
  `β·R` matter; no closed-form `x*` (numerical) and fitness is a Poisson series;
  size-asymmetric competition drives branching — Fig. 5: `αR=4.5` gives a CSS,
  `αR=7` branches at `βR=15`. Strong oracle: equilibrium invariant `W_m(m)=1`.
  **Distinct from `harness_gk98`** (1998 soft-selection).
- **`harness_jj12()`** — Johansson & Jonzén 2012 migratory-bird arrival time
  (simplified analytic form of Brännström et al. 2013 §4). CSS, no branching;
  closed form `x* = x_opt − a·σ²`. The benchmark for testing numerical
  gradient/singularity solvers vs. an exact answer.

(fitness returns a log ratio for jj12/gk98/gm99; a per-capita rate for dd99 —
both ~0 at the resident.) Tests live in
`tests/testthat/test-harness-{dd99,gk98,gm99,jj12}.R`; they assert each singular
strategy is recovered by `community_solve_singularity` and that the
invasion-fitness curvature flips sign at the ESS/branching boundary.

### Mixtures, trait scale, and multi-trait models

DD99/GK98/GM99 handle **mixtures**, so the full assembler runs on them, not just
PIPs (`test-assembly.R`): DD99 packs a limiting-similarity community, GK98 (seeded
— soft selection has no empty habitat to colonise) branches to a dimorphism, GM99
assembles a seed-size polymorphism (slowest — its multi-resident fitness is a
multi-dim Poisson sum).

- **`community_start(trait_scale = "log"/"linear")`** (`community_trait_transform()`)
  controls how trait space is spaced/searched during assembly. `"log"` (default)
  suits strictly-positive traits (plant, GM99 seed size); `"linear"` suits traits
  centred at 0 (DD99, GK98). Used by the fitness-landscape grid, the
  nearest-resident distance in births/`should_move`, and every maximisation (`maximize_scaled()`).
- **`harness_dd99_nd()`** is the multi-trait DD99 (cf. Ito & Dieckmann 2007;
  product-Gaussian kernels). The explicit harness is dimension-aware
  (`explicit_resident_traits()`: vector for 1-trait models, the trait matrix for
  nD). `assembler_run()` works in nD warning-free and assembles ~27 species
  across a 2D trait plane. The nD path was hardened (part of #9):
  `assembler_append_history()` skips the 1D fitness-landscape grid for nD, where `find_max_fitness()` searches from each resident and the centre instead (a coarse Nelder–Mead that steps off a resident sitting at a singular point, polished by L-BFGS-B).

## Independent review of every PR

**When you open a PR, commission one independent review before telling the user it is ready.** Don't ask first; it is part of opening the PR. Commission another after a push that changes the PR's substance (a design revision, a new code path), not after a typo fix. Skip it only for a PR that changes nothing but a version or a typo, and say that you skipped it.

**Reviewer:** Gemini through `/delegate-agy` (`gemini-4-argon-high`, never `flash`, which has invented quoted code) when its quota allows and the skill's data gate passes. Otherwise use a fresh-context Claude subagent (Agent tool, `general-purpose`, in the background). The brief is the same either way.

**Set-up:**

- Make a detached worktree of the PR head in your scratchpad: `git worktree add --detach <scratchpad>/rev-<PR> <branch>`. That way the review cannot touch your branch.
- Give the reviewer a scratch directory of its own for builds and scripts.
- Run it in the background and carry on. Don't also do the review yourself.

**The brief** is the template below. Give the reviewer the code and the PR's claim, not your reasoning or conclusions. Tell it to form its view before reading the PR's first comment, which is your account. It is read-only: no edits, commits, pushes or GitHub comments.

**When it reports:**

1. **Verify every finding against the code before acting.** Read the cited lines, or reproduce the claim. Quotes, line numbers and counts are claims, not facts. Run any numerical claim. For "this test would catch X", show the test fails on the old code.
2. **Fix what holds, on the same branch.** Re-run whatever the fix could affect: goldens, object identity, test suites.
3. **Post one PR comment** with:
   - what the reviewer checked and found clean;
   - each finding you fixed, with the commit;
   - each finding you rejected, and why;
   - any correction to your own earlier comments. Correct the record there, never in a commit message.
4. **Tell the user in plain words:** how many findings, what changed, what you rejected, and anything that needs their decision. A finding that is really a decision about scope, API or modelling goes to the user as an open question, not into a quiet fix.

### Reviewer brief (fill the <…>)

```
You are an independent reviewer of a pull request to <repo>, <one line on what it is>.
Find what is wrong, missing or unclear; do not assume it is right.

Where: a detached worktree of the PR head at <path>. The PR is <url>; review
`git diff <base>...HEAD`. Read the PR body, and form your own view before reading
its first comment, which is the author's account. Do NOT modify files, commit,
push, or comment on GitHub. Scratch files and builds go under <scratch dir>.
<Environment: GIT_CONFIG_GLOBAL=/dev/null; how to build and test; library paths;
how to read sibling repos read-only, e.g. `git -C <repo> show origin/<branch>:<path>`.>

What it claims: <2–4 sentences: what changes, what must NOT change (e.g. "no
number moves", "goldens bit-identical", "objects identical"), the issue it closes>.

Read first: <the repo's CLAUDE.md and the sections that bind this change, the
PLAN.md items, the hazards, the files touched>.
```

## Issue & project-board conventions

Development across `plant`, `regnans`, and `overstorey` is tracked on a
shared [project board](https://github.com/orgs/traitecoevo/projects/5). New issues
are auto-added to the board with **no Status** — that's the triage queue. A maintainer
sets Status (e.g. Backlog) during triage, so you don't need to set it yourself.

When opening an issue (including whenever the user asks you to create one), always:

- **Set exactly one type label.** Only three labels exist in these repos — do not
  invent new ones:
  - `bug` — an existing feature not functioning as intended
  - `task` — a discrete task needed for a feature (the default for normal work)
  - `epic` — a new feature or capability, usually an umbrella over several tasks
- **Prefix the title with a theme tag** in square brackets so the board sorts
  cleanly. Assembly work is usually `[evol assembly]`; reuse another existing
  theme where it fits, or fall back to `[other]`:

  | Tag | Scope |
  |---|---|
  | `[evol assembly]` | Evolutionary assembly linking plant to regnans |
  | `[TF24 hydraulics]` | Hydraulics component of the TF24 strategy |
  | `[TF24 allometry]` | Flexible allometry for the TF24 model |
  | `[TF24 nsc]` | Non-structural carbohydrate storage in TF24 |
  | `[acclimation]` | Acclimation of leaf and other traits |
  | `[simplify interface]` | Consistent interface to the plant & regnans models |
  | `[Env drivers]` | Driving the model with environmental drivers |
  | `[speed]` | Performance — making the model run faster |
  | `[patch variations]` | Multiple patch setups (multi-patch, stochastic metapopulation, continuous patch) |
  | `[forecasting]` | Enabling forecasting with the plant model |
  | `[documentation]` | Documenting model capabilities (any of the three repos) |
  | `[other]` | Anything not covered above |

  A title may carry more than one tag when it genuinely spans themes.

Create issues with `gh issue create -R traitecoevo/regnans
--title "[evol assembly] …" --label task` (swap in `bug`/`epic` as appropriate).


## Writing in this guide

This file is read in full at the start of every agent session, as current
instructions, by a reader who was not in your session and cannot tell which
parts are out of date. When you change it:

- Write what is true now, in the present tense. If something here turns out to
  be wrong, replace it; the story of how you found out belongs in the PR.
- Give each rule its reason, in plain case. A reason persuades where capitals
  and warning signs do not.
- Point to where a value lives (`DESCRIPTION`, a header, a Makefile target)
  rather than copying the value, and leave out anything a fresh clone cannot
  resolve, such as local paths or notes from one session.
- Write in complete sentences that say what happens and what it causes, using
  names that already exist in the code.

## Plant family

`regnans` is part of the **plant family** in the [`traitecoevo`](https://github.com/traitecoevo)
org — a hub-and-spoke set of packages built around the
[`plant`](https://github.com/traitecoevo/plant) size- and trait-structured forest model.

- **Docs hub** — family user guides & theory: <https://traitecoevo.github.io/overstorey/>
- **Cross-package orientation** — how the family fits together (who depends on whom,
  source-of-truth rules, cross-repo gotchas) lives in
  [`plant-meta`](https://github.com/traitecoevo/plant-meta); start with its
  [`AGENTS.md`](https://github.com/traitecoevo/plant-meta/blob/main/AGENTS.md). Keep
  family-wide concerns there, not here.
- **Issues & board** — follow the
  [issue guide](https://github.com/traitecoevo/plant-meta/blob/main/governance/issue-guide.md);
  work is tracked on [board #5](https://github.com/orgs/traitecoevo/projects/5) (new issues
  auto-add with no Status = the triage queue). Labels: `bug` / `task` / `epic` plus `blocked`,
  `needs-info`, `cross-package`, `breaking`, `question`.
- **Commit messages** — the repo squash-merges, so a PR's title and body are copied verbatim into
  permanent history. Keep them short and durable, and put the working detail (measurements,
  alternatives rejected, what you tried first) in the first PR comment instead — see
  [`commit-messages.md`](https://github.com/traitecoevo/plant-meta/blob/main/governance/commit-messages.md).
