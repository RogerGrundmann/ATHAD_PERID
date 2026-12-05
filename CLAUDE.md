# ATHAD_PERID — the atmosphere a peridotitic magma ocean left behind

An atmospheric general-circulation model of the Hadean epoch that follows
[ATHAD_COND](../ATHAD_COND): the magma ocean has solidified, the steam has long since rained
out, and the volatiles a **peridotitic** (ultramafic, mantle-composition) melt outgassed have
cooled into a **CO₂-dominated atmosphere of 5–20 bar over a 20–150 °C ocean**. Nominal run
point: **12.5 bar / 358.15 K (85 °C)**, the midpoint of both ranges.

**"Peridotitic" names where the volatiles came from, not the present surface.** The melt is
gone; what this model carries is its outgassed inventory, cooled. So the thermodynamic regime
is ATHAD_COND's — subcritical water, a liquid sea, condensation live from the surface up — and
NOT ATHAD's supercritical column. The fork is cut from ATHAD_COND for that reason and keeps its
invariants rather than inverting them.

**Forked from `ATHAD_COND` @ `3f0b05d` (2026-08-20), carrying its full history** — 63 commits
reaching back to ATHAD's own fork-from-ATOM commit — so fixes cherry-pick in every direction
(`git remote cond` and `git remote athad` point at the two sibling working copies). ATHAD_COND
came from `ATHAD` @ `29ca2f9`, ATHAD from `ATOM_Precipitation` @ `1e3f319`. There is no
paleogeography and no time-slice series — ATHAD_PERID is one epoch. There is an **ocean**, but
as a boundary condition only: no prognostic hydrosphere.

**Where it differs from ATHAD_COND:** the same physics at a fifth of the pressure and 155 K
colder, with a genuinely CO₂-dominated composition — 74 mole-% CO₂ against COND's 35 %, and
water down from 56 mole-% to 4.6 %. The sea still sets the surface humidity, but a much drier
atmosphere sits on it, and that difference is why several of ATHAD_COND's measured nulls
(the surface albedo especially) must be re-measured here rather than assumed.

**EVERYTHING IN THIS FILE BELOW THE COMPOSITION SECTION IS INHERITED FROM ATHAD_COND AND WAS
MEASURED ON IT** — a 60 bar / 513 K world — unless it says otherwise. The code is shared and
the reasoning travels; the numbers do not.

## `ATM_RK_TRUE` -- a true RK4 (ported from ATHAD 0144e06, 2026-12-05), DEFAULT 1 (=0 restores)

The user's instruction ("port the true RK4 to ATHAD_COND and ATHAD_PERID", then "make it default in all three"). The shipped RK4 in
`RungeKutta_Atm_Turb.cpp` runs all four stages on one cell and writes in place, so stages 2-4 read neighbours already at n+1 or still
at n; in ATHAD that broke the N-S symmetry (the RK4 step of iteration 1 alone: u 1.4e-05 of its max; reversing the j sweep with
`ATM_RK_JREV=1` flipped its sign) and, under `collapse(2)` over (i,j), was a race (thread-count and run-to-run dependence). This
tree's file was the same code. `ATM_RK_TRUE=1` evaluates each stage's RHS for all interior cells from one state, then updates (same
base, entry state and clamps; 11 accumulators, ~0.24 GB at im = 41). Here also the SO2 / NH3 tracers of `ATM_TRACE_PROG` (13 fields when on). **Every number in this file from before 2026-12-05
belongs to the in-place RK4**, reachable with `ATM_RK_TRUE=0`. Checks (`python/rktrue_2026-12-05`, 2 it from scratch, every writer
at 2): the port with the switch unset against the HEAD before it, with the switch on at 4 against 8 threads, and with `ATM_TRACE_PROG=1` (run.sh); the flip, `ATM_RK_TRUE=0` against the HEAD before and the new default against the switch on (flip.sh) -- results in the commit message. Details and the ATHAD measurements: ATHAD's CLAUDE.md, same heading.

## Build, run, test

```bash
make perid                                      # -> cli/perid
make test                                       # IAPWS + column self-tests, run these first
cd python && OMP_NUM_THREADS=8 ../cli/perid config_perid.xml
```

**`atom_log.txt` is reserved by the model — never redirect a run into it.**
`lib/Utils.cpp:45` opens `atom_log.txt` in the run directory with `std::ofstream::out`,
which truncates it. A shell redirect to the same name loses the whole console output when
the model's handle closes; a 100-iteration run's printouts were destroyed this way. Use any
other filename.

Output lands in `python/output_Hadean_peridotite/` — the ATOM line's convention
(`output_<name>/`, underscore, relative to the run directory; the giant-planet
siblings hyphenate instead).

`make` regenerates the parameter bindings from `param.py` first. The generated files
(`atmosphere/*.inc`, `python/atmosphere_pxd.pxi`, `python/pyperid.pyx`,
`cli/config_perid.xml`, `python/config_perid.xml`) are **tracked on purpose**, so a
`param.py` change shows its full effect in the diff. Regenerate and commit them together.

Removing a parameter from `param.py` deletes a C++ member, so it must be removed
together with its uses or the build breaks.

## Atmospheric composition

Mole fractions are the input; the model works in mass fractions. **The configured mole fractions
are the SEA-SURFACE values.** Stated inputs: p = 5–20 bar, T = 20–150 °C, CO₂ 60–80 %,
N₂ 10–20 %, and SO₂, CH₄, NH₃, CO, H₂ each ~1 % by mole.

| Species | Mole frac. | Mass frac. |
|---|---|---|
| H₂O | 0.0463 | 0.021235 |
| CO₂ | 0.7417 | 0.831045 |
| N₂ | 0.1590 | — |
| SO₂ / CH₄ / NH₃ / CO / H₂ | 0.0106 each | — |
| background (N₂ + the five traces) | 0.2120 | 0.147719 |

- **M_mean = 39.278 g/mol**, **R_mix = 211.68 J/(kg·K)**
- **Background** (everything but H₂O and CO₂): M_bg = 27.369 g/mol, **R_bg = 303.79 J/(kg·K)**.
  This is what the `R_Air` parameter means — it is not air. `M_nonwater` = 40.311 g/mol is the
  different number that matters for saturation.
- **p_surf = 12.5 bar**, **T_surf = 358.15 K** (prescribed), **ρ_surf = 16.49 kg/m³**
- cp = 947.9, cv = 736.2 J/(kg·K); **scale height 7.73 km**, dry lapse **10.35 K/km**

**`x_H₂O` is not an input.** It is `p_sat(358.15 K)/p_0` = 0.5787/12.5 = 0.0463, set by the sea.
CO₂, N₂ and the five traces fill the remaining 95.37 % in the stated dry ratio
70 : 15 : 1 : 1 : 1 : 1 : 1, with CO₂ absorbing the rounding so the eight sum to 1.0000000000.
Verified: `q_sat` at the sea = 0.021233 against `q_H₂O` = 0.021235, so **the surface is saturated
by construction**; water boils at 462.96 K, leaving the sea 105 K below boiling.

**The five traces are ~1 % each and are NOT the inherited values.** The fork initially carried
ATHAD_COND's CH₄/NH₃/H₂/CO at 1.4 % simply because they came with the clone, which left the mole
fractions summing to **1.056** and `M_bg` 13 % adrift until the startup guard refused to run.
By mass the background is N₂ 0.768, SO₂ 0.117, CO 0.051, NH₃ 0.031, CH₄ 0.029, H₂ 0.004, so
**Σf_i·κ_i = 6.39e-04, 639× the lumped `kappa_bg`** — item 60's per-species split doing its work
on a third composition.

**The cold-trap floor is derived from this column, not inherited**: `c_h2o_dry_top` = 1.3e-05
since 2026-11-30 (a set-up floor only), just below `q_sat` where the driest column (the pole, 1.036 bar) reaches
`t_skin` = 221.08 K; see "The cold start" below. It was 7.59e-04 (262.91 K), before that 4.06e-04 (254.0 K).
ATHAD_COND's 0.00452 is far wetter than this column can hold.

Only **H₂O (`c`) and CO₂ (`co2`) are prognostic**, both as mass fractions. The rest is a fixed
well-mixed background entering `R_mix`, `cp_mix` and the opacity.

## Where the physics lives

| File | What it owns |
|---|---|
| `MixtureAtm.h` | Composition → mass fractions, `R_of`, `cp_of` (Shomate), `M_of`, `M_nonwater`, water's critical point |
| `SaturationH2O.h` | IAPWS saturation + sublimation, Watson `latentHeat`, exact `saturationMassFraction`, `dewPoint`, `satDerivFactor`, exact `dqSatdT`, **`moistLapse`** |
| `MultiLayerRadiation.h` | Grey optical depth from column mass with pressure broadening; surface energy balance |
| `ThermoAtm.h` | The column integration (`densities`), the sea saturation boundary (`waterVapourEvaporation`), diagnostics |
| `test/saturation_selftest.cpp` | IAPWS reference points |
| `test/cond_column_selftest.cpp` | The ATHAD_COND regime: both mixtures, the config's own arithmetic, the moist lapse (with an Earth control) |

## Four invariants — do not silently break these

1. **There is no topography, and the planet is hemispherically symmetric.** `h ≡ 0`,
   `i_topography ≡ 0`, `is_land()` false everywhere — now a global *ocean*, the same
   statement in code. `LandOceanFraction()` throws if a land point appears. Any
   north–south asymmetry is a defect: symmetric surface parabola, mirrored insolation, no
   obliquity, no seasons.

2. **Water is subcritical everywhere and condensation is LIVE.** *This is ATHAD's
   invariant 2, inverted, and it is why this fork exists.* Every path ATHAD made a genuine
   no-op is a path that now runs. Here the sea is at **358.15 K and 12.5 bar**, water boils
   at **462.96 K**, so the surface is 105 K below boiling — a wider margin than
   ATHAD_COND's 35 K, and the critical point (647.096 K / 220.64 bar) is far away in both
   coordinates. What carries over is which formulas are allowed: **never Magnus**
   (calibrated to ~320 K) and **never the dilute `q_sat = ep·E/(p−E)`**. The dilute form is
   *less* wrong here than in ATHAD_COND — water is 4.6 mole-% at the sea rather than 56 % —
   which makes it more dangerous, not less: it now looks right in the printouts almost
   everywhere. Use the exact mass-fraction form, as the rest of the tree does.

3. **Radiation runs in mode 2** (direct σT⁴). Modes 0/1/3/4/5 lean on the Scotese snapshot
   or the 280 ppm CO₂ reference; neither exists in a 74 mole-% CO₂ Hadean atmosphere.
   Radiation must *set* the profile rather than be handed one — **and it does not yet**:
   `densities()` re-imposes the adiabat every iteration, and the OLR currently equals
   `σT_lid⁴` exactly (README item 6).

4. **The column is on its own adiabat, integrated not fitted, and the adiabat is MOIST
   where the air is saturated.** `SaturationH2O::moistLapse`, hydrostatic on the layer-mean
   T, isothermal above `t_skin`. Do **not** restore the COSMO `T = T₀√(1−coeff·h)` form.
   Do **not** revert to `dT/dz = −g/cp`: `cosmo_lapse_fraction = 1.0` is justified in ATHAD
   *because nothing condenses there*, and that justification is void here.
   And do not use `g/(cp + L·dq_sat/dT)` — that is only the denominator of the moist-static-
   energy balance. The dry lapse here is **10.35 K/km**; the moist one is what the model
   integrates where the air is saturated.

## Assumptions vs. results — read this before quoting any number

| Parameter | Value | Status |
|---|---|---|
| `geothermal_flux` | 150 W/m² | **Inherited from ATHAD's magma ocean and almost certainly wrong.** 55 % of the whole energy input, against modern Earth's 0.087 W/m². Biggest unexamined input |
| `kappa_CO2` / `kappa_H2O` | 0.001 / 0.01 m²/kg | Factor-of-2 uncertain. `kappa_CO2` dominates (CO₂ column 5.8e5 kg/m² vs water 2.6e3) |
| `kappa_N2/CH4/NH3/H2/CO/SO2` | 1e-6 / 3e-3 / 1e-2 / 1e-5 / 1e-4 / 2e-3 m²/kg | ATHAD's values, and they now matter here: Σf_i·κ_i = **1.944e-3**, 1944× the lumped `kappa_bg` = 1e-6 that was exact while the background was pure N₂. Six assumptions of the same standing as the two above |
| trace-gas mole fractions | 0.014 each (CH₄/NH₃/H₂/CO/SO₂) | ATHAD's numbers, adopted 2026-08-20. **The fractions match, the inventory does not** (1.4 % of 250 bar ≠ 1.4 % of 60 bar), and they push dry CO₂ to 77.4 %, below the quoted 89–95 % |
| `t_surf_equator` / `t_surf_pole` | 513.15 / 503.15 K | **Prescribed, not solved** |
| `t_skin` | fixed-point iterate | Currently *sets* the OLR rather than following it. **Its fixed point is `sigma*T^4 = F/2` since 2026-08-21** (ATHAD item 67); it used to be `= F`, which made the budget close by construction. `ATM_SKIN_GREY=0` restores that. Effect size here UNMEASURED |
| `albedo_cloud` | 0.50 | IS the planetary albedo (0.4997 measured); saturates wherever condensate exists, which is now everywhere |
| `albedo_surface` | **0.06** | A **water** value since 2026-08-20; it was 0.08 with ATHAD's basaltic-melt justification attached. Clear-sky only, and the cloud bump overwrites it almost everywhere, so its reach is small — measured, not assumed |
| `omega` | 3.17e-4 (5.5 h day) | Inherited; this epoch is later and slower |
| `mc_M_max` | **100 kg/(m²s)** | Sized 2026-08-20 from the density ratio (Earth's 3.0 implies σw = 2.5 m/s; ×36–42 kg/m³ here) and confirmed against the uncapped scheme's own 13.0–13.7. Was Earth's 3.0 and **pinned from 2.2 to 21.9 km in 177 of 181 columns** |
| `delta_i_c` | 500 s | Bechtold convective timescale, Earth-calibrated. A time, not a pressure — no unit error, and no evidence here to replace it |

## What the model currently says

> **THE GREY SKIN FACTOR IS IN, AND IT IS ON BY DEFAULT (ported from ATHAD item 67, 2026-08-21).**
> `t_skin` was solving `sigma*T^4 = F` where `F` = absorbed SW + geothermal. That is the planet's
> EFFECTIVE EMISSION temperature; the top layer of a grey atmosphere is at `T_eff/2^(1/4)`, because
> it sees no downward flux and re-emits half of what passes up through it. **The precondition was
> checked in THIS tree, not assumed**: `SW_abs` appears in exactly one place, `MultiLayerRadiation`'s
> surface energy balance, and nowhere in the column, so the classical skin result `sigma*T^4 = F/2`
> is exact here rather than a fit. `MultiLayerRadiation` already contained the right relation twice.
>
> **Consequence: `t_skin` is now ~2^(1/4) colder, and the OLR follows it down.** Because the reported
> OLR descends onto `sigma*t_skin^4`, setting `sigma*t_skin^4 = F` made "OLR -> absorbed" an
> identity. In ATHAD, correcting it turned a -1.41 W/m2 imbalance at 200 iterations into **+123.76**.
>
> **EVERY OLR AND IMBALANCE FIGURE RECORDED BELOW PREDATES THIS AND WAS MEASURED WITH THE FACTOR
> OFF.** None is retracted -- they are correct measurements of a branch still reachable with
> `ATM_SKIN_GREY=0` -- but none describes the shipped model.
>
> **THE SIZE OF THE EFFECT IN THIS TREE IS NOT MEASURED.** ATHAD is 250 bar and this is a different
> column; the defect and its repair transfer, the magnitude does not. Run the A/B before quoting a
> number here.


> **THE 2026-08-24 PORT FROM ATHAD (its README items 68-80). FOUR DEFAULTS CHANGED, AND THE
> A/B IS RUN.** Every number recorded in this file and the README predates the port; they are
> not retracted -- each of the four is restorable with one environment variable -- but none of
> them describes the shipped model. **Measured, 40 iterations, 24 threads, env-only arms: OLR
> 136.98 -> 136.28 W/m2 (-0.5 %), `Psi_max` -27 %, `div(rho u)/rho` rms +62 %, `P_snow` 0 ->
> 9.46e4 mm/a.** Three things the README's port entry says at length and this table cannot:
> **`ATM_SAT_SUPERHEAT` is INERT here** (reached 1.67 million times, rejects zero, zero
> forbidden cells at all four census stages -- ATHAD's largest effect is a no-op in a
> subcritical column); **the precipitation flux is the `P_max_flux` cap by a factor of 1.6e5**,
> so no precip number here means anything yet; and **this fork is the control that says the
> divergence rise is not radiative** -- its OLR moved 0.5 % while `div` rose 62 %.
>
> | knob | was | is | ATHAD's finding |
> |---|---|---|---|
> | `ATM_PROJ_SWEEPS` | 1 | **10** | the initial pressure projection was under-converged: `Psi(ground)`, which must be 0, was **2.09x the interior circulation**, and 10 sweeps take 52.5 % of that off. A knee, not a cure (item 68) |
> | `ATM_RAD_DIRECT` | absent | **on** | the closed-form two-stream equilibrium solve, exact in two O(N) passes, replaces the 4-sweep Lambda iteration. `n_lambda = 4` is an Earth constant: **15 % high** on ATHAD's column, and the exact answer costs nothing (items 30, 71). `ATM_N_LAMBDA` is new alongside it |
> | `ATM_SAT_SUPERHEAT` | absent | **on** | `clampAndFade` tested whether a cell could hold a condensed phase, condensed, added the latent heat that makes the answer FALSE, and never re-tested. The ice scheme deleted the result every iteration. **The largest single effect ATHAD has recorded: OLR -49.4 %** (item 75) |
> | `ATM_PRECIP_BANDS` | absent | **on** | the precipitation phase bands were Earth's, and they did two jobs at once: `(band) ? (inherited + produced) : 0` DESTROYS a flux arriving from above rather than only withholding production. Snow's -20 C floor goes; the inherited flux always passes (item 76) |
>
> **Why they ship on rather than off.** Each is a repair whose ARGUMENT is universal -- a
> projection that has not converged, a relaxation that has not converged, a routine disagreeing
> with `IceSchemeCommon::canCondense` about where a phase can exist, a flux destroyed by the
> temperature of the air it falls through. **The SIZES were ATHAD's and did not transfer, which
> is now measured rather than warned about**: one of the four turned out to be inert here and
> another turned out to be capped. Restore the old branch with
> `ATM_PROJ_SWEEPS=1 ATM_RAD_DIRECT=0 ATM_SAT_SUPERHEAT=0 ATM_PRECIP_BANDS=0`.
> **The one-knob decomposition was run in ATHAD_COND (2026-08-24)**: the OLR there is
> `ATM_PRECIP_BANDS` (+14.4 %), `ATM_RAD_DIRECT` +1.6 %, `ATM_PROJ_SWEEPS` and
> `ATM_SAT_SUPERHEAT` 0.00, and the divergence rise is entirely `ATM_PROJ_SWEEPS`.
> **It has NOT been repeated in this tree**, whose all-knob OLR moved only -0.5 %.
>
> **Default-off knobs ported with it, off-branch bit-identical:** `ATM_CELL_ALTERNATE` (item 69 --
> four of five prescribed cells turn the same way, and `edgeRadialCoeff` already assumes the
> parity it does not impose), `ATM_METRIC_EXACT` (item 80 -- `exp_rm = 1/(rm+1)` is a QUADRATIC
> stretch's Jacobian applied to an exponential grid; the repair also adds the `-(J'/J)f'`
> curvature term the Laplacian omits in both metrics. **Default off because in ATHAD the correct
> Jacobian made the projection WORSE**), `ATM_PRECIP_CAP` (item 77). Print-only: the `ATM_ICE_CENSUS`
> stages, the `canCondense`-violation counter, the `P_rain` cap probe and the `S_r` decomposition
> (items 74, 77, 78), and the zonal ParaView writer's **true-height vertical axis** (item 70 --
> it was level index, which on this stretched grid distorts by ~18x and varies with altitude, so
> no aspect setting could undo it; no physics reads those fields).
>
> **Deliberately NOT ported.** `ATM_SKIN_TAU` (item 73): measured in ATHAD and **withdrawn** --
> `T_rad(tau)` exceeds the prescribed profile at all 41 levels there, so there is no
> radiative-convective crossing to switch at. It also presumes ATHAD's isothermal lid over a
> prescribed dry adiabat and its `ATM_PROGNOSTIC_T` knob, and this tree has neither: its adiabat
> is moist and state-dependent. `moist_phys_start_iter = 0` (item 74) is already the default here
> and has been since the fork.

**One 40-iteration baseline, and its headline is a limitation.** OLR 270.91 W/m² = absorbed
SW + geothermal 270.91 exactly; photosphere at 19.2 km and **262.91 K = `t_skin`**; **emission
from the isothermal skin 100.0 % of columns**. The OLR carries no radiative information at all
in this configuration — it is arithmetic. Across the family the collapse is monotone in
pressure: ATHAD 1.1 % of columns, ATHAD_COND 58.6 %, this fork **100 %**, because at 12.5 bar
with 2 % water there is no optical depth to put the radiating level below the isothermal top.
**Do not test opacity, composition or clouds against the OLR here until the profile is freed.**

`Psi_max` = 9389 (1e9 kg/s), a quarter of ATHAD_COND's and stable to −0.08 % over 20 iterations;
mean albedo 0.4994 = `albedo_cloud`, so the deck saturates here as in both siblings.

The run that follows is `ATM_PROGNOSTIC_T=1 ATM_RAD_DIRECT=1` — ATHAD item 66 showed that pairing
converges rather than diverging, and this fork has the most to gain from it.
**HALF OF THAT PAIR NOW EXISTS HERE: `ATM_RAD_DIRECT` came in with the 2026-08-24 port and is
the default. `ATM_PROGNOSTIC_T` STILL DOES NOT EXIST IN THIS TREE** — it is ATHAD's knob on
ATHAD's prescribed dry adiabat, and this fork's adiabat is moist and state-dependent, so the
run named above cannot be launched as written until that half is ported or rewritten.

## Relationship to the family

Siblings live beside this directory. **Three Hadean models now, in time order:**
`ATHAD` (~4.4 Ga magma ocean, 250 bar of supercritical steam over 1500 K), `ATHAD_COND`
(the steam rained out: 60 bar over a 513 K sea), and this one (**12.5 bar over a 358 K
ocean**, the outgassed inventory cooled further). Also `ATOM_Precipitation` (modern Earth),
`ATJUP`, `ATSAT`, `ATURAN`, `ATNEPT` (giants) and `ASTIM` (impacts).

**The shell is renamed and nothing else:** `libperid.a`, `cli/perid`, `config_perid.xml`,
`pyperid`, `test/perid_column_selftest`. C++ class, file and function names stay identical
across the family — that is what makes `git cherry-pick` work between the three Hadean
trees, and `git remote cond` / `git remote athad` point at the sibling working copies.

Preserve that. The git history is ATHAD's, so a fix made in any of the three can travel to
the other two — use it rather than re-implementing something that already exists next door.

**The pattern to expect, and why it is worse here than in ATHAD.** ATHAD found seventeen
defects of one shape: *Earth's numbers as bare literals inside physics kernels.* At 250 bar
those are wrong by orders of magnitude and obvious. **At 60 bar they are wrong by a factor,
and plausible.** `p_stat <= 1000 hPa` fails at every level of ATHAD's column and so does
nothing; here it selects everything above 53 km and fires the deep-convection scheme in the
stratosphere. When something behaves oddly, look for a constant that was true at 1 bar and
288 K — and do not assume that a branch which now *runs* is therefore correct.

**⚠️ DO NOT CHERRY-PICK ATHAD'S BALANCED INITIAL STATE AS IT WAS FIRST WRITTEN.** ATHAD
items 26-28 build a `initBalancedState` that this model does not have. Item 27's version
balances the **θ-momentum equation only**, and porting it here would reproduce a failure
ATHAD measured in full: it drove `max |u|` from 0.114 to **11.17 m/s** over 200 iterations,
reversed the tropics to sinking over the hottest surface on the planet, and the meridional
streamfunction — **which is built from `v` alone and therefore cannot see a radial failure**
— reported the circulation as healthy throughout. The streamfunction here was just repaired
(`a85122c`, the density inside the integral); that fixes what it measures, not what it is
blind to.

The reason it fails is a **switch**, and this model has the identical one. At `u = v = 0`:

| | ATHAD | here |
|---|---|---|
| `rhs_u` | `RHS_Atm_Turb.cpp:1001` | line 1001, identical |
| `AtomUtils::coriolis_nontraditional()` (gates `coriolis_rad`) | default **false** | `lib/Utils.h:52`, default **false** |
| `AtomUtils::metric_curvature()` (gates the `−(v²+w²)/r` term) | default **false** | `lib/Utils.h:90`, default **false** |
| `buoyancy_ramp` at iteration 0 | **0** (`buoyancy_ramp_iters` = 300) | **0**, same 300 |
| `ATM_METRIC_RADIUS` | default on | default on |

So the radial momentum equation at iteration 0 is `rhs_u = −dp_dyn/dr·exp_rm` **and nothing
else**, and any radial gradient a balance writes is a pure unopposed vertical force. The
same switch governs the `w²cotθ` term item 27's θ-balance is *built on*, so with the
defaults that balance is also computed against a force the model does not apply — though
that part is worth only 0.3 % of `F_θ` (both balances are ~99.7 % Coriolis).

**And turning the switch on does not fix it**, which was worth testing before assuming:
with `ATOM_METRIC_CURVATURE=1` the radial equation gains a force of 0.075 rms against the
~293 a θ-only balance creates — **~4000× too small**. The θ-force's shape varies with height
because `w` does, and no radial force of comparable size exists to pay for that variation.
Completing the metric does not rescue a one-component balance; only balancing both does.

**The lesson generalises past the balance, and is the reason this note is here rather than
in a commit message: a term written in `RHS_Atm_Turb.cpp` is not necessarily a term the
model applies.** Read the switch, not just the source. This is the family's constant trap
one level up — not an Earth number in a kernel, an Earth-tested code path that never runs.

If the balance is ported later, port **ATHAD item 28's two-component version** (it minimises
the unbalanced acceleration in both equations at once and reads `F_r`/`F_θ` switch by switch,
so it follows whatever this model is configured to do) **together with its residual
diagnostic**, which prints what each component is left holding. There is no version of "port
item 27 now and fix it after". Whether a balanced initial state helps here **at all** is a
separate question needing its own A/B in this regime — 120 km shell, saturated sea — and
ATHAD's own 200-iteration confirmation was still running when this was written (2026-08-15).

Fixes made here that belong upstream in ATHAD: the exact `dqSatdT` (ATHAD's dilute form is
correct only in the `x → 0` limit, and ATHAD's water is not dilute either — it is the bulk
gas, so the error there is larger, not smaller); `moistLapse`; and the `M_bg`/`M_nonwater`
distinction at the saturation call sites.

Traps already solved elsewhere in the family — check before re-deriving:
Coriolis/centrifugal signs (ATURAN `8b284cb`, `4201957`; ATNEPT `024c37f`, `e412b1b`);
mass- not mole-weighted mixture properties (ATNEPT `c116d71`); in-place Gauss–Seidel as a
threading defect (ATURAN `ffd0e0e`); report failures and limits in the README (ATURAN
`74b4ded`, ATNEPT `34286b8`).

**THE BUILD CAN SHIP A STALE OBJECT, AND THE `-MMD` REPAIR DOES NOT COVER IT** (ported
2026-08-26 from ATOM_Precipitation, where it actually bit). `-MMD` tracks headers only for
objects ALREADY compiled with it; one built before the flag has no `.d`, so make sees only its
`.cpp` and never rebuilds it. Upstream's `cli/atm.o` sat four weeks stale through a large port,
and because it holds the model as a **stack local**, adding members to the class made `main`
reserve the OLD `sizeof` while the library constructed the NEW one -- the constructor ran off
the end of main's frame onto the stack canary. Every run aborted with
`*** stack smashing detected ***` AFTER completing successfully, with no compiler warning, and
**AddressSanitizer saw nothing** (an ODR size mismatch is not an out-of-bounds access to
anything it tracks). Found by disassembling `main`. The cure is one line -- **every object
depends on the Makefile itself** -- and it is PROPHYLACTIC here: every C++ object in this tree
already had its `.d`, checked before applying.

**The constant-density streamfunction claim in ATHAD's CLAUDE.md was already out of date about
this tree** -- the density-weighted version is present here, and ATOM_Precipitation got it on
2026-08-26 (2.28x overweight at its cell core, `Psi_max` 851.68 -> 373.84 (1e9 kg/s), location
unmoved). Nothing to do here; recorded so it is not re-derived.

**The longitudinal ParaView slice was on level index here too**, fixed the same day: item 70
put the ZONAL writer on true height and fixed only that one, so every longitude-height figure
kept the distortion. Plot-only; any conclusion drawn by eye from an older longitudinal plot
should be re-examined.

## Open risks

- **THE CONVECTION SCHEME IS A MOIST CONVECTIVE ADJUSTMENT SINCE 2026-10-10; TIEDTKE IS NOT CALLED**
  (README, first section; the user's instruction). `ATM_CONV_SCHEME=tiedtke` restores it, and
  every number recorded before that date needs it. `adjust` adds no routine: `densities()`
  already rebuilds `t` on the moist adiabat every moist step (invariant 4) and
  `SaturationAdjustment` + the ice scheme condense and rain; `adjust` stops calling
  `MoistConvection` and zeroes `MC_t`, `MC_q`, `MC_v`, `MC_w`, `P_conv` and the updraft / downdraft
  fields. Measured here, 20 iterations, 8 threads: 127 of 180 printed extrema identical, the
  scheme's own fields go to zero, everything else moves in the 6th-9th digit. **ATHAD_COND's
  findings about the mass-flux scheme (no rain, the `iter_prec` parity cycle) were NOT repeated
  in this tree.** **The long run, 400 iterations, three arms (README; noise floor zero): this is
  the tree where the scheme mattered most** — max T −0.107 K, up to 1.9 K in 109 cells near
  1.9 bar, max vapour −0.41 %, mean-water drift +0.8855 % (`tiedtke`) against +1.0141 %
  (`adjust`); winds unchanged to 1e-6; the vapour difference is still growing.
  **ATHAD_COND's instruments and `ATM_MC_*` knobs are in this tree since 2026-10-10** (README,
  second section; `MoistConvection.h` is ATHAD_COND's file byte for byte; all knobs default 0,
  byte checks 20/20). First readings with `tiedtke`: **`g_p > 0` in 0 cells — no convective rain
  here either, same cause** (environment cloud 2.36 g/kg detrained against `q_c_u` 1.06 g/kg);
  no cap binds. So the long run's difference is the scheme's transport, not rain. (This bullet is this tree's own; the rest of the section
  is ATHAD_COND's, as the note below says.)

> **THIS SECTION WAS COPIED FROM `ATHAD_COND` AND IS BYTE-IDENTICAL TO IT** (diffed 2026-08-29:
> `diff <(sed -n '344,$p' ATHAD_COND/CLAUDE.md) <(sed -n '353,$p' ATHAD_PERID/CLAUDE.md)` is
> empty). Every measured number below was taken in ATHAD_COND. **None of them has been
> re-measured here**, and this fork is a different atmosphere — 12.5 bar CO2-dominated at
> 358.15 K, `M_mean` 39.278 g/mol, `R_mix` 211.68 — so they are a PRIOR inherited from the
> parent fork, not results.
>
> **What DOES carry, and why.** The grid is identical: `im` = 61, `zeta` = 3.0,
> `L_atm` = 6287.5 in both. So the two GRID-DERIVED facts transfer exactly — the
> `checkRadialMetric` spread of **12.29x** (it depends only on `zeta` and `im`) and
> `drag_n_layers = 5` meaning **1 786 m** of physical depth. Those two can be read as this
> fork's own.
>
> **What does NOT carry**: every physics measurement. The photosphere at 59.7 km / 278.6 K,
> `tau_above` 2.55e6, `tau_layer` 1.11e5, `N2` 4.30e-5, `Psi` 4.2212365e13, the whole `ubud_*`
> table (`ubud_pgf` 0.100816 and the rest), the OLR 283.81 against sigma*T_lid^4 = 270.62 and
> its -13.03 W/m2 imbalance, and `ATM_MC_GEOPOTENTIAL`'s `max c_u` 3.116e-03 at 24 854 m with
> its 20 km convective column. All of those are ATHAD_COND's atmosphere.
>
> **Three sentences below are self-referential and read as nonsense here**: "Unverified in this
> fork — no COND run has been made against the renamed writers" (this is not COND); "the reason
> it works here and not in ATHAD is geometry: **this fork's** convective column is 20 km deep";
> and "treat **COND's own** 0.004-0.03 % OLR deltas as inside the envelope until the same null
> pair is run here".
>
> The text is kept rather than deleted because a fork cut from ATHAD_COND inherits its structure
> and these remain the right things to look for. **Re-measure before quoting any of it.**


- **Field names changed 2026-08-20** (ported from ATHAD README item 61). The Brunt-Vaisala
  frequency squared is `brunt_N2` in the code and `BruntVaisala_N2` in the VTK files — it used to
  be `N2`, in the same file as nitrogen's `q_N2`. The eight species are written under bare names
  (`H2O CO2 N2 CH4 NH3 H2 CO SO2`), all mass fractions from `AtmMixture::split()`, so what is
  plotted is what is integrated; the raw transported CO2 array is `CO2_tracer`. **Unverified in
  this fork — no COND run has been made against the renamed writers.**
- **`ATM_MC_GEOPOTENTIAL` PAYS HERE — measured 2026-08-20, and it is the first updraft
  condensation in either fork.** `max c_u` 0 → **3.116e-03 g/kg/s at 24 854 m** (the 7.19e-04 first measured was at the old `M_max` = 3.0, which suppressed the mass flux 4.3× — superseded), with `max s_u`
  moving from the cloud base (661 m) to the top of the column (24 854 m). The reason it works here
  and not in ATHAD is geometry: this fork's convective column is **20 km deep** (base 1786–2200 m,
  LFS 20.5–28.1 km, 47 % of columns convecting) because its triggers have been fractions of surface
  pressure since the fork was cut, while ATHAD's updraft is one grid level deep and has no ascent
  for the geopotential to act on. Nothing integrated moves — OLR, photosphere, Ψ and the water
  column are identical — which is the albedo wall, not a null result about the physics.
  **ON BY DEFAULT here since 2026-08-20** (`ATM_MC_GEOPOTENTIAL=0` restores the old behaviour);
  ATHAD keeps it off, because its updraft is one grid level deep. `M_max` is sized now (100, see
  the table above), so the mass flux is no longer a cap.
- **The 40-iteration OLR is reproducible to only ~0.5 % across a thread-count change in ATHAD**
  (item 61), and this fork shares the convective trigger set that amplifies it. Ψ, albedo and the
  photosphere are unmoved at 1e-6. **State the thread count with any OLR number**, and treat COND's
  own 0.004-0.03 % OLR deltas as inside the envelope until the same null pair is run here.

- **The dynamics and the radiation do not agree where the levels are — measured here now,
  not inherited as an estimate** (ported from ATHAD README item 39, 2026-08-18).
  `exp_rm = 1/(rm+1)` is documented in two places as the Jacobian of the radial coordinate
  transformation (`TurbulenceAtm.h`; `PressureSolverAtm.h` writes it as
  `dp/dr_physical = exp_rm * dp/d(rad.z)`). It is the Jacobian of a **quadratic** stretch,
  `z ~ (rm+1)²/2`, while `init_layer_heights` builds an **exponential** one. `checkRadialMetric()`
  now prints the spread at every startup, and it is **12.29×** here: the core's radial length
  unit is 9 837 m at the surface and 120 850 m at the top, while `get_layer_height()` — which
  the radiation, `ConvectiveAdjustment` and every diagnostic use — has the true heights.
  CLAUDE.md previously carried "~12×" as an inference from `zeta = 3.0`; that inference was
  right, and it is now a measurement. The test is unit-free
  (`ratio(i) = [inv_2dr·exp_rm]/[1/(z[i+1]−z[i−1])]` must be constant in `i`), so it cannot be
  argued away as a units convention. **`im` is not the lever**: the spread depends only on
  `zeta` and `im`, and moving `im` 61 → 41 changes it 12.29 → 11.77. `zeta = ln(1.5) = 0.405`
  would make `exp_rm` correct by construction. `ATM_METRIC_CHECK=1` adds the per-level table.
  The diagnostic is print-only and self-silencing below a spread of 1.05.
- **The surface drag is Earth's, twice over, and its depth moves with the grid**
  (ported from ATHAD README item 44, 2026-08-18). `rayleigh_kf` and `drag_n_layers` were
  `constexpr` in `RHS_Atm_Turb.cpp` with comments justifying them by Earth's geography — a jet
  off the west coast of South America for the strength, an Andes orographic feature for the
  depth. Invariant 1 makes `is_land()` false everywhere here too. **`drag_n_layers = 5` is a
  count of AIR CELLS, not a length**, so its physical depth is whatever the grid makes it:
  236 m on `ATOM_Precipitation`'s grid, **1 786 m here**, 7 152 m in ATHAD. Both are config
  parameters now, bit-identically. **The part ATHAD's writeup did not have to state**: the
  depth moves with `im` as well as `zeta`, and ATHAD holds `im` fixed at 41 while this fork is
  at 61 — the same constant means 2 861 m at `im` 41, 1 786 m at 61 and 1 297 m at 81, a 2.2×
  swing from the level count alone. **A grid-refinement study here silently rescales the drag**,
  so `im` and `drag_n_layers` cannot be varied independently until the depth is reformulated as
  a length in metres. Not yet scanned here; ATHAD's four-arm scan is the template.
- **`Psi`, `tau_above`, `tau_layer` and `N2` are fields now, and `N2` VALIDATES the moist
  adiabat** (ported from ATHAD's item 42, 2026-08-18). All four were absent: `Psi` existed only
  as a CSV of zonal means plus the scalar `Psi_max`, and the other three were computed **nowhere
  in this model**. Measured at 20 iterations:

  | field | value |
  |---|---|
  | `tau_above` | 0 at the lid → **2.55e6** at the surface |
  | `tau_layer` | up to **1.11e5** per layer, at 7.7 km |
  | `N2` | **4.30e-5** 1/s² at the surface, 4.25e-4 at 114 km |
  | `Psi` | 4.2212365e13 kg/s, symmetric about the equator |

  **`N2` is the result worth having.** A column on the MOIST adiabat is DRY-stable, so the dry
  N² must be positive and equal to `(g/T)(Γ_dry − Γ_moist)`. With the self-test's own lapse
  rates that predicts **4.270e-5**, against a measured **4.30e-5** — agreement to **0.7 %**.
  So invariant 4 in its moist form is now *measured* rather than asserted, and the saturated
  sweep in `densities()` is integrating the lapse rate it claims to. Note this differs from
  ATHAD by design: there N² ≈ 0 through the column because the adiabat is dry.
  **`Psi` also caught a defect** — it read identically zero until the `write_meridional_
  streamfunction` / `print_min_max_atm` order was swapped (ATHAD's item 2, which had not been
  ported with the rest). The CSV was always right; the printed extrema and the field were not.
  **Not ported deliberately**: the `.vts` panorama carries none of these in either fork.
  **The photosphere is measured now too** (block ported 2026-08-18, 20 iterations, 24
  threads): **59.7 km, T there = 278.6 K, and 0.0 % of columns emitting from within 1 K of
  `t_skin`.** Against ATHAD's 239.4 km / 325.2 K with a skin fraction rising 1.1 → 39.2 %.
  **That difference matters more than the numbers.** ATHAD's `t_skin` pinning works by the
  radiating level migrating into the isothermal top, and here it has not: the photosphere sits
  at half the shell depth, 16 K above `t_skin`, in **zero** columns of the skin. So this fork's
  "the OLR is not independent of `t_skin`" risk cannot be the *same* mechanism as ATHAD's, and
  the OLR is correspondingly not sitting on it — 283.81 W/m² against σT_lid⁴ = 270.62 and
  absorbed = 270.78, a **−13.03 W/m² imbalance that is not identically the distance to a
  constant**. Whether it closes onto one is now checkable rather than assumable, which is what
  the instrument was for. Note the lid emissivity is still 0.0000, so the *lid* is transparent
  while the photosphere is deep — the two are decoupled here, unlike ATHAD at 230 km.
- **The radial momentum balance is the pressure gradient and nothing else, and the buoyancy
  body force is absent** (`ubud_*` ported from ATHAD's item 42, 2026-08-18, measured here at
  20 iterations). Ψ is built from `v` alone, so it cannot see a radial failure; `vbud_*`/`wbud_*`
  covered two components of three and this closes the set.

  | term | value | vs `ubud_pgf` |
  |---|---|---|
  | `ubud_pgf` | 0.100816 | — |
  | `ubud_cor` | **0.000000** | exactly zero |
  | `ubud_advv` | 0.002092 | 2.1 % |
  | `ubud_advh` | 0.002844 | 2.8 % |
  | `ubud_diff` | 0.000445 | 0.44 % |
  | `ubud_buoy` | **0.000000** | < 5e-7, so >2e5 down |

  Same structure as ATHAD's item 42 (pgf 1.15, cor exactly 0, advh 0.0085, buoy 1e-6) at ~10×
  smaller magnitude. Two of these are self-checks that now pass rather than being asserted:
  **`ubud_cor` is identically zero**, so `coriolis_nontraditional()` is genuinely off and not
  merely documented off — the CLAUDE.md warning that "a term written in `RHS_Atm_Turb.cpp` is
  not necessarily a term the model applies" is now instrumented rather than trusted. And
  **`ubud_buoy` is effectively zero**, which measures ATHAD item 34's *other* extra-`*dt` term —
  the half **not** repaired by the `surf_drag` fix in `a609d2b`. The buoyancy body force in a
  model whose density spans ~3 orders of magnitude is currently not acting.
- **The OLR is not independent of `t_skin`.** First thing to fix, and the same task as
  invariant 3: the profile is prescribed, so radiation cannot set it.
- **`geothermal_flux` is over half the energy budget** and is ATHAD's magma-ocean number.
  Nothing quantitative survives it being wrong.
- **The surface temperature is prescribed, not solved.** Every result is conditional on it.
- **Rain has nowhere to go.** The sea is a boundary condition, not a reservoir, so the
  water budget is not a closed-system test: `moist_phys_start_iter` is 0 here, not ATHAD’s 300, because condensation is the subject.
- **Boussinesq.** `ATM_ANELASTIC` is ported from ATHAD and ships default-off; it has not
  been measured in this regime. The density span here is ~3 orders of magnitude instead of
  ~5, which makes this the better testbed for whether it matters at all.
- **The column air mass is not conserved** (inherited): `p_stat.x[0]` is re-anchored every
  iteration to `r_air·R_mix·T_surf`.
- `time_start/end/step` remain because the time-slice loop is still structural, though only
  one slice ever runs.


## `ATM_SAT_CLAMP_PHASE` -- clampAndFade tests against the Newton loop's curve (ported from ATHAD_COND c9b4756, 2026-12-03), DEFAULT 1 since 2026-12-03 (=0 restores)

**DEFAULT 1 SINCE 2026-12-03** (the user's instruction, "turn it on by default"); `ATM_SAT_CLAMP_PHASE=0` restores the old behaviour.
**Every number in this file from before it belongs to the old branch.** Byte check (python/clampdef_2026-12-03, 2 it from scratch,
4 threads, every writer at 2, against the binary of the previous HEAD): `=0` 16 / 16 output files identical; the new default 4 / 16
identical. No NaN.

The user's instruction ("port it to both"). In ATHAD_COND's run S4 two levels sat at ~0.4 of saturation holding 24 / 21 g/kg of
condensate: SaturationAdjustment's Newton loop targets the condensate-weighted curve (LIQUID in a cell holding only cloud water),
`clampAndFade` tests against `saturationPressureAuto` (ICE below 273.16 K) and condenses the loop's evaporation back into cloud water
(T >= t_00); `densities()` resets T -- a fixed point (ATHAD_COND CLAUDE.md, same heading). This tree has the same two steps. With
`ATM_SAT_CLAMP_PHASE=1` the clamp uses the loop's target: the curves weighted by the cloud water and ice the cell holds, and in a
cell without condensate liquid for T >= t_00, ice below. Where the excess goes is unchanged (`SaturationAdjustment.h`, `clamp_phase`).
**Inactive with `ATM_SAT_PHASE_RULE=1`**: that rule makes the loop target `saturationPressureAuto` too, so loop and clamp already
agree (on the ice curve) and the switch would reintroduce the mismatch the other way round.

**Byte check** (python/clamp_2026-12-03, 2 it from scratch, 4 threads, every writer at 2, against a clean build of `42988ca`): unset
16 / 16 identical; S4's knobs + the switch 2 / 16, and 11 / 16 differ from S4's knobs alone. No NaN.

**Not seen in this tree's runs.** Scan of the latest zonal slices (k = 87) for 236 K <= T < 273.16 K, condensate >= 1 g/kg,
`HumidityRel` < 90 %: default `run_1000` it 500 -- 645 band cells with condensate, none below 90 %; T5 it 1000 and step-4 S4 it 500 --
no condensate in the band at all. A precaution here, not a repair of a measured state.

## `ATM_PROGNOSTIC_T` and `ATM_CONV_ADJ_MOIST` (ported from ATHAD 2026-11-26, default 0)

User: "port ATM_PROGNOSTIC_T to ATHAD_PERID and COND", with the moist option. **Default: the temperature is
prescribed.** `ThermoAtm::densities()` rebuilds `t` every iteration as `max(t_skin, adiabat from the surface)`
(moist where saturated), so everything above the point where the adiabat reaches `t_skin` is pinned to
`t_skin` = (F / 2 sigma)^(1/4) = 221 K (`updateSkinTemperature`, `ATM_SKIN_GREY` 1) and has no dynamics.

- `ATM_PROGNOSTIC_T=1` -- in the TIME LOOP `densities(false, true)` keeps the temperature the dynamics,
  radiation and microphysics computed (floored at 180 K, ATHAD's floor) and only re-integrates `p_stat`
  hydrostatically on it. The initial calls (`densities(true)`, the one after `initCO2`) still build the
  prescribed profile, so both modes START from the same state. `ThermoAtm::prognosticT()` reads the knob.
- `atmosphere/ConvectiveAdjustment.h` -- ATHAD's Manabe-Strickler adjustment (whole unstable segments, local
  cp, per-layer critical drop on the stretched grid, dp-weighted enthalpy conserved), copied from ATHAD's
  working tree. It runs ONLY under `ATM_PROGNOSTIC_T=1`, immediately before `densities()`: with a free profile
  it is the only thing holding the lapse rate stable. `ATM_CONV_ADJ_MOIST=1` takes the saturated lapse
  (`SaturationH2O::moistLapse`) where the lower cell is saturated (c >= 0.99 q_sat), the dry one elsewhere.
  Further knobs: `ATM_CONV_ADJ_LAPSE` (scale of the critical lapse, 1), `ATM_CONV_ADJ_PASSES` (sweep cap, 64).

Checks 2026-11-26 (`python/run_progt_check.sh`): knob unset, 2 it, 1 thread = the binary before the port,
every output file byte-identical; `ATM_PROGNOSTIC_T=1 ATM_CONV_ADJ_MOIST=1`, 4 it, 2 threads: exit 0, the
adjustment acts in every column (max 2 sweeps, max dT ~1 K, enthalpy drift ~1e-15). 

FIRST LONG RUN 2026-11-26 (run_progt_long, killed at it 50) and two FIXES, both under the knob only (default
byte-identical, `python/run_fix_check.sh` 13/13): the lid ran away cold (204 K at it 50, below the grey skin limit
221 K). A per-stage trace showed why: `apply_radiative_heating()` (radiation_mode 2) changes `t` AFTER
`storeIntermediateData3D()` copied it into `tn`, and the RK step builds the next `t` from `tn`, so every interior
level lost its radiative change every iteration while the lid -- not in the RK loop (i = 1 .. im-2) -- kept it
(-4.7 K per call) and `bcRadius` pinned it to `densities()`' snapshot of itself. (1) Under the knob the heated `t` is
copied into `tn`, so radiation reaches the interior. (a) Under the knob `bcRadius` pins the lid to `t_skin`.
Traced 6 it after the fixes: lid 221.079 K everywhere; the levels below now keep the radiation and COOL ~4 K per
iteration below t_skin (i-1 203 -> 195 K, i-5 208 -> 203 K by it 6), which grey radiative equilibrium does not
allow -- OPEN: suspects the explicit step against the radiative time scale aloft and the 7-40x excess clear-sky
optical depth on the pressure grid (TauLayer vs kappa*q*dp/g*p/p_ref). ATHAD's items 45-46, 65-67 and 79 are
the record of the free top there.


## `ATM_IM` -- the number of radial levels is a build option (2026-11-26), DEFAULT 41 (was 61)

**Default 41 since 2026-11-26** (user: "make im=41 the default for COND and PERID"), as in ATHAD; `make clean && make
perid IM=61` restores the grid of every result before that date. Byte checks (`python/run_imdefault.sh`, 2 it, 1 thread):
the default build = the IM=41 test binary, and IM=61 = the 61-level binary before, 13/13 files each. With the legacy
height grid (no `ATM_GRID_PRESSURE`) im 41 gives ~490 m bottom layers, so `drag_n_layers` 5 reaches ~2.9 km instead
of ~1.8 km; the pressure-grid settings below keep it near 1.8 km. `survival.py` / `psicheck.py` default to `ATM_IM` 41.

User: "is it finally possible to have im=41 in COND and PERID like in ATHAD", then "add the im option". `static const
int im = ATM_IM` in `cAtmosphereModel.h` (default 61, `static_assert` 5..81 = `lib/Array.cpp` MAXI); `make clean &&
make perid IM=41` builds it (objects of different im must not be linked together, hence the clean). Unset = every
output file byte-identical to the build before (`python/run_im41.sh`, 2 it, 1 thread, 13/13).

Use it with the pressure grid and a `ATM_GRID_BETA` that keeps the bottom layer ~300 m, so `drag_n_layers` (a count of
CELLS) keeps its depth: here `ATM_GRID_PRESSURE=1 ATM_GRID_PTOP=8.4e-4 ATM_GRID_BETA=2.46`, `t_skin` 221.08, lid 0.0116 bar / 36.45 km
(first five layers ~350-380 m). Test 2026-11-26, 40 it from scratch, im 41 vs the same lid at im 61 (`run_gridp1`):
OLR 135.45 = im 61, photosphere 26.4 vs 26.6 km, div rms 0.0273 vs 0.0306, RH max 238 vs 244 %; 23 min at 4 threads. Output and restarts of different im do not mix; `survival.py` / `psicheck.py` read
`ATM_IM`.

---

## Sphere `.vts` and cloudview, written with the panorama (2026-11-27), `ATM_SPHERE` / `ATM_CLOUDVIEW` default 1

Every panorama write (`paraview_panorama_vts_flag`, `panorama_print`) now also writes, in `Paraview_Atm.cpp`:

- `Hadean_Atm_sphere_<n>.vts`: the old `paraview_sphere_vts`, whose call had been commented out, with the giants'
  GIANTS-SPHERE-VTS fix ported: the pole rows j = 0 / jm-1 are left out (extent j = 2..jm-1, 1..179 deg;
  `sin(the) = 0` collapses every longitude and ParaView's Contour stopped with "Cannot compute gradient of grid"),
  and the Cartesian velocity (m/s) is built in locals instead of `aux_u / aux_v / aux_w`, which the model uses as
  work arrays. Fields: Velocity, Temperature (deg C), Bathymetry, u/v/w-component, PressureDynamic, Pressure_bar,
  WaterVapour / CloudWater / CloudIce / CloudGraupel (g/kg), Density (`r_humid`, kg/m3), Precipitation / Rain /
  Snow (mm/d). Display radius `rad.z + 11` as before. ~0.64 GB per write at im 41.
- `Hadean_Atm_cloudview_<n>.vtk` (ported from the giants' `<Planet>_cloudview`): each radial layer i holds the
  column mass ABOVE it, `sum_{i'=i..im-2} q * r_humid * (z(i'+1) - z(i'))` with z = `get_layer_height`, cells
  inside the topography counted 0: `WaterVapour_above_kgm2`, `CloudWater / CloudIce / CloudGraupel /
  Condensate_above_gm2`, and `PhotoRGB` (colour by it, untick "Map Scalars"): a recipe, not radiative transfer --
  a dark sea mixed toward white by the condensate column scaled between its 2nd and 98th percentile of layer 0
  over |lat| <= 80 deg (per file, so two files are not on one scale). Concentric shells, layer 0 outermost,
  r = 1 + `ATM_CLOUDVIEW_SHELL` (im-1-i)/(im-1), default 0.05; pole rows left out. ~0.24 GB per write.

`ATM_SPHERE=0` / `ATM_CLOUDVIEW=0` switch either off. Both only read the model state: byte check 2 it, 1 thread,
repo-default config with every writer at 2, HEAD against the change: 15 / 15 existing output files identical in
ATHAD, ATHAD_COND and ATHAD_PERID, both new files open and contour in VTK.

## `ATM_SFC_DIAG=<n>` -- surface energy balance terms (2026-11-27), print-only, default 0 = off

`MultiLayerRadiation.h`. Every n-th call of the radiation, one `[sfc]` line per row at k = 0 for 90 N, 60 N,
30 N and the equator: T_s0 and the T_s the balance sets (the change per call), T_air1 as it entered (the
`densities()` adiabat + the RK step: `ad`) and as the radiative equilibrium makes it (`re`), SW_abs, the
geothermal flux, the down-welling long-wave from both air profiles, sigma T_s0^4, the bulk turbulent term
15 (T_s0 - T_air1) for both, and net = SW + geo + Ldown - sigma T_s0^4 - H for both (`re` = what the balance
uses). Reads only. Byte check 2 it, 1 thread, every writer at 2: 17 / 17 output files identical unset and =1.

What it showed (run_1000, the ground and with it the whole column falling 4.5 K per 100 iterations): the
balance WARMS the ground every call (net +35 W/m2 at the pole .. +181 at the equator, +1.4 .. +7.1 K per
call), of which `apply_radiative_heating` keeps omega_rad = 0.05. A stage probe (scratch only) put the loss
in the moist block's `damp_wiggles(t, ..., along_i)`: with the clamped floor it sets T0 += (T1 - T0)/4,
-1.30 K pole / -1.36 K equator per moist step. The fix is `ATM_T_DAMP_GROUND` (below, default 1 since `5284869`).

## `ATM_T_DAMP_GROUND` -- the vertical Shapiro pass on t leaves the ground row alone (`5284869`, 2026-11-28), DEFAULT 2 since 2026-11-29 (=1, =0 restore)

**`ATM_T_DAMP_GROUND=2` (DEFAULT since 2026-11-29; `=1` is the vertical-pass-only branch below, `=0` the original):
the ground row is out of the HORIZONTAL passes too.** They get the same first-air-row floor as the vertical pass, and
`damp_wiggles` skips rows below its floor, so every air row is filtered exactly as before and the ground row is not
touched. **Every number in this file from before it belongs to the old branch.** Byte check (python/tdamp2_2026-11-29,
2 it from scratch, 2 threads, every writer at 2): `=1` against the binary before 16 / 16 output files identical, the new
default 3 / 16. Ground probe on the new default (`ATM_GROUND_PROBE=1`, 100 it, ATM_PROGNOSTIC_T=1 ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1e4, 24 min at 8 threads): the ground row's change over
the run -0.005 K -> **+0.021 K**, the smoothing passes and the convective adjustment exactly 0 -- what is left is the ground's
own surface balance; `bcTheta`'s pole-row copy also fell to ~0, the row next to the pole no longer being smoothed apart.

**This changes the default: every number in this file from before `5284869` belongs to the old branch.**
Same change as ATHAD `c27ae39`. `cAtmosphereModel.cpp`, helper `damp_wiggles_t`, at both `damp_wiggles(t)` sites
(set-up and moist block). The 1-2-1 de-checkerboard ran along i from the fluid floor, and with the clamped floor
its update at the ground row is T0 += (T1 - T0)/4: every call pulled the ground a quarter of the way to the first
air layer. The ground row is not an air cell -- it carries `MultiLayerRadiation`'s surface balance and
`densities()` hangs the column and the surface pressure from it. With 1 the horizontal passes are unchanged
(ground row included) and the vertical pass starts one row higher, so level `i_topography+1` is the clamped
floor; same k, j, i order as the single call. `=0` makes the old single call, so it restores the old branch by
construction, and the byte check confirms it (2026-11-28, 2 it, 1 thread, checkpoint 2, from scratch;
`panorama_print` stayed 100, so the panorama / sphere / cloudview were NOT among the files compared --
the 13 are the radial / zonal / longitudinal slices, the transfer and plot files and the CSVs): HEAD with `ATM_T_DAMP_GROUND=0` against the binary of `5a209c0` (before the knob), 13 / 13 output files
identical; HEAD at the default against the same binary 1 / 13, so the check sees the knob. Measured here (`ATM_SFC_DIAG` + a stage probe, scratch only, the section above): -1.30 K pole / -1.36 K
equator per moist step against +0.07 / +0.36 K from the radiative blend, the ground and with it the column
falling 4.5 K per 100 iterations. The run with the fix on has not been recorded here.

## `ATM_SFC_COUPLE` -- the ground with a heat capacity against the actual level-1 air (`c873e0d`, 2026-11-28), default 0 = off

Same change as ATHAD `f9e9e5a`. `MultiLayerRadiation.h` (`sfc_couple_on`) and `apply_radiative_heating` in
`cAtmosphereModel.cpp`. WHY: the ground had no working energy balance in the time loop. The Newton step solves
the balance against the RADIATIVE-EQUILIBRIUM air (which `densities()` then overwrites), has no heat capacity,
and the omega_rad = 0.05 blend keeps 5 % of it per call, so the ground relaxed on an iteration count, not on a
time. With 1, in the time loop's call only (other callers of `run()` keep the Newton step):

    ground   C dT_s/dt = SW + geo + Ldown - sigma T_s^4 - H,   H = c_H (T_s - T_1)
             T_1 = the ACTUAL level-1 temperature as it entered; linearised backward Euler over
             tau = dt L_atm/u_0 * ACCEL (stable for any ACCEL; ACCEL -> infinity is the Newton step
             with the actual air)
    level 1  + H dt L_atm/u_0 / (rho_1 cp_1 dz_1)   (real time, not accelerated)

Both are written AFTER the blend, so the blend no longer touches the ground. `ATM_SFC_HEATCAP` [J/m2/K]
default 2.1e8 (a 50 m water layer), `ATM_SFC_ACCEL` default 1. At ACCEL 1 the ground is practically constant
over any affordable run (one iteration is ~0.03 s on `L_atm` here; +180 W/m2 moves it ~1e-8 K per iteration),
so the ACCEL value is part of the decision. Prints its settings once. Measured 2026-11-28 at ACCEL 1
(python/sfccpl_2026-11-28, 200 it from scratch): the equatorial ground holds (358.09 K) where the Newton step
moves it 358 -> 409 K.

**`ATM_SFC_LDOWN`** (with `ATM_SFC_COUPLE=1` only; default 1 since 2026-11-28, 0 restores; ported from ATHAD
`8fdd7a6`; user: "the coupled ground should take its downward longwave from the actual/prognostic air"). 1 = the
coupled ground's Ldown is the down sweep on the temperatures as they ENTERED the routine (the same actual air H
uses), with the call's layer emissivities; 0 = `dn[i_mount+1]` of the radiative-equilibrium column the solve
writes. WHY (measured on ATHAD, python/tskin_2026-11-28, 400 it, `ATM_PROGNOSTIC_T=1 ATM_SFC_ACCEL=1e4`): that
column hangs from the ground, so with 0 the ground cooled its own down-welling flux (equator 1500 -> 1474.5 K,
still falling); with 1 it settles onto the level-1 air (1493.8 K, net -> 0). Byte check here: `ATM_SFC_LDOWN=0`
on the new build = `6796120` with `ATM_SFC_COUPLE=1 ATM_PROGNOSTIC_T=1 ATM_SFC_ACCEL=1e4`, 4 it, 4 threads, 27 of
27 output files (every writer at 2, the restart dump included); the log differs only in the "graupel fall found"
cell, picked by thread order at equal P. MEASURED 2026-11-28 in this tree (python/ldown_2026-11-28, 400 it from scratch, `ATM_PROGNOSTIC_T=1
ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1e4`, 6 threads, ~2.0 h each), L1 (=1) / L0 (=0): NO DIFFERENCE beyond the last
digits -- equator ground 358.15 -> 356.69 K in both, OLR 68.61 / 68.61 W/m2, mean T 354.284 / 354.287 K,
precipitation equal. Here the radiative-equilibrium level-1 air and the actual one agree to < 0.1 K after the
first 100 it (351.86 / 351.86 K), so the two Ldown are the same. The ground's own step is tiny at ACCEL 1e4
(one iteration ~0.03 s, tau = 300 s, net +178 W/m2 gives ~2.5e-4 K per call, i.e. WARMING); the 1.46 K fall,
all of it in the first 100 it, therefore comes from something else that writes the ground row (register
HAD-SURF-BC's open 'what else writes the ground' point).

## `FluidPhase` -- which fluid is where, ocean included (2026-11-28), output only, `ATM_FLUID_PHASE` default 1 (=0: not written)

WHY: this family's ocean (or melt) is a boundary condition on the ground row i = i_topography = 0 (invariant 1:
no topography, no land), never a field, so ParaView showed nothing of it. `FluidPhase` is one categorical value
per point, computed from the state at each write (`Paraview_Atm.cpp`, `fluid_phase_field`), read by no routine,
with the model's own water physics (`SaturationH2O.h`):

| code | where | meaning |
|---|---|---|
| 10 | ground row | liquid-water ocean: T_TRIPLE <= T_s < T_crit and p_s > p_sat(T_s) |
| 11 | ground row | water ice: T_s < T_TRIPLE |
| 12 | ground row | silicate melt (magma ocean): no liquid water possible and T_s >= T_solidus |
| 13 | ground row (and inside the ground) | solid rock |
| 0 / 1 / 2 / 3 | air | vapour only / + liquid cloud / + ice or graupel / + both (condensate > 1e-9 kg/kg) |
| 4 | air | supercritical: T >= T_crit (`isSupercritical`; no liquid can form, the cloud test is skipped) |
| 5 | air | condensate ON THE CAP: cloud or ice >= 0.99 `cloud_cap` (register row COND-CAP-COLUMN) |

`ATM_PHASE_T_SOLIDUS` [K], default 1393 (dry peridotite at low pressure, ~1120 C) -- an assumption that only
this field reads. Written in the panorama `.vts` (all i), the sphere `.vts` (the ground row is the innermost
shell) and the radial (at its level), zonal and longitudinal `.vtk`; not in the cloudview. In ParaView: Threshold
FluidPhase 10..13 on the sphere shows the surface and what it is, 4 the supercritical column, 5 the capped cells.
Not an ocean in the air: the densest cell anywhere in the family is ~0.1 % liquid by volume (cloud_cap 0.05).

**Measured (2 it from scratch, 1 thread, checkpoint 2, panorama_print 2):** surface liquid ocean in all 65 341 points; air vapour (1 472 158), liquid cloud (824 524) and mixed cloud (316 958); nothing on the cap, nothing supercritical.
Byte check (same run): `ATM_FLUID_PHASE=0` against the binary before the field, 16 / 16 output files identical
(panorama, sphere and cloudview included); at the default 16 / 16 identical once the `FluidPhase` array is
removed, 8 files carry it. Scripts and the C arm's output: `python/fluidphase_2026-11-28/`.

## `ATM_SPECIES_3D` -- the eight species in the panorama and the sphere (2026-11-28), output only, default 1 (=0: not written)

The radial / zonal / longitudinal slices have written all eight species (`H2O CO2 N2 CH4 NH3 H2 CO SO2`, mass
fractions from `AtmMixture::split()`, README item 61) since item 61; the panorama and the sphere had only
`WaterVapour` and the raw CO2 tracer, so the six background gases were invisible in 3D. They are now written there
too, same names, same source (`species_q` in `Paraview_Atm.cpp`), same unit. The six are NOT prognostic: a fixed
share `f_bg` of the background q_b = carrier - q_CO2, so they move only with the water and the CO2 (ATHAD_PERID:
`ATM_TRACE_PROG` makes SO2 / NH3 prognostic; CH4, H2, CO stay background, register row PERID-TRACE-SLOW). ~250 MB
more per panorama. Byte check (2 it from scratch, 1 thread, checkpoint 2, panorama_print 2): `=0` against the
binary before, 16 / 16 files identical; at the default 16 / 16 identical with the eight arrays removed (panorama
and sphere carry them); `H2O` = `WaterVapour`/1000 to 5e-9 (the output rounding); the eight sum to 1 - condensate.
Measured here: the column is dry (H2O 0.0164 first air level, 0.0008 top), so the six change by ~2 % with height (SO2 0.01737 -> 0.01766).

## `ATM_GROUND_PROBE=1` and `ATM_CONV_ADJ_GROUND` -- what wrote the ground row, and the fix (2026-11-29)

**`ATM_CONV_ADJ_GROUND` is DEFAULT 1 (=0 restores); every number in this file from before it belongs to the old
branch** where the convective adjustment runs (`ATM_PROGNOSTIC_T=1`; on the default prescribed branch the byte check below
sees no change in 2 iterations). Ports of ATHAD `10fdd0b` (the probe) and `1e590bf` (the fix). Register row HAD-SURF-BC.

`ATM_GROUND_PROBE=1` (print-only, default 0; `cAtmosphereModel.cpp`, `groundProbe()`) snapshots `t` at i = 0 at 22 named
stages of the time loop and sums, per stage, the change since the previous stage (cos-lat mean, equator k = 0, 90N k = 0).
`ConvectiveAdjustment.h` started its column at `i0 = 0` and wrote it back, so the ground row was mixed into the first
air segment; it now starts at the first air row, `i0 = i_topography + 1`, and that layer's lower face is the ground.

**Measured** (python/gprobe_2026-11-29 and caground_2026-11-29/probe; 100 it from scratch, `ATM_PROGNOSTIC_T=1
ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1e4` -- the 11-28 setup in which the ground fell 1.46 K -- on `ATM_PS_FIXED=1`, 24 threads,
11-13 min each), change of the ground row over the run, cos-lat mean:

| stage | before | with the fix |
|---|---|---|
| `ConvectiveAdjustment` | **-1.668 K** | **0** |
| horizontal `damp_wiggles_t` passes | -0.031 K | -0.025 K |
| the coupled surface balance | +0.022 K | +0.021 K |
| total | **-1.678 K** | **-0.005 K** |

`bcTheta` rewrites the pole row only (+2.0 / +0.7 K at 90N, zero weight in the mean). The adjustment otherwise unchanged
(100 % of columns, enthalpy drift 5e-16). **Byte check** (caground_2026-11-29/bytecheck.sh, 2 it from scratch, 4 threads,
every writer at 2): `ATM_CONV_ADJ_GROUND=0` against the binary before the knob, 16 / 16 output files identical; the
default ALSO 16 / 16 -- on the prescribed default branch the adjustment does not reach the ground in 2 iterations.

## `ATM_PS_FIXED` -- the column anchored to p_0, not to the surface temperature (2026-11-29), DEFAULT 1, =0 restores

**This changes the default: every number in this file from before it belongs to the old branch.** `ThermoAtm.h`,
`densities()`, the surface anchor of the hydrostatic integration. It was `p_prev = 1e-2 r_air R_mix T_s`, which holds
the surface DENSITY fixed and lets the surface pressure -- and with it the column's air mass -- follow the ground
temperature; ATHAD found the same defect in its item 19 and anchors to `p_0` since. Now `p_prev = p_0` (12 500 hPa).
The user's decision, on the measurement below. Register row PERID-TRACER-DRIFT.

**Measured** (python/psfix_2026-11-29, 20 it from scratch, `ATM_TRACE_PROG=1` with both sinks off and
`ATM_TRACE_BUDGET=1`, 24 threads, ~3 min each): column air mass drift **+1.437 % -> +0.039 %**; the SO2 tracer column
2217.7 -> 2249.4 kg/m2 (**+1.43 %**, the air mass exactly) against 2229.4 -> 2230.1 (**+0.03 %**). In the tracer budget
the `densities()` share goes +21.77 -> -9.13 kg/m2 and the BC passes stay at +8.87 / +8.78, so the residual is two
shares of opposite sign that cancel; whether they are related is not shown. The CO2 monitor (a mass-weighted MEAN q,
which divides by the air mass) barely moves, +0.0726 -> +0.0582 %: it was never measuring a column. The anchor also
moves the starting column by 0.5 % (2217.7 against 2229.4 kg/m2 SO2 at the first print).
Byte check (psfix_2026-11-29/bytecheck.sh, 2 it from scratch, 4 threads, every writer at 2, panorama included): the new
binary with `ATM_PS_FIXED=0` against the knob binary unset (the old anchor; the knob's only code is a ternary around the
old expression -- no pre-knob binary was kept), 16 / 16 output files identical; the new default against the same, 1 / 16.

## `ATM_PRECIP_DIMENSIONAL` and `ATM_MELT_LIMIT` (2026-11-30), BOTH DEFAULT 1, =0 restores; probes `ATM_CLOUD_PROBE` / `ATM_RATE_PROBE`, default 0

**This changes the defaults: every number in this file from before it belongs to the old branch** (`ATM_PRECIP_DIMENSIONAL=0
ATM_MELT_LIMIT=0`). In this tree only: ATHAD and ATHAD_COND keep `ATM_PRECIP_DIMENSIONAL` off and do not have `ATM_MELT_LIMIT`.
Byte check of the flip (python/defaults_2026-11-30, 2 it from scratch, 4 threads, every writer at 2, against `ff6082e`): new with
both `=0` = old unset, 16 / 16 files; new unset = old with both `=1`, 16 / 16; control, new unset against old unset, 9 / 16.

- **`ATM_PRECIP_DIMENSIONAL`**: the collection and melting kernels read the precipitation flux in kg/(m2 s) instead of the flux
  divided by its surface value, which made it ~1 in the lower column and inflated the rates (comment in `ThreeCatIceScheme.h`).

- **`ATM_CLOUD_PROBE=1`** (`1675dc1`, print-only): T, vapour, cloud, ice and c/q_sat after every stage of the time loop, levels
  1-8, equator mean. Byte check (2 it, 4 threads, every writer at 2): 16 / 16 output files identical with it off and on.
- **`ATM_RATE_PROBE=1`** (`680af84`, print-only): every ice-scheme rate before the `S_max` cap, with its inputs, same levels;
  since `ff6082e` also the fluxes, the melt and S_r / S_s / S_g after the flux update. Byte check 16 / 16 off and on.
- **`ATM_MELT_LIMIT=1`** (`ff6082e`, `ThreeCatIceScheme.h`; needs `ATM_PRECIP_BANDS`, default on). Without it, melting has no supply
  limit and is not taken out of the falling snow and graupel, so the same snow melts again at every warm level. With it, at or
  above 0 C: melt <= the flux entering the cell, the rest goes back to `S_s` / `S_g` and out of `S_r`, and the melted flux is
  not passed down. Byte check of `ff6082e`, where it was still
  default 0: unset 16 / 16, unset + rate probe 16 / 16, `=1` 9 / 16 (control).

**Measured, both with `ATM_PRECIP_DIMENSIONAL=1`** (python/melt_2026-11-30, 20 it, 24 threads, knob 0 -> 1): snow / graupel at
equator levels 1-8 259 / 34 -> 0 mm/d; the saved RK4 temperature there -0.004 .. -0.021 -> 0.000 K per iteration.

**The dip below saturation at ~1-3 km does not form with both knobs on** (python/dip_2026-11-30/P2 against
python/subsat_2026-11-30/P0: same config and settings, 200 it, 24 threads, `ATM_PROGNOSTIC_T=0 ATM_SFC_COUPLE=1` at ACCEL 1; P0 has
both off and ran on an earlier binary, the steps between covered by 2-iteration byte checks; P2 took 21 min). Equator mean, it 200:

| level (height) | c/q_sat after `densities()`, P0 | P2 | T after RK4, it 1 | P0, it 200 | P2, it 200 |
|---|---|---|---|---|---|
| 2 (1.0 km) | 0.870 | 0.998 | 350.0 K | 341.2 | 350.0 |
| 3 (1.6 km) | 0.832 | 1.013 | 346.7 K | 324.5 | 346.7 |
| 4 (2.2 km) | 0.867 | 1.047 | 343.0 K | 315.4 | 343.1 |
| 8 (5.2 km) | 1.140 | 1.071 | 324.8 K | 304.4 | 324.9 |

In the printed equator column (k = 0) the excess above saturation shrinks too, at 11.7 km 3.6 -> 1.07 and at 14.6 km 22.9 -> 2.9
times saturation, but not in the 221 K top (18 km: 34 -> 39). **What this does not show:** the two knobs were not separated; P2
stays near its starting state, which does not make it a correct climate; RK4 still starts from saved copies that miss the moist block's
changes (register row HAD-RK-BASE); rain is at `P_max_flux` everywhere, so the printed 259.2 mm/d is the cap, not a rainfall;
RK4's water and heat terms are still scaled inconsistently (HAD-S-RATES); the water drift against frozen weights is -2.64 %,
nearly all in the first 20 iterations (it 20 -> 200: -2.635 -> -2.639 % in P2, -2.64 -> -2.78 % in P0), cause not known.

## The cold start: `t_skin` 221.08 K, `c_h2o_dry_top` 1.3e-5, `ATM_TRAP_BORDER` default 1 (2026-11-30)

**This changes the default start: every number in this file from before it belongs to the old start** (`<t_skin>262.91`,
`<c_h2o_dry_top>0.000759` in the config with `ATM_TRAP_BORDER=0` restore it). 262.91 K was the skin fixed point without item 67's 1/2; the model
relaxes to 221.08 K, the water did not follow. Byte check (python/border_2026-11-30, 2 it, 4 threads, every writer at 2):
old values in the config + `ATM_TRAP_BORDER=0` against `9227f00` 16 / 16; both tags left out (compiled defaults) against the
new values 16 / 16; `ATM_WATER_PROBE=1` 16 / 16; control, `ATM_TRAP_BORDER=0` with the new values 3 / 16. Runs N (1.5e-5, no
border) and O below are python/coldstart_2026-11-30, N2 (the new defaults) python/border_2026-11-30. `make test` passes (the cold-trap checks were rewritten).

**Cause of the excess water below ~265 K** (python/drytop_2026-11-30, 2 x 2, 20 it, 24 threads, both rate fixes on,
`ATM_SFC_COUPLE=1`): the warm START, not the floor. At 18 km, equator, it 20: 37.7x saturation with the warm start, with or
without the floor; with the cold start the printed q is 0.0000 (4 decimals). At 14.6 km 2.9 -> 1.1 (cold start, floor of
no effect). Not removed in the warm case because SaturationAdjustment gets RK4's saved state (255.3 K) and not
`densities()`' 221.3 K (register row HAD-RK-BASE). This repairs the start only.

**Water lost per SaturationAdjustment call** (`ATM_SATADJ_DIAG=1`, mm of global-mean column water, of ~1440; O = old start,
N = new start, 20 it, 24 threads; the values at it 20):

| | fade (c, cloud, ice x alpha) | cold_delete (cloud, ice below `t_00`) | phase_split (makes water) | net |
|---|---|---|---|---|
| O | -0.166 | 0 | +0.061 | -0.105 |
| N | -0.515 | -0.115 | +0.0004 | -0.630 |

RK4 undoes these in the loop: the post-RK4 drift goes -2.5432 -> -2.5438 % from it 10 to 20 in N, where five calls of
0.044 % would be 0.22 %. They must be fixed BEFORE HAD-RK-BASE, or they become real. The set-up call's net loss (O -0.050, N -0.315 mm)
is before the drift reference and not in the drift.

N2 is like N (fade -0.514, cold_delete -0.121, net -0.635 mm) and its printed equator column at levels 8-25 equals N's.

**`ATM_TRAP_BORDER`** (default 1, `=0` restores; `densities(true)`, set-up only; the user's point): `q_sat` at the pressure where
the adiabat reaches `t_skin`, per column, goes into the running minimum of `q_sat`, so it limits the water above; from the first
model level at `t_skin` the limit was 1-43 % too high and jumped with the level number. Offline values: 1.81e-5 kg/kg at the
equator (0.752 bar) to 1.31e-5 at the pole (1.036 bar).
**BUT THE SET-UP FADE THEN REMOVES ~95 % OF IT:** `clampAndFade` multiplies c by alpha = 0.047 at 221.08 K, so the
written starting H2O at level 20 (21.9 km, k = 87) is 9.4e-7 at the equator (border on; off 1.06e-6) and 6.4e-7 at the pole:
0.052 and 0.049 of the border values. The top now starts ~20x too dry for its own cold trap, where the old start was far too
wet. The drop at 18 km in the cold-start runs is therefore part condensation, part this deletion. Fix the fade first.

From the zonal slice (k = 87, 8 decimals; python/preview_2026-11-30, it 20, equator; e/p_sat, old start / new start): 13.1 km
1.34 / 1.18, 14.6 km 2.93 / 1.24, 16.2 km 13.0 / 1.19, 18.0 km 39.5 / **0.26** (these replace the rounded log values above).
At 21.9 km the new start has ~2e-8 kg/kg, ~900x below the border value: the slice follows the moist block, and the starting
9.4e-7 times the fade at ~218 K (0.026) is 2.4e-8 (calculated; not traced at that level).

**The ~2.5 % drift: 90 % of it is `waterVapourEvaporation()` at set-up, MEASURED** with `ATM_WATER_PROBE=1` (print-only, default 0:
the water budget before and after that routine, at set-up and in the loop; run N2). Drift against frozen weights: 0.0000 %
before, **-2.2894 % after**; post-RK4 -2.543 % at it 10 and 20. It cuts c to saturation at levels 1-3 (`n_spread` = 3,
`std::min(..., q_s_i)`), with no counterpart; levels 1-3 each change by about -9.4e-5 kg/kg of the global mean, level 0 gains.
The reference is taken just before. In the loop the same routine adds +0.059 % per call, which RK4 drops. The remaining
0.25 % by it 10 is not attributed.

**Why levels 1-3 are above saturation there (calculated, NOT tested):** the set-up sweep is moist from the ground (level 1
355.36 K = 358.15 - 5.705 K/km x 490 m, as in the rate probe's call 1). `densities()` is called again after the moist block
and is DRY in the first layer (353.08 K = 10.349 K/km), so the air is 2.3 K colder at level 1 and already holds too much
water. The likely switch: `damp_wiggles(c)` includes the ground row, c(0) = (3 c0 + c1) / 4 = 0.988 of saturation, just under
the 0.99 the moist branch needs. The printed columns stay dry in the first layer through it 200. Register row PERID-FIRST-LAYER.

## `ATM_MOIST_CLOUDY`, `ATM_C_DAMP_GROUND`, `ATM_SAT_KEEP_GROUND` (2026-11-30), ALL THREE DEFAULT 1, =0 restores: use them only together

**This changes the defaults: every number in this file from before it belongs to the old branch** (all three `=0`). This tree
only. `ATM_C_DAMP_GROUND` alone is worse than off; the first two without `ATM_SAT_KEEP_GROUND` warm the ground. Byte check of the
flip (python/defaults3_2026-11-30, 2 it, 4 threads, every writer at 2): all three `=0` against `01e5950` 16 / 16; unset against
all three `=1` on X3's program 16 / 16; control (unset against `01e5950`) 1 / 16. `make test` passes.
The measurements below were made while they were default 0.


- **`ATM_MOIST_CLOUDY=1`** (`ThermoAtm.h`, `densities()`): vapour + cloud + ice >= q_sat also counts as saturated; the 0.99
  vapour test stays.
- **`ATM_C_DAMP_GROUND=1`** (`cAtmosphereModel.cpp`, `damp_wiggles_c`): the smoothing of c as before, then the ground row is put back.

Byte checks (2 it, 4 threads, every writer at 2, against `01e5950`): each unset 16 / 16; controls `ATM_C_DAMP_GROUND=1` 1 / 16,
`ATM_MOIST_CLOUDY=1` 3 / 16. 2 x 2, 20 it, 24 threads, new start, both rate fixes, `ATM_SFC_COUPLE=1` (python/cground_2026-11-30
G0 / G1, python/moistcloudy_2026-11-30 X0 / X1, slices of G0 / G1 from python/preview_2026-11-30; `slices.py`). Latitudes (of 181,
slice k = 87) with a dry layer below 6 km, and the equator's e/p_sat at it 20; drift against frozen weights:

| | G0: both off | G1: ground | X0: cloudy | **X1: both** |
|---|---|---|---|---|
| dry latitudes, start / it 20 | 181 / 181 | 124 / 181 | 0 / 61 | **0 / 0** |
| e/p_sat at 5.2 / 11.7 km | 1.07 / 1.10 | 1.16 / 1.47 | 1.13 / 1.38 | **0.98 / 0.97** |
| e/p_sat at 14.6 / 16.2 km | 1.24 / 1.19 | 2.26 / 2.87 | 2.00 / 2.47 | **1.05 / 1.09** |
| drift after the set-up sea step | -2.289 % | -0.713 % | +0.221 % | **+0.095 %** |
| drift after RK4, it 20 | -2.544 % | -0.823 % | +0.070 % | **-0.016 %** |

X0 starts moist everywhere, but at it 20 61 latitudes, the equator included, are dry in the lowest layer: its ground cloud prints
0.0000 there, so the cloudy test has nothing to count (the ground row's smoothing is still on). In X1 the vapour after
`densities()` is 0.4-2 % below saturation at levels 1-8 (cloud present; 20 it: level 8 0.983 -> 0.980, T +0.07 K), a slow change
that 20 iterations cannot judge. The cold top is NOT fixed (the fade).

**200 it with the first two on (python/moist200_2026-11-30/X2, 24 threads, 1282 s): no dry layer, but NOT steady.** No
latitude of the slice is dry at it 0 / 50 / 100 / 150 / 200 and RK4's saved state holds (T within 0.03 K over it 20-200),
but the ground warms linearly, 358.15 -> 358.80 K at the equator, and `densities()` hangs the column from it: level 8 327.85 ->
328.61 K and c/q_sat 0.980 -> 0.947 (it 20 -> 200; cloud unchanged), e/p_sat at 11.7 km 1.02 -> 0.90 (it 0 -> 200). Drift after
RK4 -0.016 -> +0.225 % (cause not found), OLR 137.3 -> 138.0 W/m2. No part of this had levelled off.
**The ground is warmed by `SaturationAdjustment`** (`ATM_GROUND_PROBE=1`, python/groundwarm_2026-11-30, 20 it): with both
settings on it adds +0.068 K at the equator (+0.049 K cos-lat mean, +0.030 K at 90N) and every other stage 0; with both off
every stage, this one included, is 0. Its Newton loop starts at i = 1, but `clampAndFade()`'s supersaturation removal runs
from i = 0 and gives its latent heat to the ground row, which nothing resets. Likely source (not tested): the sea step
brings c(0) back toward saturation, and the smoothing that used to lower it is off there.

**`ATM_SAT_KEEP_GROUND=1`** (`SaturationAdjustment.h`): the ground row's temperature is saved before `clampAndFade()`
and put back after it; its water is condensed as before, the air rows do not change within the call. NOT COUNTED: that latent heat
(~3e-6 kg/kg per call) belongs in the sea's own balance. Byte check (python/keepground_2026-11-30, 2 it, 4 threads, every writer
at 2): all three off against `01e5950` 16 / 16; the two moist settings on, this one unset, against `792e490` 16 / 16; control,
all three on against the two, 1 / 16. Ground probe, 20 it, all three on: every stage 0.

**200 it with ALL THREE on (X3, same folder, 24 threads, 1295 s, no NaN) is steady up to ~12 km** (X2 = the two moist settings only):

| | X2, it 20 -> 200 | X3, it 20 -> 200 |
|---|---|---|
| ground, equator (it 0 -> 200) | 358.15 -> 358.80 K | 358.1500 -> 358.1500 K (all latitudes within 1e-5 K) |
| level 8: T after `densities()` / c / q_sat | 327.85 -> 328.61 K / 0.980 -> 0.947 | 327.76 -> 327.76 K / 0.984 -> 0.985 |
| drift after RK4 | -0.016 -> +0.225 % | -0.1620 -> -0.1664 % |
| OLR | 137.33 -> 138.00 W/m2 | 137.17 -> 137.16 W/m2 |
| dry latitudes of the slice, it 0 / 50 / 100 / 150 / 200 | 0 in all | 0 in all |

Cloud at levels 1-8 stays within 0.3 %. e/p_sat over all latitudes at levels 1-14 (0.5-11.7 km) is 0.973-1.105 at it 200.
NOT steady higher up: at the equator e/p_sat still rises slowly between it 50 and 200, 1.009 -> 1.013 at 13.1 km, 1.075 -> 1.080
at 14.6, 1.122 -> 1.128 at 16.2, 0.928 -> 0.936 at 18.0 km; cause not found (the cold fade acts there).
What it does not show: 200 it are ~6 s of model time (0.0314 s each) on a prescribed profile close to its start, so this is
not a converged climate; c stays 0.3-1.5 % below saturation at levels 1-8 with cloud present (HAD-RK-BASE); the fade still
dries the top (2e-8 kg/kg at 21.9 km); rain was not looked at here; what remains of the -0.16 % drift (there by it 20) is mostly in level 0.

## `ATM_SAT_KEEP_COLD` -- SaturationAdjustment no longer deletes water in cold air (2026-12-01), DEFAULT 1, =0 restores

**This changes the default: every number in this file from before it belongs to the old branch** (`ATM_SAT_KEEP_COLD=0`).
Byte check of the flip (python/keepcold_2026-12-01/flip, 2 it, 4 threads, every writer at 2): `=0` against `b9a3d8a` 16 / 16;
unset against `=1` on `8c45369`'s program 16 / 16; control (unset against `b9a3d8a`) 3 / 16. `make test` passes. The
measurements below were made while it was default 0.

Register rows PERID-DRY-TOP, PERID-FIRST-LAYER, HAD-RK-BASE. This tree only. `SaturationAdjustment.h` deleted water in two places, with no
counterpart (`=0` still does); `=1` stops both:

- **the fade** (`clampAndFade`): c, cloud and ice times alpha(T), 0.047 at 221 K. Not needed as a limit: the supersaturation
  removal just above it already cuts c to `q_sat` and puts the excess into cloud / ice with its latent heat.
- **`cold_delete`** (`adjustSaturation`): cloud = ice = 0 below `t_00` = 236.15 K. Ice belongs there; liquid is frozen by the ice
  scheme (`S_c_frz`, below the same 236.15 K, heat of fusion through RK4). Freezing it here too would count it twice.

`alpha_entry` (`ATM_SAT_NO_ALPHA`), the `cloud_cap` clips and the phase split are unchanged. The same cut-offs in `valueLimitationAtm()`
and `init_vapour_cloud()` are never called.

**Byte check of `8c45369`, default 0 there** (python/keepcold_2026-12-01, 2 it, 4 threads, every writer at 2, against `b9a3d8a`): unset 16 / 16, control `=1` 3 / 16.
**Measured** (same folder, `cmp.py`; 20 it from scratch, 24 threads, `ATM_SFC_COUPLE=1` at ACCEL 1, `ATM_PROGNOSTIC_T=0`, ~160 s each,
no NaN; F0 off, F1 `=1`, F2 `=1` + `ATM_SAT_PHASE_AVAIL=1`):

| | F0 | F1 | F2 |
|---|---|---|---|
| SaturationAdjustment net at it 20, mm per call | -0.360 | +1e-6 | 0 (1e-15) |
| of it fade / cold_delete / phase_split | -0.333 / -0.029 / +0.0021 | 0 / 0 / +1e-6 | 0 / 0 / 0 |
| set-up call, net (before the drift reference) | -0.287 | +0.086 (phase_split, the same in F0) | 0 |
| H2O at 21.9 km, equator, start / it 20 [kg/kg] | 9.4e-7 / 2e-8 | 2.003e-5 / 2.02e-5 | as F1 |
| e/p_sat at it 20, equator, 14.6 / 16.2 / 18.0 km | 1.07 / 1.12 / 0.93 | 1.11 / 1.32 / **1.99** | 1.10 / 1.30 / 1.97 |
| post-RK4 / post-moist drift, it 20 | -0.1620 / -0.1611 % | -0.1620 / -0.1398 % | -0.1620 / -0.1398 % |
| OLR at it 20 | 137.17 | 136.90 | 137.26 W/m2 |

The top keeps its cold-trap water: 2.003e-5 (equator) and 1.388e-5 (86 deg), against the offline border values 1.81e-5
(equator) and 1.31e-5 (pole). The ~11 % at the equator is not explained; the fade hid it (9.4e-7 = 0.047 x 2.003e-5).
Levels 1-8: T the same to 1e-4 K (as written), vapour to 2.5e-4 (relative); no dry latitude; the ground probe is 0. The
OLR differences (-0.20 / +0.07 %) are below what this family quotes. `phase_split` did NOT grow with the cold cloud kept, so
`ATM_SAT_PHASE_AVAIL` is not needed for this fix and stays off.

**What it uncovers, not fixed here:**

- **Supersaturation at 13-18 km (equator), 12-16 km (86 deg).** It is there at the start (equator 1.18 / 1.44 / 2.22 at 14.6 / 16.2 /
  18.0 km). CALCULATED, not tested by a run: one 1-2-1 pass in height over the saturated profile gives the written vapour
  to 0.7 % at those three levels, and at 86 deg to 1 % at two levels and 5 % at 16.2 km, next to the trap. `damp_wiggles_c` runs right
  after the adjustment, and q_sat falls 2.5-6 fold per level there (equator). In the loop RK4 drops what the adjustment takes out (HAD-RK-BASE).
- **The moist block gains ~0.022 % of the water per call** (post-RK4 to post-moist, F1 and F2), which is NOT SaturationAdjustment. In F0
  its -0.025 % hid it (+0.0009 % net). Cause not found; `damp_wiggles` (1-2-1 in level number, no layer-mass weights) is one candidate.
  RK4 drops it today. With HAD-RK-BASE fixed, ten calls would be +0.2 % per 20 it if it stayed that size: attribute it before that fix.

What it does not show: 20 it say nothing about the slow rise at 13-18 km, and RK4 still drops this routine's direct changes
in the loop, so the main effect is on the starting state.

## The melting layer, measured (2026-12-01): `ATM_RATE_PROBE_I` / `_J` (print-only); `ATM_PRECIP_PROBE` DEFAULT 1, =0 restores

**`ATM_PRECIP_PROBE` is a changed default (this tree only): every number in this file from before it, run R below included,
belongs to the old branch** (`=0`). Byte check of the flip (python/precipprobe_2026-12-01, 2 it, 4 threads, every writer at 2,
against `ae2226a`'s program): `=0` against it unset 16 / 16; unset against it with `=1` 16 / 16; control, unset against unset,
4 / 16. `make test` passes. Everything below was measured while it was default 0.

Register row HAD-S-RATES. `ATM_RATE_PROBE_I=<i>` (default 1) is the first of the probe's 8 levels, `ATM_RATE_PROBE_J=<j,j,..>` (default
the equator) its rows; new lines: p, ice saturation at T, saturation at 0 C. Byte check (python/meltlayer_2026-12-01, 2 it, 4
threads, every writer at 2, against `e78e331`): unset 16 / 16, probe on 16 / 16. `make test` passes. Run R: 20 it, 24 threads, 178 s,
no NaN, all defaults, `ATM_SFC_COUPLE=1` at ACCEL 1, `ATM_PROGNOSTIC_T=0`; levels 11-18 at 0, 30, 60 and 86 N (`read.py`, `icon.py`).

- **There is no graupel.** Flux 0 at all four rows and all printed calls, 0 in the whole slice k = 87 at it 20, "no graupel
  fall" at every call; `S_g_dep` = 0 at the probed cells. The graupel factor (negative above 1.96 bar) multiplies zero
  today. Cloud graupel reaches 1e-5 g/kg. `S_g` > 0 (`S_csg`) in the last cell below 0 C makes no flux: `prod_g` is
  gated on the temperature of the cell BELOW, which is warm.
- **Nothing is near the rate cap** (1 g/(kg s)): largest |S| 0.021 in the probed cells, 0.022 in the slice at it 20. The
  paired caps have nothing to act on in this run.
- **Snow arrives at its flux cap (259.2 mm/d)** and all of it melts in the first warm level (call 10).
- **The rates use snow that is not there.** `iter_prec_end` = 2, but the exit test reads the rain at level 23 (~29 km, always 0), so
  there is ONE pass, and it reads the snow flux that `damp_wiggles` smoothed after the previous call. At call 10 the two warm levels
  use 194.4 and 64.8 mm/d (3/4 and 1/4 of the cap) where 259.2 and ~0 arrive. In the lower one `S_s_shed` (cloud to rain) is
  ~85 % of S_r, and `S_s_dep` takes -0.8 to -1.1e-3 g/(kg s) from that snow and sets the sign of S_v. `ATM_PRECIP_PROBE=1` (surface test,
  default 0 then, 1 now) gives a second pass on unsmoothed fluxes: tested, below.
- **Against ICON** (release-2024.01, `gscp_graupel.f90`; our printed `S_s_dep` is reproduced from the probed values, to 1 % where it
  is nearly zero): the driver q_v - q_sat(0 C) is POSITIVE in all 8 warm cells with snow, so ICON turns +4.1 to +6.9e-4 g/(kg s)
  (same snow) of vapour into rain, where this code has -1.1e-3 to +5e-6, negative in 7 of the 8. With only the
  constant corrected (2.41897 -> 0.241897) it would be -1.5e-4 to +8e-7: the driver matters as much as the constant. ICON's term
  is 2-3 % of S_r in the upper warm level, 6-7 % in the lower.

**`ATM_PRECIP_PROBE=1` tested (run P = R + this setting, same program, 166 s, no NaN; `cmp_P.py`, `mismatch.py`; default 0 then).** Call 10:

| | R (0) | P (1) |
|---|---|---|
| snow used / arriving, equator, upper warm level (11.7 km) | 194.4 / 259.2 mm/d | 259.2 / 259.2 |
| same, lower warm level (10.4 km) | 64.8 / ~0 | 0 / 0 |
| S_r, lower warm level, equator | 1.04e-2 g/(kg s) | 1.87e-3 |
| S_r, upper warm level, equator | 1.94e-2 | 2.51e-2 (more snow, the amount that arrives) |
| S_v, lower warm level, equator | +8.5e-4 | -2.2e-4 (the sign changes) |
| sum of \|used - arriving\|, 4 rows, levels 11-18: warm / cold cells | 518 / 477 mm/d | **0** / 353 |
| largest single cold-cell difference | 62.5 mm/d | 132 (equator, 14.6 km) |

The lower warm level's S_r falls 80-82 % at all four rows. ABOVE the freezing level two passes are not converged: the sum is 26 %
lower but the largest cell is worse, and the slice's snow flux differs from R's by up to 107 mm/d (`iter_prec_end` = 2; more passes not
tested). Largest rate in the slice 0.028 of the cap of 1; no graupel flux. In 20 it the slice's T moves by 9e-6 K and the vapour by 4e-7 kg/kg
at most; OLR (136.90), the drift and the surface rain (at its cap) are the same to the printed digits, the drift to 1e-4 %.

Not shown: other longitudes at those levels, a longer run, or what the ICON formulas do. Rain stays at its flux cap.

## `ATM_SNOW_MELT_ICON` -- snow above 0 C as in ICON (2026-12-01), DEFAULT 1, =0 restores

**This changes the default (this tree only): every number in this file from before it belongs to the old branch** (`=0`).
Byte check of the flip (python/iconsnow_2026-12-01/flip, 2 it, 4 threads, every writer at 2, against `02d4592`'s program): `=0` against
it unset 16 / 16; unset against it with `=1` 16 / 16; control, unset against unset, 5 / 16. `make test` passes. The tests
below were made while it was default 0.

Register row HAD-S-RATES. `ThreeCatIceScheme.h`; source: ICON `gscp_graupel.f90`, release-2024.01-public (COSMO not read). Needs
`ATM_MELT_LIMIT` and `ATM_PRECIP_BANDS` (both default on), else it does nothing. With d0 = q_v - q_sat(0 C), and X the snow factor:

- **melting, T > T_0 - 3339.5 K d0:** rate (31282.3/p + 0.241897) d0 X (was 2.41897, and q_v - q_ice at the AIR temperature).
  d0 >= 0: vapour -> rain (`S_conr`), the snow only melts. d0 < 0: the snow evaporates, taken out of the melting.
- **no melting:** (0.28003 - 0.146293e-6 p) (q_v - q_sat,water(T)) X. The old branch for this could not be reached: its
  `t_crit` is never above `t_0`.
- evaporation is limited by the snow arriving in this pass (`ATM_MELT_LIMIT`'s supply), and what melts or evaporates leaves the
  flux passed down. Each correction goes to S_v, S_s and S_r together. The heat (lv and ls in RK4) was only checked by reading.

q_sat(0 C) is this model's mass fraction; ICON's, built from the air density, is larger by T/T_0 (2-7 % in the probed warm cells
with snow). Graupel is unchanged, its factor included. The probe has four new lines (`S_conr`, applied snow deposition, `FINAL S_v`,
the sum of all S).

**Tests** (python/iconsnow_2026-12-01, `run.sh`). Byte check, 2 it, 4 threads, every writer at 2, against `0fec1ba`: unset 16 / 16, control
`=1` 5 / 16. `make test` passes. d0 is positive in every probed warm cell with arriving snow at call 10, so the normal runs do not reach the
evaporating and the non-melting case: two scratch programs force them (`bin_forced_*`, tests only; `forced.py`). They reach
8 and 15 warm cells with evaporation; the supply limit acts in both; in all probed warm cells the sum of all S is at most
4e-16 of the largest rate, and no more snow leaves than arrives.

**20 it, 24 threads, I0 (off) / I1 (on)** (R's settings on the new defaults, 164 / 156 s, no NaN; `cmp.py`). Call 10, the warm cell with
arriving snow at each of the four rows (p 2.2-3.2 bar):

| | I0 | I1 |
|---|---|---|
| snow deposition applied, 4 cells [g/(kg s)] | -5.6e-4 .. +6.5e-6 | 0 |
| vapour to rain (`S_conr`) | - | +5.0e-4 .. +7.9e-4 |
| S_v, equator | +1.4e-4 | -9.2e-4 |
| snow lost (melting + evaporation), equator | 9.0e-4, 1.5 x what arrives (6.0e-4) | 6.0e-4, = what arrives |
| S_r | | +2.2 to +3.0 % |

So the old code took more snow out of the rates than arrives (3 of the 4 cells), because its evaporation was not limited. Largest rate in the
slice 0.029 of the cap of 1; no graupel flux. Over 20 it the slice's T differs by at most 1.1e-5 K, vapour by 5.7e-7 kg/kg and cloud
water by 5.9e-4 g/kg (level 2, far from the snow; not attributed, no noise floor was run here); OLR (136.90) is the same, the printed drift to
1e-4 %, and the surface rain is at its cap in both.

Not shown: that ICON's fits hold at these pressures or in CO2, natural cases of the two forced branches, a longer run. RK4 still
scales heat and water differently (the next part of step 2).

## Heat and water scaling of the ice-scheme rates: the units (2026-12-01; the code is in the next section)

Register rows HAD-S-RATES (step 2, last part) and HAD-TIME. python/scaling_2026-12-01/scaling.py, no run: code reading + the equator
column of iconsnow_2026-12-01/I1 (k = 87, it 20). With one time unit T, a rate S [1/s] belongs in RK4 as

    water (c, cloud, ice, graupel: stored in kg/kg)   T S             the code has  r_humid S
    heat  (t = T/t_0)                                 T L S/(cp t_0)  the code has  (r_humid/c_0) L S/(cp_l t_0)

`r_humid` [kg/m3] stands where T [s] belongs, and heat has an extra 1/c_0 = 47.2: it is 47.2 x too large for the water moved at
EVERY level. Both fall with the air density.

**WHICH T? THE CODE USES TWO.** Horizontal transport (the planet's radius in units of `metricShellLength()`, 120 km) and Coriolis use
**B = shell/u_0 = 15000 s, 0.600 s per iteration**. `ATM_SFC_COUPLE` and `coeff_MC_*` use **A = L_atm/u_0 = 785.9 s, 0.0314 s**.
B/A = 19.1. Vertical transport fits neither: the legacy `exp_rm` gives a length of 10 km at the ground to 118 km at the top
(`checkRadialMetric`, HAD-METRIC). **Every "seconds of model time" in this file uses A** (200 it = 6 s); for horizontal
transport and Coriolis it is 120 s, and 500 it are 300 s, not 16 s. The earlier "water 0.018, heat 0.85 of the consistent value" also used A.

| level (height) | water now, share of A / of B | heat now, share of A / of B |
|---|---|---|
| 3 (1.6 km) | 0.0176 / 0.00092 | 0.83 / 0.043 |
| 8 (5.2 km) | 0.0115 / 0.00060 | 0.54 / 0.028 |
| 14 (11.7 km) | 0.0049 / 0.00026 | 0.23 / 0.012 |
| 17 (16.2 km) | 0.0025 / 0.00013 | 0.12 / 0.0063 |

**What it would do** (equator, levels 1-39, the it-20 rates HELD FIXED, so upper estimates, not forecasts): vapour 1321 mm, cloud water
184 mm, ice 0.5 mm; the rates take -0.793 mm/s out of v + c + i + g (the six rates sum to -2e-8). Over 500 it: -0.13 mm now, -12.5 mm
with A, -238 mm with B, more than the cloud there is. At its rate the cloud lasts ~18 s at 11.7-14.6 km and ~350 s at 0.5-9 km.
Heating: at most 1.8e-4 (A) / 3.4e-3 (B) K per iteration (13.1 km).

**Two things to settle with it.** (1) The rates turn 68 500 mm/d into rain and snow here, but the surface rain is
P_max_flux, 259.2 mm/d: the cap discards the rest. Today RK4 hardly removes that water from the air; with the right scaling it would, and
~99.6 % would be in no printed precipitation. (2) HAD-RK-BASE: RK4 drops the condensation that refills the cloud and
gets it only through S_c_c, so the drain could be too fast until step 3. Not changed by the scaling: lv is 2.52e6 at all T
(the model's own L(T) is 8-10 % lower at 0.5-4 km), ls is constant, cp is the constant 947.9.

## `ATM_RATE_SCALE` -- the ice-scheme rates in RK4's own time unit (2026-12-01), default 0 = off; the precip-cap line

Register rows HAD-S-RATES, HAD-RK-BASE. The units are in the section above. `=1` (`RHS_Atm_Turb.cpp`): water T S, temperature T L S / (cp_l t_0)
with T = `metricShellLength()`/u_0 = 15000 s (the user's choice, 2026-12-01). lv, ls and cp_l stay constant; `coeff_MC_*` and
`ATM_SFC_COUPLE` keep L_atm/u_0. **It stays off until step 3 (HAD-RK-BASE) is tested, and step 3 is compared with it off and on.**

Print-only, added with it:
- **`[precip cap]`, always printed**, one line per ice-scheme call: the rain, snow and graupel cut off at `P_max_flux` (last pass, summed
  over the levels, cos-lat mean, mm/d) and what reaches the surface. The user's choice: keep the cap, count what it discards.
- **`ATM_RK_CLIP_DIAG=1`**: the water RK4's final update creates by setting negative c, cloud, ice and gr to zero.
- **`ATM_CLOUD_PROBE_I=<i>`**: the first of the cloud probe's 8 levels; the probe prints more digits.

**Checks** (python/scaling_2026-12-01, `run.sh`, `run2.sh`). 2 it, 4 threads, every writer at 2, against `e4f6679`: unset 16 / 16, unset with all
probes on 16 / 16, control `=1` 7 / 16. `make test` passes. First RK4 step, `=1` minus 0 (same state, same rates; equator, levels
11-18, `step1.py`): the actual changes of T, vapour, cloud and ice against the formulas, 26 comparisons, worst error 0.019 %. No snow
melts at that call, so the heat of melting, graupel as a variable and other rows are not covered. (`run.sh` stopped
after stage 1 because `step1.py` exited with a numpy bool; `run2.sh` repeats its checks and runs stage 2.)

**20 it, 24 threads, S0 (off) / S1 (on)**, 170 / 160 s, no NaN (`cmp.py`, `closure.py`):

| | S0 | S1 |
|---|---|---|
| cloud after RK4 at it 20, equator, 8.1-10.4 km | 0.98 / 0.71 / 0.47 g/kg | 3.9 % less |
| same, 11.7 / 13.1 / 14.6 km | 0.272 / 0.138 / 0.063 | 0.044 / 0.002 / 0.000 |
| T after RK4 at it 20, equator, 11.7 / 13.1 / 14.6 km | | +0.025 / +0.050 / +0.024 K |
| frozen-weight water, post-RK4, it 10 / it 20 | -0.1618 / -0.1620 % | -0.3979 / -0.6519 % |
| cut off at the cap, last call: rain / snow (surface 259.2) | 50 919 / 1 698 mm/d | 46 125 / 872 mm/d |
| water created by RK4's zero floors, sum of 20 it: cloud / ice | 2e-18 / 8e-8 mm | 3.5e-4 / 0.030 mm |
| largest probed rate (cap 1 g/(kg s)) | 0.0274 | 0.0267 |
| cloud graupel, slice maximum | 1e-5 g/kg | 3.3e-3 (graupel flux still 0) |
| OLR | 136.90 | 136.94 W/m2 (+0.03 %, not quotable) |

- **The cloud at 11.7-14.6 km is nearly or completely gone after 20 it (12 s).** RK4 drops SaturationAdjustment's condensation, which
  would refill it (HAD-RK-BASE), so this is not evidence of the right drain rate. Nor is it evidence against the scaling.
- **The zero floors create ice**, 2.5e-3 mm per iteration at it 20 and still rising (1.2 million cells): small against the 1473 mm of
  water, about 6 % of the ~0.5 mm of ice (equator) in 20 it. Likely, not tested: the sinks are computed from the moist block's ice, RK4
  takes them from its own saved ice. Look at it again in step 3.
- **The water lost matches the precipitation made to 10 %, not better:** (S1 - S0) loss 3.48 mm after 9 RK steps and 7.22 mm after
  19, precipitation made (cap line, cut off + surface) 3.16 and 6.56 mm: 1.10 both times. One candidate, not tested: the flux loop multiplies the
  rates of level i+1 by the thickness of level i, ~8 % thinner.
- The graupel variable grows but has no flux, so the graupel factor still multiplies zero.

## Where the moist block's +0.022 % of water per call comes from: the smoothing (2026-12-01), `ATM_MOIST_BUDGET`, print-only

Register row HAD-RK-BASE (asked before the RK4 copy). `ATM_MOIST_BUDGET=1` (default 0) prints the change of c, cloud, ice and gr per part of
the moist block, with `waterBudget()`'s frozen weights, in % of the reference water; `[moist smooth]` repeats the smoothing of ice, c and
cloud on copies, one direction at a time (k, j, i, `damp_wiggles`' order). Byte check (python/moistgain_2026-12-01, 2 it, 4 threads, every
writer at 2, against `ba7ef5e`): unset 16 / 16, on 16 / 16. `make test` passes. Run G: 20 it, 24 threads, 159 s, no NaN, defaults
(`ATM_RATE_SCALE` off), `ATM_SFC_COUPLE=1` at ACCEL 1, `ATM_PROGNOSTIC_T=0`. Iteration 20 (the totals at it 2 and 10 are
+0.022077 and +0.022094 %):

| part | % of the water |
|---|---|
| SaturationAdjustment (vapour -0.838, cloud +0.813, ice +0.024) | 0.000000 |
| smoothing of vapour: meridional / vertical | -0.002462 / -0.089204 |
| the ground row of vapour put back (`ATM_C_DAMP_GROUND`; by difference) | **+0.134814** |
| smoothing of cloud: meridional / vertical | -0.000175 / -0.020829 |
| smoothing of ice (vertical) | -0.000047 |
| ice scheme, convection, the clamps, the rest up to post-moist | 0.000000 |
| **sum / printed total / `waterBudget()` drift -0.1620 -> -0.1399** | **+0.022096 / +0.022097 / +0.0221** (0.325 mm) |

- **The gain is the difference of larger errors.** `damp_wiggles` is 1-2-1 in the level number with no layer masses. Of the vertical
  pass of vapour, the ground row loses 0.1346 % and the air levels gain 0.0454 %; the ground row is then put back, but the air
  keeps what it took from it. **Mass weights alone would make it worse** (estimate: the layer masses are nearly equal there, so ~0.135 %
  of vapour per call would come from the restored ground row): the exchange with that row has to go too.
- **The vertical pass of cloud puts 0.126 % (1.86 mm per call) of the water into the ground row as cloud.** `bcRadius()` then overwrites
  that row (corrected; next section).
- **Kept by RK4, the smoothing would add up.** n calls of a 1-2-1 pass, taken alone, spread a profile by sqrt(n/2) levels: 11
  levels in 250 calls (500 it). That is arithmetic, not a run; the adjustment and `densities()` act against it. The same vertical pass was
  calculated to make the supersaturation at 13-18 km (`ATM_SAT_KEEP_COLD`), also without a run.

NOT shown: what any change does. In ATHAD, switching the moisture smoothing off completely (README item 84, all directions, an older
model) let a grid-scale instability grow; the vertical direction was not tested alone, and nothing was tested here.

## `ATM_MOIST_SMOOTH` -- the smoothing of c, cloud and ice (2026-12-01), default 0 = as before; 1 = B, 2 = C

Register row HAD-RK-BASE. All six calls (three at set-up, three in the moist block) go through `dampMoist()` (`cAtmosphereModel.cpp`).
**1 (B):** horizontal passes as before; vertical pass in flux form with the air masses dp, F = 0.25 min(M_i, M_i+1) (q_i+1 - q_i), air rows only.
**2 (C):** horizontal passes only. In both, the ground row of the three fields is put back. The meridional pass and t are unchanged.
Figures: ATHAD/doc/perid_smoothing_draft.png (sketch + offline arithmetic) and perid_smoothing_results.png (these runs).

**Checks** (python/moistsmooth_2026-12-01). 2 it, 4 threads, every writer at 2, against `0decc29`: unset 16 / 16, unset + `ATM_MOIST_BUDGET` 16 / 16,
controls `=1` and `=2` 2 / 16 each. `make test` passes. B's vertical pass keeps sum(dp q) to 2.8e-13 (2 it) / 6.9e-14 (20 it), nothing negative.

**20 it, 24 threads, M0 (0) / MB (B) / MC (C)**, 163-173 s, no NaN (`ATM_RATE_SCALE` off; `cmp.py`; values at it 20):

| | 0 | B | C |
|---|---|---|---|
| smoothing, % of the water per call | +0.0221 | -0.0020 | -0.0024 |
| moist block, total, % per call | +0.0221 | -0.0020 | +0.0014 (phase_split, below) |
| e/p_sat, levels 13-18, all latitudes of the slice: start, maximum | 2.30 | 2.30 | **1.02** |
| same at it 20: range | 0.56-2.04 | 0.56-2.03 | 0.57-0.96 |
| e/p_sat, equator, 14.6 / 16.2 / 18.0 km, it 20 | 1.11 / 1.32 / 1.99 | 1.14 / 1.36 / 1.98 | 0.88 / 0.85 / 0.80 |
| dry latitudes below 6 km, start / it 20 | 0 / 0 | 0 / 0 | 0 / 0 |
| ice after SaturationAdjustment, equator, 13.1 / 14.6 / 16.2 / 18.0 km | 0.013 / 0.043 / 0.050 / 0.038 g/kg | (not listed) | 0.0066 / **0.00015** / 0.023 / 0.0044 |
| OLR [W/m2] | 136.90 | 136.89 | **138.36 (+1.1 %)** |
| cut off at the cap, last call: rain / snow [mm/d] | 50 919 / 1 698 | 52 637 / 2 258 | 48 321 / 0.2 |
| calls with falling graupel (of 11) | 0 | **10, up to 94 mm/d** | 0 |
| zigzag, vapour, levels 2-18: rms / share of sign changes | 0.031 / 0.06 | 0.032 / 0.07 | 0.056 / 0.16 |

- **The supersaturation at 13-18 km is made by the vertical smoothing of the vapour: now tested by a run.** Without that pass the start is
  saturated to 2 % at every latitude of the slice. B keeps it. At it 20 C is below saturation there after `densities()` with cloud present;
  RK4's own state is saturated to 1 % (HAD-RK-BASE; traced to the radiation, next section).
- **B makes graupel fall** (j = 144, 11.7 km), so with B the graupel factor, left for later, is no longer multiplied by zero.
- **C brings `phase_split` back**: 0.0643 mm per call (about the +0.0039 % of the budget) against 1e-6. It was suspected of emptying (NOT the cause, next section)
  the ice at 14.6 km between two levels that have some (RK4's ice there, 0.0063, becomes 0.00015 in SaturationAdjustment). That pattern is the same
  at it 2, 10 and 20 and is not in RK4's ice, so it does not grow here. `ATM_SAT_PHASE_AVAIL=1` stops the added water (tested, next section).
- **Noise with C is not settled.** Vapour's zigzag measure is higher but steady (rms 0.0551 at the start, 0.0557 at it 20); that of cloud and ice
  rises (cloud 0.075 -> 0.197, ice 0.34 -> 0.81; in M0 cloud 0.023 -> 0.053, ice 0.108 -> 0.109), and it also counts sharp cloud edges
  and the phase_split gap. RK4 drops the moist block's changes, so it cannot build up here: step 3 decides.

**CORRECTION -- the ground row's cloud is a boundary formula, not physics.** `bcRadius()` ("Pattern C") sets cloud, ice, gr and co2 at i = 0 to
3 x1 - 3 x2 + x3, floored at 0; it reproduces all six written equator values (M0 / MB / MC at it 0 and 20) to 2e-4 g/kg, e.g. B 1.0995
against 1.0994. The old smoothing happens to give < 0, so 0; B gives 1.10 g/kg, C 0.18. RK4 updates rows 1 .. im-2 only: "RK4 drops
the ground row's cloud" (section above, as first written) was wrong, `bcRadius()` overwrites it. **It is in the water budget**: the post-RK4
drift at it 20 is -0.162 (0) / +0.326 (B) / -0.040 % (C), and the total cloud of B is 0.51 % of the water above M0's. That is roughly what
1.1 g/kg in the ground layer's air (0.77 bar) amounts to, about 0.6 % (equator value, estimate). So the drifts of the three arms do not
compare their smoothing, and a drift limit in step 4 should count the air rows only. Not changed; noted under HAD-SURF-BC.

## C with `ATM_SAT_PHASE_AVAIL=1`, and why the RK4 fix must also handle the radiation (2026-12-01; the fix is in the next section)

Register row HAD-RK-BASE. Run MP = MC + `ATM_SAT_PHASE_AVAIL=1` (python/moistsmooth_2026-12-01, the program of `80d6fb7`, 20 it, 24 threads, 148 s, no NaN;
`cmp_MP.py`). Figure and proposal: ATHAD/doc/perid_rk4_draft.png (`perid_rk4_draft.py`); written since, next section.

| it 20 | C (MC) | C + PHASE_AVAIL (MP) |
|---|---|---|
| phase_split, mm per call | 0.0643 | **0** |
| moist block, % of the water per call | +0.0014 | -0.0024 (the meridional smoothing) |
| ice at 14.6 km, equator | 0.00015 | **0.00002 g/kg: the gap is NOT from phase_split** (cause not found) |
| cloud at 16.2 km, equator | 0.0405 | 0.0143 g/kg |
| e/p_sat, levels 13-18, all latitudes | 0.566-0.958 | 0.566-0.958 |
| OLR / snow cut off at the cap | 138.36 / 0.2 | 138.37 W/m2 / 0.0 mm/d |
| zigzag rms, levels 2-18: vapour / cloud / ice | 0.056 / 0.20 / 0.81 | 0.056 / 0.23 / 0.55 |

**The moist step sees air that the radiation has just cooled, and nothing else keeps that change.** `apply_radiative_heating()` runs AFTER
`storeIntermediateData3D()`, so RK4 does not use its change of T; the next moist step does; `densities()` then puts T back. Measured (cloud
probe, equator mean, levels 11-18, MP at it 20): the radiation's change per iteration is -0.97 K at 8.1 km to -1.75 K at 18.0 km, not a
physical rate (the 5 % blend per call). vapour / q_sat is 0.991-0.998 after RK4, 1.054-1.242 at the moist step, 0.804-0.973 after
`densities()`, with cloud. So in C the excess that is condensed at these levels at every call comes from that cooling (in 0 and B the smoothed vapour
adds to it), and it is why the air is below saturation after `densities()` (the question left open in the section above).

**Consequence for the RK4 copy:** a copy after the moist block alone would keep that subsaturation with cloud (estimate: about the 0.80-0.97
above). Proposed, all behind one default-off knob, only in iterations with a moist step:
1. before SaturationAdjustment, T back to the saved copy (no radiation change); only while T is prescribed (`ATM_PROGNOSTIC_T=0`);
2. after `densities()` and BEFORE the sea evaporation, copy T, c, cloud, ice and gr to RK4's saved copies (rows 1 .. im-2);
3. take `S_c_c` out of the RK rates (with `ATM_RATE_SCALE=1` it would add ~0.3 % of the condensation again per moist call at level 3).

Because the copy is before `waterVapourEvaporation()`, RK4 still drops its air part. That routine adds +0.0035 % of the water per call (S0, ground
row included; the air part not measured) and has no physical rate: all of it, 0.05 mm every 1.2 s, would be ~3 700 mm/d. A separate decision of the
user. The latent heat is still dropped by `densities()` (HAD-PROG-T).

**Is C the best smoothing? Not shown; it is the cleanest reference for the RK4 test.** C turns off the numerical filter only: RK4's wind
transport and turbulent diffusion still mix c, cloud and ice vertically. The filter is not physical mixing: one 1-2-1 pass per moist call
acts like K = 0.25 dz^2 / 1.2 s = 5.4e4 (0.5 km) to 5.9e5 m2/s (16.2 km), 19 x more with the L_atm time unit, while the model's own cap
on the eddy viscosity is 1000 m2/s. **But the physical mixing may be too weak:** the default convection scheme moves no water, the saved eddy
viscosity is 0 at 13.1 and 16.2 km (M0; the log labels the non-dimensional `nue` m2/s, so its values are not used here), and the radial
metric mis-scales vertical transport (HAD-METRIC). If noise grows with C, filter it selectively and conservatively instead of going back
to 1-2-1: for vapour a flux on vapour / q_sat, which leaves a saturated column alone; for cloud and ice a higher-order filter. An idea only, not written.

## `ATM_RK_MOIST_BASE` -- RK4 starts from what the moist step made (2026-12-01), default 0 = off

Register row HAD-RK-BASE; the design the user agreed to (ATHAD/doc/perid_rk4_draft.png; results: perid_rk4_results.png). `=1`:
1. before SaturationAdjustment the air's t (rows 1 .. im-1) goes back to the saved copy `tn`, without the radiation's change; only with
   `ATM_PROGNOSTIC_T=0`. The ground row is not touched;
2. after `densities()` and BEFORE `waterVapourEvaporation()`, t, c, cloud, ice and gr of rows 1 .. im-2 go into RK4's saved copies. RK4 still
   drops the evaporation's air part (the user's choice for now); co2, so2, nh3 and the wind are not copied;
3. `S_c_c` is left out of S_v and S_c (`ThreeCatIceScheme.h`), the only place where it acts; it is still written and printed.
1 and 2 only in iterations with a moist step. `densities()` still drops the latent heat (HAD-PROG-T). `ATM_MOIST_BUDGET` now also prints the
total of the air rows (without the ground row, whose cloud `bcRadius()` sets).

**Checks** (python/rkbase_2026-12-01, `run.sh`, `fix.py`). 2 it, 4 threads, every writer at 2, against `80d6fb7` (`732b90f` is notes only): unset 16 / 16,
unset with all probes 16 / 16; with C + `ATM_SAT_PHASE_AVAIL=1`, 1 against 0: 4 / 16. `make test` passes. Function check, equator, levels 11-18, on / off:
T at the moist step - T saved after RK4 0 / 1.75 K; largest change of c, cloud and ice from `densities()` to after RK4 9e-5 / 0.175 g/kg (T on: 8e-4 K);
|S_c - its terms without S_c_c| 5e-8 / 2.5e-4 g/(kg s); the rates add up to 0 in the 4 warm cells (1e-16).

**20 it, 24 threads, R0 (0) / R1 (1)**, 153 / 175 s, no NaN; C + `ATM_SAT_PHASE_AVAIL=1`, `ATM_RATE_SCALE` off (`cmp.py`; at it 20 unless noted):

| | R0 | R1 |
|---|---|---|
| vapour change in SaturationAdjustment, % of the water per call: it 2 / 20 | -0.817 / -0.817 | +0.0080 / -0.0024 |
| vapour / q_sat after `densities()`, equator, levels 11-18 | 0.804-0.973 | 0.988-1.000 |
| e/p_sat, all latitudes of the slice: levels 1-12 / 13-18 | 0.964-1.000 / 0.566-0.958 | 0.998-1.002 / 0.574-1.015 |
| ice, equator, 13.1 / 14.6 / 16.2 / 18.0 km [g/kg] | 0.0066 / 0.0000 / 0.0176 / 0.0044 | 0.0000 / 0.0019 / 0.0040 / 0.0000 |
| zigzag rms, levels 2-18: vapour / cloud / ice (start 0.0552 / 0.0287 / 0.3175) | 0.056 / 0.230 / 0.554 | 0.055 / 0.074 / 0.323 |
| T after RK4, levels 11-18, it 20 - it 2 | +0.002 .. +0.014 K | 0.0000 .. +0.0001 K |
| cut off at the cap, rain, last call; snow and falling graupel 0 in both | 46 049 | 38 769 mm/d |
| largest probed rate [g/(kg s)], cap 1 | 0.0237 | 0.0064 |
| RK4's zero floors, ice, sum | 1.3e-7 | 0 mm |
| air-row water, post-RK4, it 2 -> it 20 | -0.0004 % | **-0.0221 %** |
| OLR (printed values) / dry latitudes | 138.36-138.37 / 0 | 138.35-138.37 W/m2 / 0 |

- **The repeated condensation is gone, and with it the ice gap at 14.6 km and the subsaturation with cloud.** The knob's three parts were
  not separated. In R1 cloud and ice stay near the start (in the copy today, R0's RK4 state, they do too).
- **The meridional smoothing's error is now kept.** The moist block changes the air water by -0.0024 % per call, R0's too, where RK4 dropped it:
  no cos-lat weights. Steady, it would be about -0.6 % in 500 it (250 calls; estimate). RK4 and all the rest between two moist blocks: -0.00004 %.
- **Small and open:** the condensation at each call goes +0.0080, +0.0006, -0.0006 ... -0.0024 % and still rises slowly at it 20 (cause not traced);
  at 18.0 km, where there is no cloud, vapour / q_sat falls 0.9968 -> 0.9940 (it 2 -> 20, after `densities()`); cloud's zigzag measure is 2.6 x the start's
  (it also counts sharp edges), vapour's and ice's are not larger than 2 % above it. 20 it do not show slow noise.

Not shown: a climate, longer runs, the fix with smoothing 0 or B, or with `ATM_RATE_SCALE=1`, or `ATM_PROGNOSTIC_T=1`.

## The meridional smoothing conserves water in `ATM_MOIST_SMOOTH` = 1 and 2 (2026-12-01); mode 0 (the default) is unchanged

Register row HAD-RK-BASE. Why: `ATM_RK_MOIST_BASE=1` keeps the old meridional pass's loss (-0.0024 % of the water per moist call). Now, in
`dampMoist()`, modes 1 and 2 only: F = 0.25 min(W_j, W_j+1) (q_j+1 - q_j) between latitude rows, W = cos(lat) dp, air rows only; each level's sum of W q
does not change, q >= 0 stays, the pole rows (W = 0) take no part. The zonal pass is unchanged. `ATM_MOIST_BUDGET` now also prints the air
rows' water with the CURRENT air masses (mm); the frozen weights only approximate it. **B and C runs from before this do not
reproduce** (MB, MC, MP, R0, R1 used the old pass). Figure: ATHAD/doc/perid_merid_results.png.

**First attempt failed, and it was rounding** (python/meridflux_2026-12-01/first_try: logs and program). The limit was 1e-12; the check read
1.08e-12 for one pass (cloud). Its sums were plain `double` over 2.6 million cells. They are `long double` now (print-only, the double
sums are printed beside them), **with the same limit**: the same pass reads 5.97e-16 against 1.08e-12. The limits for R2 and for
starting the 200-iteration pair (`gate.py`) were fixed before any result of the test was read and were not changed; the pair did not start.

**Second attempt: all passed.** 2 it, 4 threads, every writer at 2, against `60bb517`: defaults 16 / 16, with all probes 16 / 16; C +
`ATM_RK_MOIST_BASE=1` against the same before 4 / 16. `make test` passes. Meridional passes (B, C) at most 6.0e-16, vertical (B) 1.9e-16, nothing
negative. R2 = R1 with the new pass, 20 it, 24 threads, 183 s, no NaN (`gate.py` PASSED, `cmp.py`):

| it 20 | R1 (old pass) | R2 (new pass) |
|---|---|---|
| moist step, air rows, % per call: frozen weights | -0.0024 | -0.00002 |
| same, current masses (largest of 10 calls) | not printed | 1.4e-11 |
| air-row water, frozen weights, it 2 -> 20 | -0.0221 % | **-0.00056 %** |
| between moist steps (RK4 x 2, the rest), frozen weights | -0.000042 % | -0.000042 % |
| vapour change in SaturationAdjustment, % per call | -0.0024 | -0.0047 (levelling off: -0.0045, -0.0046, -0.0047 at it 14, 18, 20) |
| vapour / q_sat after `densities()`, equator, levels 11-18 | 0.988-1.000 | 0.988-1.000 (equal to 4 decimals) |
| e/p_sat, levels 1-12, largest: whole slice / without the 4 rows at each pole | 1.002 / 1.000 | **1.009** (pole row, level 12) / 1.002 |
| zigzag rms, levels 2-18: vapour / cloud / ice | 0.0546 / 0.0740 / 0.323 | 0.0545 / 0.0744 / 0.365 (+13 %) |
| largest probed rate (86 N, level 12); largest \|S_r\| in the slice (pole side, level 12) | 0.0064; 0.0212 | **0.0122**; 0.0236 g/(kg s), cap 1 |
| graupel falling / OLR | no / 138.35-138.37 | no / 138.35-138.37 W/m2 |

- With the current masses the air rows hold 1315.669 mm at it 2 and 1315.658 mm at it 20 (-0.0008 %).
- **The differences are largest near the poles** (slice): cloud up to 0.064 g/kg, ice 0.0033 g/kg and |S_r| 0.0071 g/(kg s) within 8 rows of a pole,
  against 0.013, 0.0009 and 0.0003 at 20 rows or more. At the equator cloud and ice are equal to 4 decimals. Whether the poles stay quiet is for the
  200-iteration pair.
- Not traced: the residual condensation (+0.0022 % per call on R1's) is about as large as the loss that is gone (0.0024 %); that it is the
  same water is a guess. The fall at 18 km (0.9968 -> 0.9940) is the same in both.

## The 200-iteration pair P0 / P1 (2026-12-01): with `ATM_RK_MOIST_BASE=1` the meridional smoothing piles cloud up at the poles

Register rows HAD-RK-BASE, HAD-S-RATES. python/rk200_2026-12-01 (`run.sh`, `cmp.py`, `where.py`, `offline.py`), build `998025d`, 24 threads, 200 it
from scratch, 1293 / 1275 s, exit 0, no NaN. P0 = `ATM_RK_MOIST_BASE=0`, P1 = 1, nothing else differs: option C + `ATM_SAT_PHASE_AVAIL=1`,
`ATM_SFC_COUPLE=1`, ACCEL 1, prescribed T, `ATM_RATE_SCALE` off. Slice k = 87; "poles" = the 8 rows at each. Figure: ATHAD/doc/perid_rk200_results.png.

| | P0 | P1 |
|---|---|---|
| cloud column, levels 1-18, 86 N, it 0 / 50 / 100 / 150 / 200 [mm] | (200: figure) | 121.4 / 138.0 / 153.0 / 165.8 / **176.9** |
| same, equator | (200: figure) | 167.7 / 166.2 / 165.0 / 163.8 / 162.6 |
| largest \|S_r\|, poles, it 50 / 200 [g/(kg s)] (cap 1) | 0.0245 / 0.0245 | 0.0286 / **0.0433** |
| same, elsewhere | 0.0262 / 0.0261 | 0.0072 / 0.0131 |
| falling graupel (global maximum, printed every iteration) | none | **from it 140**: 48.9 -> 91.5 mm/d at it 200 |
| vertical zigzag rms elsewhere, it 50 / 200: vapour | 0.0553 / 0.0553 | 0.0538 / 0.0535 |
| cloud, cells > 0.001 g/kg | 0.237 / 0.236 | 0.080 / **0.271** |
| cloud, cells > 0.01 g/kg (this threshold was chosen AFTER seeing the row above) | 0.089 / 0.091 | 0.026 / 0.029 |
| ice, cells > 0.001 g/kg | 0.552 / 0.543 | 0.350 / **0.459** (0.474 at it 150) |
| air-row water, it 2 -> 200: frozen weights / current masses | -0.0044 / +0.0092 % | -0.0061 / -0.0053 % |
| vapour change in SaturationAdjustment, it 200, % per call | -0.820 | -0.0047 (flat since it 20) |
| c/q_sat at 18.0 km, equator, after `densities()`, it 2 / 200 | 0.804 / 0.806 | 0.997 / **0.978** (still falling) |
| e/p_sat maximum, levels 1-12, poles / elsewhere, it 200 | 1.000 / 0.999 | 1.009 / 1.001 (flat since it 50) |
| OLR, first -> last | 138.37 -> 138.36 | 138.35 -> 138.26 W/m2 |

The wind maxima are equal to every printed digit, and there are no dry latitudes in either. The largest moist-step change with current masses is 9.3e-12 %.

- **The cloud at the poles is a smoothing effect: offline test** (`offline.py`, arithmetic, NOT a model run). From P1's saved state at it 50, 75 moist
  calls with only the conserving meridional pass on vapour and cloud, then condensation / evaporation back to the saved vapour (p and saturation
  fixed, ice left out; no wind, precipitation or RK4). Change of the cloud column it 50 -> 200, P1 / offline: 86 N +38.9 / +39.2 mm, equator
  -3.6 / -3.6 mm; all latitudes: rms difference 0.20 mm against an rms change of 12.85 mm, correlation 0.9999. Vapour smoothing
  alone gives +46.4 mm at 86 N, cloud smoothing alone -1.6 mm. So the pass moves VAPOUR down the pole-ward
  gradient and it condenses there. It is enough to explain the build-up; a model run with the pass changed has not been made.
- Its strength as a diffusivity, 0.25 dy^2 per moist step (1.2 s, dy = 111 km): ~2.6e9 m2/s. In P0 RK4 drops the moist step's result, which
  hides the build-up. Conserving the total does not make the transport physical.
- 18 km: the offline test gives -1.85 % in vapour against the model's -1.29 % (it 50 -> 200): right sign, 1.4 times too large, so not settled.
- **The rise in relative cloud noise is in the 0.001-0.01 g/kg cells** (91-95 of ~2 530 cells: 0.40 -> 1.39); the absolute rms elsewhere goes
  0.00205 -> 0.00222 g/kg, at the poles 0.00240 -> 0.00308. Ice noise grows too. Not traced; C is NOT shown to be free of noise.
- **Graupel: the agreed condition of HAD-S-RATES ("back in before step 4 if graupel falls") is met.** Flux in the slice: only within 1 degree of
  a pole at it 150 and 4 degrees at it 200, none at the ground row. That the polar cloud causes it is likely but not tested.
- **The ice scheme's "graupel fall found" line is not a reliable witness**: it says "no graupel" until call 78, 24 of 101 calls in all, while the
  `P_graupel mean ... max` line (every iteration) is nonzero from it 140. Why is not traced. `gate.py` used the first; the second is 0 in all of
  R1, R2 and P0, so their "no graupel" stands. Use the second.

## `ATM_C_NO_MERID=1` -- no meridional smoothing of the VAPOUR in `ATM_MOIST_SMOOTH` = 1, 2 (2026-12-01), default 0 = off

Register rows HAD-RK-BASE, HAD-S-RATES. `dampMoist()`: skips only the meridional pass of c (set-up call included, so it 0 differs slightly);
the zonal pass and cloud / ice are unchanged; no effect in mode 0. Why: the pair P0 / P1 above. python/novmerid_2026-12-01 (`run.sh`, `gate.py`
with its checksum, `passes.py`, `cmp.py`, `where.py`, `offline.py`), figures ATHAD/doc/perid_novmerid_results.png and, for the
alternatives, perid_merid_options_draft.png (options 2 = smooth vapour / q_sat, 3 = limited higher-order filter; offline, not in the model).

**Byte check** (2 it, 4 threads, every writer at 2, against `998025d`): defaults 16 / 16, the knob in mode 0 16 / 16, C without the knob 16 / 16, C with
it 4 / 16; meridional passes c 0, cloud 2, ice 2, at most 6e-16, nothing negative. `make test` passes. **V1 = P1 + the knob**, 200 it, 24 threads, 1313 s, exit
0, no NaN. The limits were fixed before the build (P1's numbers known) and not changed; `gate.py` was tried on P1 first and rejected it.

| (slice k = 87; poles = 8 rows at each) | P1 | V1 | limit (V1) |
|---|---|---|---|
| cloud column 86 N, it 50 -> 200 [mm] | +38.96 | +3.86 = **9.9 %** | 10 %: met, just |
| largest rise at any latitude [mm] | 45.94 | 4.60 | 5: met |
| iterations with falling graupel (global maximum) | 61 of 201 | 0 of 201 | 0: met |
| **largest \|S_r\|, poles, it 50 -> 200 [g/(kg s)]** (cap 1) | 0.0286 -> 0.0432 | 0.0064 -> **0.0172** | +10 %: **NOT MET**, still rising |
| meridional zigzag, vapour, poles / rest, it 200 | 0.00089 / 0.00016 | 0.00275 / 0.00098 | 0.005, +20 % growth: met |
| same, cloud (largest of it 50-200) | 0.0055 / 0.0041 | 0.0006 / 0.0005 | 0.02: met |
| vertical zigzag, vapour, poles / rest, it 200 | 0.0591 / 0.0535 | 0.0610 / 0.0538 | P1 + 20 %: met |
| **vertical zigzag, ice, poles, it 50 -> 200** (no limit) | 0.43 -> 0.37 | 0.37 -> **1.00**, rising | none set |
| same, rest | 0.35 -> 0.46 | 0.26 -> 0.23 | none set |
| air-row water, it 2 -> 200, frozen weights / current masses | -0.0061 / -0.0053 % | -0.0043 / -0.0051 % | 0.02 % (frozen): met |
| c/q_sat, 18.0 km, equator, it 2 -> 200 | 0.997 -> 0.978 | 0.997 -> 0.998, flat since it 80 | |
| e/p_sat maximum, levels 1-12 | 1.009 | 1.0001 | |
| SaturationAdjustment, vapour % per call, it 200 | -0.0047 | -0.0047 | |
| OLR, last [W/m2] | 138.26 | 138.33 | |

- **Confirmed by the model:** the vapour pass causes most of the polar build-up (a tenth is left), the drying at 18 km and the
  e/p_sat maximum of 1.009. It does not cause the residual condensation per call, which is unchanged.
- **What is left is consistent with the CLOUD pass** (`offline.py`, arithmetic, not a model run): from V1's OWN state at it 50, 75 cloud passes alone give
  +3.92 mm at 86 N (model +3.86), +4.67 at 89 N (+4.60); all latitudes rms difference 0.085 mm of 1.24, correlation 0.998. **The earlier forecast for
  option 1 had the wrong sign next to the pole** (-1.6 mm at 86 N, -12 at 89 N): it started from P1's state, where cloud was already piled up.
- S_r peaks at 87 S, 9.2 km. There cloud rises 8 % (0.350 -> 0.379 g/kg, it 50 -> 200) and |S_r| 2.7 times. That the cloud rise is the cause is
  likely, not tested.
- The vapour zigzag is 3 (poles) to 6 (rest) times P1's, only in levels 14-18; it is flat at the poles, and in the rest it rises slowly from it 100
  (0.00090 -> 0.00098). The polar ice rise is not traced: ice sits in one or two levels there (86 N, 13.1 km: 0.0067 -> 0.0104 g/kg), so it may be
  a thin growing layer, not grid noise.
- NOT a default: one limit missed, polar cloud still growing. 200 it are ~2 min of horizontal transport.

## `ATM_CLOUD_NO_MERID=1` -- no meridional smoothing of the CLOUD WATER in `ATM_MOIST_SMOOTH` = 1, 2 (2026-12-01), default 0 = off

Register rows HAD-RK-BASE, HAD-S-RATES. `dampMoist()`: skips only the meridional pass of cloud (set-up call included); zonal pass, vapour and ice
unchanged; no effect in mode 0. python/nocmerid_2026-12-01 (`run.sh`, `gate.py` with its checksum, `cmp.py`, `where.py`, `spike.py`); figures
ATHAD/doc/perid_nocmerid_results.png, and perid_cloud_filter_draft.png (option 3 for the cloud, offline, not in the model).

**Byte check** (2 it, 4 threads, every writer at 2, against `965a2f6`'s source): defaults, the knob in mode 0, and C + `ATM_C_NO_MERID=1` without the knob
16 / 16 each; with it 4 / 16, only ice gets meridional passes (1.4e-16, nothing negative). `make test` passes. **W1 = V1 + the knob**, 200 it, 24
threads, 1298 s, exit 0, no NaN. Limits fixed before the code (V1's numbers known), not changed; `gate.py` tried on V1 first rejected it.

| (slice k = 87; poles = 8 rows at each) | V1 | W1 | limit (W1) |
|---|---|---|---|
| cloud column 86 N, it 50 -> 200 [mm] | +3.861 | -0.042 = **1.1 %** | 10 % of V1's, up or down: met |
| largest change at any latitude [mm] | 4.60 | +0.46, a narrow peak at the equator | 1: met |
| largest \|S_r\|, poles, it 50 -> 200 [g/(kg s)] (cap 1) | 0.0064 -> 0.0172 | 0.0056 -> 0.0058 | +10 %: met |
| falling graupel (global maximum) | 0 of 201 | 0 of 201 | 0: met |
| **meridional zigzag, cloud, rest, it 50 / 100 / 150 / 200** | 0.0003 / 0.0005 / 0.0003 / 0.0005 | 0.0185 / 0.0216 / 0.0240 / **0.0262** | 0.02 and +20 % (it is +42 %): **BOTH NOT MET** |
| **vertical zigzag, cloud, rest, it 200** | 0.0671 | **0.0810** | V1 + 20 % (it is +21 %): **NOT MET** |
| **vertical zigzag, ice, poles, it 50 -> 200** | 0.372 -> 1.002 | 0.373 -> **0.475** (+27 %) | +20 %: **NOT MET** |
| meridional zigzag, cloud, poles, largest of it 50-200 | 0.0006 | 0.0028, flat | 0.02, +20 %: met |
| meridional zigzag, vapour, poles / rest, it 200 | 0.00275 / 0.00098 | 0.00275 / 0.00089, flat | 0.005, +20 %: met |
| air-row water, it 2 -> 200, frozen weights / current masses | -0.0043 / -0.0051 % | -0.0041 / -0.0051 % | 0.02 % (frozen): met |
| c/q_sat at 18 km, equator / SaturationAdjustment % per call / OLR, last | 0.998 / -0.0047 / 138.33 | 0.998 / -0.0047 / 138.33 W/m2 | |

All the other limits of `gate.py` are met.

- **Confirmed by the model:** today's cloud pass caused what was left of the polar build-up in V1.
- **The cloud noise is one spike:** level 15 (13.1 km), 58 N and S, 0.142 g/kg at it 200 against 0.045 in the rows beside it. It grows by +0.0369,
  +0.0142, +0.0108, +0.0091 g/kg per 50 it: slower, not stopped. Without level 15 at 55-61 degrees the meridional noise is 0.00094-0.00095 from it 50
  on, and without the columns at 55-61 degrees the vertical noise is 0.0702 (V1 0.0697). **That part was left out AFTER seeing the spike, so it does
  not replace the limits.** One level below, T = 0 C falls between 57 and 58 degrees, and at 13.1 km T itself is not monotonic there
  (-13.22, -12.82, -13.07 C at 59, 58, 57). In V1 the cloud pass smooths this place. The source of the cloud at 58 is NOT traced.
- **S_r at 87 S, 9.2 km still rises with flat cloud:** 0.00423 -> 0.00576 (+36 %, it 50 -> 200) while cloud stays 0.3337 g/kg. V1's 2.7 times
  there is therefore not from more cloud alone. The limit is on the LARGEST polar |S_r|, which another cell holds until it 150, so it is met; at
  it 200 this cell is the largest. Not traced.
- **Polar ice looks like a layer, not level-to-level noise, but the limit is not met:** one turning point per column at every time; the absolute 4th
  difference FALLS (6.5e-4 -> 5.5e-4 g/kg, it 50 -> 200) while the relative one rises, as thin ice at 14.6 km (86 N: 0 -> 0.0013 g/kg) passes the
  0.001 g/kg threshold. That this is the cause of the rise is likely, not tested.
- Option 3 (offline, W1's own cloud at it 200, no source): 5 passes cut the spike from 0.142 to 0.084 g/kg. It would treat the symptom.
- NOT a default. 200 it are ~2 min of horizontal transport.

## The cloud spike at 58 N / S, 13.1 km, traced; `ATM_CLOUD_PROBE_J` (2026-12-01, print-only)

Register rows HAD-RK-BASE, HAD-S-RATES. python/spike_2026-12-01 (`run.sh`, `trace.py`, `match.py`, `newton.cpp` + `newton_in.py`, `pump.cpp` + `pump.py`, `ice_offline.py`,
`polar_rate.py`), figure ATHAD/doc/perid_spike_draft.png. `ATM_CLOUD_PROBE_J=<j,j,..>` prints `ATM_CLOUD_PROBE` for those rows (j = 0 is 90 N) instead of the
equator; unset, its lines are the same. Byte check (2 it, 4 threads, every writer at 2) against `965ab8e`'s source: defaults, W1's settings, and W1's
settings with the rows 16 / 16 each, the equator probe's lines identical. `make test` passes. **S1** = W1's settings, 50 it, stride 10, 24 threads,
359 s, exit 0, no NaN. Its three slices at it 50 are NOT byte-identical to W1's: cloud differs by at most 4e-5 g/kg (1.7e-5 of the range), T by
2e-7 C; not traced (24 threads, another nm and diagnostic stride).

**The cause of the growth (in two parts, SaturationAdjustment and the meridional ice pass).** At level 15 (13.1 km, -13 C):
1. `adjustSaturation`'s loop goes to a target between q_sat over water and over ice, by the cell's cloud / ice share; once the ice is used up the
   target is the WATER value. At 58 N it evaporates 0.0706 g/kg, all the ice (0.00068) included.
2. `clampAndFade` then removes everything above the ICE value (`saturationPressureAuto` below 0 C) and puts it all in CLOUD wherever T >= t_00
   (-37 C); its comment says "ice below freezing". So each call turns the arriving ice into cloud (net dcloud +0.00063, dice -0.00068).
3. The meridional ice pass brings new ice from 60-62 N (it 40-50, per 10 it: ice smoothing +0.0035, SaturationAdjustment ice -0.0036, cloud +0.0033,
   total cloud +0.0036 g/kg).

Checks (offline, with the model's own water formulas): `newton.cpp`, a copy of both steps, gives S1's dc, dcloud and dice for 56-60 N at it 50 to 1e-6 g/kg and
dT to 1e-5 K. `pump.cpp` (both steps + the ice pass, level 15 only, T and p fixed, from W1's it 0) gives the cloud at 58 N: 0.1074 / 0.1394 at it 50 / 200, W1 0.1079 /
0.1420; **without the ice pass it stays at 0.0733**. The outcome depends on the cell's cloud: in the 58 N cell, above 0.0706 g/kg (the cloud + ice the loop needs to
evaporate) the ice becomes cloud; below it cloud can become ice. The switch is not one-way: at 0.041-0.050 the loop does not settle within 20 passes and below about 0.049 the ice goes too.
At 57 N it alternates between two results (cloud + ice gone, or ice +0.014 g/kg), the same after 2000 passes, by whether the pass number is even or odd.
**The 0 C line one level below is withdrawn as the likely cause:** level 15 alone reproduces the growth. What sets the small peak at it 0 (0.071 against
0.060) and whether the line has a part in it is not traced. In the smoothing stage c falls and cloud rises by about 6e-5 g/kg per call in the row means
(SaturationAdjustment does about the opposite): smoothing alone cannot turn one into the other. NOT traced.

**The polar rain rate** (`polar_rate.py`, probe at 86 N, 9.2 km, it 48 -> 198): in W1 cloud and T are flat, the snow falling in rises 44 -> 63 mm/d (V1 65 -> 163),
and melting and shedding of that snow give nearly all the rise of S_r; autoconversion does not. Ice at 14.6 km above it rises 0.00002 -> 0.0013 g/kg and the snow at
13.1 km 0.006 -> 0.41 mm/d; that this feeds the snow is likely, not tested. **The ice itself** (`ice_offline.py`, arithmetic): today's ice pass alone, from W1's
it 50, gives 0.00119 g/kg at 86 N, 14.6 km at it 200 (W1 0.00130) and 0.00088 at 89 N (0.00098).

**Fixes, drafted only, none in the model** (pump.cpp, 100 calls from W1's it 0; cloud at 58 N, today 0.1394): (1) no meridional ice pass 0.0733; (2) `clampAndFade`
gives back the ice the loop took as ice 0.0714; (3) the loop uses `clampAndFade`'s limit 0.0639 (about 0.01 g/kg less cloud and less ice, from it 50 vapour +1 to +2 %;
all rows settle). Also tried: `clampAndFade` with the loop's limit, which removed most of the cloud (from it 50: 0.108 -> 0.038 at 58 N). No rain, wind or RK4 in these.

## `ATM_ICE_NO_MERID=1` -- no meridional smoothing of the ICE in `ATM_MOIST_SMOOTH` = 1, 2 (2026-12-01), default 0 = off (fix 1 of the spike)

Register rows HAD-RK-BASE, HAD-S-RATES. `dampMoist()`: skips only the meridional pass of ice (set-up call included); the zonal pass is unchanged; no effect in mode 0. With
`ATM_C_NO_MERID` and `ATM_CLOUD_NO_MERID` no meridional moisture pass is left. python/noimerid_2026-12-01 (`run.sh`, `gate.py` with its checksum, `passes.py`, `cmp.py`,
`where.py`, `vert.py`), figure ATHAD/doc/perid_noimerid_results.png.

**Byte check** (2 it, 4 threads, every writer at 2, against `43f61e3`'s source): defaults, the knob in mode 0 and W1's settings without it 16 / 16 each; with it 4 / 16 and
no meridional pass at all. `make test` passes. **I1 = W1 + the knob**, 200 it, 24 threads, 1296 s, exit 0, no NaN. Limits fixed before the code (V1's, W1's and the offline
numbers known), not changed; `gate.py` tried on W1 first rejected it.

| (slice k = 87; poles = 8 rows at each) | W1 | I1 | limit (I1) |
|---|---|---|---|
| cloud at 58 N and S, 13.1 km, it 50 -> 200 [g/kg] | +0.0341 | +0.0006 = **1.8 %** | 10 % of W1's: met |
| same, value at 200 (offline 0.073) | 0.1420 | 0.0721 | 0.09: met |
| ice at 86 N, 14.6 km, it 50 -> 200 [g/kg] | +0.00129 | +0.00010 = **7.5 %** | 10 % of W1's: met |
| snow into 86 N, 9.2 km, ice-scheme call 25 -> 100 [mm/d] | 44.1 -> 62.6 | 44.5 -> 47.6 (+6.9 %) | +10 %: met |
| \|S_r\| at 87 S, 9.2 km, it 50 -> 200 [g/(kg s)] | 0.00423 -> 0.00576 | 0.00427 -> 0.00455 (+6.6 %) | +10 %: met |
| largest \|S_r\|, poles; graupel | 0.0056 -> 0.0058; none | 0.0056 -> 0.0056; none | +10 %; 0: met |
| **meridional zigzag, ice, rest, it 50 / 100 / 150 / 200** | at most 0.0012 | 0.0493 / 0.0511 / **0.0530** / 0.0503 | 0.05: **NOT MET**; +20 %: met |
| **meridional zigzag, cloud, rest, it 50 / 100 / 150 / 200** | 0.0185 -> 0.0262 | 0.0041 / 0.0063 / 0.0101 / 0.0091 | 0.02: met; +20 % (it is +119 %): **NOT MET** |
| **vertical zigzag, cloud, rest, it 200** | 0.0810 | **0.0811** | V1 (0.0671) + 20 %: **NOT MET** |
| **vertical zigzag, ice, rest, it 200** | 0.2211 | **0.2672** (+20.8 %; it 50: 0.2816) | W1 + 20 %: **NOT MET**; growth +20 %: met |
| vertical zigzag, ice, poles, it 50 -> 200 | 0.373 -> 0.475 | 0.375 -> 0.371 | +20 %: met |
| largest cloud-column change [mm] | +0.46, the equator | +0.465, the equator | 1: met |

All other limits are met (vapour noise, polar cloud and ice noise, water: 6.8e-12 % per moist step, air rows -0.0041 %). OLR last 138.34, 18 km 0.998, as W1.

- **Confirmed by the model:** the ice pass supplied the spike and the polar ice at 14.6 km. Snow and S_r at the poles nearly stop rising with it: consistent with ice -> snow -> rain rate,
  but the steps are not tested separately. The snow still rises slowly (+6.9 %).
- **The ice noise** is largest at level 15 beside 58 degrees: 0.0082 / **0.0000** / 0.0081 g/kg at 59 / 58 / 57 (the same from it 50 on; no ice from 56 on). Also 33-34 degrees at
  16.2 km. This is the pattern of the offline run without the ice pass. Consistent with the two results of `adjustSaturation`; not tested in the model with fix 2 or 3.
  There is also an ice edge at 14.6 km, 76 / 77 N (0.0067 / 0.0001 g/kg), which the smoothing had spread poleward.
- **CORRECTION: the spike did not cause all of W1's missed vertical cloud limit.** It is 0.0811 in I1 without the spike. In W1 the columns at 55-61 degrees hold 31 % of the sum of squares,
  in I1 1 %; in I1 95 % is at 16.2 km (64 % at 28-36 degrees), where cloud thins through the 0.001 g/kg cutoff of the measure; 65 % is in 15 cells of 0.001-0.002 g/kg. Without those thin cells
  (cutoff chosen AFTER the result): V1 0.0483, W1 0.0665, I1 0.0484. The limit stays NOT MET. What makes the uneven thin cloud at 16.2 km, 32-34 degrees (0.0007, 0.0012, 0.0005) is not traced.
- The N-S cloud growth in I1 starts from 0.0041 and reaches 0.0101; at it 200 80 % of its sum of squares is in cells of 0.001-0.002 g/kg. Not shown to be settled.
- NOT a default. The limit mismatch in SaturationAdjustment and the loop that does not settle remain. 200 it are ~2 min of horizontal transport.

## Fixes 2 and 3 for `SaturationAdjustment`, compared offline without smoothing (2026-12-01): neither is enough; nothing in the model

Register rows HAD-RK-BASE, HAD-S-RATES. python/satfix_2026-12-01 (`cells.cpp`, `cells.py`, `compare.py`), figure ATHAD/doc/perid_satfix_draft.png. No model run. The copy of both
steps (loop + `clampAndFade`'s supersaturation removal; see the spike section) on every cell of I1's slice (k = 87), levels 13-18, rows 1-179: T back to its start before each call,
p fixed, no smoothing, rain, wind or RK4. Fix 2: `clampAndFade` first gives back the ice the loop took, as ice. Fix 3: the loop uses `clampAndFade`'s limit.

**How far today's version follows I1** (rms over the rows): it 0 -> 50 (25 calls), levels 15-17: error at most 6 % of the model's change in cloud and 3 % in ice; vapour 1 % at levels
15 and 16, about 20 % at 17. At 10.4 and 11.7 km the cloud error is 23 and 16 %. **After it 50 it misses almost all of the later changes** (except some cloud at 16.2 km), and
the changes at 18 km: other processes make those. So only levels 15-17 over the first 50 iterations are compared; calls after that are a stability check.

| 25 calls from it 0: 13.1 / 14.6 / 16.2 km | I1 at it 50 | today | fix 2 | fix 3 |
|---|---|---|---|---|
| mean ice [0.001 g/kg] | 2.1 / 2.5 / 2.0 | 2.1 / 2.5 / 2.0 | 2.2 / 2.5 / 2.0 | **0.5 / 0.4 / 0.5** (-76 / -86 / -74 %) |
| N-S zigzag, ice | 0.102 / 0.020 / 0.035 | 0.102 / 0.020 / 0.035 | **0.068** / 0.024 / 0.033 | **0.39 / 0.35 / 0.23** |
| N-S zigzag, cloud | 0.016 / 0.006 / 0.002 | 0.016 / 0.006 / 0.002 | 0.012 / 0.004 / 0.000 | 0.021 / 0.045 / 0.125 |
| mean cloud [g/kg] | 0.0814 / 0.0235 / 0.0018 | 0.0813 / 0.0235 / 0.0018 | 0.0812 / 0.0234 / 0.0018 | 0.0745 / 0.0233 / 0.0032 |

From it 50, 25 calls, at 13.1 km: ice zigzag 0.102 with all three (cloud 0.0158 today and fix 2, 0.0095 fix 3); fix 3 ice -20 %, cloud -10 %, vapour +1.2 %.

- **Fix 2** hardly changes the state. It helps at 13.1 km from it 0, but 58 degrees still has no ice beside 59 and 57 (0.0078 / 0 / 0.0079 g/kg); 56 now has ice too. From it 50 nothing
  improves there. It also removes the small uneven cloud at 33 degrees, 16.2 km.
- **Fix 3** makes the ice very uneven from it 0 (cells with and without ice alternate, also at the 76 / 77 edge and 28-34 degrees) and takes most of it away.
- **Settling** (20 passes, 716 cells of levels 14-17, call 1 / call 25): from it 0 today and fix 2 65 / 54, fix 3 0 / 0; from it 50 today 160 / 107, fix 2 160 / 105, fix 3 110 / 56. Fix 3's unsettled
  cells in call 1 hold at most 2e-6 g/kg of cloud + ice; today's up to 0.049. So "every row settles" (the spike draft, level 15) is true for the cells with more than traces in call 1, not for all
  cells. From these states 20 against 21 passes changes no cell by more than 1e-4 g/kg (after 25 calls from it 50 two cells with fix 2), unlike W1's 57 N cell; it is state dependent.
- Today's result still changes after 100 calls from it 0 (9e-4 g/kg between calls 100 and 101, 7e-4 between 100 and 102; which cells is not traced); fix 2 4e-5 and 0, fix 3 0.
- Water is kept to rounding (4e-16 g/kg per call) and heat to 7e-5 K in all three.
- Common to both, not fixed by either: the loop splits evaporation and condensation between cloud and ice by TEMPERATURE, whatever the phase limits say. That this is what leaves rows with and
  without ice side by side is likely, not tested. A different rule (a fix 4) is not designed yet.

## Fix 4: one phase rule for `SaturationAdjustment`, compared offline (2026-12-02): fix 6 removes the zigzags; nothing in the model

Register rows HAD-RK-BASE, HAD-S-RATES. python/phase4_2026-12-02 (`cells.cpp` = the 12-01 copy + fixes 4-6, `compare.py`, `draw.py`, `compare.out`), figure
ATHAD/doc/perid_phase4_draft.png. No model run; same set-up as fixes 2 / 3 (I1's slice, levels 13-18, T reset each call, no smoothing, rain, wind or RK4).
Fixes 0 / 2 / 3 of the new build give byte-identical output to the 12-01 binary.

Today the phase decision is made in three places that disagree: the loop's target is weighted by the cell's OWN cloud / ice share (so a cell with
ice and one without, at the same T and p, go to different targets: the two results of the spike), the loop splits each change by T (CND / DEP), and
`clampAndFade` limits at the ice curve below 0 C and puts the whole excess into cloud above t_00. Candidates, each ONE rule in both steps:

- **fix 4**: limit q_mix = CND q_w + DEP q_i in both, every change split CND / DEP.
- **fix 5**: fix 4, then the cell's TOTAL condensate re-split: cloud = CND (cloud + ice), ice = DEP (cloud + ice), with the latent heat of fusion.
- **fix 6**: today's limit (ice curve below 0 C) in both steps (as fix 3), clamp excess split CND / DEP, then the total re-split as in fix 5.

| 25 calls from it 0, 13.1 / 14.6 / 16.2 km | today | fix 3 | fix 4 | fix 5 | fix 6 |
|---|---|---|---|---|---|
| mean cloud [g/kg] | 0.0813 / 0.0235 / 0.0018 | 0.0745 / 0.0233 / 0.0032 | 0.0375 / 0.0015 / 0.0020 | 0.0316 / 0.0002 / 0.0002 | 0.0592 / 0.0106 / 0.0003 |
| mean ice [g/kg] | 0.0021 / 0.0025 / 0.0020 | 0.0005 / 0.0004 / 0.0005 | 0 / 0 / 0.0001 | 0.0059 / 0.0013 / 0.0019 | 0.0158 / 0.0130 / 0.0034 |
| mean vapour [g/kg] | 0.720 / 0.262 / 0.0662 | 0.728 / 0.264 / 0.0662 | 0.766 / 0.286 / 0.0678 | as fix 4 | as fix 3 |
| N-S zigzag, cloud | 0.016 / 0.006 / 0.002 | 0.021 / 0.045 / 0.125 | 0.003 / 0.037 / 0.094 | 0.004 / 0.000 / 0.000 | **0.002 / 0.005 / 0.000** |
| N-S zigzag, ice | 0.102 / 0.020 / 0.035 | 0.39 / 0.35 / 0.23 | 0 / 0 / 0.24 | 0.001 / 0.039 / 0.034 | **0.000 / 0.022 / 0.033** |

(The remaining ice "zigzag" of 0.02-0.03 at 14.6 / 16.2 km in fixes 5 / 6 is the edge of the ice region, the model's own it-50 value is 0.020 / 0.035;
the figure shows smooth profiles.) From it 50 the same order. All: water to 4e-16 g/kg per call; heat at most 2.6e-7 K (fix 6), 8.8e-6 (fix 5), 6.6e-5 (today).
Between call 100 and 101 / 102: today 9e-4 / 7e-4 g/kg, fixes 4-6 0 (or 1e-130). Loop not settled within 20 passes in its last call (levels 14-17, of 716):
fix 6 0 (from it 0) / 56 (from it 50), as fix 3; fixes 4 / 5 85 / 141 -- the state does not change between calls, which cells and how much they hold is not checked.

- **The limit decides the amount.** With q_mix (fixes 4, 5) the vapour stays above ice saturation and 54-94 % of the cloud at 13.1-14.6 km goes. With the ice
  limit (fix 6) the total condensate is fix 3's (-10 % at 13.1 km against today, vapour +1.2 %).
- **The total re-split decides the noise.** Splitting only the change (fixes 3, 4) keeps today's composition dependence through the availability fallback (ice used up ->
  evaporation from cloud), and 16.2 km alternates cell by cell. Re-splitting the total removes it: same T and p, same result.
- **Fix 6 is the candidate.** Profiles smooth at the spike, the 76 / 77 N edge and the thin cloud at 33 deg; total water as fix 3.
- **What it costs, not tested:** (1) between -37 and 0 C the phase becomes DIAGNOSTIC: every call overwrites what the ice scheme did to the phase (freezing,
  deposition, melting at those T); (2) much more ice: at 13.1 km 0.016 against 0.002 g/kg (DEP = 0.35 there), which feeds snow and so the polar rate of
  HAD-S-RATES; (3) linear CND is today's choice, not checked (IFS used a quadratic). Only a model run answers (1) and (2).

## `ATM_SAT_PHASE_RULE=1` -- one phase rule in `SaturationAdjustment` (fix 6, 2026-12-02), default 0 = off

Register rows HAD-RK-BASE, HAD-S-RATES. The fix 6 of the section above, in `SaturationAdjustment.h` (the comment at `phase_rule` has the rule):
`adjustSaturation`'s target is `clampAndFade`'s limit (`saturationPressureAuto`, the ice curve below 0 C) instead of the cloud / ice-weighted one;
`clampAndFade`'s supersaturation removal splits its excess CND / DEP (L_v / L_s) instead of all to cloud above t_00; then, in every cell that can
hold a condensed phase, the total condensate is re-split cloud = CND (cloud + ice), ice = DEP (cloud + ice), the heat of fusion to T.
CND = clamp((T - t_00) / (t_0 - t_00)). So the phase is diagnostic between -37 and 0 C, all liquid above 0 C, all ice below -37 C.
python/phase6_2026-12-02 (`run.sh`, `gate.py` with its checksum).

**Byte check** (2 it, 4 threads, every writer at 2, against `fac4b2e`'s source = the 12-01 runs of python/noimerid_2026-12-01): defaults 16 / 16,
I1's settings 16 / 16, I1's settings + the knob 4 / 16. Water with the knob: about 1e-11 % per moist step, no NaN.
**P6 = I1 + the knob**, 200 it, 24 threads, 1289 s, exit 0, no NaN. Limits fixed before it started: I1's gate unchanged, P6 in I1's place (fed I1
itself, the gate gives I1's verdict, the same four limits missed). **NOT ALL LIMITS MET; the knob stays off (the user, 12-02).**

| (slice k = 87, it 200 unless said) | I1 | P6 | limit |
|---|---|---|---|
| meridional zigzag, ice, rest | 0.053 | **0.0188** | 0.05: met |
| meridional zigzag, cloud, rest, growth it 50 -> 200 | +119 % | **+1.6 %** | +20 %: met |
| vertical zigzag, ice, rest | 0.267 | **0.245** | W1 + 20 % = 0.265: met |
| **vertical zigzag, cloud, rest** | 0.0811 | **0.1356** | V1 + 20 % = 0.0805: **NOT MET, worse** |
| **vertical zigzag, cloud, poles** | -- | **0.0817** | 0.0806: **NOT MET** |
| **vertical zigzag, ice, poles** | 0.371 | **0.669** (0.667 at it 50, flat) | W1 + 20 % = 0.570: **NOT MET** |
| cloud at 58 N / S, 13.1 km, it 50 -> 200; at it 200 | +0.0006; 0.072 | +0.0004; 0.041 | 10 % of W1's; 0.09: met |
| polar ice growth, 86 N 14.6 km; snow into 86 N; \|S_r\| 87 S | 7.5 %; +6.9 %; +6.6 % | 7.5 %; +2.5 %; +2.3 % | met |
| graupel; water per moist step; air rows drift | 0; -; -0.0041 % | 0; 5.7e-12 %; -0.0041 % | met |

Information, P6 against I1 at it 200: cloud at 13.1 / 14.6 / 16.2 km -27 / -54 / -80 %, ice x7.3 / x5.0 / x1.6, vapour and OLR (138.3) unchanged;
the largest printed snow rate 14 190 -> 22 030 mm/a (+55 %). The snow into 86 N is 93 mm/d against I1's 44 already at call 25.

- Three of I1's four missed limits are met; the fourth gets worse. The vertical cloud noise away from the poles sits at 14.6 and 16.2 km (42 / 55 % of the
  sum of squares), **80 % of it in cells of 0.001-0.002 g/kg** (I1 65 %): the CND weight goes to 0 at -37 C, so the liquid layer ends in a thin tail
  (largest cell: 69 N, 0.1103 / 0.0226 / 0.0011 / 0 g/kg at -4.5 / -17.6 / -33.1 / -50.7 C) that the relative measure, divided by the local value at the
  0.001 g/kg cutoff, scores high. Without those cells 0.0615 (V1's limit 0.0805) -- a cutoff chosen AFTER the result, so the limit stays NOT MET.
- The polar vertical ice is a level the rule sets in the first 50 iterations (the re-split), not a growth.
- Open, not done: a rule without the thin liquid tail (e.g. IFS's quadratic weight), offline first; or a cutoff for the vertical measure agreed beforehand.

## Step 4: the 500-iteration run S4 on I1's settings (2026-12-02); two rows closed, the polar ice open

Register rows HAD-S-RATES, HAD-RK-BASE; closes PERID-SUBSAT-CLOUD and PERID-DRY-TOP (the user, 12-02); opens PERID-POLAR-ICE. python/step4_2026-12-02
(`run.sh`, `gate.py` with its checksum, `gate.out`). **S4 = I1's settings** (`ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1
ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1 ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1`, `ATM_SAT_PHASE_RULE` off), from scratch, 500 it, 24 threads, 3185 s, exit 0, no NaN;
binary = the build of `19a7f89`. Limits agreed with the user BEFORE the run; judged at every output it 250-500.

| agreed quantity | limit | S4 |
|---|---|---|
| the dip: lowest e/p_sat in cells with cloud, 0.5-5.2 km; equator 1.6 km | >= 0.97 | 1.0000; 1.0000 (P0 0.83, run_1000 0.50) |
| dry layers: latitudes with a lapse > 9 K/km below 6 km | 0 | 0 (steepest 7.27 K/km) |
| the 13-18 km rise: largest e/p_sat at levels 15-18; equator change it 200 -> 500 | <= 1.05; <= +0.01 | 1.0003; <= 0.0001 |
| water: air rows, frozen weights, 500 it; per moist step | 0.05 %; 1e-5 % | -0.0106 %; 7.4e-12 % |
| graupel; OLR against I1 at it 200 | none; 0.5 % | 0 of 501; 138.2 / 138.3 |

**NOT ALL LIMITS MET** -- four limits carried over from I1's gate (the user: its met limits as they were, its four missed noise limits as growth it 200 -> 500
<= +20 %): polar ice at 86 N 14.6 km +0.000236 g/kg (limit 0.000129, 10 % of W1's it 50 -> 200), snow into 86 N 9.2 km 47.6 -> 54.7 mm/d (+15 %, limit +10 %),
|S_r| at 87 S +14 % (limit +10 %), meridional cloud zigzag away from the poles 0.0087 -> 0.0106 (+21 %, its level limit 0.02 met). These are I1's slow
trends of it 50-200 at about the same rate per iteration over twice the window: the polar ice -> snow -> rain chain still rises at 500 it. Met: the
58 N / S spike (0.073 g/kg, +0.001 in 300 it), every polar noise limit, the cloud column. S4 at it 200 against I1 at it 200: cloud and ice within 1.4e-4 g/kg,
T 1.2e-7 K (run-to-run). NOTE: on I1's settings, not at the defaults -- the knobs that make this state are still default 0.

## `ATM_CLOUD_PROBE_K=<k>` -- the cloud probe on one longitude column (2026-12-02), print-only

Register row PERID-POLAR-ICE. `cloudProbe()` in `cAtmosphereModel.cpp`: with `ATM_CLOUD_PROBE_K=<k>` the probe follows column k instead of the mean over
k = 1..km-2; unset, the mean as before. WHY: that mean includes k = 1 and km-2, which carry the longitude seam's values. At 86 N, 14.6 km, it 40
(python/polarice_2026-12-02, T2's panorama, I1's settings) the seam columns k = 0, 1, 359, 360 hold 0.0014059 g/kg of ice against 0.0000002 in the interior
(~7000x), with the vapour lower by the same amount and T 0.0025 K colder; the anomaly falls ~3x per column (k = 2: 0.00047, k = 3: 0.00016). So the mean
probe (T1) reported the seam: its "smoothing turns vapour into ice" was the zonal pass spreading the seam's ice, which SaturationAdjustment then evaporated.
The seam itself is not traced. **Byte check** (2 it, 4 threads, every writer at 2, against the build without the option): probe off, probe on, and probe on
with `_K=87`, 16 / 16 output files identical each; the probe's 984 lines identical without `_K` and different with it.

**What the interior column shows** (T3, I1's settings + the probe at k = 87, 200 it, 24 threads; 86 N, 14.6 km, it 100 -> 200): ice +0.0000780 g/kg, of
which SaturationAdjustment deposits +0.0000744 out of vapour that RK4 brings in (+0.0000643, steady), RK4's own ice change +0.0000036; the smoothing 0.
86 S identical. Hypothesis then: the ice -> snow sink reaches the state only through RK4's rates, scaled far too weak (HAD-S-RATES), while the
deposition is applied directly.

### T4 and T5: `ATM_RATE_SCALE=1` on T3's settings (2026-12-02)

Both in python/polarice_2026-12-02 (run4.sh / run5.sh, bin_k = the build of 063ecbd, 24 threads, probe at k = 87; verdict rules verdict4.txt and
verdict5.txt fixed and hashed BEFORE each run; parse3.py reads the probe). Exit 0, no NaN in either.

**T4 (200 it): the hypothesis as stated is WRONG.** Ice at 86 N, 14.6 km, it 100 -> 200: +0.0000819 g/kg against T3's +0.0000780 (105 %; the rule
needed <= 50 %). The knob is live (equator cloud at 11.7 km 0.264 -> 0.185 g/kg), and RK4's ice term turns from a source into a sink
(-0.0000034), but the sink is correctly scaled and SLOW: S_i_au = 1e-3 /s on ~0.6 s per iteration. Estimate written into verdict5.txt: a plateau near
1e-3 g/kg with an e-folding of ~1700 it.

**T5 (1000 it): the estimate holds up to it 680, then a polar event takes over.** Ice at 86 N, 14.6 km, per 100 it (RK4 sink / SaturationAdjustment /
net, g/kg; state at the end):

| it | RK4 | SatAdj | net | ice |
|---|---|---|---|---|
| 100-200 | -0.0000034 | +0.0000854 | +0.0000819 | 0.000110 |
| 300-400 | -0.0000183 | +0.0000885 | +0.0000702 | 0.000256 |
| 500-600 | -0.0000309 | +0.0000910 | +0.0000601 | 0.000380 |
| 600-700 | -0.0000659 | +0.0102726 | +0.0102067 | 0.010566 |
| 900-1000 | -0.0008646 | +0.0003674 | -0.0004972 | 0.008997 |

- To it 600 it bends as predicted: 500-600 at 0.73 of the early rate (estimate 0.79); the RK4 sink is ~9 % of the ice per 100 it, early and late;
  supply / sink = 0.0000910 / 0.088 = 1.0e-3 g/kg, the predicted plateau.
- **Between it 680 and 700** levels 13-16 (10-15 km) at 86 N cool 2.5-2.8 K (levels 11-12 and 17-18 do not); SaturationAdjustment then condenses
  0.21 g/kg of vapour into cloud at 10.4 km and deposits 0.010 g/kg of ice at 14.6 km (25x the ice). The cooling is the net of the t smoothing pass
  and `densities()` (+15.2 / -18.1 K at 14.6 km, the signs reversed at 10.4 km); why that balance moved is NOT traced. It builds up first: snow
  into 86 N 41 -> 36 mm/d to it 400, then 53 (600), 165 (680), **259.2 = `P_max_flux` at 700**, ~233 at 1000. |S_r| 87 S 9.2 km 0.00021 -> 0.00122.
- After it the ice decays ~5 % per 100 it (e-folding ~1900 it, the sink's own time scale); new balance ~0.0039 g/kg. 86 S identical to 86 N in every
  digit (symmetric, not the seam, not thread noise). e/p_sat at 13-18 km stays at most 1.0003.
- verdict5.txt's ratio is -6.1, which its rule reads as BENDS. Recorded as **the rule did not measure what it was written for**: the late window is
  the relaxation after the event, not the approach to the plateau.

**And the knob makes the liquid deck rain out** (found in T5; doc/perid_t5_latitude.png in ATHAD). Cos-lat mean cloud-water column 160 -> 113 -> 80
-> 57 -> 41 -> 29 kg/m2 at it 0 / 200 / 400 / 600 / 800 / 1000, ~16 % per 100 it, from it 0 on; vapour column flat (1243.6 -> 1242.5). The water
budget closes it: the moist block conserves water, the loss is in RK4 (`rhs_cloud += S_c rate_fac`, S_c = ... - S_c_au - S_ac), total water
99.94 -> **91.12 %** of the reference (T4: 3.1 % in 200 it; T3 without the knob: cloud 10.82 -> 10.81 %). Rate: `S_ac = c_ac cl Rain^(7/9)` with
the rain flux on `P_max_flux` below ~10 km (Rain = 3e-3) is 2.6e-3 /s x cl, at 0.6 s per iteration 14.5 % per 100 it, plus 2.4 % from S_c_au: 17 %
against 16 % seen. **The water lost equals the rain formed** (the `[precip cap]` cut-off + the surface flux) at every window, ratio 1.039-1.042,
7 000-37 000 mm/d, of which 259.2 mm/d (the cap) reaches the ground as a flux; the rest is in no field. So under `ATM_RATE_SCALE=1` the reported
precipitation is ~3 % of the real one, and the deck (initCloudIce's 160 kg/m2) is not in balance with its supply (SaturationAdjustment re-condenses
~4 300 mm/d late in the run). Step 4's water limit (|drift| <= 0.05 %) is broken by T4 and T5; S4 met it without the knob.

T5 wrote no panorama, sphere, cloudview or restart (panorama_print 100000, restart off); a rerun for them was declined.

**The it-690 event, traced from T5's log (2026-12-02, no new run): `densities()`' saturation switch, set off by the rain-out.** At 86 N (86 S
identical), the probe's state after `densities()`:
1. Level 12 (9.2 km) loses vapour in RK4, ~-0.010 g/kg per 100 it to it 600 (which RK4 term is not attributed: T5 has no split of RK4's water
   tendency).
2. Up to it 600 SaturationAdjustment made it up from the layer's own cloud (+0.0109 g/kg of vapour per 100 it).
3. That cloud is used up (0.027 g/kg at it 400, 0.000004 at 600), rained out by S_ac like the global deck above; after it nothing refills the vapour.
4. Level 12's c / q_sat as `densities()` tests it: 0.99903 (600), 0.99578 (660), 0.99240 (680), **0.98890 (700)**, against the 0.99 threshold
   (`ThermoAtm.h`, `saturated = q_v >= 0.99 q_s || q_v + cloud + ice >= q_s`); no cloud, so the `ATM_MOIST_CLOUDY` half fails too.
5. The lapse from level 12 to 13 turns moist -> dry: level 13 273.29 -> 270.63 K (-2.66 K), levels 14-16 -2.5 to -2.9 K with it; level 17 is on
   t_skin and does not move.
6. Levels 13-16 are then supersaturated: SaturationAdjustment condenses 0.19 g/kg of cloud and 0.011 g/kg of ice at 10.4 km, 0.010 g/kg of ice at
   14.6 km (x25); the snow into 86 N rises to the cap.

So the 0.99 test is an on/off switch on the lapse rate of the whole prescribed column above: a 1 % humidity change at one level moves 10-15 km by
~2.7 K in one step. Its comment chose 0.99 against flicker between levels; it still switches in time wherever a cloud-free layer under a cloud
dries slowly. The RK4 drying of level 12 about triples after the switch (-0.046 g/kg per 100 it, it 700-800). 82 N had not switched by it 1000.
Open: the RK4 term that dries level 12; whether to blend the dry and moist lapse over a humidity band (e.g. 0.97-1.00) instead of switching at
0.99; whether `ATM_RATE_SCALE=1` should wait until the deck is in balance.

## `ATM_TRACE_PROG` -- SO2 and NH3 as prognostic trace gases with rain and ocean sinks (2026-11-28), default 0 = off

Register row PERID-TRACE-CHEM. `atmosphere/TraceGasAtm.h` (the full derivation is its header comment). WHY: SO2 and
NH3 were a FIXED well-mixed share of the background (f_bg 0.117 / 0.031 of q_b): no transport, no source, no sink,
although the background opacity is 639x the lumped kappa_bg and both gases are highly soluble over this liquid,
raining sea. Unset, nothing of it runs and the output is byte-identical to the model before (check below).

**FROZEN 2026-11-29 (the user's decision): kept, default off, NOT extended.** There is no chemistry in it -- transport,
wet removal, ocean uptake and the opacity hook, nothing else -- and no run with it on has been read for OLR,
precipitation or the circulation, so it has no measured climate effect. Do not add species (CH4, H2, CO stay background,
PERID-TRACE-SLOW) and do not tune the sinks. What it found stays live, and it is about the host model, not the gases:
a mass-fraction tracer's column mass drifts with both sinks off (+0.6 % per 10 iterations; CO2 +0.072 % in the same run),
register row PERID-TRACER-DRIFT. Unfreeze only on a decision that the precipitation rate is a physical base for a
wet-removal rate.

**THAT DECISION IS MADE, AND IT IS NO (2026-11-29; delegated by the user, made from existing output, no new run).**
Read from `python/ldown_2026-11-28/L0/run.log` (400 it): both inputs of the wet removal sit on caps. The production
rates `S_r`, `S_s`, `S_g` are pinned at **+-1.000000 g/kg/s = `S_max` = 1e-3 kg/kg/s** (`cAtmosphereModel.cpp:1943`,
justified in its comment by "the steep Andes"), against at most 5.7 g/kg of cloud water, so the condensate's turnover
time is ~6 s -- the cap's number, not a microphysical one. The surface precipitation is **777.60 mm/d as a global
AVERAGE and as the maximum**, i.e. 3 x 259.2 mm/d = rain, snow and graupel each on `P_max_flux` everywhere. That is
**~81x the energetic limit** (absorbed + geothermal 270.91 W/m2 / L ~ 9.6 mm/d) and 87x the model's own evaporation
(8.87 mm/d, which sits at that limit), while precipitable water holds at 1385.5 mm instead of emptying in under two
days -- so the reported flux is not a mass flux the water budget honours. A rain sink built on either number removes
gas at the caps' rate. **The trace-gas code stays frozen.** A wet-removal rate needs a precipitation that is not on
its caps (HAD-PRECIP-CAP's question, here) or a basis that does not go through it -- e.g. the evaporation-matched
steady state P = E, or a prescribed removal timescale; neither is written.

- **(a) `ATM_TRACE_PROG=1`** -- `so2`, `nh3` [kg/kg] on CO2's path: CO2's RHS terms (central-difference advection,
  diffusion with `sc_CO2` and the density term) in every boundary branch of `RHS_Atm_Turb.cpp`, the same in-place
  RK4 stages (clamped at 0), the radial / theta / phi / surface / pole boundary passes, the restart dump (four
  arrays appended: a dump with the knob is not readable without it). Start: q_x = f_bg[x] (1 - q_v - q_CO2), the
  background share they replace. R_mix / cp keep the fixed background composition.
- **(b) `ATM_TRACE_WET`, `ATM_TRACE_OCEAN`** (default 1 with PROG), operator-split after the moist physics of each
  iteration. Rain: the precipitation production R_p = S_r + S_s + S_g [kg/kg/s] removes the share R_p dt / q_cond
  of the condensate, and the gas goes with it in its dissolved share f_aq = H* R T L / (1 + H* R T L) of the
  LIQUID cloud water (L its volume fraction), H* the effective Henry constant from Seinfeld & Pandis (SO2: H 1.23
  M/atm, K1, K2; NH3: H 62 M/atm, Kb, Kw; van 't Hoff in T), [H+] from `ATM_TRACE_PH` (default 5.0, assumed, not
  computed). Ice takes up nothing; nothing is re-released where rain evaporates. Ocean: the first air cell over a
  liquid-water surface (the FluidPhase code-10 test) loses q (1 - exp(-v_dep dt / dz_1)), `ATM_TRACE_VDEP` default
  0.01 m/s, an infinite sink. dt = dt L_atm / u_0 x `ATM_TRACE_ACCEL` (default 1; ~0.03 s per iteration here). Every
  removal is applied to the RK base copy `so2n` / `nh3n` too: the loop runs moist block -> RK (so2 = so2n + k dt) ->
  copy, so a change to `so2` alone was overwritten in every integrated cell (measured: the monitor removed 25 kg/m2
  while the inventory moved 4e-8). The ocean sink is invisible at ACCEL 1; the RAIN sink is not -- the model's
  microphysics converts condensate within seconds, and the wet removal inherits that speed.
- **(c) `ATM_TRACE_OPAC`** (default 1 with PROG; not with `ATM_BG_LUMPED=1`): the grey gas optical depth takes the
  local so2 / nh3 in place of their share of kappa_bg q_b, the other four background gases keep theirs.

Monitor at the diagnostic stride: `AGCM: trace gases: mean q SO2 .. NH3 ..; removed so far [kg/m2] rain .. ocean ..`.
Output: the species fields `SO2` and `NH3` (mass fractions; panorama, sphere and slices, `ATM_SPECIES_3D`) ARE the
prognostic fields when the knob is on (otherwise the fixed share).

**Measured (2026-11-28, from scratch, 1 thread, `scratchpad/trace*`, not kept):** knob unset 16 / 16 files identical to
`1e932ee` (2 it, panorama included). On, 20 it, global-mean column [kg/m2] start SO2 2152.1 / NH3 572.1:

| ACCEL | it | SO2 drop | SO2 removed (rain + ocean) | NH3 drop | NH3 removed |
|---|---|---|---|---|---|
| 1e5 | 10 / 20 | 320.5 / 428.2 | 331.5 / 454.9 | 191.5 / 191.4 | 191.5 / 195.9 |
| 1 | 10 / 20 | 8.8 / 13.2 | 21.4 / 43.6 | 25.5 / 42.2 | 28.4 / 49.6 |

At ACCEL 1e5 (20 it ~17 h) rain takes 20 % of the SO2 and 33 % of the NH3. The table's drop column is the OLD monitor
(interior levels, rho dz): the ~30-40 % "gap" at ACCEL 1 was NOT a sink leak. `ATM_TRACE_BUDGET=1` (print-only, below)
charged it to `densities()` and the BC passes, and with both sinks OFF the full-column inventory still grows +0.6 % per
10 it (densities +8.53, BC +4.50 kg/m2 SO2) while the model's own CO2 monitor drifts +0.072 % in the same run: the host
model does not hold a mass-fraction tracer's mass when densities() reshapes the pressure profile every iteration.
Subtracting that drift, the sinks remove what they report (10 it, ACCEL 1: -19.80 sinks + 12.27 drift = -7.53 against
-6.51 measured; the ~1 kg/m2 offset is the change before the first budget mark, the same in the sinks-off arm).
Register rows PERID-TRACE-CHEM, PERID-TRACER-DRIFT.

**`ATM_TRACE_BUDGET=1`** (print-only, needs `ATM_TRACE_PROG=1`): the change of the global SO2 / NH3 column [kg/m2] charged
to eight stages of the loop (rest + moist block, sinks, densities, forces..turbulence, BC passes, pre-RK, RK, post-RK),
printed with the monitor. The monitor and the budget weigh each layer by dp/g over the whole column, as `co2Column()`
(rho dz over the interior drifted with densities() even with no sink).

# Moved from README.md on 2026-11-26

The sections below were the technical part of README.md and were moved here verbatim (user: "CLAUDE.md everywhere"); the README keeps each heading with a one-sentence summary.

## The convection scheme is a moist convective adjustment since 2026-10-10 — the Tiedtke scheme is no longer called

**`ATM_CONV_SCHEME=<adjust|tiedtke>`, default `adjust`, at the user's instruction** ("replace
the Tiedtke scheme with a simple moist convective adjustment", then "the same switch in ATHAD
and ATHAD_PERID"). `ATM_CONV_SCHEME=tiedtke` restores the mass-flux scheme. **Every number in
this file recorded before this section was made with Tiedtke running.**

**What `adjust` is in this tree — it adds no routine.** A moist convective adjustment holds a
column on the moist adiabat where it is saturated and on the dry one where it is not, and lets
the resulting condensate rain out. Both halves already run here on every moist step:
`ThermoAtm::densities()` rebuilds `t` from the surface up with `SaturationH2O::moistLapse`
(invariant 4), which is the hard limit of an adjustment, and `SaturationAdjustment` plus the ice
scheme condense and precipitate. So `adjust` stops calling `MoistConvection` and zeroes `MC_t`,
`MC_q`, `MC_v`, `MC_w`, `P_conv` and the updraft / downdraft fields (`convectionStep()` in
`cAtmosphereModel.cpp`).

**Why the mass-flux scheme goes.** It is `ATOM_Precipitation`'s Tiedtke scheme with Earth
constants. In ATHAD_COND — whose `MoistConvection.h` was byte-identical to this tree's until that
day — it was measured on 2026-10-10 to form no rain, to cycle with the parity of `iter_prec` once
that is repaired, and, made consistent, to re-evaporate all the rain it forms (that tree's
README). **None of those measurements was repeated here**, and this tree's 12.5 bar column is
much closer to Earth's than ATHAD_COND's 60 bar, so they need not carry over in size.

**Measured here** — `config_port_new.xml` with `nm` = 20, from scratch, 8 threads
(`python/run_ca_tied`, `run_ca_adj`, `run_conv.sh`), last print: **127 of 180 printed extrema
identical.** Of the 53 that differ, 37 are the scheme's own fields going to zero (`M_u` max 757,
`MC_t` +2.8e-4 / −7.3e-5 K/s, `MC_q` ±1.4e-4 g/kg/s, `MC_v` ±2e-6, `MC_w` −1.2e-5 m/s2 — far
from their caps, unlike ATHAD's). The other 16 move in the 6th to 9th digit: max temperature
84.895765 → 84.895716 °C, max water vapour 20.998451 → 20.998413 g/kg, `Psi` 6.828286834e12 →
6.828285945e12; the precipitation average is 283 824.00 mm/a in both. No NaN, both exit 0.
**That is a statement about 20 iterations**; the long run follows.

**The long run, 400 iterations (2026-10-10)** — `config_port_new.xml` with `nm` = 400, from
scratch, 8 threads, three arms side by side: `adjust`, `tiedtke`, and `tiedtke` a second time as
the noise floor (`python/run_long_adj`, `run_long_tied`, `run_long_tied2`, driven by
ATHAD_COND's `python/run_long.sh`; 2 h 27 min wall). `cmp_extrema.py` reads the last printed extrema, `cmp_fields.py` the section VTKs of every
checkpoint; the largest difference is taken over the three sections and given as a fraction of
the field's range.

- **The noise floor is zero**: the two Tiedtke runs agree in 180 of 180 extrema.
- **113 of 180 extrema identical** between `tiedtke` and `adjust`; of the 67 that differ, 37 are
  the scheme's own fields. The rest are **the largest of the three trees**: max temperature
  80.338 → 80.231 °C (−0.107 K), max water vapour 17.701 → 17.628 g/kg (−0.41 %), max cloud
  graupel −0.28 %, max radiation −0.11 %, max static pressure 12.3406 → 12.3368 bar, min `S_v`
  +1.4 %, evaporation maxima −0.06 %.
- **Fields at iteration 400**: temperature differs by up to **1.9 K in 109 cells of the zonal
  section near 1.9 bar** (−42.4 against −40.5 °C; 5.3 K in 18 cells at iteration 50) and by
  0.06 - 0.14 K broadly in the other two sections (rms 0.06 K); water vapour by 0.09 g/kg (rms
  0.028; 5e-3 of its range, **still growing**: 1.9e-3 at iteration 200, 3.5e-3 at 350); cloud
  water by 0.068 g/kg, flat since iteration 100. **The winds do not notice**: 1e-7 to 4e-6 of
  their range.
- **The mass-weighted mean water drifts +0.8855 % with `tiedtke` and +1.0141 % with `adjust`** —
  the adjustment keeps more water in the air.
- One transient in the precipitation of the radial section at iteration 250 (8 cells, 518
  against 778 mm/d); gone at 300.
- All arms exit 0, no NaN.

**So this is the tree in which the scheme was doing something**: its tendencies were far from
their caps here, and without them the lower atmosphere is about 0.1 K cooler at the ground, up
to 2 K different in a thin layer near 2 bar, and holds 0.13 percentage points more water after
400 iterations. Small against the state, not zero, and the vapour difference has not levelled
off. Which of the two is nearer the truth this run cannot say.

## ATHAD_COND's convection instruments and knobs are in this tree since 2026-10-10

`atmosphere/MoistConvection.h` is ATHAD_COND's file again, byte for byte (the two were identical
until that day), and `atmosphere/SaturationAdjustment.h` carries ATHAD_COND's budget
(`a75b6ab`). That brings three instruments — `ATM_SATADJ_DIAG`, `ATM_MC_CAP_DIAG`, `ATM_MC_DIAG`
with the permanent `[MC-GP]` census — and the knobs `ATM_MC_QC_DETRAIN`, `ATM_MC_EVAP_LIMIT`,
`ATM_MC_QVD`, `ATM_MC_ED_AREA`, `ATM_MC_INLINE`, **all default 0**. ATHAD_COND's README
describes each. **The `ATM_MC_*` ones act on a routine that runs only with
`ATM_CONV_SCHEME=tiedtke`.**

**Checks** (`python/run_inst.sh`, 2 iterations, 1 thread): `tiedtke` with every knob unset
against the binary before the convection switch (`cli/perid_pre`), 20 of 20 output files
byte-identical; `adjust` against the binary before this port (`cli/perid_long`), 20 of 20.

**First readings** — `ATM_CONV_SCHEME=tiedtke` with the three instruments on, 20 iterations from
scratch, 8 threads (`python/run_in_tied`), at iteration 20. **They repeat here what the previous
section said had not been repeated:**

- **The scheme forms no rain in this tree either, and for ATHAD_COND's reason.** `[MC-GP]`:
  340 833 cells between cloud base and LFS in 64 261 active columns; warm enough in all of them,
  `K_p > 0` in 276 572, `q_c_u > 0` in 30 515, **all three in 0; `g_p > 0` in 0.** In all 30 515
  columns that carry updraft condensate, the step from base+1 to base+2 detrains more of the
  ENVIRONMENT's cloud than the updraft holds: mean `step*D_u/M_u` 0.787, environment cloud
  2.36 g/kg against `q_c_u` 1.06 g/kg, ratio 1.75 (ATHAD_COND: 0.89, 36.5 against 7.1 g/kg).
- Column budget: generation, both evaporations and the ground all 0.0000 mm/a.
- **No cap binds**: `MC_t`, `MC_q`, `MC_v`, `MC_w` truncated in 0 of 3 920 460 cells.
- Every column is active; 67.56 % deep, 32.44 % shallow; cloud base and LFS on ADJACENT levels in
  34 656 of 65 341 columns; mean base 1018 m, mean LFS 4417 m, mean `M_u` at the base
  0.44 kg/(m2 s).
- Saturation adjustment, last call, mm of column water: `phase_split` +0.0405, `fade` −0.1673,
  nothing else; cumulative −1.3027. It closes (unattributed 1e-15). With `adjust`
  (`python/run_in_adj`) the same to six digits.

**So what the long run above measured as the scheme's effect is its TRANSPORT alone** — uncapped
`MC_q` (and `MC_t`, which `densities()` discards) — not convective rain; it formed none. The
repair knobs were not tried here.

**Checks.** `ATM_CONV_SCHEME=tiedtke` against the binary before the change (`cli/perid_pre`):
20 of 20 output files byte-identical, 2 iterations, 1 thread. Control, `adjust` against
`tiedtke`: 2 of 20.

## The first baseline, and what it says the model cannot do yet

40 iterations, 24 threads, shipped defaults, moist physics from iteration 0. **A baseline, not
a result.**

| | iteration 20 | iteration 40 |
|---|---|---|
| OLR | 270.91 W/m² | 270.91 W/m² |
| absorbed SW + geothermal | 270.91 | 270.91 |
| photosphere (τ = 1) | 19.2 km, **262.91 K** | 19.2 km, **262.91 K** |
| **emission from the isothermal skin** | **100.0 % of columns** | **100.0 %** |
| `t_skin` | 262.91 → 262.91 | 262.91 → 262.91 |
| mean planetary albedo | 0.4994 | 0.4994 |
| `Psi_max` | 9396.90 (1e9 kg/s) | 9389.18 (−0.08 %) |

**The OLR equals the absorbed flux to five figures because it is not a radiative result.** The
photosphere sits at 19.2 km at exactly `t_skin`, and the model's own diagnostic says so: *"the
OLR is t_skin restated: the radiating level sits in the isothermal top, so OLR = absorbed is
arithmetic."* At 12.5 bar with 2 % water there is not enough optical depth to put the radiating
level anywhere else.

**This is the family's `t_skin` problem in its purest form, and the three forks line up
monotonically:**

| | p_surf | photosphere | emission from the skin |
|---|---|---|---|
| ATHAD | 250 bar | 237.4 km | **1.1 %** |
| ATHAD_COND | 60 bar | 65.9 km | **58.6 %** |
| **ATHAD_PERID** | **12.5 bar** | **19.2 km** | **100.0 %** |

The thinner and drier the atmosphere, the more completely the outgoing flux collapses onto the
prescribed skin temperature. **So as configured this model can say nothing radiative**: no
opacity, composition or cloud experiment would move the OLR, because the OLR is arithmetic. The
composition work in this fork is sound and the OLR still cannot be used to test it.

`Psi_max` = 9389 against ATHAD_COND's 40 516 and ATHAD's 105 589 — a quarter of the sibling's,
consistent with a fifth of the atmospheric mass — and stable to −0.08 % over 20 iterations, so
the circulation is behaving.

**The run that follows from this** is `ATM_PROGNOSTIC_T=1 ATM_RAD_DIRECT=1`, freeing the profile
with the converged radiation solver. ATHAD README item 66 has just shown that combination
converges there (474 → 223.8 W/m² with decelerating differences) rather than running away as the
under-converged solver made it appear. This fork is where the prescribed profile does the most
damage, so it is where freeing it should matter most.

**THE SECTIONS BELOW THIS POINT ARE INHERITED FROM ATHAD_COND AND WERE MEASURED ON IT.**
Every number in them belongs to a 60 bar / 513 K world unless it says otherwise. They are kept
because the code is shared and the reasoning travels; they are not results of this model.

## The background opacity, split per species — a no-op that stopped being one

Ported from ATHAD (its README item 60), where `kappa_bg` = 1e-6 m2/kg — the value of a
radiatively inert diatomic — was being applied to a background containing NH3 and CH4 at
1.4 mole-% each, and splitting it raised the effective background opacity **1867x**.

**AT THIS FORK'S COMPOSITION IT CHANGED NOTHING — UNTIL 2026-08-20, WHEN THE COMPOSITION
CHANGED.** The background here was pure N2, `x_CH4` through `x_SO2` all zero, so
`sum(f_i*kappa_i)` = `kappa_N2` = 1e-6 and the lumped value was exact: OLR at iteration 20 was
**275.29 W/m2 in both arms**, identical, as a no-op must be. Then the five trace gases were
given ATHAD's mole fractions (see *Remaining work*), and the same code produced:

| species | fraction of bg | kappa [m2/kg] | share of kappa_bg_eff |
|---|---|---|---|
| N2 | 0.2927 | 1.000e-06 | 0.0 % |
| CH4 | 0.0892 | 3.000e-03 | 13.8 % |
| **NH3** | 0.0947 | 1.000e-02 | **48.7 %** |
| H2 | 0.0112 | 1.000e-05 | 0.0 % |
| CO | 0.1558 | 1.000e-04 | 0.8 % |
| **SO2** | 0.3563 | 2.000e-03 | **36.7 %** |
| **TOTAL** | 1.0000 | **1.944e-03** | **1944x the lumped value** |

**That is the whole case for the split, made twice over.** It was right by luck rather than by
construction while the background was nitrogen, and nothing in the code said which; the same
constant was exact here and 1867x too small in the sibling. Under the lumped `kappa_bg` the
composition change would have run five new absorbers at nitrogen's opacity and printed nothing
to say so. `ATM_BG_LUMPED=1` restores the single value and every background opacity that
predates the composition change.

`q_N2 … q_SO2` are written to all three VTK slices here as well, computed on the fly from
`AtmMixture::split` (five of them identically zero). `ATM_BG_LUMPED=1` forces the single
`kappa_bg`, which at this composition is the same number either way.

## The sweep count: p_dyn's amplitude and Psi are DECOUPLED, and the 28 % was the initial projection

**The first version of this section attributed a 28 % drop in `Psi_max` to the time-loop solve.
That was wrong, and the confound noted at the bottom of it turned out to be the entire effect.**
`ATM_PRESS_SWEEPS` was doing two jobs — `project_initial_velocity` makes 200 passes through
`run()`, so raising the knob multiplied the startup projection by the same factor.
`ATM_PROJ_SWEEPS` now separates them. Three arms, iteration 20, one binary:

| | `p_dyn` min | `p_dyn` max | radial j=45 | latitudinal | `Psi_max` |
|---|---|---|---|---|---|
| loop 1, proj 200x1 — shipped | -0.00566 | 0.00854 | 0.00191 | 0.00814 | 40959.17 |
| loop 10, proj 200x1 — **loop alone** | -0.04454 | 0.05899 | 0.01587 | 0.08211 | **40959.80** |
| loop 10, proj 200x10 — both | -0.04454 | 0.05898 | 0.01588 | 0.08209 | **29436.77** |

**THE LOOP SWEEPS GROW `p_dyn` TENFOLD AND LEAVE THE CIRCULATION ALONE.** Isolated, ten sweeps
per iteration take the dynamic pressure from a range of 0.014 to 0.104 — the shipped field is
about a tenth of a converged one, which is real — and `Psi_max` moves by **+0.0015 %**,
40959.17 to 40959.80.

**THE 28 % IS THE INITIAL PROJECTION, ALL OF IT.** The only difference between the second and
third arms is 2000 startup relaxations instead of 200, and it costs `Psi_max` 11 523 units.
Their `p_dyn` fields at iteration 20 are identical to four digits, so the projection is not
leaving a different pressure behind — it leaves a different VELOCITY. `project_initial_velocity`
applies `v <- v - grad p` and then clears `p_dyn`; with ten times the relaxation it removes more
of the initial divergence, the circulation starts weaker, and `Psi` carries that difference
forward while the pressure re-equilibrates to the same amplitude either way.

**So the two counts answer two different questions and neither substitutes for the other.** The
time-loop solve sets the amplitude of `p_dyn` and, at least over 20 iterations, nothing else.
The initial projection sets the circulation. **Every `Psi` number in this fork therefore depends
on how well the initial velocity field was projected, and 200 x 1 was never chosen — it is the
default of a routine written for a different purpose.**

That also puts the earlier reading of `p_dyn`'s radial structure in its place: the
radial/latitudinal ratio is 0.235 at one sweep and 0.193 at ten, so more solver work builds the
whole field in proportion. Under-convergence is an amplitude problem, not a shape one, and it is
not what makes `p_dyn` two-dimensional here — the absence of a balanced initial state is.

**Limits.** 20 iterations, one arm each, and ten sweeps is not converged either: a 50-sweep arm
was abandoned when 200 x 50 startup passes proved impractical, which is what forced the knobs
apart in the first place. What is established is the DECOUPLING and the attribution, not where
either count saturates.

## The CO2 distribution work ported from ATHAD (its README items 56-57, 59)

**This fork had already found half of it, and the half it found was the right half.**
`ThermoAtm::co2Atmosphere()` did not fill a uniform mass fraction. It stored

    co2(i) = (1 - c(i)) * f_CO2,     f_CO2 = q_CO2/(q_CO2 + q_bg) at the sea = 0.9536

with a comment giving exactly the right reason: the water runs from 0.346 at the sea to 0.004
above the cold trap, so a uniform MASS fraction would make the background absorb 0.34 of the
mass and put R aloft at 230 J/(kg K) instead of 195 — an 18 % error through the whole upper
atmosphere. **ATHAD had the same defect and did not notice it for months**, because its water
field is nearly uniform (537-739 g/kg, a 1.4x range) and there the two statements coincide.

**WHAT IT COULD NOT DO.** It baked the distribution in ONCE, against the initial water field.
The moment the water evolves the stored field is stale and the background silently resumes
absorbing every change — the same defect, deferred by one initialisation. `AtmMixture::q_CO2_of`
now applies `q_CO2 = co2_stored*(1 - q_v)/(1 - c_0)` CONTINUOUSLY, so the invariant is
maintained rather than imprinted, and the stored field becomes uniform at `co2_0`.

**THE TWO AGREE EXACTLY AT t = 0**, which is the check that the port preserves what this fork
got right: `co2_0/(1 - c_0)` = 0.6233/0.6536 = **0.9536** = `f_CO2`. Measured at iteration 10,
stored field against effective field:

| at | old stored `co2` | new effective `q_CO2` |
|---|---|---|
| sea, c = 0.3399 | 0.6296 | 0.6233 x 0.6601/0.6536 = **0.6294** |
| 70 km, c = 0.0214 | 0.9333 | 0.6233 x 0.9786/0.6536 = **0.9331** |

**AND THE GAS-MASS NORMALISATION IS WHAT MOVES THE ANSWER HERE.** `split()` now takes the
suspended condensate (cloud + ice + graupel) so the fractions sum to `1 - q_cond`, and
`densities()`'s `water_factor` divisor — the same correction, applied to `r_humid` alone,
without graupel, floored at 0.5 — is deleted in the same edit so it is not counted twice.
In a condensing atmosphere with a sea this is not the second-order effect it is in ATHAD:

40 iterations, 24 threads, same config, one binary generation apart:

| iter | OLR before | OLR after | imbalance before | imbalance after |
|---|---|---|---|---|
| 10 | 281.77 | **272.95** (-3.1 %) | -10.99 | **-2.17** |
| 20 | 283.81 | **275.29** (-3.0 %) | -13.03 | **-4.51** |
| 30 | 283.82 | 275.39 (-3.0 %) | -13.04 | -4.61 |
| 40 | 283.72 | **275.36** (-2.9 %) | -12.94 | **-4.58** |

| | before | after |
|---|---|---|
| `Psi_max` @ 20 / @ 40 | 42218.93 / 42186.38 | 40959.17 / 40927.25 (-3.0 %) |
| co2 column average | 438312.257 | 438259.583 (-0.012 %) |
| max cloud water | 47.084 / 47.002 g/kg | 46.912 / 46.860 |
| max water vapour | 339.932 g/kg | 339.943 |
| mean albedo | 0.5000 | 0.5000 |

**The OLR shift is stable at -3.0 % across all four diagnostics**, so it is a property of the
change and not of the first iteration. ATHAD's equivalent was -0.11 %. **The 28x difference is
the condensate**: ATHAD's is 12-47 g/kg confined to a thin band, this fork condenses throughout.

**The imbalance is NOT a claim that the budget now closes.** It improves from -12.94 to
-4.58 W/m2 at iteration 40, but both arms are 40-iteration transients, and this file's own
history (ATHAD items 25, 43, 46) is a series of imbalances that looked like convergence and were
not. What is measured is a difference between two arms, not an equilibrium.

**A DESIGN FLAW THE COND SELF-TEST CAUGHT ON THE FIRST RUN.** `carrierRef()` was set inside
`AtmMixture::resolve()` — the one function that knows the configured composition, so it looked
like the natural home. But `resolve()` is a pure function any caller may invoke with any
composition, and `cond_column_selftest.cpp` calls it with a near-dry one. That left
`carrierRef()` at 0.9957 instead of 0.6536 and moved `M_nonwater` from 42.88 to 36.27 g/mol.
**A global written by whoever called last is not a reference.** It is now set once, explicitly,
by `initComposition()` from `c_0` — the water content `co2_0` is quoted at — and the same repair
went back into ATHAD, where the two happened to coincide and the bug was invisible.

## The pattern this fork was expected to bring, and did

ATHAD's README records seventeen defects of one shape: *Earth's numbers as bare literals
inside physics kernels*. At 250 bar those are wrong by orders of magnitude and obvious. **At
60 bar they are wrong by a factor, and plausible** — which is harder to see. Two examples,
both found here:

- `MoistConvection`'s triggers (1000/970/900/800 hPa). At ATHAD's 250 bar the whole column
  sits above 1000 hPa, every trigger fails, and deep convection is inactive — wrong, but
  loudly wrong. At 60 bar `p_stat <= 1000 hPa` does **not** fail: it selects everything
  above ~53 km, so the scheme fires at the top of the saturated column instead of at the
  sea, producing a plausible-looking deep convection keyed to the stratosphere. Now
  fractions of the local surface pressure.
- `initCloudIce`'s critical-humidity parabola, roots at `p = 0` and `p_crit = 1000 hPa`. At
  60 bar `x = p/p_crit` exceeds 1 through the whole troposphere and `x·(1−x)` goes
  **negative** — the critical humidity stops reducing the cloud threshold and starts
  amplifying it, precisely where the cloud is. Now anchored to `p_0`.

Three more of the shape, ported from ATHAD 2026-08-18 and **measured here rather than
assumed** — the fork inherited all three silently:

- **`exp_rm` is not the Jacobian of the radial stretch.** It is documented as one in two
  files that agree with each other and with the variable's name (`TurbulenceAtm.h`;
  `PressureSolverAtm.h` writes `dp/dr_physical = exp_rm * dp/d(rad.z)`), and it is the
  Jacobian of a *quadratic* stretch while `init_layer_heights` builds an *exponential* one.
  `checkRadialMetric()` now prints the spread every startup: **12.29×** here, the core's
  radial length unit running 9 837 m at the surface to 120 850 m at the top. So the dynamics
  and the radiation do not agree where the levels are. CLAUDE.md carried "~12×" as an
  inference from `zeta = 3.0`; the inference was right and is now a measurement. The test is
  unit-free, so it is not a units convention. **`im` is not the lever** — the spread is a
  function of `zeta` and `im` only, and 61 → 41 moves it to 11.77×. This is the pattern's
  worst form yet: not an Earth literal but a *wrong formula with a confident comment beside
  it*, which is why the check is print-only and permanent rather than a one-off measurement.
- **The surface drag is Earth's twice over.** `rayleigh_kf` was tuned against a jet off the
  west coast of South America and `drag_n_layers` defended by an Andes orographic feature;
  invariant 1 makes `is_land()` false everywhere here. Both are config parameters now,
  bit-identically (verified: a 5-iteration run against the pre-change binary differs in
  timestamps, wall clock and the new metric-check lines, and in no number).
- **And `drag_n_layers` is a cell COUNT, so the drag depth is set by the grid.** 5 cells is
  236 m on `ATOM_Precipitation`'s grid and **1 786 m here**. ATHAD reported this against its
  own 7 152 m; what its writeup did not have to say is that the depth moves with **`im`** as
  well as `zeta`, because ATHAD holds `im` at 41 and this fork is at 61. The same constant
  means 2 861 m at `im` 41, 1 786 m at 61, 1 297 m at 81 — **a 2.2× swing in a physical
  momentum sink from the level count alone.** A grid-refinement study here silently rescales
  the drag, so `im` and `drag_n_layers` cannot be varied independently until the depth is
  reformulated as a length in metres.

And one of the same shape in a field rather than a constant: ATHAD holds the CO₂ **mass**
fraction uniform, which is right there because its water is uniform too. Here water runs
0.346 → 0.004, so a uniform mass fraction makes the background absorb all the mass the
water vacates, and R settles at 230 J/(kg·K) aloft instead of 195 — an 18 % error through
the whole upper atmosphere, from the one field that is supposed to have no structure. What
is well mixed is the CO₂:background ratio *within the dry air*.

## Reproducibility

**Run-to-run bit-identical at a fixed thread count; thread-count dependent at ~1e-8.**
Measured at 24 threads, three one-iteration runs identical in every number, and at 20
iterations 24 threads against 8 agree in every wind extremum and differ in the last digit
of `residuum_atm` (0.77593489 against 0.77593490).

**It was not always.** Until the race fix ported from ATHAD (its item 18), two runs of the
*same* binary at the *same* thread count gave different answers — max u-component 0.080795
against 0.080751 at 24 threads, the extremum wandering in longitude and hemisphere. Two
defects, both inherited:

- **The Poisson loop wrote `p_dyn` in place** under `collapse(2) schedule(dynamic, 4)` over
  (i,j), while the stencil reads `p_dyn[i±1][j±1]` — across the very two indices it writes.
  `schedule(dynamic)` made it worse than a thread-count dependence: which thread got which
  chunk varied with timing, so the same binary at the same thread count varied run to run.
  Now two red-black passes over a checkerboard colouring of (i+j+k), `schedule(static)`.
- **`UtilsAtm::findResiduumAtm` wrote the shared `m.residuum_old`** from inside every
  thread's loop. It is read three times — the "declining" vs "too high" message and both
  reported errors — so a raced value drove the line a human reads to decide whether the run
  is converging. Now captured once before the parallel region and set once after the
  reduction, with a lexicographic tie-break so the reported error *location* stops depending
  on thread arrival order too.

The varying cell sat at 37 905 m, i ≈ 39 of 61 — interior, which is where an in-place
stencil race puts it and not where a boundary defect would.

**Red-black does not reproduce the old single-thread answer**: it is a different sweep order
from lexicographic Gauss–Seidel and converges to the same solution by a different path.
Every number in this file measured before the fix moves in its last digits.

**Not fixed — floating-point reduction order.** OpenMP combines partial sums in a
thread-count-dependent order and `+` is not associative. Curing it needs ordered reductions,
as in ATHAD.

**What reproducibility bought immediately.** The cell-structure port could not be verified
when it landed — there was nothing to compare against, because two runs of the same binary
already disagreed at ~1e-3. With the races cured the check is possible and it passes: a
pre-port binary *carrying the same race fixes* against the ported one, both at Earth
settings (`cell_lat_scale` 1.0, `n_cells_hemisphere` 3), 20 iterations, 24 threads, agree in
**every number of the entire log**. The only lines that differ are the three diagnostics the
port adds. That is the verification the port's own commit message said it could not make,
and it is a fair illustration of what a race costs: not just wrong answers, but the loss of
the instrument you would use to detect them.

## What the surface state still breaks — audit, 2026-08-18 (items 1-3 RETRACTED same day)

The surface moved from ATHAD's **250 bar / 1500 K / supercritical** to **60 bar / 513.15 K /
subcritical**. This section first claimed three live defects in
`ThermoAtm::waterVapourEvaporation()`. **Two of the three were not live and the third could not
happen. The retraction is kept above the surviving findings because the way it was got wrong is
the more useful result.**

### RETRACTED: the evaporation routine was already repaired, in the branch that runs

The claim was that `waterVapourEvaporation()` used a scalar `ep = 0.6431` that excludes CO₂
(giving q_sat = 0.4479 against the correct 0.3464, +29.3 %), that it inverted q → e with the
dilute form while computing e → q exactly, and that the active Meyer formula turned the
resulting spurious 1151 hPa deficit into ~317 mm/day of evaporation from a saturated surface.

**The arithmetic is all correct and describes code that never executes.** `ThermoAtm.h:212-257`
is an ATHAD_COND-specific branch that already does the right thing — per-cell
`AtmMixture::M_nonwater`, the exact q → e inverse written out inline, and a relaxation of
`c.x[0]` toward `q_sea` instead of an empirical flux — and it ends in `continue` for every
subcritical cell. The supercritical guard above it catches the rest. **No cell reaches the
`ep` code.** Its own comment says so in capitals: *"ATHAD_COND KEEPS THIS GUARD … and adds the
branch below, which is the one that runs."* The self-test's warning at
`cond_column_selftest.cpp:158-165` had been acted on; what it protects is that branch.

**And the third claim was impossible, not merely inert.** `evap_model` was said to be one flag
from a Rohwer sign flip. The live branch ends `m.Evaporation.y[j][k] = m.Evaporation_Dalton...`
— it **hardcodes Dalton and never reads `evap_model` at all**. Measured: the config says
`Meyer`, and `max Evaporation` = `max Evaporation Dalton` = 62.833923 mm/d exactly, while
`Evaporation Meyer` = 58.636186. **`evap_model` is a config parameter that does nothing**,
which is a real finding, and not the one that was claimed.

**How it was got wrong: liveness was inferred from a grep instead of read from the control
flow** — the exact failure CLAUDE.md names ("a term written in `RHS_Atm_Turb.cpp` is not
necessarily a term the model applies"), committed while quoting that lesson. The grep found
`m.ep` at nine sites in one routine; reading 80 lines further back would have found the
`continue`. **The generalisation that does survive is narrower and still worth having: an
assertion in a test is not a check on the code it describes** — `cond_column_selftest.cpp`
states this error to the digit but asserts against a value it computes itself, so it would not
have caught the dead path had it been live.

Rohwer's Earth regression is still worth recording as arithmetic, since it is printed every
run: `(1.465 − 0.000732·p_mmHg)` is +0.909 at Earth sea level, **−31.478** here and −135.796 in
ATHAD, and `Evaporation_Rohwer_average` duly prints **−2497.795 mm/d**. It is a diagnostic that
cannot be selected, not a latent switch.

### What was actually fixed

**The precipitable-water diagnostic was on the dilute inverse, and it is live.**
`ThermoAtm.h:699` computed `e = q·p/ep` inside the column integral. Replaced by the exact
inverse on per-cell `M_nonwater`. Measured: **135 791 → 153 529 mm, +13.1 %**, and it is the
*only* number in the whole model output that moves — everything else is bit-identical over a
full run.

`SaturationH2O::vapourPressureFromMassFraction(q, p, M_other)` is new: the exact inverse of
`saturationMassFraction`, which the file was missing. The live evaporation branch had written
that expression out inline; it now calls the helper, bit-identically, so the two cannot drift.
The dead Earth path was converted to the same exact pair — **a trap removal, not a fix, and it
changes no output.**

### Still open, and these two are verified live

**A. `p_stat.x[0]` is re-anchored to `r_air·R_mix·T_surf`** (`ThermoAtm.h:1456,1491`;
`InitValues_Atm.cpp:542`). **Measured, not read**: the printed `max pressure static` is
59.919 bar **at 0°N**, so the surface pressure carries the equator-to-pole temperature contrast
— 58.75 bar at the pole against 59.92 at the equator, a 1.95 % latitudinal variation imposed by
construction. Under ATHAD's item 19 it would be `p_0` everywhere.

The design point is consistent to 0.007 % (1e-2·40.8·286.6·513.15 = 60004 hPa against
`p_0` = 60000), so porting item 19 would not move the initial state, only the drift. **But it
must not be ported blindly.** ATHAD's argument is "if no mass enters or leaves, `p_s` is a
constant", and here mass *does* leave — rain reaches a sea that is a boundary condition, not a
reservoir. A constant `p_0` would assert a conservation this configuration does not have.
Decide what `p_s` should do under net precipitation first.

**B. Stale ATHAD arithmetic in comments on live code.** `ThermoAtm.h:1452-1455` justifies
`R_mix` by "using `R_Air` here instead yields 204 bar rather than the intended 250";
`MultiLayerRadiation.h:137,152` explains pressure broadening as "at 250 bar … a factor of 250
over the 1 bar reference". Both describe ATHAD; here it is 60 bar. The code is right.
`p_ref = 1.0e5` Pa is a genuine broadening reference and is fine.

**C. Dormant.** `OneCatIceScheme.h:239,242` tests `p_stat <= 500.0` hPa absolute;
`CategoryIceScheme` is 2, so it never runs — verified the same way this time.

**Already repaired, verified in passing**: the deep-convection triggers (fractions of
`p_stat.x[0]`), `initCloudIce`'s `H_crit` parabola (anchored to `p_0`), and
`latentSensibleHeat`'s sea-surface humidity (per-cell `M_nonwater`).

## Remaining work

- **`ATM_CELL_ALTERNATE` IS THE DEFAULT HERE SINCE 2026-08-24, AND IT TURNS A SINGLE-SIGNED
  DRIFT INTO A FIVE-CELL HEMISPHERE** (ATHAD README item 69). `ATM_CELL_ALTERNATE=0` restores
  the old branch exactly. It stays default OFF in ATHAD and ATHAD_COND — the one deliberate
  difference between the three copies of `VelocityInitializer.h`.

  **The defect.** `centreAmp` returns `cellHadley` for k = 0, `cellPolar` for k = n-1 and a
  **Ferrel copy for everything in between** — and Earth's polar template already carries the
  Ferrel sense. At `n_cells_hemisphere` = 5 the prescribed `v_trop` sequence is therefore

      direct(-3.000) / indir.(4.000) / indir.(4.000) / indir.(4.000) / indir.(0.500)
      1 of 4 adjacent pairs counter-rotate, 1 direct / 4 indirect   <- CO-ROTATING STACK

  Four of the five cells turn the same way and their column-integrated mass fluxes **add**.
  The same file has always assumed the opposite: `edgeRadialCoeff` returns
  `(k % 2 == 0) ? mag : -mag`, so the ascent and descent branches at the cell EDGES alternate
  by parity, which is only correct if the CORES alternate too. Shipped, `u` and `v` disagreed
  about how many cells there are — a divergence written into the initial condition, which
  `project_initial_velocity` then exists to remove. With the knob on:

      direct(-3.000) / indir.(4.000) / direct(-4.000) / indir.(4.000) / direct(-0.500)
      4 of 4 adjacent pairs counter-rotate, 3 direct / 2 indirect

  Only the SENSE is imposed, by flipping `v_trop` and `v_surf` together, so each cell keeps its
  own magnitude and vertical structure. The zonal wind is deliberately NOT flipped: that is the
  jet, set by thermal-wind balance, and flipping it would change the jets as well as the cells.

  **MEASURED, 40 iterations, 24 threads, one binary, env-only arms. The structural effect is
  large and every scalar is small — read them in that order.**

  Sign bands of `Psi` across the northern hemisphere (`survival.py`), by height:

  | arm | 0 km | 2 km | 5 km | 9 km | 15 km | 22 km |
  |---|---|---|---|---|---|---|
  | off | 1 | 1 | 1 | 2 | 2 | 2 |
  | **on** | **4** | **4** | **4** | **5** | **4** | **4** |

  identical at iterations 20 and 40, so it is not destroyed on contact. **That is the whole
  point of the knob: shipped, this fork did not have a multi-cell circulation to argue about,
  it had a single-signed drift with a two-band core.** Every `n_cells_hemisphere` argument
  inherited from ATHAD was made about a layout that was not a multi-cell circulation.

  The scalars:

  | | off | on |
  |---|---|---|
  | OLR | 136.28 W/m2 | 136.28 (identical) |
  | photosphere | 18.1 km | 18.1 km (identical) |
  | max cloud water | 3.786549 g/kg | 3.786790 |
  | `Psi_max` | 5548.82 | **5548.82 (identical)** |
  | max `Psi(i=0)` | 5.549e12 | **5.549e12 (identical)** |
  | **RMS `Psi(i=0)`** | 1.201e12 | **1.100e12 (-8.4 %)** |
  | closure ratio | 2.404 | 2.201 |
  | `div(rho u)/rho` rms | 4.935e-02 | 5.110e-02 (**+3.5 %, worse**) |

  **`Psi_max` AND max `Psi(i=0)` ARE IDENTICAL, AND THAT IS A CONFIRMATION RATHER THAN A NULL.**
  ATHAD item 68's method note says `Psi(ground)` must be read as an RMS over latitude and not
  as a max, because the max sits inside the Hadley cell and a change localised elsewhere reads
  as bit-identical while the field moves. The Hadley cell is k = 0, which is EVEN and therefore
  already direct — the knob does not touch it. So the max cannot move by construction, and the
  entire effect appears in the RMS and in the band count. **Anyone reading this knob through
  `Psi_max` would conclude it does nothing.**

  **It is not a cure and does not claim to be**: the closure ratio goes 2.404 -> 2.201, and
  `div(rho u)/rho` gets 3.5 % WORSE. The co-rotating stack was never the main driver of the
  `Psi` non-closure — the height-linear velocity profile is (see the tropopause entry above),
  and that repair is still unwritten.

- **THE VERTICAL GRID CAN BE PLACED BY MASS INSTEAD OF BY METRES (`ATM_GRID_PRESSURE=1`,
  default off), AND IT IS NOT THE Psi REPAIR** (2026-08-24). Written for this fork because the
  mismatch is worst here; the off-branch is bit-identical and the measurement is below.

  **THE PREMISE.** The shell is `(exp(zeta)-1)*L_atm`, a LENGTH, and `L_atm` has come down the
  family from ATOM unchanged in kind. This tree's `param.py` entry still carried the label
  `ATHAD_COND:` and the value 6287.5 m, never re-derived at the fork. A length is the wrong
  invariant to carry between planets, because an atmosphere is organised by MASS and mass is
  exponential in height with e-folding `H = R*T/g`:

  | tree | H_surf | shell | **shell/H** | dz_0 | dz_top |
  |---|---|---|---|---|---|
  | ATOM (Earth) | 8.43 km | 16 km | **1.90** | 65 m | 1.22 km |
  | ATHAD | 59.31 km | 300 km | **5.06** | 1224 m | 22.8 km |
  | ATHAD_COND | 15.50 km | 120 km | **7.74** | 322 m | 6.16 km |
  | **ATHAD_PERID** | **7.72 km** | 120 km | **15.54** | 322 m | 6.16 km |

  ATHAD_COND and this fork run the SAME grid — identical `L_atm`, `zeta`, `im`, hence identical
  322 m and 6.16 km layers — at 7.7 and 15.5 scale heights. The lid moved by **8x** across the
  family, just not in the units the grid is written in.

  **WHAT THE BRANCH DOES.** Integrate a reference hydrostatic column with the model's own
  adiabat (`dT/dz = -g/cp(T)`, local cp, clamped at `t_skin`) and `d(ln p)/dz = -g/(R*T)`, then
  place level `i` at `ln(p_0/p_i) = x_i * Lambda`, `Lambda = ln(p_0/p_top)`, with
  `x_i = (exp(beta*i/(im-1)) - 1)/(exp(beta) - 1)`. **The ladder is the SAME exponential stretch
  the legacy grid uses — only the coordinate it stretches changed, from metres to e-foldings of
  pressure** — which is why `beta` defaults to `zeta`: the shape is preserved and only the
  placement moves onto the mass column. Two dimensionless knobs that transfer across forks:
  `ATM_GRID_PTOP` (default 1e-6) and `ATM_GRID_BETA` (default `zeta`).

  **THE LAW MATTERS AND THE FIRST ONE WAS WRONG.** A power law `x_i = (i/(im-1))^alpha` sets the
  bottom layer to `(1/(im-1))^alpha` and is brutally sensitive to `alpha` (im = 61,
  p_top/p_0 = 1e-6, H ~ 7.72 km):

      legacy exponential-in-height ....  322 m     <- what the model runs today
      power law, alpha = 1.0 .......... 1778 m     equal mass per layer: far too coarse
      power law, alpha = 2.0 ..........   30 m     10x FINER: stiff and slow
      ln-p ladder, beta = zeta = 3 ....  286 m     <- matches, so this is the law used

  Not hypothetical: the 50 km-shell arm ran 2.4x finer at the bottom than its sibling and took
  **~7x the wall clock** for the same iterations. Built, the grid gives a **282 m** bottom layer
  against the predicted 286, a lid at **79.6 km** instead of 120, and the tropopause at level 33.

  **MEASURED, 40 iterations, 24 threads, im = 61, one binary:**

  | | legacy grid (120 km) | **pressure grid (79.6 km)** |
  |---|---|---|
  | OLR | 136.28 W/m2 | 136.41 (**+0.10 %**) |
  | photosphere | 18.1 km | 18.3 km |
  | `tau` at the lid | 0.000000 | 0.000000 |
  | max cloud water | 3.787 g/kg | 3.676 |
  | **`div(rho u)/rho` rms** | 4.935e-02 | **3.456e-02 (-30 %)** |
  | RMS `Psi(i=0)` | 1.201e12 | 1.131e12 (-6 %) |
  | **closure ratio** | **2.404** | **2.429** |
  | mass above the v reversal | 8.90 % | 9.67 % |
  | wall clock | ~7.0 min | 7.5 min |

  **IT DOES NOT FIX Psi, AND THAT IS THE RESULT.** The closure ratio is unchanged (2.404 ->
  2.429) and the mass above the reversal barely moves (8.90 -> 9.67 %), because `Psi(ground)` is
  governed by the VELOCITY PROFILE, not by where the levels sit: `VelocityInitializer::init_v_or_w`
  is still linear in GEOMETRIC HEIGHT between `v_surf` and `v_trop`, so the reversal stays at
  ~12 km whatever the grid does. **The grid and the profile are two separate defects and this
  measurement separates them.** The remaining Psi repair is to express the CELL PROFILE in a
  mass coordinate, in `VelocityInitializer`, and it is not done.

  **What it does buy**, and why it is kept: the divergence residual falls **30 %** — which bears
  on ATHAD item 72's "structural and unattributed" residual, though part of it is instrument
  rather than physics, since `div(rho u)/rho` divides by a `rho` that approaches vacuum at
  120 km and those cells are simply gone now; 40 km of shell holding 6 parts per million of the
  mass is freed; the radiation is untouched (OLR +0.10 %, inside the 0.5 % thread envelope of
  ATHAD item 61, photosphere +0.2 km, lid still transparent); and the grid is specified by two
  dimensionless numbers that mean the same thing in every fork instead of a length that does not.

  **THREE SUPPORTING CHANGES, and two of them are not pressure-grid-specific:**

  - `metricExpRm`/`metricCurv` take a **numerical** Jacobian from a per-level table (`m_layer_J`),
    since a pressure-placed grid has no closed form. This generalises ATHAD item 80's
    `metricExpRm`, which is hard-wired to the exponential law in ATHAD and ATHAD_COND too. The
    legacy analytic path is untouched.
  - `height_to_level`/`level_to_height` search the table when the pressure grid is on.
  - **The `init_layer_heights` / `init_tropopause_layers` OMP RACE IS GONE.** They ran as
    concurrent `omp sections`, which is *why* `init_tropopause_layers` inverted the grid
    analytically instead of reading `m_layer_heights` — its own comment says so. That coupling
    is what produced the `round(h / L_atm)` defect. A tabulated grid has no analytic inverse, so
    they are serialised now; the parallelism spanned two O(im)/O(jm) loops and bought nothing.
    **This race is live in ATHAD, ATHAD_COND and upstream in ATOM_Precipitation.**

  **The off-branch null is exact**: with `ATM_GRID_PRESSURE` unset, all eleven printed
  `residuum_atm` values match the pre-change binary to nine digits, with OLR, `div(rho u)/rho`
  and the tropopause index identical.

- **WHY Psi DOES NOT CLOSE AT THE GROUND, AND THE TROPOPAUSE CONSTANTS THAT CAUSE IT**
  (2026-08-24). `Psi(i=0)` must be zero: `u` at the surface is 0 and `Psi` at the lid is 0, so
  the column-integrated meridional MASS flux is forced to vanish. It does not, and the reason
  is not the solver, not the diagnostic, and not the projection.

  **Psi(ground) can only vanish if the two branches of the cell carry equal and opposite
  MASS.** Compared at the same latitude (+2 deg):

  | | v reverses at | **mass above the reversal** | \|net\|/gross |
  |---|---|---|---|
  | ATHAD | 49.6 km | **54.9 %** | **0.097** |
  | ATHAD_COND (was) | 59.6 km | 0.04 % | 0.9992 |
  | this fork (was) | 59.6 km | **0.00 %** | **1.0000** |

  This fork was the extreme case: the return branch existed in VELOCITY and carried **no mass at
  all**, so `Psi(ground)` was the entire circulation, with a closure ratio of **17.2**. In scale
  heights the reversal sat at **0.84 H in ATHAD and 7.7 H here** (H = 7.7 km).

  **THE CAUSE: `tropopause_equator/pole` were ATHAD's 207/195 km, ABOVE THIS MODEL'S 120 km
  LID** -- inherited through ATHAD_COND on the fork commit and never re-sized.
  `height_to_level(207000)` returns 70.5 and clamps to `im-1 = 60`, which the startup line has
  been printing all along:

      tropopause_pole=195000  pole_index=60.000000  (height 120000.3 m of 120000.3 m)   <- here
      tropopause_pole=195000  pole_index=35.000000  (height 201275.1 m of 300005.6 m)   <- ATHAD

  Two consequences: the initial wind ramp was stretched over the whole shell, and
  `VelocityInitializer::init_v_or_w_above_tropopause` opens with `if (tl >= m.im - 1) return;`
  so **the taper above the tropopause never executed.** Same defect class as
  `init_tropopause_layers`'s `round(h / L_atm)`: a height constant that is right in the parent
  and becomes a wrong level index in a fork with a different shell.

  **MEASURED, 40 iterations, 24 threads, config-only arms:**

  | tropopause | tl | v reverses | mass above | RMS Psi(0) | interior Psi | ratio | div rms |
  |---|---|---|---|---|---|---|---|
  | 195/207 km (ATHAD) | **60 = lid** | 59.6 km | 0.00 % | 2.32e12 | 1.35e11 | **17.193** | 1.168e-01 |
  | **18/19.1 km** | **27** | **12.6 km** | **8.90 %** | **1.20e12** | 5.00e11 | **2.404** | **4.935e-02** |

  `Psi(ground)` RMS **-48 %**, the closure ratio **-86 %**, `div(rho u)/rho` **-58 %**, and the
  OLR unmoved at 136.28 -- the family's circulation-does-not-reach-the-OLR null again. A second
  reversal appears at 97.1 km, which is the taper running for the first time.

  **18.0/19.1 km IS THE DEFAULT SINCE 2026-08-24**; `tropopause_pole=195000
  tropopause_equator=207000` restore the old branch exactly. **18 km is this model's OWN
  tropopause** -- its profile goes isothermal at 221.1 K from level 27 (17.97 km) -- and unlike
  ATHAD_COND, here the thermal tropopause is also very nearly a MASS one (2.3 scale heights), so
  one value serves both meanings and no compromise is needed. ATHAD_COND had to be set at 22 km
  against a 70 km thermal tropopause, and carries that caveat in its own README.

  **THIS IS AN IMPROVEMENT AND NOT A CURE.** The global maximum of `Psi` is still at z = 0 m
  here, where in ATHAD_COND the mass-placed value moved it off the ground. 8.90 % of the mass
  above the reversal is not the ~50 % that would make the branches cancel. The underlying
  problem is that `init_v_or_w` is linear in GEOMETRIC HEIGHT while the mass is distributed
  exponentially; **the real repair is to express the cell profile in a mass coordinate**, and
  it is not done.

- **THE ATHAD PORT OF 2026-08-24 (its README items 68-80): four defaults changed, seven knobs
  added, and the measurement is OPEN.** The two trees' physics files are kept name-identical so
  fixes cherry-pick in both directions; this is the second batch to travel (the first was item
  67's grey skin factor, 2026-08-21). **What transfers is each repair's argument. What does not
  transfer is its size** — ATHAD is 250 bar over a 1500 K melt.

  **The four that change results.** Restore all of them with
  `ATM_PROJ_SWEEPS=1 ATM_RAD_DIRECT=0 ATM_SAT_SUPERHEAT=0 ATM_PRECIP_BANDS=0`.

  1. **`ATM_PROJ_SWEEPS` 1 -> 10** (item 68). The initial pressure projection ran one relaxation
     sweep per pass. `Psi(ground)` must be identically zero — `u` at the surface is 0 and `Psi` at
     the lid is 0, so the column-integrated meridional mass flux is forced to vanish — and in
     ATHAD it was **2.09x the interior circulation**. Ten sweeps remove 52.5 % of that and then
     plateau, so ~44 % is structural and unexplained (ATHAD item 72: the projection has CONVERGED
     to a fixed point that is not divergence-free, and 64x the sweeps changes it by nothing).
     The cost is a one-time startup expense. **In ATHAD this also changed what `Psi_max` MEANS**:
     at one sweep the global maximum of `Psi` WAS the spurious surface flux, so `Psi_max` was
     reporting the defect rather than the circulation, and the two maxima only coincide at 10.
  2. **`ATM_RAD_DIRECT`, new and ON** (items 30, 71). The Lambda iteration is Jacobi on an
     `im`-link chain: information moves one layer per sweep, so it needs O(N^2) sweeps, and the
     inherited `n_lambda = 4` is an Earth constant — a loop bound nobody reads as a physical
     assumption. The system does not need iterating: `a_i + b_i = 1` makes the net flux constant
     with height, which closes it in two O(N) passes, exact. ATHAD measured the Lambda iteration
     converging MONOTONICALLY onto the closed form (243.43 -> 227.55 -> 212.54 -> **211.57** W/m2
     at 4/64/512/direct), which is the test that matters: the closed form is the answer the
     sweeps are trying to reach, not an alternative to them. It is also free — 281 s against
     277 s for four sweeps and 467 s for 512. `ATM_N_LAMBDA` arrives with it.
  3. **`ATM_SAT_SUPERHEAT`, new and ON** (item 75). `SaturationAdjustment::clampAndFade` tested
     whether a cell could hold a condensed phase, condensed, added the latent heat **that makes
     its own answer false**, and never re-tested; `IceSchemeCommon::evaporateWhereImpossible`
     then deleted the result, correctly, every iteration. Work done and undone, invisible because
     the diagnostics print after the whole moist block. The guard re-tests after the write-back
     and rejects the step whole, so what a rejected cell keeps is its supersaturation — the
     honest state of a parcel that cannot condense — rather than a manufactured phase. **This is
     the largest single effect ATHAD has recorded: OLR -49.4 %, photosphere +44 km, max cloud
     water 0.000000 -> 40.09 g/kg.** It is also what refuted that tree's "microphysics is
     unmeasurable" wall: five consecutive null repairs had been measuring an annihilation.
  4. **`ATM_PRECIP_BANDS`, new and ON** (item 76). Each precipitation category was written
     `(band) ? (inherited + produced) : 0`, which conflates "can this phase be PRODUCED here"
     with "can a flux PASS THROUGH here". The second has no temperature bound — falling ice does
     not cease to exist because the air it passes through is cold — and the `: 0.0` DESTROYS a
     flux arriving from the level above. The bands bottom out at Earth's 236.15 K and 253.15 K.
     Fixed: the inherited flux always passes, only production is gated, and snow loses its
     -20 C floor. Graupel keeps its -37 C floor, which is physical (riming needs supercooled
     liquid); rain keeps 273.15 K for the same kind of reason.

  **Default-off, off-branch bit-identical:** `ATM_CELL_ALTERNATE` (item 69 — `centreAmp` fills
  every middle cell with a Ferrel copy and the polar template already carries the Ferrel sense,
  so four of five prescribed cells turn the same way and their mass fluxes ADD; `edgeRadialCoeff`
  already assumes the parity the cores do not impose), `ATM_METRIC_EXACT` (item 80 —
  `exp_rm = 1/(rm+1)` is the Jacobian of a QUADRATIC stretch applied to an exponential grid,
  documented as the transformation's Jacobian in two files that agree with each other and with
  the variable's name; `metricExpRm()` replaces all eleven sites and `metricCurv()` adds the
  `-(J'/J)f'` curvature term the Laplacian omits under BOTH metrics. **Default off because in
  ATHAD the correct Jacobian made the projection WORSE** — `div(rho u)/rho` rms 2.7e-02 ->
  7.7e-02 — with the OLR unmoved), `ATM_PRECIP_CAP` (item 77).

  **Print-only:** the staged `ATM_ICE_CENSUS` (entry / post-adjustment / post-`damp_wiggles` /
  post-ice-scheme / leaving the block / at the diagnostic), its `canCondense`-violation counter
  and sample dump, the `P_rain` cap probe and the `S_r` term decomposition (items 74, 77, 78).
  Plus the zonal ParaView writer's **true-height vertical axis** (item 70): it wrote the vertical
  coordinate as LEVEL INDEX, which on an exponentially stretched grid distorts by ~18x and varies
  with altitude, so no ParaView aspect setting could undo it — contours, glyph angles and
  streamline curvature all inherited it. The glyph vector was also scaled `1/u_0` where the
  scalars beside it used `u_0` (64x, direction unaffected) and was raw m/s on an index-space
  geometry; `uv_plot` now carries the field in plot units per day. **No physics reads these
  fields**, so no computed result changes — but any conclusion drawn by eye from an older zonal
  plot should be re-examined. `psicheck.py`, `survival.py` and `mksweeps.py` come with it,
  adapted to this tree's `im = 61` and config name.

  **Deliberately NOT ported.** `ATM_SKIN_TAU` (item 73) was measured in ATHAD and **withdrawn**:
  `T_rad(tau)` exceeds the prescribed profile at all 41 levels there, so there is no
  radiative-convective crossing to switch at, and the whole-column form runs away to 15 599 K in
  four iterations. It also presumes ATHAD's isothermal lid over a prescribed DRY adiabat and its
  `ATM_PROGNOSTIC_T` knob; this tree has neither — invariant 4 here is a MOIST, state-dependent
  adiabat. `moist_phys_start_iter = 0` (item 74) has been this tree's default since the fork.

  **Both trees build clean and `make test` passes with 0 failures.**

  ### THE MEASUREMENT, RUN 2026-08-24 — 40 iterations, 24 threads, one binary, env-only arms

  | | old branch | new defaults | |
  |---|---|---|---|
  | OLR | 136.98 W/m2 | 136.28 | **-0.5 %** |
  | imbalance (in - out) | +133.93 | +134.63 | |
  | photosphere | 18.3 km / 221.09 K | 18.1 km / 221.08 K | unmoved |
  | `t_skin` | 262.91 K | 262.91 K | unmoved |
  | mean albedo | 0.4994 | 0.4994 | saturated on presence |
  | max cloud water | 2.566 g/kg | 3.787 | **+48 %** |
  | max cloud ice | 0.0281 g/kg | 0.0603 | **+114 %** |
  | `P_snow` mean | **0.000e+00 mm/a** | **9.461e+04** | the band repair |
  | total precip mean | 9.461e+04 mm/a | 2.749e+05 | x2.91 |
  | `Psi_max` | 9 401 (1e9 kg/s) | 6 826 | **-27 %, and still AT z = 0 m** |
  | `div(rho u)/rho` rms | 7.068e-02 | **1.168e-01** | **+62 %, from the first diagnostic on** |
  | `residuum_atm` | 0.089 | 0.048 | -46 % |

  **FOUR RESULTS, AND THIS FORK IS THE CONTROL FOR TWO OF THEM.**

  **(1) `ATM_SAT_SUPERHEAT` IS INERT HERE TOO — measured, not assumed.** 10 iterations with
  `ATM_ICE_CENSUS=1`: the guard is REACHED 637 887 times in the first call and 1.67 million by
  the third, and REJECTS **zero** every time; `condensate where canCondense is false` is
  **0 cells at all four stages**. ATHAD's largest recorded effect (OLR -49.4 %) is a no-op in
  both subcritical forks, for the same reason `alpha_entry` is: the state it guards against is
  a supercritical or superheated cell, and this column has none. **So none of the change above
  is item 75's.** It ships ON to keep the trees identical, and costs one
  `saturationMassFraction` call per Newton pass.

  **(2) THE PRECIPITATION FLUX IS THE CAP, BY FIVE ORDERS OF MAGNITUDE.** The item-77 probe,
  every call:

      CAP PROBE: P_rain cells at the cap 1 293 469,
                 largest value the recurrence wanted 4.669e+02 kg/(m2 s)   (cap 3.000e-03)

  **A factor of 1.6e5**, in 1.29 million cells. `P_rain` and `P_snow` both sit at
  9.461e+04 mm/a, mean equal to max — a uniform field pinned on Earth's `P_max_flux` =
  3.0e-3 kg/(m2 s) ~ 260 mm/d. The x2.91 in total precipitation is therefore **not** the size
  of the band repair; the repair unlocked a second category and both are on the ceiling.
  **No precipitation number from this tree means anything until `P_max_flux` is sized for this
  atmosphere.** `ATM_PRECIP_CAP` scales it. Note the ratio against ATHAD_COND — 1.6e5 here
  against 9.3e6 there — so the overshoot scales with the water inventory, as expected, and this
  fork is the milder of the two.

  **(3) THIS FORK IS THE CLEAN CONTROL ON THE OLR, AND IT SAYS THE RADIATIVE PART IS SMALL AT
  12.5 BAR.** -0.5 % across all four knobs, against ATHAD_COND's +13.8 % at 60 bar and ATHAD's
  -15 % at 250 bar. Four Lambda sweeps fall further short the thicker the column, so a thin
  column should barely move — and it does not. **That is one point, not an attribution**; the
  one-knob decomposition has not been run.

  **(4) `Psi_max` IS STILL AT THE GROUND, AND `div(rho u)/rho` GOT WORSE.** ATHAD's result that
  ten projection sweeps move the global maximum of `Psi` off the ground **does not reproduce**:
  it is at z = 0 m in both arms here, 27 % smaller and still the spurious surface flux.
  Meanwhile the divergence residual rose **62 %**, present at the first diagnostic. **This tree
  carries the decisive evidence on attribution**: its OLR moved -0.5 % while its divergence rose
  62 %, so the rise cannot be a radiative side-effect — the suspect is `ATM_PROJ_SWEEPS`.
  **NOT ATTRIBUTED**, and ATHAD never measured `div` against that knob (its item 72 varied
  `ATM_PRESS_SWEEPS`, the time loop). If it holds, converging the initial projection improves
  `Psi(ground)` and worsens the running divergence — the same shape as ATHAD item 80's metric
  result.

- **The saturation-adjustment knobs are ported, and this fork is the control that settles what
  `alpha_entry` is worth** (ATHAD README item 64). `ATM_SAT_TRACE=1` (print-only) and
  `ATM_SAT_NO_ALPHA=1` (default off); the traced levels default to 20 (10.8 km) and 48 (63 km,
  the 148.9 % tail) here against ATHAD's 37/38, settable with `ATM_SAT_TRACE_I1/I2`.

  | | level 20 — 27.8 bar, 462 K | level 48 — 0.075 bar, 279 K |
  |---|---|---|
  | entry `q_v/q_sat` | 1.00 | 1.00 → 1.07 |
  | `alpha_entry` | **1.000000** | **0.9998** |
  | latent heating over the call | +0.05 K | +0.78 K |
  | condensed | 0.0459 kg/kg | 0.000398 |
  | exit `q_v` vs `q_sat` | equal to six digits | equal to six digits |

  **`alpha_entry` never engages here** — the −37 °C ice threshold it doubles is 40 to 225 K below
  this fork's condensing column, so the master gain is 1 and the defect is inert. And the
  adjustment converges cleanly to `q_v = q_sat`: none of ATHAD's pathology appears, because
  condensing 0.046 kg/kg at 27.8 bar releases **0.05 K** rather than the 76 K that throws
  ATHAD's level 38 past boiling and inverts its target. **Same code, same call, opposite
  behaviour — set by the pressure and the temperature of the cell, not by the scheme.** That is
  the control ATHAD item 64 asked for, and it confirms its conclusion: ATHAD's supersaturation
  is a temperature problem, not a saturation-adjustment problem.

- **`M_max` SIZED, AND THE GEOPOTENTIAL IS ON BY DEFAULT** (2026-08-20). Two changes that
  belong together, because the first was suppressing the second by 4.3x.

  **`mc_M_max` is a config parameter now, at 100 kg/(m²s).** It was a bare 3.0 — Earth's, whose
  own comment reads "~10x any realistic value" with "healthy ~0.3", true at 1.2 kg/m³ — written
  in **two** places: the namespace constant `clamp_M` reads, and a second shadowing `constexpr`
  inside `rhsForcing`. Both 3.0, agreeing by luck. Measured, `M_u` sat at **exactly 3.0000 from
  2.2 km to 21.9 km in up to 177 of 181 columns**: the vertical structure of the convective mass
  flux was not computed, it was the cap.

  Sized two ways that agree. **Density**: `M = ρ·σ·w` and only ρ changes between the planets;
  Earth's 3.0 at 1.2 kg/m³ implies a ceiling `σw` = 2.5 m/s, which at this model's cloud-base
  density (36.2 at 2.2 km) is 90 and at the sea surface (39.3–42.1) is 98–105. **What the scheme
  wants**: with the cap lifted to 1e9, `|M_u|` is bounded and steady — 13.7 kg/(m²s) at iteration
  0, 13.0 at 40, no runaway — i.e. `σw` ≈ 0.4 m/s, the same `σw` Earth's *healthy* convection has.
  Earth's cap sits 10x above its healthy value; 10x of 13.7 is 137. **100.0 is 33x Earth's, the
  density ratio, with 7.3x headroom.** Verified: at 100 every number matches the uncapped run to
  the digit, so the cap is a backstop again rather than the answer.

  **`ATM_MC_GEOPOTENTIAL` is on by default here** (`=0` restores the old behaviour), and the pair
  re-measured at the new cap — one binary, env-only, 40 iterations:

  | | off | on |
  |---|---|---|
  | **`max c_u`** | 0.000000 g/kg/s | **3.116e-03 @ 24 854 m** |
  | `max s_u`, and where | 2.545962 at **661 m** | 2.911126 at **24 854 m** |
  | `max MC_t` | 4.383e-03 K/s | 5.080e-03 (+15.9 %) |
  | `max M_u` | 13035.640441 g/m²s | 13041.235334 (+0.04 %) |
  | OLR / photosphere / `Psi_max` / precipitable water | 273.70 / 65.9 km / 40515.99 / 160626.497 | **all identical** |

  **`c_u` = 3.12e-03 is 4.3x the 7.19e-04 first reported, and 4.3x is exactly what the cap was
  suppressing the mass flux by** (3.0 against the natural 13.0) — `c_u = dcond·M_u/(ρ·step)`, so
  the condensation rate scales with the flux. **The earlier figure is superseded.** The rest holds:
  condensation at 24.9 km, `max s_u` moving from cloud base to column top, and nothing integrated
  moving — the albedo wall. `max M_u` differing by 0.04 % between arms confirms this is a genuine
  pair and not a re-measurement of a cap. Runs: `run_mmax_free`, `run_mmax100`, `run_pair_{on,off}`.

  **ATHAD keeps the geopotential OFF**: its updraft is one grid level deep and has no ascent for
  it to act on. The code is identical in both trees; only the default differs, deliberately.

- **`ATM_MC_GEOPOTENTIAL` PAYS HERE, AND IT IS THE FIRST UPDRAFT CONDENSATION IN EITHER FORK**
  (2026-08-20, ATHAD README item 63). Item 53 predicted that adding `g·z` to the static energy
  would let the rising parcel cool and condense; ATHAD tried it and got nothing, because its
  updraft is one grid level deep. This fork's is **20 km deep** — cloud base 1786–2200 m at the
  sea, LFS 20 517–28 130 m, 5218 of 11041 cells in the zonal slice convecting — because the
  convective triggers here have been fractions of surface pressure since the fork was cut.

  **MEASURED, 40 iterations, ONE binary, env-only A/B (`run_alb006` vs `run_gz_cond`):**

  | | off | on |
  |---|---|---|
  | **`max c_u`** | **0.000000 g/kg/s** | **7.19e-04 @ 24 854 m, 37°S** |
  | `max s_u`, and where | 2.5460 at **661 m** | 2.9111 at **24 854 m** |
  | `max MC_t` | 1.030e-03 K/s | 1.175e-03 (+14 %) |
  | `max q_c_u` | 7.0537 g/kg at 1017 m | 7.1392 at 1785 m |
  | OLR / photosphere / `Psi_max` / precipitable water | 273.70 / 65.9 km / 40515.96 / 160626.497 | **all identical** |

  The condensation appears **25 km up**, which is where a parcel cooling at `g/cp_l` = 4.81 K/km
  for 23 km first saturates, and `max s_u` moves from the cloud base to the top of the column —
  the same statement read off the other field, since with the geopotential in, static energy is
  largest where `g·z` is. **Nothing integrated moves**: the albedo wall again, as with every
  microphysics correction since item 51.

  **Still open, and now the loudest thing in this scheme: `max M_u` is 3.0000 kg/(m²s), PINNED at
  `M_max`.** Half the convective mass flux in this model is a cap, not a result — and `M_max` = 3.0
  is another Earth constant ("~10× any realistic value" on a 1 bar planet). Size it before reading
  anything quantitative off the convection here. That is the third time a cap has turned out to be
  standing where a measurement should be (`MCt_max` in item 53, `cc_factor`'s reference in the same
  item, this one now).

- **The startup energy-balance check was reading 62 % of the insolation, and its albedo was a
  literal** (ATHAD README item 62, repaired in both trees 2026-08-20). `cAtmosphereModel.cpp`
  took the planetary mean of the insolation parabola as `0.5·(equator + pole)` = 149.0 W/m²,
  where the cos(latitude)-weighted mean is `equator·8/π² + pole·(1 − 8/π²)` = **241.55 W/m²**,
  and it used a bare `0.08` commented *"molten surface"* instead of `albedo_surface`. The
  printed estimate goes 287.08 → **372.23 W/m²** and 266.75 → **284.64 K**, so the gap it
  reports against the configured `t_skin` = 254 K goes 12.75 → 30.64 K. **Diagnostic only** —
  `planetaryShortWave()` always weighted correctly, so no result moves.
- **`albedo_surface` is a water value now — 0.06 — and it is not a lever at all** (2026-08-20).
  It was 0.08, justified in `param.py` by *"a quenching silicate melt is dark, measured
  basaltic-melt albedos are 0.05–0.10"*: ATHAD's magma ocean, inherited unchanged into a model
  whose surface is a 240 °C sea. 0.06 is water — a calm sea is 0.03–0.06 broadband at small
  zenith angle, rising toward 0.06–0.08 once high-latitude incidence and whitecaps enter, and
  the low-latitude weighting is the right one because a zero-obliquity planet puts 81 % of its
  insolation (8/π², the same factor as above) in the tropics and subtropics. The
  `MultiLayerRadiation` comment block was ATHAD's magma text verbatim, down to *"at 1500 K
  nothing within 1200 K of the ice thresholds"*; it now describes this sea, and the variable is
  `alb_surface_clear` in both trees rather than `alb_surface_molten`.

  **MEASURED — 40 iterations, one binary, config-only A/B (`run_alb006` vs `run_alb008`), and
  the result is a null so complete it is worth stating precisely:**

  | | 0.08 | 0.06 |
  |---|---|---|
  | albedo field, max and min | 0.499996 / 0.499996 | **0.499996 / 0.499996** |
  | mean planetary albedo | 0.5000 | 0.5000 |
  | OLR at iteration 20 / 40 | 273.47 / 273.70 W/m² | **273.47 / 273.70** |
  | photosphere, skin %, `Psi_max`, cloud water | 65.9 km, 58.6 %, 40515.96, 49.080208 g/kg | **all identical** |
  | max `tau_above` | 2696177.796942 | 2696177.800091 (1.2e-09) |

  **A 25 % change in the sea's albedo is invisible, and the mechanism is exact.** The cloud bump
  composites as `alpha_eff = alpha_surf + (alpha_cloud − alpha_surf)·refl` with
  `refl = tau/(tau+2)` on the condensate path, and this fork's deck saturates it: back out `refl`
  from the printed field and it is **0.9999909**. The surface therefore contributes
  `(alpha_cloud − alpha_surf)(1 − refl)` ≈ 4e-06 of the answer, and the two arms differ by
  ~2e-07 in albedo — which is why everything downstream agrees to nine significant figures. The
  albedo field is also *uniform*: max equals min to six decimals, so there is no latitude
  gradient left for a surface value to show through.

  **So this is `albedo_cloud` = 0.50 IS the planetary albedo, restated from the other side.**
  Fixing `albedo_surface` was worth doing because a constant carrying the parent's conditions is
  a defect whatever it is worth numerically — but nobody should expect a number from it while
  the deck is total. **The lever is `albedo_cloud`, and the question underneath it is whether a
  240 °C sea really maintains an unbroken optically thick deck at every latitude.**

- **THE FIVE TRACE GASES ARE IN, AT ATHAD'S MOLE FRACTIONS** (2026-08-20). CH₄, NH₃, H₂, CO
  and SO₂ carry 0.014 each here now, where they were zero and documented as "gone: the epoch
  is oxidised and degassed". **Every number in this file measured before this date was measured
  on the old composition.** What changed and why it is not a free parameter swap:

  | | without traces | with traces |
  |---|---|---|
  | x(H₂O) / x(CO₂) / x(N₂) at the sea | 0.5578 / 0.4109 / 0.0313 | **0.5578** / 0.3459 / 0.0263 |
  | M_mean [g/mol] | 29.009 | 27.789 |
  | R_mix [J/(kg·K)] | 286.61 | 299.20 |
  | M_bg / R_bg | 28.014 / 296.80 | 26.138 / **318.10** |
  | q_H₂O / q_CO₂ at the sea | 0.3464 / 0.6233 | 0.3616 / 0.5478 |
  | ρ_surf [kg/m³] | 40.80 | 39.08 |
  | cp at the sea [J/(kg·K)] | 1349.2 | 1372.6 |
  | M_nonwater [g/mol] | 42.888 | 40.118 |
  | scale height | 15.0 km | 15.7 km |
  | dry / saturated lapse [K/km] | 7.27 / 5.04 | 7.15 / 4.84 |
  | Σf_i·κ_i (background opacity) | 1.000e-06 | **1.944e-03 (1944×)** |

  **`x_H₂O` does not move, and that is the whole shape of the change.** It is
  `p_sat(513.15 K)/p_0` — set by the sea, not by the mixture — so the 7 % the traces take comes
  out of CO₂ and N₂, which keep their dry 0.920:0.070 ratio inside what is left. The surface is
  still saturated afterwards (`q_sat` = 0.361635 against `q_H₂O` = 0.361611), which is this
  fork's defining condition and the self-test's first real check.

  **TWO COSTS, BOTH STATED IN `param.py` RATHER THAN BURIED:**
  1. **Above the cold trap the traces are 15.7 % of the dry atmosphere and CO₂ falls to 77.4 %,
     below the quoted 89–95 % band.** The stated composition for this epoch does not have room
     for ATHAD's trace inventory; adopting it is a departure from that composition, not a
     refinement of it.
  2. **The fractions match ATHAD, the amounts do not.** 1.4 mole-% of ATHAD's 250 bar column is
     3.5 bar of each gas; 1.4 % of this 60 bar column is 0.84 bar. Matching the numbers assumes
     four fifths of each trace gas left with the water. Matching the *amounts* instead would put
     them at ~5.8 mole-% each, 29 % of the column — a different atmosphere again, and the open
     question if what was wanted was one inventory across the two epochs.

  **THE PER-SPECIES OPACITY SPLIT WAS WRITTEN FOR EXACTLY THIS AND IT PAID.** Item 60's port
  was recorded here as "a verified no-op at this composition" — true while the background was
  pure N₂, and it stopped being true the moment the composition changed. `Σf_i·κ_i` is now
  1.944e-03 m²/kg, **1944× the lumped `kappa_bg` = 1e-6**, with NH₃ 48.7 %, SO₂ 36.7 % and CH₄
  13.8 % while N₂ — still 29 % of the background by mass — contributes 0.02 %. Under the lumped
  constant the model would have run five new absorbers at nitrogen's opacity and printed nothing
  to say so. *A no-op guard is worth keeping precisely because it is a no-op until it isn't.*

  **MEASURED, 40 iterations, 24 threads, ONE binary, config-only A/B** (`run_traces40` against
  `run_notraces40`, so nothing but the composition differs — see ATHAD item 61 for why the
  binary and the thread count have to be held fixed):

  | | without traces | with traces | |
  |---|---|---|---|
  | OLR | 275.36 W/m² | 273.70 | −0.60 % |
  | photosphere (τ=1) | 62.5 km, 268.23 K | **65.9 km**, 267.29 K | **+3.4 km** |
  | emission from the isothermal skin | 41.4 % of columns | **58.6 %** | +17.2 points |
  | max τ_above (surface) | 2.520e6 | 2.696e6 | +7.0 % |
  | mean planetary albedo | 0.5000 | 0.5000 | 0 |
  | `Psi_max` | 40927.25 | 40515.96 | −1.0 % |
  | max water vapour | 338.66 g/kg | 354.74 | +4.7 % |
  | max cloud water | 46.86 g/kg (6373 m) | 49.08 (7023 m) | +4.7 %, deck +650 m |
  | precipitable water | 153 564 mm | 160 626 mm | +4.6 % |
  | evaporation (Dalton) | 4426 mm/a | **6329 mm/a** | **+43 %** |
  | max surface T | 239.05 °C | 239.19 °C | +0.13 K |

  **Read the water column, not the OLR.** The OLR moves 0.60 %, which is the same size as the
  ~0.5 % ATHAD item 61 measured for a 40-iteration OLR across a bare thread-count change, and
  this fork emits **58.6 % of its columns from the isothermal skin**, so its OLR is `t_skin`
  restated even more directly than ATHAD's. What is well clear of any noise floor is the
  structure: the photosphere climbs 3.4 km, the cloud deck 650 m and the water column 4.6 %,
  all of them following the +4.4 % scale height that a lighter mixture (M_mean 29.01 → 27.79)
  buys. The **+43 % evaporation** is the largest single response and comes from the sea-surface
  saturation mass fraction rising 0.3464 → 0.3616 against an unchanged surface temperature —
  the same water, in a mixture that holds more of it per kilogram.

  **The six κ are now assumptions of the same standing as `kappa_CO2` and `kappa_H2O`**, and a
  grey scheme cannot represent the window regions that would decide them. `ATM_BG_LUMPED=1`
  restores the single `kappa_bg` and, with it, every pre-2026-08-20 background opacity.

- **The eight species have one name each now, and the `N2` collision is gone** (ported from
  ATHAD README item 61, 2026-08-20). The VTK files carried `N2` for the **Brunt-Vaisala
  frequency squared** and `q_N2` for **nitrogen**, in the same file; the array is now
  `brunt_N2` and the field `BruntVaisala_N2`. All eight species are written as bare names —
  `H2O CO2 N2 CH4 NH3 H2 CO SO2` — as mass fractions from `AtmMixture::split()`, the routine
  the thermodynamics and the radiation use, so what is plotted is what is integrated. The raw
  transported CO2 array is still written, as `CO2_tracer`; the two answer different questions
  (`CO2` is what the physics reads, `CO2_tracer` is what the transport equation advances).
  **Unverified in this fork** — the change is textual and was checked in ATHAD, but no COND run
  has been made against it.
- **`ATM_MC_GEOPOTENTIAL` is ported and UNMEASURED here** (ATHAD item 61). It adds the missing
  `g·z` to `s`, `s_u`, `s_d`, so a rising parcel cools on the dry adiabat instead of carrying
  its cloud-base temperature upward. Default off. **In ATHAD it did not restore `c_u`, and the
  reason was geometry**: the updraft there is one grid level deep — cloud base and LFS on
  adjacent levels, so the recurrence loop `for(i = i_base+1; i <= i_LFS-1)` never executes.
  **Check the base/LFS separation here BEFORE expecting the `c_u` this fork lost in item 53 to
  come back**, because if it is one level here too, the geopotential cannot be the fix.

- **The OLR is not independent of `t_skin`** (item 6). This is the first thing to fix and
  it is the same task as ATHAD's invariant 3: the temperature profile is prescribed, so
  radiation cannot set it.
- **`geothermal_flux = 150 W/m²` is inherited and probably an order of magnitude or more
  too large.** It is over half the energy budget. Nothing quantitative here survives it.
- **The cold-trap water content is 8× the stated composition** (item 5). Testable
  prediction: a 217 K cold trap reconciles them.
- **Rain has nowhere to go.** The sea is a boundary condition, not a reservoir, so once
  the moist physics runs (from iteration 0 — `moist_phys_start_iter` is 0 here, not ATHAD’s 300) the water budget stops being a closed-system test.
  It needs an evaporation − precipitation − storage closure.
- **The initial water profile is built on the provisional temperature** that
  `initTemperatureData` leaves, because that routine still runs before the composition
  exists. `densities(true)` repairs it, but it should be built on the real mixture.
- **The drag has not been scanned here.** It is now scannable (`rayleigh_kf`,
  `drag_n_layers`), and ATHAD's four-arm 200-iteration template — baseline, drag ×0.1, ×10,
  and depth 1 cell — ports directly. Do it *after* deciding the `im` question below, since
  the arms are only comparable at fixed `im`.
- **`im` = 61 here against ATHAD's 41, and the two are not freely interchangeable.** `dr` is
  derived (`cAtmosphereModel.cpp:57`, `1/(im-1)`), so the classic `dr = 0.025` coupling is
  already repaired and `im` can be changed by editing one line. But it is not a neutral
  resolution knob: it rescales the drag depth 1.6× (above), it does **not** fix the metric
  (12.29 → 11.77×), and ATHAD's own 41 was chosen for wall clock (`0ece6c7`: 1.44× faster,
  0.68× the memory) while explicitly costing accuracy at the top — after which its item 39
  found the photosphere reduced to a single grid cell of `dτ = 55` there. Two `im = 41`
  remnants are still in the tree and are cosmetic only: `Paraview_Atm.cpp:855`'s
  `dz = 0.025` (a VTK plot spacing, already wrong at 61) and `Array_1D.cpp:80`'s
  `if(mm == 41)` (suppresses one print).
- **Not yet run beyond 20 iterations.** No stability run, no grid-convergence check at
  100/120/140 km, no thread-determinism check. ATHAD's experience says 400 iterations is a
  stability check and not a convergence check — its meridional wind was still in free
  acceleration at 400, with the pressure gradient at 1.8 % of the Coriolis term.
- **There is no balanced initial state here, and the one next door must not be ported as
  first written.** ATHAD found that its prescribed circulation is buried within ~5 iterations
  by an unopposed Coriolis torque and built `initBalancedState` against it (its items 26-28);
  this model has neither the fix nor a measurement of whether it has the problem. **The
  caution is specific**: item 27's version balances the θ-momentum equation alone, and with
  the switch defaults this model shares — `coriolis_nontraditional()` and
  `metric_curvature()` both false, `buoyancy_ramp` = 0 at iteration 0 — the radial equation
  is `rhs_u = −dp_dyn/dr·exp_rm` and nothing else, so its radial gradient is an unopposed
  vertical force. In ATHAD it drove `max |u|` from 0.114 to 11.17 m/s over 200 iterations
  with the tropics sinking, while the meridional streamfunction, built from `v` alone,
  reported the cell as healthy. Port item 28's two-component version with its residual
  diagnostic, or nothing. See CLAUDE.md, *Relationship to the family*.
- **A term written in `RHS_Atm_Turb.cpp` is not necessarily a term the model applies.** The
  above is the first instance found of this shape — the Earth-constant pattern one level up,
  a code path gated off by a default switch — and it is worth expecting again, because a
  balance, a diagnostic or a budget derived from the source as written will silently disagree
  with the model as configured.
- **Inherited unchanged from ATHAD**: the column air mass is not conserved (`p_stat.x[0]`
  re-anchored every iteration); the `c ≤ 1 − co2` ceiling deletes water; `ATM_ANELASTIC`
  ships default-off and has not been measured in this regime, where the density span is
  ~3 orders of magnitude instead of ~5 — which makes this the better testbed for whether it
  matters at all.
