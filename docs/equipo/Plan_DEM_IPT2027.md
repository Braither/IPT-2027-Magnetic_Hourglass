# What changes when we rotate the field?

**IPT 2027 · Magnetic hourglass · Simulation talk and team guide**

With a vertical field, all 1,200 grains left the hopper in 1.004 s. With a horizontal field of the same strength, 328 remained at 2 s. Follow preparation B01 from the contact law to the outlet counter, then check what holds across independent preparations.

## The talk

**Seven slides in 12 minutes.** Use the first example to invite a prediction. Spend the most time on the magnetic extension and the response of the flow within each cycle. Keep the equations and test records below available for questions.

| Time | Slide | What to show and say |
|---|---|---|
| 0:00–1:00 | 1. Same grains, two outcomes | Synchronize B01 H30 and V30 at opening. Pause before the last frame. Ask which input changed. Show the shared settled state and the path from Python to LAMMPS to the crossing detector. |
| 1:00–2:30 | 2. What does “quasi-2D” mean here? | Draw a side view of the model, a narrow cell with plates and a 3D hopper. Mark the missing front and back contacts. Explain why this geometry helps us isolate mechanisms and which measurements it cannot predict directly. |
| 2:30–4:00 | 3. What makes a grain stop? | Draw one sliding contact and one head-on bounce. Show how LAMMPS advances position and spin. Use the measured numerical rebound to separate a software check from a material measurement. |
| 4:00–6:30 | 4. What did we add to LAMMPS? | Draw two magnetic grains end to end, then side by side. Predict the signs and the 2:1 force ratio. Show the two short code excerpts below. Add one gradient arrow and a time-dependent amplitude to explain the other extensions. |
| 6:30–8:00 | 5. What do we actually count? | Replay the three crossings of grain 1151 as a timeline. Compute the 872 net crossings and both rates. Compare 14/20 horizontal with 9/20 vertical blockages at the cutoff. |
| 8:00–10:30 | 6. Can the rate oscillate while its average barely changes? | Start with the 5 Hz field and steady H15 control. Show the rate through one interaction cycle. Then reset the clock for the separate experiment that changes the field after a blockage forms. |
| 10:30–12:00 | 7. Which claims survive the checks? | Put the two-grain test, timestep comparison and proposed lab measurements side by side. End by asking which other changes could produce a similar rate trace. |

**10-minute version.** Use two stills, explain the field gradient in one sentence and show only the 5 Hz example. Keep the rebound check, the 20-preparation comparison and the distinction between ongoing flow and recovery.

**15-minute version.** Add the force–energy check, switch between 5 and 25 Hz, and ask the audience to design a grain–wall calibration. Use the extra time to discuss why a change in the mean rate alone is ambiguous.

**Presentation format.** Prepare a PDF with one argument per slide and a 10–15 s synchronized video for the opening. Use identical camera scale and playback speed. Keep a still at the cutoff as a fallback. Use the offline guide for the phase plot, code and evidence. The existing progress deck provides the statistical appendix. The new technical talk is a plan at this stage.

## From grains to measurements

### A paired comparison

B01 is one preparation. Its 1,200 spheres have nominal diameter d = 0.575 mm and density 7,870 kg/m³. The outlet width is D = 3.45 mm, so D/d = 6. Half the grains are magnetizable by count. Mechanical seed 2026 and assignment seed 73026 fix the initial configuration. The [M.I manifest](../../resultados/MI/manifest.csv) records the same settled-state hash for the three conditions.

| B01 condition | Last descent | Remaining above | Outcome |
|---|---:|---:|---|
| C0, field off | 0.730 s | 0 | Empty |
| V30, vertical | 1.004 s | 0 | Empty |
| H30, horizontal | 0.789 s | 328 | Blocked at 2 s |

H30 has the earliest last descent of the two magnetic runs because the flow stopped with grains still inside. Calling 0.789 s an emptying time would reverse the interpretation. For this preparation 1.211 s is a lower bound on the final wait.

### A simulation in five steps

1. **Choose a preparation.** [Python](../../campanas/uniform_constant_overnight/launch.py) reads the design, sets seeds, prepares the grain types and checks the settled state against its control. [The geometry generator](../../simulacion/scripts/generar_geometria.py) writes wall segments to `tolva.line`. The OBJ mesh is for viewing.
2. **Fill and settle.** The outlet is plugged and the magnetic interaction is off. In B01 the sampled translational plus rotational kinetic energy divided by N₀mgd must stay below 10⁻⁴ across a 36 ms window. The plug comes out at step 43,200, after 0.216 s. Elapsed discharge time starts there.
3. **Advance the grains.** At each velocity-Verlet step LAMMPS starts the velocity update, advances positions, updates neighbors as needed, evaluates forces and torques, then finishes the velocity and spin update. A 5 µs step means 400,000 steps per 2 s of discharge. The contact law and gravity act alongside the magnetic forces.
4. **Observe the opening.** The [detector](../../simulacion/scripts/detectar_cruces.py) tracks a grain ID across samples and linearly interpolates where its center crosses y = 0. The accepted opening is |x| ≤ D/2. A downward crossing adds one, an upward crossing subtracts one. A repeat descent ends a wait but adds no new ID to a distinct-grain target.
5. **Check and compare.** Compare the net flux count with the population above the outlet and check present plus collected grains against the initial count. Check for escaped grains, missing samples and failures before classifying a stoppage. Divide each field run’s active rate by its own matched control rate before taking the median across preparations.

### Three crossings by grain 1151

| Time after opening | Direction | Change in count | First descent? |
|---:|---|---:|---|
| 4.877 ms | Down | +1 | Yes |
| 7.022 ms | Up | −1 | No |
| 7.271 ms | Down | +1 | No |

The [crossing log](../../ejemplos/B01_H30/eventos_cruce.csv) records two descents and one ascent for this grain. Across B01 H30 there were 874 descents and two ascents. That gives 872 net crossings and 1,200 − 872 = 328 grains above the outlet.

**Three clocks.** Integration uses 5 µs, the detector samples every 100 µs and the full trajectory every 10 ms. All three crossings fit between two video frames. The [detector metadata](../../ejemplos/B01_H30/detector.json) gives the actual sampling interval even though the historical file name contains `10us`. The extra digits come from interpolation.

### What the observables mean

- **Gravity time.** t_g = √(d/g) ≈ 7.66 ms for d = 0.575 mm and g = 9.81 m/s².
- **Mean rate.** Q = (descents − ascents)/T, from opening until emptying or cutoff. B01 H30 gives 872/2 = **436 grains/s**.
- **Active rate.** For M.I–M.III, remove the full duration of waits reaching 10 t_g (76.6 ms), and exclude crossings strictly inside those waits while keeping their endpoints. Divide the remaining net count by the remaining time. B01 H30 had one qualifying wait, giving 872/0.789 ≈ **1,105 grains/s** using the unrounded duration. These rates measure different aspects of the same run.
- **Blockage at cutoff.** At 2 s, grains remain above the opening and no descent has occurred for at least 50 t_g (383 ms). An unfinished discharge may still be flowing. A terminal wait is right-censored because its eventual end is unknown. The thresholds are analysis choices.
- **First pause.** Jₙ is the probability that a wait reaches 50 t_g before n distinct grains descend, even if flow subsequently resumes. A preparation reaching neither event nor target by cutoff is censored. A numerical failure or interrupted job is a separate status.
- **Waiting-time tail.** P(Δt > x) asks how often the next descent takes longer than x. An unfinished wait contributes observation time up to its censoring point. Report depletion separately when it removes the possibility of a next descent. The [measurement guide](Guia_IPT2027_mediciones_y_preguntas.pdf) contains the statistical detail.

Across 20 matched preparations at Bo = 30, 14 horizontal and nine vertical runs were blocked at 2 s. This empirical fraction concerns the state at the deadline. It cannot tell us whether a blockage would persist indefinitely. See [individual runs](../../resultados/MI/realizations.csv) and [field contrasts](../../resultados/sintesis/comparacion_campos.csv).

## Geometry and contact physics

### What “quasi-2D” means in this project

**The precise description is a planar monolayer of spheres.** We use `dimension 2`, `atom_style sphere`, `nve/sphere` and `enforce2d`. Centers move in x and y. The allowed mechanical spin is around z. A sphere of radius R = d/2 keeps its 3D mass m = ρπd³/6 and inertia I = 2mR²/5. Magnetic forces use the three-dimensional dipole law evaluated for this geometry. The narrow simulation box in z does not represent physical plates.

| Geometry | What can happen | Consequence for discharge |
|---|---|---|
| Our planar monolayer | Centers cannot move around one another in depth. The sloping walls contact grains along the hopper boundary. | We can inspect each outlet crossing and isolate changes in the in-plane field. |
| A shallow laboratory cell | The finite gap allows some depth motion and contacts with front and back plates. | Gap width and plate friction can change packing, energy loss and arch stability. |
| A bulk 3D hopper | Grains can rearrange in depth, and arches can span an area. | Outlet geometry, packing and relevant discharge scaling change. |

**Why choose it?** The [earlier design report](../antecedentes/HourglassSimulation.pdf), in “2D frente a 3D”, proposed a computationally inexpensive way to explore contact laws, geometry and clogging mechanisms before attempting direct 3D comparison. Easier tracking of individual crossings is a practical benefit. The current model cannot supply quantitative 3D Beverloo coefficients or absolute laboratory blockage probabilities without an independent comparison.

**A useful geometry check.** Hold D/d, mixture and preparation protocol fixed. Compare the planar case with a finite-gap cell at two measured plate spacings. Measure rate, waiting times and blockage fraction while recording plate friction. This is a proposed experiment.

### Why keep both friction and damping?

**Friction resists sliding.** The Mindlin contact tracks tangential displacement. The Coulomb limit caps tangential force at a scale set by the normal load and the friction coefficient μ. Friction can help a set of grains carry load across the opening, and sliding dissipates energy. Mechanical contact torques can rotate a grain.

**Normal damping changes the rebound.** Even a head-on collision with no sliding can lose kinetic energy. The Tsuji term models that loss during contact. It does not represent drag through air. A small mass reduces absolute energy at a given speed, while the fraction lost in the normal mode depends on the restitution coefficient e. Grain diameter and the label “iron” alone do not determine e.

**Where the numbers enter.** The [B01 input](../../ejemplos/B01_H30/input.in), lines 43–63, applies the same base law to the two species, hopper and plug. The effective Young’s modulus is 50 MPa, Poisson ratio 0.3, friction μ = 0.5 and target normal restitution e = 0.5. These are model settings. Their agreement with the actual grains and wall materials remains to be measured.

**A check the team can explain.** In a central collision, e is the normal relative separation speed divided by the normal approach speed. With e = 0.5, the normal relative kinetic energy after the collision is e² = 25% of its initial value. That example concerns one mode of a two-body collision. It does not imply that a flowing bed loses 75% of its energy at every impact.

For two 0.575 mm grains approaching at 0.1 m/s, the [numerical collision test](../../resultados/paso_temporal/informe.md) measured e = 0.49995 at 0.2 µs and e = 0.50362 at 5 µs. The latter corresponds to about 0.0504 m/s separation speed. The test checks reproduction of the chosen rebound. It leaves the actual restitution of iron grains open.

### How to decide which parameters matter

1. **Measure.** Film normal grain–grain and grain–wall impacts over the observed speed range. Track relative velocities immediately before and after contact. For sliding friction, use a controlled tangential test under known load. A freely rolling sphere on a tilted plate cannot isolate sliding friction.
2. **Vary one parameter at a time.** Use the measured range of e while holding μ fixed, then vary μ at fixed e. Add the corner combinations to check interactions. Separate grain–wall and grain–grain parameters. Start without a field, then compare matched H30 and V30 preparations.
3. **Keep the comparison fair.** Reuse seeds, type maps, geometry and timestep. Re-settle under each law and report any change in the prepared bed. Compare active and mean rates, time to settle, the waiting-time tail and blockage at cutoff with uncertainty across preparations. Check overlaps and timestep sensitivity at the extremes.

This sensitivity study is pending. We can justify including the two mechanisms without claiming that one dominates the other.

## What the magnetic extensions do

LAMMPS already has [point-dipole interactions](https://docs.lammps.org/pair_dipole.html). The project needed moments prescribed by an external field, material-dependent response, an activation switch that preserves contact history and no magnetic torque on the mechanical spin. A pilot with the native style produced torque for an oblique pair. Our extensions implement a different physical assumption about how quickly the magnetization follows the field.

### Two excerpts for the projector

**First show how forces are combined.** Lines 44–46 of the [H30 input](../../ejemplos/B01_H30/input.in) keep granular contacts active for all pairs. The last line assigns the two species magnetic factors 1 and 0.

```
pair_style hybrid/overlay granular magnetic/dipole/mix ${Bo_m} ${theta_rad} ${r_cut} ${d} ${m} ${grav}
pair_coeff * * granular ${gran}
pair_coeff * * magnetic/dipole/mix 1.0 0.0
```

**Then show the selection rule.** Lines 131–132 of [the mixture force calculation](../../simulacion/plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp) skip the magnetic calculation when either grain has zero response. Contact and gravity still act.

```cpp
const double factor = type_factor_[type[i]] * type_factor_[type[j]] * special;
if (factor == 0.0) continue;  // Skip nonmagnetic pairs before distance/kernel work.
```

### 1. Fixed direction and the uniform mixture

An ideal isolated, unsaturated sphere with high magnetic permeability develops a moment approximately parallel to the local applied field. In the high-permeability limit, its polarizability is α ≈ 3V/μ₀ for sphere volume V and vacuum permeability μ₀. This is the starting approximation for the induced-moment model. Uniform runs specify force strength directly through Bo, so a laboratory calibration is needed to convert that strength to tesla.

**A force prediction.** Let r be the center separation and ψ the angle of the center line to the field. The magnetic Bond number Bo is the magnitude of the axial attraction at r = d divided by a reference grain’s weight mg. For two equally magnetized grains, the parallel-dipole pair energy inside the cutoff is

> U = (Bo mg d⁴ / 6r³) (1 − 3 cos²ψ), with force **F** = −∇U.

The full gradient includes the angular dependence. An axial pair attracts with magnitude Bo mg (d/r)⁴. A transverse pair repels with half that magnitude at the same r. Doubling the separation divides both by 16 as long as both separations remain inside the cutoff. The program measures field direction from downward vertical, with 0° for V and 90° for H. This angle differs from ψ.

**Tests.** The original [fixed-style implementation](../../simulacion/plugins/magnetic_dipole_fixed/pair_magnetic_dipole_fixed.cpp) checks used d = 0.5 mm and a 5d cutoff. At Bo = 1 and r = 1.5d, they gave 0.19753 mg axial attraction and 0.09877 mg transverse repulsion. The historical report records 48/48 comparisons passing, including force, energy, zero field and cutoff. B01 uses d = 0.575 mm and a 7.5d cutoff. The abrupt truncation discards longer-range forces and creates an energy discontinuity.

**Mixture check.** In [mix](../../simulacion/plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp), multiply pair strength by the two species factors. With both factors equal to one, the stored mixture and fixed cases agree exactly on force increments and reported pair energy. With factors 1 and 0, the largest absolute difference from the analytical force increments in the archived pair test was 1.54 × 10⁻¹⁸ N. Magnetic activation left the measured mechanical torque unchanged. These tests check the selected configurations.

**Size variation.** The [M.IV pilot](../../campanas/miv/run_miv.py) draws from five diameters between 0.95d and 1.05d. Mass and induced moment each scale with the cube of the individual diameter. Bo remains tied to the nominal reference. The force-to-weight ratio therefore changes with size and pair geometry.

### 2. A body force versus a spatially varying field

M.II used three treatments. **F** adds a vertical force only to magnetizable grains. **HF** adds that force to a uniform horizontal Bo = 20 interaction. **S** changes the field with position. The [input generator](../../campanas/inputs/parametrizar.py) applies F and HF with `fix addforce`. The [M.II design](../../campanas/gradient_mii/run_mii.py) matches the prescribed force to the spatial case at the origin.

**Spatial law.** In the [spatial plugin](../../simulacion/plugins/magnetic_dipole_spatial/pair_magnetic_dipole_spatial.cpp), B(x,y) = (B₀ + Gy, Gx, 0). The origin is at the outlet center and y points upward. This linear field has zero divergence and curl in the modeled region. It represents an ideal local gradient. A real magnet requires a measured field map.

For magnetic response factor aᵢ, the moment is **m**ᵢ = aᵢ α **B**ᵢ. Its external induction energy is −aᵢ α |**B**ᵢ|²/2. Differentiating gives **F**ᵢ = aᵢ α G (Bᵧ, Bₓ, 0). At the origin the vertical force on a fully magnetic grain is αGB₀. Each grain’s moment also varies with position in the pair energy, so the force calculation includes derivatives of both moments. The external source can exchange momentum with the grains.

**Tests.** At G = 0 recover the uniform law. At the origin reverse G and reverse the vertical body force. Compare forces with finite differences of total energy, including the induction term. The [spatial checker](../../simulacion/scripts/magnetismo/validar_kernel_espacial.py) covers these limits. Eight [stored cases](../../simulacion/pruebas/espacial/) let the team check the reconstruction against saved LAMMPS forces and energy without running the motor.

### 3. An oscillating field

A rapidly responding linear moment reverses with the field. Reversing both moments together leaves their product unchanged. For a sinusoidal field with zero offset and fixed axis, the [time-dependent plugin](../../simulacion/plugins/magnetic_dipole_mix_time/pair_magnetic_dipole_mix_time.cpp) therefore uses

> Bo(t) = Boₚₑₐₖ cos²[2π f_B (t − t₀) + φ].

Here f_B is the field frequency, t₀ the reference time and φ the field phase. The force and pair energy scale with the square of the waveform. The interaction completes two cycles per field cycle and its full-cycle mean is Boₚₑₐₖ/2. The mean experienced before emptying can differ if a run ends partway through a cycle.

**Tests.** For zero phase, the normalized interaction at 0, T/8, T/4 and T/2 is 1, 0.5, 0 and 1, where T = 1/f_B. [Stored checks](../../simulacion/pruebas/temporal/validacion.csv) also cover a nonzero time origin, phase, activation and zero torque. The logged field formula verifies the schedule. Force and energy checks test what the plugin actually applies. The time-varying field can supply or remove energy.

**Physical limits across all four plugins.** Magnetic moments follow the prescribed external field without a measured response time, hysteresis, saturation, remanence or mutual magnetization. Nearby particles could modify one another’s moments, especially at contact. Magnetic spin torque is omitted by construction. A chain of neighboring centers alone cannot establish that it supports a load. Test a real pair at several separations, angles and strengths, then compare the outlet response under independent preparations.

## Flow under oscillation

### Experiment A · Start the field when the outlet opens

At a horizontal peak Bo of 30 and **5 Hz**, compare each preparation with its steady H15 control. The full-cycle mean Bo is 15. The median observed Bo over the actual discharge windows was 14.84. The median paired change in active rate was **+0.3%**. Yet the fitted within-cycle oscillation had a **median amplitude of 18.4%** of the fitted mean. The two percentages answer different questions.

<!-- PHASE_EXPLORER -->

| Field frequency | Interaction frequency | Median observed Bo | Active rate vs H15 | Relative amplitude |
|---:|---:|---:|---:|---:|
| 1 Hz | 2 Hz | 13.68 | +1.8% | 20.2% |
| 5 Hz | 10 Hz | 14.84 | +0.3% | 18.4% |
| 10 Hz | 20 Hz | 14.96 | +3.2% | 15.9% |
| 25 Hz | 50 Hz | 15.00 | +2.6% | 8.0% |

Each row summarizes the same 20 matched preparations. At all four settings, all 20 emptied by 2 s. A comparison against steady **H30** instead gives +40.2% at 5 Hz. H30 matches the peak and doubles the nominal mean interaction strength. The control determines what can be attributed to modulation.

**How to read the phase plot.** Divide an interaction cycle into 12 bins. Phase zero is maximum Bo, and π is minimum Bo. In each bin, divide pooled net crossings by pooled observation time. At 5 Hz the pooled rates range from about 1,082 to 1,647 grains/s. The highest observed bin follows the minimum Bo. This is a descriptive pattern, and changing fill level may also affect the trace.

**How the amplitude was estimated.** The analysis fits q(ϕ) = c + a cos ϕ + b sin ϕ to each run’s phase rates, weighted by exposure, with ϕ = 4π f_B t for a zero-phase start. The relative amplitude is √(a² + b²)/c. We take the median of the 20 run-level amplitudes. This is a one-sided amplitude around the fitted mean. It differs from the pooled peak-to-peak range and from the active-rate comparison.

The fit uses the programmed frequency. It cannot demonstrate blind recovery of an unknown field. At 1 Hz some runs span fewer than two interaction cycles. The response could also reflect depletion, contact dynamics and sampling. A future test would use longer records, steady controls analyzed at the same candidate frequencies and held-out preparations.

[Per-run fits](../../resultados/MIII/armonicos_caudal.csv) · [Paired contrasts](../../resultados/MIII/contrastes_capacidad.csv) · [Pooled phase bins](../../resultados/MIII/fase_resumen.csv) · [Analysis code](../../campanas/temporal_miii/analyze_miii.py)

### Experiment B · Change the field after blockage

First form a blockage under horizontal H30. At 2 s, continue that field, reduce it, turn it off or replace its time dependence with a periodic one. The direction stays horizontal. A second field is never added. Each of 14 blocked preparations has six branches starting from the same verified state within that preparation. The change occurs in a continuous simulation, retaining contact history. Five of the 14 states also matched their original archived snapshot exactly.

| New protocol | First descent during follow-up | Sustained recovery |
|---|---:|---:|
| Keep H30 | 0/14 | 0/14 |
| Reduce to H15 | 11/14 | 11/14 |
| Switch off | 14/14 | 14/14 |
| Periodic, 0.1 Hz | 14/14 | 11/14 |
| Periodic, 1 Hz | 14/14 | 14/14 |
| Periodic, 10 Hz | 14/14 | 14/14 |

Sustained recovery requires ten further descents or emptying within 100 ms of the first new descent. For B01 at 1 Hz, the first grain descended after 133 ms and 120 more descended within the next 100 ms. Continuing H30 gave no new descent during 5 s of follow-up. The wait is right-censored at that point.

Switching off also released all 14 blockages. These comparisons leave open whether periodicity contributes beyond the low-force part of the cycle. A geometrically formed blockage at zero field with subsequent modulation remains a proposed test. See [all intervention branches](../../resultados/MIII/intervenciones.csv).

### Closing slide · What is supported?

- **Implementation.** Compare pair forces and energies with an independent formula, test limits and verify activation. Loading a plugin checks compatibility only.
- **Numerical precision.** In [N4](../../resultados/N4/REPORT.md), the 5 µs and 0.2 µs runs agreed on all 16 terminal classifications. Mean rates agreed within 2% in only seven of 15 eligible comparisons. This benchmark covered eight conditions and two seeds. The high-Bo and mixed-size cases need their own convergence checks. The small 5 Hz rate difference alone cannot establish a resolved effect.
- **Experimental validity.** Calibrate rebound, sliding and field response independently. Check confinement and compare both mean rate and phase response. A single mean rate leaves several possible explanations.

**Closing question for the team.** If two preparations have nearly identical average flow, which part of the crossing record would you examine next?

## Download and file map

### What works from a clean download?

A teammate with access to the private repository can read this guide, inspect the plots and verify the published summaries. Keep the downloaded folder intact for the relative links. This HTML guide contains its own text, examples and phase data. The links to code need the repository, and external references require internet access.

**Start in the directory containing `pruebas.sh`.** With Python 3.12, the first command uses only the standard library.

```sh
python3 analisis/comprobar.py
```

It checks B01, six field comparisons, the 14 intervention states and the 128 M.IV records, including the V30 audit. For a broader check on macOS or a compatible Bash environment, activate a Python environment with NumPy, SciPy, Matplotlib and pandas, then run

```sh
bash pruebas.sh
```

The script checks the initial 132-row design, compares the complete M.IV plan against its 128 saved records and runs 40 unit tests. It does not start LAMMPS. Without local binaries, the plan checker prints warnings about the engine and three libraries. Output from some historical scripts remains in Spanish. See [environment specification](../../environment.yml) and [test entry point](../../pruebas.sh).

**Where a download stops.** The following checks were made on a clean export of the first private commit. Full execution and historical reconstruction need more than the shared tables.

| Task | What the download contains | What else is needed |
|---|---|---|
| Inspect and check data | B01 crossing events, compact summaries, selected spatial test outputs and the tests above | Python for checks. The HTML opens offline. |
| Verify the archived mixture cases | [Pair verifier](../../simulacion/scripts/magnetismo/verificar_plugin_mezcla.py) and [test input](../../simulacion/plugins/magnetic_dipole_mix/test_mixture_pairs.in) | The verifier expects `simulacion/resultados/paso7_3/validacion_pares/`. The original snapshots and energy logs are only in the local archive. |
| Regenerate all plots | [Consolidation](../../analisis/consolidar.py) and [V30 analysis](../../analisis/generar_complemento_miv.py) | The former expects the full report tree, beginning with `campanas/uniform_constant_overnight/report/realizations.csv`. Its shared copy is [here](../../resultados/MI/realizations.csv). Event streams, individual runs and high-resolution trajectories are additional dependencies. Redirecting that single file is insufficient. |
| Run a DEM campaign | Source, templates, design and [macOS build helper](../../simulacion/compilar_macos.sh) | Compatible LAMMPS with the required packages, local executable `motor/lmp` and compiled plugins. Historical runs also need operative manifests, type maps, preparation states and resolved metadata paths. |

The reference engine is LAMMPS 30 Sep 2026 Update 1, source revision `098ffdefa525cabc82272925de02e9884f58c657`. The four plugins compiled and loaded on the project Mac. The build uses macOS dynamic libraries. A fresh installation on another platform remains untested. Treat published manifests as snapshots. Some runners create output in their own directory, so prepare any new simulation in a separate working copy.

### Repository paths

Paths below start at the Git checkout, called `repositorio/` on the project Mac. Each file name links to its current location. Names on disk keep their original spelling.

| Task | Open these files |
|---|---|
| Establish the protocol | [Design](../protocolo/DISENO_EXPERIMENTAL.md), [profiles](../../campanas/perfiles.toml), [plan](../../campanas/plan_simulaciones.csv) and [general runner](../../campanas/ejecutar_campana.py) |
| Prepare a control | [Placement and species](../../campanas/control_estadistico_C01/run_c01.py), [C0.1 report](../../resultados/C0/REPORT.md) and [C0.1b reanalysis](../../resultados/C0b/REPORT.md) |
| Trace B01 | [Input template](../../simulacion/inputs/campana_mezcla_paso7_3.in), [prepared input](../../ejemplos/B01_H30/input.in), [parameters](../../ejemplos/B01_H30/parametros.json) and [summary checker](../../analisis/comprobar.py) |
| Inspect magnetic forces | [Registration](../../simulacion/plugins/magnetic_dipole_mix/plugin.cpp), [fixed](../../simulacion/plugins/magnetic_dipole_fixed/pair_magnetic_dipole_fixed.cpp), [mix](../../simulacion/plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp), [spatial](../../simulacion/plugins/magnetic_dipole_spatial/pair_magnetic_dipole_spatial.cpp) and [time](../../simulacion/plugins/magnetic_dipole_mix_time/pair_magnetic_dipole_mix_time.cpp) |
| Verify the methods | [Dipole reference](../../simulacion/scripts/magnetismo/fuerza_dipolar_analitica.py), [analytical checks](../../simulacion/scripts/magnetismo/validar_dipolos.py), [fixed plugin](../../simulacion/scripts/magnetismo/validar_plugin.py), [instrument tests](../../simulacion/scripts/instrumentation/test_instrumentation.py) and [N4](../../simulacion/scripts/instrumentation/review_n4.py) |
| Audit measurements | [Detector](../../simulacion/scripts/detectar_cruces.py), [particle balance](../../simulacion/scripts/instrumentation/data.py), [waits and censoring](../../simulacion/scripts/instrumentation/events.py), [M.I rates](../../campanas/uniform_constant_overnight/analyze.py) and [M.II rates](../../campanas/gradient_mii/analyze_mii.py) |
| Compare fields | [M.I runs](../../resultados/MI/realizations.csv), [M.II runs](../../resultados/MII/realizaciones.csv), [M.III runner](../../campanas/temporal_miii/run_miii.py), [M.III conditions](../../resultados/MIII/condiciones.csv) and [phase records](../../resultados/MIII/fase_por_realizacion.csv) |
| Review M.IV | [Original plan and trap-model notes](../protocolo/PLAN_MIV.md), [runner](../../campanas/miv/run_miv.py), [analysis](../../campanas/miv/analizar_miv.py), [validation](../../resultados/MIV/resultados_miv/validacion_y_corridas.csv), [V30 sensitivity](../../resultados/MIV/Auditoria_cruces_V30.csv) and [report](../../resultados/MIV/INFORME_MIV.md) |
| Prepare the talk | [Progress slides](Avances_IPT2027_flujo_bloqueo_y_trampas.pdf), [definitions and backup](Guia_IPT2027_mediciones_y_preguntas.pdf), [consolidated results](Analisis_granular_con_MIV.pdf) and [laboratory data](../../experimentos/data/mediciones_tiempos_flujo.csv) |

### Code for questions

These excerpts are embedded for offline use. The line numbers refer to the reorganized source. Click a title to inspect the code.

<details>
<summary>1. Check the settled state and particle balance</summary>

[campanas/uniform_constant_overnight/launch.py](../../campanas/uniform_constant_overnight/launch.py) · lines 203–206

```python
digest = campaign.digest(folder/"estados/asentado.dump")
row["settled_sha256"] = digest
assert not expected or digest == expected, "Settled state does not match the preparation control"
assert int(present)+int(removed)==1200 and 0<=int(above)<=int(present)
```

</details>

<details>
<summary>2. Constrain motion, remove the plug and start the field</summary>

[ejemplos/B01_H30/input.in](../../ejemplos/B01_H30/input.in) · lines 58–63

```
fix paredes grains surface/global input mol tolva model 1 1 granular ${gran} model 2 1 granular ${gran} neighbor nsq
fix gravedad grains gravity ${grav} vector 0 -1 0
fix integracion grains nve/sphere
fix plano grains enforce2d
fix tapon grains wall/gran granular ${gran} yplane 0.0 NULL
timestep ${dt}
```

[ejemplos/B01_H30/input.in](../../ejemplos/B01_H30/input.in) · lines 102–107

```
variable t0 equal ${now}
variable opening_step equal $(step)
variable elapsed equal time-v_t0
unfix tapon
pair_coeff * * magnetic/dipole/mix activate
print "FIELD_ACTIVATED step=$(step) time=$(time) Bo_m=${Bo_m} theta_deg=${theta_deg}"
```

</details>

<details>
<summary>3. Set the direction and add the pair force</summary>

[simulacion/plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp](../../simulacion/plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp) · lines 50–52

```cpp
cm_ = 0.5 * bo_ * mass_ * gravity_ * std::pow(diameter_, 4);
bx_ = std::sin(theta_);
by_ = -std::cos(theta_);
```

[simulacion/plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp](../../simulacion/plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp) · lines 140–150

```cpp
const double invr = 1.0 / std::sqrt(rsq);
const double q = bx_*dx + by_*dy;
const double a = 1.0 - 5.0*q*q/rsq;
const double scale = factor * cm_ * invr*invr*invr*invr*invr;
const double fx = scale * (a*dx + 2.0*q*bx_);
const double fy = scale * (a*dy + 2.0*q*by_);
const double fz = scale * a*dz;
f[i][0] += fx; f[i][1] += fy; f[i][2] += fz;
if (newton_pair || j < nlocal) {
  f[j][0] -= fx; f[j][1] -= fy; f[j][2] -= fz;
}
```

</details>

<details>
<summary>4. Apply the gradient force once per grain</summary>

[simulacion/plugins/magnetic_dipole_spatial/pair_magnetic_dipole_spatial.cpp](../../simulacion/plugins/magnetic_dipole_spatial/pair_magnetic_dipole_spatial.cpp) · lines 137–140

```cpp
const double bx = b0_ + g*x[i][1];
const double by = g*x[i][0];
f[i][0] += a*alpha_*g*by;
f[i][1] += a*alpha_*g*bx;
```

</details>

<details>
<summary>5. Evaluate the periodic amplitude at physical time</summary>

[simulacion/plugins/magnetic_dipole_mix_time/pair_magnetic_dipole_mix_time.cpp](../../simulacion/plugins/magnetic_dipole_mix_time/pair_magnetic_dipole_mix_time.cpp) · lines 132–134

```cpp
const double physical_time = update->atime + (update->ntimestep - update->atimestep) * update->dt;
const double wave = periodic_ ? std::cos(2.0 * std::acos(-1.0) * frequency_ * (physical_time - time_origin_) + phase_) : 1.0;
const double cm_now = cm_ * wave * wave;
```

</details>

<details>
<summary>6. Interpolate the crossing and count each ID once for the target</summary>

[simulacion/scripts/detectar_cruces.py](../../simulacion/scripts/detectar_cruces.py) · lines 66–78

```python
y0, y1 = before[1], values[1]
if y0 > 0 and y1 <= 0:
    direction = 'descendente'
elif y0 <= 0 and y1 > 0:
    direction = 'ascendente'
else:
    continue
alpha = y0 / (y0-y1)
crossing = before + alpha*(values-before)
events.append({'time_s': (previous_step+alpha*(step-previous_step))*DT-t0,
               'particle_id': ident, 'direction': direction,
               'x_cross_m': float(crossing[0]), 'vx_m_s': float(crossing[2]),
               'vy_m_s': float(crossing[3]), 'in_opening': bool(abs(crossing[0]) <= OPENING/2)})
```

[simulacion/scripts/detectar_cruces.py](../../simulacion/scripts/detectar_cruces.py) · lines 80–87

```python
events.sort(key=lambda e: (e['time_s'], e['particle_id'], e['direction']))
seen = set()
for number, e in enumerate(events, 1):
    first = e['direction'] == 'descendente' and e['in_opening'] and e['particle_id'] not in seen
    if first:
        seen.add(e['particle_id'])
    e['event_id'] = number
    e['first_crossing'] = first
```

</details>

<details>
<summary>7. Fit the flow response at the prescribed frequency</summary>

[campanas/temporal_miii/analyze_miii.py](../../campanas/temporal_miii/analyze_miii.py) · lines 267–287

```python
def harmonics(phases):
    by=defaultdict(list)
    for r in phases:
        if r["experiment"]=="A": by[r["run_id"]].append(r)
    data=[]
    for ident,rows in by.items():
        ordered=sorted(rows,key=lambda r:r["phase_bin"])
        exp=np.array([r["exposure_s"] for r in ordered])
        keep=exp>EPS
        if not keep.all(): continue
        count=np.array([r["net"] for r in ordered])
        phase=np.array([r["phase_rad"] for r in ordered])
        model=np.c_[np.ones(len(phase)),np.cos(phase),np.sin(phase)]
        co=np.linalg.lstsq(model*np.sqrt(exp[:,None]),count/np.sqrt(exp),rcond=None)[0]
        angle=math.atan2(co[2],co[1])%(2*math.pi)
        hz=ordered[0]["frequency_Hz"]
        data.append(dict(run_id=ident,condition=ordered[0]["condition"],block=ordered[0]["block"],frequency_Hz=hz,
                         cycles=sum(exp)*2*hz,mean_flux=co[0],amplitude=math.hypot(co[1],co[2]),
                         relative_amplitude=math.hypot(co[1],co[2])/co[0] if co[0]>0 else None,
                         phase_max_rad=angle,lag_from_magnetic_min_s=(angle-math.pi)/(4*math.pi*hz)))
    return data
```

</details>

### Local archive for the presenter

These files are outside Git. Start from `IPT-2027-Reloj-Magnetico/`, the parent of both `repositorio/` and `archivo/`. The original path index is `archivo/inventario.csv`. On the project Mac, the next four paths start inside `archivo/simulaciones/06_estadistica/campana_estadistica_01/`.

- **Horizontal opening** — `uniform_constant_overnight/runs/B01_H30_try01/dumps/granos.dump.gz`
- **Vertical opening** — `uniform_constant_overnight/runs/B01_V30_try01/dumps/granos.dump.gz`
- **5 Hz during discharge** — `temporal_miii/runs/A01_P30_f5_try01/dumps/granos.dump.gz`
- **1 Hz after blockage** — `temporal_miii/runs/B01_P1_try01/dumps/granos.dump.gz`

For the remaining references, start at the project parent again.

- **Engine loop, integration and planar constraint** — `archivo/entorno/lammps_30Sep2026_source/src/` contains `verlet.cpp`, `fix_nve_sphere.cpp` and `fix_enforce2d.cpp`.
- **Fixed-style test report** — `archivo/simulaciones/02_magnetismo/paso6_1_dipolos/implementacion_2026/informe.md`
- **Mixture verification inputs** — `archivo/simulaciones/02_magnetismo/paso7_3/validacion_pares/`
- **Rebound measurements** — `archivo/simulaciones/04_validacion/estudio_paso_E50_d0p575mm/choques/resumen.csv`
- **Full M.IV archive** — `archivo/simulaciones/07_MIV/refuerzo_MIV_20261211/`

### References for questions

- LAMMPS documents [the integration loop](https://docs.lammps.org/Developer_flow.html), [sphere inertia](https://docs.lammps.org/fix_nve_sphere.html), [planar motion](https://docs.lammps.org/fix_enforce2d.html), [two-dimensional simulations](https://docs.lammps.org/Howto_2d.html) and [overlaying interactions](https://docs.lammps.org/pair_hybrid.html).
- The [normal damping](https://docs.lammps.org/granular_damping_models.html) and [tangential friction](https://docs.lammps.org/granular_tangential_models.html) manuals explain the Tsuji and Mindlin parameters. The web manual may differ from the archived engine.
- Richard Fitzpatrick, [Classical Electromagnetism, section 6.7 on a soft iron sphere](https://farside.ph.utexas.edu/teaching/jk1/Electromagnetism.pdf#page=113), gives the isolated-sphere approximation. The project’s [analytical reference](../../simulacion/scripts/magnetismo/fuerza_dipolar_analitica.py) implements the force and energy used for comparison.
