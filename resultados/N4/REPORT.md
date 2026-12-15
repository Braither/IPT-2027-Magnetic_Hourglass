# N4 numerical consolidation

N4 analyzed the 48 completed N1–N3 simulations across eight conditions, two seeds, and three integration steps. The 0.2 µs runs serve as the numerical reference. The paired comparisons apply the existing 2% exploratory and 1% precision limits for flow and kinematics and the 1 percentage point limit for matched field contrasts. These are decisions on observed pairs with two preparation seeds.

## Integration step

| Criterion | 1 µs | 5 µs |
|---|---:|---:|
| Wall-time speedup over 0.2 µs, range | 3.05–4.98× | 9.63–20.22× |
| Same discharge outcome as reference | 16/16 | 16/16 |
| Same 50 gravitational-time-scale pause classification | 16/16 | 16/16 |
| Full-discharge mean flow within 2% | 8/15 | 7/15 |
| Collective flow within 2% over 85–30% population | 4/15 | 4/15 |
| Largest absolute difference in collective flow | 7.62% | 7.54% |

The coarse steps reproduced the terminal outcomes, including the three censored A06 runs at seed 2026. At the 2 s cutoff, A06 had **1,098 grains above** at 5 µs, **1,119** at 1 µs and **1,197** at 0.2 µs. The matched C05 oscillating-field runs emptied at all three steps. The reference A06 control had three net crossings during the comparison, so the table gives counts and absolute rate differences for that seed. The comparison suppresses percentages when the relevant reference denominator has fewer than 30 net crossings, an explicit reporting convention for this analysis.

For B05, the −0.1 T/m gradient, both 5 µs seed comparisons with A03 met the 1 percentage point contrast tolerance. For B06, the +0.1 T/m gradient, both faster steps exceeded that tolerance for at least one seed. The same restriction applies to the 10 Hz D/d = 6 contrast C02. The aperture contrast also includes the change in narrow-outlet preparation.

[Per-observable decisions](decisions_integration.csv) · [Paired step comparisons](timestep_comparisons.csv) · [Field contrasts](contrasts.csv) · [Aperture contrast](aperture_contrast.csv) · [Population and crossing differences](population_changes.csv)

## Crossing record

The 100 µs and 1 ms replays each recovered the same first-crossing IDs and gross up/down counts in all **48** trajectories. Both retained the 50 gravitational-time-scale terminal-gap and re-opening classifications. Maximum first-crossing timestamp errors were **30.3 µs** at 100 µs and **235.9 µs** at 1 ms. Maximum matched vertical-velocity errors were **0.0577 m/s** and **0.1134 m/s**, respectively.

At 100 µs, crossing order changed in 8/48 runs and at least one pause count changed in 0/48 runs. The largest pause-fraction change across thresholds was 0.000 percentage points, and the largest harmonic-speed change in the collective window was 0.19%. At 1000 µs, crossing order changed in 46/48 runs and at least one pause count changed in 2/48 runs. The largest pause-fraction change across thresholds was 0.268 percentage points, and the largest harmonic-speed change in the collective window was 1.04%.

Integration time step and crossing-record cadence are separate choices. The replay uses the same saved trajectories and detector, with fixed-phase decimation at 100 µs and 1 ms. It compares first-crossing IDs and order, total and species crossing counts, errors in time, position and vertical velocity, collective kinematics, and pause classifications at all six thresholds. It reports changes in pause totals by threshold. Other decimation phases and alternative detection rules were outside the measured coverage.

[Crossing replay](sampling_comparison.csv) · [Sampling decisions](decisions_sampling.csv) · [Species crossing counts](sampling_species_counts.csv) · [Collective kinematics](sampling_collective_changes.csv) · [Pause classification changes](sampling_pause_changes.csv)

## Numerical checks and scope

All 48 runs closed their particle ID balance and all saved final-particle species matched the preparation map. The logged field matched the reconstructed Bond history within 5.0 × 10⁻¹⁴ in absolute Bond units. During discharge the largest per-run p95 sampled overlaps were **0.194% of a grain diameter** between grains and **0.216%** at the finite hopper segments. The sampled maxima were **1.000%** and **0.816%**, respectively. These values describe the available 10 ms snapshots. Hopper-segment distances include their endpoints. Plug overlap, dedicated edge classification, and between-snapshot maxima remain unmeasured in N4. Logged compute totaled **240.5, 56.2 and 17.5 minutes** at 0.2, 1 and 5 µs, respectively, for 16 simulations per step. Each group occupied **1.20–1.25 GB** with the original acquisition. Storage at a different acquisition cadence remains to be measured.

[Run diagnostics and computational cost](runs.csv) · [Sampled overlaps](overlaps.csv) · [Collective windows](collective_windows.csv) · [Pause summary](pause_summary.csv) · [Avalanches](avalanches.csv) · [Outlet velocities](outlet_velocity.csv)

## Production handoff

P1 remains queued for the user's review. N4 records the scope supported by the matched comparisons and the outputs available to make that decision.
