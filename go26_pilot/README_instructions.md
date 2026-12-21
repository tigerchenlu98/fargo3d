# Giant Chains | Three-planet FARGO3D pilot

**Run all 20 systems for 1,000,000 years each.** Use four Greenfield & Owen (2026, hereafter GO26) disk configurations and five equal-mass triples in each. Every run starts with planets at **6, 11.5 and 23 au**. Measure whether the system becomes dynamically unstable and whether it forms a resonant chain. A system can do both.

This pilot supersedes the old single-planet convergence plan. Use a fresh setup and output namespace, e.g. `go26_pilot/P01/`. Preserve old results. Retire the previous convergence generators for this pilot. Do not reuse their disk profiles, boundary routines, meshes or restarts.

## Instructions for the coding agent

1. Inspect the local FARGO3D branch, unit system, boundary routines, N-body initialization, force switches and job launcher. Map the settings below to the actual implementation. Keep the three planet IDs tied to their original bodies throughout scattering. Save the code revision and resolved inputs with each run.
2. Generate one configuration per row. The table below is complete. The companion [GO26-pilot.csv](GO26-pilot.csv) contains the same 20 runs with shared values expanded. Use one source of run IDs to avoid duplicate jobs. No separate convergence runs, phase repeats or resonance-targeted starts.
3. Run the startup checks below on the first few steps of **P06** and resume that same integration. Resume each integration across wall-time limits until its age reaches 1 Myr. The suite covers 20 Myr of simulated evolution in total. Use the project's existing compute allocation and launch procedures.
4. Report events, time histories and actual computational cost. This is an exploratory comparison with one orbital realization per disk and mass. It cannot establish a population incidence rate.

**Source and scope.** [Greenfield & Owen (2026), MNRAS 546, stag171](https://doi.org/10.1093/mnras/stag171), Sections 2.1–2.4 and Table 1, supplies the gas disk, grid, boundary approach and force settings. We replace their two-planet, staged photoevaporation experiment with three nonaccreting, full-mass planets, pre-carved gaps, immediate migration and **no photoevaporation at any time**. The three starting radii, 1 Myr duration, phases, overlap rule and outer buffer width are specific to this pilot. GO26 did not test this three-planet configuration.

## 1. Run list

Use each distinct pair of disk mass and alpha from GO26 Table 1 once per planet mass. GO26 uses the lower viscosity only at the intermediate disk mass. Each planet column is in Jupiter masses. The disk mass is in solar masses and describes the smooth disk across 0.1–150 au. No resonant lock is imposed initially. Every end time is measured from the initial release of the planets.

| Run | Disk | Mdisk (solar masses) | Alpha | Planet 1 (MJ) | Planet 2 (MJ) | Planet 3 (MJ) | End time (yr) |
|---|---|---:|---:|---:|---:|---:|---:|
| P01 | D1 | 0.005 | 1e-3 | 1 | 1 | 1 | 1000000 |
| P02 | D1 | 0.005 | 1e-3 | 2 | 2 | 2 | 1000000 |
| P03 | D1 | 0.005 | 1e-3 | 3 | 3 | 3 | 1000000 |
| P04 | D1 | 0.005 | 1e-3 | 5 | 5 | 5 | 1000000 |
| P05 | D1 | 0.005 | 1e-3 | 10 | 10 | 10 | 1000000 |
| P06 | D2 | 0.015 | 1e-3 | 1 | 1 | 1 | 1000000 |
| P07 | D2 | 0.015 | 1e-3 | 2 | 2 | 2 | 1000000 |
| P08 | D2 | 0.015 | 1e-3 | 3 | 3 | 3 | 1000000 |
| P09 | D2 | 0.015 | 1e-3 | 5 | 5 | 5 | 1000000 |
| P10 | D2 | 0.015 | 1e-3 | 10 | 10 | 10 | 1000000 |
| P11 | D3 | 0.045 | 1e-3 | 1 | 1 | 1 | 1000000 |
| P12 | D3 | 0.045 | 1e-3 | 2 | 2 | 2 | 1000000 |
| P13 | D3 | 0.045 | 1e-3 | 3 | 3 | 3 | 1000000 |
| P14 | D3 | 0.045 | 1e-3 | 5 | 5 | 5 | 1000000 |
| P15 | D3 | 0.045 | 1e-3 | 10 | 10 | 10 | 1000000 |
| P16 | D4 | 0.015 | 1e-4 | 1 | 1 | 1 | 1000000 |
| P17 | D4 | 0.015 | 1e-4 | 2 | 2 | 2 | 1000000 |
| P18 | D4 | 0.015 | 1e-4 | 3 | 3 | 3 | 1000000 |
| P19 | D4 | 0.015 | 1e-4 | 5 | 5 | 5 | 1000000 |
| P20 | D4 | 0.015 | 1e-4 | 10 | 10 | 10 | 1000000 |

For disk-mass comparisons, match the same planet mass across P01–P05, P06–P10 and P11–P15. For viscosity comparisons, match P06–P10 with P16–P20 in order. Compare planet masses within each group of five. At fixed orbital radii, increasing mass also decreases spacing in mutual Hill radii. Account for that when interpreting instability.

The CSV uses physical units in the column names, with `q_each` measured relative to the star. The radial drift column assumes `G = Mstar = 1` and a length unit of 1 au. Boolean fields use 1 for enabled and 0 for disabled. Use `t_end_yr` for the absolute stopping time. The `checkpoint_P6` field sets an intermediate restart milestone.

## 2. Disk and grid

| Parameter | Value for every row |
|---|---|
| Gas | FARGO3D, two-dimensional, polar, locally isothermal |
| Central object | One solar-mass star, star-centered frame with indirect accelerations |
| Physical disk | 0.1–150 au for the mass normalization |
| Active mesh | 1–75 au, logarithmic radial spacing, full periodic azimuth with uniform spacing |
| Resolution | 1,368 radial rings × 1,990 azimuthal cells. In FARGO3D, **`NY = 1368` and `NX = 1990`** before ghost zones. |
| Smooth density | `Sigma_bg(R) = Sigma0 / x` with `x = R / (1 au)`. No exponential taper. |
| Aspect ratio | `h(R) = H/R = 0.02 * x**0.25`. Set the 1 au normalization and flaring index directly. |
| Sound speed and viscosity | `cs = h * R * OmegaK`, `H = h * R` and `nu = alpha * cs * H`. Alpha is constant in radius for each run. |
| Gravity | Gas self-gravity off, `BM08` on once for the disk force on the planets. Include planet–planet gravity, the force of each planet on the gas and the back-reaction of the gas on every planet. |
| Potential | GO26 Eq. 3, softened planet–gas potential with `s = 0.6 H(R)`. Record how the local branch evaluates H. Keep mutual N-body forces separate from gas softening. |
| Gas floor | GO26 Section 2.3 gives `1e-4 g cm^-2`. Adopt this as a numerical floor even with the wind off. Convert units before use and log mass added by flooring. |

Follow the explicit aspect ratio in GO26 Eq. 2. Do not independently impose a temperature normalization that changes it. Values of h at the three starting orbits should be about 0.03130, 0.03683 and 0.04380. The mesh gives approximately eight radial cells per H at 2.5 au.

### Normalize the disk before introducing gaps

With masses in solar masses and radii in au, use `Sigma0 = Mdisk / (2*pi*(150 - 0.1))` in solar masses per au². If the code scales its length unit differently, convert the radii, density and aspect-ratio reference consistently.

| Disk | Mdisk (solar masses) | Alpha | Sigma0 (solar masses/au²) | Smooth mass on 1–75 au (solar masses) |
|---|---:|---:|---:|---:|
| D1 | 0.005 | 1e-3 | 5.30870390567e-06 | 0.00246831220814 |
| D2 | 0.015 | 1e-3 | 1.5926111717e-05 | 0.00740493662442 |
| D3 | 0.045 | 1e-3 | 4.7778335151e-05 | 0.0222148098732 |
| D4 | 0.015 | 1e-4 | 1.5926111717e-05 | 0.00740493662442 |

The last column is a check on the smooth disk, before carving or flooring. Assigning the entire mass label to 1–75 au would nearly double the intended gas density. Preserve the same coefficient after inserting the planets. Record the actual gas mass on the grid after initialization. With a solar mass and au as base units the stated floor is approximately `1.1255e-11` in surface-density units.

## 3. Planet initial conditions

| Planet ID | Semimajor axis (au) | Eccentricity | Inclination | Initial mean longitude (rad) |
|---|---:|---:|---:|---:|
| 1, initially inner | 6.0 | 0 | 0 | 4.862909272689599 |
| 2, initially middle | 11.5 | 0 | 0 | 2.757554564287996 |
| 3, initially outer | 23.0 | 0 | 0 | 5.394729835162154 |

These phases were drawn once with `numpy.random.default_rng(42).uniform(0, 2*pi, 3)`. Use the tabulated angles in every run. This fixed geometry lets us compare masses and disks at the same starting locations. It samples one architecture and one draw of the phases. Initialize prograde circular orbits and rotate positions and velocities together. Check the actual state in an inertial star-relative frame at time zero. Initial adjacent Keplerian period ratios should be about 2.6535 and 2.8284.

Use `1 M_J = 0.00095459 M_sun` for the pilot conversion. For example, P10 contains **three** planets each with `q = 0.0095459`. Disable mass ramps, fixed-orbit holding, planet accretion sinks, imposed migration or eccentricity damping, and photoevaporative mass loss. The gas and all three planets interact from the first integration step.

### Seed the gaps once

1. Evaluate [Duffell (2020), Section 4, especially Eqs. 9, 16, 23 and 24](https://arxiv.org/pdf/1906.11256#page=6) for each planet separately, centered at its own initial semimajor axis. Use that planet's q, the run's alpha, and `h(a_i)` for the local aspect ratio. Compute each dimensionless depletion factor `f_i(R)` relative to the same smooth background.
2. **Pilot overlap rule.** Use `Sigma_init = max(Sigma_floor, Sigma_bg * min(1, f1, f2, f3))` pointwise. This chooses the deepest individual depletion at each radius and avoids multiplying overlapping deficits. This is our extension of a single-planet fit. Save all three factors and the combined profile. Treat the 5 and 10 Jupiter-mass seeds with particular caution because of extrapolation and possible floor clipping.
3. Set the azimuthal gas velocity from radial force balance including the pressure gradient of the gapped locally isothermal gas. Apply the code's frame conversion. Inspect steep walls and overlap transitions for nonphysical velocities. Initialize radial velocity with the smooth viscous flow in Section 4.
4. During the integration the disk responds freely to the planets. Never re-carve, replenish gaps or reset the planets on restart. Keep the initial adjustment in the diagnostics.

## 4. GO26 boundaries

Implement [GO26 Section 2.4](https://academic.oup.com/mnras/article/546/3/stag171/8443363) in the local solver. Use radial velocity positive outward. Check both the damping routine and ghost updates. Disable any additional default relaxation or fixed-density reservoir.

### Wave damping on each side

- **Inner zone.** The period at its outer end is 1.15 times the orbital period at 1 au. Its radial interval is `1.0–1.0976534 au`. The factor 1.15 applies to the period.
- **Outer zone.** GO26 does not specify a separate outer width in Section 2.4. Use the reciprocal period convention as an explicit pilot default, `75 / 1.15**(2/3)` through 75 au, or approximately `68.32758–75 au`. If the authors' setup is available locally, prefer its actual outer width and record it.
- Set the weight to zero outside each zone. Within each zone use a quadratic ramp `w = ((R - R_start)/(R_edge - R_start))**2`, where `R_start` is the end facing the disk interior and `R_edge` is the boundary. Use `tau = 0.3 / OmegaK(R)`.
- Relax surface density toward the **current azimuthal mean at each ring**, recomputed before damping. Preserve the ring mean in the damping substep, apart from roundoff or explicit flooring.
- Relax radial velocity toward the constant viscous inflow `vr_visc = -3*nu/(2*R)`. The GO26 flaring law makes `nu` proportional to radius. In units `G = Mstar = 1` with 1 au as the length unit, the target is `-6e-7` for `alpha = 1e-3` and `-6e-8` for `alpha = 1e-4`.
- **Leave azimuthal velocity undamped.** Account for staggered field positions. For either damped field, one stable update at fixed target is `X_new = X_target + (X_old - X_target)*exp(-w*dt/tau)`. Ensure perturbations decay. The difference as printed in GO26 Eq. 6 would amplify them if implemented literally with a positive ramp.

### Ghost cells and mass flux

- GO26 specifies symmetric continuation of negative radial velocity and antisymmetric continuation of positive radial velocity, in the sign convention above. In particular, the inner face must let gas accrete toward the star and prevent artificial injection into the disk from the inner ghost cells. Implement the parity on the solver's actual staggered radial faces.
- Match ghost and active mass accretion rates using the same area-weighted flux as the transport scheme. For axisymmetric flow this is `Mdot = -2*pi*R*Sigma*vr`. Where the normal face flux is blocked, enforce zero flux and use a finite positive density continuation. Avoid division by zero or a negative ghost density.
- Set ghost azimuthal velocity to the pressure-supported Keplerian value in the solver frame. Azimuth remains periodic.
- GO26 describes the sign rule in terms of motion relative to the star. Use that convention at both edges unless a verified implementation specifies otherwise. Record the outer-face behavior and measured flux. Do not silently substitute a closed outer wall. The paper does not give a full ghost-cell stencil. If a verified implementation changes the outer settings, use the same settings for all runs and save a revised manifest.

## 5. Timing and checks

### One million years per system

- **Absolute end time.** Set `t_end_yr = 1000000` for P01–P20. Start the clock at release, with all three planets and the gas live. Continue coupled hydrodynamics and N-body evolution throughout, with no photoevaporation and no imposed dispersal. Keep integrating after capture, resonance breaking or instability whenever the solver can follow the outcome.
- **Units.** Convert years with the branch's actual time unit. For `G = Mstar = 1` and a length unit of 1 au, a circular test particle at 1 au completes a year in approximately `2*pi` code time units. The target is then about `6.2831853e6` code time units. Verify this conversion in the generated inputs. For reference, 1 Myr spans about 68,041 initial inner periods and 9,066 initial outer periods. Use physical time for termination even if the planets migrate.
- **Restarts.** Define `P6 = 2*pi/OmegaK(6 au)` once. Save an intermediate checkpoint at `1000 P6` (about 14,700 years), measure runtime and storage, and continue. Maintain rolling checkpoints across scheduler jobs. On restart, read the elapsed physical time, integrate only the remaining interval and append diagnostics without duplicating samples. Save a final restart and diagnostics at 1 Myr.
- **Completion.** Record the actual final time. Resume interrupted jobs from the last valid checkpoint. If the code cannot follow a physical event or a numerical issue prevents completion, preserve the last valid state and flag the run as incomplete with the time and reason. Retain any events already observed. A shortened run cannot establish survival or absence of capture through 1 Myr.

### Startup and ongoing checks

Check the following during P06 initialization and its first few steps, then keep the boundary and orbit diagnostics running for every case.

- Verify the grid axis order, gas mass, aspect ratios, radial drift, pressure support, damping zones and floor. Check finite primitive variables and save the initial density map.
- Recover the three intended orbits and masses from the actual initial state. Confirm all gravity switches, constant planet masses and live disk feedback. Verify restart continuity.
- Check the inner boundary for spurious injection and log both edge mass fluxes. Verify damping reduces azimuthal density fluctuations without restoring the initial density profile.
- Track minimum stellar distance and pericentre of every planet. Flag any approach inside GO26's effective 2.5 au limit, or any planet or gap wall entering a damping zone. Preserve affected cases and the first warning time. Distinguish a grid exit from physical ejection. No separate mesh or boundary sweep is scheduled.

## 6. Science outputs and handoff

Store lightweight time series more often than full fluid dumps. For the orbital elements, start with a sample interval of P6/20 and shorten it if the shortest orbital period drops below P6. Log closest approaches during N-body integration so short encounters survive output downsampling.

| Output | What to record |
|---|---|
| Orbits | Time, persistent ID, mass, stellar-relative position and velocity, osculating a, e, mean longitude, longitude of pericentre, period ratios and gas torque. Retain orbital swaps. |
| Disk | Initial and time-dependent radial density profiles, gap overlap, boundary fluxes and floor corrections. Save selected 2D snapshots and event checkpoints. |
| Dynamics | Minimum pair distances in au and mutual Hill units, first orbit crossing, first close encounter, sustained orbit exchange, collisions and confirmed ejections. Record the event definitions and the actual encounter-handling policy. |
| Resonances | Save the angles needed to check candidate commensurabilities for each pair. For a first-order (j+1):j candidate, monitor both `(j+1)*lambda_outer - j*lambda_inner - varpi_k`, with k equal to each member in turn. Inspect other commensurabilities when approached. |
| Cost | Hardware, GPU count, wall time, simulated interval, GPU-hours per 1,000 P6, total GPU-hours per run, peak memory and output size. |

**Classify the two outcomes independently.** Flag orbit crossings and close encounters separately. For this pilot, use a first approach within one instantaneous mutual Hill radius, a sustained orbital swap, a collision or a confirmed ejection as evidence of instability. Report which occurred. For two bound planets use `R_H,mut = ((m_i + m_j)/(3*Mstar))**(1/3) * (a_i + a_j)/2`. Use the last bound elements when computing a Hill scale across loss of binding. A transient crossing alone is a warning.

For a pairwise resonant chain, require overlapping intervals of sustained resonant-angle libration in both adjacent pairs. Check a three-body angle where relevant and report a pure three-body lock separately. A period-ratio plateau alone is insufficient. Where eccentricity is effectively zero or too few libration cycles are sampled, mark the identification uncertain. Record capture, breakage and scattering times, including any chain that formed and later destabilized.

Return a per-run summary keyed by P01–P20 with actual duration, completion status, event times, boundary warnings, costs and links to resolved inputs and restart files. Distinguish **ever formed a chain**, **in a chain at 1 Myr** and **ever became unstable**. Mark the final state unknown if the run ended early. Include a compact plot of orbital evolution and resonance diagnostics per run. Use measured costs to estimate the resources needed for a later survey.

## References for implementation

- [Greenfield & Owen (2026), Sections 2.1–2.4, Table 1 and Section 4.1](https://doi.org/10.1093/mnras/stag171) for the published model and numerical choices.
- [Duffell (2020)](https://arxiv.org/abs/1906.11256) for the single-planet gap profile and its limitations.
- [FARGO3D mesh conventions](https://fargo3d.github.io/documentation/mesh_fields.html) and [N-body solver](https://fargo3d.github.io/documentation/nbody.html) for axis ordering, frame and planet configuration.
