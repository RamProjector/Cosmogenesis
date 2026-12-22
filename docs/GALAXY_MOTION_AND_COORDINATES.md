# Milestone 1 — sampled galaxy motion and coordinates

## Verified conventions

For the checked-in periodic Planck16 catalogs, `coordinate_frame = comoving_periodic`, positions are wrapped comoving meters, and `velocity_convention = canonical_comoving` in the particle snapshot. The FoF writer converts that canonical momentum (`p_can = a v_pec`) to mass-weighted **physical peculiar velocity** (`v_pec`) and stores it as `bulk_peculiar_velocity_m_s`. The FoF center is a particle mass-weighted COM. Its proper virial radius is a spherical-overdensity proxy.

The Path A adapter retains each sampled host COM as the galaxy's sampled position and retains the measured peculiar velocity as peculiar velocity. It does not add `H(a) x`, apply a second `a` factor to positions, integrate a new orbit, or inject galaxy mass into gravity. `proper_position_from_comoving` provides only `x_proper = a x_comoving` conversion for consumers that explicitly need proper coordinates; it does not mutate or advance physical state.

## Motion semantics

A sequence of catalog states is a sampled host-tracking history. A recorded `velocity_peculiar_m_s` is a physical peculiar velocity at that sample, not a measured total velocity including Hubble flow and not by itself a continuous path solver. Sparse samples do not support continuous physical motion claims. The viewer's Path A inspector fetches and lists recorded time/position samples; it does not draw an invented curve. If presentation interpolation is later added, it must be labeled as presentation-only, not a simulated update. Camera transforms do not alter the stored positions.

Bound internal galaxy dynamics, satellite orbits, offsets, gravitational accelerations, and resolved baryonic centers are unavailable and remain absent. Galaxy records are not added as independent N-body masses; the host particles already represent gravitating matter.
