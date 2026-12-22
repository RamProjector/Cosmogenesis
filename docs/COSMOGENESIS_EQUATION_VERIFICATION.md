# Equation and dimensional verification (targeted)

Audit date 2026-12-16. Scope: targeted checks of the Physics Reference equations and matching Rust conventions; not an exhaustive independent derivation of every displayed formula.

| Item | Check | Disposition |
|---|---|---|
| Friedmann E²(a) | All Ω terms and scale factor are dimensionless; H=H0 E has s⁻¹ units. Radiation/matter/curvature powers are correct under standard FLRW density definitions. | Consistent for the stated components; X(a) correctly includes general w(a). Closure applies at a=1 and the listed components only. |
| Cosmic time and radial distance | da/(aH) has time units; c dz/H has length units. | Correct; curvature mapping belongs in transverse distance. |
| Linear growth in a | Coefficients have dimensions consistent when a is dimensionless; matter source term uses Ωm,0 H0²/(a⁵H²). | Standard pressureless, scale-independent GR equation with smooth DE; not sufficient for massive-neutrino/scale-dependent growth. |
| σR | k²dk gives length⁻³; P(k) has length³; variance dimensionless. | Correct if k/P units and h convention match. |
| Comoving Newtonian equation | x has length, H has time⁻¹, potential has length²/time²; both acceleration terms have length/time². Poisson RHS G a² ρ has time⁻². | Correct for physical peculiar potential and physical mean density in comoving coordinates. |
| Canonical momentum/potential convention | p=a² xdot=a vpec has velocity units. For φphys, pdot=−∇xφphys. Rust comments define φcom=a φphys, hence pdot=−∇xφcom/a. | Corrected Physics Reference narrative to make this split explicit and remove the blanket flat-space Vlasov equation. |
| Vlasov in (x,p) for Rust φcom convention | Advection p/a² and force −∇φcom/a; Poisson ∇²φcom=4πG a³ ρphys δ=4πG ρcom δ. Each term in kinetic equation has f/time units. | Corrected displayed equation. The corresponding physical-velocity equation requires Hubble and scale-factor terms; prior flat-space form was conventionally ambiguous/incomplete in an expanding universe. |
| Layzer–Irvine | Not independently re-derived in this pass. | Retain as diagnostic; do not claim ordinary total-energy conservation in expanding cosmology. |

**Source cross-check:** `crates/cosmogenesis-gravity/src/comoving.rs` defines p=a² xdot=a vpec, φcom and `dp/dt=gcom/a`; `crates/cosmogenesis-cosmology/src/friedmann.rs` implements E²=Ωr/a⁴+Ωm/a³+Ωk/a²+ΩΛ. `growth.rs` evolves the growth-rate Riccati equation in ln a. This source inspection verifies stated convention/formula structure, not numerical accuracy or empirical calibration.

**Equation correction trace:** Physics Reference, section 6, now explicitly states canonical specific momentum and stored comoving-potential Vlasov–Poisson form. No Rust source, constants, solver defaults, or production equations changed.
