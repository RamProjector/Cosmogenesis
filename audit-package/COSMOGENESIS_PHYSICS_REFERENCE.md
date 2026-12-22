# COSMOGENESIS Physics Reference

**Purpose:** equation and domain reference for researchers and implementers. It describes established reference theory and selected alternatives; it does not authorize changing current production equations, cosmological constants, defaults or code. Conventions must be matched to each solver explicitly.

## 1. Units, symbols and convention gates

- SI base: m, kg, s; astronomy: Mpc, km/s, solar mass; dimensionless scale factor a normalized to 1 today; redshift \(1+z=a^{-1}\).
- \(H=\dot a/a\); \(H_0=100h\,\mathrm{km\,s^{-1}\,Mpc^{-1}}\). Distinguish physical from comoving position, peculiar from total/proper velocity, and canonical momentum from velocity.
- Densities in Friedmann equations below are mass-equivalent densities; if using energy density, divide/multiply by \(c^2\) consistently. \(\rho_{crit,0}=3H_0^2/(8\pi G)\), \(\Omega_i=\rho_{i,0}/\rho_{crit,0}\).
- In simulation storage, record units and convention in the data itself. A numeric “Mpc/h” value is not an SI length until its h scaling is declared.

## 2. Homogeneous expansion

\[
E^2(a)=\Omega_r a^{-4}+\Omega_m a^{-3}+\Omega_k a^{-2}+\Omega_{DE}X(a),\quad H(a)=H_0E(a),
\]
where for general w(a),
\[
X(a)=\exp\left[-3\int_1^a (1+w(a'))\,d\ln a'\right].
\]
For Λ, \(X=1\); for constant w, \(X=a^{-3(1+w)}\). Density closure at present is \(\sum\Omega_i=1\) under the stated convention. Cosmic time and radial comoving distance:
\[
t(a)=\int_0^a\frac{da'}{a'H(a')},\qquad \chi(z)=c\int_0^z\frac{dz'}{H(z')}.
\]
Transverse comoving distance applies curvature: \(D_M=S_k(\chi)\); luminosity and angular diameter distances \(D_L=(1+z)D_M\), \(D_A=D_M/(1+z)\). Never compare a code's distance without checking curvature and unit conventions.

## 3. Linear growth and transfer

For scale-independent pressureless matter growth in GR with smooth DE:
\[
D''(a)+\left[\frac{3}{a}+\frac{d\ln H}{da}\right]D'(a)-\frac{3\Omega_{m,0}H_0^2}{2a^5H(a)^2}D(a)=0,
\]
where primes mean d/da. Growth rate \(f=d\ln D/d\ln a\). Massive neutrinos, radiation-era effects, clustering dark energy and modified gravity can make growth scale-dependent; then this ODE is not sufficient.

Linear matter power convention:
\[
P_m(k,z)=A_s\left(\frac{k}{k_*}\right)^{n_s-1}\,T_m^2(k)\,D^2(z)\times\text{normalization/convention factors}.
\]
Transfer function T maps primordial curvature to late matter perturbations, and has species, gauge, units and epoch conventions. Analytic Eisenstein–Hu fits are approximations; precision CMB/linear transfer work uses Boltzmann solvers such as CLASS/CAMB. \(\sigma_R^2=(2\pi^2)^{-1}\int_0^\infty k^2P(k)|W(kR)|^2dk\); \(\sigma_8\) normalizes an 8 h⁻¹ Mpc top-hat at z=0. Aσ8-normalized spectrum and an As-normalized spectrum are not interchangeable without evaluating the model.

## 4. Relativistic perturbations and CMB

Einstein constraints plus coupled photon/neutrino/baryon/CDM perturbation and Boltzmann hierarchies produce temperature/polarization and lensing spectra. Recombination requires multilevel atomic kinetics/radiative transfer (RECFAST is an effective approximation; HyRec/CosmoRec are higher-accuracy alternatives). CLASS and CAMB compute backgrounds, transfer functions, CMB spectra, lensing and selected extensions; neither is a nonlinear galaxy-formation solver. Gauge transformations alter perturbation variables while preserving observables; compare like gauge or gauge-invariant outputs.

## 5. BBN and thermal history

A homogeneous thermal-history solve includes expansion, photon temperature, entropy/species, weak freeze-out and a stiff nuclear network. Species abundances obey
\[
\dot Y_i=\sum_r N_{ir}\,\lambda_r(T,\rho,\{Y\}),
\]
with reaction stoichiometry N and rates λ. Rates, neutron lifetime, neutrino decoupling, baryon-to-photon ratio and nuclear mass data are inputs with uncertainty. Standard BBN predicts D/H, helium-4 and lithium-7; comparing D/He with CMB baryon density is a cross-epoch test, whereas the lithium problem remains unresolved. A fixed primordial composition parameter is not a dynamically simulated BBN network.

Recombination equations evolve ionization fractions, matter temperature and radiation background; an effective three-level atom is not sub-percent recombination. Baryon temperature couples to CMB by Compton scattering at early times and later thermally evolves/adiabatically cools, with astrophysical heating during cosmic dawn.

## 6. Collisionless structure in an expanding background

For comoving x and peculiar velocity \(v=a\dot x\), one common Newtonian convention is
\[
\ddot{\mathbf x}+2H\dot{\mathbf x}=-a^{-2}\nabla_x\phi,\qquad
\nabla_x^2\phi=4\pi G a^2\bar\rho_m\delta.
\]
With the usual physical peculiar potential \(\phi_{\rm phys}\), canonical specific momentum is \(p=a^2\dot x=a v_{\rm pec}\), so \(\dot x=p/a^2\) and \(\dot p=-\nabla_x\phi_{\rm phys}\). The audited Rust solver stores \(\phi_{\rm com}=a\phi_{\rm phys}\), hence its equation is \(\dot p=-\nabla_x\phi_{\rm com}/a\). In both conventions the potential sources density contrast, not mean density again; homogeneous expansion already accounts for mean matter. Do not add a second Hubble drag or duplicate homogeneous gravity when converting formulations.

For the solver's stored-potential convention the collisionless equation in comoving coordinates and canonical specific momentum is
\[
\partial_t f+\frac{\mathbf p}{a^2}\cdot\nabla_x f-\frac{1}{a}\nabla_x\phi_{\rm com}\cdot\nabla_p f=0,\qquad \nabla_x^2\phi_{\rm com}=4\pi G a^3\bar\rho_{\rm phys}\delta=4\pi G\bar\rho_{\rm com}\delta.
\]
Here \(\bar\rho_{\rm com}=a^3\bar\rho_{\rm phys}\) is constant for conserved nonrelativistic matter. An equivalent equation in physical peculiar velocity includes Hubble-drag and scale-factor terms; the flat-space Vlasov equation in \((x,v_{\rm pec})\) cannot be transplanted unchanged into an expanding background. Cold CDM occupies a 3D sheet in 6D phase space; shell crossing folds this sheet and creates multiple streams. Particle N-body is a discrete approximation; phase-sheet tessellation reconstructs a continuous approximation from Lagrangian connectivity, with accuracy limits in strongly nonlinear regions and possible need for adaptive refinement [Abel et al. 2012; Hahn & Angulo 2016].

Gravity algorithms: direct O(N²) reference; Barnes–Hut/tree multipoles; TreePM (Fourier long-range + tree short-range); FMM (source and target expansions); PM (mesh Poisson solve, force assignment/interpolation); P³M (mesh long-range plus short-range pair correction); Ewald periodic summation. Each has distinct force bias, softening, anisotropy, momentum conservation and parallel costs. KDK leapfrog is symplectic for separable Hamiltonian with fixed steps; adaptive/hierarchical steps require their own error/conservation analysis. Layzer–Irvine energy evolution is a cosmological diagnostic, not ordinary conserved total energy.

## 7. Initial conditions

Gaussian random field modes have covariance set by a specified P(k), finite-box mode sampling and random phases. Zel'dovich/1LPT maps Lagrangian q to x(q)=q+D₁s₁; second-order LPT adds D₂s₂ to reduce transients. A transfer function and power normalization must match cosmology and starting redshift. Zoom initial conditions use constrained fields and nested resolution plus buffer regions; they do not reconstruct unresolved short modes uniquely from coarse data. Record generator/version, phases, seed, lattice, transfer source, LPT order, redshift and species.

## 8. Gas, radiation and magnetism

Euler mass/momentum/energy conservation is closed with an equation of state and source terms; shocks require conservative shock-capturing fluxes or controlled artificial viscosity. SPH estimates fields by kernels and follows mass elements; traditional formulations can suppress mixing instabilities and exhibit surface-tension-like errors, while modern pressure-entropy/high-order variants improve known failures but still require convergence tests. Moving Voronoi finite-volume (AREPO) follows mesh motion and Godunov fluxes; Cartesian/block AMR (RAMSES, ENZO, FLASH) offers refinement but has refinement-boundary, synchronization and advection costs. No method dominates every flow.

MHD adds \(\nabla\cdot B=0\), induction and Lorentz stress; radiation adds transfer or moment closure and coupled heating/chemistry. Reionization needs source populations, spectra, absorption and transport; a uniform UV background cannot predict patchy ionization topology. Star formation and feedback at unresolved scales are calibrated models: EAGLE explicitly states finite-resolution and poorly constrained subgrid physics limit first-principles predictions [Schaye et al. 2015; Crain et al. 2015].

## 9. Haloes and galaxies

FoF groups connect particles below a linking distance, with bridging and fragmentation choices; spherical-overdensity mass is defined by a chosen radius/critical or mean reference density. A potential minimum requires an actual potential/density calculation; COM is not synonymous with it. Subhalo finders identify bound structures in a host; temporal tracking adds identities across outputs. Particle-overlap trees use shared particle IDs/core rank across snapshots; EPS/Monte-Carlo trees sample conditional mass functions and are statistical alternatives, not particle histories.

Semi-analytic models evolve reservoirs and rates (hot/cold gas, stars, metals, black holes) on halo histories. Parameters often calibrated to observed luminosity/mass functions. Calibrated targets cannot then be advertised as independent predictions; held-out observables and resolution/parameter ensembles are needed. Hydrodynamic galaxy models resolve some gas dynamics but still model star formation, IMF, feedback and black-hole accretion below the mesh/particle scale.

## 10. Stars, planets, geology

Stellar evolution solves hydrostatic structure, energy generation/transport, composition and mixing; outputs depend on opacity/EOS/reaction rates, rotation, binaries and mass loss. MESA is a modular 1D stellar evolution research suite, not a 3D cosmological stellar population simulator. Stellar population synthesis then maps an IMF and age/metallicity distribution to light/yields.

Planet formation has competing core-accretion and disk-instability pathways, plus migration, pebble/planetesimal accretion, disk dispersal and N-body dynamics. Population outcomes are priors/recipes dependent; no single deterministic route maps every cosmological halo to a planet. Planetary interiors use hydrostatic structure, EOS, heat transport, differentiation, volatile/atmospheric escape and impacts; geological/biological evolution is not derivable from galaxy mass alone.

## 11. Equations-to-code checklist

Before changing a solver, record (a) target continuum equation and derivation; (b) independent units/convention derivation; (c) discretization and order; (d) boundary conditions; (e) limiting analytic solutions; (f) conservation/stability; (g) convergence dimensions (space, time, mass, force, volume); (h) comparison against independent solver/reference; (i) observational validation with uncertainties. Never upgrade a model merely because a paper/code uses it.
