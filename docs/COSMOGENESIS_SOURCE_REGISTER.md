# Source register — audit-checked subset

Checked 2026-12-16 against publisher, official, repository or archive records as linked. This register is not an exhaustive bibliography audit. “Verified” means record metadata and the stated narrow claim were checked; it does not certify every result in a paper.

| Key | Primary source / status metadata | Supported use and caveat |
|---|---|---|
| Planck18 | Planck Collaboration VI, Aghanim et al., A&A 641 A6 (2020), DOI https://doi.org/10.1051/0004-6361/201833910 | Base-ΛCDM parameter constraints; label model dependence. |
| DESI DR2 | Abdul-Karim et al., DESI DR2 Results II, PRD 112, 083515 (2025), DOI https://doi.org/10.1103/tr6y-kpc6 | BAO and combination-dependent w0-wa significance; not discovery. |
| DESI/DES 2026 | Jose Agustin Lozano Torres, MNRAS 551(4), stag1607 (published 26 Aug 2026), DOI https://doi.org/10.1093/mnras/stag1607 | Search/fetch verified author/date; abstract reports fit preference with inconclusive Bayesian comparison. |
| MoM-z14 | Naidu et al., “A Cosmic Miracle…”, Open Journal of Astrophysics 9 (published Jan 2026), DOI https://doi.org/10.33232/001c.156033 | Peer-reviewed publication verified. NIRSpec/prism zspec 14.44, break and line evidence; abundance/SFH are derived and selection-sensitive. |
| XLSSC 122 X-ray/SZ | Mantz et al. 2018, A&A 620 A2, DOI https://doi.org/10.1051/0004-6361/201630096 | Cluster context; do not conflate measured X-ray/SZ observables with inferred mass profile. |
| XLSSC 122 lensing | Finner et al. 2025, ApJL 994 L35, DOI https://doi.org/10.3847/2041-8213/ae1d80; arXiv:2508.08356 | z=1.98; concentration/profile inferred from strong-lensing analysis, one-object/model-dependent result. |
| Spin null analysis | Patel & Desmond 2024, MNRAS 534, 1553, DOI https://doi.org/10.1093/mnras/stae2158; arXiv:2404.06617 | No evidence for anisotropy in tested public annotations/statistics; chiefly tests classification/statistical data. |
| Spin reports | Shamir 2024 PASA 41 e038, DOI https://doi.org/10.1017/pasa.2024.20; Shamir 2025 MNRAS 538, 76, DOI https://doi.org/10.1093/mnras/staf292 | Reported asymmetries in selected image classifications; not direct 3D spin measurement. |
| GLIMPSE-17775 | Kokorev et al. 2026, ApJ 1004(2), 153, DOI https://doi.org/10.3847/1538-4357/ae4ed7; ESA release https://esawebb.org/news/weic2610/ | Spectrum/source measurements vs cocoon/BH mass/Eddington inference must remain distinct. |
| MoM-BH*-1 | Naidu et al. 2026, Nature 656, 329–333, DOI https://doi.org/10.1038/s41586-026-10846-4 | Spectral features/redshift vs embedded-BH explanation and mass assumptions. |
| Heavy seeds/LRDs | Chon et al. 2026, Nature 657, 621–625, DOI https://doi.org/10.1038/s41586-026-10985-8 (published 16 Sep 2026) | Peer-reviewed radiation-hydrodynamic model of heavy seeds in protoclusters; simulation result, not direct seed detection. |
| MUSIC | Hahn & Abel 2011, MNRAS 415, 2101, DOI https://doi.org/10.1111/j.1365-2966.2011.18820.x | Multi-scale IC method/code, 1LPT/2LPT; not evolution solver. |
| MUSIC2-monofonIC | ASCL record https://ascl.net/2008.024 | Distinct software; exact features should be version/source checked before comparisons. |
| GADGET-4 | Springel et al. 2021, MNRAS 506, 2871, DOI https://doi.org/10.1093/mnras/stab1855; docs https://wwwmpa.mpa-garching.mpg.de/gadget4/ | Cosmological N-body/SPH software, not pure N-body only. |
| AREPO | Weinberger, Springel & Pakmor 2020, ApJS 248, 32, DOI https://doi.org/10.3847/1538-4365/ab908c | Moving Voronoi finite-volume MHD code; exact deployment features vary. |
| Athena++ | Stone et al. 2020, ApJS 249, 4, DOI https://doi.org/10.3847/1538-4365/ab929b; repository https://github.com/PrincetonUniversity/athena | Method paper and BSD-3-Clause repository license checked; license does not imply turnkey cosmological galaxy pipeline. |
| EAGLE | Schaye et al. 2015, MNRAS 446, 521, DOI https://doi.org/10.1093/mnras/stu2058 | Calibration and finite-resolution/subgrid caveat stated by authors. |
| Millennium | Springel et al. 2005, Nature 435, 629, DOI https://doi.org/10.1038/nature03597 | 2160³ DMO particles, 500 h⁻¹ Mpc, older cosmology; not a current-parameter benchmark. |
| AbacusSummit | Maksimova et al. 2021, MNRAS 508, 4017, DOI https://doi.org/10.1093/mnras/stab2484; data DOI https://doi.org/10.13139/OLCF/1811689 | Public DMO suite, 97 cosmologies and ~60 trillion particles across suite per paper; distinguish aggregate suite from one run. |
| IllustrisTNG data | Nelson et al. 2019, Comput. Astrophys. Cosmol. 6, 2, DOI https://doi.org/10.1186/s40668-019-0028-x | Data release paper; TNG is AREPO-based gravito-MHD simulation program. |
| CAMB | Lewis, Challinor & Lasenby 2000, ApJ 538, 473, DOI https://doi.org/10.1086/309179 | Historical CMB anisotropy method paper; pin current code/docs separately for software capability claims. |

## License and reuse controls

Do not recommend copying/integrating a code solely because its paper is open access. For each candidate dependency, record the exact version, source repository, license text, transitive dependencies, build/runtime constraints, supported formats, maintenance state, and a small validated adapter test. Simulation suites and public datasets are not software libraries; check data-use terms, access restrictions, citation requirements, volume and required compute independently. Athena++ BSD-3-Clause was checked at its source repository; no comprehensive license audit of the other named software was performed here.
