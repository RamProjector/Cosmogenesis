# COSMOGENESIS — Observational Comparison Plan

**Status as of 2026-12-16:** a complete reproducible survey forward-model / likelihood suite is NOT IMPLEMENTED. Existing diagnostics and exports are not equivalent to observational inference.

## Rules

1. Freeze data release, version, redshift/scale cuts, units, masks, selection function, covariance, calibration and nuisance parameters.
2. Transform simulated internal quantities into the actual measured/inferred observable with a declared forward model. Do not compare a hidden internal value directly with a survey-inferred value.
3. Separate observables used to calibrate semi-analytic prescriptions from held-out validation observables.
4. Include sample variance, shot noise where valid, measurement/systematic uncertainty, finite-volume effects, resolution and model uncertainty.
5. Publish configuration, code revision, data/reference citation, outputs, residuals and scripts.

## Staged program

| Stage | Observable | Simulation output/model needed | Required comparison | Gate |
|---|---|---|---|---|
| A | Background expansion and distances | FLRW H(a), comoving/angular/luminosity distances | Pinned published reference data and independent CLASS/CAMB calculation; units and residual curves | Numerical agreement within precision budget before observational interpretation. |
| B | Linear matter P(k) / transfer | EH98/IC and evolved density mesh | CLASS/CAMB linear reference at same cosmology; shot-noise/assignment/interlacing treatment validated | Residual vs k,z; disclose box/Nyquist and nonlinear/linear range. |
| C | Halo mass function and clustering | FoF catalogs and box metadata | Published fitting function or simulation catalog; account for FoF definition, completeness, covariance, mass resolution and volume | Resolution-dependent completeness demonstrated; no claim below resolved floor. |
| D | Galaxy stellar mass / UV luminosity functions | Path A SAM plus stellar population/SED forward model | Freeze survey release, selection and covariance; separate SAM calibration from held-out bins/surveys | Only after model provenance, mass budget and selection functions are explicit. |
| E | Cosmic star-formation history / metal abundances | Gas, star formation, yields and feedback | Measurement definitions, IMF conversion, dust and completeness corrections | Not actionable as physical validation until causal gas-star path is established. |
| F | CMB/BAO/SN joint inference | Transfer/background plus likelihood/data covariance | Existing code does not provide the full suite; use independent reference/likelihood implementation initially | Do not claim parameter constraints until end-to-end likelihood and nuisance treatment are verified. |

## Required first experiment

Pin an independently generated linear P(k) table from CLASS and CAMB using the project reference cosmology and compatible conventions. Compare EH98 in linear units across an agreed k range, document baryon/neutrino assumptions, and make a residual table before altering the production transfer model. This is the smallest useful observational/reference bridge and does not require a broad survey likelihood.
