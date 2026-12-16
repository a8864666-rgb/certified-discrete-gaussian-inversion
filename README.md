# Certified Discrete Gaussian Moment Inversion

Code, exact-rational certificates, interval solvers, independent checkers and numerical outputs for **Certified Moment Inversion for Univariate Discrete Gaussians Near the Minimum-Variance Boundary**, by Thiat-uí Lâu (Independent Researcher, Taiwan).

**Status:** private repository preparation. This package has not created a GitHub Release or a Zenodo DOI. A software license is still to be selected by the author before public release. The citation metadata therefore identifies a preparation candidate, not the final archived version.

## Reproduction

Use Python 3.12 with assertions enabled (do not use `python -O`).

```bash
python -m pip install -r requirements.txt
python artifact/validate.py
python source/run_audit.py --full
python source/run_applications.py
```

The original validator covers 235 cases. The extension contains sensitivity, precision-graph, uncertainty and comparison checks. The application pipeline regenerates 16 kinetic examples and distinct finite-stencil certificates, 14 synthetic charging-model cases, input-representation examples and an empirical-domain screening calculation.

For the independent finite-stencil check alone, using the supplied root boxes:

```bash
python source/verify_finite_grid.py
```

For a single preset solve:

```bash
python source/run_preset.py --r 1/3 --delta 1/8192 --bits 128
```

Optional plot regeneration requires matplotlib:

```bash
python -m pip install matplotlib
python source/plot_applications.py
```

## Contents

- `source/`: audited extension and application programs. The historical manuscript builder is omitted because it is not a research computation.
- `artifact/`: original rational certificate, solver, regression references and validator.
- `results/`: supplied numerical outputs; commands can regenerate them. Timing values depend on hardware.
- `audit_results/`: additional independent audit outputs.
- `manuscript/application_checks.pdf`: application figure, also the output location for optional plotting. The manuscript itself is not distributed in this preparation package.
- `CITATION.cff`: author and preparation-version metadata. A DOI will be added after archiving the final release.
- `REPOSITORY_PROVENANCE.json`: hashes linking the copied programs/data to the submitted supplementary archive.
- `SHA256SUMS`: hashes of the repository files as delivered, excluding itself.

Some retained JSON and audit files describe earlier research stages or earlier manuscript hashes. Their flags are scoped to those stages, not to this repository's publication status. Endpoint-wedge studies are supplied as additional research and are not included in the submitted main theorem.

## Scope of the results

The original uniform inverse region is `1/4 <= r <= 3/4`, `0 < delta <= 2^-13`. The preset fractional-grid theorem is for its specified operation graph and integer targets `1 <= b <= 1024`; it is not a total bit-complexity or Arb significant-bit theorem. New application inputs are synthetic. The BGK checks concern homogeneous collision on a constant-weight uniform stencil, not spatial flow. The charging study assumes a suitable equilibrium model and known charging energy; it is not a fit to measured charge moments. No universal speed advantage or complete mean-domain coverage is claimed.

## License and citation

License selection is pending; this preparation package does not add an open-source license. Keep the repository private until the publication files and licensing have been finalized. Before a `v1.0.0` release, update the preparation version in `CITATION.cff` and then add the DOI issued for the archived release.

Author ORCID: https://orcid.org/0009-0001-1233-701X
