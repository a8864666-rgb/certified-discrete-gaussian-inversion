Online Resource 1
Journal: Japan Journal of Industrial and Applied Mathematics
Article: Certified moment inversion for univariate discrete Gaussians near the minimum-variance boundary
Author and corresponding author: Lâu Thiat-uí
Affiliation: Independent Researcher, Chiayi County, Taiwan
Email: a8864666@gmail.com
ORCID: 0009-0001-1233-701X
Date: 2026-12-10

Contents: exact-rational interval verifier, ball-arithmetic cover checks,
adaptive solver, validation scripts, reference enclosures and saved results.

Independent mathematical certificate (Python standard library only):
  python verify_rational_cover.py
  python check_finite_constants.py

Ball-arithmetic solver and validation (python-flint==0.9.0):
  python check_cover.py --precision 192 --output cover192.json
  python check_cover.py --precision 256 --output cover256.json
  python validate.py
  python solver.py --r 1/3 --delta 1/8192 --bits 160

The full validation suite has 235 cases and 18 exact-formula comparisons.
The reported runs used Python 3.12.16, python-flint 0.9.0 and FLINT 3.6.0.
The original 216 reference cases came from the newton_seed_posthoc arm of
an earlier strict Krawczyk validation, rather than from the present solver.
They are used for consistency checking, never as solver inputs.
The exact verifier does not read saved cover bounds as premises.

Inputs are exact rational values in the region stated by the manuscript.
Output radii are absolute, binary error targets. The accepted-step bound
does not bound bit complexity or the number of working-precision retries.
The solver modifies flint.ctx.prec and is not designed for concurrent threads.
The mathematical cover is an exact-rational computer-assisted proof, not a
proof-assistant formalization. No timing superiority is claimed.

Generative AI was used in the research and drafting workflow, as disclosed
in the manuscript. The human author is responsible for verification and
final approval of the work. No external data or third-party full articles
are redistributed in this artifact.
