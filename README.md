# mag-GIBF

**Can generalized inverse beamforming image ionospheric currents from a ground
magnetometer array?** This repository is a pre-registered, synthetic test of that
question. It holds the design, the code, the sealed numerical results, and the
decision log.

Generalized inverse beamforming (GIBF) comes from aeroacoustics (Suzuki 2011). It splits
an array's cross-spectral matrix into eigenmodes and inverts each mode on its own with a
sparse prior. Here the sources are ionospheric currents, modelled as spherical
elementary current systems (SECS), seen by a 5×5 grid of ground magnetometers. At
ultra-low frequencies the ground field is quasi-static, so the transfer matrix is real
and carries none of the propagation phase an acoustic array uses. The test asks what
per-mode inversion is worth without it.

Undergraduate research at Florida Institute of Technology, advised by Dr. Paul Martin.

## Result

The experiments are complete and their results are sealed. GIBF did not beat the
baseline. A methods paper is in preparation.

1. **The phase signal reaches the ground (H-A holds).** Field-line resonances give
   neighbouring sources a relative phase. That phase survives into the cross-spectral
   matrix measured on the ground: in 80 of 81 realistic cells both pre-registered
   statistics clear the "holds" threshold, and the remaining cell is marginal.
2. **Per-mode inversion lost to a joint inversion of the same modes.** The pre-registered
   win rule for GIBF was not met. The mirrored loss rule was met at the out-of-phase null
   (φ = 180°). The misspecification cell (B6a), the one place a per-mode advantage had a
   principled mechanism, did not meet its rule either. The decision under these rules
   (D2) was made on 2026-10-18: per-mode inversion lost, and the paper reports that
   outcome.

![Separation success for GIBF and MMV-L1 at 63, 127 and 190 km source separation](docs/figures/readme_psep_vs_separation.png)

*Fraction of trials in which both planted sources appear as separate peaks, each within
one grid cell (63.5 km) of a true source. GIBF inverts each eigenmode independently.
MMV-L1 inverts the same modes jointly with a shared-support prior. Phase offset 90°,
pinned regularization, 10,000 trials per bar. At 127 km the joint inversion separates
the pair more often at both confirmatory signal-to-noise ratios. This gap depends on the
regularization setting: at one tenth of the pinned strength, both methods are near 1.0.
Built from the sealed
[`summary.csv`](results/B_viability/powered_d2/summary.csv) by
[`docs/figures/make_readme_figure.py`](docs/figures/make_readme_figure.py).*

The full rule-by-rule table, with confidence intervals, is in
[`docs/research-record.md`](docs/research-record.md). The machine adjudication is
[`results/B_viability/powered_d2/adjudication.json`](results/B_viability/powered_d2/adjudication.json).

## What makes the result trustworthy

- **Pre-registration.** Every threshold and decision rule was fixed in
  [`ROADMAP.md`](ROADMAP.md) §8 before the data existed. The git history shows the order.
- **Sealed results.** The confirmatory run (tag `sealed-2026-10-12`) and a later
  completion of the pre-registered grid ([`seal/SEAL_2.md`](seal/SEAL_2.md), which
  adjudicates nothing) are hash-sealed. [`tests/test_seal.py`](tests/test_seal.py) fails
  if a sealed file changes.
- **Reproducible from seeds.** [`seal/verify_reproducibility.py`](seal/verify_reproducibility.py)
  regenerates the first trials of selected sealed cells from the pinned seeds and
  compares them with the saved arrays.
- **Kernel validation.** Gate V checks that the pinned
  [`secsy`](https://github.com/klaundal/secsy) kernel reproduces the Fukushima theorem
  (a curl-free current with its radial field-aligned currents gives zero magnetic field
  on the ground) to machine precision.

## Reproduce

```bash
git clone --recurse-submodules https://github.com/Stridasaurus/mag-GIBF.git
cd mag-GIBF

uv sync                                                  # makes .venv from uv.lock

uv run python -m pytest -q                               # test gate, including the seal
uv run python viability-test/gateV_kernel_validation.py  # prints GATE V: PASS
uv run python seal/verify_reproducibility.py             # regenerate sealed trials from seeds
uv run python docs/figures/make_readme_figure.py         # the figure above
```

This needs [uv](https://docs.astral.sh/uv/) and runs on macOS, Windows and Linux.

`gateV_kernel_validation.py` rewrites `results/V_kernel_validation/`. Run
`git checkout results/V_kernel_validation` afterwards. On a different platform or
BLAS library, a few exact (bit-identity) comparisons can differ in the last bits while
the tolerance comparisons pass; that is floating-point rounding, not a failed
reproduction. Environment notes are in
[`docs/research-record.md`](docs/research-record.md#environment).

## Citation

A methods paper is in preparation. Until it appears, please cite this repository
using [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this repository" button). The
ground-field kernel is `secsy` (Laundal and coauthors, software DOI
`10.5281/zenodo.5962562`). Please cite it as well.

## Credit

Advised by Dr. Paul Martin. Research team: Shane Gilbertie (ran the Experiment A
Tier 2 simulations), Elijah Mason, and James Hamilton (early simulation work).

## Repository guide

| Path | What it is |
|---|---|
| [`docs/research-record.md`](docs/research-record.md) | The question, the method, the rules, and the full results, in plain language |
| [`ROADMAP.md`](ROADMAP.md) | Canonical research log: decision tree, append-only experiment log (§8), current state (§9) |
| [`viability-test/SPEC_experiment_B.md`](viability-test/SPEC_experiment_B.md), [`EXPERIMENT_CARD_A.md`](EXPERIMENT_CARD_A.md) | The frozen experiment designs |
| [`viability-test/`](viability-test/) | Kernel adapter, simulator, solvers, and experiment runners |
| [`results/`](results/) | Committed outputs and report figures (sealed, except `results/post_hoc/`) |
| [`seal/`](seal/), [`prereg/`](prereg/) | Provenance seals and the pre-registration ledger |
| [`tests/`](tests/) | Pytest gate |

Licensed under GPL-3.0 ([`LICENSE`](LICENSE)).
