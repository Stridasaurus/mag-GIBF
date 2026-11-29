# mag-GIBF

Ongoing undergraduate research on **generalized inverse beamforming** as a way to image
ionospheric currents from a ground magnetometer array. The source model is a spherical
elementary current system (SECS). The beamforming method is the one introduced for
aeroacoustic arrays by Suzuki (2011). The viability test asks what that method does
when the physics supplies no propagation phase. The pre-registered comparison has been
run. The decision memo and a methods paper are still ahead.

This repository is the public record of that test: the pre-registered design, the code,
the sealed numerical results, and the decision log. The paper's text is written outside
this repository and is kept out of it.

The numbers below are the repository's own recorded outcomes. The decision memo has not
been written. Where a rule was applied by machine and the interpretation was left open,
this page says so.

## Credit

Strider Settgast planned and led the research and did most of the implementation.
Shane Gilbertie assisted: he collected references, helped identify bottlenecks, and
carried out one or two implementation steps Strider assigned with explicit
instructions, including the Card A Tier 2 run recorded in
[`ROADMAP.md`](ROADMAP.md) §8 (2026-07-12); the contribution that most affected the
method was his being first to point out Fukushima's theorem, that the curl-free
current and its field-aligned current produce no magnetic field on the ground
(Fukushima 1976; Amm 1997).

- **Dr. Paul Martin** — research advisor.
- The ground-field kernel is the [`secsy`](https://github.com/klaundal/secsy) library
  (Karl Laundal and coauthors), pinned as a submodule at commit `6f699cb`
  ([`results/V_kernel_validation/manifest.json`](results/V_kernel_validation/manifest.json)).
  That repository's `CITATION.cff` is the citation its authors request; the software
  DOI recorded there is `10.5281/zenodo.5962562`. Validation Gate V exists so a drift
  in that library is caught.

## Status

Active, and not finished. As of the latest entry in [`ROADMAP.md`](ROADMAP.md) §8
(2026-10-18) and the frontier statement in §9:

- The pre-registered synthetic experiments have been run. The confirmatory comparison
  and the phantom-phase / jitter runs are sealed
  ([`seal/SEAL.md`](seal/SEAL.md), tag `sealed-2026-10-12`). A later completion of
  cells that the design had already named is sealed separately
  ([`seal/SEAL_2.md`](seal/SEAL_2.md)) and **adjudicates nothing**.
- What the roadmap still requires is a decision memo under the pre-registered rules,
  and the paper. No rerun of the confirmatory seed is indicated.
- This phase inverts synthetic sources. IMAGE and SuperMAG name the class of array the
  test is built for. One descriptive geometry check uses published IMAGE station
  coordinates and sits outside the adjudication.

[`ROADMAP.md`](ROADMAP.md) is the canonical log. If this page and the roadmap disagree,
the roadmap wins. The opening status banner inside the roadmap (the block quoted at the
top of the file) still describes an earlier frontier; §8 and §9 are the current record.

## The question

A ground magnetometer measures the magnetic field of currents flowing in the
ionosphere. In this model the current sheet sits 110 km above the ground, the
`secsy` default ([`viability-test/transfer.py`](viability-test/transfer.py)). With an
array, those measurements can be inverted for a map of the current. SECS is a
standard basis for that map: a grid of elementary current systems on a spherical
shell. Each element is either divergence-free (the current closes inside the sheet)
or curl-free (it closes through a field-aligned current).

At the frequencies of ultra-low-frequency waves — roughly a millihertz to about 1 Hz,
on arrays a few hundred to a few thousand kilometres across — the field at the ground
is quasi-static. Light crosses the array in milliseconds, while the signal period is
seconds to minutes, so the coupling from a current element to a magnetometer is a real
geometric number. There is no propagating-wave phase of the kind an acoustic array uses.

Two consequences are fixed before any experiment:

1. **The transfer matrix is real.** Call it `A`, with ground field `B = A s`. No factor
   of `exp(ikr)` is applied. The only place a complex phase is inserted into `A` is a
   deliberate ablation (experiment B4), used to measure what that missing acoustic
   ingredient would have bought.
2. **A ground inversion uses the divergence-free elements only.** For radial
   field-aligned currents — which the curl-free SECS element has by construction — the
   curl-free current and its field-aligned current produce exactly zero magnetic field
   on the ground, for any conductance distribution (Fukushima 1976; Amm 1997). Curl-free
   columns are omitted by that theorem. Validation Gate V checks that the code
   implements the theorem. Gate V passed on 2026-07-07
   ([`results/V_kernel_validation/gateV_summary.json`](results/V_kernel_validation/gateV_summary.json)).
   That pass is a calibration of the kernel, recorded as such.

Generalized inverse beamforming decomposes the array's cross-spectral matrix into
eigenmodes and inverts each mode on its own, with a sparse prior, then stacks the
images. In aeroacoustics, propagation phase is part of why that per-mode step helps.
This project asks two questions that the acoustic setting does not answer. Both had
their decision rules written down before the results existed.

**Question 1 — does the phase survive?** A field-line resonance is a standing wave on a
closed geomagnetic field line whose frequency depends on latitude (Southwood 1974;
Chen and Hasegawa 1974). Neighbouring elementary sources then oscillate with a relative
phase `φ`. With a real `A`, the cross-spectral matrix carries usable imaginary structure
only when that phase is away from 0° and 180°, and the structure is largest near 90°.
The question is whether a realistic resonance actually produces such a phase, and
whether ionospheric spatial integration leaves it intact in the matrix measured on the
ground. That hypothesis is called H-A. It sets the physical regime of Question 2. It
does not, by itself, decide whether per-mode inversion is worth using.

**Question 2 — does per-mode inversion earn its keep?** Give two inversions the same
eigenmodes and the same real divergence-free `A`. One inverts each mode independently
(GIBF). The other inverts the modes jointly, with a prior that the sources share a
common support (a multiple-measurement-vector L1 method, MMV-L1, in the log). On a
clean synthetic pair the shared-support prior is the correct description of the sources,
so a joint inversion is the structurally favoured method. The pre-registered win for
GIBF requires a lower localization error, by the margin in the rule below.

## How the comparison is made

The experiments are synthetic. Known current sources are planted, the ground field is
computed with the pinned SECS kernel ([`viability-test/transfer.py`](viability-test/transfer.py)),
and the cross-spectral matrix is built from **complex frequency-bin snapshots**. A
snapshot here is one complex Fourier amplitude per magnetometer channel. The pipeline
uses those phasors because a matrix built from raw real time samples would have real
eigenvectors, and the phase under test would be gone. Each eigenmode is weighted by its eigenvalue,
`v = √λ · u` (Suzuki 2011, equation 3). Both methods see that same weighted set of modes.

The array in the head-to-head test is a 5×5 grid of three-component magnetometers
(25 stations, 75 channels), centred at 70°N. The SECS grid underneath is refined so
that one grid cell is 63.5 km. The confirmatory source separation is `d = 2` cells,
which is 127 km ([`viability-test/SPEC_experiment_B.md`](viability-test/SPEC_experiment_B.md)
§S.10 and §S.12). Adjudication quantities stay in grid cells, which is the unit the
rules were written in.

Two summaries are used:

- **Mean localization error** `Δr̄`, in grid cells. Lower is better. The reported gap is
  GIBF minus MMV, so a negative gap would favour GIBF. At `d = 2` this mean mostly
  tracks how often a method misses: the specification records a charge of about 17.9
  cells for a miss against about 0.15 cells of error once a source is found
  ([`viability-test/SPEC_experiment_B.md`](viability-test/SPEC_experiment_B.md) §S.14).
- **Separation success** `P_sep`: the fraction of trials in which both planted sources
  appear as distinct peaks, each within one grid cell of a true source. `d_min` is the
  smallest separation on the grid `{1, 2, 3, 5, 8}` at which `P_sep` is at least 0.8.

The win rule, fixed before the run: GIBF wins if its mean error is at least 20% lower,
or if it resolves a separation at least one grid cell smaller, with non-overlapping
95% confidence intervals, at both pre-registered signal-to-noise ratios (5 dB and
10 dB), at relative phase `φ = 90°`. The loss rule is the same comparison with the
direction reversed, at the null phases `φ = 0°` and `φ = 180°`. A third rule (B6a)
asks whether GIBF pulls ahead when the number of modes fed to the solver is estimated
rather than given — the cell in which the shared-support prior is no longer exactly
right. A cell is marked regularization-fragile, and cannot carry a verdict, if the
signed gap reverses inside the pre-registered regularization band and the reversing
point's confidence interval excludes zero.

The confirmatory run used 10,000 trials per cell. Moving from an earlier 1,635-trial
estimate to 10,000 did not change the 20% rule. The specification records that this
rule does not provide 80% power at a true effect of exactly 20% (near 50% per
signal-to-noise ratio, and near 25% at both ratios together). A measured operating
characteristic from the later, non-adjudicating completion is in
[`results/reports/table_rule_power.csv`](results/reports/table_rule_power.csv).

## What the record shows

### The resonance phase does reach the ground

Card A Tier 2 (2026-07-12, executed by Shane Gilbertie; artifacts in
[`results/A_flr_coherence/`](results/A_flr_coherence/)) adjudicated H-A under the
pre-registered aggregation rule.

**H-A holds.** On the realistic grid, 80 of 81 cells have a ground-level residual
eigenvector complexity `κ_ground` of at least 0.30, and the co-primary statistic
(the imaginary fraction of the cross-spectral matrix) concurs at the same cell. The
holds threshold was 0.30; the fail threshold was below 0.10. Across the whole grid,
`κ_ground` spans 0.389 to 0.681, so every cell clears 0.30 on that statistic alone.
`κ_ground` is the imaginary content left in the leading eigenvector of the ground
cross-spectral matrix after an arbitrary overall phase is removed. It is large when
the relative phase is exploitable and near zero when the matrix is real up to that
overall phase.

The one cell that does not concur (a narrow resonance, low coherence, wide station
spacing — the geometry Tier 1 had already placed nearest a 180° null) is **marginal**:
`κ_ground` is 0.4287, still inside the holds band, while the co-primary at that same
placement is 0.3349, below its holds threshold of 0.394. The fail arm of the rule
never engaged.

The same entry reports the washout check. Ionospheric spatial integration does not
systematically remove the phase. The source-minus-ground gap in `κ` runs from −0.317
to +0.206 and is negative in most cells, so the ground value is the larger one in
those cells. The recorded account is that the real kernel's distance weighting
concentrates the resonance relative to a source matrix diluted by incoherent
background. Neither failure mode in the design (the resonance itself producing no
phase, or the ground integration washing a real phase out) occurred.

A descriptive repeat on the published coordinates of the IMAGE Finnish meridional
chain gave a maximum `κ_ground` of 0.689. That row was never part of the adjudication.
The calibration curves that fixed the thresholds, before this run, are in
[`results/A_flr_coherence/fig_calibration_curves.png`](results/A_flr_coherence/fig_calibration_curves.png).
Full cell-by-cell numbers are the 2026-07-12 entry in [`ROADMAP.md`](ROADMAP.md) §8.

### Per-mode inversion did not win the pre-registered comparison

The powered Experiment B run at `d = 2` was executed on 2026-10-11/12 (10,000 trials
per cell, 39 cells, master seed 2250821694, runner commit `b235a16`) and the
pre-registered rules were applied in a separate step. The log labels that step a
machine record and states that the interpretation is Strider's. The outcome map is
not assigned on this page.

Artifacts: [`results/B_viability/powered_d2/adjudication.json`](results/B_viability/powered_d2/adjudication.json),
[`results/B_viability/powered_d2/summary.csv`](results/B_viability/powered_d2/summary.csv),
[`results/B_viability/powered_d2/manifest.json`](results/B_viability/powered_d2/manifest.json).
Means below are the rounded values in the 2026-10-12 roadmap entry; the JSON has full
precision. Brackets are 95% confidence intervals. `Δr̄` is in grid cells.

| Rule | Recorded result |
|---|---|
| **Win** at `φ = 90°`, 5 dB and 10 dB | **Not met.** At 5 dB, GIBF `Δr̄` is 6.736 [6.572, 6.899] and MMV-L1 is 3.365 [3.232, 3.503]. At 10 dB, GIBF is 6.518 [6.356, 6.689] and MMV-L1 is 1.279 [1.192, 1.372]. Smallest resolved separation: 3 cells (GIBF) and 2 cells (MMV-L1), at both ratios. The joint inversion has the lower error and the finer resolved separation at the phase where complex structure is largest. |
| **Loss** at `φ = 180°` | **Met**, at both ratios, on both the error arm and the separation arm. At 5 dB, MMV-L1 is 0.678 [0.674, 0.683] and GIBF is 0.945 [0.934, 0.958], with resolved separations 1 cell and 2 cells. At 10 dB, MMV-L1 is 0.665 [0.661, 0.670] and GIBF is 1.250 [1.199, 1.301], with the same separations. |
| **Loss** at `φ = 0°` | **Not met.** Both methods sit near the miss floor, with `Δr̄` about 18.4 cells at both ratios. The relative effect is under 20%. The 5 dB cell is also regularization-fragile. |
| **B6a** (estimated mode count, `φ = 90°`, 5 dB, `d = 2`) | **Not met.** GIBF `Δr̄` is 6.532 [6.367, 6.698] and MMV-L1 is 5.457 [5.300, 5.620]. MMV-L1 is 16.5% lower, short of the 20% line. The cell is regularization-fragile. |

Read as the rules define it: at the confirmatory phase-offset cells, independent
per-mode inversion did not beat a joint inversion of the same modes, and at the
out-of-phase null the joint inversion met the mirrored loss rule. The in-phase null
does not separate the methods. The misspecification cell, which was the comparison
with a principled reason to expect a per-mode advantage, also did not meet its rule.

The roadmap entry says it does not interpret the outcome map (worth keeping per-mode
inversion, keeping it only in some regimes, or dropping it). That call is the decision
memo. A four-part kill clause in the roadmap — the condition for dropping per-mode
inversion from any later pipeline — is tabulated as facts in
[`results/reports/kill_clause_evidence.md`](results/reports/kill_clause_evidence.md).
That file states that the reading is Strider's. The clause has not been called in
this repository.

Two further runs on 2026-10-12 are descriptive. They do not enter the decision.
B4 inserts a fictitious propagation phase into `A` and reruns GIBF only. The literal
15 mHz, light-speed phase across this array is about `4×10⁻⁵` of a wavelength and is
indistinguishable from the real kernel, which is the quasi-static regime made
numerical. Inserting one or more full wavelengths across the array does change GIBF's
separation success; the log claims no mechanism for the one-wavelength case, and B4
never ran MMV-L1. B6b jitters the source support inside the analysis window. The
scorecard against expectations written before those data is the 2026-10-12 entry in
[`ROADMAP.md`](ROADMAP.md) §8. Artifacts:
[`results/B_viability/b4_b6b/manifest.json`](results/B_viability/b4_b6b/manifest.json).

On 2026-10-18 a completion run filled the rest of the pre-registered grid at the same
trial count (145 further phase/signal-to-noise cells, coherence endpoints, and the
incoherent and mode-count surveys at full size). The expectations for that run were
fixed before the data. Which of them held is the scorecard in the 2026-10-18 entry of
[`ROADMAP.md`](ROADMAP.md) §8. **That scorecard adjudicates nothing, and it does not
change the table above.** The decision figure below mixes both layers and marks which
points are which.

## Figures and tables

All of these files are in the repository. Filled markers on the decision figure are
the sealed confirmatory cells. Open markers are the 2026-10-18 completion and were
not used in the adjudication.

| File | What it is |
|---|---|
| [`results/reports/fig_i_decision_phi.png`](results/reports/fig_i_decision_phi.png) | Signed GIBF−MMV localization gap, and `P_sep`, against inter-source phase at `d = 2`. The Experiment B decision figure. Data: [`fig_i_decision_phi.csv`](results/reports/fig_i_decision_phi.csv). |
| [`results/reports/fig_i_b1_floor.png`](results/reports/fig_i_b1_floor.png) | Incoherent-source floor from the completion run. It does not adjudicate the comparison. |
| [`results/reports/fig_ii_b4_phantom_phase.png`](results/reports/fig_ii_b4_phantom_phase.png) | GIBF separation success against inserted propagation phase (B4). Descriptive. |
| [`results/reports/fig_iii_b6_panel.png`](results/reports/fig_iii_b6_panel.png) | Estimated mode count at the B6a cell, and the B6b support-jitter panel. |
| [`results/reports/fig_iv_regularization.png`](results/reports/fig_iv_regularization.png) | Signed gap across the regularization band at `φ = 0°`, 90°, and 180°. |
| [`results/reports/fig_v_b3_khat.png`](results/reports/fig_v_b3_khat.png) | Mode-count error rates (AIC and MDL) from the completion run. Not adjudicated. |
| [`results/reports/kill_clause_evidence.md`](results/reports/kill_clause_evidence.md) | Facts bearing on the four-part kill clause. The file does not say whether the clause is met. |
| [`results/A_flr_coherence/fig_calibration_curves.png`](results/A_flr_coherence/fig_calibration_curves.png) | Tier 1 calibration of `κ` and the imaginary fraction against `φ`, from which the thresholds were pinned. |
| [`results/A_flr_coherence/fig_phi_vs_spacing.png`](results/A_flr_coherence/fig_phi_vs_spacing.png) | Field-line-resonance phase between two elementary sources against their spacing. |
| [`results/A_flr_coherence/fig_tier2_kappa_surface.png`](results/A_flr_coherence/fig_tier2_kappa_surface.png) | Tier 2 ground and source `κ` across resonance width, coherence, and spacing. |
| [`results/A_flr_coherence/fig_tier2_coprimary_surface.png`](results/A_flr_coherence/fig_tier2_coprimary_surface.png) | Tier 2 co-primary statistic on the same grid. |
| [`results/A_flr_coherence/fig_tier2_placement_variants.png`](results/A_flr_coherence/fig_tier2_placement_variants.png) | Placement sweep at the Tier 2 cell with the highest `κ_ground`. |

Underlying arrays for the report figures are the CSV files beside the PNGs. The
adjudication itself is
[`results/B_viability/powered_d2/adjudication.json`](results/B_viability/powered_d2/adjudication.json).

## Working in this repository

The rest of this file is for someone reproducing or extending the test. The science
above is the whole of the public result summary.

### Reading order

1. This README.
2. [`BUILD_BRIEF.md`](BUILD_BRIEF.md) — the two invariants, the Gate V / `transfer.py`
   contract, and the audit pins. It replaces
   [`docs/archive/GIBF_viability_BUILD_BRIEF.md`](docs/archive/GIBF_viability_BUILD_BRIEF.md),
   which is kept as history and uses the pre-2026-07-01 names.
3. [`ROADMAP.md`](ROADMAP.md) — canonical state, decision tree, and append-only log.
4. [`EXPERIMENT_CARD_A.md`](EXPERIMENT_CARD_A.md) and
   [`viability-test/SPEC_experiment_B.md`](viability-test/SPEC_experiment_B.md) — the
   frozen experiment designs.

[`handoff.md`](handoff.md) is the historical Experiment B kickoff assignment. It is
not a live task.

### Names changed on 2026-07-01

Notes dated before then use the old names. The full map is [`ROADMAP.md`](ROADMAP.md) §0.

| Old name | Current name |
|---|---|
| Card C / Experiment C (field-line-resonance source coherence) | **Card A / Experiment A** |
| Card A / Experiment A (curl-free / divergence-free identifiability) | **Validation Gate V** |
| Decision node D1 | retired |
| Card B5 | retired |
| — | Card B6 added |

### Layout

| Path | What it is |
|---|---|
| [`ROADMAP.md`](ROADMAP.md) | Canonical research state, decision tree, glossary, experiment log |
| [`BUILD_BRIEF.md`](BUILD_BRIEF.md) | Onboarding brief (written 2026-07-12; state section refreshed 2026-10-12) |
| [`EXPERIMENT_CARD_A.md`](EXPERIMENT_CARD_A.md) | Frozen Card A design |
| [`viability-test/SPEC_experiment_B.md`](viability-test/SPEC_experiment_B.md) | Frozen Experiment B design |
| [`viability-test/`](viability-test/) | Validation and experiment code |
| [`results/`](results/) | Committed outputs of those scripts. Sealed, except [`results/post_hoc/`](results/post_hoc/), which is labelled post hoc and does not alter a sealed verdict |
| [`seal/`](seal/) | Provenance seals for the pre-registered results |
| [`tests/`](tests/) | Pytest gate. [`pytest.ini`](pytest.ini) restricts collection to `tests/` |
| [`secsy/`](secsy/), [`mhd-ibf-reconstruction/`](mhd-ibf-reconstruction/), [`magnetometer-time-series-simulator/`](magnetometer-time-series-simulator/) | Git submodules. Only `secsy` is load-bearing. The other two are scaffolding |
| [`docs/archive/GIBF_viability_BUILD_BRIEF.md`](docs/archive/GIBF_viability_BUILD_BRIEF.md) | Archived June 2026 brief. History only |
| [`legacy_mhd_notebook.ipynb`](legacy_mhd_notebook.ipynb) | Legacy notebook from before the restructure |
| [`handoff.md`](handoff.md) | Historical assignment. Superseded |

### Environment

```bash
git clone --recurse-submodules https://github.com/Stridasaurus/mag-GIBF.git
cd mag-GIBF
git submodule update --init --recursive   # if the clone omitted submodules

conda create -n mhd-env python=3.11 numpy scipy matplotlib pytest -y
conda activate mhd-env
pip install -e ./secsy
```

The environment name `mhd-env` is what [`.envrc`](.envrc) expects. With `direnv`,
`direnv allow` once activates it. The file is written for macOS and Windows paths.

### Checks

Both commands are deterministic. Gate V should print `GATE V: PASS`. A mismatch
against the committed artifacts in [`results/`](results/) is a failed reproduction.
The installed `secsy` revision needs to be the SHA in
[`results/V_kernel_validation/manifest.json`](results/V_kernel_validation/manifest.json).

```bash
conda run -n mhd-env python -m pytest -q
conda run -n mhd-env python viability-test/gateV_kernel_validation.py
```

`pytest.ini` keeps collection inside `tests/`. Without it, a bare `pytest` also
collects the `secsy` submodule's own scripts, which import `lompe` and are not part
of this project. A previous version of this page quoted a 12-test run. The suite has
grown since then; the command above is the check, and this page does not quote a
count.
