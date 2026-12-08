# Direct-coupled architectures for magic-state factories

Code and data for the manuscript **"Direct-Coupled Architectures for Magic-State Factories"**
(S. Kook, Y. Kang, I. Sohn, and J. Heo), submitted to IEEE Transactions on Quantum Engineering.
DOI (all versions): [10.5281/zenodo.24066001](https://doi.org/10.5281/zenodo.24066001)

The code implements a patch-level layout model and a logical-error model of two-level (15-to-1) x (8-to-CCZ)
factories with three interfaces between the levels: Litinski's interface (L) and the direct-coupled factories
D1 (in-place consumption from the supplier output slot) and D2 (one buffer per supplier). Both direct-coupled factories
consume the supplied T states by adaptive X/Y readout. For each factory the code searches all distances and supplier
counts, validates the selected designs with a stochastic schedule, and contains the Stim circuits used for the noise
calibration and the merge-circuit checks.

## Model (as in the manuscript)
* **Area.** All three factories are counted as a sum of component areas: L with Litinski's formula generalized to
  n suppliers (Eq. (12)), D1 with Eq. (7), `Q_D1 = 2[n A_s + (3 dX2 + dZ2) dX2 + 2 dX2 W]`, and D2 with
  `Q_D2 = Q_D1 + 2 n dp2^2` (`qdirect` in `code/audit/search.py`).
* **Adaptive consumption.** An X error of the supplied T state becomes the Pauli error P with probability 1/2, so the
  direct-coupled factories use the effective probability `q_Z + q_X/2` (Eq. (11), `level2(..., adaptive=1)` in
  `code/audit/model.py`). A wrong merge outcome is kept as a fixed-sign rotation error.
* Reference conditions: p = 1e-3, output-error target 5.3e-11 (the GF value), R = 10 cycles.

## Requirements
Python 3.11+ with `numpy numba scipy mpmath matplotlib` for the resource model, and `stim sinter pymatching`
(PyMatching 2.4) for the Stim scripts:

    pip install -r requirements.txt

## Layout

| folder | contents |
|---|---|
| `code/run_all.sh` | regenerates all searches and validations (reference and Sec. V-B conditions) |
| `code/audit/` | logical-error model (`model.py`), scheduler (`timing.py`), distance search (`search.py`), stochastic validation (`validate_fronts.py`), scheduling policies, checks against Litinski's implementation, merge-circuit probes |
| `code/corrected_results/` | reference results (`front_*`, `validated_*`, `validated_front_*` for `lit` = p 1e-3, `q1_abs_d7`, `q5_abs_d7` = Stim noise anchors, `p4` = p 1e-4), calibration and merge-circuit results, scheduling policies |
| `code/sensitivity/` | results of the re-optimized conditions of Sec. V-B (`y_fault`, `y_fault_R20`, `y_fault_margin20`, `hook2`) |
| `code/analysis/` | tables and numbers of Sec. V derived from the validated fronts, reproducibility checks |
| `code/figures/` | scripts of Figs. 3-6 |
| `code/scripts/stim/` | Stim memory/stability experiments and merge-circuit construction |
| `code/verification/` | state-vector check of the adaptive X/Y rule |

## Manuscript items
Commands are run from `code/` unless noted.

| manuscript item | how to reproduce |
|---|---|
| all search results | `bash run_all.sh` (or `bash run_all.sh <case> ...`; cases are listed in the file) |
| Tables 1-3, Sec. V-A (areas, volumes, identical suppliers, interface share) | `python3 analysis/main_results.py corrected_results` |
| Sec. V-A, fixed qubit budget (5.7 / 8.6 / 10.3 CCZ per 1000 cycles at 32,000 qubits) | `python3 analysis/budget_packing.py corrected_results` |
| Sec. V-B and App. B, results per condition | `python3 analysis/sensitivity_summary.py` |
| Sec. V-C, two-level T factories | `python3 analysis/t_factory_interface.py` |
| Fig. 3 (layouts) | `python3 figures/fig_architectures.py fig_architectures.pdf` |
| Fig. 4 (boundary arrangement) | `python3 figures/fig_boundary.py fig_boundary.pdf` |
| Fig. 5 (sequence of one T state) | `python3 figures/fig_timeline.py fig_timeline.pdf` |
| Fig. 6 (qubits vs. output period) | `python3 figures/fig_fronts.py corrected_results fig_fronts.pdf` |
| App. A, distillation calculation and Litinski comparison | in `audit/`: `python3 checks.py`, `python3 precision_check.py` |
| App. B, noise anchors | `scripts/stim/timelike_rates.py`, `fit_timelike.py`, then `audit/calibrate.py` |
| App. B, scheduling policies | in `audit/`: `python3 schedule_sensitivity.py lit q1_abs_d7 q5_abs_d7 p4`, `python3 check_schedule_policies.py` |
| App. C, adaptive X/Y rule over all 4^8 branches | `python3 verification/verify_signed.py` |
| App. C, merge circuits | in `audit/`: `python3 geometry_probe.py 5 3 3 5` (likewise `7 5 5 7`, `5 5 3 5`) |
| App. C, reproducibility | `python3 analysis/scheduler_crosscheck.py audit`, `python3 analysis/search_completeness.py audit corrected_results 20000` |

Environment parameters of `search.py` (defaults give the reference model): `KY` (in-place Y-readout fault factor,
2.5 in Sec. V-B), `RREACT` (reaction time R), `TARGET` (output-error target), `HOOKH` (merge-ancilla height in units
of d_X2), `OUTDIR` (output folder; default `code/corrected_results`).

## Notes
* Figs. 1 and 2 are schematics without data and are not included.
* `audit/checks.py` compares the model with Litinski's published implementation
  (https://github.com/litinski/magicstates) and a legacy NumPy port, which are not redistributed here; its stored
  result is `corrected_results/checks.json`.
* All results are model estimates.

## License
MIT (see `LICENSE`).
