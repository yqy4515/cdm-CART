# Reproducibility and current verification

## Numerical experiment provenance

The archived full numerical run was executed on 10 October 2026 with Python 3.12.14 on macOS ARM64. `results/run_metadata.json` and `results/logs/` retain that run's actual scope and timings. It used Sobol base N=4096 (45,056 rows per scramble), seeds 813/1813, and 12 networks in each of three families (396 cases). These experiment CSVs are unchanged by the current presentation and manuscript revision.

The previous numerical/presentation revision was checked on 11 October 2026:

- A fresh execution of the complete `--quick` pipeline passed. It reruns all core experiments, both reduced Sobol scrambles, one network per family, appendix analyses, all 16 final figures, all 11 logical tables and release validation. It is not a full-size Sobol/network rerun. Its estimates are not included as paper results.
- All 27 freshly regenerated core CSVs matched the frozen reference with maximum absolute numerical difference 0.
- The existing full numerical dataset was separately rechecked against the regression targets: core maximum absolute difference 0; supporting results passed absolute/relative tolerance 1e-10. This checks preserved data, not a new full experiment execution.
- The definition-sensitivity half-step check gave maximum lower-endpoint difference 1.11e-16. Twelve core mathematical/numerical tests and seven original R-protocol tests passed.
- All 16 publication figures were redrawn through the current canonical source functions and matched the revised English manuscript pixel-for-pixel. Both PNG and PDF files are included.
- A figure contract check separately exercises canonical builders: A2 stability legend, Figure 6 A/B labels, A6 exactly eight successful lower-endpoint points and rounded labels, A8 dot legend, A9 scramble legend, and A10 marker meanings/graph-0 endpoint difference.

See `verification/current_release/` for scoped current records. A previous targeted reintegration of all 16 A6 endpoints is preserved as `verification/A6_endpoint_recheck.csv`: all eight lower endpoints succeed and all eight upper endpoints fail under the auxiliary protocol. `verification/A10_graph_trace.json` records the distinction between graph 0 and the across-graph maximum.

## Pre-submission review revision: 12 October 2026

The model equations, experiment protocols, assumed inputs and 91 full experiment CSV files are unchanged. The new synthetic walkthrough interprets existing results and does not add a new experiment or calibration. The English manuscript now cites 41 references; `captions.md` and `manuscript_snapshot.json` describe that V14 manuscript at the time of the 12 October checks.

All 16 English figures were freshly redrawn using this package's canonical exporters, and all match the current English manuscript pixel-for-pixel. Only Figures 2, 3 and 6 changed pixels: line styles in Figure 2, state colors in Figure 3A and minimum 8-point text for Figures 3 and 6 at 16-cm width. Scientific arrays and axis ranges remain unchanged. The bilingual manuscripts use matched arrays; Chinese assets are not included in this English submission repository.

The current figure-contract check passed. The existing full numerical CSVs passed regression at absolute/relative tolerance 1e-10 (core maximum absolute difference 0); the new definition-sensitivity half-step check again gave maximum lower-endpoint difference 1.11e-16. This is not a new full Sobol/network run. The complete quick pipeline record above remains dated 11 October; the full experiment record remains dated 10 October. Current scoped records are `verification/current_release/release_checks.json`, `review_figure_contracts.json` and `review_full_data_regression.log`.

## V15 editorial synchronization: 13 October 2026

V15 defines the four structural scenarios, distinguishes the Figure 2 manager-degree variant, and integrates the manuscript prose. The only changed Python source relative to the 12 October package is `src/assemble.py`: Table 2 now lists application information instead of repeated limitations. Its regenerated CSV/HTML match the revised manuscript. `docs/captions.md`, the manuscript snapshot and the scenario guide are synchronized.

All 91 experiment CSV files outside the submission assembly are byte-identical to the previous release. All 16 final English PNGs are unchanged and match the V15 manuscript's embedded images byte-for-byte. This editorial update does not rerun numerical experiments; the full-run and regression records above retain their original dates. `verification/current_release/v15_editorial_checks.json` records the current integrity and consistency checks.

## V18 reviewer-response revision: 27 November 2026

V18 accompanies the V20 manuscript prepared in response to external review. Model equations, experiment protocols, assumed inputs, seeds and all numerical experiment CSVs are unchanged; no new experiment is run. The manuscript revisions (conceptual mapping table, an explicit synthetic-inputs and scope-of-claims subsection, and more specific discussion) are prose changes that interpret existing results.

Two Python source files change: `src/core/make_figures.py` (full-word Capacity, Utilization and Action legend entries; 300 dpi export) and `src/publication/figure_clarity.py` (Figure A6 annotations rounded to three decimals: 1.000, 0.829 and 0.346). Figures 2 and A6 were redrawn from the frozen numerical outputs through `src/publication/export_figures.py`; the data-and-axes digests in the figure quality manifest are unchanged, confirming that scientific arrays and axis ranges were not altered. The other 14 PNG/PDF pairs remain byte-identical.

The archived full numerical run (10 October 2026) and all prior verification records remain valid and are not relabeled. Current scoped integrity and smoke-test records are stored under `verification/current_release/`.

## Repeat targeted checks

```bash
python verification/check_current_figures.py
python verification/check_figure_endpoints.py --out endpoints_rechecked.csv
python src/validate_release.py --out results
```

Use `python reproduce.py --out rerun` to regenerate full numerical experiments, rather than drawing from or validating archived outputs. No frozen regression result is read as input to experiment generation.

## Tolerances and meaning

Fixed inputs, seeds and dependencies are expected to agree within declared tolerances. Platform changes may alter rasterization or PDF metadata. Changed seeds can produce meaningful boundary differences; these are not guaranteed to be small. Numerical regression, time-step convergence, threshold-search resolution and statistical sampling uncertainty are separate checks.

Figure A6 displays exact successful lower endpoints with three-decimal annotations. Its full brackets remain in CSV at full precision. Their widths below 2.45e-5 are search resolution, not integration-error bounds or confidence intervals. Complete single-role withdrawal still fails. Figures 6 and A6 use different protocols, and neither should supply a threshold for the other.

The SHA-256 manifests check file integrity separately from scientific accuracy. Package manifests describe this current archive; original numerical-run timing records are not relabeled as a new full run.
