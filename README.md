# Participation and environmental resilience

Reproduction materials for **When participation does not secure environmental resilience: a conceptual diagnostic model of collective action in rural tourism**, prepared for the English manuscript targeting *Ecology and Society*. All model inputs are synthetic or explicitly assumed; no field observations are used.

The manuscript defines all structural scenarios in Section 2.4. See [structural scenario definitions](docs/structural_scenarios.md) for exact inputs and figure mappings. This V18 release accompanies the V20 manuscript: model equations and numerical experiments are unchanged, while the publication figures are redrawn at 300 dpi with journal-size typography. Figure 2 now spells out the Capacity, Utilization and Action legend entries, and Figure A6 annotations use three decimal places (1.000, 0.829 and 0.346). The changed source files are `src/core/make_figures.py` and `src/publication/figure_clarity.py`.

## Reproduce all experiments and figures

Use Python 3.12 in this repository root:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python verify_archive.py
python reproduce.py --out rerun
```

On Windows activate with `.venv\Scripts\activate`. The output directory must be empty. After installation, the workflow needs no network, R, Word or proprietary software. It regenerates all core and appendix experiments, both Sobol scrambles (base N=4096), 12 graphs in each of three families, **16 English figures and 11 logical tables**. The existing full numerical run took about 28 minutes on macOS ARM64; runtime varies by system.

Final PNG (300 ppi, 1890 pixels wide) and vector PDF figures appear under `rerun/submission/figures/`; CSV and HTML tables appear under `rerun/submission/tables/`. `evidence_manifest.csv` maps manuscript items to data and generators.

For a pipeline smoke test:

```bash
python reproduce.py --out rerun_quick --quick
```

Quick mode retains core experiments but uses Sobol N=256 and one network per family. It tests execution, not the paper's full sensitivity estimates or network replication.

To redraw the paper's figures directly from the included full numerical outputs:

```bash
python src/publication/export_figures.py --data results --out figures_redrawn
```

This drawing-only command is distinct from a fresh numerical reproduction. Both commands use the same canonical plotting functions; there is no alternate historical plotting source tree.

## Contents

| Path | Purpose |
|---|---|
| `data/` | Fixed 240-record synthetic input illustration |
| `src/core/` | Model equations, core experiments, original numerical protocols and tests |
| `src/appendices.py` | Structural and outcome-definition analyses, current appendix plots |
| `src/robustness/` | Sobol experiments, mechanism-matched node model and summary plots |
| `src/publication/` | Shared legends/annotations and journal-size English export |
| `src/assemble.py` | Manuscript numbering, tables and evidence map |
| `src/validate_release.py` | Numerical regression, coverage and step-size checks |
| `results/` | Full numerical outputs, network arrays, current final figures/tables and run records |
| `reference_results/` | Numerical regression targets, never experiment inputs |
| `verification/` | Targeted numerical/figure checks and current pipeline verification |
| `docs/` | Model equations, protocols, data dictionary, current captions and evidence coverage |

Model execution copies are checked for byte identity. The numerical assumptions, seeds and protocols are fixed. Reference fixtures retaining original R labels are current regression targets, not obsolete image-generation code. No historical drafts, alternate plotting implementations, superseded figures, Chinese assets, virtual environments or development caches are included.

## Interpretation of the figures

- Figure 2 uses distinct line styles. Common participation does not remove structural effects: the resident-hub curve remains lower.
- Figure 3A uses gray/yellow/blue for low/unclassified/high. Figures 3 and 6 have a minimum 8-point font at the intended 16-cm width; scaling them to 7.5 cm would require a new layout.

- Figure 6 has panels A (safe joint-loss lower endpoints) and B (recovery time). Its main protocol differs from Figure A6's auxiliary protocol.
- Figure A6 draws **one circle per direction**, at the successful lower endpoint. Labels round to three decimals; complete single-role withdrawal is unsuccessful even though the lower endpoint rounds to 1.000. Full lower/upper pairs remain in `results/core/results/directional_thresholds.csv`.
- A6 bracket widths below 2.45e-5 express threshold-search resolution, not integration-error bounds or confidence intervals. Equal directional estimates do not imply equal recovery paths.
- In A8, bars are two-scramble mean indices and black dots are individual total-order estimates. A9 solid/dashed lines denote seeds 813/1813.
- A10A compares the matched role-model system threshold with the maximum individual-node threshold. A10C uses graph 0 (endpoint gap 0.169); the across-graph maximum 0.255 comes from graph 1 and is reported in Table A9.

## Verification and numerical agreement

See `docs/reproducibility.md` for the precise scope and dates of numerical and presentation checks. Acceptance is based on specified numerical tolerances; rasterization and PDF metadata may vary by platform. New random seeds can change near-boundary outcomes substantially. None of these simulations is external empirical validation.

## Deposit

The extracted folder can be used as a GitHub repository root; it has not been published. A provisional MIT `LICENSE` is included, with the copyright holder recorded as "the Paper1 authors" pending confirmation by all authors; the authors should confirm the holder and add real citation details and any DOI before public deposit. No invented authors or DOI are supplied. The administrative manuscript submission files remain separate from this reproduction repository.
