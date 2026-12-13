# Manuscript evidence coverage

The sole numbering authority is the current English manuscript. `results/submission/evidence_manifest.csv` provides exact paths. Some internal intermediate names retain old labels; do not use them as manuscript table numbers.

| Manuscript location | Items | Function |
|---|---|---|
| Methods 2.1 | Figure 1; Table 1 | Model relationships and notation |
| Methods 2.4 | Four structural scenarios and the separate Figure 2 variant | Actor composition, degree and figure mapping; see structural_scenarios.md |
| Results 3.1 | Figure 2 | Fixed-participation output and capacity/utilization |
| Results 3.2 | Figures 3–4 | Finite formation and role-threshold maintenance |
| Results 3.3 | Figures 5–6 | Safety, shocks and policy-dependent recovery |
| Discussion 4.2 | Table 2 | Conditional governance diagnosis |
| Appendix 1 | Figure A1; Tables A1–A2 | Parameters, derivations and endpoint checks |
| Appendix 2 | Figures A2–A6; Tables A3–A4 | Protocols, structure, trajectories, direction and the synthetic five-stage walkthrough |
| Appendix 3 | Figures A7–A9; Tables A5–A8 | LHS, coverage, outcome-definition and Sobol sensitivity |
| Appendix 4 | Figure A10; Table A9 | Mechanism-matched node/role comparison |

Equations (1)–(8) define the main dynamics and outcomes; (9)–(25) supply production and endpoint derivations; (26)–(27) define value extensions and sensitivity; (28)–(29) define the matched node comparison. See `model_equations.md` and `equation_number_map.json`.

Table A8 is one CSV displayed as three manuscript panels; Table A9 is one CSV displayed as two panels. Thus 11 logical tables correspond to 14 physical Word tables. Final PNGs use 16 cm width at 300 ppi and have PDF companions. Figures retain their verified scientific arrays and axis ranges.

No synthetic-data example or numerical regression is presented as external empirical validation. The manuscript and archived results explicitly retain the node-boundary exception.

The walkthrough in Appendix 2.3 uses the existing `core/results/synthetic_case.csv`, not an additional empirical dataset. Initial formation is evaluated from the mapped roster state; the separate shock starts from the exact high equilibrium. Recovery of 25.3 uses the auxiliary protocol and is not substituted for the main Figure 6 response.
