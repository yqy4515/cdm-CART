# Structural scenarios and coverage rules

Vectors follow managers (M), operators (O), residents (R). Role shares are population fractions; degrees are task contacts per actor. Resources remain (1,1,1), and the baseline output reference remains fixed. The random mixing matrix is recomputed from each scenario's shares and degrees using `mixing_random`.

| Scenario | Role shares M/O/R | Degrees M/O/R | Comparison purpose |
|---|---|---|---|
| Baseline | (0.05, 0.25, 0.70) | (12, 8, 4) | Few, individually well-connected managers |
| Managers 40% | (0.40, 0.25, 0.35) | (12, 8, 4) | Actor composition relative to Baseline |
| Equal degree | (0.40, 0.25, 0.35) | (8, 8, 8) | Equal contacts per actor at the Managers 40% composition |
| Resident hubs | (0.05, 0.25, 0.70) | (4, 8, 12) | Residents are the most connected role per actor |

“Resident hubs” is a role-level configuration with homogeneous degree within each role; it does not introduce a few exceptional individual hubs. “Equal degree” changes both shares and degrees relative to Baseline, so that contrast is a configuration comparison, not an isolated degree effect.

- Figure A2: all four scenarios at P=0.8 (`src/appendices.py`).
- Figure 6: Baseline, Equal degree, Resident hubs (`src/core/r_figure_protocol.py`).
- Figure 2: fixed baseline shares for all curves; Baseline, Resident hubs, and the separate Manager degree 8 variant (8,8,4) (`src/core/run_all.py`). This variant is not Equal degree.

Manuscript Section 2.4 defines these configurations; Appendix 2.1 and relevant captions provide the mapping. Scientific inputs and output files remain unchanged in V18; only figure presentation (legend wording, annotation precision and 300 dpi export) is revised.

## Distinct coverage alternatives in Table A6

Coverage weights follow M/O/R: manager-mediated (1,0,0), equal (1/3,1/3,1/3), resident-led (0,0.3,0.7), and operator-led (0,0.7,0.3). These change the coverage rule, not the structural scenarios above. The normalized rules share endpoint coverage but can differ along a transient path.
