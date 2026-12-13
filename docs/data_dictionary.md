# Data and result definitions

All time, resource, payoff, policy and environmental values are normalized simulation quantities, not calibrated calendar time, currency or observed pollutant concentrations. Role order is M (managers), O (operators), R (residents). Boolean values encode only their explicitly stated computational criteria.

## Fixed input

`data/simulated_field_inputs.csv` (identical execution copy in `src/core/data/`) has240 synthetic rows and no identifier or observed personal record. Its SHA-256 is recorded in the core metadata.

| Field | Meaning | Used to calculate |
|---|---|---|
| role | M/O/R prescribed role | role frequencies ν and grouped averages |
| named_contacts_30d | illustrative integer contact count in nominal30-day period | mean role degree d |
| active_strategy | binary assigned action | role participation x |
| active_days_30d | simulated activity-day count | retained provenance; not a calibration input |
| policy_contacts_12m | simulated contact count | retained provenance; not an estimated coverage parameter |
| proenvironmental_actions_30d | simulated action count | retained provenance; **not** a direct measurement of A |

The frozen roster is itself the reproducible input. It need not be regenerated from a random seed to reproduce this paper; generating a new roster constitutes a different illustrative scenario. Ω follows prescribed random mixing. e0=.5 and all payoff/ecological coefficients are assumed. The unused columns remain available so the original input is preserved; their presence does not imply they enter the equations.

## Core model and state fields

- `M,O,R,e` and `final_*`: role shares and environmental state in[0,1]. `time` is normalized model time. `series` labels specified initial/shock scenarios.
- `Q_ref`: baseline full-cooperation output fixed across structures; `C`: capacity; `H`: utilization; `A`: normalized realized output. A and C need not be≤1 for every permissible structural counterfactual; the implementation enforces μC≤1.
- `low_margin`, `high_margin`: payoff differences at the designated low and high corners. `P_H_role` or `role_threshold`: signed maintenance threshold. `P_H`: maximum across roles. `binding_role`: its argmax. `raw_weakest`: argmin of unscaled margins, a different diagnostic.
- `state` in r_formation_slice/seed trials: high if all roles≥.9 and e≥.72; low if all roles≤.1 and e≤.5; mixed=unclassified after the declared finite-window extension. It is not a third-attractor label.
- `minimum_seed`: first successful grid point, not an analytically exact minimum.
- `critical_joint_shock`: greatest successful grid/refinement point under the main protocol; output is a lower approximation with resolution .075/32. `monotone`: success is nonincreasing over the tested grid, not a continuous proof.
- `recovery_time`: time from event at t=1 until entering the declared all-coordinate box and staying until the observation end. Inf/blank indicates no demonstrated return; it is not zero recovery time. The auxiliary core schema uses NaN with a recovered flag.
- `lower,upper,status` in directional_thresholds: successful/failing endpoints and bracket status. Figure A6 plots only the successful lower endpoint; the upper endpoint remains in this CSV. Widths describe search resolution, not integration-error bounds or confidence intervals. Missing upper means no tested failure, where stated; empty success is distinct from a zero threshold.
- `regime` in parameter_samples: classification of two designated corners only (bistable/high_corner_only/low_corner_only/neither_corner/inadmissible). It is not an attractor census.

## Appendix data

- `corner_stability_policy_intervals`: eight pure-role corners at the reported environmental branch, environmental root, largest real eigenvalue, strict numerical stability flag, weak role policy interval clipped to[0,1]. Boundary equality can be neutral.
- `payoff_components`: environmental marginal benefit, direct net term b+ψPr−c, their sum and signed role threshold. Negative direct terms are retained.
- `structural_scenarios`, `structural_corner_stability`, `structure_map`: deterministic prescribed input grids, not random samples. The extra-stable flag excludes000/111 but does not search all noncorner equilibria.
- `sensitivity_definitions`: form, safety_line,T,dt, successful lower/failing upper endpoint, sampled monotonicity and empty flag. Outcome is **cooperation-only** loss. `sensitivity_trials` retains each tested magnitude, minimum environment and terminal distance.
- Nonlinear V changes BOTH B V(e) F in payoffs and θ V(e)(1−μA) in the environmental equation; the target root is recomputed. This follows original R and cannot isolate only a valuation effect.

## Sobol data

`sobol_samples_N4096_s813.csv` and `_s1813.csv`: each45,056 rows in SALib interleaved design order. Retain that order; arbitrary shuffling invalidates analysis. The first nine fields contain actual inputs already scaled to their declared bounds. `P_H` is signed; `bistable` is both-corner stability at P=.8. `critical_joint_score` is the finite-window tolerance at P=.5, with explicit empty-success flags. `immediate_safety_bound` is eH−.5, not necessarily an attainable tolerance. `high_stable_P05` diagnoses whether the designated high target is locally stable at the resilience policy.

`sobol_indices_*`: qoi, parameter, base N, scramble seed, S1/ST estimates, bootstrap half-widths and interaction_gap=ST−S1. Finite-sample negative estimates or sums slightly above1 are not clipped. `sobol_final_summary` averages/min/max across scrambles, not confidence bounds. Raw index files contain the bootstrap intervals.

`sum_S1` and bootstrap limits in metric-definition diagnostics refer to signed threshold, max(0,P_H) or joint-shock score separately. Follow-up diagnostics reuse the same model runs. Prefixes N256…4096 are nested convergence checks, not independent replicates. All probabilities/fractions refer to the sampling design, not field prevalence.

## Network data

Each `results/robustness/graphs/family_N300_gj.npz` contains saved arrays identifying the realized edges, roles and graph summary. The corresponding diagnostics JSON gives graph properties. Family labels are construction treatments, not isolated causal clustering effects. Exact degrees12/8/4 hold within roles; clustering can alter components and assortativity.

`*_node.csv` and `network_node_all.csv`: one row per graph/case, with node-averaged and matched-role endpoint states, return/safety/high flags, maximum role error and environmental error. Graphs=12 per family,11 cases per graph,396 rows. A high flag checks all three **role means**, not every node. Every-node maintenance thresholds in the graph diagnostics are a different, stronger object. `*_trajectories.csv` contains matched node/role traces; these permit trajectory inspection beyond endpoint error.

## Tables and presentation

Conceptual Tables1–2 are generated from explicit wording in assemble.py. All numerical tables are built from fresh experiment CSVs. HTML versions are editable presentation aids, not alternate computations. CSV float precision supports reproduction; manuscript prose uses fewer decimals. Figure numbering and file lineage are enumerated in submission/evidence_manifest.csv. `schema_inventory.csv` lists actual files, row counts, column names and inferred types for the delivered run; this dictionary supplies their shared semantics.
