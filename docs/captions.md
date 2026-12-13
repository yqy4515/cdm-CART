# Current manuscript captions

Figure 1. Feedbacks among role participation, relational environmental output, environmental condition and payoff-dependent adjustment. Structure and resources govern output conversion; P enters role incentives through the specified coverage rule.

Table 1. Notation and interpretation

Figure 2. Participation and relational output. Role shares remain (0.05,0.25,0.70), with M/O/R degrees (12,8,4) at baseline, (8,8,4) for Manager degree 8 and (4,8,12) for Resident hubs. A: output along a common-participation scan; line styles distinguish the nearly overlapping baseline/manager variant and the lower resident-hub curve. B: capacity C, utilization H and action A at participation (.2,.5,.5). Resources and Qref remain fixed.

Figure 3. Coordination formation. A: 31×31 initial-condition slice, classified at 180 and rerun from the original initial state to 900 if unclassified. B: neighboring trajectories to 300; participation is the unweighted role mean. C: first successful point of 33-point seed scans; repair=.55 of the eL to eH gap. Unclassified points do not establish an extra attractor. Panel A uses gray for low, yellow for unclassified and blue for high.

Figure 4. Role-specific maintenance thresholds against equal-share weight κ. The dashed upper envelope is max PH, a; the vertical line marks baseline κ=.35. Thresholds are signed; strict role maintenance requires P above the envelope and environmental stability.

Figure 5. Finite shocks at t=1 from the exact high equilibrium, plotted through 120. Moderate losses are (0.22,.12), severe (.80,.40), with the first number applied to every role. A: unweighted role participation; B: environment, with safety line 0.5. Recovery uses all coordinates and tolerance 0.03.

Figure 6. Policy response for Baseline, Equal degree and Resident hubs, defined in Section 2.4, across 13 policy values. Equal degree uses shares (.40,.25,.35) and degrees (8,8,8); Resident hubs uses baseline shares and degrees (4,8,12). A: critical joint-loss successful lower endpoints, T=180, dt=0.5, grid spacing 0.075 and five refinements, terminal tolerance 0.05 and safety 0.5. B: recovery after (.20,.12), dt=0.25, tolerance 0.03; crosses indicate non-return within the window. Steps connect tested policy values.

Table 2. Stage-specific governance diagnosis

Table A1. Baseline parameters

Figure A1. A: corner stability; B: signed payoff decomposition; C: weak role-incentive policy intervals. Negative direct net benefits remain below zero. Equality endpoints may be nonhyperbolic; interval feasibility alone is not strict asymptotic stability. Panel A: blue is locally asymptotically stable and gray is unstable. In panel C, open circles mark weak-incentive interval endpoints; gray crosses mean that no policy interval is feasible and their horizontal position is only a display convention. The dotted line marks P=0.8. Corner codes list M, O and R in that order (0 inactive; 1 active).

Table A2. Baseline endpoint diagnostics

Table A3. Experiment protocols

Figure A2. Four structural configurations defined in Section 2.4. In M/O/R order, Baseline has shares (.05,.25,.70) and degrees (12,8,4); Managers 40% has shares (.40,.25,.35) and degrees (12,8,4); Equal degree has shares (.40,.25,.35) and degrees (8,8,8); Resident hubs has baseline shares and degrees (4,8,12). A: local corner stability at P=0.8. Blue denotes local asymptotic stability and light gray instability; corner codes follow M/O/R (0 inactive, 1 active). B: raw high-state margins, with colors and patterns identifying roles. Policy constraints are assessed through normalized thresholds in Figure A3.

Figure A3. 30×30 manager-share/degree domain. A: existence of additional stable role corners; B: smallest raw high-state margin; C: largest role policy threshold. νO=.25, dO=8, dR=4. B and C disagree at 150 of 900 designed points.

Figure A4. Role and environmental formation paths behind Figure 3B; identical initial states and T=300. Separating M/O/R reveals the adjustment hidden in their mean. A: low-side initial condition; B: high-side initial condition.

Figure A5. Role and environmental shock paths underlying Figure 5, with the same event at t=1 and horizon 120. Non-return is a finite-window observation. A: moderate shock; B: severe shock.

Figure A6. Directional critical-loss estimates under the auxiliary protocol T=1000, dt=0.1, return tolerance 0.02 and minimum dwell time 20, with P=0.8 and environmental safety line 0.5. Each circle plots the successful lower endpoint of the numerical threshold search; labels are rounded to three decimal places. Full-precision successful lower and failing upper endpoints are retained in directional_thresholds.csv. The largest bracket width is less than 2.45×10⁻⁵; this describes threshold-search resolution, not an integration-error bound or a confidence interval. At complete single-role loss (magnitude 1), the zero-participation boundary is absorbing and return fails. Equal estimates across directions do not imply equal recovery paths.

Table A4. Synthetic input illustration

Table A5. Latin hypercube endpoint classification

Table A6. Coverage alternatives

Figure A7. Sensitivity of critical common participation loss to safety line and time window (A), and to V(e) (B). The nonlinear forms replace V in both valuation and environmental pressure, and equilibrium targets are recomputed. The outcome is cooperation-only loss, not joint loss.

Table A7. Safety, time and value-function sensitivity

Figure A8. Variance-based Sobol indices for signed maintenance threshold, both-corner stability and joint-shock tolerance. Bars average two independent scrambles; black dots show separate total-order estimates. Each scramble has base N=4096 and 45,056 evaluations. Detailed bootstrap intervals are in raw index CSVs. A: signed maintenance threshold; B: both-corner stability; C: safe joint-shock tolerance.

Figure A9. Convergence for the four largest final total-order effects per outcome. Solid and dashed curves denote seeds 813 and 1813; a parameter keeps the same color across scrambles. Nested sample sizes are not independent replicates. Panels A–C use the same outcomes as Figure A8.

Table A8. Sobol sensitivity estimates across two scrambles: PH

Table A8. Sobol sensitivity estimates across two scrambles: Both corners stable

Table A8. Sobol sensitivity estimates across two scrambles: Safe joint-shock tolerance

Figure A10. Mechanism-matched node comparison, with 12 graphs per family and 300 nodes per graph. A: role-model system maintenance thresholds (circles) and maximum individual-node thresholds (crosses). B: across-graph mean of maximum endpoint role error in maintenance. C: all role trajectories for the prespecified assortative graph 0 near the formation boundary; its maximum endpoint role difference at time 300 is 0.169. The across-graph maximum, 0.255, occurs on graph 1 and is reported in Table A9.

Table A9. Matched node and role model comparisons: a. Classification and return

Table A9. Matched node and role model comparisons: b. Safety and errors
