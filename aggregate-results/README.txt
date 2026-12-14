Which effects should be shared across a survival landmark?
Aggregate results v1.0.0 | Xiaoxin Wu, Huadong Liang, Lianzhi Liu, Jie Lin
Code: https://github.com/wusmall1994-create/survival-landmark-sharing/tree/v1.0.0

Selected performance summaries and simulation results. No patient-level records. Registry access: https://seer.cancer.gov/data/access.html
CSV files are UTF-8. Brier scores and differences are unscaled. Positive gains favor the second estimator. MCSE denotes Monte Carlo standard error.
internal: Table 3. Landmark in years. U unpenalized, R ridge. CITL denotes calibration in the large.
intervals: Table 4. Paired bootstrap intervals.
temporal: Table 5, year 3, full and omitted year models.
design_contrasts: Table 6 and Tables S18-S19. R is repetition count.
boundary: Table 7. Registry Brier scores and simulation excess loss. Dashes indicate inapplicable MCSE.
coverage: Table S20, registry-sized coverage experiment.
age and boundary_components: Tables S22-S25, age and boundary simulations.
year_cap: Table S26. Fcap and Lcap fix prediction year at 2014.
factorial: Figure 7 and Tables S27-S28. A, S and AS denote age, stage or both. t is change month. magnitude is the coefficient decrease. events is the target and deaths is the realized mean. freq1 to freq8 follow F0, A, HS, AHS, All, P2, P20, P200. Select chooses among the first five, Tune among the final three. fullSE refers to F0 minus All.
