Result tables (folder tables) and supplementary figures (folder supplementary_figures)

Models: XGB = XGBoost. Source codes: 0 = Malaysia, 1 = Ecuador. File codes are fixed and do not follow the table numbers of the article. Empty cells or NA: not defined.

T3 performance; T5 SHAP importance; T6 leave-one-source-out; T7 tests against the source-only baseline; T8 permutation tests (null: free, shift, free_c = free with both classes in every fold, block); T9 simulation, including excluded attempts, Wilson intervals, and rates per attempt; T10 published databases; TA1 tuning.
S0-S14 folds, predictions, nulls, replicates, SHAP values, and sensitivity. S15-S20, S35, S36 published databases. S21 within-fold concordance. S22, S23 expected predictions and unstable-minus-stable SHAP. S24-S28 matched comparisons and sensitivity of arm C. S29 unweighted models. S30, S31 SVM probabilities. S32 Malaysian site hold-out. S33 own-source SHAP draws. S34 comparison with an earlier run. S37 design of the permutation tests (admissible share, distinct and repeated arrangements). S38 permutation tests with redrawn folds. S39 contrasts on the 98 units with an inherited and a corrected label (primary matched comparison). S40 cluster-bootstrap intervals for within-fold concordance. S41, S42 primary permutation test in ten simulated scenarios: replicates and summary.

Arm names in S24-S28 and S39: A100 = arm A; A99 = hybrid labels on the 99 units (98 inherited, 1 corrected); B99, C99 = arms B and C; A98, B98, C98 = without the one unit that had no inherited label; D_UCS_RQD and D_RQD_sets = inherited pairs; D_RQDrating_sets, D_RQD_jointsets = one of the two fields corrected; D_all12_two_fixed = twelve fields, two corrected; J_ = coding of joint sets; S_ = treatment of slopes 27 and 28; K03 to K10 = panels per block, with _B or _C for the arm.

Figures (folder supplementary_figures)
Fig. S1 Spearman correlations between the inherited fields, the source, and the label (100 rows).

Fig. S2 Radar view of the values in Fig. 5. Panel (d) shows 1 - Brier score. The MCC of SVM in arm C (-0.005) is drawn at the center.

Fig. S3 Taylor diagrams of the out-of-fold probabilities against the 0/1 labels, arms A and C. Dashed arcs: centered RMS difference. This is a supplementary diagnostic of the probabilities and not the main evaluation.

Fig. S4 Mean absolute SHAP of RF by source for three backgrounds, arms A and C.

Fig. S5 All 42 simulation scenarios and both decision rules, with 95% Wilson intervals.

Fig. S6 Observed proportion of unstable units for each combination of values (unstable/all in every cell; empty cells have no units). No model is involved.