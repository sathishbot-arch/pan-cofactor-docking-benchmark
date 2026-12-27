# Phase 2 — Receptor preparation and native redocking (cofactor-audit v2.0)

Primary results use seed 42. Seeds 137 and 2026 were run as stability replicates. All 144 Vina runs completed (24 structures x R+/R- x 3 seeds).

## Sign convention
STUDY_DESIGN.md (H4) defines **delta_Score_cof = Score(R-) - Score(R+)**. This is the convention used here. A positive value means R+ scores more favourably (more negative) than R-; a negative value means R- scores more favourably than R+. Note that the task brief's parenthetical described the opposite sign; the study-design definition was followed.

## Summary (seed 42, top-1 pose)

| Group | n | R+ median top-1 RMSD (IQR) | R- median top-1 RMSD (IQR) | Top-1 success <=2.0 A, R+ / R- | R- top-1 cavity invasion | Median delta_Score_cof (IQR) | Wilcoxon p, top-1 RMSD R+ vs R- |
|---|---:|---|---|---|---|---|---|
| Pooled | 24 | 2.00 (0.73-3.31) | 5.75 (3.54-8.50) | 12/24 / 4/24 | 19/24 (79%) | +0.56 (+0.10 to +0.81) | 2.5e-5 |
| Mtb InhA | 6 | 2.00 (0.88-4.19) | 5.88 (4.20-8.60) | 3/6 / 0/6 | 6/6 | +0.26 (-0.07 to +0.63) | 0.031 |
| Human DHFR | 6 | 2.76 (1.29-2.91) | 3.23 (1.41-5.05) | 2/6 / 2/6 | 3/6 | +0.32 (+0.10 to +0.68) | 0.031 |
| E. coli DHFR | 6 | 0.67 (0.38-2.02) | 5.03 (1.27-8.49) | 4/6 / 2/6 | 4/6 | +0.41 (-0.60 to +0.73) | 0.031 |
| Human IDO1 | 6 | 1.92 (1.33-6.57) | 8.32 (6.42-8.62) | 3/6 / 0/6 | 6/6 | +1.14 (+0.67 to +1.51) | 0.156 |

Pooled paired difference in top-1 RMSD (R- minus R+): median 2.74 A, bootstrap 95% CI 0.64-3.87 A.
Pooled top-1 success: McNemar exact p = 0.0078 (8 structures succeed only with R+, 0 only with R-); Fisher exact p = 0.030.
Pooled best-of-top-9: median 0.83 A (R+) vs 2.86 A (R-); success 17/24 vs 9/24; McNemar p = 0.0078.
R+ top-1 invasion: 0/24. Across all top-9 poses (seed 42): R+ 0/216 invading, R- 192/216 invading. Every R- structure has at least one invading pose among its top 9.
Benjamini-Hochberg adjusted per-target Wilcoxon p (top-1 RMSD): InhA 0.042, human DHFR 0.042, E. coli DHFR 0.042, IDO1 0.156.
Seed stability: using the median over the 3 seeds per structure, pooled medians are 1.83 A (R+) vs 5.73 A (R-), Wilcoxon p = 4.9e-4. Top-1 success classification is identical across the 3 seeds for 22/24 structures in R+ and 24/24 in R-.

## IDO1 H2 check (seed 42)

| PDB | Ligand | Crystal min ligand-Fe (A) | R+ top-1 RMSD | R- top-1 RMSD | R+ best-9 | R- best-9 | R- top-1 invasion | delta_Score_cof | R+ top-1 min ligand-N to Fe (A) |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|
| 9F5R | A1H93 | 2.02 | 9.02 | 8.67 | 3.01 | 5.67 | yes | +0.58 | 7.72 |
| 9EW0 | A1H6U | 2.12 | 2.44 | 8.21 | 0.66 | 5.25 | yes | +0.95 | 5.70 |
| 9ESC | A1H6R | 2.05 | 7.95 | 5.67 | 6.48 | 4.92 | yes | +0.14 | 10.33 |
| 7E0T | HU9 | 1.97 | 1.31 | 8.44 | 1.31 | 1.20 | yes | +1.34 | 2.71 |
| 8U5I | W2Z | 2.09 | 1.40 | 5.82 | 1.40 | 1.48 | yes | +1.85 | 2.68 |
| 5WHR (non-coordinating control) | AOJ | 3.75 | 0.62 | 9.45 | 0.62 | 0.54 | yes | +1.57 | 4.89 |

Five Fe-coordinating structures: R+ median top-1 RMSD 2.44 A, R- 8.21 A; R+ top-1 success 2/5, R- 0/5; R- invasion 5/5; median delta_Score_cof +0.95 (range +0.14 to +1.85).
5WHR control: R+ 0.62 A (success), R- 9.45 A (failure, invading); delta_Score_cof +1.57, within the range of the coordinating group. So the non-coordinating control shows the same R- collapse, which is consistent with steric occlusion of the heme pocket being sufficient. With n=1 control, no statistical separation between coordination-dependent and steric failure is possible.
R+ itself fails for 9F5R and 9ESC (top-1 9.02 and 7.95 A), and the R+ top-1 pose does not place the coordinating N near Fe (7.72 and 10.33 A vs ~2.0 A in the crystal). 9ESC R+ reaches 0.93 A only once, as rank 5 of seed 2026; its seed-42 best-of-9 is 6.48 A.

## Caveats
See preparation_notes in phase2_summary.json. Redox-swap controls were not run.
