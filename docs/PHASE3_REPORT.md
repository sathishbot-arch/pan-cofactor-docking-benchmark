# Phase 3 — Pan-cofactor docking screen, ΔScore_cof invasion detector, and scaffold-split benchmark

cofactor-audit v2.0. Analysis finished 26 December 2026, 16:06 CST. All numbers below are taken from `phase3_summary.json`, with sample counts checked against `phase3_docking_all.csv` and the paired ChEMBL tables.

Author context: Dr. Sathish Kumar Kamaraj, Professor Titular C (Senior grade), CICATA Altamira, Instituto Politécnico Nacional.

## 1. Scope and conventions

- **ΔScore_cof = Score(R−) − Score(R+)**, the STUDY_DESIGN.md convention. A positive value means the cofactor-retained receptor scores the ligand more favourably.
- **R+**: cofactor retained. **R−**: cofactor stripped, same protein coordinates.
- **Primary invasion label** (Phase 2 definition), evaluated on the R− top-1 pose: at least 1 ligand heavy atom < 2.0 Å, or at least 2 ligand heavy atoms < 2.5 Å, from any crystal cofactor heavy atom. Sensitivity labels: ≥1 ligand heavy atom < 2.0 Å, and ≥1 ligand heavy atom < 2.5 Å.
- Phase 3 docking: AutoDock Vina 1.2.7, exhaustiveness 8, num_modes 3, seed 42. Ligand starts were unbiased conformers from SMILES.
- XGBoost 3.5.0 `survival:cox` for Track B. Track B models log10(concentration in nM); a right-censored concentration is right-censored on that scale. Harrell's C-index uses the Cox risk score as predicted potency.
- Confidence intervals are 95% scaffold-cluster bootstrap intervals (1,000 resamples), except where noted.

## 2. Receptors, sample sizes and exclusions

| Target | Receptor | Cofactor | Paired compounds | Docked in both R+ and R− | Docking failures |
|---|---|---|---:|---:|---:|
| Mtb InhA | 4D0S | NAD | 145 | 144 | 1 |
| E. coli DHFR | 3QYO | NDP | 89 | 89 | 0 |
| Human DHFR | 3GHW | NDP | 339 | 338 | 1 |
| Human IDO1 | 7E0T | HEM | 642 | 640 | 2 |
| Total | | | 1,215 | 1,211 | 4 |

Receptor choice (from `selected_receptors.json`):

- Mtb InhA `4D0S`: lowest seed-42 R+ top-1 RMSD among structures with R+ top-1 RMSD <= 2.0 A: 0.317 A (resolution 1.64 A); 8OTM was next at 0.604 A.
- E. coli DHFR `3QYO`: lowest seed-42 R+ top-1 RMSD among structures with R+ top-1 RMSD <= 2.0 A: 0.331 A (resolution 2.09 A); 3QYL was nearly tied at 0.342 A with better resolution (1.79 A).
- Human DHFR `3GHW`: lowest seed-42 R+ top-1 RMSD among structures with R+ top-1 RMSD <= 2.0 A: 0.767 A (resolution 1.24 A); 1U72 was next at 0.813 A.
- Human IDO1 `7E0T`: best Fe-coordinating R+ winner: seed-42 R+ top-1 RMSD 1.306 A (resolution 2.14 A); 8U5I 1.398 A; 5WHR (0.620 A) excluded because it is the non-Fe-coordinating heme control.

The 1,215 docking rows correspond to 1,209 unique structures, because some DHFR ligands occur in both the human and *E. coli* sets. Ligand preparation recorded 1,209 unique structures: 1,207 prepared normally and 2 selenium ligands prepared with Open Babel (`ok_obabel_pdbqt`).

**Docking failures (excluded from every score analysis).** Four boron-containing compounds failed because AutoDock Vina does not accept boron atom types. Boron was not replaced by another element.

| Target | Structure key | Parent ChEMBL ID |
|---|---|---|
| Mtb InhA | RQCGOVKSYFGMTG | CHEMBL5190515 |
| Human DHFR | ONOSXQXDILCQLT | CHEMBL157117 |
| Human IDO1 | LFPCCUGOPWWQQV | CHEMBL4635512 |
| Human IDO1 | NIRSZJKISIXDDH | CHEMBL4644195 |

**Selenium ligands included.** TWAZFNIRSNDUNZ and IOVBTKAYZUMLGK were prepared separately and docked on Human IDO1 `7E0T` in both R+ and R−. Both succeeded and are included.

| Key | R+ score | R− score | ΔScore_cof | R− primary invasion |
|---|---:|---:|---:|---|
| TWAZFNIRSNDUNZ | −9.811 | −8.872 | 0.939 | yes |
| IOVBTKAYZUMLGK | −9.201 | −8.593 | 0.608 | yes |

The Human DHFR cancer subset has 265 compounds, all docked, so the boron failure in the full Human DHFR set is outside that subset.

ΔpActivity uses experimental endpoints only, so it is not restricted to successfully docked compounds. The four boron compounds have exact biochemical and exact cellular/MIC values and therefore remain in the ΔpActivity distributions for Mtb InhA (1), Human DHFR all cell lines (1) and Human IDO1 (2). They are absent from the cancer subset.

## 3. H4 — ΔScore_cof as a false-positive cavity-invasion detector

### 3.1 Invasion rates

R+ top-1 invasion is 0 for every target (0 of 1,211 pooled). Invasion is a property of the cofactor-stripped receptor.

| Target | n docked | Primary invasion | Rate | ≥1 atom < 2.0 Å | ≥1 atom < 2.5 Å | R+ top-1 invasion |
|---|---:|---:|---:|---:|---:|---:|
| Mtb InhA | 144 | 144 | 1.000 | 144 (1.000) | 144 (1.000) | 0 |
| E. coli DHFR | 89 | 81 | 0.910 | 81 (0.910) | 81 (0.910) | 0 |
| Human DHFR | 338 | 292 | 0.864 | 291 (0.861) | 302 (0.893) | 0 |
| Human IDO1 | 640 | 588 | 0.919 | 586 (0.916) | 594 (0.928) | 0 |
| Pooled | 1211 | 1105 | 0.912 | 1102 (0.910) | 1121 (0.926) | 0 |

Mtb InhA is a single class: all 144 docked compounds invade the NAD cavity in R−. ROC-AUC and PR-AUC are undefined for that target.

### 3.2 Detector performance, primary invasion label

In every evaluable target, invading compounds have the **lower** ΔScore_cof. The raw ROC-AUC of ΔScore_cof is therefore below 0.5. The detector is −ΔScore_cof. Both orientations are reported.

| Target | n | Invading | ROC-AUC of ΔScore_cof [95% CI] | ROC-AUC, −ΔScore_cof [95% CI] | Average precision [95% CI] | Prevalence baseline | Median Δ, invading | Median Δ, non-invading | Mann–Whitney p |
|---|---:|---:|---|---|---|---:|---:|---:|---|
| Mtb InhA | 144 | 144 | undefined | undefined | undefined | 1.000 | — | — | — |
| E. coli DHFR | 89 | 81 | 0.062 [0.000 to 0.157] | 0.938 [0.843 to 1.000] | 0.994 [0.986 to 1.000] | 0.910 | 0.214 | 0.961 | 4.77e-05 |
| Human DHFR | 338 | 292 | 0.182 [0.118 to 0.255] | 0.818 [0.745 to 0.881] | 0.966 [0.943 to 0.984] | 0.864 | 0.201 | 0.631 | 4.45e-12 |
| Human IDO1 | 640 | 588 | 0.174 [0.124 to 0.240] | 0.826 [0.760 to 0.876] | 0.981 [0.970 to 0.990] | 0.919 | 0.601 | 1.271 | 6.11e-15 |
| Pooled | 1211 | 1105 | 0.207 [0.166 to 0.257] | 0.793 [0.743 to 0.834] | 0.976 [0.966 to 0.984] | 0.912 | 0.351 | 0.939 | 1.99e-23 |

Youden operating points, primary label, rule stated on ΔScore_cof:

| Target | Rule | Sensitivity | Specificity | Precision | F1 | TP | FP | FN | TN |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| E. coli DHFR | ΔScore_cof <= 0.874 | 0.963 | 0.875 | 0.987 | 0.975 | 78 | 1 | 3 | 7 |
| Human DHFR | ΔScore_cof <= 0.480 | 0.740 | 0.848 | 0.969 | 0.839 | 216 | 7 | 76 | 39 |
| Human IDO1 | ΔScore_cof <= 0.982 | 0.735 | 0.846 | 0.982 | 0.841 | 432 | 8 | 156 | 44 |
| Pooled | ΔScore_cof <= 0.491 | 0.585 | 0.906 | 0.985 | 0.734 | 646 | 10 | 459 | 96 |

### 3.3 Sensitivity to the invasion definition

| Definition | Target | n invading | Rate | ROC-AUC, −ΔScore_cof [95% CI] | Average precision |
|---|---|---:|---:|---|---:|
| ≥1 atom < 2.0 Å | Mtb InhA | 144 | 1.000 | undefined | — |
| ≥1 atom < 2.0 Å | E. coli DHFR | 81 | 0.910 | 0.938 [0.843 to 1.000] | 0.994 |
| ≥1 atom < 2.0 Å | Human DHFR | 291 | 0.861 | 0.822 [0.751 to 0.885] | 0.966 |
| ≥1 atom < 2.0 Å | Human IDO1 | 586 | 0.916 | 0.821 [0.756 to 0.871] | 0.980 |
| ≥1 atom < 2.0 Å | Pooled | 1102 | 0.910 | 0.794 [0.746 to 0.834] | 0.976 |
| ≥1 atom < 2.5 Å | Mtb InhA | 144 | 1.000 | undefined | — |
| ≥1 atom < 2.5 Å | E. coli DHFR | 81 | 0.910 | 0.938 [0.843 to 1.000] | 0.994 |
| ≥1 atom < 2.5 Å | Human DHFR | 302 | 0.893 | 0.801 [0.707 to 0.872] | 0.973 |
| ≥1 atom < 2.5 Å | Human IDO1 | 594 | 0.928 | 0.825 [0.754 to 0.880] | 0.984 |
| ≥1 atom < 2.5 Å | Pooled | 1121 | 0.926 | 0.793 [0.742 to 0.837] | 0.980 |

The three definitions agree closely. *E. coli* DHFR is identical under all three.

### 3.4 Single scores as invasion detectors, primary label

| Target | ROC-AUC of Score(R−) | ROC-AUC of Score(R+) |
|---|---:|---:|
| E. coli DHFR | 0.733 | 0.870 |
| Human DHFR | 0.497 | 0.660 |
| Human IDO1 | 0.518 | 0.660 |
| Pooled | 0.559 | 0.707 |

These are raw orientations as stored (score itself, not negated). They are weaker and less consistent than −ΔScore_cof, except that Score(R+) reaches 0.870 on *E. coli* DHFR.

### 3.5 Leave-one-target-out transfer

Logistic regression trained on the other three targets. Because a monotonic model of ΔScore_cof preserves ranking, the ΔScore-only held-out AUC equals the within-target AUC in the empirical direction.

| Held-out target | n train | n test | Held-out invasion rate | AUC, ΔScore only | AUC, 2D only | AUC, ΔScore + 2D | Transferred rule | Sensitivity | Specificity | Precision |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| Mtb InhA | 1067 | 144 | 1.000 | — | — | — | ΔScore_cof <= 0.491 | 0.896 | — | 1.000 |
| E. coli DHFR | 1122 | 89 | 0.910 | 0.938 | 0.500 | 0.634 | ΔScore_cof <= 0.489 | 0.741 | 0.875 | 0.984 |
| Human DHFR | 873 | 338 | 0.864 | 0.818 | 0.527 | 0.549 | ΔScore_cof <= 0.834 | 0.938 | 0.174 | 0.878 |
| Human IDO1 | 571 | 640 | 0.919 | 0.826 | 0.532 | 0.649 | ΔScore_cof <= 0.424 | 0.355 | 0.981 | 0.995 |

Ranking by −ΔScore_cof transfers across cofactor classes (held-out AUC 0.938, 0.818 and 0.826). A single numeric threshold does not. The threshold transferred onto Human DHFR (ΔScore_cof ≤ 0.834) keeps sensitivity 0.938 but drops specificity to 0.174. The threshold transferred onto Human IDO1 (ΔScore_cof ≤ 0.424) keeps specificity 0.981 but drops sensitivity to 0.355. Two-dimensional descriptors alone are near chance (AUC 0.500–0.532), and adding them to ΔScore_cof lowers held-out AUC relative to ΔScore_cof alone.

## 4. Docking score versus activity, exact values

Spearman correlation is between the Vina score and pActivity. A negative correlation is the expected direction, because a more negative score should accompany higher pActivity. Potent means exact pActivity at or above the 75th percentile of that set.

| Set | Endpoint | n exact | ρ, R+ [95% CI] | ρ, R− [95% CI] | ROC-AUC potent, R+ | ROC-AUC potent, R− | EF10, R+ | EF10, R− |
|---|---|---:|---|---|---:|---:|---:|---:|
| Mtb InhA | biochem | 137 | -0.152 [-0.401 to 0.100] | -0.279 [-0.525 to 0.024] | 0.578 | 0.616 | 1.118 | 1.957 |
| Mtb InhA | cellular | 122 | 0.121 [-0.079 to 0.356] | 0.136 [-0.060 to 0.363] | 0.445 | 0.436 | 0.984 | 0.328 |
| E. coli DHFR | biochem | 87 | 0.046 [-0.224 to 0.329] | -0.092 [-0.443 to 0.177] | 0.493 | 0.592 | 0.000 | 1.261 |
| E. coli DHFR | cellular | 79 | -0.259 [-0.640 to 0.038] | -0.325 [-0.639 to -0.060] | 0.675 | 0.696 | 2.962 | 1.975 |
| Human DHFR | biochem | 298 | -0.324 [-0.554 to -0.069] | -0.319 [-0.569 to -0.075] | 0.670 | 0.631 | 2.119 | 1.987 |
| Human DHFR | cellular | 314 | -0.305 [-0.567 to -0.032] | -0.320 [-0.563 to -0.052] | 0.626 | 0.623 | 1.923 | 1.795 |
| Human IDO1 | biochem | 554 | -0.417 [-0.583 to -0.209] | -0.360 [-0.533 to -0.140] | 0.715 | 0.677 | 1.943 | 1.943 |
| Human IDO1 | cellular | 543 | -0.415 [-0.609 to -0.205] | -0.359 [-0.556 to -0.156] | 0.724 | 0.690 | 2.332 | 2.186 |
| Human DHFR cancer subset | biochem | 230 | -0.245 [-0.511 to 0.037] | -0.265 [-0.535 to 0.025] | 0.624 | 0.598 | 1.897 | 1.379 |
| Human DHFR cancer subset | cellular | 248 | -0.280 [-0.574 to 0.047] | -0.256 [-0.546 to 0.058] | 0.603 | 0.563 | 1.280 | 0.960 |

## 5. H3 — 5-fold Bemis–Murcko scaffold-split benchmark

Shared scaffolds between train and test = 0 in every split listed below. Acyclic compounds, which have an empty Bemis–Murcko scaffold, were each kept as their own group.

### 5.1 Sample sizes

| Set | Endpoint | Docked / total | Track A pBiochem n (scaffolds) | Track A cellular n (scaffolds) | Track A ΔpActivity n (scaffolds) | Track B cellular n, exact / censored (scaffolds) | Track B biochemical n, exact / censored (scaffolds) |
|---|---|---|---|---|---|---|---|
| Mtb InhA | whole-cell MIC | 144 / 145 | 137 (60) | 122 (55) | 117 (51) | 144, 122 / 22 (66) | 144, 137 / 7 (66) |
| E. coli DHFR | whole-cell MIC | 89 / 89 | 87 (29) | 79 (24) | 79 (24) | 89, 79 / 10 (30) | 89, 87 / 2 (30) |
| Human DHFR | cell-line assay (all paired) | 338 / 339 | 298 (149) | 314 (160) | 281 (143) | 338, 314 / 24 (172) | 338, 298 / 40 (172) |
| Human IDO1 | cellular kynurenine IC50 | 640 / 642 | 554 (228) | 543 (233) | 511 (219) | 640, 543 / 97 (263) | 640, 554 / 86 (263) |
| Human DHFR cancer subset | human cancer-cell growth/cytotoxicity | 265 / 265 | 230 (133) | 248 (143) | 218 (127) | 265, 248 / 17 (153) | 265, 230 / 35 (153) |

### 5.2 Track A, exact biochemical pActivity

**HGB**, out-of-fold Spearman ρ [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore |
|---|---|---|---|---|---|---|
| Mtb InhA | 0.077 [-0.204 to 0.318] | -0.157 [-0.343 to 0.135] | 0.382 [0.169 to 0.651] | 0.330 [0.116 to 0.597] | 0.368 [0.159 to 0.631] | 0.344 [0.119 to 0.627] |
| E. coli DHFR | 0.019 [-0.299 to 0.309] | -0.026 [-0.337 to 0.298] | 0.317 [0.134 to 0.615] | 0.450 [0.266 to 0.702] | 0.403 [0.225 to 0.685] | 0.330 [0.151 to 0.634] |
| Human DHFR | 0.208 [-0.030 to 0.451] | 0.181 [-0.048 to 0.397] | 0.494 [0.275 to 0.676] | 0.484 [0.283 to 0.640] | 0.489 [0.260 to 0.680] | 0.505 [0.283 to 0.682] |
| Human IDO1 | 0.317 [0.139 to 0.492] | 0.275 [0.078 to 0.451] | 0.725 [0.640 to 0.780] | 0.721 [0.634 to 0.776] | 0.711 [0.614 to 0.774] | 0.714 [0.624 to 0.771] |
| Human DHFR cancer subset | 0.111 [-0.193 to 0.394] | 0.065 [-0.202 to 0.334] | 0.514 [0.219 to 0.753] | 0.497 [0.187 to 0.754] | 0.468 [0.117 to 0.757] | 0.477 [0.124 to 0.756] |

**Ridge**, out-of-fold Spearman ρ [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore |
|---|---|---|---|---|---|---|
| Mtb InhA | -0.098 [-0.400 to 0.315] | -0.340 [-0.547 to 0.009] | 0.187 [-0.090 to 0.559] | 0.187 [-0.094 to 0.563] | 0.192 [-0.087 to 0.560] | 0.189 [-0.094 to 0.558] |
| E. coli DHFR | -0.040 [-0.366 to 0.189] | -0.180 [-0.588 to 0.032] | 0.427 [0.211 to 0.726] | 0.447 [0.241 to 0.735] | 0.434 [0.221 to 0.732] | 0.429 [0.214 to 0.732] |
| Human DHFR | 0.285 [0.021 to 0.551] | 0.274 [-0.006 to 0.519] | 0.487 [0.284 to 0.676] | 0.493 [0.289 to 0.678] | 0.485 [0.276 to 0.679] | 0.481 [0.278 to 0.669] |
| Human IDO1 | 0.302 [0.070 to 0.510] | 0.367 [0.136 to 0.568] | 0.528 [0.411 to 0.620] | 0.537 [0.425 to 0.625] | 0.528 [0.411 to 0.620] | 0.540 [0.425 to 0.628] |
| Human DHFR cancer subset | 0.199 [-0.111 to 0.509] | 0.141 [-0.150 to 0.436] | 0.636 [0.498 to 0.770] | 0.637 [0.503 to 0.770] | 0.630 [0.486 to 0.770] | 0.624 [0.472 to 0.767] |

### 5.3 Track A, exact cellular / MIC pActivity

**HGB**, out-of-fold Spearman ρ [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore | pBiochem | 2D + pBiochem |
|---|---|---|---|---|---|---|---|---|
| Mtb InhA | -0.098 [-0.335 to 0.145] | -0.158 [-0.311 to 0.050] | 0.324 [0.067 to 0.527] | 0.275 [0.014 to 0.480] | 0.312 [0.054 to 0.515] | 0.323 [0.078 to 0.519] | 0.064 [-0.188 to 0.258] | 0.378 [0.165 to 0.561] |
| E. coli DHFR | 0.356 [-0.053 to 0.522] | 0.067 [-0.173 to 0.498] | 0.323 [-0.027 to 0.628] | 0.271 [-0.077 to 0.627] | 0.350 [0.008 to 0.643] | 0.233 [-0.102 to 0.591] | -0.165 [-0.508 to 0.159] | 0.254 [-0.081 to 0.626] |
| Human DHFR | 0.150 [-0.103 to 0.385] | 0.172 [-0.071 to 0.402] | 0.552 [0.411 to 0.694] | 0.559 [0.427 to 0.688] | 0.581 [0.450 to 0.709] | 0.561 [0.423 to 0.703] | 0.526 [0.385 to 0.664] | 0.665 [0.557 to 0.763] |
| Human IDO1 | 0.183 [-0.025 to 0.401] | 0.263 [0.068 to 0.484] | 0.793 [0.684 to 0.845] | 0.791 [0.686 to 0.842] | 0.788 [0.684 to 0.840] | 0.783 [0.678 to 0.834] | 0.684 [0.590 to 0.739] | 0.857 [0.796 to 0.885] |
| Human DHFR cancer subset | 0.029 [-0.257 to 0.328] | 0.144 [-0.186 to 0.442] | 0.629 [0.475 to 0.778] | 0.631 [0.482 to 0.769] | 0.577 [0.366 to 0.764] | 0.600 [0.383 to 0.787] | 0.597 [0.434 to 0.714] | 0.711 [0.597 to 0.797] |

**Ridge**, out-of-fold Spearman ρ [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore | pBiochem | 2D + pBiochem |
|---|---|---|---|---|---|---|---|---|
| Mtb InhA | 0.017 [-0.170 to 0.285] | -0.076 [-0.263 to 0.204] | 0.469 [0.302 to 0.633] | 0.469 [0.296 to 0.632] | 0.477 [0.307 to 0.646] | 0.465 [0.296 to 0.642] | 0.123 [-0.135 to 0.378] | 0.568 [0.405 to 0.698] |
| E. coli DHFR | 0.308 [0.056 to 0.595] | 0.220 [-0.046 to 0.645] | 0.138 [-0.102 to 0.578] | 0.159 [-0.082 to 0.593] | 0.141 [-0.094 to 0.585] | 0.144 [-0.095 to 0.566] | -0.043 [-0.370 to 0.344] | 0.173 [-0.068 to 0.625] |
| Human DHFR | 0.198 [-0.063 to 0.456] | 0.184 [-0.085 to 0.443] | 0.507 [0.349 to 0.650] | 0.509 [0.351 to 0.650] | 0.506 [0.346 to 0.648] | 0.505 [0.346 to 0.649] | 0.538 [0.395 to 0.676] | 0.541 [0.400 to 0.665] |
| Human IDO1 | 0.291 [0.059 to 0.541] | 0.355 [0.120 to 0.600] | 0.626 [0.469 to 0.728] | 0.625 [0.470 to 0.729] | 0.624 [0.466 to 0.727] | 0.629 [0.481 to 0.726] | 0.736 [0.655 to 0.783] | 0.722 [0.597 to 0.796] |
| Human DHFR cancer subset | 0.191 [-0.151 to 0.505] | 0.234 [-0.125 to 0.553] | 0.527 [0.357 to 0.710] | 0.525 [0.354 to 0.711] | 0.524 [0.348 to 0.711] | 0.526 [0.353 to 0.711] | 0.616 [0.439 to 0.746] | 0.564 [0.418 to 0.715] |

### 5.4 Track A, exact ΔpActivity

**HGB**, out-of-fold Spearman ρ [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore | pBiochem | 2D + pBiochem |
|---|---|---|---|---|---|---|---|---|
| Mtb InhA | 0.161 [-0.143 to 0.454] | -0.160 [-0.364 to 0.065] | 0.316 [-0.009 to 0.731] | 0.332 [0.011 to 0.716] | 0.309 [-0.005 to 0.715] | 0.279 [-0.032 to 0.701] | 0.571 [0.266 to 0.753] | 0.498 [0.171 to 0.803] |
| E. coli DHFR | -0.072 [-0.430 to 0.241] | 0.149 [-0.184 to 0.364] | 0.276 [-0.010 to 0.680] | 0.273 [-0.014 to 0.673] | 0.275 [-0.032 to 0.703] | 0.257 [-0.037 to 0.627] | 0.334 [0.047 to 0.725] | 0.367 [0.103 to 0.731] |
| Human DHFR | -0.069 [-0.210 to 0.084] | 0.162 [0.055 to 0.262] | 0.304 [0.166 to 0.436] | 0.307 [0.188 to 0.419] | 0.336 [0.199 to 0.463] | 0.344 [0.212 to 0.462] | 0.440 [0.332 to 0.561] | 0.591 [0.494 to 0.697] |
| Human IDO1 | -0.091 [-0.186 to 0.038] | 0.014 [-0.088 to 0.156] | 0.597 [0.492 to 0.671] | 0.588 [0.486 to 0.668] | 0.588 [0.489 to 0.668] | 0.576 [0.470 to 0.660] | 0.055 [-0.041 to 0.150] | 0.654 [0.555 to 0.738] |
| Human DHFR cancer subset | 0.001 [-0.126 to 0.155] | -0.032 [-0.160 to 0.104] | 0.261 [0.092 to 0.433] | 0.267 [0.108 to 0.435] | 0.265 [0.102 to 0.440] | 0.272 [0.102 to 0.445] | 0.474 [0.354 to 0.610] | 0.599 [0.466 to 0.732] |

**Ridge**, out-of-fold Spearman ρ [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore | pBiochem | 2D + pBiochem |
|---|---|---|---|---|---|---|---|---|
| Mtb InhA | 0.158 [-0.136 to 0.549] | -0.134 [-0.373 to 0.372] | 0.558 [0.290 to 0.818] | 0.560 [0.292 to 0.821] | 0.560 [0.290 to 0.819] | 0.557 [0.288 to 0.814] | 0.629 [0.297 to 0.818] | 0.600 [0.325 to 0.828] |
| E. coli DHFR | 0.094 [-0.264 to 0.343] | 0.160 [-0.106 to 0.499] | 0.380 [0.115 to 0.800] | 0.379 [0.114 to 0.800] | 0.382 [0.116 to 0.800] | 0.386 [0.122 to 0.800] | 0.439 [0.228 to 0.840] | 0.389 [0.127 to 0.805] |
| Human DHFR | -0.061 [-0.215 to 0.108] | 0.022 [-0.109 to 0.153] | 0.347 [0.186 to 0.487] | 0.347 [0.185 to 0.487] | 0.349 [0.188 to 0.486] | 0.350 [0.185 to 0.484] | 0.500 [0.373 to 0.627] | 0.506 [0.364 to 0.638] |
| Human IDO1 | -0.021 [-0.224 to 0.237] | 0.012 [-0.176 to 0.278] | 0.425 [0.279 to 0.542] | 0.420 [0.277 to 0.538] | 0.424 [0.279 to 0.541] | 0.414 [0.270 to 0.533] | -0.182 [-0.318 to 0.030] | 0.464 [0.324 to 0.583] |
| Human DHFR cancer subset | -0.189 [-0.341 to -0.023] | -0.135 [-0.257 to 0.026] | 0.436 [0.292 to 0.573] | 0.435 [0.289 to 0.571] | 0.435 [0.290 to 0.572] | 0.432 [0.284 to 0.569] | 0.441 [0.286 to 0.627] | 0.496 [0.357 to 0.628] |

### 5.5 Track B, cellular / MIC potency, exact + right-censored

CoxGB Harrell C-index [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore | pBiochem | 2D + pBiochem |
|---|---|---|---|---|---|---|---|---|
| Mtb InhA | 0.491 [0.425 to 0.562] | 0.404 [0.333 to 0.476] | 0.560 [0.477 to 0.639] | 0.545 [0.460 to 0.623] | 0.551 [0.465 to 0.626] | 0.546 [0.465 to 0.616] | 0.509 [0.446 to 0.578] | 0.573 [0.503 to 0.648] |
| E. coli DHFR | 0.582 [0.493 to 0.702] | 0.491 [0.382 to 0.554] | 0.467 [0.365 to 0.687] | 0.521 [0.419 to 0.746] | 0.463 [0.351 to 0.697] | 0.456 [0.349 to 0.703] | 0.594 [0.523 to 0.707] | 0.575 [0.435 to 0.760] |
| Human DHFR | 0.615 [0.535 to 0.686] | 0.579 [0.495 to 0.651] | 0.724 [0.648 to 0.793] | 0.710 [0.627 to 0.784] | 0.724 [0.649 to 0.789] | 0.720 [0.630 to 0.800] | 0.710 [0.661 to 0.758] | 0.766 [0.729 to 0.807] |
| Human IDO1 | 0.595 [0.529 to 0.650] | 0.624 [0.559 to 0.678] | 0.808 [0.765 to 0.831] | 0.808 [0.767 to 0.831] | 0.807 [0.764 to 0.831] | 0.803 [0.757 to 0.829] | 0.800 [0.760 to 0.827] | 0.870 [0.843 to 0.886] |
| Human DHFR cancer subset | 0.607 [0.541 to 0.668] | 0.572 [0.484 to 0.653] | 0.735 [0.674 to 0.793] | 0.730 [0.658 to 0.795] | 0.722 [0.645 to 0.792] | 0.736 [0.667 to 0.798] | 0.742 [0.690 to 0.781] | 0.777 [0.732 to 0.820] |

### 5.6 Track B, biochemical potency, exact + right-censored

CoxGB Harrell C-index [scaffold bootstrap 95% CI]

| Set | R− score | R+ score | 2D | 2D + R− | 2D + R+ | 2D + R+ + ΔScore |
|---|---|---|---|---|---|---|
| Mtb InhA | 0.585 [0.519 to 0.640] | 0.458 [0.409 to 0.520] | 0.720 [0.636 to 0.786] | 0.705 [0.624 to 0.773] | 0.703 [0.622 to 0.770] | 0.712 [0.629 to 0.776] |
| E. coli DHFR | 0.479 [0.347 to 0.550] | 0.510 [0.458 to 0.634] | 0.615 [0.506 to 0.733] | 0.622 [0.495 to 0.726] | 0.598 [0.490 to 0.719] | 0.630 [0.520 to 0.733] |
| Human DHFR | 0.530 [0.492 to 0.577] | 0.548 [0.505 to 0.596] | 0.696 [0.642 to 0.743] | 0.687 [0.627 to 0.736] | 0.692 [0.634 to 0.742] | 0.699 [0.644 to 0.744] |
| Human IDO1 | 0.575 [0.504 to 0.630] | 0.598 [0.534 to 0.646] | 0.777 [0.738 to 0.805] | 0.775 [0.739 to 0.801] | 0.775 [0.735 to 0.801] | 0.777 [0.739 to 0.804] |
| Human DHFR cancer subset | 0.557 [0.516 to 0.607] | 0.533 [0.475 to 0.597] | 0.711 [0.648 to 0.776] | 0.708 [0.645 to 0.774] | 0.712 [0.651 to 0.778] | 0.719 [0.657 to 0.783] |

## 6. Cross-barrier ΔpActivity

ΔpActivity = pBiochem − pCellular, on compounds with both endpoints exact. Positive means the cellular or MIC measurement is weaker than the biochemical measurement. These distributions are experimental and include the boron docking failures that have both endpoints exact, as noted in section 2.

| Set | Barrier | n both exact | Median | Q1 | Q3 | Mean | % loss > 1 | % loss > 2 | % gain > 1 | Excluded, censored on either endpoint |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Mtb InhA | mycobacterial cell envelope | 118 | 0.010 | -0.242 | 1.295 | 0.455 | 29.7 | 12.7 | 5.1 | 27 |
| E. coli DHFR | Gram-negative outer membrane | 79 | 3.318 | 2.405 | 3.894 | 2.974 | 89.9 | 78.5 | 0.0 | 10 |
| Human DHFR | human cell membrane (all paired cell-line assays) | 282 | 0.631 | -0.218 | 1.310 | 0.629 | 36.9 | 13.1 | 9.9 | 57 |
| Human DHFR cancer subset | human cancer cell membrane (clean growth/cytotoxicity subset) | 218 | 0.657 | -0.008 | 1.247 | 0.633 | 34.9 | 10.1 | 5.5 | 47 |
| Human IDO1 | human cell membrane (on-target cellular kynurenine) | 513 | -0.319 | -0.820 | 0.204 | -0.323 | 4.9 | 0.0 | 18.5 | 129 |

## 7. Biological and methodological takeaways

1. **Cavity invasion after cofactor removal is the rule, not the exception, in these library screens.** Of 1,211 compounds docked in both states, 1,105 (91.2%) invade the vacated cofactor cavity in R− under the primary definition. Mtb InhA is 144/144. No R+ top-1 pose invades (0/1,211). This extends the Phase 2 crystal-redocking result, where 19/24 R− top-1 poses invaded and 0/24 R+ poses invaded, from cognate ligands to whole paired ChEMBL sets.

2. **ΔScore_cof detects that invasion, but with the opposite sign from a "higher is worse" reading.** Invading poses have lower ΔScore_cof: the ligand gains a score in the emptied cavity, so Score(R−) moves closer to, or past, Score(R+). Using −ΔScore_cof, ROC-AUC is 0.938 [*E. coli* DHFR], 0.818 [Human DHFR], 0.826 [Human IDO1] and 0.793 [pooled]. The raw AUC of ΔScore_cof is 0.062, 0.183, 0.174 and 0.207. Mtb InhA cannot be scored as a detector because every docked compound invades.

3. **The ranking transfers across targets and cofactor classes; one cutoff does not.** Leave-one-target-out AUC of ΔScore_cof alone is 0.938, 0.818 and 0.826 on the three held-out targets that have both classes. Transferred Youden thresholds change sensitivity and specificity sharply between Human DHFR and Human IDO1, so thresholds should stay per target, as H4 already required.

4. **Under zero-leakage scaffold splits, docking scores alone do not predict potency well.** Track A Spearman correlations of the R+ or R− score alone are near zero or negative for several sets. Two-dimensional descriptors are consistently stronger. Adding R+, R− or ΔScore_cof to the 2D features does not produce a reliable gain. The clearest exception is *E. coli* DHFR biochemical pActivity with HistGradientBoosting: 2D ρ = 0.317, 2D + R− ρ = 0.450.

5. **Measured biochemical potency is a stronger cellular predictor than docking.** For cellular / MIC endpoints, 2D + pBiochem is the best or near-best feature set on Mtb InhA Ridge (ρ = 0.568), Human DHFR HGB (ρ = 0.665), Human IDO1 HGB (ρ = 0.857) and the cancer subset HGB (ρ = 0.711). *E. coli* DHFR cellular models stay weak: the best Track A cellular ρ is 0.356 (HGB, R− score), and its bootstrap interval crosses zero.

6. **The censored CoxGB track agrees.** On cellular / MIC potency, 2D descriptors beat docking-only scores for Mtb InhA (C = 0.561 vs 0.492 and 0.404), Human DHFR (0.724 vs 0.615 and 0.579), Human IDO1 (0.808 vs 0.595 and 0.624) and the cancer subset (0.735 vs 0.607 and 0.572). *E. coli* DHFR is the exception: R− score C = 0.582 and pBiochem C = 0.594, both above 2D C = 0.467, but all intervals are wide. 2D + pBiochem reaches C = 0.870 on Human IDO1 cellular kynurenine.

7. **ΔpActivity is barrier-dependent.** The Gram-negative *E. coli* DHFR set loses the most potency between enzyme and whole-cell MIC (median ΔpActivity 3.318; 89.9% lose more than 1 log unit; 78.5% lose more than 2). Mtb InhA is centred near zero (median 0.010) but has a wide spread. Human DHFR loses a moderate amount (median 0.631 overall, 0.657 in the cancer subset). Human IDO1 cellular kynurenine is slightly more potent than the enzyme assay (median −0.319), which fits an on-target cellular readout rather than a permeability-limited MIC.

8. **Method limits.** Vina scores are not binding free energies, and Vina does not model heme iron coordination. Four boron compounds could not be scored. Phase 3 used one receptor per target, exhaustiveness 8 and one seed, which is lighter than the Phase 2 redocking protocol. Invasion labels come from the docked pose relative to the crystal cofactor position, not from an experimental pose.

## 8. Files

- `/workspace/cofactor_pan_benchmark/phase3_benchmark/phase3_summary.json`
- `/workspace/cofactor_pan_benchmark/phase3_benchmark/phase3_docking_all.csv`
- `/workspace/cofactor_pan_benchmark/phase3_benchmark/phase3_dscore_detector.png`
- `/workspace/cofactor_pan_benchmark/phase3_benchmark/phase3_scaffold_benchmark.png`
- `/workspace/cofactor_pan_benchmark/phase3_benchmark/PHASE3_REPORT.md`
- Scripts: `scripts/04_analysis.py`, `scripts/05_figures_detector.py`, `scripts/06_figures_scaffold.py`, `scripts/check_overlaps.py`
