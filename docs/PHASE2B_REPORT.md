# Phase 2b / H2 — Opposite-redox cofactor swap controls (cofactor-audit v2.0)

18 nicotinamide structures: Mtb InhA (6, NAD+), human DHFR (6, NADPH), E. coli DHFR (6: 5 NADPH + 8DAI NADP+).
Primary results use seed 42; seeds 137 and 2026 are stability replicates. All 54 R+_swap Vina 1.2.7 runs completed (exhaustiveness 16, num_modes 9, energy_range 100), using the Phase 2 search boxes and the Phase 2 unbiased ligand PDBQTs. R+ and R− values are the Phase 2 results, recomputed with the same analysis code (they match phase2_redocking_results.csv for 18/18 structures).

## How R+_swap was built
- Swaps: NAD+ → NADH (NAI) for the 6 InhA structures; NADPH (NDP) → NADP+ (NAP) for 11 DHFR structures; NADP+ (NAP) → NADPH (NDP) for 8DAI.
- Each R+_swap starts from the Phase 2 R+ PDBQT, so protein atoms, hydrogens, protonation and cofactor heavy-atom coordinates are unchanged (verified byte-identical protein records and identical cofactor heavy-atom coordinates for 18/18).
- A plain residue rename does not change anything: Open Babel 3.1.0 perceives HETATM bonds from geometry and ignores CCD bond orders. Tested on 28IQ (NAD renamed to NAI): the output PDBQT is identical to the Phase 2 raw output apart from residue names. Open Babel's perception makes the nicotinamide ring non-aromatic, so **every Phase 2 R+ receptor has AutoDock type C on C2N, C3N, C4N, C5N and C6N, including the oxidized NAD+ and NADP+ structures**.
- To encode the redox change, CCD bond orders of the target redox form were imposed on the crystal cofactor coordinates, hydrogens were added with RDKit, and the cofactor was typed by Open Babel 3.1.0 as rigid PDBQT. Only the six nicotinamide ring records (N1N, C2N–C6N) were transferred into the R+ copy. Chemistry check: oxidized forms have an aromatic ring with C4N bearing 1 H; reduced forms have a non-aromatic ring with C4N bearing 2 H (CCD hydrogen counts confirm C4N: 1 H oxidized, 2 H reduced).

## Nicotinamide ring verification (R+ vs R+_swap)

| Structures | Swap | R+ ring types (N1N, C2N, C3N, C4N, C5N, C6N) | R+_swap ring types | Ring H in PDBQT (R+ / swap) | Vina maps R+ vs R+_swap |
|---|---|---|---|---|---|
| InhA 28IQ, 5G0T, 8OTM, 4U0J, 4D0S, 4UVI | NAD+ → NADH | N, C, C, C, C, C | N, C, C, C, C, C | 0 / 0 | identical, 6/6 (max abs diff 0) |
| E. coli DHFR 8DAI | NADP+ → NADPH | N, C, C, C, C, C | N, C, C, C, C, C | 0 / 0 | identical (max abs diff 0) |
| Human DHFR 1KMV, 1KMS, 1U72, 3GHW, 4KEB, 2W3A; E. coli DHFR 3DAU, 9KZ4, 3QYL, 6XG5, 3QYO | NADPH → NADP+ | N, C, C, C, C, C | N, A, A, A, A, A | 0 / 0 (1KMV: 1 HD on N1N in both, an Open Babel artefact already present in Phase 2 R+) | identical, 11/11 (max abs diff 0) |

- The C4N hydrogens (1 for oxidized, 2 for reduced) are nonpolar C–H hydrogens. The AutoDock PDBQT format merges them, so neither receptor carries them. Open Babel typed the ring nitrogen N1N as N and wrote zero partial charges on every cofactor atom in both forms.
- Diagnostic checks, all 18 structures: adding the swapped-form C4N hydrogen(s) explicitly (type H, RDKit coordinates) leaves the maps unchanged (18/18). Retyping R+ with the CCD chemistry of its own redox form (oxidized ring → A) also leaves the maps unchanged (18/18).
- Why the maps do not change: Vina maps A and C receptor carbons to the same terms, and it does not use partial charges. N1N stays N, and there is no polar-H difference on the ring. For comparison, R+ vs R− maps differ by up to 46.3–50.7 (map units) in every structure, so the map check is sensitive to real receptor changes.
- Conclusion of the verification: within AutoDock Vina 1.2.7, the opposite-redox cofactor is indistinguishable from the crystallographic redox form.

## Three-condition comparison (seed 42, top-1 pose)

| Group | n | Median top-1 RMSD R+ / R+_swap / R− (Å) | Top-1 success ≤ 2.0 Å R+ / R+_swap / R− | Top-1 cavity invasion R+ / R+_swap / R− | Median ΔScore_redox | Median ΔScore_cof | Wilcoxon top-1 RMSD, R+ vs R+_swap | Wilcoxon top-1 RMSD, R+_swap vs R− |
|---|---:|---|---|---|---:|---:|---:|---:|
| **Pooled** | **18** | **2.00 / 2.00 / 4.49** | **9 / 9 / 4** | **0 / 0 / 13** | **0.00** | **+0.26** | **1.0** (all differences zero) | **7.6 × 10⁻⁶** |
| Mtb InhA | 6 | 2.00 / 2.00 / 5.88 | 3 / 3 / 0 | 0 / 0 / 6 | 0.00 | +0.26 | 1.0 | 0.031 (BH 0.031) |
| Human DHFR | 6 | 2.76 / 2.76 / 3.23 | 2 / 2 / 2 | 0 / 0 / 3 | 0.00 | +0.32 | 1.0 | 0.031 (BH 0.031) |
| E. coli DHFR | 6 | 0.67 / 0.67 / 5.03 | 4 / 4 / 2 | 0 / 0 / 4 | 0.00 | +0.41 | 1.0 | 0.031 (BH 0.031) |

- Best-of-9 RMSD, pooled medians: 0.79 Å (R+), 0.79 Å (R+_swap), 2.86 Å (R−); best-of-9 success 13/18, 13/18, 6/18. Wilcoxon R+_swap vs R− best-of-9 p = 1.9 × 10⁻⁴.
- Pooled paired top-1 RMSD difference R− − R+_swap: median 2.22 Å, bootstrap 95% CI 0.64–3.48 Å. R+_swap − R+: 0.00 Å in all 18 structures.
- Top-1 success, R+_swap vs R−: McNemar exact p = 0.0625 (5 structures succeed only with R+_swap, 0 only with R−). Top-1 invasion: McNemar p = 2.4 × 10⁻⁴ (13 invade only in R−).
- Across all top-9 poses (seed 42): invading poses 0/162 (R+), 0/162 (R+_swap), 117/162 (R−).
- ΔScore_redox = Score(R+_swap) − Score(R+) = 0.000 kcal/mol for all 18 structures. ΔScore_cof = Score(R−) − Score(R+): pooled median +0.26 kcal/mol (IQR −0.04 to +0.73; bootstrap 95% CI 0.00 to 0.73).
- Pose identity: for 18/18 structures and all 3 seeds, the R+_swap pose file is identical to the Phase 2 R+ pose file (all atom coordinates and all 9 scores).
- By swap direction: oxidized → reduced (7 structures: 6 InhA + 8DAI) medians 1.70 / 1.70 / 6.67 Å, invasion 0 / 0 / 7, R+_swap vs R− Wilcoxon p = 0.016. Reduced → oxidized (11 DHFR structures) medians 2.42 / 2.42 / 3.46 Å, invasion 0 / 0 / 6, p = 9.8 × 10⁻⁴.

## Three-seed stability
Using the median top-1 RMSD over seeds 42, 137 and 2026 per structure, pooled medians are 1.83 Å (R+), 1.83 Å (R+_swap) and 4.51 Å (R−). Wilcoxon R+_swap vs R− p = 0.0016; R+ vs R+_swap p = 1.0. Across the 54 structure–seed runs, top-1 success occurs 29/54 (R+), 29/54 (R+_swap) and 12/54 (R−); top-1 invasion occurs 0/54, 0/54 and 39/54. Top-1 success classification is the same across all 3 seeds for 16/18 structures in R+ and R+_swap and for 18/18 in R−.

## Per-structure results (seed 42)

| PDB | Target | Swap | Top-1 RMSD R+ / R+_swap / R− (Å) | Best-of-9 R+ / R+_swap / R− (Å) | Top-1 invasion R+ / R+_swap / R− | Top-1 score R+ / R+_swap / R− | ΔScore_redox | ΔScore_cof |
|---|---|---|---|---|---|---|---:|---:|
| 28IQ | Mtb InhA | NAD+ → NADH | 1.70 / 1.70 / 5.08 | 0.72 / 0.72 / 4.88 | no / no / yes | −8.70 / −8.70 / −8.32 | 0.00 | +0.38 |
| 5G0T | Mtb InhA | NAD+ → NADH | 4.82 / 4.82 / 6.67 | 4.04 / 4.04 / 6.27 | no / no / yes | −8.80 / −8.80 / −8.94 | 0.00 | −0.14 |
| 8OTM | Mtb InhA | NAD+ → NADH | 0.60 / 0.60 / 12.98 | 0.60 / 0.60 / 0.33 | no / no / yes | −12.65 / −12.65 / −10.95 | 0.00 | +1.71 |
| 4U0J | Mtb InhA | NAD+ → NADH | 2.29 / 2.29 / 3.90 | 2.29 / 2.29 / 2.82 | no / no / yes | −8.79 / −8.79 / −8.65 | 0.00 | +0.14 |
| 4D0S | Mtb InhA | NAD+ → NADH | 0.32 / 0.32 / 3.91 | 0.32 / 0.32 / 3.41 | no / no / yes | −10.18 / −10.18 / −9.47 | 0.00 | +0.71 |
| 4UVI | Mtb InhA | NAD+ → NADH | 5.88 / 5.88 / 9.24 | 1.91 / 1.91 / 8.46 | no / no / yes | −7.61 / −7.61 / −8.02 | 0.00 | −0.41 |
| 1KMV | Human DHFR | NADPH → NADP+ | 2.82 / 2.82 / 3.46 | 2.18 / 2.18 / 2.16 | no / no / yes | −9.44 / −9.44 / −9.34 | 0.00 | +0.10 |
| 1KMS | Human DHFR | NADPH → NADP+ | 2.94 / 2.94 / 3.00 | 1.93 / 1.93 / 3.00 | no / no / no | −10.90 / −10.90 / −10.13 | 0.00 | +0.77 |
| 1U72 | Human DHFR | NADPH → NADP+ | 0.81 / 0.81 / 0.89 | 0.81 / 0.81 / 0.89 | no / no / no | −10.34 / −10.34 / −9.80 | 0.00 | +0.54 |
| 3GHW | Human DHFR | NADPH → NADP+ | 0.77 / 0.77 / 0.78 | 0.77 / 0.77 / 0.78 | no / no / no | −10.20 / −10.20 / −9.48 | 0.00 | +0.72 |
| 4KEB | Human DHFR | NADPH → NADP+ | 4.44 / 4.44 / 7.04 | 4.23 / 4.23 / 5.54 | no / no / yes | −10.94 / −10.94 / −11.02 | 0.00 | −0.08 |
| 2W3A | Human DHFR | NADPH → NADP+ | 2.70 / 2.70 / 5.58 | 0.43 / 0.43 / 2.91 | no / no / yes | −7.48 / −7.48 / −7.38 | 0.00 | +0.10 |
| 8DAI | E. coli DHFR | NADP+ → NADPH | 0.84 / 0.84 / 11.32 | 0.84 / 0.84 / 4.66 | no / no / yes | −8.95 / −8.95 / −9.78 | 0.00 | −0.83 |
| 3DAU | E. coli DHFR | NADPH → NADP+ | 0.50 / 0.50 / 6.51 | 0.50 / 0.50 / 1.19 | no / no / yes | −9.18 / −9.18 / −7.96 | 0.00 | +1.22 |
| 9KZ4 | E. coli DHFR | NADPH → NADP+ | 5.28 / 5.28 / 9.15 | 4.53 / 4.53 / 7.02 | no / no / yes | −8.09 / −8.09 / −9.94 | 0.00 | −1.85 |
| 3QYL | E. coli DHFR | NADPH → NADP+ | 0.34 / 0.34 / 0.41 | 0.34 / 0.34 / 0.41 | no / no / no | −7.64 / −7.64 / −6.91 | 0.00 | +0.73 |
| 6XG5 | E. coli DHFR | NADPH → NADP+ | 2.42 / 2.42 / 3.56 | 0.26 / 0.26 / 2.21 | no / no / yes | −7.57 / −7.57 / −7.48 | 0.00 | +0.09 |
| 3QYO | E. coli DHFR | NADPH → NADP+ | 0.33 / 0.33 / 0.51 | 0.33 / 0.33 / 0.51 | no / no / no | −7.49 / −7.49 / −6.76 | 0.00 | +0.73 |

## Scientific takeaway
The opposite-redox cofactor keeps the native pose accuracy of R+ and blocks cofactor-cavity invasion exactly as R+ does, while removing the cofactor (R−) causes the collapse seen in Phase 2. In Vina, the benefit of keeping NAD(P) comes from the steric bulk of the cofactor occupying its cavity, not from redox-specific chemistry. Vina cannot tell NAD(P)+ from NAD(P)H: its scoring ignores partial charges and the pyridinium charge, maps aromatic A and aliphatic C carbons to the same terms, and the PDBQT format drops the C4N hydrogens that differ between the redox forms. So H2(a) is supported for Vina 1.2.7. The result says nothing about whether redox state matters physically; it shows that this scoring function cannot register it. Any redox-dependent effect would need a charge-aware or quantum-mechanical scoring method.

Caveat on preparation: the Phase 2 R+ receptors themselves type the oxidized nicotinamide ring as aliphatic C, because Open Babel perceived it as non-aromatic. This does not affect the Vina results, because the own-form CCD retyping diagnostic (oxidized ring → A) left all maps unchanged.

## Files
- phase2b_redox_swap_results.csv — 18 structures × R+, R+_swap, R−
- phase2b_all_poses_metrics.csv — per-pose metrics
- phase2b_summary.json — statistics, verification counts, per-structure records
- phase2b_redox_swap_summary.png / .pdf — figure
- receptors_pdbqt/ — R+_swap receptors and diagnostic receptors
- logs/redox_swap_receptor_preparation_log.json, logs/vina_map_diff_check.json, logs/explicit_C4N_H_map_check.json, logs/vina_runs_log.json
- scripts/01–05
