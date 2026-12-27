import json, pandas as pd
sel = pd.read_csv('structures/selected_structures.csv')
S = json.load(open('datasets/curation_summary.json'))
T = S['targets']
def struct_table():
    lines = ['| Target | PDB | Resolution (Å) | Cofactor | Inhibitor CCD | Inhibitor heavy atoms | Chain | Notes |', '|---|---|---:|---|---|---:|---|---|']
    for _, r in sel.iterrows():
        note = r['method_notes'].split('; WT; ')[-1] if '; WT; ' in r['method_notes'] else ''
        lines.append(f"| {r['target']} | {r['pdb_id']} | {r['resolution_A']:.3f} | {r['cofactor_ccd']} | {r['inhibitor_ccd']} | {r['inhibitor_heavy_atoms']} | {r['chain']} | {note} |")
    return '\n'.join(lines)
mi, ec, hd, ido = T['mtb_inha'], T['ecoli_dhfr'], T['human_dhfr'], T['human_ido1']
md = f"""# Study Design and Protocol — Pan-Cofactor Docking Audit and Scaffold-Split Censored Benchmarking (cofactor-audit v2.0)

Phase 1 deliverable. Every PDB ID, resolution, ligand CCD, ChEMBL count, scaffold count and censoring statistic below was computed from files downloaded from RCSB or from live ChEMBL 37 API responses (ChEMBL_37, released {S['chembl_status']['chembl_release_date']}).

## 1. Working title

**Cofactor retention across NAD(H), NADP(H) and heme enzymes: a pan-target docking audit and scaffold-split censored benchmark of whole-cell and cellular potency (cofactor-audit v2.0)**

Author: Dr. Sathish Kumar Kamaraj, Professor Titular C (Senior grade), CICATA Altamira, Instituto Politécnico Nacional.

## 2. Target journals and separation from the submitted JCIM paper

| Journal | Fit | Note |
|---|---|---|
| Journal of Cheminformatics | Open benchmarking software + multi-target protocol | First choice: methods/software scope, no overlap with JCIM submission |
| Briefings in Bioinformatics | Benchmark review-style methods paper | Good if framed as a general protocol assessment |
| Computers in Biology and Medicine | Applied computational benchmark across disease areas | Acceptable |
| Journal of Chemical Information and Modeling | Best topical fit | Hold until the *S. aureus* FabI JCIM submission has a decision; a second cofactor-docking paper at the same journal while the first is under review invites an incremental-work objection |

Separation rules: do not reuse FabI structures, the FabI ChEMBL set, or FabI figures; cite the FabI paper as the single-target precedent; present v2.0 as the generalization test (3 cofactor classes, 4 targets, 3 biological barriers).

## 3. Systems

| Key | Target | ChEMBL | UniProt | Cofactor | Cellular endpoint |
|---|---|---|---|---|---|
| mtb_inha | *M. tuberculosis* enoyl-ACP reductase InhA | CHEMBL1849 | P9WGR1 | NAD / NAI | *M. tuberculosis* MIC |
| human_dhfr | Human dihydrofolate reductase | CHEMBL202 | P00374 | NDP / NAP | Human cancer cell-line IC50/GI50/EC50 |
| ecoli_dhfr | *E. coli* dihydrofolate reductase | CHEMBL1809 | P0ABQ4 | NDP / NAP | *E. coli* MIC |
| human_ido1 | Human indoleamine 2,3-dioxygenase 1 | CHEMBL4685 | P14902 | HEM | Cellular kynurenine IC50 (on-target) and cell-line potency |

## 4. Hypotheses

- **H1 — General cofactor-stripping failure.** For every target, redocking the crystallographic inhibitor into the cofactor-stripped receptor (R−) recovers the native pose (≤ 2.0 Å RMSD, rank 1) far less often than the cofactor-retained receptor (R+), and R− poses invade the vacated cofactor cavity. Expected to hold for NADH (InhA), NADPH (human and *E. coli* DHFR) and heme (IDO1).
- **H2 — Mechanistic controls.** (a) InhA and DHFR: swapping the cofactor redox form (NAD ↔ NADH; NADP ↔ NADPH) on the same protein backbone leaves Vina maps and poses unchanged if the earlier FabI result generalizes, so any NAD(P)+ vs NAD(P)H score shift is conformational. (b) IDO1: heme removal is tested two ways — steric occlusion of the distal pocket and loss of Fe coordination. The panel deliberately includes five Fe-coordinating inhibitors (9F5R, 9EW0, 9ESC, 7E0T, 8U5I) and one non-coordinating inhibitor (5WHR, PF-06840003), so the audit can separate coordination-dependent from purely steric failure. Vina does not model metal coordination explicitly; this limitation is stated and a coordination-aware check (distance of the coordinating atom to Fe) is reported alongside scores.
- **H3 — Scaffold-split cellular translation.** Under Bemis–Murcko scaffold splits, descriptor models and censored Cox gradient boosting (CoxGB) on the full paired sets (exact + right-censored) outperform raw docking scores for whole-cell MIC (InhA, *E. coli* DHFR) and cellular potency (human DHFR, IDO1). ΔpActivity = pBiochem − pCellular (molar pMIC for bacteria) is evaluated as a barrier-dependent quantity across mycobacterial, Gram-negative and human cancer-cell contexts.
- **H4 — Generalized detector and software.** ΔScore_cof = Score(R−) − Score(R+) detects cofactor-cavity overlap and rank inflation across cofactor classes, released as cofactor-audit v2.0 (open source) with per-target thresholds reported, not assumed from FabI.

## 5. Curated 24-structure holo crystal panel

Selection rules: X-ray, resolution ≤ 2.5 Å (≤ 2.2 Å wherever the target allowed), wild-type protein, intact cofactor, non-covalent drug-like inhibitor in the cofactor-adjacent site, distinct Bemis–Murcko scaffolds where the target offered them, no covalent cofactor adducts (INH-NAD adducts excluded for InhA), no substrates (folate/DHF, Trp). Each downloaded mmCIF was checked: cofactor and inhibitor heavy-atom counts equal the chemical-component formula heavy-atom count, no covalent link from the inhibitor to protein or cofactor, and the inhibitor lies within 4 Å of the cofactor in the chosen chain.

{struct_table()}

Panel caveats (stated, not hidden):
- *E. coli* DHFR has limited chemotype diversity among complete holo+inhibitor structures. 9KZ4 is a trimethoprim–tetramethylrhodamine conjugate (54 heavy atoms); 3QYL (7ME) and 3QYO (Q24) are diaminopyrimidine/quinazoline fragments. Several older *E. coli* DHFR entries were rejected because the nicotinamide portion of NADP is unobserved (e.g. 1RA3, 1RB3, 1RX4, 1RX6, 5UII) or because the construct is a GFP-nanobody fusion (6RUM, 6RUL).
- 8DAI contains methopterin (10-methylfolate), a folate analogue antifolate, with NADP+; it is not folate or DHF.
- IDO1 5WHR is at 2.28 Å, above the 2.2 Å preference but within 2.5 Å; it is kept because it is the non-coordinating control needed for H2.
- Legacy PDB-format files are not available from RCSB for 28IQ, 9KZ4, 9F5R, 9EW0 and 9ESC; mmCIF files are present for all 24.
- 1KMV NADPH is modelled with partial occupancy (minimum 0.70) but all 48 heavy atoms are present. 3QYL ligand 7ME has two alternate conformations (occupancy 0.50 each), both complete.

Files: `structures/<target>/<PDB>.cif` (and `.pdb` where RCSB provides it), `structures/selected_structures.csv`, `structures/selected_structures_verification.json`.

## 6. Curated paired ChEMBL 37 datasets

Processing: parent structures standardized with RDKit (Cleanup + largest fragment); deduplicated by the InChIKey connectivity block; median of exact values; right-censored (`>`, `>=`) records retained with status flags; left-censored-only compounds excluded from paired counts. Biochemical records: assay_type B, IC50/Ki in nM, pBiochem = 9 − log10(nM). MIC converted to µg/mL (nM values converted with the standardized molecular weight); pMIC = −log10(MIC in mol/L). Records flagged "Potential transcription error" were dropped.

| Target | Paired compounds | Exact cellular/MIC | Right-censored cellular/MIC | Unique Bemis–Murcko scaffolds (paired) | On-target / clean cellular subset |
|---|---:|---:|---:|---:|---|
| *M. tuberculosis* InhA | {mi['paired_compounds_total']} | {mi['paired_compounds_exact_MIC']} | {mi['paired_compounds_right_censored_MIC']} | {mi['unique_bemis_murcko_scaffolds_paired']} | MIC endpoint (organism-matched) |
| *E. coli* DHFR | {ec['paired_compounds_total']} | {ec['paired_compounds_exact_MIC']} | {ec['paired_compounds_right_censored_MIC']} | {ec['unique_bemis_murcko_scaffolds_paired']} | MIC endpoint (organism-matched) |
| Human DHFR | {hd['paired_cell_line_F_compounds_total']} | {hd['paired_cell_line_F_exact']} | {hd['paired_cell_line_F_right_censored']} | {hd['unique_bemis_murcko_scaffolds_paired_cell_line_F']} | {hd['clean_human_cancer_subset_compounds']} human cancer-cell growth/cytotoxicity ({hd['clean_human_cancer_subset_exact']} exact, {hd['clean_human_cancer_subset_right_censored']} right-censored, {hd['clean_human_cancer_subset_unique_bemis_murcko_scaffolds']} scaffolds); {hd['defined_line_subset_compounds']} on CCRF-CEM / K562 / MCF7 |
| Human IDO1 | {ido['paired_cell_line_F_compounds_total']} cell-line (assay F) | {ido['paired_cell_line_F_exact']} | {ido['paired_cell_line_F_right_censored']} | {ido['unique_bemis_murcko_scaffolds_paired_cell_line_F']} | {ido['on_target_cellular_kynurenine_subset_compounds_paired_with_enzyme']} cellular kynurenine, paired with an enzyme record ({ido['on_target_cellular_kynurenine_subset_exact']} exact, {ido['on_target_cellular_kynurenine_subset_right_censored']} right-censored, {ido['on_target_cellular_kynurenine_subset_unique_bemis_murcko_scaffolds']} scaffolds) |

Interpretation notes:
- Bacterial pairing requires a usable biochemical record and a usable organism-matched MIC. Counts are lower than the earlier feasibility scan (InhA 150, *E. coli* DHFR 109 parent-ID pairs) because MIC records without standardized units or values, left-censored-only MICs, transcription-error records, and structure-level deduplication were removed. For *E. coli* DHFR, 15 of the earlier pairs have only MIC records with no units.
- IDO1 cellular kynurenine IC50 values are deposited on CHEMBL4685 as assay_type B, not as cell-line assay_type F records. The assay_type F cell-line pairs ({ido['paired_cell_line_F_compounds_total']}) are almost entirely generic cytotoxicity/growth-inhibition assays, so the on-target cellular endpoint for IDO1 is the kynurenine subset ({ido['on_target_cellular_kynurenine_subset_compounds_paired_with_enzyme']} compounds). {ido['cellular_kynurenine_compounds_without_enzyme_record']} further compounds have cellular kynurenine data but no usable enzyme record after removing cellular records from the biochemical set.
- Human DHFR "clean" subset = paired compounds with at least one human cell-line record describing cytotoxicity, viability, growth inhibition or proliferation, or reported as GI50.

Files: `datasets/<target>_paired.csv`, `datasets/<target>_biochem_all_compounds.csv`, `datasets/curation_summary.json`, raw download `datasets/raw/chembl37_raw.json`.

## 7. Planned figures

1. **Figure 1.** Workflow of cofactor-audit v2.0 across the four targets and three cofactor classes.
2. **Figure 2.** Dataset landscape: paired counts, censoring fractions, scaffold distributions, chemical-space overlap between targets.
3. **Figure 3.** R+ vs R− native redocking success and cofactor-cavity invasion per target (24 structures).
4. **Figure 4.** Mechanistic controls: redox swap on identical backbones (InhA, DHFR) and heme Fe coordination vs steric occlusion (IDO1, coordinating vs 5WHR).
5. **Figure 5.** Scaffold-split exact and censored (CoxGB) models of MIC / cellular potency vs docking-only, descriptor-only and combined features; ΔpActivity distributions per barrier.
6. **Figure 6.** ΔScore_cof detector performance across cofactor classes and the cofactor-audit v2.0 package overview.

## 8. Statistical tests

- Paired Wilcoxon signed-rank tests for R+ vs R− redocking RMSD and scores, per target and pooled.
- Scaffold-cluster bootstrap 95% confidence intervals for Spearman ρ, C-index and ROC-AUC.
- Harrell's C-index for censored models; bootstrap comparison of C-index differences between models.
- ROC-AUC with DeLong test (exact subsets) and bootstrap (censored-aware labels) for the ΔScore_cof detector.
- Multiple-testing control by Benjamini–Hochberg across targets.

## 9. Roadmap

- **Phase 2 — Receptor preparation and redocking.** Prepare R+ and R− receptors for all 24 structures (Meeko/Open Babel), define grids on the crystallographic inhibitor, redock with Vina 1.2.7 (fixed seeds, replicates), compute pose RMSD, cavity invasion and ΔScore_cof. Run redox-swap controls for InhA and DHFR and the Fe-distance analysis for IDO1.
- **Phase 3 — Docking screens and modelling.** Dock the paired compound sets into representative R+ receptors per target; build scaffold-split descriptor, docking and combined models; fit CoxGB on exact + right-censored endpoints; compute ΔpActivity.
- **Phase 4 — Detector generalization, package and manuscript.** Evaluate ΔScore_cof across cofactor classes, package cofactor-audit v2.0 with documentation and archived data, draft the manuscript for Journal of Cheminformatics.

## 10. Environment

Python 3.12.16 virtual environment at `/workspace/cofactor_pan_benchmark/py_env`: RDKit 2026.9.3, Vina 1.2.7, Meeko 0.9.0, Open Babel 3.1.0 (openbabel-wheel 3.1.1.23), gemmi 0.7.5, pandas 3.1.2, NumPy 2.5.5, SciPy 1.18.1, scikit-learn 1.10.0, requests 2.34.2. Vina has no wheel for Python 3.13 on this machine (source build fails without Boost headers), hence Python 3.12.
"""
open('STUDY_DESIGN.md', 'w').write(md)
print(len(md))
