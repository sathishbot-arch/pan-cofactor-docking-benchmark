# Pan-Cofactor Docking and Zero-Leakage Scaffold-Split Benchmark (cofactor-audit v2.0)

Reproducibility package, release **v1.0.0**, for the revised *Journal of Cheminformatics* manuscript

**Cofactor retention across NAD(H), NADP(H), and heme enzymes: a pan-target AutoDock Vina docking audit and scaffold-split censored benchmark of bacterial whole-cell (MIC) and mammalian cellular potency (cofactor-audit v2.0)**

**Author:** Sathish Kumar Kamaraj, Professor Titular C (Senior grade), CICATA Altamira, Instituto Politécnico Nacional, ORCID [0000-0001-5145-6962](https://orcid.org/0000-0001-5145-6962).

**Funding:** SIP-IPN projects SIP-20253452, 20260802 and 20260795. The author also acknowledges the Instituto Politécnico Nacional (IPN), the Secretaría de Ciencia, Humanidades, Tecnología e Innovación (Secihti), and the Secretaría de Educación Pública (SEP), Mexico.

This release includes the Revised v2 reanalysis (`scripts/revision_v2/run_revision_reanalysis.py`, `data/outputs/revision_v2/`) and the point-by-point revision response.

## Overview

The benchmark tests whether retaining the cognate cofactor in the receptor (R+) changes docking outcomes relative to the cofactor-stripped receptor (R−), across three cofactor classes and four targets:

| Key | Target | Cofactor | Cellular / whole-cell endpoint |
|---|---|---|---|
| `mtb_inha` | *Mycobacterium tuberculosis* enoyl-ACP reductase (InhA) | NAD+ | *M. tuberculosis* MIC |
| `human_dhfr` | Human dihydrofolate reductase | NADPH | Human cancer cell-line IC50 / GI50 / EC50 |
| `ecoli_dhfr` | *Escherichia coli* dihydrofolate reductase | NADPH (NADP+ in 8DAI) | *E. coli* MIC |
| `human_ido1` | Human indoleamine 2,3-dioxygenase 1 | Heme | Cellular kynurenine IC50 |

- **Phase 1** — live RCSB PDB candidate scan, selection of 24 curated structures (6 per target), ChEMBL 37 download and curation of paired biochemical / cellular datasets, and the study design.
- **Phase 2** — receptor preparation and native redocking of the crystal ligand into R+ and R− for all 24 structures (AutoDock Vina 1.2.7, exhaustiveness 16, 9 modes, seeds 42, 137 and 2026).
- **Phase 2b (H2)** — opposite-redox cofactor swap controls (R+_swap) for the 18 nicotinamide structures, with Vina map-difference checks.
- **Phase 3 (H4, H3)** — docking of 1,215 paired ChEMBL compounds into one selected receptor per target in R+ and R− (exhaustiveness 8, 3 modes, seed 42), the ΔScore_cof cavity-invasion detector, and the zero-leakage Bemis–Murcko scaffold-split potency benchmark, including ΔpActivity.
- **Revised v2 reanalysis** — reviewer-audit checks on the Phase 2 ligand graphs and seed-to-seed ΔScore_cof noise, extended H4 detector metrics, and the corrected Track B CoxGB scaffold-split benchmark used in the revised manuscript and Supplementary Tables S1–S8.

Sign convention: **ΔScore_cof = Score(R−) − Score(R+)**, in kcal/mol. A positive value means the cofactor-retained receptor scores the ligand more favourably (more negative Vina score).

## Directory layout

```
.
├── README.md
├── LICENSE                      MIT (code); curated data and figures CC-BY-4.0
├── CITATION.cff
├── .zenodo.json
├── .gitignore
├── requirements.txt
├── environment_versions.txt
├── SHA256SUMS.txt               SHA-256 of every file except this checksum file
├── docs/
│   ├── STUDY_DESIGN.md
│   ├── PHASE2_REPORT.md
│   ├── PHASE2B_REPORT.md
│   ├── PHASE3_REPORT.md
│   ├── REVISION_RESPONSE_AND_AUDIT.md
│   └── reference_verification_log.md
├── scripts/
│   ├── phase1/
│   ├── phase2/
│   ├── phase2b/                 includes 02_vina_map_diff.py
│   ├── phase3/
│   ├── revision_v2/run_revision_reanalysis.py
│   └── restore_original_layout.py
├── data/
│   ├── inputs/
│   │   ├── selected_structures.csv
│   │   ├── selected_structures_verification.json
│   │   ├── selected_receptors.json
│   │   ├── curation_summary.json
│   │   ├── boxes/               box_definitions.json and per-structure *_box.txt
│   │   ├── datasets/            8 paired and biochemical ChEMBL CSVs, chembl37_raw.json.gz, IDO1 description files
│   │   ├── structures/curated_24_structures.tar.gz
│   │   └── upstream_feasibility_scan/
│   └── outputs/
│       ├── phase1_logs/
│       ├── phase2/              summary JSON, results CSV, all-poses metrics, report, ligand-preparation log, crystal ligands, docking poses
│       ├── phase2b/             summary JSON, results CSV, all-poses metrics, vina_map_diff_check.json, explicit_C4N_H_map_check.json, report
│       ├── phase3/              phase3_summary.json, phase3_docking_all.csv, per-target docking CSVs, logs/, docking_raw_jsonl.tar.gz, docking_poses_pdbqt.tar.gz
│       └── revision_v2/         revision_reanalysis_summary.json, Supplementary_Tables_Revised_v2.xlsx
├── figures/
│   ├── Figure1_Phase2_Redocking.png
│   ├── Figure2_Phase2b_RedoxSwap.png
│   ├── Figure3_Phase3_H4_Detector.png
│   └── Figure4_Phase3_H3_Scaffold_Benchmark_v2.png
└── manuscript/                  Revised v2 manuscript (.md and .docx), references.bib, vancouver_refs_v2.txt
```

`data/inputs/structures/curated_24_structures.tar.gz` contains the 24 curated PDB entries as 43 files: mmCIF for all 24, plus PDB format where RCSB provides it. 9ESC, 9EW0, 9F5R, 9KZ4 and 28IQ are mmCIF only.

## Software environment

The analysis ran on Debian GNU/Linux 13 (x86_64) with CPython 3.12.16. There was no GPU.

| Component | Version |
|---|---|
| Python | 3.12.16 |
| AutoDock Vina (Python package) | 1.2.7 |
| RDKit | 2026.9.3 |
| Meeko | 0.9.0 |
| Open Babel | 3.1.0 (openbabel-wheel 3.1.1.23) |
| gemmi | 0.7.5 |
| pandas | 3.1.2 |
| NumPy | 2.5.5 |
| SciPy | 1.18.1 |
| scikit-learn | 1.10.0 |
| XGBoost | 3.5.0 |
| matplotlib | 3.11.2 |
| requests | 2.34.2 |

```bash
python3.12 -m venv py_env
py_env/bin/pip install -r requirements.txt
```

Create `py_env` inside the restored working directory, because the preparation scripts call `py_env/bin/obabel` and `py_env/bin/mk_prepare_ligand.py`.

## Reproducing the analysis

The archived scripts contain the absolute path `/workspace/cofactor_pan_benchmark`. `scripts/restore_original_layout.py` unpacks the compact archives, rebuilds the original working layout, and rewrites that path to the directory you choose:

```bash
python scripts/restore_original_layout.py /path/to/cofactor_pan_benchmark
cd /path/to/cofactor_pan_benchmark
python3.12 -m venv py_env && py_env/bin/pip install -r requirements.txt
```

The restored layout is:

```
cofactor_pan_benchmark/
├── STUDY_DESIGN.md
├── scripts/                 Phase 1 scripts
├── structures/              24 curated structures (unpacked)
├── datasets/                curated ChEMBL datasets and raw/chembl37_raw.json
├── logs/                    Phase 1 logs
├── upstream_feasibility_scan/
├── phase2_redocking/
├── phase2b_redox_swap/
├── phase3_benchmark/        includes unpacked docking/raw JSONL and docking/poses
└── manuscript_revised/      revision reanalysis script and archived v2 outputs
```

Run every command below from the restored working directory. Steps that download from RCSB or the ChEMBL API need internet access and reproduce the database state at download time, which can differ from the archived snapshot (ChEMBL 37, released 2026-05-01). To reproduce the reported numbers exactly, start from the archived inputs and outputs.

The 352 downloaded PDB candidate structures used only during the Phase 1 scan are not in this compact release. They are regenerated by `scripts/02_download_candidates.py`. The curated 24 structures are included.

### Phase 1 — structures, datasets, study design

```bash
py_env/bin/python scripts/01_pdb_candidates.py
py_env/bin/python scripts/02_download_candidates.py
py_env/bin/python scripts/03_analyze_candidates.py
py_env/bin/python scripts/04_completeness.py
py_env/bin/python scripts/05_selected_structures.py
py_env/bin/python scripts/10_chembl_download.py
py_env/bin/python scripts/11_curate_datasets.py
py_env/bin/python scripts/20_write_study_design.py
```

### Phase 2 — receptor preparation and native redocking

```bash
py_env/bin/python phase2_redocking/scripts/01_prepare_receptors.py
py_env/bin/python phase2_redocking/scripts/02_prepare_ligands.py
py_env/bin/python phase2_redocking/scripts/03_define_boxes.py
py_env/bin/python phase2_redocking/scripts/04_run_vina.py
py_env/bin/python phase2_redocking/scripts/05_analyze.py
py_env/bin/python phase2_redocking/scripts/06_figure.py
```

### Phase 2b — opposite-redox cofactor swap controls

```bash
py_env/bin/python phase2b_redox_swap/scripts/01_prepare_redox_swap_receptors.py
py_env/bin/python phase2b_redox_swap/scripts/02_vina_map_diff.py
py_env/bin/python phase2b_redox_swap/scripts/03_run_vina_swap.py
py_env/bin/python phase2b_redox_swap/scripts/04_analyze.py
py_env/bin/python phase2b_redox_swap/scripts/05_figure.py
```

### Phase 3 — pan-cofactor screen, invasion detector, scaffold-split benchmark

```bash
py_env/bin/python phase3_benchmark/scripts/01_prepare_ligands.py
py_env/bin/python phase3_benchmark/scripts/02_dock.py
py_env/bin/python phase3_benchmark/scripts/02b_dock_selenium.py
py_env/bin/python phase3_benchmark/scripts/03_collect_docking.py
py_env/bin/python phase3_benchmark/scripts/04_analysis.py
py_env/bin/python phase3_benchmark/scripts/00_clean_phase2_figures.py
py_env/bin/python phase3_benchmark/scripts/05_figures_detector.py
py_env/bin/python phase3_benchmark/scripts/06_figures_scaffold.py
```

`02_dock.py` appends finished jobs to `phase3_benchmark/docking/raw/<target>_<condition>.jsonl` and skips jobs already present.

### Revised v2 reanalysis

```bash
py_env/bin/python manuscript_revised/run_revision_reanalysis.py
```

This reads `phase2_redocking/phase2_redocking_results.csv`, `phase2_redocking/logs/ligand_preparation_log.json`, the Phase 2 crystal ligands and seed-42 R+ poses, `phase3_benchmark/phase3_docking_all.csv`, and the paired ChEMBL CSVs. It writes `manuscript_revised/revision_reanalysis_summary.json`. The archived result of this run is `data/outputs/revision_v2/revision_reanalysis_summary.json`.

Re-running docking overwrites archived outputs in the working directory. Work on a copy if you want to keep the archived results unchanged.

## Data and exclusion notes

- Structures come from the RCSB Protein Data Bank; bioactivity data come from ChEMBL 37 (released 2026-05-01). The raw ChEMBL responses are stored gzip-compressed as `data/inputs/datasets/chembl37_raw.json.gz` (about 4.7 MiB; the uncompressed JSON is about 77 MiB). The restore script writes the uncompressed file to `datasets/raw/chembl37_raw.json`.
- One receptor per target was used in Phase 3: *Mtb* InhA 4D0S, *E. coli* DHFR 3QYO, human DHFR 3GHW and human IDO1 7E0T (`data/inputs/selected_receptors.json`).
- Phase 3 has 1,215 paired compound rows (1,209 unique structures, because some DHFR ligands occur in both the human and *E. coli* sets). 1,211 were docked successfully in both R+ and R−.
- **Four boron-containing compounds were excluded from every docking-score analysis** because AutoDock Vina does not accept boron atom types. Boron was not replaced by another element. They are *Mtb* InhA RQCGOVKSYFGMTG (CHEMBL5190515), human DHFR ONOSXQXDILCQLT (CHEMBL157117), and human IDO1 LFPCCUGOPWWQQV (CHEMBL4635512) and NIRSZJKISIXDDH (CHEMBL4644195). These four have exact biochemical and exact cellular/MIC values, so they remain in the ΔpActivity distributions, which use experimental endpoints only.
- **Two selenium-containing human IDO1 ligands, TWAZFNIRSNDUNZ and IOVBTKAYZUMLGK, were included.** They were prepared with Open Babel and docked into 7E0T in both R+ and R−; both runs succeeded.
- **The Phase 2b AutoDock affinity maps are omitted.** `phase2b_redox_swap/logs/vina_maps_check/` originally held 1,800 regenerable `.map` files (about 2.6 GiB). They are intermediate grids, not results. The numerical outcome of the map-difference check is archived as `data/outputs/phase2b/vina_map_diff_check.json`. Regenerate the maps from the restored working directory with:

```bash
py_env/bin/python phase2b_redox_swap/scripts/02_vina_map_diff.py
```

- Vina scores are scoring-function values in kcal/mol, not experimental binding free energies.

## Integrity

```bash
sha256sum -c SHA256SUMS.txt
```

`SHA256SUMS.txt` lists every file in this release except itself.

## License

Code is released under the MIT License. Curated datasets, tables and figures are released under the Creative Commons Attribution 4.0 International License (CC-BY-4.0). See `LICENSE`. Structures from the RCSB PDB and records from ChEMBL remain subject to the terms of those sources (PDB data are CC0; ChEMBL data are CC-BY-SA 3.0).

## Citation

See `CITATION.cff` and `.zenodo.json`. Release version: v1.0.0. The Zenodo DOI is assigned when the archive is deposited.
