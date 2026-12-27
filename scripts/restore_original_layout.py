#!/usr/bin/env python3
"""Rebuild the original cofactor-audit v2.0 working layout from this compact release.

Usage:
    python scripts/restore_original_layout.py DEST [--force]

DEST is created if needed. The archived scripts contain the absolute path
/workspace/cofactor_pan_benchmark; in the restored copy of each script that
path is rewritten to the absolute path of DEST. The archived scripts in this
repository are not modified.

This release stores the 24 curated structures, the raw ChEMBL 37 JSON, the
Phase 3 JSONL checkpoints and the Phase 3 docked poses as archives. This
script unpacks them into the original locations.

scripts/phase1/01_pdb_candidates.py originally read
/workspace/cofactor_followup_scan/feasibility_scan.json. That file is stored in
data/inputs/upstream_feasibility_scan/ and is restored to
DEST/upstream_feasibility_scan/, and the restored script is pointed there.
"""
import argparse
import gzip
import os
import shutil
import sys
import tarfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OLD_BASE = "/workspace/cofactor_pan_benchmark"
OLD_SCAN = "/workspace/cofactor_followup_scan/feasibility_scan.json"


def copy_tree(src, dst):
    if not os.path.exists(src):
        raise SystemExit(f"missing in repository: {src}")
    shutil.copytree(src, dst, dirs_exist_ok=True, copy_function=shutil.copy2)


def copy_file(src, dst):
    os.makedirs(os.path.dirname(dst) or ".", exist_ok=True)
    shutil.copy2(src, dst)


def extract_tar(archive, dest):
    if not os.path.isfile(archive):
        raise SystemExit(f"missing in repository: {archive}")
    os.makedirs(dest, exist_ok=True)
    with tarfile.open(archive, "r:gz") as tf:
        tf.extractall(dest, filter="data")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dest")
    ap.add_argument("--force", action="store_true", help="allow DEST to exist and be non-empty")
    args = ap.parse_args()
    dest = os.path.abspath(args.dest)
    if os.path.abspath(dest) == REPO or dest.startswith(REPO + os.sep):
        raise SystemExit("DEST must be outside the repository")
    if os.path.isdir(dest) and os.listdir(dest) and not args.force:
        raise SystemExit(f"{dest} is not empty; pass --force to write into it")
    os.makedirs(dest, exist_ok=True)

    j = lambda *p: os.path.join(REPO, *p)
    d = lambda *p: os.path.join(dest, *p)

    copy_file(j("docs", "STUDY_DESIGN.md"), d("STUDY_DESIGN.md"))
    copy_file(j("requirements.txt"), d("requirements.txt"))

    extract_tar(j("data", "inputs", "structures", "curated_24_structures.tar.gz"), d("structures"))
    for name in ("selected_structures.csv", "selected_structures_verification.json"):
        copy_file(j("data", "inputs", name), d("structures", name))

    os.makedirs(d("datasets"), exist_ok=True)
    for name in sorted(os.listdir(j("data", "inputs", "datasets"))):
        src = j("data", "inputs", "datasets", name)
        if name == "chembl37_raw.json.gz":
            os.makedirs(d("datasets", "raw"), exist_ok=True)
            with gzip.open(src, "rb") as fin, open(d("datasets", "raw", "chembl37_raw.json"), "wb") as fout:
                shutil.copyfileobj(fin, fout)
        elif name.startswith("ido1_"):
            os.makedirs(d("datasets", "raw"), exist_ok=True)
            copy_file(src, d("datasets", "raw", name))
        else:
            copy_file(src, d("datasets", name))
    copy_file(j("data", "inputs", "curation_summary.json"), d("datasets", "curation_summary.json"))

    copy_tree(j("data", "inputs", "upstream_feasibility_scan"), d("upstream_feasibility_scan"))
    copy_tree(j("data", "outputs", "phase1_logs"), d("logs"))
    copy_tree(j("scripts", "phase1"), d("scripts"))

    copy_tree(j("data", "outputs", "phase2"), d("phase2_redocking"))
    copy_tree(j("data", "inputs", "boxes"), d("phase2_redocking", "boxes"))
    copy_tree(j("scripts", "phase2"), d("phase2_redocking", "scripts"))
    copy_file(j("docs", "PHASE2_REPORT.md"), d("phase2_redocking", "PHASE2_REPORT.md"))

    copy_tree(j("data", "outputs", "phase2b"), d("phase2b_redox_swap"))
    # archived map-check JSON files lived under logs/ in the original layout
    os.makedirs(d("phase2b_redox_swap", "logs"), exist_ok=True)
    for name in ("vina_map_diff_check.json", "explicit_C4N_H_map_check.json"):
        src = d("phase2b_redox_swap", name)
        if os.path.isfile(src):
            shutil.move(src, d("phase2b_redox_swap", "logs", name))
    copy_tree(j("scripts", "phase2b"), d("phase2b_redox_swap", "scripts"))
    copy_file(j("docs", "PHASE2B_REPORT.md"), d("phase2b_redox_swap", "PHASE2B_REPORT.md"))

    copy_tree(j("data", "outputs", "phase3"), d("phase3_benchmark"))
    raw_archive = d("phase3_benchmark", "docking_raw_jsonl.tar.gz")
    poses_archive = d("phase3_benchmark", "docking_poses_pdbqt.tar.gz")
    extract_tar(raw_archive, d("phase3_benchmark", "docking"))
    extract_tar(poses_archive, d("phase3_benchmark", "docking"))
    os.remove(raw_archive)
    os.remove(poses_archive)
    # per-target docking CSVs were stored in docking/ in the original layout
    os.makedirs(d("phase3_benchmark", "docking"), exist_ok=True)
    for name in sorted(os.listdir(d("phase3_benchmark"))):
        if name.endswith("_docking.csv"):
            shutil.move(d("phase3_benchmark", name), d("phase3_benchmark", "docking", name))
    copy_file(j("data", "inputs", "selected_receptors.json"), d("phase3_benchmark", "selected_receptors.json"))
    copy_tree(j("scripts", "phase3"), d("phase3_benchmark", "scripts"))
    copy_file(j("docs", "PHASE3_REPORT.md"), d("phase3_benchmark", "PHASE3_REPORT.md"))

    os.makedirs(d("manuscript_revised"), exist_ok=True)
    copy_file(j("scripts", "revision_v2", "run_revision_reanalysis.py"), d("manuscript_revised", "run_revision_reanalysis.py"))
    copy_tree(j("data", "outputs", "revision_v2"), d("manuscript_revised"))
    if os.path.isdir(j("manuscript")):
        copy_tree(j("manuscript"), d("manuscript_revised", "manuscript_snapshot"))

    new_base = dest.replace("\\", "/")
    new_scan = new_base + "/upstream_feasibility_scan/feasibility_scan.json"
    changed = 0
    for root, dirs, files in os.walk(dest):
        dirs[:] = [x for x in dirs if x != "py_env"]
        for f in files:
            if not f.endswith(".py"):
                continue
            p = os.path.join(root, f)
            text = open(p, encoding="utf-8").read()
            new = text.replace(OLD_BASE, new_base).replace(OLD_SCAN, new_scan)
            if new != text:
                open(p, "w", encoding="utf-8").write(new)
                changed += 1
    print(f"Restored original layout to {dest}")
    print(f"Rewrote absolute paths in {changed} Python files")


if __name__ == "__main__":
    sys.exit(main())
