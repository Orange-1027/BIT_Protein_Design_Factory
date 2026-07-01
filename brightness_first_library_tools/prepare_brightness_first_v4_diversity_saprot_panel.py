#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""为 v4 Pareto 多来源分析准备一个小型 SaProt diversity panel。"""

from __future__ import annotations

import csv
import shutil
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
V4_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v4"


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_fasta_ids(path: Path) -> list[str]:
    ids: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def main() -> int:
    manifest_rows = read_csv_rows(V4_DIR / "brightness_first_v4_manifest.csv")
    manifest = {row["candidate_id"]: row for row in manifest_rows}
    score_rows = read_csv_rows(V4_DIR / "brightness_lgb_scores.csv")
    scores = {row["candidate_id"]: float(row["brightness_pred"]) for row in score_rows}

    prefiltered_ids = read_fasta_ids(V4_DIR / "brightness_first_v4_prefiltered_238aa.fa")
    mainline_ids = [
        row["candidate_id"]
        for row in manifest_rows
        if row["library_group"] == "mainline_000715_core_extension_v4"
    ]
    companion_ids = sorted(
        [
            row["candidate_id"]
            for row in manifest_rows
            if row["library_group"] == "companion_high_bright_repair_v4"
        ],
        key=lambda candidate_id: scores.get(candidate_id, -999.0),
        reverse=True,
    )[:10]

    ordered_ids: list[str] = []
    for candidate_id in prefiltered_ids + mainline_ids + companion_ids:
        if candidate_id in manifest and candidate_id not in ordered_ids:
            ordered_ids.append(candidate_id)

    output_path = V4_DIR / "brightness_first_v4_diversity_for_saprot.fa"
    if output_path.exists():
        shutil.copy2(output_path, output_path.with_suffix(output_path.suffix + ".bak"))

    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        for candidate_id in ordered_ids:
            row = manifest[candidate_id]
            header = (
                f"{candidate_id} group={row['library_group']} "
                f"brightness={scores.get(candidate_id, float('nan')):.6f} "
                f"mutations={row['mutations_vs_sfgfp']}"
            )
            handle.write(f">{header}\n")
            sequence = row["candidate_sequence"]
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")

    print(f"diversity FASTA = {output_path}")
    print(f"candidate count = {len(ordered_ids)}")
    print(f"mainline count = {len(mainline_ids)}")
    print(f"companion top brightness count = {len(companion_ids)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
