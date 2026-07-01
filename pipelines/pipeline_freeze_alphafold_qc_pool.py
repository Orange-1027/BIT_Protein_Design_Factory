#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""冻结一组 AlphaFold/QC 候选基准盘。

本脚本只从已有 top700 + SaProt 合并结果和 benchmark manifest 中读取序列，
不手写序列、不突变、不重新标准化。输出的 FASTA/manifest 用作后续 AF/QC
基准盘和 round2 local hill-climb 的固定输入。
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import (  # noqa: E402
    SFGFP_TAIL_MOTIF,
    STANDARD_AA_PATTERN,
    write_fasta_records,
)


RUN_DIR = PROJECT_ROOT / "notebook_pipeline_run"
DEFAULT_TOP700_MERGED_CSV = RUN_DIR / "saprot_top700_brightness_prefiltered" / "top700_brightness_saprot_merged.csv"
DEFAULT_BENCHMARK_MANIFEST = RUN_DIR / "brightness_benchmark_passthrough" / "brightness_benchmark_passthrough_manifest.csv"
DEFAULT_OUTPUT_DIR = RUN_DIR / "alphafold_qc_frozen_pool_round1"

DEFAULT_FROZEN_IDS = (
    "brightness_first_v2_000068",
    "brightness_first_v2_000013",
    "brightness_first_v2_000018",
    "brightness_first_v2_000035",
    "brightness_first_v2_000715",
    "std_sfgfp_238_1118",
    "std_sfgfp_238_0930",
    "std_sfgfp_238_0883",
)

RECOMMENDED_ROLES = {
    "brightness_first_v2_000068": "highest_brightness_control",
    "brightness_first_v2_000013": "balanced_mainline",
    "brightness_first_v2_000018": "stable_high_brightness",
    "brightness_first_v2_000035": "stability_guard",
    "brightness_first_v2_000715": "mainline_stability_chassis",
    "std_sfgfp_238_1118": "high_brightness_axis_N39Y_I128S",
    "std_sfgfp_238_0930": "F145Y_K158R_compatibility_probe",
    "std_sfgfp_238_0883": "K158R_stability_probe",
}

MANIFEST_FIELDS = [
    "frozen_id",
    "requested_id",
    "Seq_ID",
    "original_id",
    "source",
    "source_group",
    "PredictedBrightness",
    "PLL",
    "PLL_per_residue",
    "Mutations",
    "Mutation_Count",
    "Sequence",
    "sequence_length",
    "starts_with_m",
    "tyg_intact",
    "c_terminal_tail_ok",
    "standard_238_ok",
    "forbidden_core_acidic_ok",
    "candidate_unique",
    "sequence_unique",
    "recommended_role",
    "frozen_type",
    "notes",
]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv_rows(path: Path, fieldnames: Sequence[str], rows: Iterable[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def compact_sequence(sequence: object) -> str:
    return "".join(str(sequence or "").split()).upper()


def clean_float(value: object) -> str:
    text = str(value or "").strip()
    if not text or text.lower() == "nan":
        return ""
    try:
        number = float(text)
    except ValueError:
        return text
    if math.isnan(number):
        return ""
    return f"{number:.6f}"


def sequence_checks(sequence: str) -> dict[str, object]:
    return {
        "sequence_length": len(sequence),
        "starts_with_m": sequence.startswith("M"),
        "tyg_intact": len(sequence) >= 67 and sequence[64:67] == "TYG",
        "c_terminal_tail_ok": sequence.endswith(SFGFP_TAIL_MOTIF),
        "standard_238_ok": len(sequence) == 238 and STANDARD_AA_PATTERN.fullmatch(sequence) is not None,
        "forbidden_core_acidic_ok": all(
            len(sequence) < position or sequence[position - 1] not in {"D", "E"}
            for position in (145, 148, 206)
        ),
    }


def frozen_output_paths(output_dir: Path) -> tuple[Path, Path, Path]:
    return (
        output_dir / "alphafold_qc_frozen_pool.fa",
        output_dir / "alphafold_qc_frozen_pool_manifest.csv",
        output_dir / "alphafold_qc_frozen_pool_summary.md",
    )


def validate_frozen_rows(rows: list[dict[str, object]]) -> list[str]:
    """重新计算 frozen pool QC 字段，避免复用旧 manifest 时信任陈旧布尔列。"""

    for row in rows:
        sequence = compact_sequence(row.get("Sequence"))
        row["Sequence"] = sequence
        row.update(sequence_checks(sequence))
    apply_uniqueness_flags(rows)
    return [
        str(row.get("requested_id") or row.get("Seq_ID") or "")
        for row in rows
        if not (
            row["standard_238_ok"]
            and row["starts_with_m"]
            and row["tyg_intact"]
            and row["c_terminal_tail_ok"]
            and row["forbidden_core_acidic_ok"]
            and row["candidate_unique"]
            and row["sequence_unique"]
        )
    ]


def load_existing_frozen_pool_summary(
    output_dir: Path,
    frozen_ids: Sequence[str],
) -> dict[str, object] | None:
    """当上游临时表已清理时，复用已经写出的 frozen pool 三件套。"""

    fasta_path, manifest_path, summary_path = frozen_output_paths(output_dir)
    if not (fasta_path.is_file() and manifest_path.is_file() and summary_path.is_file()):
        return None

    rows: list[dict[str, object]] = [dict(row) for row in read_csv_rows(manifest_path)]
    requested_ids = [str(row.get("requested_id") or "") for row in rows]
    if requested_ids != list(frozen_ids):
        return None
    if validate_frozen_rows(rows):
        return None

    return {
        "candidate_count": len(rows),
        "requested_ids": requested_ids,
        "fasta": str(fasta_path),
        "manifest": str(manifest_path),
        "summary": str(summary_path),
        "reused_existing": True,
    }


def row_matches_request(row: dict[str, str], requested_id: str) -> bool:
    seq_id = str(row.get("Seq_ID") or "").strip()
    original_id = str(row.get("original_id") or "").strip()
    return requested_id in {seq_id, original_id}


def load_requested_rows(top700_merged_csv: Path, frozen_ids: Sequence[str]) -> list[dict[str, object]]:
    rows = read_csv_rows(top700_merged_csv)
    if not rows:
        raise FileNotFoundError(f"top700 合并表不存在或为空：{top700_merged_csv}")

    selected: list[dict[str, object]] = []
    for index, requested_id in enumerate(frozen_ids, start=1):
        matches = [row for row in rows if row_matches_request(row, requested_id)]
        if not matches:
            raise ValueError(f"冻结基准盘缺少候选：{requested_id}")
        if len(matches) > 1:
            raise ValueError(f"冻结基准盘候选匹配不唯一：{requested_id} -> {len(matches)} rows")
        row = dict(matches[0])
        sequence = compact_sequence(row.get("Sequence"))
        checks = sequence_checks(sequence)
        frozen_id = f"frozen_afqc_round1_{index:04d}"
        selected.append(
            {
                "frozen_id": frozen_id,
                "requested_id": requested_id,
                "Seq_ID": str(row.get("Seq_ID") or ""),
                "original_id": str(row.get("original_id") or ""),
                "source": str(row.get("source") or ""),
                "source_group": str(row.get("source_group") or ""),
                "PredictedBrightness": clean_float(row.get("PredictedBrightness")),
                "PLL": clean_float(row.get("PLL")),
                "PLL_per_residue": clean_float(row.get("PLL_per_residue")),
                "Mutations": str(row.get("Mutations") or ""),
                "Mutation_Count": str(row.get("Mutation_Count") or ""),
                "Sequence": sequence,
                **checks,
                "candidate_unique": True,
                "sequence_unique": True,
                "recommended_role": RECOMMENDED_ROLES.get(requested_id, "frozen_baseline"),
                "frozen_type": "immutable_frozen_baseline",
                "notes": "不可变 frozen baseline；仅作为 AF/QC 和 round2 parent，不在本脚本中突变。",
            }
        )
    return selected


def apply_uniqueness_flags(rows: list[dict[str, object]]) -> None:
    candidate_counts: dict[str, int] = {}
    sequence_counts: dict[str, int] = {}
    for row in rows:
        candidate_counts[str(row["Seq_ID"])] = candidate_counts.get(str(row["Seq_ID"]), 0) + 1
        sequence_counts[str(row["Sequence"])] = sequence_counts.get(str(row["Sequence"]), 0) + 1
    for row in rows:
        row["candidate_unique"] = candidate_counts[str(row["Seq_ID"])] == 1
        row["sequence_unique"] = sequence_counts[str(row["Sequence"])] == 1


def fasta_header(row: dict[str, object]) -> str:
    mutation_text = str(row.get("Mutations") or "WT").replace(" ", "_")
    return (
        f"{row['frozen_id']} source=alphafold_qc_frozen_pool_round1 "
        f"source_seq_id={row['Seq_ID']} original_id={row['original_id']} "
        f"recommended_role={row['recommended_role']} "
        f"predicted_brightness={row['PredictedBrightness']} PLL={row['PLL']} "
        f"mutations={mutation_text}"
    )


def write_summary(path: Path, rows: Sequence[dict[str, object]], source_csv: Path) -> None:
    role_lines = "\n".join(
        f"- `{row['requested_id']}` -> `{row['frozen_id']}`: {row['recommended_role']}, "
        f"brightness={row['PredictedBrightness']}, PLL={row['PLL']}, mutations={row['Mutations']}"
        for row in rows
    )
    all_checks_ok = all(
        bool(row["standard_238_ok"])
        and bool(row["starts_with_m"])
        and bool(row["tyg_intact"])
        and bool(row["c_terminal_tail_ok"])
        and bool(row["forbidden_core_acidic_ok"])
        for row in rows
    )
    text = f"""# AlphaFold/QC frozen baseline pool round1

## Summary

- source_csv: `{source_csv}`
- candidate_count: {len(rows)}
- all_core_checks_ok: {all_checks_ok}
- frozen_type: immutable_frozen_baseline

## Frozen candidates

{role_lines}
"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def build_alphafold_qc_frozen_pool(
    *,
    top700_merged_csv: Path = DEFAULT_TOP700_MERGED_CSV,
    benchmark_manifest: Path = DEFAULT_BENCHMARK_MANIFEST,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    frozen_ids: Sequence[str] = DEFAULT_FROZEN_IDS,
) -> dict[str, object]:
    # benchmark_manifest 是显式输入依赖：存在性检查可以防止 benchmark passthrough 尚未生成时误冻结。
    if not benchmark_manifest.is_file():
        raise FileNotFoundError(f"benchmark passthrough manifest 不存在：{benchmark_manifest}")

    try:
        rows = load_requested_rows(top700_merged_csv, frozen_ids)
    except FileNotFoundError:
        existing_summary = load_existing_frozen_pool_summary(output_dir, frozen_ids)
        if existing_summary is not None:
            return existing_summary
        raise

    failures = validate_frozen_rows(rows)
    if failures:
        raise ValueError(f"冻结基准盘 QC 未通过：{failures}")

    output_dir.mkdir(parents=True, exist_ok=True)
    fasta_path, manifest_path, summary_path = frozen_output_paths(output_dir)

    write_fasta_records(fasta_path, [(fasta_header(row), str(row["Sequence"])) for row in rows])
    write_csv_rows(manifest_path, MANIFEST_FIELDS, rows)
    write_summary(summary_path, rows, top700_merged_csv)

    return {
        "candidate_count": len(rows),
        "requested_ids": list(frozen_ids),
        "fasta": str(fasta_path),
        "manifest": str(manifest_path),
        "summary": str(summary_path),
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--top700-merged-csv", type=Path, default=DEFAULT_TOP700_MERGED_CSV)
    parser.add_argument("--benchmark-manifest", type=Path, default=DEFAULT_BENCHMARK_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_alphafold_qc_frozen_pool(
        top700_merged_csv=args.top700_merged_csv,
        benchmark_manifest=args.benchmark_manifest,
        output_dir=args.output_dir,
    )
    print(summary)


if __name__ == "__main__":
    main()
