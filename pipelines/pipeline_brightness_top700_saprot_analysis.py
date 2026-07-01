#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""构建 brightness top700 SaProt 补跑面板，并合并分析旧/新 SaProt 结果。

设计要点：
- canonical top700 始终包含 benchmark passthrough 六条；
- 已有 top200 SaProt 结果按 Seq_ID 或 sequence 复用，不重复评分；
- 只把未评分候选写入 supplemental FASTA，供 SaProt 补跑约 500 条；
- 分析阶段以 canonical top700 为准，而不是只看补跑子集。
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Iterable, Sequence

import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from pipelines.pipeline_brightness_benchmark_passthrough import (  # noqa: E402
    CSV_SOURCES as BENCHMARK_CSV_SOURCES,
    DEFAULT_OUTPUT_DIR as BENCHMARK_OUTPUT_DIR,
    DEFAULT_SEED_IDS,
    build_brightness_benchmark_passthrough,
)
from bit_protein_design.sfgfp_standardization import (  # noqa: E402
    SFGFP_TAIL_MOTIF,
    STANDARD_AA_PATTERN,
    read_fasta_records,
    write_fasta_records,
)


RUN_DIR = PROJECT_ROOT / "notebook_pipeline_run"
DEFAULT_OUTPUT_DIR = RUN_DIR / "saprot_top700_brightness_prefiltered"
DEFAULT_BRIGHTNESS_CSV = RUN_DIR / "brightness_screening" / "brightness_lgb_scores.csv"
DEFAULT_EXISTING_SAPROT_CSV = (
    RUN_DIR / "saprot_outputs_standardized_238_brightness_prefiltered" / "saprot_scores.csv"
)
DEFAULT_BENCHMARK_MANIFEST = BENCHMARK_OUTPUT_DIR / "brightness_benchmark_passthrough_manifest.csv"

TOP700_FASTA_NAME = "brightness_prefiltered_top700_238aa.fa"
TOP700_MANIFEST_NAME = "brightness_prefiltered_top700_manifest.csv"
SOURCE_DISTRIBUTION_NAME = "brightness_prefiltered_top700_source_distribution.csv"
SUPPLEMENTAL_FASTA_NAME = "brightness_prefiltered_top700_supplemental_unscored.fa"
SUPPLEMENTAL_MANIFEST_NAME = "brightness_prefiltered_top700_supplemental_manifest.csv"

TOP700_MANIFEST_FIELDS = [
    "top700_rank",
    "Seq_ID",
    "original_id",
    "source",
    "source_group",
    "source_family",
    "source_id",
    "Header",
    "Mutations",
    "Mutation_Count",
    "Hotspot_Count",
    "Elite_Count",
    "Sequence",
    "PredictedBrightness",
    "Brightness_Rank",
    "In_Exclusion_List",
    "is_benchmark_passthrough",
    "already_scored",
    "score_reuse_source_seq_id",
    "score_reuse_mode",
    "sequence_length",
    "starts_with_m",
    "tyg_intact",
    "c_terminal_tail_ok",
    "standard_238_ok",
    "notes",
]


def compact_sequence(sequence: object) -> str:
    return re.sub(r"\s+", "", str(sequence or "")).upper()


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def truthy(value: object) -> bool:
    text = str(value).strip().lower()
    return text in {"true", "1", "yes", "y"}


def parse_header_value(header: object, key: str) -> str:
    match = re.search(rf"(?:^|\s){re.escape(key)}=([^\s]+)", str(header or ""))
    return match.group(1) if match else ""


def sequence_checks(sequence: str) -> dict[str, bool]:
    return {
        "sequence_length": len(sequence),
        "starts_with_m": sequence.startswith("M"),
        "tyg_intact": len(sequence) >= 67 and sequence[64:67] == "TYG",
        "c_terminal_tail_ok": sequence.endswith(SFGFP_TAIL_MOTIF),
        "standard_238_ok": len(sequence) == 238 and STANDARD_AA_PATTERN.fullmatch(sequence) is not None,
    }


def source_family(source: str) -> str:
    source_lower = str(source or "").lower()
    if source_lower == "brightness_benchmark_passthrough":
        return "brightness_benchmark_passthrough"
    if source_lower == "brightness_local_hillclimb":
        return "brightness_local_hillclimb"
    if source_lower == "mpnn_2b3p":
        return "mpnn_2b3p"
    if source_lower == "mpnn_5jzl":
        return "mpnn_5jzl"
    if source_lower == "esm3_structure_only":
        return "esm3_structure_only"
    if source_lower.startswith("esm3_smart_mask"):
        return "esm3_smart_mask"
    return source or "unknown"


def source_group(source: str, header: str, source_id: str = "") -> str:
    family = source_family(source)
    if family == "brightness_benchmark_passthrough":
        return f"benchmark_passthrough:{source_id or parse_header_value(header, 'source_id') or 'unknown'}"
    if family == "brightness_local_hillclimb":
        return f"local_hillclimb:{parse_header_value(header, 'parent_id') or 'unknown_seed'}"
    if family == "esm3_smart_mask":
        return "esm3_smart_mask"
    return family


def load_brightness_rows(path: Path) -> list[dict[str, object]]:
    required = {"Seq_ID", "Header", "Mutations", "Sequence", "PredictedBrightness", "Brightness_Rank", "In_Exclusion_List"}
    rows = read_csv_rows(path)
    if not rows:
        raise FileNotFoundError(f"亮度 CSV 为空或不存在：{path}")
    missing = required - set(rows[0])
    if missing:
        raise ValueError(f"亮度 CSV 缺少列：{sorted(missing)}")

    normalized: list[dict[str, object]] = []
    for row in rows:
        header = str(row.get("Header") or "")
        source = parse_header_value(header, "source") or "unknown"
        sequence = compact_sequence(row.get("Sequence"))
        normalized.append(
            {
                "Seq_ID": str(row.get("Seq_ID") or "").strip(),
                "original_id": str(row.get("Seq_ID") or "").strip(),
                "source": source,
                "source_id": "",
                "Header": header,
                "Mutations": str(row.get("Mutations") or ""),
                "Mutation_Count": row.get("Mutation_Count", ""),
                "Hotspot_Count": row.get("Hotspot_Count", ""),
                "Elite_Count": row.get("Elite_Count", ""),
                "Sequence": sequence,
                "PredictedBrightness": float(row.get("PredictedBrightness")),
                "Brightness_Rank": int(float(row.get("Brightness_Rank"))),
                "In_Exclusion_List": truthy(row.get("In_Exclusion_List")),
                "is_benchmark_passthrough": False,
                "notes": "brightness_eligible_candidate",
            }
        )
    return normalized


def load_benchmark_brightness_hints() -> dict[str, dict[str, object]]:
    """从 v2/v3 历史亮度 CSV 按 source_id 回填 benchmark 的原始亮度分数。"""

    hints: dict[str, dict[str, object]] = {}
    for path in BENCHMARK_CSV_SOURCES:
        for row in read_csv_rows(path):
            source_id = str(row.get("candidate_id") or row.get("Seq_ID") or "").strip()
            if source_id not in DEFAULT_SEED_IDS or source_id in hints:
                continue
            brightness_text = row.get("brightness_pred") or row.get("brightness") or row.get("PredictedBrightness")
            if brightness_text in (None, ""):
                continue
            rank_text = row.get("brightness_rank") or row.get("Brightness_Rank") or ""
            try:
                brightness_value = float(brightness_text)
            except ValueError:
                continue
            hints[source_id] = {
                "PredictedBrightness": brightness_value,
                "Brightness_Rank": int(float(rank_text)) if str(rank_text).strip() else "",
                "brightness_source_file": str(path),
            }
    return hints


def load_benchmark_rows(manifest_path: Path, brightness_rows: Sequence[dict[str, object]]) -> list[dict[str, object]]:
    if not manifest_path.is_file():
        build_brightness_benchmark_passthrough(output_dir=manifest_path.parent)
    rows = read_csv_rows(manifest_path)
    if len(rows) != len(DEFAULT_SEED_IDS):
        raise ValueError(f"benchmark manifest 应有 {len(DEFAULT_SEED_IDS)} 条，实际 {len(rows)} 条：{manifest_path}")

    brightness_by_sequence = {str(row["Sequence"]): row for row in brightness_rows}
    brightness_hints = load_benchmark_brightness_hints()
    benchmark_rows: list[dict[str, object]] = []
    for row in rows:
        sequence = compact_sequence(row.get("sequence"))
        source_id = str(row.get("source_id") or "")
        brightness_hit = brightness_by_sequence.get(sequence, {})
        brightness_hint = brightness_hints.get(source_id, {})
        brightness_rank = brightness_hit.get("Brightness_Rank", "") or brightness_hint.get("Brightness_Rank", "")
        predicted_brightness = brightness_hit.get(
            "PredictedBrightness",
            brightness_hint.get("PredictedBrightness", math.nan),
        )
        if predicted_brightness != predicted_brightness:
            # 若当前主 brightness CSV 尚未包含该序列，保留 NaN 但后续排序仍强制保留 benchmark。
            predicted_brightness = float("nan")
        header = (
            f"{row.get('candidate_id')} source=brightness_benchmark_passthrough "
            f"source_id={source_id} original_id={source_id} "
            f"brightness_rank={brightness_rank} predicted_brightness={predicted_brightness}"
        )
        benchmark_rows.append(
            {
                "Seq_ID": str(row.get("candidate_id") or ""),
                "original_id": source_id,
                "source": "brightness_benchmark_passthrough",
                "source_id": source_id,
                "Header": header,
                "Mutations": str(row.get("mutations_vs_sfgfp") or ""),
                "Mutation_Count": row.get("num_mutations_vs_sfgfp", ""),
                "Hotspot_Count": "",
                "Elite_Count": "",
                "Sequence": sequence,
                "PredictedBrightness": float(predicted_brightness),
                "Brightness_Rank": int(brightness_rank) if str(brightness_rank).strip() else "",
                "In_Exclusion_List": False,
                "is_benchmark_passthrough": True,
                "notes": (
                    "forced_immutable_benchmark_passthrough;"
                    f"brightness_source={brightness_hint.get('brightness_source_file', 'current_brightness_csv_or_missing')}"
                ),
            }
        )
    return benchmark_rows


def build_existing_score_maps(existing_saprot_csv: Path) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:
    rows = read_csv_rows(existing_saprot_csv)
    by_id: dict[str, dict[str, str]] = {}
    by_sequence: dict[str, dict[str, str]] = {}
    for row in rows:
        seq_id = str(row.get("Seq_ID") or "").strip()
        sequence = compact_sequence(row.get("Sequence"))
        if seq_id:
            by_id[seq_id] = row
        if sequence:
            by_sequence.setdefault(sequence, row)
    return by_id, by_sequence


def mark_reused_scores(rows: list[dict[str, object]], existing_saprot_csv: Path) -> None:
    by_id, by_sequence = build_existing_score_maps(existing_saprot_csv)
    for row in rows:
        seq_id = str(row["Seq_ID"])
        sequence = str(row["Sequence"])
        if seq_id in by_id:
            row["already_scored"] = True
            row["score_reuse_source_seq_id"] = seq_id
            row["score_reuse_mode"] = "seq_id"
        elif sequence in by_sequence:
            row["already_scored"] = True
            row["score_reuse_source_seq_id"] = by_sequence[sequence].get("Seq_ID", "")
            row["score_reuse_mode"] = "sequence"
        else:
            row["already_scored"] = False
            row["score_reuse_source_seq_id"] = ""
            row["score_reuse_mode"] = ""


def write_manifest(path: Path, rows: Sequence[dict[str, object]], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def fasta_header(row: dict[str, object]) -> str:
    return (
        f"{row['Seq_ID']} brightness_rank={row.get('Brightness_Rank', '')} "
        f"predicted_brightness={row.get('PredictedBrightness', '')} "
        f"source={row.get('source', '')} mutations={str(row.get('Mutations', '')).replace(' ', '_')} "
        f"original_id={row.get('original_id', '')}"
    )


def validate_panel(rows: Sequence[dict[str, object]], expected_count: int, *, require_benchmarks: bool = True) -> None:
    if len(rows) != expected_count:
        raise ValueError(f"top700 记录数应为 {expected_count}，实际 {len(rows)}")
    seq_ids = [str(row["Seq_ID"]) for row in rows]
    sequences = [str(row["Sequence"]) for row in rows]
    if len(set(seq_ids)) != len(seq_ids):
        raise ValueError("top700 Seq_ID 存在重复。")
    if len(set(sequences)) != len(sequences):
        raise ValueError("top700 sequence 存在重复。")
    bad_rows = []
    for row in rows:
        checks = sequence_checks(str(row["Sequence"]))
        if not (
            checks["standard_238_ok"]
            and checks["starts_with_m"]
            and checks["tyg_intact"]
            and checks["c_terminal_tail_ok"]
        ):
            bad_rows.append((row["Seq_ID"], checks))
    if bad_rows:
        raise ValueError(f"top700 存在硬约束失败记录：{bad_rows[:5]}")
    if require_benchmarks:
        present = {str(row.get("source_id") or row.get("original_id")) for row in rows if row.get("is_benchmark_passthrough")}
        missing = [seed_id for seed_id in DEFAULT_SEED_IDS if seed_id not in present]
        if missing:
            raise ValueError(f"top700 缺少 benchmark passthrough：{missing}")


def build_top700_panel(
    *,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    brightness_csv: Path = DEFAULT_BRIGHTNESS_CSV,
    benchmark_manifest: Path = DEFAULT_BENCHMARK_MANIFEST,
    existing_saprot_csv: Path = DEFAULT_EXISTING_SAPROT_CSV,
    top_n: int = 700,
) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)
    brightness_rows = load_brightness_rows(brightness_csv)
    eligible_rows = [row for row in brightness_rows if not bool(row["In_Exclusion_List"])]
    eligible_rows = sorted(eligible_rows, key=lambda row: float(row["PredictedBrightness"]), reverse=True)
    benchmark_rows = load_benchmark_rows(benchmark_manifest, brightness_rows)

    # benchmark 序列优先占位；普通候选按亮度顺序补足，并跳过同序列重复。
    selected: list[dict[str, object]] = []
    seen_sequences: set[str] = set()
    for row in benchmark_rows:
        selected.append(dict(row))
        seen_sequences.add(str(row["Sequence"]))
    for row in eligible_rows:
        if len(selected) >= top_n:
            break
        sequence = str(row["Sequence"])
        if sequence in seen_sequences:
            continue
        selected.append(dict(row))
        seen_sequences.add(sequence)

    if len(selected) < top_n:
        raise ValueError(f"去重后无法补足 top{top_n}：只有 {len(selected)} 条。")
    selected = selected[:top_n]

    # 输出 rank 按 brightness 排序，但 benchmark 即使 brightness 不在 top700 也保留在表内。
    def sort_key(row: dict[str, object]) -> tuple[float, int]:
        brightness = row.get("PredictedBrightness")
        numeric = float(brightness) if brightness == brightness else float("-inf")
        return (-numeric, int(row.get("Brightness_Rank") or 10**9))

    selected = sorted(selected, key=sort_key)
    mark_reused_scores(selected, existing_saprot_csv)

    manifest_rows: list[dict[str, object]] = []
    for rank, row in enumerate(selected, start=1):
        checks = sequence_checks(str(row["Sequence"]))
        source = str(row.get("source") or "")
        header = str(row.get("Header") or "")
        source_id = str(row.get("source_id") or "")
        manifest_row = {
            **row,
            "top700_rank": rank,
            "source_group": source_group(source, header, source_id),
            "source_family": source_family(source),
            **checks,
        }
        manifest_rows.append(manifest_row)

    validate_panel(manifest_rows, top_n)
    top700_fasta = output_dir / TOP700_FASTA_NAME
    top700_manifest = output_dir / TOP700_MANIFEST_NAME
    source_distribution = output_dir / SOURCE_DISTRIBUTION_NAME
    supplemental_fasta = output_dir / SUPPLEMENTAL_FASTA_NAME
    supplemental_manifest = output_dir / SUPPLEMENTAL_MANIFEST_NAME

    write_fasta_records(top700_fasta, [(fasta_header(row), str(row["Sequence"])) for row in manifest_rows])
    write_manifest(top700_manifest, manifest_rows, TOP700_MANIFEST_FIELDS)

    distribution_rows = []
    counts = Counter(str(row["source_family"]) for row in manifest_rows)
    group_counts = Counter(str(row["source_group"]) for row in manifest_rows)
    for source_name, count in sorted(counts.items()):
        distribution_rows.append({"distribution_type": "source_family", "source": source_name, "count": count})
    for source_name, count in sorted(group_counts.items()):
        distribution_rows.append({"distribution_type": "source_group", "source": source_name, "count": count})
    write_manifest(source_distribution, distribution_rows, ["distribution_type", "source", "count"])

    supplemental_rows = [row for row in manifest_rows if not bool(row["already_scored"])]
    write_fasta_records(supplemental_fasta, [(fasta_header(row), str(row["Sequence"])) for row in supplemental_rows])
    write_manifest(supplemental_manifest, supplemental_rows, TOP700_MANIFEST_FIELDS)

    return {
        "output_dir": output_dir,
        "top700_fasta": top700_fasta,
        "top700_manifest": top700_manifest,
        "source_distribution": source_distribution,
        "supplemental_fasta": supplemental_fasta,
        "supplemental_manifest": supplemental_manifest,
        "top700_count": len(manifest_rows),
        "supplemental_count": len(supplemental_rows),
        "source_family_counts": dict(counts),
        "source_group_counts": dict(group_counts),
    }


def load_score_rows(*paths: Path) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:
    by_id: dict[str, dict[str, str]] = {}
    by_sequence: dict[str, dict[str, str]] = {}
    for path in paths:
        for row in read_csv_rows(path):
            seq_id = str(row.get("Seq_ID") or "").strip()
            sequence = compact_sequence(row.get("Sequence"))
            if seq_id:
                by_id[seq_id] = row
            if sequence:
                by_sequence.setdefault(sequence, row)
    return by_id, by_sequence


def pareto_tiers(df: pd.DataFrame, brightness_col: str, pll_col: str) -> pd.Series:
    tiers = pd.Series(-1, index=df.index, dtype="int64")
    remaining = list(df.index)
    tier = 0
    while remaining:
        front: list[int] = []
        for idx in remaining:
            brightness = float(df.at[idx, brightness_col])
            pll = float(df.at[idx, pll_col])
            dominated = False
            for other_idx in remaining:
                if other_idx == idx:
                    continue
                other_brightness = float(df.at[other_idx, brightness_col])
                other_pll = float(df.at[other_idx, pll_col])
                if other_brightness >= brightness and other_pll >= pll and (
                    other_brightness > brightness or other_pll > pll
                ):
                    dominated = True
                    break
            if not dominated:
                front.append(idx)
        tiers.loc[front] = tier
        front_set = set(front)
        remaining = [idx for idx in remaining if idx not in front_set]
        tier += 1
    return tiers


def markdown_table(df: pd.DataFrame, columns: Sequence[str] | None = None, max_rows: int | None = None) -> str:
    """不依赖 tabulate 的轻量 Markdown 表格输出，避免分析脚本额外安装依赖。"""

    if columns is not None:
        table_df = df[list(columns)].copy()
    else:
        table_df = df.copy()
    if max_rows is not None:
        table_df = table_df.head(max_rows)
    if table_df.empty:
        return "_无记录_"

    headers = [str(column) for column in table_df.columns]
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join("---" for _ in headers) + " |",
    ]
    for row in table_df.itertuples(index=False):
        values = []
        for value in row:
            if isinstance(value, float):
                values.append(f"{value:.6f}")
            else:
                values.append(str(value))
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def analyze_top700(
    *,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    existing_saprot_csv: Path = DEFAULT_EXISTING_SAPROT_CSV,
    supplemental_saprot_csv: Path | None = None,
) -> dict[str, object]:
    top700_manifest = output_dir / TOP700_MANIFEST_NAME
    if supplemental_saprot_csv is None:
        supplemental_saprot_csv = output_dir / "saprot_outputs_supplemental" / "saprot_scores.csv"
    if not top700_manifest.is_file():
        raise FileNotFoundError(f"缺少 top700 manifest：{top700_manifest}")
    if not supplemental_saprot_csv.is_file():
        raise FileNotFoundError(f"缺少 supplemental SaProt 分数：{supplemental_saprot_csv}")

    manifest_df = pd.read_csv(top700_manifest, encoding="utf-8-sig")
    score_by_id, score_by_sequence = load_score_rows(existing_saprot_csv, supplemental_saprot_csv)
    score_rows = []
    for row in manifest_df.to_dict("records"):
        seq_id = str(row["Seq_ID"])
        sequence = compact_sequence(row["Sequence"])
        score = score_by_id.get(seq_id) or score_by_sequence.get(sequence)
        if not score:
            raise ValueError(f"top700 候选缺少 SaProt 分数：{seq_id}")
        score_rows.append(
            {
                "Seq_ID": seq_id,
                "PLL": float(score["PLL"]),
                "PLL_per_residue": float(score["PLL_per_residue"]),
                "SaProt_Rank_Source": score.get("Rank", ""),
                "Score_Source_Seq_ID": score.get("Seq_ID", ""),
            }
        )
    score_df = pd.DataFrame(score_rows)
    merged_df = manifest_df.merge(score_df, on="Seq_ID", how="left")
    merged_df["PredictedBrightness"] = pd.to_numeric(merged_df["PredictedBrightness"], errors="coerce")
    merged_df["PLL"] = pd.to_numeric(merged_df["PLL"], errors="raise")
    merged_df["PLL_per_residue"] = pd.to_numeric(merged_df["PLL_per_residue"], errors="raise")
    merged_df["pareto_tier"] = pareto_tiers(merged_df, "PredictedBrightness", "PLL")
    ranked_df = merged_df.sort_values(
        ["pareto_tier", "PredictedBrightness", "PLL"],
        ascending=[True, False, False],
    ).reset_index(drop=True)
    ranked_df.insert(0, "pareto_rank", range(1, len(ranked_df) + 1))

    merged_csv = output_dir / "top700_brightness_saprot_merged.csv"
    summary_csv = output_dir / "top700_source_group_summary.csv"
    pareto_csv = output_dir / "top700_pareto_ranked.csv"
    summary_md = output_dir / "top700_saprot_analysis_summary.md"
    merged_df.to_csv(merged_csv, index=False, encoding="utf-8-sig")
    ranked_df.to_csv(pareto_csv, index=False, encoding="utf-8-sig")

    group_rows = []
    for group_name, group_df in merged_df.groupby("source_family", dropna=False):
        group_rows.append(
            {
                "source_group": group_name,
                "count": len(group_df),
                "brightness_max": group_df["PredictedBrightness"].max(),
                "brightness_mean": group_df["PredictedBrightness"].mean(),
                "brightness_median": group_df["PredictedBrightness"].median(),
                "PLL_max": group_df["PLL"].max(),
                "PLL_mean": group_df["PLL"].mean(),
                "PLL_median": group_df["PLL"].median(),
                "PLL_min": group_df["PLL"].min(),
                "PLL_per_residue_max": group_df["PLL_per_residue"].max(),
                "PLL_per_residue_median": group_df["PLL_per_residue"].median(),
                "num_brightness_ge_3_0": int((group_df["PredictedBrightness"] >= 3.0).sum()),
                "num_brightness_ge_2_9": int((group_df["PredictedBrightness"] >= 2.9).sum()),
                "num_brightness_ge_2_8": int((group_df["PredictedBrightness"] >= 2.8).sum()),
                "num_PLL_ge_-724": int((group_df["PLL"] >= -724).sum()),
                "num_PLL_ge_-730": int((group_df["PLL"] >= -730).sum()),
                "num_Pareto_tier0": int((group_df["pareto_tier"] == 0).sum()),
            }
        )
    group_df = pd.DataFrame(group_rows).sort_values(["num_Pareto_tier0", "brightness_max"], ascending=[False, False])
    group_df.to_csv(summary_csv, index=False, encoding="utf-8-sig")

    threshold_30_730 = ranked_df[(ranked_df["PredictedBrightness"] >= 3.0) & (ranked_df["PLL"] >= -730)]
    threshold_29_724 = ranked_df[(ranked_df["PredictedBrightness"] >= 2.9) & (ranked_df["PLL"] >= -724)]
    threshold_28_722 = ranked_df[(ranked_df["PredictedBrightness"] >= 2.8) & (ranked_df["PLL"] >= -722)]
    pareto0 = ranked_df[ranked_df["pareto_tier"] == 0]
    top_brightness = ranked_df.sort_values("PredictedBrightness", ascending=False).iloc[0]
    top_pll = ranked_df.sort_values("PLL", ascending=False).iloc[0]
    benchmark_present = sorted(
        str(item)
        for item in merged_df.loc[merged_df["source_family"] == "brightness_benchmark_passthrough", "original_id"].tolist()
    )

    lines = [
        "# top700 brightness + SaProt 来源分析",
        "",
        "## 核心结论",
        "",
        f"- benchmark passthrough 已进入 top700：{benchmark_present}",
        f"- brightness_first_v2_000068 是否进入：{'brightness_first_v2_000068' in benchmark_present}",
        f"- top700 总数：{len(merged_df)}",
        f"- Pareto tier0 数量：{len(pareto0)}",
        f"- 最高 brightness：{top_brightness['Seq_ID']} source={top_brightness['source_group']} brightness={top_brightness['PredictedBrightness']:.6f} PLL={top_brightness['PLL']:.6f} mutations={top_brightness['Mutations']}",
        f"- 最高 PLL：{top_pll['Seq_ID']} source={top_pll['source_group']} brightness={top_pll['PredictedBrightness']:.6f} PLL={top_pll['PLL']:.6f} mutations={top_pll['Mutations']}",
        f"- brightness >= 3.0 且 PLL >= -730：{len(threshold_30_730)}",
        f"- brightness >= 2.9 且 PLL >= -724：{len(threshold_29_724)}",
        f"- brightness >= 2.8 且 PLL >= -722：{len(threshold_28_722)}",
        "",
        "## source_family 统计",
        "",
        markdown_table(group_df),
        "",
        "## Pareto tier0 候选",
        "",
        markdown_table(pareto0, ["Seq_ID", "source_group", "PredictedBrightness", "PLL", "Mutations"]),
        "",
        "## 阈值命中预览",
        "",
        "### brightness >= 3.0 且 PLL >= -730",
        "",
        markdown_table(threshold_30_730, ["Seq_ID", "source_group", "PredictedBrightness", "PLL", "Mutations"], 30),
        "",
        "### brightness >= 2.9 且 PLL >= -724",
        "",
        markdown_table(threshold_29_724, ["Seq_ID", "source_group", "PredictedBrightness", "PLL", "Mutations"], 30),
    ]
    summary_md.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return {
        "merged_csv": merged_csv,
        "summary_csv": summary_csv,
        "pareto_csv": pareto_csv,
        "summary_md": summary_md,
        "top_brightness": top_brightness.to_dict(),
        "top_pll": top_pll.to_dict(),
        "threshold_30_730_count": len(threshold_30_730),
        "threshold_29_724_count": len(threshold_29_724),
        "threshold_28_722_count": len(threshold_28_722),
        "pareto0_count": len(pareto0),
    }


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command")

    build_parser = subparsers.add_parser("build", help="生成 canonical top700 和 supplemental FASTA")
    build_parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    build_parser.add_argument("--brightness-csv", type=Path, default=DEFAULT_BRIGHTNESS_CSV)
    build_parser.add_argument("--benchmark-manifest", type=Path, default=DEFAULT_BENCHMARK_MANIFEST)
    build_parser.add_argument("--existing-saprot-csv", type=Path, default=DEFAULT_EXISTING_SAPROT_CSV)
    build_parser.add_argument("--top-n", type=int, default=700)

    analyze_parser = subparsers.add_parser("analyze", help="合并 top700 的旧/新 SaProt 分数并输出分析")
    analyze_parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    analyze_parser.add_argument("--existing-saprot-csv", type=Path, default=DEFAULT_EXISTING_SAPROT_CSV)
    analyze_parser.add_argument("--supplemental-saprot-csv", type=Path, default=None)

    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    if args.command == "build":
        summary = build_top700_panel(
            output_dir=args.output_dir,
            brightness_csv=args.brightness_csv,
            benchmark_manifest=args.benchmark_manifest,
            existing_saprot_csv=args.existing_saprot_csv,
            top_n=args.top_n,
        )
        print("top700 canonical 面板生成完成")
        print(f"top700_count = {summary['top700_count']}")
        print(f"supplemental_count = {summary['supplemental_count']}")
        print(f"top700_fasta = {summary['top700_fasta']}")
        print(f"supplemental_fasta = {summary['supplemental_fasta']}")
        print(f"source_family_counts = {summary['source_family_counts']}")
        return 0
    if args.command == "analyze":
        summary = analyze_top700(
            output_dir=args.output_dir,
            existing_saprot_csv=args.existing_saprot_csv,
            supplemental_saprot_csv=args.supplemental_saprot_csv,
        )
        print("top700 SaProt 分析完成")
        print(f"merged_csv = {summary['merged_csv']}")
        print(f"summary_md = {summary['summary_md']}")
        print(f"pareto0_count = {summary['pareto0_count']}")
        print(f"threshold_30_730_count = {summary['threshold_30_730_count']}")
        print(f"threshold_29_724_count = {summary['threshold_29_724_count']}")
        return 0
    raise SystemExit("请指定子命令：build 或 analyze")


if __name__ == "__main__":
    raise SystemExit(main())
