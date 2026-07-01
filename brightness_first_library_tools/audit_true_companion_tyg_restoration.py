#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""量化 raw companion high-bright parent 恢复 TYG 后的亮度保留情况。

本脚本只做小规模 LightGBM 审计，不生成 v5 小库、不运行 SaProt/AlphaFold，
也不写入 v2/v3/v4 结果目录。
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics as stats
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import STANDARD_AA_PATTERN, load_sfgfp_reference, write_fasta_records  # noqa: E402
from brightness_first_library_tools.score_brightness_first_library import (  # noqa: E402
    DEFAULT_ESM_MODEL_NAME,
    DEFAULT_MODEL_PATH,
    describe_sfgfp_mutations,
    score_rows,
)


TRUE_PARENT_CSV = PROJECT_ROOT / "notebook_pipeline_run" / "true_companion_parent_audit" / "true_companion_parent_candidates.csv"
RAW_POOL_DIR = PROJECT_ROOT.parent / "Parter Design" / "partner_model_more_candidates"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "true_companion_tyg_restoration_audit"
CORE_SITES = (39, 73, 128, 145, 148, 149, 158, 175, 206)
REPORT_SITES = (39, 73, 128, 145, 148, 149, 158, 175, 206)
SCORED_VARIANTS = ("restore_TYG_only", "restore_TYG_plus_terminal_tail", "restore_TYG_drop_core_illegal")

MANIFEST_FIELDS = [
    "variant_id",
    "raw_candidate_id",
    "raw_source_file",
    "raw_brightness_score",
    "variant_type",
    "sequence",
    "sequence_length",
    "standard_238_ok",
    "starts_with_m",
    "tyg_intact",
    "mutations_vs_sfgfp",
    "num_mutations_vs_sfgfp",
    "site_39",
    "site_73",
    "site_128",
    "site_145",
    "site_148",
    "site_149",
    "site_158",
    "site_175",
    "site_206",
    "contains_I128S",
    "contains_F145Y",
    "contains_H148S",
    "contains_V206K",
    "contains_K158Q_or_R_or_K",
    "contains_S175G_or_T",
    "notes",
]

SCORE_FIELDS = [
    "brightness_rank",
    "variant_id",
    "raw_candidate_id",
    "variant_type",
    "raw_brightness_score",
    "brightness_pred",
    "brightness_drop_vs_raw",
    "sequence",
    "mutations_vs_sfgfp",
    "num_mutations_vs_sfgfp",
    "tyg_intact",
    "contains_I128S",
    "contains_F145Y",
    "contains_H148S",
    "contains_V206K",
    "contains_K158Q_or_R_or_K",
    "contains_S175G_or_T",
]

SUMMARY_FIELDS = [
    "variant_type",
    "num_variants",
    "num_scored",
    "brightness_max",
    "brightness_mean",
    "brightness_median",
    "num_brightness_ge_3_7",
    "num_brightness_ge_3_4",
    "num_brightness_ge_3_3",
    "num_brightness_ge_3_0",
    "best_variant_id",
    "best_raw_candidate_id",
    "best_raw_brightness_score",
    "best_brightness_drop_vs_raw",
    "num_contains_I128S",
    "num_contains_F145Y",
    "num_contains_H148S",
    "num_contains_V206K",
    "num_contains_K158Q_or_R_or_K",
    "num_contains_S175G_or_T",
]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: Sequence[dict[str, object]], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    try:
        parsed = float(str(value).strip())
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def choose(row: dict[str, str], names: Sequence[str]) -> str:
    lower = {key.lower(): key for key in row}
    for name in names:
        key = lower.get(name.lower())
        if key and row.get(key):
            return str(row[key])
    return ""


def compact_sequence(sequence: str) -> str:
    return "".join(str(sequence or "").split()).upper()


def load_raw_candidates(raw_top_n: int, motif_extra_top_n: int) -> list[dict[str, object]]:
    """读取 raw high-bright 候选；优先使用上一轮审计结果。"""

    if TRUE_PARENT_CSV.is_file():
        rows = read_csv_rows(TRUE_PARENT_CSV)
        rows = sorted(
            rows,
            key=lambda row: parse_float(row.get("raw_brightness_score")) or -999.0,
            reverse=True,
        )
        selected = rows[:raw_top_n]
        motif_rows = [
            row
            for row in rows[: max(raw_top_n, motif_extra_top_n)]
            if any(
                str(row.get(flag, "")).lower() == "true"
                for flag in (
                    "contains_I128S",
                    "contains_F145Y",
                    "contains_K158Q_or_R_or_K",
                    "contains_S175G_or_T",
                )
            )
        ][:motif_extra_top_n]
        by_id = {row["candidate_id"]: row for row in selected}
        for row in motif_rows:
            by_id.setdefault(row["candidate_id"], row)
        return list(by_id.values())

    candidates: list[dict[str, object]] = []
    for path in sorted(RAW_POOL_DIR.glob("*.csv")):
        for row in read_csv_rows(path):
            sequence = compact_sequence(choose(row, ("sequence_238", "Sequence", "Full Sequence", "sequence")))
            brightness = parse_float(choose(row, ("raw_brightness_score", "PredictedBrightness", "brightness_pred")))
            if not sequence or brightness is None:
                continue
            candidates.append(
                {
                    "candidate_id": choose(row, ("candidate_id", "Sequence ID", "Seq_ID")) or f"{path.stem}_{len(candidates) + 1}",
                    "source_file": str(path),
                    "raw_brightness_score": brightness,
                    "sequence_238": sequence,
                }
            )
    return sorted(candidates, key=lambda row: float(row["raw_brightness_score"]), reverse=True)[:raw_top_n]


def mutation_tokens(wt_seq: str, sequence: str) -> str:
    tokens = [
        f"{wt}{pos}{aa}"
        for pos, (wt, aa) in enumerate(zip(wt_seq, sequence), start=1)
        if wt != aa
    ]
    return ":".join(tokens) if tokens else "WT"


def mutation_count(text: str) -> int:
    return 0 if not text or text == "WT" else len([item for item in text.split(":") if item])


def force_tyg(sequence: str, wt_seq: str) -> str:
    chars = list(sequence)
    chars[64:67] = list(wt_seq[64:67])
    return "".join(chars)


def force_terminal_tail(sequence: str, wt_seq: str) -> str:
    chars = list(sequence)
    chars[-6:] = list(wt_seq[-6:])
    return "".join(chars)


def core_only_restoration(sequence: str, wt_seq: str) -> str:
    """只保留预设核心位点，恢复 TYG/M/尾部，用于隔离核心 motif 贡献。"""

    chars = list(wt_seq)
    for site in CORE_SITES:
        chars[site - 1] = sequence[site - 1]
    chars[0] = wt_seq[0]
    chars[64:67] = list(wt_seq[64:67])
    chars[-6:] = list(wt_seq[-6:])
    return "".join(chars)


def build_variant_sequence(raw_sequence: str, variant_type: str, wt_seq: str) -> str:
    if variant_type == "raw_original":
        return raw_sequence
    if variant_type == "restore_TYG_only":
        return force_tyg(raw_sequence, wt_seq)
    if variant_type == "restore_TYG_plus_terminal_tail":
        return force_terminal_tail(force_tyg(raw_sequence, wt_seq), wt_seq)
    if variant_type == "restore_TYG_drop_core_illegal":
        return core_only_restoration(raw_sequence, wt_seq)
    raise ValueError(f"未知 variant_type: {variant_type}")


def add_motif_fields(row: dict[str, object], sequence: str, wt_seq: str) -> None:
    for site in REPORT_SITES:
        row[f"site_{site}"] = sequence[site - 1] if len(sequence) >= site else ""
    row["contains_I128S"] = wt_seq[127] == "I" and len(sequence) >= 128 and sequence[127] == "S"
    row["contains_F145Y"] = wt_seq[144] == "F" and len(sequence) >= 145 and sequence[144] == "Y"
    row["contains_H148S"] = wt_seq[147] == "H" and len(sequence) >= 148 and sequence[147] == "S"
    row["contains_V206K"] = wt_seq[205] == "V" and len(sequence) >= 206 and sequence[205] == "K"
    row["contains_K158Q_or_R_or_K"] = len(sequence) >= 158 and sequence[157] in {"Q", "R", "K"}
    row["contains_S175G_or_T"] = len(sequence) >= 175 and sequence[174] in {"G", "T"}


def build_manifest(raw_rows: Sequence[dict[str, object]], wt_seq: str) -> list[dict[str, object]]:
    manifest: list[dict[str, object]] = []
    seen_variant_sequences: set[tuple[str, str]] = set()
    for raw in raw_rows:
        raw_id = str(raw["candidate_id"])
        raw_sequence = compact_sequence(str(raw.get("sequence_238") or raw.get("sequence") or ""))
        raw_brightness = parse_float(raw.get("raw_brightness_score"))
        source_file = str(raw.get("source_file", ""))
        if len(raw_sequence) != 238:
            continue
        for variant_type in ("raw_original", *SCORED_VARIANTS):
            sequence = build_variant_sequence(raw_sequence, variant_type, wt_seq)
            key = (variant_type, sequence)
            if key in seen_variant_sequences:
                continue
            seen_variant_sequences.add(key)
            mutations = mutation_tokens(wt_seq, sequence)
            variant_id = f"{raw_id}__{variant_type}"
            row: dict[str, object] = {
                "variant_id": variant_id,
                "raw_candidate_id": raw_id,
                "raw_source_file": source_file,
                "raw_brightness_score": raw_brightness if raw_brightness is not None else "",
                "variant_type": variant_type,
                "sequence": sequence,
                "sequence_length": len(sequence),
                "standard_238_ok": len(sequence) == 238 and STANDARD_AA_PATTERN.fullmatch(sequence) is not None,
                "starts_with_m": sequence.startswith("M"),
                "tyg_intact": sequence[64:67] == "TYG",
                "mutations_vs_sfgfp": mutations,
                "num_mutations_vs_sfgfp": mutation_count(mutations),
                "notes": "raw_not_scored" if variant_type == "raw_original" else "scored_restoration_variant",
            }
            add_motif_fields(row, sequence, wt_seq)
            manifest.append(row)
    return manifest


def score_manifest_rows(manifest_rows: Sequence[dict[str, object]], wt_seq: str) -> list[dict[str, object]]:
    score_input: list[dict[str, object]] = []
    metadata_by_variant: dict[str, dict[str, object]] = {}
    for row in manifest_rows:
        if row["variant_type"] == "raw_original":
            continue
        if not (row["standard_238_ok"] and row["starts_with_m"] and row["tyg_intact"]):
            continue
        mutations, mutation_count_value, hotspot_count, elite_count = describe_sfgfp_mutations(wt_seq, str(row["sequence"]))
        score_row = {
            "candidate_id": row["variant_id"],
            "sequence": row["sequence"],
            "mutation_count": mutation_count_value,
            "hotspot_count": hotspot_count,
            "elite_count": elite_count,
            "mutations_from_sfgfp": mutations,
        }
        score_input.append(score_row)
        metadata_by_variant[str(row["variant_id"])] = row

    scored = score_rows(
        score_input,
        model_path=DEFAULT_MODEL_PATH,
        esm_model_name=DEFAULT_ESM_MODEL_NAME,
        batch_size_cpu=8,
        batch_size_gpu=16,
    )
    output_rows: list[dict[str, object]] = []
    for scored_row in scored:
        variant_id = str(scored_row["candidate_id"])
        meta = metadata_by_variant[variant_id]
        raw_brightness = parse_float(meta["raw_brightness_score"])
        brightness_pred = float(scored_row["brightness_pred"])
        output_rows.append(
            {
                "brightness_rank": scored_row["brightness_rank"],
                "variant_id": variant_id,
                "raw_candidate_id": meta["raw_candidate_id"],
                "variant_type": meta["variant_type"],
                "raw_brightness_score": meta["raw_brightness_score"],
                "brightness_pred": brightness_pred,
                "brightness_drop_vs_raw": (raw_brightness - brightness_pred) if raw_brightness is not None else "",
                "sequence": meta["sequence"],
                "mutations_vs_sfgfp": meta["mutations_vs_sfgfp"],
                "num_mutations_vs_sfgfp": meta["num_mutations_vs_sfgfp"],
                "tyg_intact": meta["tyg_intact"],
                "contains_I128S": meta["contains_I128S"],
                "contains_F145Y": meta["contains_F145Y"],
                "contains_H148S": meta["contains_H148S"],
                "contains_V206K": meta["contains_V206K"],
                "contains_K158Q_or_R_or_K": meta["contains_K158Q_or_R_or_K"],
                "contains_S175G_or_T": meta["contains_S175G_or_T"],
            }
        )
    return output_rows


def summarize_scores(score_rows_out: Sequence[dict[str, object]]) -> list[dict[str, object]]:
    by_type: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in score_rows_out:
        by_type[str(row["variant_type"])].append(row)
    summary: list[dict[str, object]] = []
    for variant_type in SCORED_VARIANTS:
        rows = by_type.get(variant_type, [])
        values = [float(row["brightness_pred"]) for row in rows]
        best = max(rows, key=lambda row: float(row["brightness_pred"])) if rows else {}
        summary.append(
            {
                "variant_type": variant_type,
                "num_variants": len(rows),
                "num_scored": len(values),
                "brightness_max": max(values) if values else "",
                "brightness_mean": sum(values) / len(values) if values else "",
                "brightness_median": stats.median(values) if values else "",
                "num_brightness_ge_3_7": sum(value >= 3.7 for value in values),
                "num_brightness_ge_3_4": sum(value >= 3.4 for value in values),
                "num_brightness_ge_3_3": sum(value >= 3.3 for value in values),
                "num_brightness_ge_3_0": sum(value >= 3.0 for value in values),
                "best_variant_id": best.get("variant_id", ""),
                "best_raw_candidate_id": best.get("raw_candidate_id", ""),
                "best_raw_brightness_score": best.get("raw_brightness_score", ""),
                "best_brightness_drop_vs_raw": best.get("brightness_drop_vs_raw", ""),
                "num_contains_I128S": sum(bool(row["contains_I128S"]) for row in rows),
                "num_contains_F145Y": sum(bool(row["contains_F145Y"]) for row in rows),
                "num_contains_H148S": sum(bool(row["contains_H148S"]) for row in rows),
                "num_contains_V206K": sum(bool(row["contains_V206K"]) for row in rows),
                "num_contains_K158Q_or_R_or_K": sum(bool(row["contains_K158Q_or_R_or_K"]) for row in rows),
                "num_contains_S175G_or_T": sum(bool(row["contains_S175G_or_T"]) for row in rows),
            }
        )
    return summary


def fmt(value: object, digits: int = 6) -> str:
    parsed = parse_float(value)
    if parsed is None:
        return str(value) if value not in (None, "") else ""
    return f"{parsed:.{digits}f}"


def markdown_table(headers: Sequence[str], rows: Sequence[Sequence[object]]) -> list[str]:
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for row in rows:
        lines.append("| " + " | ".join(str(item) for item in row) + " |")
    return lines


def motif_effect(score_rows_out: Sequence[dict[str, object]], variant_type: str, flag: str) -> str:
    rows = [row for row in score_rows_out if row["variant_type"] == variant_type]
    yes = [float(row["brightness_pred"]) for row in rows if bool(row.get(flag))]
    no = [float(row["brightness_pred"]) for row in rows if not bool(row.get(flag))]
    if not yes or not no:
        return "样本不足"
    return f"含 motif 中位数 {stats.median(yes):.6f}；不含 motif 中位数 {stats.median(no):.6f}"


def choose_route(score_rows_out: Sequence[dict[str, object]]) -> str:
    tyg_only = [row for row in score_rows_out if row["variant_type"] == "restore_TYG_only"]
    if any(float(row["brightness_pred"]) >= 3.4 for row in tyg_only):
        return "A. brightness_first_v5_true_companion_repair"
    if any(float(row["brightness_pred"]) >= 3.3 for row in tyg_only):
        return "A. brightness_first_v5_true_companion_repair（谨慎，先补 SaProt）"
    if any(float(row["brightness_pred"]) >= 3.0 for row in tyg_only):
        return "C. v2 benchmark local hill-climb"
    return "D. 暂停 companion 路线"


def write_recommendation(
    path: Path,
    manifest_rows: Sequence[dict[str, object]],
    score_rows_out: Sequence[dict[str, object]],
    summary_rows: Sequence[dict[str, object]],
) -> None:
    scored_sorted = sorted(score_rows_out, key=lambda row: float(row["brightness_pred"]), reverse=True)
    raw_rows = [row for row in manifest_rows if row["variant_type"] == "raw_original"]
    raw_non_tyg = sum(not bool(row["tyg_intact"]) for row in raw_rows)
    route = choose_route(score_rows_out)
    best_by_type = {
        row["variant_type"]: max(
            [score for score in score_rows_out if score["variant_type"] == row["variant_type"]],
            key=lambda score: float(score["brightness_pred"]),
        )
        for row in summary_rows
        if row["num_scored"]
    }

    lines = [
        "# true companion TYG-restoration audit recommendation",
        "",
        "## 核心结论",
        "",
        f"- raw_original 中非 TYG 数量：{raw_non_tyg}/{len(raw_rows)}",
        f"- `restore_TYG_only` 最高亮度：{fmt(best_by_type.get('restore_TYG_only', {}).get('brightness_pred'))}",
        f"- `restore_TYG_plus_terminal_tail` 最高亮度：{fmt(best_by_type.get('restore_TYG_plus_terminal_tail', {}).get('brightness_pred'))}",
        f"- `restore_TYG_drop_core_illegal` 最高亮度：{fmt(best_by_type.get('restore_TYG_drop_core_illegal', {}).get('brightness_pred'))}",
        f"- 是否存在恢复 TYG 后 3.4+：{'是' if any(float(row['brightness_pred']) >= 3.4 for row in score_rows_out) else '否'}",
        f"- 是否存在恢复 TYG 后 3.7+：{'是' if any(float(row['brightness_pred']) >= 3.7 for row in score_rows_out) else '否'}",
        f"- 推荐下一步：{route}",
        "",
        "## 分 variant 汇总",
        "",
    ]
    lines.extend(
        markdown_table(
            ["variant_type", "n", "max", "mean", "median", ">=3.4", ">=3.3", "best_raw", "drop"],
            [
                [
                    row["variant_type"],
                    row["num_scored"],
                    fmt(row["brightness_max"]),
                    fmt(row["brightness_mean"]),
                    fmt(row["brightness_median"]),
                    row["num_brightness_ge_3_4"],
                    row["num_brightness_ge_3_3"],
                    row["best_raw_candidate_id"],
                    fmt(row["best_brightness_drop_vs_raw"]),
                ]
                for row in summary_rows
            ],
        )
    )
    lines.extend(["", "## Top restored brightness", ""])
    lines.extend(
        markdown_table(
            ["rank", "variant_id", "variant_type", "raw_id", "raw_brightness", "restored_brightness", "drop", "mutations"],
            [
                [
                    index,
                    row["variant_id"],
                    row["variant_type"],
                    row["raw_candidate_id"],
                    fmt(row["raw_brightness_score"]),
                    fmt(row["brightness_pred"]),
                    fmt(row["brightness_drop_vs_raw"]),
                    row["mutations_vs_sfgfp"],
                ]
                for index, row in enumerate(scored_sorted[:20], start=1)
            ],
        )
    )
    lines.extend(
        [
            "",
            "## motif 观察",
            "",
            f"- I128S after `restore_TYG_only`: {motif_effect(score_rows_out, 'restore_TYG_only', 'contains_I128S')}",
            f"- F145Y after `restore_TYG_only`: {motif_effect(score_rows_out, 'restore_TYG_only', 'contains_F145Y')}",
            f"- H148S after `restore_TYG_only`: {motif_effect(score_rows_out, 'restore_TYG_only', 'contains_H148S')}",
            f"- V206K after `restore_TYG_only`: {motif_effect(score_rows_out, 'restore_TYG_only', 'contains_V206K')}",
            "",
            "## 判断",
            "",
            "如果 `restore_TYG_only` 仍能达到 3.3/3.4，说明 raw companion 路线值得进入 true companion repair；如果低于该区间，则 raw 高亮更可能主要依赖 65-67 非 TYG 或尾部/非核心突变，下一步应转向 v2 benchmark local hill-climb 或暂停 companion 路线。",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def validate_outputs(manifest_rows: Sequence[dict[str, object]], score_rows_out: Sequence[dict[str, object]]) -> None:
    fasta_rows = [row for row in manifest_rows if row["variant_type"] != "raw_original"]
    for row in fasta_rows:
        sequence = str(row["sequence"])
        if len(sequence) != 238:
            raise AssertionError(f"{row['variant_id']}: length != 238")
        if not sequence.startswith("M"):
            raise AssertionError(f"{row['variant_id']}: not start with M")
        if sequence[64:67] != "TYG":
            raise AssertionError(f"{row['variant_id']}: TYG not intact")
    ids = [str(row["variant_id"]) for row in score_rows_out]
    if len(ids) != len(set(ids)):
        raise AssertionError("scoring CSV candidate_id/variant_id 重复")
    for row in score_rows_out:
        if not row["variant_id"]:
            raise AssertionError("scoring CSV 存在空 variant_id")
        if parse_float(row["brightness_pred"]) is None:
            raise AssertionError(f"{row['variant_id']}: brightness_pred 非法")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="审计 raw companion high-bright parent 恢复 TYG 后的 LightGBM 亮度。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="审计输出目录")
    parser.add_argument("--raw-top-n", type=int, default=100, help="按 raw brightness 纳入的 top N")
    parser.add_argument("--motif-extra-top-n", type=int, default=20, help="额外纳入带关键 motif 的候选数")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    wt_seq, wt_source = load_sfgfp_reference(PROJECT_ROOT)
    raw_rows = load_raw_candidates(args.raw_top_n, args.motif_extra_top_n)
    if not raw_rows:
        raise ValueError("没有找到 raw companion parent 候选。")

    manifest_rows = build_manifest(raw_rows, wt_seq)
    score_rows_out = score_manifest_rows(manifest_rows, wt_seq)
    summary_rows = summarize_scores(score_rows_out)
    validate_outputs(manifest_rows, score_rows_out)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = args.output_dir / "true_companion_tyg_restoration_variants.fa"
    manifest_path = args.output_dir / "true_companion_tyg_restoration_manifest.csv"
    score_path = args.output_dir / "true_companion_tyg_restoration_lgb_scores.csv"
    summary_path = args.output_dir / "true_companion_tyg_restoration_summary.csv"
    recommendation_path = args.output_dir / "true_companion_tyg_restoration_recommendation.md"

    write_fasta_records(
        fasta_path,
        [
            (
                f"{row['variant_id']} raw={row['raw_candidate_id']} variant={row['variant_type']} raw_brightness={fmt(row['raw_brightness_score'])}",
                str(row["sequence"]),
            )
            for row in manifest_rows
            if row["variant_type"] != "raw_original"
        ],
    )
    write_csv(manifest_path, manifest_rows, MANIFEST_FIELDS)
    write_csv(score_path, score_rows_out, SCORE_FIELDS)
    write_csv(summary_path, summary_rows, SUMMARY_FIELDS)
    write_recommendation(recommendation_path, manifest_rows, score_rows_out, summary_rows)

    best = max(score_rows_out, key=lambda row: float(row["brightness_pred"]))
    print("true companion TYG-restoration audit 完成")
    print(f"sfGFP reference = {wt_source}")
    print(f"raw candidates = {len(raw_rows)}")
    print(f"manifest variants = {len(manifest_rows)}")
    print(f"scored restoration variants = {len(score_rows_out)}")
    print(f"best restored = {best['variant_id']} brightness={float(best['brightness_pred']):.6f}")
    print(f"recommendation = {recommendation_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
