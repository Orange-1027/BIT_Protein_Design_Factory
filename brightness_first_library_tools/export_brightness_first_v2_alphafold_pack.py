#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从 brightness-first v2 结果导出 AlphaFold 验证包。"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import OrderedDict
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import STANDARD_AA_PATTERN, write_fasta_records  # noqa: E402


OFFICIAL_SFGFP_BRIGHTNESS = 2.5920704734323987
OFFICIAL_SFGFP_PLL = -726.847674
DEFAULT_V2_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
DEFAULT_V3_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3"
DEFAULT_OUTPUT_DIR = DEFAULT_V3_DIR / "alphafold_validation_pack"
DEFAULT_PARETO_CSV = DEFAULT_V2_DIR / "brightness_first_pareto_selection.csv"
DEFAULT_BRIGHTNESS_CSV = DEFAULT_V2_DIR / "brightness_first_lgb_scores.csv"
DEFAULT_SAPROT_CSV = DEFAULT_V2_DIR / "saprot_outputs" / "saprot_scores.csv"
DEFAULT_METADATA_CSV = DEFAULT_V2_DIR / "brightness_first_mutation_library_metadata.csv"

CSV_FIELDS = [
    "candidate_id",
    "parent_type",
    "parent_id",
    "source_name",
    "sequence",
    "brightness_pred",
    "saprot_pll",
    "saprot_pll_per_residue",
    "pareto_rank",
    "category",
    "mutations_from_sfgfp",
    "total_mutations_from_sfgfp",
    "generated_strategy",
    "reason_for_export",
    "alphafold_priority",
]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def _by_id(rows: Sequence[dict[str, str]], *id_columns: str) -> dict[str, dict[str, str]]:
    indexed: dict[str, dict[str, str]] = {}
    for row in rows:
        for column in id_columns:
            value = row.get(column)
            if value:
                indexed[value] = row
                break
    return indexed


def _mutation_count(mutations: str) -> int:
    if not mutations or mutations == "WT":
        return 0
    return len([token for token in mutations.split(":") if token])


def _safe_float(value: object, default: float = 0.0) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def _safe_int(value: object, default: int = 999999) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def merge_v2_tables(
    pareto_rows: Sequence[dict[str, str]],
    brightness_rows: Sequence[dict[str, str]],
    saprot_rows: Sequence[dict[str, str]],
    metadata_rows: Sequence[dict[str, str]],
) -> dict[str, dict[str, str]]:
    """按 candidate_id 合并 v2 四张结果表，保留 AlphaFold 导出需要的字段。"""

    brightness_by_id = _by_id(brightness_rows, "candidate_id", "Seq_ID")
    saprot_by_id = _by_id(saprot_rows, "Seq_ID", "candidate_id")
    metadata_by_id = _by_id(metadata_rows, "candidate_id")
    pareto_by_id = _by_id(pareto_rows, "candidate_id", "Seq_ID")
    all_ids = set(brightness_by_id) | set(saprot_by_id) | set(metadata_by_id) | set(pareto_by_id)

    merged: dict[str, dict[str, str]] = {}
    for candidate_id in sorted(all_ids):
        brightness = brightness_by_id.get(candidate_id, {})
        saprot = saprot_by_id.get(candidate_id, {})
        metadata = metadata_by_id.get(candidate_id, {})
        pareto = pareto_by_id.get(candidate_id, {})
        sequence = (
            pareto.get("sequence")
            or saprot.get("Sequence")
            or brightness.get("sequence")
            or metadata.get("candidate_sequence")
            or ""
        )
        mutations_from_sfgfp = (
            pareto.get("mutations_from_sfgfp")
            or brightness.get("mutations_from_sfgfp")
            or metadata.get("mutations_from_sfgfp")
            or ""
        )
        total_mutations = (
            metadata.get("total_mutations_from_sfgfp")
            or brightness.get("total_mutations_from_sfgfp")
            or str(_mutation_count(mutations_from_sfgfp))
        )
        merged[candidate_id] = {
            "candidate_id": candidate_id,
            "parent_type": pareto.get("parent_type") or brightness.get("parent_type") or metadata.get("parent_type", ""),
            "parent_id": pareto.get("parent_id") or brightness.get("parent_id") or metadata.get("parent_id", ""),
            "source_name": pareto.get("source_name") or brightness.get("source_name") or metadata.get("source_name", ""),
            "sequence": sequence,
            "brightness_pred": brightness.get("brightness_pred") or pareto.get("brightness_pred", ""),
            "saprot_pll": saprot.get("PLL") or pareto.get("PLL", ""),
            "saprot_pll_per_residue": saprot.get("PLL_per_residue") or pareto.get("PLL_per_residue", ""),
            "pareto_rank": pareto.get("pareto_rank", ""),
            "category": pareto.get("recommendation_group", ""),
            "mutations_from_sfgfp": mutations_from_sfgfp,
            "total_mutations_from_sfgfp": total_mutations,
            "generated_strategy": pareto.get("generated_strategy")
            or brightness.get("generated_strategy")
            or metadata.get("generated_strategy", ""),
        }
    return merged


def _validate_export_sequence(row: dict[str, str]) -> None:
    sequence = re.sub(r"\s+", "", row.get("sequence") or "").upper()
    if len(sequence) != 238:
        raise AssertionError(f"{row['candidate_id']}: AlphaFold 导出序列长度不是 238 aa")
    if sequence[0] != "M":
        raise AssertionError(f"{row['candidate_id']}: 第 1 位不是 M")
    if sequence[64:67] != "TYG":
        raise AssertionError(f"{row['candidate_id']}: 65-67 位不是 TYG")
    if not sequence.endswith("MDELYK"):
        raise AssertionError(f"{row['candidate_id']}: C 端 MDELYK 未保留")
    if STANDARD_AA_PATTERN.fullmatch(sequence) is None:
        raise AssertionError(f"{row['candidate_id']}: 序列含有非标准氨基酸")
    row["sequence"] = sequence


def _append_candidate(
    selected: "OrderedDict[str, dict[str, str]]",
    merged_by_id: dict[str, dict[str, str]],
    candidate_id: str,
    *,
    reason: str,
    priority: int,
) -> None:
    row = merged_by_id.get(candidate_id)
    if row is None:
        raise KeyError(f"找不到必须导出的候选：{candidate_id}")
    _validate_export_sequence(row)
    if candidate_id not in selected:
        selected[candidate_id] = dict(row)
        selected[candidate_id]["reason_for_export"] = reason
        selected[candidate_id]["alphafold_priority"] = str(priority)
        return
    selected[candidate_id]["reason_for_export"] += f";{reason}"
    selected[candidate_id]["alphafold_priority"] = str(
        min(int(selected[candidate_id]["alphafold_priority"]), priority)
    )


def select_alphafold_candidates(
    pareto_rows: Sequence[dict[str, str]],
    merged_by_id: dict[str, dict[str, str]],
    *,
    min_candidates: int = 18,
) -> list[dict[str, str]]:
    """按 v2 收敛规则选择 AlphaFold 验证候选。"""

    selected: "OrderedDict[str, dict[str, str]]" = OrderedDict()
    pareto_sorted = sorted(pareto_rows, key=lambda row: _safe_int(row.get("selection_rank")))

    sfgfp_balanced = [row for row in pareto_sorted if row.get("recommendation_group") == "sfgfp_balanced"]
    for row in sfgfp_balanced[:8]:
        _append_candidate(
            selected,
            merged_by_id,
            row["candidate_id"],
            reason="sfgfp_balanced_top8",
            priority=2,
        )

    required_reasons = {
        "brightness_first_v2_000013": ("required_R73Q_I128S_balanced_motif", 1),
        "brightness_first_v2_000035": ("required_highest_saprot_pll", 1),
        "brightness_first_v2_000068": ("required_highest_brightness", 1),
        "brightness_first_v2_000715": ("required_mainline_rescue_success", 1),
    }
    for candidate_id, (reason, priority) in required_reasons.items():
        _append_candidate(selected, merged_by_id, candidate_id, reason=reason, priority=priority)

    watchlist = [
        row
        for row in pareto_sorted
        if row.get("recommendation_group") == "watchlist"
        and _safe_float(row.get("brightness_pred")) >= OFFICIAL_SFGFP_BRIGHTNESS
        and _safe_float(row.get("PLL")) >= -740.0
    ]
    watchlist = sorted(watchlist, key=lambda row: _safe_float(row.get("brightness_pred")), reverse=True)
    for row in watchlist[:5]:
        _append_candidate(
            selected,
            merged_by_id,
            row["candidate_id"],
            reason="watchlist_high_brightness_pll_ge_-740",
            priority=4,
        )

    companion_exploration = [
        row
        for row in pareto_sorted
        if row.get("parent_type") == "companion_highbright"
        and _safe_float(row.get("brightness_pred")) >= OFFICIAL_SFGFP_BRIGHTNESS
    ]
    if companion_exploration:
        row = sorted(companion_exploration, key=lambda item: _safe_float(item.get("brightness_pred")), reverse=True)[0]
        _append_candidate(
            selected,
            merged_by_id,
            row["candidate_id"],
            reason="companion_exploration_not_main_recommendation",
            priority=8,
        )

    # 若规则命中不足 18 条，用 Pareto 排序靠前的候选补足，确保验证包信息密度足够。
    for row in pareto_sorted:
        if len(selected) >= min_candidates:
            break
        _append_candidate(
            selected,
            merged_by_id,
            row["candidate_id"],
            reason="pareto_top_fill_to_minimum_18",
            priority=5,
        )

    return sorted(
        selected.values(),
        key=lambda row: (
            _safe_int(row.get("alphafold_priority")),
            _safe_int(row.get("pareto_rank")),
            -_safe_float(row.get("brightness_pred")),
            -_safe_float(row.get("saprot_pll")),
        ),
    )


def write_export_files(rows: Sequence[dict[str, str]], output_dir: Path) -> tuple[Path, Path, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = output_dir / "brightness_first_v2_alphafold_candidates.fa"
    csv_path = output_dir / "brightness_first_v2_alphafold_candidates.csv"
    report_path = output_dir / "brightness_first_v2_alphafold_report.md"

    with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    fasta_records = [
        (
            (
                f"{row['candidate_id']} priority={row['alphafold_priority']} "
                f"category={row['category']} reason={row['reason_for_export']}"
            ),
            row["sequence"],
        )
        for row in rows
    ]
    write_fasta_records(fasta_path, fasta_records)
    write_report(rows, report_path)
    return fasta_path, csv_path, report_path


def _yes_no(value: bool) -> str:
    return "是" if value else "否"


def write_report(rows: Sequence[dict[str, str]], report_path: Path) -> None:
    """写出 AlphaFold 验证包逐条说明。"""

    lines = [
        "# brightness-first v2 AlphaFold 验证包",
        "",
        "## baseline",
        f"- 官方 sfGFP brightness = {OFFICIAL_SFGFP_BRIGHTNESS}",
        f"- 官方 sfGFP SaProt PLL = {OFFICIAL_SFGFP_PLL}",
        "",
        f"导出候选数：{len(rows)}",
        "",
        "## 候选说明",
    ]
    for row in rows:
        brightness = _safe_float(row["brightness_pred"])
        pll = _safe_float(row["saprot_pll"])
        total_mutations = _safe_int(row.get("total_mutations_from_sfgfp"), default=999)
        is_mainline = row.get("parent_type") == "mainline_or_archive_stability"
        is_companion = "companion_exploration" in row.get("reason_for_export", "")
        high_priority = _safe_int(row.get("alphafold_priority"), default=9) <= 2
        lines.extend(
            [
                "",
                f"### {row['candidate_id']}",
                f"- category: {row['category']}",
                f"- brightness = {brightness:.6f}，超过官方：{_yes_no(brightness >= OFFICIAL_SFGFP_BRIGHTNESS)}",
                f"- SaProt PLL = {pll:.6f}，超过官方：{_yes_no(pll >= OFFICIAL_SFGFP_PLL)}",
                f"- 低突变：{_yes_no(total_mutations <= 4)}，total_mutations_from_sfgfp = {total_mutations}",
                f"- 推荐优先 AlphaFold：{_yes_no(high_priority)}，priority = {row['alphafold_priority']}",
                f"- mainline rescue：{_yes_no(is_mainline)}",
                f"- companion exploration：{_yes_no(is_companion)}",
                f"- mutations_from_sfgfp: {row['mutations_from_sfgfp']}",
                f"- reason_for_export: {row['reason_for_export']}",
            ]
        )

    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def assert_safe_output_dir(output_dir: Path) -> None:
    resolved = output_dir.resolve()
    protected = [
        DEFAULT_V2_DIR.resolve(),
        (PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library").resolve(),
    ]
    for path in protected:
        if resolved == path or resolved.is_relative_to(path):
            raise ValueError(f"AlphaFold 验证包不能写入受保护目录：{path}")


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="从 brightness-first v2 结果导出 AlphaFold 验证包。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--pareto-csv", type=Path, default=DEFAULT_PARETO_CSV, help="v2 Pareto selection CSV")
    parser.add_argument("--brightness-csv", type=Path, default=DEFAULT_BRIGHTNESS_CSV, help="v2 LightGBM scores CSV")
    parser.add_argument("--saprot-csv", type=Path, default=DEFAULT_SAPROT_CSV, help="v2 SaProt scores CSV")
    parser.add_argument("--metadata-csv", type=Path, default=DEFAULT_METADATA_CSV, help="v2 metadata CSV")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="AlphaFold 验证包输出目录")
    parser.add_argument("--min-candidates", type=positive_int, default=18, help="至少导出候选数")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    assert_safe_output_dir(args.output_dir)
    pareto_rows = read_csv_rows(args.pareto_csv)
    brightness_rows = read_csv_rows(args.brightness_csv)
    saprot_rows = read_csv_rows(args.saprot_csv)
    metadata_rows = read_csv_rows(args.metadata_csv)
    merged = merge_v2_tables(pareto_rows, brightness_rows, saprot_rows, metadata_rows)
    selected = select_alphafold_candidates(pareto_rows, merged, min_candidates=args.min_candidates)
    fasta_path, csv_path, report_path = write_export_files(selected, args.output_dir)

    required = {"brightness_first_v2_000013", "brightness_first_v2_000035", "brightness_first_v2_000068", "brightness_first_v2_000715"}
    exported_ids = {row["candidate_id"] for row in selected}
    missing = sorted(required - exported_ids)
    if missing:
        raise AssertionError(f"AlphaFold 验证包缺少必须候选：{missing}")

    print("brightness-first v2 AlphaFold 验证包已导出")
    print(f"候选数 = {len(selected)}")
    print(f"FASTA = {fasta_path}")
    print(f"CSV = {csv_path}")
    print(f"report = {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
