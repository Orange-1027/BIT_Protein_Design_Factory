#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""合并亮度预测和 SaProt PLL，生成亮度优先 Pareto 候选草稿。"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path
from typing import Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


OFFICIAL_SFGFP_BRIGHTNESS = 2.5920704734323987
OFFICIAL_SFGFP_PLL = -726.847674
DEFAULT_LIBRARY_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
DEFAULT_BRIGHTNESS_CSV = DEFAULT_LIBRARY_DIR / "brightness_first_lgb_scores.csv"
DEFAULT_SAPROT_CSV = DEFAULT_LIBRARY_DIR / "saprot_outputs" / "saprot_scores.csv"
DEFAULT_METADATA_CSV = DEFAULT_LIBRARY_DIR / "brightness_first_mutation_library_metadata.csv"
DEFAULT_OUTPUT_CSV = DEFAULT_LIBRARY_DIR / "brightness_first_pareto_selection.csv"
DEFAULT_DRAFT_SUBMISSION = DEFAULT_LIBRARY_DIR / "competition_submission_brightness_first_draft.csv"
DEFAULT_OUTPUT_PREFIX = "brightness_first"
DEFAULT_REPORT_MD = DEFAULT_LIBRARY_DIR / "brightness_first_pareto_report.md"

SELECTION_FIELDS = [
    "selection_rank",
    "candidate_id",
    "pareto_rank",
    "recommendation_group",
    "combined_selection_score",
    "brightness_pred",
    "PLL",
    "PLL_per_residue",
    "brightness_rank",
    "saprot_rank",
    "brightness_percentile",
    "stability_percentile",
    "parent_id",
    "parent_source",
    "source_name",
    "parent_type",
    "seed_id",
    "seed_type",
    "mutation_policy",
    "locked_core_positions",
    "generated_strategy",
    "motif_name",
    "should_use_for_brightness_main_result",
    "mutations_from_parent",
    "mutations_from_sfgfp",
    "total_mutations_from_sfgfp",
    "inherited_success_motif_from_000715",
    "added_v3_mutations",
    "injected_brightness_mutations",
    "companion_core_preserved",
    "companion_core_positions",
    "companion_reversion_positions",
    "companion_reversion_count",
    "companion_added_repair_mutations",
    "sequence",
]

METADATA_PASSTHROUGH_FIELDS = [
    "source_name",
    "parent_type",
    "seed_id",
    "seed_type",
    "mutation_policy",
    "locked_core_positions",
    "generated_strategy",
    "motif_name",
    "should_use_for_brightness_main_result",
    "total_mutations_from_sfgfp",
    "inherited_success_motif_from_000715",
    "added_v3_mutations",
    "companion_core_preserved",
    "companion_core_positions",
    "companion_reversion_positions",
    "companion_reversion_count",
    "companion_added_repair_mutations",
]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_metadata_by_candidate(path: Path | None) -> dict[str, dict[str, str]]:
    """读取 v2 metadata；缺失时允许只依赖亮度 CSV 中携带的字段。"""

    if path is None or not path.is_file():
        return {}
    return {
        row["candidate_id"]: row
        for row in read_csv_rows(path)
        if row.get("candidate_id")
    }


def _float(row: dict[str, object], column: str) -> float:
    return float(row[column])


def _rank_percentiles(rows: list[dict[str, object]], value_column: str, output_column: str) -> None:
    """给越大越好的指标计算百分位。"""

    sorted_values = sorted(float(row[value_column]) for row in rows)
    n = len(sorted_values)
    for row in rows:
        value = float(row[value_column])
        less_or_equal = sum(1 for candidate in sorted_values if candidate <= value)
        row[output_column] = less_or_equal / n if n else 0.0


def merge_brightness_and_saprot(
    brightness_rows: Sequence[dict[str, str]],
    saprot_rows: Sequence[dict[str, str]],
    metadata_rows_by_id: dict[str, dict[str, str]] | None = None,
) -> list[dict[str, object]]:
    """按 candidate_id / Seq_ID 合并亮度和 SaProt 表。"""

    metadata_rows_by_id = metadata_rows_by_id or {}
    brightness_by_id = {
        row.get("candidate_id", "") or row.get("Seq_ID", ""): row
        for row in brightness_rows
        if row.get("candidate_id") or row.get("Seq_ID")
    }

    merged: list[dict[str, object]] = []
    for saprot_row in saprot_rows:
        candidate_id = saprot_row.get("Seq_ID") or saprot_row.get("candidate_id") or ""
        brightness_row = brightness_by_id.get(candidate_id)
        if not brightness_row:
            continue
        metadata_row = metadata_rows_by_id.get(candidate_id, {})
        sequence = saprot_row.get("Sequence") or brightness_row.get("sequence") or brightness_row.get("Sequence") or ""
        row = {
            "candidate_id": candidate_id,
            "brightness_pred": float(brightness_row.get("brightness_pred") or brightness_row.get("PredictedBrightness") or 0.0),
            "PLL": float(saprot_row.get("PLL") or saprot_row.get("pll") or 0.0),
            "PLL_per_residue": float(saprot_row.get("PLL_per_residue") or saprot_row.get("pll_per_residue") or 0.0),
            "brightness_rank": int(float(brightness_row.get("brightness_rank") or brightness_row.get("Brightness_Rank") or 0)),
            "saprot_rank": int(float(saprot_row.get("Rank") or saprot_row.get("saprot_rank") or 0)),
            "parent_id": brightness_row.get("parent_id") or metadata_row.get("parent_id", ""),
            "parent_source": brightness_row.get("parent_source") or metadata_row.get("parent_source", ""),
            "mutations_from_parent": brightness_row.get("mutations_from_parent") or metadata_row.get("mutations_from_parent", ""),
            "mutations_from_sfgfp": brightness_row.get("mutations_from_sfgfp") or metadata_row.get("mutations_from_sfgfp", ""),
            "injected_brightness_mutations": (
                brightness_row.get("injected_brightness_mutations")
                or metadata_row.get("injected_brightness_mutations", "")
            ),
            "sequence": sequence,
        }
        for field in METADATA_PASSTHROUGH_FIELDS:
            row[field] = brightness_row.get(field) or metadata_row.get(field, "")
        merged.append(row)

    if not merged:
        raise ValueError("亮度 CSV 和 SaProt CSV 没有匹配到共同 candidate_id。")
    return merged


def dominates(first: dict[str, object], second: dict[str, object]) -> bool:
    """判断 first 是否在亮度和 PLL 两个目标上支配 second。"""

    first_brightness = _float(first, "brightness_pred")
    first_pll = _float(first, "PLL")
    second_brightness = _float(second, "brightness_pred")
    second_pll = _float(second, "PLL")
    return (
        first_brightness >= second_brightness
        and first_pll >= second_pll
        and (first_brightness > second_brightness or first_pll > second_pll)
    )


def assign_pareto_ranks(rows: list[dict[str, object]]) -> None:
    """非支配排序；pareto_rank=1 表示第一前沿。"""

    remaining = set(range(len(rows)))
    rank = 1
    while remaining:
        front: list[int] = []
        for index in list(remaining):
            if not any(dominates(rows[other], rows[index]) for other in remaining if other != index):
                front.append(index)
        for index in front:
            rows[index]["pareto_rank"] = rank
            remaining.remove(index)
        rank += 1


def assign_recommendation_groups(
    rows: list[dict[str, object]],
    *,
    brightness_threshold: float,
    pll_threshold: float,
    classification_mode: str = "brightness_first_v2",
) -> None:
    """按指定规则给候选分组。"""

    for row in rows:
        brightness = _float(row, "brightness_pred")
        pll = _float(row, "PLL")
        parent_type = str(row.get("parent_type", ""))
        generated_strategy = str(row.get("generated_strategy", "")).lower()

        if classification_mode == "mainline_rescue_v3":
            if pll < -760.0:
                group = "reject_low_stability"
            elif brightness >= brightness_threshold and pll >= pll_threshold:
                group = "mainline_rescue_v3_primary_success"
            elif brightness >= 3.0 and pll >= -735.0:
                group = "mainline_rescue_v3_secondary_success"
            elif brightness >= 2.5 and pll >= -735.0:
                group = "mainline_rescue_v3_watchlist"
            else:
                group = "watchlist"
            row["recommendation_group"] = group
            continue

        if pll < -760.0:
            group = "reject_low_stability"
        elif parent_type == "sfgfp_reference" and brightness >= brightness_threshold and pll >= pll_threshold:
            group = "sfgfp_balanced"
        elif parent_type == "companion_highbright" and brightness >= 3.5 and pll >= -760.0:
            group = "companion_extreme_brightness"
        elif (
            parent_type == "companion_highbright"
            and brightness >= 3.0
            and pll >= pll_threshold
            and "reversion" in generated_strategy
        ):
            group = "companion_stability_repaired"
        elif parent_type == "companion_highbright" and brightness >= brightness_threshold and pll >= pll_threshold:
            group = "companion_balanced"
        elif (
            parent_type == "mainline_or_archive_stability"
            and brightness >= brightness_threshold
            and pll >= pll_threshold
        ):
            group = "mainline_rescue_success"
        elif brightness >= 2.5 and pll >= -700.0:
            group = "stability_watchlist"
        else:
            group = "watchlist"
        row["recommendation_group"] = group


def score_and_sort_selection(
    rows: list[dict[str, object]],
    *,
    brightness_threshold: float,
    pll_threshold: float,
    classification_mode: str = "brightness_first_v2",
) -> list[dict[str, object]]:
    """计算百分位、综合分、Pareto rank，并生成最终排序。"""

    _rank_percentiles(rows, "brightness_pred", "brightness_percentile")
    _rank_percentiles(rows, "PLL", "stability_percentile")
    assign_pareto_ranks(rows)
    assign_recommendation_groups(
        rows,
        brightness_threshold=brightness_threshold,
        pll_threshold=pll_threshold,
        classification_mode=classification_mode,
    )

    group_priority = {
        "mainline_rescue_v3_primary_success": 0,
        "mainline_rescue_v3_secondary_success": 1,
        "mainline_rescue_v3_watchlist": 2,
        "sfgfp_balanced": 0,
        "companion_stability_repaired": 1,
        "companion_balanced": 2,
        "companion_extreme_brightness": 3,
        "mainline_rescue_success": 4,
        "stability_watchlist": 5,
        "watchlist": 6,
        "reject_low_stability": 7,
    }
    for row in rows:
        row["combined_selection_score"] = (
            0.55 * float(row["brightness_percentile"])
            + 0.45 * float(row["stability_percentile"])
        )

    rows.sort(
        key=lambda item: (
            int(item["pareto_rank"]),
            group_priority.get(str(item["recommendation_group"]), 99),
            -float(item["combined_selection_score"]),
            -float(item["brightness_pred"]),
            -float(item["PLL"]),
        )
    )
    for rank, row in enumerate(rows, start=1):
        row["selection_rank"] = rank
    return rows


def write_selection(rows: Sequence[dict[str, object]], output_csv: Path) -> None:
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SELECTION_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_draft_submission(
    rows: Sequence[dict[str, object]],
    output_csv: Path,
    *,
    team_name: str,
    top_n: int,
) -> None:
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    selected = list(rows[:top_n])
    with output_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["Team_Name", "Seq_ID", "Sequence"])
        writer.writeheader()
        for row in selected:
            writer.writerow(
                {
                    "Team_Name": team_name,
                    "Seq_ID": row["candidate_id"],
                    "Sequence": row["sequence"],
                }
            )


def resolve_classification_mode(output_prefix: str, requested_mode: str) -> str:
    """auto 模式下根据输出前缀选择 v2 或 v3 分类规则。"""

    if requested_mode != "auto":
        return requested_mode
    if output_prefix == "mainline_rescue_v3":
        return "mainline_rescue_v3"
    return "brightness_first_v2"


def _mutation_token_set(mutations: object) -> set[str]:
    text = str(mutations or "")
    if not text or text == "WT":
        return set()
    return {token for token in text.split(":") if token}


def _top_rows_text(rows: Sequence[dict[str, object]], *, limit: int = 5) -> list[str]:
    lines: list[str] = []
    for row in list(rows)[:limit]:
        lines.append(
            "- "
            f"{row['candidate_id']}: brightness={float(row['brightness_pred']):.6f}, "
            f"PLL={float(row['PLL']):.6f}, group={row['recommendation_group']}, "
            f"added={row.get('added_v3_mutations', '') or 'none'}"
        )
    return lines


def write_mainline_rescue_v3_report(
    rows: Sequence[dict[str, object]],
    report_path: Path,
    *,
    brightness_threshold: float,
    pll_threshold: float,
) -> None:
    """写出 v3 mainline rescue 小库的收敛报告。"""

    report_path.parent.mkdir(parents=True, exist_ok=True)
    ranked = list(rows)
    by_id = {str(row["candidate_id"]): row for row in ranked}
    seed_row = by_id.get("mainline_rescue_v3_000715_seed") or by_id.get("brightness_first_v2_000715")
    seed_brightness = float(seed_row["brightness_pred"]) if seed_row else 2.749431111951867
    seed_pll = float(seed_row["PLL"]) if seed_row else -723.042875

    primary = [
        row
        for row in ranked
        if float(row["brightness_pred"]) >= brightness_threshold and float(row["PLL"]) >= pll_threshold
    ]
    secondary = [
        row
        for row in ranked
        if float(row["brightness_pred"]) >= 3.0 and float(row["PLL"]) >= -735.0
    ]
    better_than_seed = [
        row
        for row in ranked
        if (
            float(row["brightness_pred"]) >= seed_brightness
            and float(row["PLL"]) >= seed_pll
            and (
                float(row["brightness_pred"]) > seed_brightness
                or float(row["PLL"]) > seed_pll
            )
        )
    ]

    motif_kept_count = sum(
        1
        for row in ranked
        if str(row.get("inherited_success_motif_from_000715", "")).lower() in {"true", "yes", "1"}
    )

    token_brightness: dict[str, list[float]] = {}
    token_pll: dict[str, list[float]] = {}
    for row in ranked:
        added = str(row.get("added_v3_mutations", "") or "")
        for token in [item for item in added.split(";") if item and item != "none"]:
            token_brightness.setdefault(token, []).append(float(row["brightness_pred"]))
            token_pll.setdefault(token, []).append(float(row["PLL"]))

    brightness_tokens = sorted(
        (
            (token, sum(values) / len(values), len(values))
            for token, values in token_brightness.items()
        ),
        key=lambda item: item[1],
        reverse=True,
    )[:8]
    pll_damage_tokens = sorted(
        (
            (token, sum(values) / len(values), len(values))
            for token, values in token_pll.items()
        ),
        key=lambda item: item[1],
    )[:8]

    group_counts = Counter(str(row["recommendation_group"]) for row in ranked)
    best_brightness = max(ranked, key=lambda row: float(row["brightness_pred"])) if ranked else None
    best_pll = max(ranked, key=lambda row: float(row["PLL"])) if ranked else None

    lines = [
        "# mainline rescue v3 report",
        "",
        "## baseline",
        f"- 官方 sfGFP brightness = {brightness_threshold}",
        f"- 官方 sfGFP SaProt PLL = {pll_threshold}",
        f"- 000715 brightness = {seed_brightness:.6f}",
        f"- 000715 PLL = {seed_pll:.6f}",
        "",
        "## 分类统计",
    ]
    for group, count in sorted(group_counts.items()):
        lines.append(f"- {group}: {count}")

    lines.extend(
        [
            "",
            "## 关键问题回答",
            f"- v3 是否找到比 000715 更好的 mainline rescue 候选：{'是' if better_than_seed else '否'}",
            f"- brightness >= {brightness_threshold} 且 PLL >= {pll_threshold}：{len(primary)} 条",
            f"- brightness >= 3.0 且 PLL >= -735.0：{len(secondary)} 条",
            f"- 是否保留 000715 成功 motif：是，已评分集合中 {motif_kept_count}/{len(ranked)} 条标记保留",
            f"- 是否建议把 v3 最优候选作为主管线亮度-稳定性代表：{'是' if primary else '否'}",
            "",
            "## 最优候选",
        ]
    )
    if best_brightness:
        lines.append(
            f"- 最高亮度：{best_brightness['candidate_id']} "
            f"brightness={float(best_brightness['brightness_pred']):.6f}, PLL={float(best_brightness['PLL']):.6f}"
        )
    if best_pll:
        lines.append(
            f"- 最高 PLL：{best_pll['candidate_id']} "
            f"brightness={float(best_pll['brightness_pred']):.6f}, PLL={float(best_pll['PLL']):.6f}"
        )

    lines.extend(["", "## 优于 000715 的候选"])
    lines.extend(_top_rows_text(better_than_seed, limit=10) if better_than_seed else ["- 未发现双目标同时不低于 000715 且至少一项更优的候选。"])

    lines.extend(["", "## 可能提高亮度的新增突变"])
    if brightness_tokens:
        for token, avg_brightness, count in brightness_tokens:
            lines.append(f"- {token}: 平均 brightness={avg_brightness:.6f}, 出现 {count} 次")
    else:
        lines.append("- 已评分集合中没有额外新增突变 token。")

    lines.extend(["", "## 可能伤害 PLL 的新增突变"])
    if pll_damage_tokens:
        for token, avg_pll, count in pll_damage_tokens:
            lines.append(f"- {token}: 平均 PLL={avg_pll:.6f}, 出现 {count} 次")
    else:
        lines.append("- 已评分集合中没有额外新增突变 token。")

    lines.extend(["", "## 推荐 AlphaFold Server 验证候选"])
    lines.extend(_top_rows_text(primary or ranked, limit=8))

    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="合并亮度优先 LightGBM 分数和 SaProt PLL，输出 Pareto 筛选表和提交草稿。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_LIBRARY_DIR, help="Pareto 输出目录")
    parser.add_argument("--output-prefix", default=DEFAULT_OUTPUT_PREFIX, help="输出文件名前缀")
    parser.add_argument(
        "--classification-mode",
        choices=("auto", "brightness_first_v2", "mainline_rescue_v3"),
        default="auto",
        help="Pareto 推荐分类规则",
    )
    parser.add_argument("--brightness-csv", type=Path, default=DEFAULT_BRIGHTNESS_CSV, help="亮度评分 CSV")
    parser.add_argument("--saprot-csv", type=Path, default=DEFAULT_SAPROT_CSV, help="SaProt saprot_scores.csv")
    parser.add_argument("--metadata-csv", type=Path, default=DEFAULT_METADATA_CSV, help="brightness-first v2 metadata CSV")
    parser.add_argument("--output-csv", type=Path, default=None, help="Pareto 筛选输出 CSV")
    parser.add_argument("--draft-submission", type=Path, default=None, help="候选提交草稿 CSV")
    parser.add_argument("--report-md", type=Path, default=None, help="Pareto 汇总报告 Markdown")
    parser.add_argument("--team-name", default="Brightness_First_Draft", help="草稿 CSV Team_Name")
    parser.add_argument("--draft-top-n", type=positive_int, default=15, help="草稿 CSV 导出数量")
    parser.add_argument("--brightness-threshold", type=float, default=OFFICIAL_SFGFP_BRIGHTNESS, help="官方 sfGFP 亮度阈值")
    parser.add_argument("--pll-threshold", type=float, default=OFFICIAL_SFGFP_PLL, help="官方 sfGFP SaProt PLL 阈值")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    classification_mode = resolve_classification_mode(args.output_prefix, args.classification_mode)
    args.output_csv = args.output_csv or args.output_dir / f"{args.output_prefix}_pareto_selection.csv"
    if args.draft_submission is None:
        if args.output_prefix == DEFAULT_OUTPUT_PREFIX:
            args.draft_submission = args.output_dir / "competition_submission_brightness_first_draft.csv"
        else:
            args.draft_submission = args.output_dir / f"{args.output_prefix}_competition_submission_draft.csv"
    args.report_md = args.report_md or args.output_dir / f"{args.output_prefix}_report.md"
    brightness_rows = read_csv_rows(args.brightness_csv)
    saprot_rows = read_csv_rows(args.saprot_csv)
    metadata_by_id = read_metadata_by_candidate(args.metadata_csv)
    merged = merge_brightness_and_saprot(brightness_rows, saprot_rows, metadata_by_id)
    ranked = score_and_sort_selection(
        merged,
        brightness_threshold=args.brightness_threshold,
        pll_threshold=args.pll_threshold,
        classification_mode=classification_mode,
    )
    write_selection(ranked, args.output_csv)
    write_draft_submission(ranked, args.draft_submission, team_name=args.team_name, top_n=args.draft_top_n)
    if classification_mode == "mainline_rescue_v3":
        write_mainline_rescue_v3_report(
            ranked,
            args.report_md,
            brightness_threshold=args.brightness_threshold,
            pll_threshold=args.pll_threshold,
        )

    group_counts: dict[str, int] = {}
    for row in ranked:
        group = str(row["recommendation_group"])
        group_counts[group] = group_counts.get(group, 0) + 1

    print("亮度优先 Pareto 综合筛选完成")
    print(f"匹配候选数 = {len(ranked)}")
    print(f"分组统计 = {group_counts}")
    print(f"Pareto 筛选 CSV = {args.output_csv}")
    print(f"候选提交草稿 = {args.draft_submission}")
    if classification_mode == "mainline_rescue_v3":
        print(f"v3 报告 = {args.report_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
