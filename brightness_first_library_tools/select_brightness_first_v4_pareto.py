#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""合并 v4 亮度和 SaProt 评分，输出 Pareto ranked 表与 Top10 AlphaFold FASTA。"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import write_fasta_records  # noqa: E402


DEFAULT_V4_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v4"
DEFAULT_CANDIDATE_CSV = DEFAULT_V4_DIR / "brightness_first_v4_all_candidates.csv"
DEFAULT_BRIGHTNESS_CSV = DEFAULT_V4_DIR / "brightness_lgb_scores.csv"
DEFAULT_SAPROT_CSV = DEFAULT_V4_DIR / "saprot_outputs" / "saprot_scores.csv"
DEFAULT_OUTPUT_CSV = DEFAULT_V4_DIR / "brightness_first_v4_pareto_ranked.csv"
DEFAULT_TOP10_FASTA = DEFAULT_V4_DIR / "brightness_first_v4_top10_for_alphafold.fa"

BENCHMARK_IDS = (
    "brightness_first_v2_000013",
    "brightness_first_v2_000715",
    "brightness_first_v2_000035",
    "brightness_first_v2_000068",
    "mainline_rescue_v3_000014",
    "brightness_first_v2_000018",
)

OUTPUT_FIELDS = [
    "selection_rank",
    "candidate_id",
    "library_group",
    "pareto_tier",
    "candidate_layer",
    "brightness_score",
    "saprot_pll",
    "saprot_pll_per_residue",
    "structure_risk_count",
    "structure_risk_flags",
    "parent_id",
    "parent_source",
    "mutations_vs_sfgfp",
    "mutations_vs_parent",
    "num_mutations_vs_sfgfp",
    "num_mutations_vs_parent",
    "injected_core_mutations",
    "preserved_core_mutations",
    "auxiliary_mutations",
    "forbidden_mutation_violation",
    "candidate_sequence",
]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def _candidate_id(row: dict[str, str]) -> str:
    return row.get("candidate_id") or row.get("Seq_ID") or row.get("sequence_id") or ""


def _sequence(row: dict[str, str]) -> str:
    for key in ("candidate_sequence", "sequence", "Sequence"):
        if row.get(key):
            return re.sub(r"\s+", "", row[key]).upper()
    return ""


def _float_value(row: dict[str, str], keys: Sequence[str], default: float = 0.0) -> float:
    for key in keys:
        value = row.get(key)
        if value in (None, ""):
            continue
        try:
            return float(value)
        except ValueError:
            continue
    return default


def load_benchmark_rows() -> list[dict[str, object]]:
    """从已有 v2/v3 Pareto 表补入 benchmark 对照，不覆盖 v4 排名。"""

    rows: list[dict[str, object]] = []
    sources = [
        PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2" / "brightness_first_pareto_selection.csv",
        PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "mainline_rescue_v3_pareto_selection.csv",
    ]
    seen: set[str] = set()
    for path in sources:
        for row in read_csv_rows(path):
            cid = _candidate_id(row)
            if cid not in BENCHMARK_IDS or cid in seen:
                continue
            seen.add(cid)
            rows.append(
                {
                    "candidate_id": cid,
                    "library_group": "benchmark_control_v2_v3",
                    "brightness_score": _float_value(row, ("brightness_pred", "brightness_score")),
                    "saprot_pll": _float_value(row, ("PLL", "saprot_pll")),
                    "saprot_pll_per_residue": _float_value(row, ("PLL_per_residue", "saprot_pll_per_residue")),
                    "parent_id": row.get("parent_id", ""),
                    "parent_source": row.get("parent_source", str(path)),
                    "mutations_vs_sfgfp": row.get("mutations_from_sfgfp", ""),
                    "mutations_vs_parent": row.get("mutations_from_parent", ""),
                    "num_mutations_vs_sfgfp": row.get("total_mutations_from_sfgfp", ""),
                    "num_mutations_vs_parent": "",
                    "injected_core_mutations": row.get("injected_brightness_mutations", ""),
                    "preserved_core_mutations": "",
                    "auxiliary_mutations": row.get("added_v3_mutations", ""),
                    "forbidden_mutation_violation": "",
                    "candidate_sequence": _sequence(row),
                    "structure_risk_flags": "benchmark_control",
                }
            )
    return rows


def merge_scores(
    candidate_rows: Sequence[dict[str, str]],
    brightness_rows: Sequence[dict[str, str]],
    saprot_rows: Sequence[dict[str, str]],
    *,
    include_benchmarks: bool,
) -> list[dict[str, object]]:
    brightness_by_id = {_candidate_id(row): row for row in brightness_rows if _candidate_id(row)}
    saprot_by_id = {_candidate_id(row): row for row in saprot_rows if _candidate_id(row)}
    merged: list[dict[str, object]] = []
    for candidate in candidate_rows:
        cid = _candidate_id(candidate)
        if not cid:
            continue
        brightness = brightness_by_id.get(cid)
        saprot = saprot_by_id.get(cid)
        if not brightness or not saprot:
            continue
        merged.append(
            {
                "candidate_id": cid,
                "library_group": candidate.get("library_group", ""),
                "brightness_score": _float_value(brightness, ("brightness_score", "brightness_pred", "PredictedBrightness")),
                "saprot_pll": _float_value(saprot, ("saprot_pll", "PLL", "pll")),
                "saprot_pll_per_residue": _float_value(saprot, ("saprot_pll_per_residue", "PLL_per_residue", "pll_per_residue")),
                "parent_id": candidate.get("parent_id", ""),
                "parent_source": candidate.get("parent_source", ""),
                "mutations_vs_sfgfp": candidate.get("mutations_vs_sfgfp", ""),
                "mutations_vs_parent": candidate.get("mutations_vs_parent", ""),
                "num_mutations_vs_sfgfp": candidate.get("num_mutations_vs_sfgfp", ""),
                "num_mutations_vs_parent": candidate.get("num_mutations_vs_parent", ""),
                "injected_core_mutations": candidate.get("injected_core_mutations", ""),
                "preserved_core_mutations": candidate.get("preserved_core_mutations", ""),
                "auxiliary_mutations": candidate.get("auxiliary_mutations", ""),
                "forbidden_mutation_violation": candidate.get("forbidden_mutation_violation", ""),
                "candidate_sequence": candidate.get("candidate_sequence") or _sequence(brightness) or _sequence(saprot),
                "structure_risk_flags": "",
            }
        )
    if include_benchmarks:
        existing = {str(row["candidate_id"]) for row in merged}
        for row in load_benchmark_rows():
            if str(row["candidate_id"]) not in existing:
                merged.append(row)
                existing.add(str(row["candidate_id"]))
    if not merged:
        raise ValueError("未能合并任何 v4 评分记录，请检查 candidate_id 是否一致。")
    return merged


def dominates(first: dict[str, object], second: dict[str, object]) -> bool:
    return (
        float(first["brightness_score"]) >= float(second["brightness_score"])
        and float(first["saprot_pll"]) >= float(second["saprot_pll"])
        and (
            float(first["brightness_score"]) > float(second["brightness_score"])
            or float(first["saprot_pll"]) > float(second["saprot_pll"])
        )
    )


def assign_pareto_tiers(rows: list[dict[str, object]]) -> None:
    remaining = set(range(len(rows)))
    tier = 1
    while remaining:
        front = [
            index
            for index in list(remaining)
            if not any(dominates(rows[other], rows[index]) for other in remaining if other != index)
        ]
        for index in front:
            rows[index]["pareto_tier"] = tier
            remaining.remove(index)
        tier += 1


def structure_risk(row: dict[str, object]) -> tuple[int, str]:
    flags: list[str] = []
    group = str(row.get("library_group", ""))
    mutations = str(row.get("mutations_vs_sfgfp", ""))
    injected = str(row.get("injected_core_mutations", ""))
    violation = str(row.get("forbidden_mutation_violation", ""))
    pll = float(row["saprot_pll"])

    if violation:
        flags.append("forbidden_violation")
    if "F145Y" in mutations or "F145Y" in injected:
        flags.append("145Y_core_shift")
    if "H148S" in mutations or "H148S" in injected:
        flags.append("148S_core_shift")
    if "V206K" in mutations or "V206K" in injected:
        flags.append("206K_core_shift")
    if group == "companion_high_bright_repair_v4":
        flags.append("companion_repair_high_reward")
    if pll < -760.0:
        flags.append("pll_low")
    return len(set(flags)), ";".join(sorted(set(flags))) if flags else "none"


def assign_layers_and_sort(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    assign_pareto_tiers(rows)
    for row in rows:
        risk_count, flags = structure_risk(row)
        row["structure_risk_count"] = risk_count
        row["structure_risk_flags"] = row.get("structure_risk_flags") or flags
        brightness = float(row["brightness_score"])
        pll = float(row["saprot_pll"])
        group = str(row.get("library_group", ""))
        if group == "companion_high_bright_repair_v4":
            layer = "companion repair 高风险高收益型"
        elif brightness >= 3.7:
            layer = "极高亮探索型"
        elif brightness >= 3.0 and pll >= -735.0:
            layer = "平衡稳健型"
        elif pll >= -726.0 or group == "benchmark_control_v2_v3":
            layer = "稳定性保底型"
        else:
            layer = "极高亮探索型" if any(flag in str(row["structure_risk_flags"]) for flag in ("145Y", "148S", "206K")) else "平衡稳健型"
        row["candidate_layer"] = layer

    rows.sort(
        key=lambda row: (
            int(row["pareto_tier"]),
            -float(row["brightness_score"]),
            -float(row["saprot_pll"]),
            int(row["structure_risk_count"]),
            str(row["candidate_id"]),
        )
    )
    for rank, row in enumerate(rows, start=1):
        row["selection_rank"] = rank
    return rows


def select_top10(rows: Sequence[dict[str, object]], *, top_n: int = 10) -> list[dict[str, object]]:
    """按分层约束选择 AlphaFold Top10。"""

    selected: list[dict[str, object]] = []
    selected_ids: set[str] = set()

    def add_from_group(group: str, min_count: int, *, pll_floor: float | None = None) -> None:
        for row in rows:
            if len([item for item in selected if item["library_group"] == group]) >= min_count:
                return
            if str(row["library_group"]) != group:
                continue
            if str(row["candidate_id"]) in selected_ids:
                continue
            if pll_floor is not None and float(row["saprot_pll"]) < pll_floor:
                continue
            selected.append(row)
            selected_ids.add(str(row["candidate_id"]))

    add_from_group("sfGFP_core_high_bright_v4", 2)
    add_from_group("mainline_000715_core_extension_v4", 2)
    add_from_group("companion_high_bright_repair_v4", 2, pll_floor=-760.0)
    add_from_group("benchmark_control_v2_v3", 2)

    for row in rows:
        if len(selected) >= top_n:
            break
        if str(row["candidate_id"]) in selected_ids:
            continue
        selected.append(row)
        selected_ids.add(str(row["candidate_id"]))
    return selected[:top_n]


def write_ranked_csv(rows: Sequence[dict[str, object]], output_csv: Path) -> None:
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_top10_fasta(rows: Sequence[dict[str, object]], top10_fasta: Path) -> None:
    fasta_records = [
        (
            (
                f"{row['candidate_id']} rank={row['selection_rank']} tier={row['pareto_tier']} "
                f"group={row['library_group']} brightness={float(row['brightness_score']):.6f} "
                f"pll={float(row['saprot_pll']):.6f}"
            ),
            str(row["candidate_sequence"]),
        )
        for row in rows
        if row.get("candidate_sequence")
    ]
    write_fasta_records(top10_fasta, fasta_records)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="合并 v4 LightGBM / SaProt 评分，输出 Pareto ranked CSV 和 Top10 AlphaFold FASTA。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--candidate-csv", type=Path, default=DEFAULT_CANDIDATE_CSV, help="v4 all_candidates CSV")
    parser.add_argument("--brightness-csv", type=Path, default=DEFAULT_BRIGHTNESS_CSV, help="LightGBM 亮度评分 CSV")
    parser.add_argument("--saprot-csv", type=Path, default=DEFAULT_SAPROT_CSV, help="SaProt saprot_scores.csv")
    parser.add_argument("--output-csv", type=Path, default=DEFAULT_OUTPUT_CSV, help="Pareto ranked 输出 CSV")
    parser.add_argument("--top10-fasta", type=Path, default=DEFAULT_TOP10_FASTA, help="Top10 AlphaFold FASTA")
    parser.add_argument("--top-n", type=int, default=10, help="导出 AlphaFold FASTA 数量")
    parser.add_argument(
        "--include-benchmarks",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="是否从现有 v2/v3 Pareto 表补入 benchmark 对照",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    candidate_rows = read_csv_rows(args.candidate_csv)
    brightness_rows = read_csv_rows(args.brightness_csv)
    saprot_rows = read_csv_rows(args.saprot_csv)
    rows = merge_scores(
        candidate_rows,
        brightness_rows,
        saprot_rows,
        include_benchmarks=args.include_benchmarks,
    )
    ranked = assign_layers_and_sort(rows)
    top10 = select_top10(ranked, top_n=args.top_n)
    write_ranked_csv(ranked, args.output_csv)
    write_top10_fasta(top10, args.top10_fasta)
    print("brightness-first v4 Pareto 筛选完成")
    print(f"合并候选数 = {len(ranked)}")
    print(f"分层统计 = {dict(Counter(str(row['candidate_layer']) for row in ranked))}")
    print(f"Top10 分组统计 = {dict(Counter(str(row['library_group']) for row in top10))}")
    print(f"Pareto ranked CSV = {args.output_csv}")
    print(f"Top10 AlphaFold FASTA = {args.top10_fasta}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
