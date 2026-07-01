#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""汇总 brightness-first v4 亮度、SaProt 和 Pareto 初筛结果。"""

from __future__ import annotations

import csv
import shutil
import statistics as stats
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
V4_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v4"
SUMMARY_MD = V4_DIR / "brightness_first_v4_scoring_summary.md"


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_fasta_ids(path: Path) -> list[str]:
    ids: list[str] = []
    if not path.is_file():
        return ids
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def fmt_float(value: object, digits: int = 6) -> str:
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return ""


def distribution(values: Sequence[float]) -> dict[str, str]:
    if not values:
        return {"count": "0", "mean": "", "median": "", "max": "", "min": ""}
    ordered = sorted(values)
    return {
        "count": str(len(values)),
        "mean": fmt_float(sum(values) / len(values)),
        "median": fmt_float(stats.median(ordered)),
        "max": fmt_float(max(ordered)),
        "min": fmt_float(min(ordered)),
    }


def table(headers: Sequence[str], rows: Sequence[Sequence[object]]) -> list[str]:
    output = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for row in rows:
        output.append("| " + " | ".join(str(item) for item in row) + " |")
    return output


def top_rows(rows: Iterable[dict[str, object]], key: str, *, limit: int = 20) -> list[dict[str, object]]:
    return sorted(rows, key=lambda row: float(row[key]), reverse=True)[:limit]


def main() -> int:
    manifest_rows = read_csv_rows(V4_DIR / "brightness_first_v4_manifest.csv")
    manifest = {row["candidate_id"]: row for row in manifest_rows}
    brightness_rows = read_csv_rows(V4_DIR / "brightness_lgb_scores.csv")
    primary_saprot_rows = read_csv_rows(V4_DIR / "saprot_outputs" / "saprot_scores.csv")
    diversity_saprot_rows = read_csv_rows(V4_DIR / "saprot_outputs_diversity" / "saprot_scores.csv")
    pareto_rows = read_csv_rows(V4_DIR / "brightness_first_v4_pareto_ranked.csv")
    top10_ids = read_fasta_ids(V4_DIR / "brightness_first_v4_top10_for_alphafold.fa")

    brightness_by_id = {
        row["candidate_id"]: float(row["brightness_pred"])
        for row in brightness_rows
        if row.get("candidate_id") and row.get("brightness_pred")
    }
    saprot_by_id = {
        (row.get("Seq_ID") or row.get("candidate_id")): float(row.get("PLL") or row.get("pll"))
        for row in diversity_saprot_rows
        if (row.get("Seq_ID") or row.get("candidate_id")) and (row.get("PLL") or row.get("pll"))
    }
    saprot_per_res_by_id = {
        (row.get("Seq_ID") or row.get("candidate_id")): row.get("PLL_per_residue") or row.get("pll_per_residue", "")
        for row in diversity_saprot_rows
        if row.get("Seq_ID") or row.get("candidate_id")
    }

    joined_brightness: list[dict[str, object]] = []
    for candidate_id, score in brightness_by_id.items():
        meta = manifest.get(candidate_id, {})
        joined_brightness.append(
            {
                "candidate_id": candidate_id,
                "library_group": meta.get("library_group", "unknown"),
                "brightness_score": score,
                "mutations": meta.get("mutations_vs_sfgfp", ""),
            }
        )

    joined_saprot: list[dict[str, object]] = []
    for candidate_id, pll in saprot_by_id.items():
        meta = manifest.get(candidate_id, {})
        if not meta:
            continue
        joined_saprot.append(
            {
                "candidate_id": candidate_id,
                "library_group": meta.get("library_group", "unknown"),
                "brightness_score": brightness_by_id.get(candidate_id, ""),
                "saprot_pll": pll,
                "saprot_pll_per_residue": saprot_per_res_by_id.get(candidate_id, ""),
                "mutations": meta.get("mutations_vs_sfgfp", ""),
            }
        )

    brightness_by_group: dict[str, list[float]] = defaultdict(list)
    for row in joined_brightness:
        brightness_by_group[str(row["library_group"])].append(float(row["brightness_score"]))

    saprot_by_group: dict[str, list[float]] = defaultdict(list)
    for row in joined_saprot:
        saprot_by_group[str(row["library_group"])].append(float(row["saprot_pll"]))

    brightness_table_rows = []
    for group in sorted(brightness_by_group):
        dist = distribution(brightness_by_group[group])
        group_top = top_rows([row for row in joined_brightness if row["library_group"] == group], "brightness_score", limit=10)
        brightness_table_rows.append(
            [
                group,
                dist["count"],
                dist["mean"],
                dist["median"],
                dist["max"],
                ", ".join(f"{row['candidate_id']}({fmt_float(row['brightness_score'], 3)})" for row in group_top),
            ]
        )

    pll_table_rows = []
    for group in sorted(saprot_by_group):
        dist = distribution(saprot_by_group[group])
        pll_table_rows.append([group, dist["count"], dist["mean"], dist["median"], dist["max"], dist["min"]])

    pareto_tier0 = [row for row in pareto_rows if row.get("pareto_tier") == "1"]
    pareto_tier1 = [row for row in pareto_rows if row.get("pareto_tier") == "2"]
    top10_rows = [row for row in pareto_rows if row.get("candidate_id") in set(top10_ids)]
    top10_rows.sort(key=lambda row: top10_ids.index(row["candidate_id"]) if row["candidate_id"] in top10_ids else 999)

    benchmark_ids = [
        "brightness_first_v2_000013",
        "brightness_first_v2_000715",
        "brightness_first_v2_000035",
        "brightness_first_v2_000068",
        "mainline_rescue_v3_000014",
        "brightness_first_v2_000018",
    ]
    benchmark_rows = [row for row in pareto_rows if row.get("candidate_id") in benchmark_ids]

    lines: list[str] = [
        "# brightness-first v4 scoring summary",
        "",
        "## 总览",
        "",
        f"- v4 总候选数：{len(manifest_rows)}",
        f"- LightGBM 亮度评分成功数：{len(brightness_by_id)}",
        f"- primary SaProt prefiltered 成功数：{len(primary_saprot_rows)}",
        f"- diversity SaProt 成功数：{len(diversity_saprot_rows)}",
        f"- Pareto 合并候选数（含 benchmark）：{len(pareto_rows)}",
        "",
        "## 每组亮度分布",
        "",
    ]
    lines.extend(table(["library_group", "count", "mean", "median", "max", "top10"], brightness_table_rows))
    lines.extend(["", "## 每组 SaProt PLL 分布", ""])
    lines.extend(table(["library_group", "count", "mean", "median", "max", "min"], pll_table_rows))

    lines.extend(["", "## v4 全库 Top 20 亮度候选", ""])
    lines.extend(
        table(
            ["rank", "candidate_id", "library_group", "brightness", "mutations_vs_sfgfp"],
            [
                [idx, row["candidate_id"], row["library_group"], fmt_float(row["brightness_score"]), row["mutations"]]
                for idx, row in enumerate(top_rows(joined_brightness, "brightness_score", limit=20), start=1)
            ],
        )
    )

    lines.extend(["", "## v4 已评分面板 Top 20 PLL 候选", ""])
    lines.extend(
        table(
            ["rank", "candidate_id", "library_group", "PLL", "brightness", "mutations_vs_sfgfp"],
            [
                [
                    idx,
                    row["candidate_id"],
                    row["library_group"],
                    fmt_float(row["saprot_pll"]),
                    fmt_float(row["brightness_score"]),
                    row["mutations"],
                ]
                for idx, row in enumerate(top_rows(joined_saprot, "saprot_pll", limit=20), start=1)
            ],
        )
    )

    lines.extend(["", "## Pareto tier 0 / tier 1", ""])
    lines.append("脚本输出 `pareto_tier=1` 表示第一前沿；本报告把它记为 tier 0。")
    lines.extend(["", "### tier 0", ""])
    lines.extend(
        table(
            ["candidate_id", "library_group", "brightness", "PLL", "layer", "mutations"],
            [
                [
                    row["candidate_id"],
                    row["library_group"],
                    row["brightness_score"],
                    row["saprot_pll"],
                    row["candidate_layer"],
                    row["mutations_vs_sfgfp"],
                ]
                for row in pareto_tier0
            ],
        )
    )
    lines.extend(["", "### tier 1", ""])
    lines.extend(
        table(
            ["candidate_id", "library_group", "brightness", "PLL", "layer", "mutations"],
            [
                [
                    row["candidate_id"],
                    row["library_group"],
                    row["brightness_score"],
                    row["saprot_pll"],
                    row["candidate_layer"],
                    row["mutations_vs_sfgfp"],
                ]
                for row in pareto_tier1
            ],
        )
    )

    lines.extend(["", "## 推荐 Top10 AlphaFold 候选", ""])
    lines.extend(
        table(
            ["rank", "candidate_id", "library_group", "layer", "brightness", "PLL", "mutations"],
            [
                [
                    idx,
                    row["candidate_id"],
                    row["library_group"],
                    row["candidate_layer"],
                    row["brightness_score"],
                    row["saprot_pll"],
                    row["mutations_vs_sfgfp"],
                ]
                for idx, row in enumerate(top10_rows, start=1)
            ],
        )
    )

    lines.extend(["", "## benchmark 对照", ""])
    lines.extend(
        table(
            ["candidate_id", "brightness", "PLL", "pareto_tier", "layer", "mutations"],
            [
                [
                    row["candidate_id"],
                    row["brightness_score"],
                    row["saprot_pll"],
                    row["pareto_tier"],
                    row["candidate_layer"],
                    row["mutations_vs_sfgfp"],
                ]
                for row in benchmark_rows
            ],
        )
    )

    lines.extend(["", "## 分层统计", ""])
    layer_counts = Counter(row.get("candidate_layer", "") for row in pareto_rows)
    lines.extend([f"- {layer}: {count}" for layer, count in sorted(layer_counts.items())])

    if SUMMARY_MD.exists():
        shutil.copy2(SUMMARY_MD, SUMMARY_MD.with_suffix(SUMMARY_MD.suffix + ".bak"))
    SUMMARY_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"summary = {SUMMARY_MD}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
