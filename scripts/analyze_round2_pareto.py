# -*- coding: utf-8 -*-
"""Round2 local hill-climb scoring merge and Pareto analysis."""

from __future__ import annotations

import math
import shutil
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
ROUND2_DIR = ROOT / "notebook_pipeline_run" / "brightness_local_hillclimb_round2"
SCORING_DIR = ROUND2_DIR / "scoring"
SAPROT_DIR = ROUND2_DIR / "saprot_outputs"
TOP700_DIR = ROOT / "notebook_pipeline_run" / "saprot_top700_brightness_prefiltered"
FROZEN_DIR = ROOT / "notebook_pipeline_run" / "alphafold_qc_frozen_pool_round1"
GLOBAL_DIR = ROOT / "notebook_pipeline_run" / "round2_global_pareto_analysis"

ROUND2_MANIFEST = ROUND2_DIR / "brightness_local_hillclimb_round2_manifest.csv"
ROUND2_LGB = SCORING_DIR / "round2_lgb_scores.csv"
ROUND2_SAPROT = SAPROT_DIR / "saprot_scores.csv"
TOP700_MERGED = TOP700_DIR / "top700_brightness_saprot_merged.csv"
FROZEN_MANIFEST = FROZEN_DIR / "alphafold_qc_frozen_pool_manifest.csv"

BENCHMARKS = {
    "brightness_first_v2_000068": {"brightness": 3.074668, "pll": -730.042822},
    "brightness_first_v2_000013": {"brightness": 3.044551, "pll": -724.087437},
    "std_sfgfp_238_1118": {"brightness": 3.003847, "pll": -726.071964},
    "brightness_first_v2_000018": {"brightness": 2.950590, "pll": -723.952964},
    "brightness_first_v2_000035": {"brightness": 2.832766, "pll": -720.485596},
}

REQUIRED_CONTROLS = [
    "brightness_first_v2_000068",
    "brightness_first_v2_000013",
    "brightness_first_v2_000018",
    "brightness_first_v2_000035",
]


def read_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, encoding="utf-8")


def backup_if_exists(path: Path) -> None:
    if not path.exists():
        return
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup = path.with_name(f"{path.name}.bak_{stamp}")
    shutil.copy2(path, backup)


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    backup_if_exists(path)
    df.to_csv(path, index=False, encoding="utf-8")


def write_text(text: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    backup_if_exists(path)
    path.write_text(text, encoding="utf-8")


def write_fasta(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    backup_if_exists(path)
    lines: list[str] = []
    for row in df.itertuples(index=False):
        desc = (
            f">{row.recommended_id} role={row.recommendation_role} "
            f"brightness={row.PredictedBrightness:.6f} PLL={row.PLL:.6f} "
            f"mutations={row.Mutations}"
        )
        lines.append(desc)
        seq = row.Sequence
        lines.extend(seq[i : i + 80] for i in range(0, len(seq), 80))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def pareto_tiers(df: pd.DataFrame, brightness_col: str, pll_col: str) -> pd.Series:
    values = df[[brightness_col, pll_col]].to_numpy(dtype=float)
    remaining = set(range(len(values)))
    tiers = [-1] * len(values)
    tier = 0
    while remaining:
        current_front: list[int] = []
        for i in remaining:
            bi, pi = values[i]
            dominated = False
            for j in remaining:
                if i == j:
                    continue
                bj, pj = values[j]
                if bj >= bi and pj >= pi and (bj > bi or pj > pi):
                    dominated = True
                    break
            if not dominated:
                current_front.append(i)
        for i in current_front:
            tiers[i] = tier
        remaining.difference_update(current_front)
        tier += 1
    return pd.Series(tiers, index=df.index, dtype="int64")


def classify_source(source: str, source_group: str, seq_id: str) -> str:
    text = f"{source} {source_group} {seq_id}".lower()
    if "benchmark_passthrough" in text or "brightness_benchmark_passthrough" in text:
        return "benchmark_passthrough"
    if "round2" in text:
        return "round2_local_hillclimb"
    if "local_hillclimb" in text:
        return "round1_local_hillclimb"
    if "smart_mask" in text:
        return "smart_mask"
    if "esm3" in text:
        return "esm3"
    if "mpnn" in text:
        return "mpnn"
    return "other"


def dominates(candidate_brightness: float, candidate_pll: float, ref_brightness: float, ref_pll: float) -> bool:
    return (
        candidate_brightness >= ref_brightness
        and candidate_pll >= ref_pll
        and (candidate_brightness > ref_brightness or candidate_pll > ref_pll)
    )


def first_existing_columns(df: pd.DataFrame, names: list[str]) -> pd.Series:
    for name in names:
        if name in df.columns:
            return df[name]
    return pd.Series([pd.NA] * len(df), index=df.index)


def format_table(df: pd.DataFrame, cols: list[str], limit: int | None = None) -> str:
    if limit is not None:
        df = df.head(limit)
    if df.empty:
        return "_无_"
    return df[cols].to_markdown(index=False)


def prepare_round2() -> tuple[pd.DataFrame, pd.DataFrame]:
    manifest = read_csv(ROUND2_MANIFEST)
    lgb = read_csv(ROUND2_LGB)
    saprot = read_csv(ROUND2_SAPROT)

    merged = manifest.merge(
        lgb[["candidate_id", "brightness_rank", "brightness_pred"]],
        on="candidate_id",
        how="left",
        validate="one_to_one",
    )
    saprot_small = saprot.rename(columns={"Seq_ID": "candidate_id", "Rank": "saprot_rank"})
    merged = merged.merge(
        saprot_small[["candidate_id", "saprot_rank", "PLL", "PLL_per_residue"]],
        on="candidate_id",
        how="left",
        validate="one_to_one",
    )
    merged = merged.rename(
        columns={
            "sequence": "Sequence",
            "brightness_pred": "PredictedBrightness",
            "mutations_vs_sfgfp": "Mutations",
            "num_mutations_vs_sfgfp": "Mutation_Count",
        }
    )
    merged["source_label"] = "round2_local_hillclimb"
    merged["pareto_tier"] = pareto_tiers(merged, "PredictedBrightness", "PLL")
    merged = merged.sort_values(
        ["pareto_tier", "PredictedBrightness", "PLL"], ascending=[True, False, False]
    ).reset_index(drop=True)
    merged.insert(0, "round2_rank", range(1, len(merged) + 1))

    group_cols = ["candidate_layer", "parent_id"]
    summaries = []
    for group_col in group_cols:
        summary = (
            merged.groupby(group_col, dropna=False)
            .agg(
                count=("candidate_id", "count"),
                brightness_max=("PredictedBrightness", "max"),
                brightness_mean=("PredictedBrightness", "mean"),
                brightness_median=("PredictedBrightness", "median"),
                pll_max=("PLL", "max"),
                pll_mean=("PLL", "mean"),
                pll_median=("PLL", "median"),
                pll_min=("PLL", "min"),
            )
            .reset_index()
            .rename(columns={group_col: "group_value"})
        )
        summary.insert(0, "group_type", group_col)
        summaries.append(summary)
    source_summary = pd.concat(summaries, ignore_index=True)

    write_csv(merged, ROUND2_DIR / "round2_brightness_saprot_merged.csv")
    write_csv(source_summary, ROUND2_DIR / "round2_source_group_summary.csv")
    write_csv(merged, ROUND2_DIR / "round2_pareto_ranked.csv")
    return merged, source_summary


def prepare_global(round2: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    top700 = read_csv(TOP700_MERGED)
    frozen = read_csv(FROZEN_MANIFEST)

    top_rows = pd.DataFrame(
        {
            "record_id": top700["Seq_ID"],
            "preferred_id": first_existing_columns(top700, ["original_id", "Seq_ID"]).fillna(top700["Seq_ID"]),
            "source": top700.get("source", pd.Series([""] * len(top700))),
            "source_group": top700.get("source_group", pd.Series([""] * len(top700))),
            "source_label": [
                classify_source(str(s), str(g), str(i))
                for s, g, i in zip(
                    top700.get("source", pd.Series([""] * len(top700))),
                    top700.get("source_group", pd.Series([""] * len(top700))),
                    top700["Seq_ID"],
                )
            ],
            "PredictedBrightness": top700["PredictedBrightness"],
            "PLL": top700["PLL"],
            "PLL_per_residue": top700["PLL_per_residue"],
            "Mutations": top700.get("Mutations", pd.Series([""] * len(top700))),
            "Mutation_Count": top700.get("Mutation_Count", pd.Series([pd.NA] * len(top700))),
            "Sequence": top700["Sequence"],
            "candidate_layer": pd.NA,
            "parent_id": pd.NA,
            "is_round2": False,
            "is_frozen_baseline": False,
            "source_priority": 2,
        }
    )
    top_rows.loc[top_rows["source_label"].eq("benchmark_passthrough"), "source_priority"] = 1

    frozen_rows = pd.DataFrame(
        {
            "record_id": frozen["Seq_ID"],
            "preferred_id": frozen["requested_id"],
            "source": frozen.get("source", pd.Series([""] * len(frozen))),
            "source_group": frozen.get("source_group", pd.Series([""] * len(frozen))),
            "source_label": "frozen_baseline",
            "PredictedBrightness": frozen["PredictedBrightness"],
            "PLL": frozen["PLL"],
            "PLL_per_residue": frozen["PLL_per_residue"],
            "Mutations": frozen["Mutations"],
            "Mutation_Count": frozen["Mutation_Count"],
            "Sequence": frozen["Sequence"],
            "candidate_layer": pd.NA,
            "parent_id": pd.NA,
            "is_round2": False,
            "is_frozen_baseline": True,
            "source_priority": 0,
        }
    )

    round2_rows = pd.DataFrame(
        {
            "record_id": round2["candidate_id"],
            "preferred_id": round2["candidate_id"],
            "source": "brightness_local_hillclimb_round2",
            "source_group": round2["parent_source_group"],
            "source_label": "round2_local_hillclimb",
            "PredictedBrightness": round2["PredictedBrightness"],
            "PLL": round2["PLL"],
            "PLL_per_residue": round2["PLL_per_residue"],
            "Mutations": round2["Mutations"],
            "Mutation_Count": round2["Mutation_Count"],
            "Sequence": round2["Sequence"],
            "candidate_layer": round2["candidate_layer"],
            "parent_id": round2["parent_id"],
            "is_round2": True,
            "is_frozen_baseline": False,
            "source_priority": 3,
        }
    )

    all_rows = pd.concat([frozen_rows, top_rows, round2_rows], ignore_index=True)
    all_rows["sort_brightness"] = all_rows["PredictedBrightness"].astype(float)
    all_rows["sort_pll"] = all_rows["PLL"].astype(float)
    all_rows = all_rows.sort_values(
        ["Sequence", "source_priority", "sort_brightness", "sort_pll"],
        ascending=[True, True, False, False],
    )

    deduped_rows = []
    for _, group in all_rows.groupby("Sequence", sort=False):
        keep = group.iloc[0].copy()
        duplicates = group.iloc[1:]
        keep["duplicate_count"] = len(duplicates)
        keep["duplicate_ids"] = ";".join(duplicates["record_id"].astype(str).tolist())
        keep["duplicate_sources"] = ";".join(duplicates["source_label"].astype(str).tolist())
        round2_dups = duplicates.loc[duplicates["is_round2"], "record_id"].astype(str).tolist()
        keep["round2_duplicate_ids"] = ";".join(round2_dups)
        kept_id = str(keep["preferred_id"])
        keep["duplicate_of"] = kept_id if round2_dups else ""
        deduped_rows.append(keep)

    global_merged = pd.DataFrame(deduped_rows).drop(columns=["sort_brightness", "sort_pll"])
    global_merged["pareto_tier"] = pareto_tiers(global_merged, "PredictedBrightness", "PLL")
    global_merged = global_merged.sort_values(
        ["pareto_tier", "PredictedBrightness", "PLL"], ascending=[True, False, False]
    ).reset_index(drop=True)
    global_merged.insert(0, "global_rank", range(1, len(global_merged) + 1))

    group_summary = (
        global_merged.groupby("source_label", dropna=False)
        .agg(
            count=("record_id", "count"),
            brightness_max=("PredictedBrightness", "max"),
            brightness_mean=("PredictedBrightness", "mean"),
            brightness_median=("PredictedBrightness", "median"),
            pll_max=("PLL", "max"),
            pll_mean=("PLL", "mean"),
            pll_median=("PLL", "median"),
            pll_min=("PLL", "min"),
            pareto_tier0=("pareto_tier", lambda s: int((s == 0).sum())),
        )
        .reset_index()
        .sort_values(["pareto_tier0", "brightness_max"], ascending=[False, False])
    )

    write_csv(global_merged, GLOBAL_DIR / "round2_global_merged.csv")
    write_csv(global_merged, GLOBAL_DIR / "round2_global_pareto_ranked.csv")
    write_csv(group_summary, GLOBAL_DIR / "round2_global_source_group_summary.csv")
    return global_merged, group_summary, all_rows


@dataclass
class Decision:
    has_b_gt_3074668: bool
    has_b_gt_3044551_pll_ge_730: bool
    has_b_ge_300_pll_ge_730: bool
    has_b_ge_290_pll_ge_724: bool
    has_b_gt_307_pll_ge_735: bool
    has_b_ge_280_pll_ge_722: bool
    dominated_benchmarks: list[str]
    unique_dominated_benchmarks: list[str]
    clear_round2_gain: bool


def compute_decision(round2: pd.DataFrame, known_sequences: set[str]) -> Decision:
    unique_round2 = round2[~round2["Sequence"].isin(known_sequences)].copy()
    dominated = []
    unique_dominated = []
    for ref_id, ref in BENCHMARKS.items():
        mask = round2.apply(
            lambda row: dominates(
                float(row["PredictedBrightness"]), float(row["PLL"]), ref["brightness"], ref["pll"]
            ),
            axis=1,
        )
        if bool(mask.any()):
            dominated.append(ref_id)
        unique_mask = unique_round2.apply(
            lambda row: dominates(
                float(row["PredictedBrightness"]), float(row["PLL"]), ref["brightness"], ref["pll"]
            ),
            axis=1,
        )
        if bool(unique_mask.any()):
            unique_dominated.append(ref_id)
    has_b_gt_3044551_pll_ge_730 = bool(
        ((round2["PredictedBrightness"] > 3.044551) & (round2["PLL"] >= -730)).any()
    )
    has_b_ge_300_pll_ge_730 = bool(
        ((round2["PredictedBrightness"] >= 3.0) & (round2["PLL"] >= -730)).any()
    )
    has_b_ge_290_pll_ge_724 = bool(
        ((round2["PredictedBrightness"] >= 2.9) & (round2["PLL"] >= -724)).any()
    )
    unique_clear_gain = bool(
        (
            ((unique_round2["PredictedBrightness"] >= 3.0) & (unique_round2["PLL"] >= -730))
            | ((unique_round2["PredictedBrightness"] >= 2.9) & (unique_round2["PLL"] >= -724))
        ).any()
    ) or bool(unique_dominated)
    return Decision(
        has_b_gt_3074668=bool((round2["PredictedBrightness"] > 3.074668).any()),
        has_b_gt_3044551_pll_ge_730=has_b_gt_3044551_pll_ge_730,
        has_b_ge_300_pll_ge_730=has_b_ge_300_pll_ge_730,
        has_b_ge_290_pll_ge_724=has_b_ge_290_pll_ge_724,
        has_b_gt_307_pll_ge_735=bool(
            ((round2["PredictedBrightness"] > 3.07) & (round2["PLL"] >= -735)).any()
        ),
        has_b_ge_280_pll_ge_722=bool(
            ((round2["PredictedBrightness"] >= 2.8) & (round2["PLL"] >= -722)).any()
        ),
        dominated_benchmarks=dominated,
        unique_dominated_benchmarks=unique_dominated,
        clear_round2_gain=unique_clear_gain,
    )


def select_recommendations(round2: pd.DataFrame, global_merged: pd.DataFrame, decision: Decision) -> pd.DataFrame:
    picks: list[dict[str, object]] = []

    for control_id in REQUIRED_CONTROLS:
        candidates = global_merged[
            (global_merged["preferred_id"].astype(str) == control_id)
            | (global_merged["record_id"].astype(str) == control_id)
        ]
        if candidates.empty:
            candidates = global_merged[global_merged["record_id"].astype(str).str.contains(control_id, regex=False)]
        if not candidates.empty:
            row = candidates.iloc[0]
            role = "benchmark 对照"
            if control_id == "brightness_first_v2_000068":
                role = "最高亮度探索"
            elif control_id == "brightness_first_v2_000013":
                role = "平衡主力"
            elif control_id in {"brightness_first_v2_000018", "brightness_first_v2_000035"}:
                role = "benchmark 对照"
            picks.append(
                {
                    "recommended_id": control_id,
                    "source_record_id": row["record_id"],
                    "recommendation_role": role,
                    "source_label": row["source_label"],
                    "PredictedBrightness": row["PredictedBrightness"],
                    "PLL": row["PLL"],
                    "Mutations": row["Mutations"],
                    "Sequence": row["Sequence"],
                    "rationale": "必含 benchmark/frozen 对照",
                }
            )

    if decision.clear_round2_gain:
        round2_unique = round2.copy()
        round2_unique["is_duplicate_in_global"] = round2_unique["Sequence"].isin(
            global_merged.loc[~global_merged["source_label"].eq("round2_local_hillclimb"), "Sequence"]
        )
        new_round2 = round2_unique[~round2_unique["is_duplicate_in_global"]].copy()
        candidate_sets = [
            (
                "最高亮度探索",
                new_round2.sort_values(["PredictedBrightness", "PLL"], ascending=[False, False]).head(1),
            ),
            (
                "平衡主力",
                new_round2[
                    (new_round2["PredictedBrightness"] >= 3.0) & (new_round2["PLL"] >= -730)
                ].sort_values(["PredictedBrightness", "PLL"], ascending=[False, False]).head(2),
            ),
            (
                "稳定性保底",
                new_round2[new_round2["PredictedBrightness"] >= 2.8]
                .sort_values(["PLL", "PredictedBrightness"], ascending=[False, False])
                .head(1),
            ),
            (
                "round2 新增增益候选",
                new_round2[
                    (new_round2["pareto_tier"] <= 1)
                    | ((new_round2["PredictedBrightness"] >= 2.8) & (new_round2["PLL"] >= -722))
                ]
                .sort_values(["pareto_tier", "PredictedBrightness", "PLL"], ascending=[True, False, False])
                .head(4),
            ),
        ]
        seen = {str(pick["recommended_id"]) for pick in picks}
        for role, frame in candidate_sets:
            for row in frame.itertuples(index=False):
                if row.candidate_id in seen:
                    continue
                picks.append(
                    {
                        "recommended_id": row.candidate_id,
                        "source_record_id": row.candidate_id,
                        "recommendation_role": role,
                        "source_label": "round2_local_hillclimb",
                        "PredictedBrightness": row.PredictedBrightness,
                        "PLL": row.PLL,
                        "Mutations": row.Mutations,
                        "Sequence": row.Sequence,
                        "rationale": "round2 达到亮度/PLL 联合阈值，建议小规模 AF/QC 验证",
                    }
                )
                seen.add(row.candidate_id)
                if len([p for p in picks if p["source_label"] == "round2_local_hillclimb"]) >= 4:
                    break
            if len([p for p in picks if p["source_label"] == "round2_local_hillclimb"]) >= 4:
                break
    else:
        frozen = read_csv(FROZEN_MANIFEST)
        seen = {str(pick["recommended_id"]) for pick in picks}
        for row in frozen.itertuples(index=False):
            if row.requested_id in seen:
                continue
            picks.append(
                {
                    "recommended_id": row.requested_id,
                    "source_record_id": row.Seq_ID,
                    "recommendation_role": "稳定性保底",
                    "source_label": "frozen_baseline",
                    "PredictedBrightness": row.PredictedBrightness,
                    "PLL": row.PLL,
                    "Mutations": row.Mutations,
                    "Sequence": row.Sequence,
                    "rationale": "round2 未形成清晰增益，保留 frozen 8 条为主",
                }
            )
            seen.add(row.requested_id)
            if len(picks) >= 8:
                break

    recs = pd.DataFrame(picks).drop_duplicates("recommended_id").head(10)
    write_csv(recs, GLOBAL_DIR / "round2_recommended_af_qc_candidates.csv")
    write_fasta(recs, GLOBAL_DIR / "round2_recommended_af_qc_candidates.fa")
    return recs


def build_round2_summary(round2: pd.DataFrame, source_summary: pd.DataFrame, decision: Decision) -> str:
    top_b = round2.sort_values(["PredictedBrightness", "PLL"], ascending=[False, False])
    top_p = round2.sort_values(["PLL", "PredictedBrightness"], ascending=[False, False])
    tier01 = round2[round2["pareto_tier"].isin([0, 1])]
    threshold_hits = pd.concat(
        [
            round2[(round2["PredictedBrightness"] > 3.07) & (round2["PLL"] >= -735)].assign(
                hit_rule="brightness > 3.07 且 PLL >= -735"
            ),
            round2[(round2["PredictedBrightness"] >= 3.0) & (round2["PLL"] >= -730)].assign(
                hit_rule="brightness >= 3.0 且 PLL >= -730"
            ),
            round2[(round2["PredictedBrightness"] >= 2.9) & (round2["PLL"] >= -724)].assign(
                hit_rule="brightness >= 2.9 且 PLL >= -724"
            ),
            round2[(round2["PredictedBrightness"] >= 2.8) & (round2["PLL"] >= -722)].assign(
                hit_rule="brightness >= 2.8 且 PLL >= -722"
            ),
        ],
        ignore_index=True,
    ).drop_duplicates(["candidate_id", "hit_rule"])

    cols = ["candidate_id", "PredictedBrightness", "PLL", "Mutations", "candidate_layer", "parent_id", "pareto_tier"]
    text = [
        "# Round2 Brightness/SaProt Scoring Summary",
        "",
        "## 核心结论",
        "",
        f"- LightGBM 行数：{len(round2)}；brightness 空值：{int(round2['PredictedBrightness'].isna().sum())}。",
        f"- SaProt 行数：{len(round2)}；PLL 空值：{int(round2['PLL'].isna().sum())}；实际 mask_batch_size：6。",
        f"- 最高 brightness：{top_b.iloc[0]['candidate_id']} = {top_b.iloc[0]['PredictedBrightness']:.6f}，突变 {top_b.iloc[0]['Mutations']}，PLL {top_b.iloc[0]['PLL']:.6f}。",
        f"- 最高 PLL：{top_p.iloc[0]['candidate_id']} = {top_p.iloc[0]['PLL']:.6f}，brightness {top_p.iloc[0]['PredictedBrightness']:.6f}，突变 {top_p.iloc[0]['Mutations']}。",
        f"- brightness > 3.074668：{int((round2['PredictedBrightness'] > 3.074668).sum())}；> 3.044551：{int((round2['PredictedBrightness'] > 3.044551).sum())}；> 3.003847：{int((round2['PredictedBrightness'] > 3.003847).sum())}。",
        f"- brightness >= 3.07 / 3.0 / 2.9 / 2.8：{int((round2['PredictedBrightness'] >= 3.07).sum())} / {int((round2['PredictedBrightness'] >= 3.0).sum())} / {int((round2['PredictedBrightness'] >= 2.9).sum())} / {int((round2['PredictedBrightness'] >= 2.8).sum())}。",
        f"- PLL >= -724 / -730 / -735：{int((round2['PLL'] >= -724).sum())} / {int((round2['PLL'] >= -730).sum())} / {int((round2['PLL'] >= -735).sum())}。",
        "",
        "## Round2 Top20 Brightness",
        "",
        format_table(top_b, cols, 20),
        "",
        "## Round2 Top20 PLL",
        "",
        format_table(top_p, cols, 20),
        "",
        "## Round2 Pareto Tier 0/1",
        "",
        format_table(tier01.sort_values(["pareto_tier", "PredictedBrightness", "PLL"], ascending=[True, False, False]), cols),
        "",
        "## 命中阈值候选",
        "",
        format_table(threshold_hits, ["hit_rule", *cols]),
        "",
        "## Source/Parent 分组统计",
        "",
        source_summary.to_markdown(index=False),
    ]
    return "\n".join(text) + "\n"


def build_global_summary(
    round2: pd.DataFrame,
    global_merged: pd.DataFrame,
    global_summary: pd.DataFrame,
    all_rows: pd.DataFrame,
    recs: pd.DataFrame,
    decision: Decision,
) -> str:
    round2_sequences = set(round2["Sequence"])
    known_sequences = set(all_rows.loc[~all_rows["is_round2"], "Sequence"])
    repeated_count = len(round2_sequences & known_sequences)
    tier0 = global_merged[global_merged["pareto_tier"] == 0]
    round2_tier0 = tier0[tier0["source_label"].eq("round2_local_hillclimb")]
    dominated = ", ".join(decision.dominated_benchmarks) if decision.dominated_benchmarks else "无"
    unique_dominated = (
        ", ".join(decision.unique_dominated_benchmarks)
        if decision.unique_dominated_benchmarks
        else "无"
    )
    suggestion = (
        "建议进入小规模 AlphaFold/QC：保留 4 条 benchmark 对照，并加入 2-4 条 unique round2 联合阈值候选。"
        if decision.clear_round2_gain
        else "不建议立即扩大 AlphaFold/QC；建议仍以 frozen 8 条为主，本轮 round2 只作为重复 motif/近邻证据。"
    )
    repeat_note = (
        f"round2 有 {repeated_count}/{len(round2)} 条序列与 top700/frozen 已有序列重复，说明本轮高分区域显著接近已有 v2/round1 motif。"
    )

    tier_cols = [
        "global_rank",
        "preferred_id",
        "record_id",
        "source_label",
        "PredictedBrightness",
        "PLL",
        "Mutations",
        "duplicate_count",
        "round2_duplicate_ids",
    ]
    rec_cols = [
        "recommended_id",
        "recommendation_role",
        "source_label",
        "PredictedBrightness",
        "PLL",
        "Mutations",
        "rationale",
    ]
    text = [
        "# Round2 vs Benchmark Decision Summary",
        "",
        "## 必答问题",
        "",
        f"1. round2 是否出现 brightness > 3.074668 的候选？{'是' if decision.has_b_gt_3074668 else '否'}。",
        f"2. round2 是否出现 brightness > 3.044551 且 PLL 不低于 -730 的候选？{'是' if decision.has_b_gt_3044551_pll_ge_730 else '否'}。",
        f"3. round2 是否出现 brightness >= 3.0 且 PLL >= -730 的候选？{'是' if decision.has_b_ge_300_pll_ge_730 else '否'}。",
        f"4. round2 是否出现 brightness >= 2.9 且 PLL >= -724 的候选？{'是' if decision.has_b_ge_290_pll_ge_724 else '否'}。",
        f"5. round2 是否支配指定 benchmark？raw round2：{dominated}；去除 top700/frozen 重复后的 unique round2：{unique_dominated}。",
        f"6. round2 是否只是重复或接近已有 v2 motif？{repeat_note}",
        f"7. 是否建议进入 AlphaFold/QC？{suggestion}",
        "8. 推荐候选如下。",
        "",
        "## 推荐 AF/QC 候选",
        "",
        format_table(recs, rec_cols),
        "",
        "## 全局 Pareto Tier 0",
        "",
        format_table(tier0.sort_values(["PredictedBrightness", "PLL"], ascending=[False, False]), tier_cols),
        "",
        "## Round2 全局 Tier 0 候选",
        "",
        format_table(round2_tier0, tier_cols),
        "",
        "## 全局来源统计",
        "",
        global_summary.to_markdown(index=False),
    ]
    return "\n".join(text) + "\n"


def main() -> None:
    round2, round2_summary = prepare_round2()
    global_merged, global_summary, all_rows = prepare_global(round2)
    known_sequences = set(all_rows.loc[~all_rows["is_round2"], "Sequence"])
    decision = compute_decision(round2, known_sequences)
    recs = select_recommendations(round2, global_merged, decision)
    write_text(build_round2_summary(round2, round2_summary, decision), ROUND2_DIR / "round2_scoring_summary.md")
    write_text(
        build_global_summary(round2, global_merged, global_summary, all_rows, recs, decision),
        GLOBAL_DIR / "round2_vs_benchmark_decision_summary.md",
    )

    print("round2_rows", len(round2))
    print("global_rows", len(global_merged))
    print("recommendations", len(recs))
    print("round2_max_brightness", round2["PredictedBrightness"].max())
    print("round2_max_pll", round2["PLL"].max())
    print("clear_round2_gain", decision.clear_round2_gain)


if __name__ == "__main__":
    main()
