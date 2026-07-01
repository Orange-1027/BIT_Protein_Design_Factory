#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""对 partner model Top100 做 raw/repaired SaProt 对照评分并导出 Top10。

本脚本是独立诊断分支，不修改主 pipeline notebook。它把 partner 原始高亮
序列作为诊断对象，同时生成恢复 TYG/MDELYK 的合法版本用于 Top10 选择。
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from brightness_first_library_tools.score_brightness_first_library import (  # noqa: E402
    DEFAULT_ESM_MODEL_NAME,
    DEFAULT_MODEL_PATH,
    score_rows,
    write_scores_csv,
)
from bit_protein_design.sfgfp_standardization import (  # noqa: E402
    SFGFP_TAIL_MOTIF,
    STANDARD_AA_PATTERN,
    load_sfgfp_reference,
    write_fasta_records,
)


DEFAULT_INPUT_CSV = (
    PROJECT_ROOT.parent
    / "Parter Design"
    / "partner_model_more_candidates"
    / "partner_model_top100_20260630_004648.csv"
)
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "partner_top100_saprot_pll_20260630_004648"
DEFAULT_PDB_PATH = PROJECT_ROOT / "notebook_pipeline_run" / "inputs" / "2b3p.pdb"
DEFAULT_FOLDSEEK_CACHE = PROJECT_ROOT / "notebook_pipeline_run" / "mpnn_outputs" / "2b3p_full238_for_saprot.3di.txt"
DEFAULT_SAPROT_SCRIPT = PROJECT_ROOT / "SaProt_critic_agent" / "run_saprot_agent.py"
DEFAULT_EXCLUSION_LIST = PROJECT_ROOT / "题目材料" / "Exclusion_List.csv"

REQUIRED_COLUMNS = {
    "Sequence ID",
    "Sequence",
    "PredictedBrightness",
    "In_Exclusion_List",
}
MANIFEST_FIELDS = [
    "candidate_id",
    "brightness_rank",
    "generated_index",
    "raw_predicted_brightness",
    "raw_mutations_from_partner_csv",
    "raw_sequence",
    "repaired_sequence",
    "raw_mutations_vs_sfgfp",
    "repaired_mutations_vs_sfgfp",
    "mutations_raw_to_repaired",
    "raw_length",
    "repaired_length",
    "raw_tyg_intact",
    "repaired_tyg_intact",
    "raw_terminal_MDELYK",
    "repaired_terminal_MDELYK",
    "raw_starts_with_m",
    "repaired_starts_with_m",
    "raw_standard_238_ok",
    "repaired_standard_238_ok",
    "raw_in_exclusion_list_csv",
    "raw_in_official_exclusion",
    "repaired_in_official_exclusion",
    "forbidden_core_acidic_count",
    "forbidden_core_acidic_sites",
]
COMPARISON_FIELDS = [
    "candidate_id",
    "raw_predicted_brightness",
    "repaired_brightness_pred",
    "brightness_drop_vs_raw",
    "raw_PLL",
    "raw_PLL_per_residue",
    "repaired_PLL",
    "repaired_PLL_per_residue",
    "PLL_drop_repaired_vs_raw",
    "PLL_per_residue_drop_repaired_vs_raw",
    "Pareto_Tier",
    "Top10_Rank",
    "eligible_for_top10",
    "eligibility_notes",
    "raw_mutations_vs_sfgfp",
    "repaired_mutations_vs_sfgfp",
    "mutations_raw_to_repaired",
    "forbidden_core_acidic_count",
    "forbidden_core_acidic_sites",
    "repaired_sequence",
    "raw_sequence",
]
TOP10_FIELDS = [
    "Top10_Rank",
    "candidate_id",
    "repaired_brightness_pred",
    "repaired_PLL",
    "repaired_PLL_per_residue",
    "Pareto_Tier",
    "raw_predicted_brightness",
    "brightness_drop_vs_raw",
    "raw_PLL",
    "PLL_drop_repaired_vs_raw",
    "repaired_mutations_vs_sfgfp",
    "mutations_raw_to_repaired",
    "repaired_sequence",
]
FORBIDDEN_CORE_ACIDIC_POSITIONS = (145, 148, 206)


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    """使用 UTF-8-SIG 读取 CSV，兼容 Excel 生成的 BOM。"""

    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"CSV 没有表头：{path}")
        missing = REQUIRED_COLUMNS - set(reader.fieldnames)
        if missing:
            raise ValueError(f"partner CSV 缺少必要列：{sorted(missing)}")
        return list(reader)


def write_csv(path: Path, rows: Sequence[dict[str, object]], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def compact_sequence(sequence: object) -> str:
    return re.sub(r"\s+", "", str(sequence or "")).upper()


def bool_from_cell(value: object) -> bool:
    return str(value or "").strip().lower() in {"true", "1", "yes", "y"}


def parse_float(value: object) -> float:
    text = str(value or "").strip()
    if not text:
        return math.nan
    return float(text)


def mutation_tokens(reference_sequence: str, candidate_sequence: str) -> str:
    tokens = [
        f"{old}{position}{new}"
        for position, (old, new) in enumerate(zip(reference_sequence, candidate_sequence), start=1)
        if old != new
    ]
    return ":".join(tokens) if tokens else "WT"


def mutation_count(mutations: str) -> int:
    if not mutations or mutations == "WT":
        return 0
    return len([token for token in mutations.split(":") if token])


def repair_partner_sequence(raw_sequence: str) -> str:
    """只修复提交硬约束位点，其他 partner 突变保持不动。"""

    sequence = compact_sequence(raw_sequence)
    if len(sequence) != 238:
        raise ValueError(f"partner 序列长度必须为 238 aa，实际 {len(sequence)}")
    chars = list(sequence)
    chars[0] = "M"
    chars[64:67] = list("TYG")
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)
    return "".join(chars)


def standard_238_ok(sequence: str) -> bool:
    return len(sequence) == 238 and STANDARD_AA_PATTERN.fullmatch(sequence) is not None


def forbidden_core_acidic(sequence: str) -> tuple[int, str]:
    sites = [
        f"{position}{sequence[position - 1]}"
        for position in FORBIDDEN_CORE_ACIDIC_POSITIONS
        if len(sequence) >= position and sequence[position - 1] in {"D", "E"}
    ]
    return len(sites), ":".join(sites) if sites else ""


def load_official_exclusion_sequences(path: Path) -> set[str]:
    if not path.is_file():
        return set()
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "Sequence" not in reader.fieldnames:
            raise ValueError(f"Exclusion_List.csv 必须包含 Sequence 列：{path}")
        return {compact_sequence(row.get("Sequence")) for row in reader if compact_sequence(row.get("Sequence"))}


def build_manifest(
    partner_rows: Sequence[dict[str, str]],
    wt_seq: str,
    official_exclusion_sequences: set[str],
) -> list[dict[str, object]]:
    """构建 raw/repaired 对照 manifest，并在这里完成硬约束统计。"""

    manifest_rows: list[dict[str, object]] = []
    for index, row in enumerate(partner_rows, start=1):
        candidate_id = str(row.get("Sequence ID") or f"Candidate_{index}").strip()
        raw_sequence = compact_sequence(row["Sequence"])
        repaired_sequence = repair_partner_sequence(raw_sequence)
        raw_forbidden_count, raw_forbidden_sites = forbidden_core_acidic(repaired_sequence)
        manifest_rows.append(
            {
                "candidate_id": candidate_id,
                "brightness_rank": row.get("Brightness_Rank", ""),
                "generated_index": row.get("Generated_Index", ""),
                "raw_predicted_brightness": parse_float(row.get("PredictedBrightness")),
                "raw_mutations_from_partner_csv": row.get("Mutations", ""),
                "raw_sequence": raw_sequence,
                "repaired_sequence": repaired_sequence,
                "raw_mutations_vs_sfgfp": mutation_tokens(wt_seq, raw_sequence),
                "repaired_mutations_vs_sfgfp": mutation_tokens(wt_seq, repaired_sequence),
                "mutations_raw_to_repaired": mutation_tokens(raw_sequence, repaired_sequence),
                "raw_length": len(raw_sequence),
                "repaired_length": len(repaired_sequence),
                "raw_tyg_intact": raw_sequence[64:67] == "TYG",
                "repaired_tyg_intact": repaired_sequence[64:67] == "TYG",
                "raw_terminal_MDELYK": raw_sequence.endswith(SFGFP_TAIL_MOTIF),
                "repaired_terminal_MDELYK": repaired_sequence.endswith(SFGFP_TAIL_MOTIF),
                "raw_starts_with_m": raw_sequence.startswith("M"),
                "repaired_starts_with_m": repaired_sequence.startswith("M"),
                "raw_standard_238_ok": standard_238_ok(raw_sequence),
                "repaired_standard_238_ok": standard_238_ok(repaired_sequence),
                "raw_in_exclusion_list_csv": bool_from_cell(row.get("In_Exclusion_List")),
                "raw_in_official_exclusion": raw_sequence in official_exclusion_sequences,
                "repaired_in_official_exclusion": repaired_sequence in official_exclusion_sequences,
                "forbidden_core_acidic_count": raw_forbidden_count,
                "forbidden_core_acidic_sites": raw_forbidden_sites,
            }
        )
    return manifest_rows


def fasta_header(row: dict[str, object], branch: str) -> str:
    return (
        f"{row['candidate_id']} branch={branch} "
        f"raw_predicted_brightness={float(row['raw_predicted_brightness']):.6f} "
        f"mutations_raw_to_repaired={row['mutations_raw_to_repaired']}"
    )


def write_branch_fastas(output_dir: Path, manifest_rows: Sequence[dict[str, object]]) -> tuple[Path, Path]:
    raw_fasta = output_dir / "partner_top100_raw.fa"
    repaired_fasta = output_dir / "partner_top100_tyg_repaired.fa"
    write_fasta_records(raw_fasta, [(fasta_header(row, "raw"), str(row["raw_sequence"])) for row in manifest_rows])
    write_fasta_records(
        repaired_fasta,
        [(fasta_header(row, "tyg_repaired"), str(row["repaired_sequence"])) for row in manifest_rows],
    )
    return raw_fasta, repaired_fasta


def write_empty_exclusion_csv(path: Path) -> None:
    """SaProt 诊断需要完整 100 条，因此评分时传空排除表；最终选择另行硬过滤。"""

    write_csv(path, [], ["Sequence"])


def read_saprot_scores(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def saprot_scores_complete(path: Path, expected_count: int) -> bool:
    rows = read_saprot_scores(path)
    required = {"Seq_ID", "PLL", "PLL_per_residue", "Sequence"}
    return len(rows) == expected_count and bool(rows) and required <= set(rows[0])


def run_command(step_name: str, command: Sequence[str]) -> None:
    """实时转发子进程输出，便于长时间 SaProt 推理时观察进度。"""

    print(f"\n[{step_name}]")
    print(" ".join(str(item) for item in command))
    env = os.environ.copy()
    env.setdefault("PYTHONUTF8", "1")
    env.setdefault("PYTHONIOENCODING", "utf-8")
    process = subprocess.Popen(
        list(command),
        cwd=str(PROJECT_ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        env=env,
    )
    assert process.stdout is not None
    for line in process.stdout:
        print(line, end="")
    return_code = process.wait()
    if return_code != 0:
        raise subprocess.CalledProcessError(return_code, list(command))


def run_saprot_branch(
    *,
    branch_name: str,
    input_fasta: Path,
    output_dir: Path,
    args: argparse.Namespace,
    empty_exclusion_csv: Path,
    expected_count: int,
) -> Path:
    branch_output_dir = output_dir / f"saprot_{branch_name}"
    scores_csv = branch_output_dir / "saprot_scores.csv"
    if not args.force_saprot and saprot_scores_complete(scores_csv, expected_count):
        print(f"{branch_name} SaProt 已有完整结果，跳过重跑：{scores_csv}")
        return scores_csv
    command = [
        sys.executable,
        str(args.saprot_script),
        "--input",
        str(input_fasta),
        "--output-dir",
        str(branch_output_dir),
        "--pdb",
        str(args.pdb_path),
        "--foldseek-cache",
        str(args.foldseek_cache),
        "--foldseek-mode",
        "local",
        "--exclusion-list",
        str(empty_exclusion_csv),
        "--team-name",
        args.team_name,
        "--top-k",
        str(expected_count),
        "--mask-batch-size",
        str(args.mask_batch_size),
        "--dtype",
        args.dtype,
    ]
    run_command(f"SaProt PLL scoring - {branch_name}", command)
    if not saprot_scores_complete(scores_csv, expected_count):
        actual = len(read_saprot_scores(scores_csv))
        raise AssertionError(f"{branch_name} SaProt 输出行数/列不符合预期：{actual}/{expected_count}, {scores_csv}")
    return scores_csv


def brightness_rows_for_repaired(manifest_rows: Sequence[dict[str, object]], input_csv: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for row in manifest_rows:
        mutations = str(row["repaired_mutations_vs_sfgfp"])
        mutation_total = mutation_count(mutations)
        mutated_sites = {
            int(match.group(1))
            for token in mutations.split(":")
            if (match := re.fullmatch(r"[A-Z](\d+)[A-Z]", token))
        }
        important_sites = {73, 128, 158, 163, 175, 206, 232}
        rows.append(
            {
                "candidate_id": row["candidate_id"],
                "sequence": row["repaired_sequence"],
                "parent_id": row["candidate_id"],
                "parent_source": "partner_top100_tyg_repair",
                "source_name": str(input_csv),
                "parent_type": "partner_model_raw_repaired",
                "generated_strategy": "restore_TYG_plus_terminal_MDELYK",
                "mutations_from_parent": row["mutations_raw_to_repaired"],
                "mutations_from_sfgfp": mutations,
                "total_mutations_from_sfgfp": mutation_total,
                "mutation_count": mutation_total,
                "hotspot_count": len(mutated_sites & important_sites),
                "elite_count": len(mutated_sites & important_sites),
            }
        )
    return rows


def score_repaired_brightness(
    manifest_rows: Sequence[dict[str, object]],
    output_csv: Path,
    args: argparse.Namespace,
) -> list[dict[str, object]]:
    """对修复后合法序列重新跑 LightGBM，不能复用 raw partner 分数。"""

    if output_csv.is_file() and not args.force_brightness:
        with output_csv.open("r", encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        if len(rows) == len(manifest_rows) and rows and {"candidate_id", "brightness_pred", "sequence"} <= set(rows[0]):
            print(f"repaired brightness 已有完整结果，跳过重跑：{output_csv}")
            return rows

    rows = brightness_rows_for_repaired(manifest_rows, args.input_csv)
    scored_rows = score_rows(
        rows,
        model_path=args.brightness_model_path,
        esm_model_name=args.esm_model_name,
        batch_size_cpu=args.brightness_batch_size_cpu,
        batch_size_gpu=args.brightness_batch_size_gpu,
    )
    write_scores_csv(scored_rows, output_csv)
    return scored_rows


def by_id(rows: Iterable[dict[str, object]], key: str = "candidate_id") -> dict[str, dict[str, object]]:
    return {str(row[key]): dict(row) for row in rows if row.get(key)}


def saprot_by_id(rows: Iterable[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {str(row["Seq_ID"]): row for row in rows if row.get("Seq_ID")}


def pareto_tiers(rows: list[dict[str, object]], brightness_key: str, stability_key: str) -> dict[str, int]:
    """对 eligible 行计算 Pareto tier，两个目标均为越大越好。"""

    remaining = list(range(len(rows)))
    tiers: dict[str, int] = {}
    tier = 0
    while remaining:
        front: list[int] = []
        for idx in remaining:
            brightness = float(rows[idx][brightness_key])
            stability = float(rows[idx][stability_key])
            dominated = False
            for other_idx in remaining:
                if other_idx == idx:
                    continue
                other_brightness = float(rows[other_idx][brightness_key])
                other_stability = float(rows[other_idx][stability_key])
                if (
                    other_brightness >= brightness
                    and other_stability >= stability
                    and (other_brightness > brightness or other_stability > stability)
                ):
                    dominated = True
                    break
            if not dominated:
                front.append(idx)
        for idx in front:
            tiers[str(rows[idx]["candidate_id"])] = tier
        front_set = set(front)
        remaining = [idx for idx in remaining if idx not in front_set]
        tier += 1
    return tiers


def eligibility(row: dict[str, object]) -> tuple[bool, str]:
    reasons: list[str] = []
    if not bool(row["repaired_standard_238_ok"]):
        reasons.append("not_standard_238")
    if not bool(row["repaired_tyg_intact"]):
        reasons.append("TYG_not_intact")
    if not bool(row["repaired_starts_with_m"]):
        reasons.append("not_starting_with_M")
    if not bool(row["repaired_terminal_MDELYK"]):
        reasons.append("terminal_MDELYK_missing")
    if bool(row["raw_in_exclusion_list_csv"]) or bool(row["repaired_in_official_exclusion"]):
        reasons.append("in_exclusion_list")
    if int(row["forbidden_core_acidic_count"]) > 0:
        reasons.append(f"forbidden_core_acidic={row['forbidden_core_acidic_sites']}")
    return not reasons, ";".join(reasons) if reasons else "pass"


def merge_outputs(
    *,
    manifest_rows: Sequence[dict[str, object]],
    raw_saprot_rows: Sequence[dict[str, str]],
    repaired_saprot_rows: Sequence[dict[str, str]],
    repaired_brightness_rows: Sequence[dict[str, object]],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    raw_saprot = saprot_by_id(raw_saprot_rows)
    repaired_saprot = saprot_by_id(repaired_saprot_rows)
    repaired_brightness = by_id(repaired_brightness_rows)
    comparison_rows: list[dict[str, object]] = []
    eligible_rows: list[dict[str, object]] = []

    for manifest in manifest_rows:
        candidate_id = str(manifest["candidate_id"])
        raw_score = raw_saprot[candidate_id]
        repaired_score = repaired_saprot[candidate_id]
        brightness = repaired_brightness[candidate_id]
        raw_pred = float(manifest["raw_predicted_brightness"])
        repaired_pred = float(brightness["brightness_pred"])
        raw_pll = float(raw_score["PLL"])
        raw_pll_per_residue = float(raw_score["PLL_per_residue"])
        repaired_pll = float(repaired_score["PLL"])
        repaired_pll_per_residue = float(repaired_score["PLL_per_residue"])
        is_eligible, notes = eligibility(manifest)
        row = {
            "candidate_id": candidate_id,
            "raw_predicted_brightness": raw_pred,
            "repaired_brightness_pred": repaired_pred,
            "brightness_drop_vs_raw": repaired_pred - raw_pred,
            "raw_PLL": raw_pll,
            "raw_PLL_per_residue": raw_pll_per_residue,
            "repaired_PLL": repaired_pll,
            "repaired_PLL_per_residue": repaired_pll_per_residue,
            "PLL_drop_repaired_vs_raw": repaired_pll - raw_pll,
            "PLL_per_residue_drop_repaired_vs_raw": repaired_pll_per_residue - raw_pll_per_residue,
            "Pareto_Tier": "",
            "Top10_Rank": "",
            "eligible_for_top10": is_eligible,
            "eligibility_notes": notes,
            "raw_mutations_vs_sfgfp": manifest["raw_mutations_vs_sfgfp"],
            "repaired_mutations_vs_sfgfp": manifest["repaired_mutations_vs_sfgfp"],
            "mutations_raw_to_repaired": manifest["mutations_raw_to_repaired"],
            "forbidden_core_acidic_count": manifest["forbidden_core_acidic_count"],
            "forbidden_core_acidic_sites": manifest["forbidden_core_acidic_sites"],
            "repaired_sequence": manifest["repaired_sequence"],
            "raw_sequence": manifest["raw_sequence"],
        }
        comparison_rows.append(row)
        if is_eligible:
            eligible_rows.append(row)

    tiers = pareto_tiers(eligible_rows, "repaired_brightness_pred", "repaired_PLL_per_residue")
    for row in comparison_rows:
        row["Pareto_Tier"] = tiers.get(str(row["candidate_id"]), "")

    ranked_eligible = sorted(
        eligible_rows,
        key=lambda row: (
            int(tiers[str(row["candidate_id"])]),
            -float(row["repaired_brightness_pred"]),
            -float(row["repaired_PLL_per_residue"]),
            -float(row["repaired_PLL"]),
        ),
    )
    top10_rows = ranked_eligible[:10]
    top10_ids = {str(row["candidate_id"]): rank for rank, row in enumerate(top10_rows, start=1)}
    for row in comparison_rows:
        if str(row["candidate_id"]) in top10_ids:
            row["Top10_Rank"] = top10_ids[str(row["candidate_id"])]
    for rank, row in enumerate(top10_rows, start=1):
        row["Top10_Rank"] = rank
        row["Pareto_Tier"] = tiers[str(row["candidate_id"])]
    return comparison_rows, top10_rows


def write_top10_fasta(path: Path, top10_rows: Sequence[dict[str, object]]) -> None:
    records = [
        (
            (
                f"{row['candidate_id']} top10_rank={row['Top10_Rank']} "
                f"brightness={float(row['repaired_brightness_pred']):.6f} "
                f"pll={float(row['repaired_PLL']):.6f} pareto_tier={row['Pareto_Tier']}"
            ),
            str(row["repaired_sequence"]),
        )
        for row in top10_rows
    ]
    write_fasta_records(path, records)


def write_summary(
    path: Path,
    *,
    input_csv: Path,
    output_dir: Path,
    manifest_rows: Sequence[dict[str, object]],
    comparison_rows: Sequence[dict[str, object]],
    top10_rows: Sequence[dict[str, object]],
) -> None:
    raw_tyg = sum(1 for row in manifest_rows if bool(row["raw_tyg_intact"]))
    repaired_tyg = sum(1 for row in manifest_rows if bool(row["repaired_tyg_intact"]))
    eligible_count = sum(1 for row in comparison_rows if bool(row["eligible_for_top10"]))
    top_lines = [
        "| rank | candidate_id | repaired_brightness | repaired_PLL | Pareto_Tier | mutations_raw_to_repaired |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for row in top10_rows:
        top_lines.append(
            "| "
            f"{row['Top10_Rank']} | {row['candidate_id']} | "
            f"{float(row['repaired_brightness_pred']):.6f} | "
            f"{float(row['repaired_PLL']):.6f} | {row['Pareto_Tier']} | "
            f"{row['mutations_raw_to_repaired']} |"
        )

    lines = [
        "# partner Top100 raw/repaired SaProt PLL 对照评分",
        "",
        "## 概览",
        "",
        f"- 输入 CSV：`{input_csv}`",
        f"- 输出目录：`{output_dir}`",
        f"- 总候选数：{len(manifest_rows)}",
        f"- raw TYG intact：{raw_tyg}/{len(manifest_rows)}",
        f"- repaired TYG intact：{repaired_tyg}/{len(manifest_rows)}",
        f"- Top10 eligible：{eligible_count}/{len(manifest_rows)}",
        f"- 最终 AlphaFold 候选数：{len(top10_rows)}",
        "",
        "## Top10 repaired candidates",
        "",
        *top_lines,
        "",
        "## 输出文件",
        "",
        "- `partner_top100_raw.fa`",
        "- `partner_top100_tyg_repaired.fa`",
        "- `partner_top100_raw_vs_repaired_manifest.csv`",
        "- `saprot_raw/saprot_scores.csv`",
        "- `saprot_repaired/saprot_scores.csv`",
        "- `partner_top100_tyg_repaired_brightness_scores.csv`",
        "- `partner_top100_saprot_comparison.csv`",
        "- `partner_top10_for_alphafold.csv`",
        "- `partner_top10_for_alphafold.fa`",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def validate_inputs(args: argparse.Namespace) -> None:
    for label, path in [
        ("partner CSV", args.input_csv),
        ("2B3P PDB", args.pdb_path),
        ("2B3P full238 3Di cache", args.foldseek_cache),
        ("SaProt script", args.saprot_script),
        ("LightGBM brightness model", args.brightness_model_path),
        ("official Exclusion_List.csv", args.exclusion_list),
    ]:
        if not path.is_file():
            raise FileNotFoundError(f"找不到 {label}：{path}")
    foldseek_seq = args.foldseek_cache.read_text(encoding="utf-8").strip()
    if len(foldseek_seq) != 238:
        raise AssertionError(f"2B3P full238 3Di cache 长度应为 238，实际 {len(foldseek_seq)}")


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="对 partner top100 进行 raw/repaired SaProt PLL 对照评分，并导出 repaired Top10。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input-csv", type=Path, default=DEFAULT_INPUT_CSV)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--pdb-path", type=Path, default=DEFAULT_PDB_PATH)
    parser.add_argument("--foldseek-cache", type=Path, default=DEFAULT_FOLDSEEK_CACHE)
    parser.add_argument("--saprot-script", type=Path, default=DEFAULT_SAPROT_SCRIPT)
    parser.add_argument("--exclusion-list", type=Path, default=DEFAULT_EXCLUSION_LIST)
    parser.add_argument("--brightness-model-path", type=Path, default=DEFAULT_MODEL_PATH)
    parser.add_argument("--esm-model-name", default=DEFAULT_ESM_MODEL_NAME)
    parser.add_argument("--team-name", default=os.environ.get("TEAM_NAME", "Your_Team_Name"))
    parser.add_argument("--mask-batch-size", type=int, default=3)
    parser.add_argument("--dtype", choices=("float16", "float32"), default="float16")
    parser.add_argument("--brightness-batch-size-cpu", type=int, default=8)
    parser.add_argument("--brightness-batch-size-gpu", type=int, default=16)
    parser.add_argument("--force-saprot", action="store_true", help="即使已有完整 SaProt 结果也重跑")
    parser.add_argument("--force-brightness", action="store_true", help="即使已有完整 repaired brightness 结果也重跑")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    validate_inputs(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    wt_seq, wt_source = load_sfgfp_reference(PROJECT_ROOT)
    partner_rows = read_csv_rows(args.input_csv)
    if len(partner_rows) != 100:
        raise AssertionError(f"partner top100 CSV 应为 100 行，实际 {len(partner_rows)}")

    official_exclusion_sequences = load_official_exclusion_sequences(args.exclusion_list)
    manifest_rows = build_manifest(partner_rows, wt_seq, official_exclusion_sequences)
    manifest_csv = args.output_dir / "partner_top100_raw_vs_repaired_manifest.csv"
    write_csv(manifest_csv, manifest_rows, MANIFEST_FIELDS)
    raw_fasta, repaired_fasta = write_branch_fastas(args.output_dir, manifest_rows)
    empty_exclusion_csv = args.output_dir / "empty_exclusion_for_diagnostic_saprot.csv"
    write_empty_exclusion_csv(empty_exclusion_csv)

    print(f"sfGFP 参考来源 = {wt_source}")
    print(f"manifest = {manifest_csv}")
    print(f"raw FASTA = {raw_fasta}")
    print(f"repaired FASTA = {repaired_fasta}")
    print(f"raw TYG intact = {sum(1 for row in manifest_rows if bool(row['raw_tyg_intact']))}/{len(manifest_rows)}")
    print(
        "repaired hard constraints = "
        f"TYG {sum(1 for row in manifest_rows if bool(row['repaired_tyg_intact']))}/{len(manifest_rows)}, "
        f"MDELYK {sum(1 for row in manifest_rows if bool(row['repaired_terminal_MDELYK']))}/{len(manifest_rows)}"
    )

    expected_count = len(manifest_rows)
    raw_saprot_csv = run_saprot_branch(
        branch_name="raw",
        input_fasta=raw_fasta,
        output_dir=args.output_dir,
        args=args,
        empty_exclusion_csv=empty_exclusion_csv,
        expected_count=expected_count,
    )
    repaired_saprot_csv = run_saprot_branch(
        branch_name="repaired",
        input_fasta=repaired_fasta,
        output_dir=args.output_dir,
        args=args,
        empty_exclusion_csv=empty_exclusion_csv,
        expected_count=expected_count,
    )

    repaired_brightness_csv = args.output_dir / "partner_top100_tyg_repaired_brightness_scores.csv"
    repaired_brightness_rows = score_repaired_brightness(manifest_rows, repaired_brightness_csv, args)
    if len(repaired_brightness_rows) != expected_count:
        raise AssertionError(f"repaired brightness 行数应为 {expected_count}，实际 {len(repaired_brightness_rows)}")

    raw_saprot_rows = read_saprot_scores(raw_saprot_csv)
    repaired_saprot_rows = read_saprot_scores(repaired_saprot_csv)
    comparison_rows, top10_rows = merge_outputs(
        manifest_rows=manifest_rows,
        raw_saprot_rows=raw_saprot_rows,
        repaired_saprot_rows=repaired_saprot_rows,
        repaired_brightness_rows=repaired_brightness_rows,
    )
    if len(top10_rows) != 10:
        raise AssertionError(f"最终 Top10 应为 10 条，实际 {len(top10_rows)}")

    comparison_csv = args.output_dir / "partner_top100_saprot_comparison.csv"
    top10_csv = args.output_dir / "partner_top10_for_alphafold.csv"
    top10_fasta = args.output_dir / "partner_top10_for_alphafold.fa"
    summary_md = args.output_dir / "partner_top10_selection_summary.md"
    write_csv(comparison_csv, comparison_rows, COMPARISON_FIELDS)
    write_csv(top10_csv, top10_rows, TOP10_FIELDS)
    write_top10_fasta(top10_fasta, top10_rows)
    write_summary(
        summary_md,
        input_csv=args.input_csv,
        output_dir=args.output_dir,
        manifest_rows=manifest_rows,
        comparison_rows=comparison_rows,
        top10_rows=top10_rows,
    )

    print("\n完成 partner Top100 raw/repaired 对照评分与 Top10 选择")
    print(f"raw SaProt scores = {raw_saprot_csv}")
    print(f"repaired SaProt scores = {repaired_saprot_csv}")
    print(f"repaired brightness scores = {repaired_brightness_csv}")
    print(f"comparison CSV = {comparison_csv}")
    print(f"Top10 CSV = {top10_csv}")
    print(f"Top10 FASTA = {top10_fasta}")
    print(f"summary = {summary_md}")
    for row in top10_rows:
        print(
            f"Top{row['Top10_Rank']}: {row['candidate_id']} "
            f"brightness={float(row['repaired_brightness_pred']):.6f} "
            f"PLL={float(row['repaired_PLL']):.6f} tier={row['Pareto_Tier']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
