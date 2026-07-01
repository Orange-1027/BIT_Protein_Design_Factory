#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""整理 brightness-first v3 的 AlphaFold Server 提交材料。"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import STANDARD_AA_PATTERN, write_fasta_records  # noqa: E402


OFFICIAL_SFGFP_BRIGHTNESS = 2.5920704734323987
OFFICIAL_SFGFP_PLL = -726.847674
V3_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3"
PACK_DIR = V3_DIR / "alphafold_validation_pack"
DEFAULT_PACK_CSV = PACK_DIR / "brightness_first_v2_alphafold_candidates.csv"
DEFAULT_V3_METADATA_CSV = V3_DIR / "mainline_rescue_v3_metadata.csv"
DEFAULT_V3_PARETO_CSV = V3_DIR / "mainline_rescue_v3_pareto_selection.csv"
DEFAULT_OUTPUT_DIR = PACK_DIR
DEFAULT_RESULTS_DIR = PACK_DIR / "alphafold_results"

PRIORITY_FIELDS = [
    "priority_rank",
    "candidate_id",
    "sequence",
    "brightness_pred",
    "saprot_pll",
    "brightness_delta_vs_sfgfp",
    "pll_delta_vs_sfgfp",
    "mutations_from_sfgfp",
    "total_mutations_from_sfgfp",
    "candidate_role",
    "reason_for_priority",
]

STARTER_RESULT_DIRS = [
    "brightness_first_v2_000013",
    "brightness_first_v2_000035",
    "brightness_first_v2_000068",
    "brightness_first_v2_000715",
    "mainline_rescue_v3_000014",
]


@dataclass(frozen=True)
class DedupResult:
    """记录 000715 与 v3 seed 的序列去重判断。"""

    v2_id: str
    v3_id: str
    is_duplicate: bool
    difference_tokens: tuple[str, ...]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def _row_by_id(rows: Sequence[dict[str, str]], candidate_id: str) -> dict[str, str] | None:
    for row in rows:
        if row.get("candidate_id") == candidate_id or row.get("Seq_ID") == candidate_id:
            return row
    return None


def _compact_sequence(sequence: str) -> str:
    return re.sub(r"\s+", "", sequence or "").upper()


def _assert_valid_sequence(candidate_id: str, sequence: str) -> str:
    compact = _compact_sequence(sequence)
    if len(compact) != 238:
        raise AssertionError(f"{candidate_id}: 序列长度不是 238 aa")
    if compact[0] != "M":
        raise AssertionError(f"{candidate_id}: 第 1 位不是 M")
    if compact[64:67] != "TYG":
        raise AssertionError(f"{candidate_id}: 65-67 位不是 TYG")
    if not compact.endswith("MDELYK"):
        raise AssertionError(f"{candidate_id}: C 端 MDELYK 未保留")
    if STANDARD_AA_PATTERN.fullmatch(compact) is None:
        raise AssertionError(f"{candidate_id}: 序列含有非标准氨基酸")
    return compact


def mutation_count(mutations: str) -> int:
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


def compare_sequences(first_id: str, first_sequence: str, second_id: str, second_sequence: str) -> DedupResult:
    """比较两个候选是否完全同序列，并输出差异位点。"""

    first = _assert_valid_sequence(first_id, first_sequence)
    second = _assert_valid_sequence(second_id, second_sequence)
    differences = tuple(
        f"{position}:{aa_first}>{aa_second}"
        for position, (aa_first, aa_second) in enumerate(zip(first, second), start=1)
        if aa_first != aa_second
    )
    return DedupResult(
        v2_id=first_id,
        v3_id=second_id,
        is_duplicate=not differences,
        difference_tokens=differences,
    )


def load_v3_candidate_rows(v3_metadata_csv: Path, v3_pareto_csv: Path) -> list[dict[str, str]]:
    """读取 v3 关键候选，用于把 000014 对照加入提交优先级表。"""

    metadata_rows = read_csv_rows(v3_metadata_csv)
    pareto_rows = read_csv_rows(v3_pareto_csv)
    pareto_by_id = {row["candidate_id"]: row for row in pareto_rows if row.get("candidate_id")}
    wanted = ["mainline_rescue_v3_000715_seed", "mainline_rescue_v3_000014"]
    rows: list[dict[str, str]] = []
    for candidate_id in wanted:
        metadata = _row_by_id(metadata_rows, candidate_id)
        pareto = pareto_by_id.get(candidate_id, {})
        if not metadata:
            continue
        rows.append(
            {
                "candidate_id": candidate_id,
                "sequence": metadata.get("sequence", ""),
                "brightness_pred": pareto.get("brightness_pred", ""),
                "saprot_pll": pareto.get("PLL", ""),
                "saprot_pll_per_residue": pareto.get("PLL_per_residue", ""),
                "category": pareto.get("recommendation_group", ""),
                "mutations_from_sfgfp": metadata.get("mutations_from_sfgfp", ""),
                "total_mutations_from_sfgfp": metadata.get("total_mutations_from_sfgfp", ""),
                "generated_strategy": metadata.get("generated_strategy", ""),
                "reason_for_export": "v3_mainline_rescue_followup",
                "alphafold_priority": "3",
            }
        )
    return rows


def deduplicate_000715(pack_rows: Sequence[dict[str, str]], v3_rows: Sequence[dict[str, str]]) -> DedupResult:
    """检查 v2 000715 与 v3 seed 是否为同一条序列。"""

    v2_row = _row_by_id(pack_rows, "brightness_first_v2_000715")
    v3_row = _row_by_id(v3_rows, "mainline_rescue_v3_000715_seed")
    if v2_row is None:
        raise KeyError("AlphaFold pack 中缺少 brightness_first_v2_000715")
    if v3_row is None:
        raise KeyError("v3 metadata/Pareto 中缺少 mainline_rescue_v3_000715_seed")
    return compare_sequences(
        "brightness_first_v2_000715",
        v2_row.get("sequence", ""),
        "mainline_rescue_v3_000715_seed",
        v3_row.get("sequence", ""),
    )


def classify_candidate_role(candidate_id: str, row: dict[str, str]) -> tuple[str, str, int]:
    """根据候选身份、阈值和来源给 AlphaFold 提交优先级打标签。"""

    brightness = _safe_float(row.get("brightness_pred"))
    pll = _safe_float(row.get("saprot_pll"))
    mutations = row.get("mutations_from_sfgfp", "")
    total_mutations = _safe_int(row.get("total_mutations_from_sfgfp"), mutation_count(mutations))
    category = row.get("category", "")
    reason = row.get("reason_for_export", "")

    if candidate_id == "brightness_first_v2_000013":
        return "balanced_main", "低突变 R73Q:I128S balanced motif，同时高于官方 brightness 和 PLL", 1
    if candidate_id in {"brightness_first_v2_000715", "mainline_rescue_v3_000715_seed"}:
        return "mainline_rescue_representative", "mainline/archive rescue 成功候选，代表主管线可救援方向", 2
    if candidate_id == "brightness_first_v2_000035":
        return "stability_representative", "v2 最高 PLL 候选，作为稳定性保底结构验证", 3
    if candidate_id == "brightness_first_v2_000068":
        return "high_brightness_exploration", "v2 最高亮度候选，PLL 略低，作为高亮探索", 4
    if candidate_id == "mainline_rescue_v3_000014":
        return "v3_brightness_control", "v3 中亮度更高但 PLL 略低于官方 baseline，作为 000715 对照", 5
    if "companion_exploration" in reason:
        return "companion_exploration", "companion 过亮度阈值但稳定性不足，只作探索对照", 9
    if total_mutations <= 4 and brightness >= OFFICIAL_SFGFP_BRIGHTNESS and pll >= OFFICIAL_SFGFP_PLL:
        return "low_mutation_balanced", "低突变且同时高于官方 brightness 和 PLL", 6
    if category == "sfgfp_balanced":
        return "sfgfp_balanced_backup", "sfGFP 背景 balanced 备选候选", 7
    return "pareto_backup", "按 v2 Pareto 排名补充，保持结构验证覆盖面", 8


def build_priority_rows(
    pack_rows: Sequence[dict[str, str]],
    v3_rows: Sequence[dict[str, str]],
    dedup_result: DedupResult,
) -> list[dict[str, str]]:
    """生成按序列去重后的 AlphaFold Server 提交优先级表。"""

    combined = [dict(row) for row in pack_rows] + [dict(row) for row in v3_rows]
    rows_by_sequence: dict[str, dict[str, str]] = {}
    for row in combined:
        candidate_id = row["candidate_id"]
        sequence = _assert_valid_sequence(candidate_id, row.get("sequence", ""))

        if dedup_result.is_duplicate and candidate_id == dedup_result.v3_id:
            continue

        role, reason, priority_bucket = classify_candidate_role(candidate_id, row)
        brightness = _safe_float(row.get("brightness_pred"))
        pll = _safe_float(row.get("saprot_pll"))
        mutations = row.get("mutations_from_sfgfp", "")
        total_mutations = row.get("total_mutations_from_sfgfp") or str(mutation_count(mutations))
        priority_row = {
            "priority_rank": "",
            "candidate_id": candidate_id,
            "sequence": sequence,
            "brightness_pred": f"{brightness:.6f}",
            "saprot_pll": f"{pll:.6f}",
            "brightness_delta_vs_sfgfp": f"{brightness - OFFICIAL_SFGFP_BRIGHTNESS:.6f}",
            "pll_delta_vs_sfgfp": f"{pll - OFFICIAL_SFGFP_PLL:.6f}",
            "mutations_from_sfgfp": mutations,
            "total_mutations_from_sfgfp": total_mutations,
            "candidate_role": role,
            "reason_for_priority": reason,
            "_priority_bucket": str(priority_bucket),
        }

        existing = rows_by_sequence.get(sequence)
        if existing is None or int(priority_row["_priority_bucket"]) < int(existing["_priority_bucket"]):
            rows_by_sequence[sequence] = priority_row

    priority_rows = sorted(
        rows_by_sequence.values(),
        key=lambda row: (
            int(row["_priority_bucket"]),
            _safe_int(row.get("total_mutations_from_sfgfp")),
            -_safe_float(row.get("brightness_pred")),
            -_safe_float(row.get("saprot_pll")),
        ),
    )
    for rank, row in enumerate(priority_rows, start=1):
        row["priority_rank"] = str(rank)
        row.pop("_priority_bucket", None)
    return priority_rows


def write_dedup_report(result: DedupResult, output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if result.is_duplicate:
        verdict = "同一序列，不需要重复提交 AlphaFold Server"
        detail = "- 差异位点：无"
    else:
        verdict = "序列不同，需要分别评估"
        detail = "- 差异位点：" + "; ".join(result.difference_tokens)
    lines = [
        "# AlphaFold candidate dedup report",
        "",
        f"- 比较候选 A：{result.v2_id}",
        f"- 比较候选 B：{result.v3_id}",
        f"- 结论：{verdict}",
        detail,
    ]
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_priority_outputs(rows: Sequence[dict[str, str]], output_dir: Path) -> tuple[Path, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / "alphafold_submission_priority.csv"
    fasta_path = output_dir / "alphafold_submission_priority.fa"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PRIORITY_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    fasta_records = [
        (
            f"{row['candidate_id']} priority_rank={row['priority_rank']} role={row['candidate_role']}",
            row["sequence"],
        )
        for row in rows
    ]
    write_fasta_records(fasta_path, fasta_records)
    return csv_path, fasta_path


def write_results_readme(results_dir: Path, priority_rows: Sequence[dict[str, str]]) -> Path:
    results_dir.mkdir(parents=True, exist_ok=True)
    for candidate_id in STARTER_RESULT_DIRS:
        (results_dir / candidate_id).mkdir(parents=True, exist_ok=True)

    readme_path = results_dir / "README.md"
    priority_ids = [row["candidate_id"] for row in priority_rows]
    lines = [
        "# AlphaFold 结果回收目录",
        "",
        "## 放置规则",
        "- 每个候选一个子目录，目录名使用 candidate_id，例如 `brightness_first_v2_000013/`。",
        "- AlphaFold Server 下载后的 top-ranked model、summary JSON、PAE 图或置信度文件都放入对应子目录。",
        "- 如果下载包里有多个模型，建议至少保留 rank_001 / top-ranked 结构文件。",
        "",
        "## 文件命名规范",
        "- 推荐结构文件：`<candidate_id>_rank001.pdb` 或 `<candidate_id>_rank001.cif`。",
        "- 推荐 summary：`<candidate_id>_summary.json`。",
        "- 推荐 PAE/置信度图：`<candidate_id>_pae.png`、`<candidate_id>_confidence.json`。",
        "",
        "## 后续 QC",
        "- `brightness_first_library_tools/analyze_alphafold_structures.py` 会递归读取这些子目录中的 `.pdb/.cif/.mmcif` 结构。",
        "- 脚本会与 `PDB/2b3p.pdb` 的 A 链对齐，输出 RMSD、pLDDT 和突变位点局部检查表。",
        "",
        "## 当前优先候选",
    ]
    for candidate_id in priority_ids[:10]:
        lines.append(f"- {candidate_id}/")
    readme_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return readme_path


def write_final_report_template(output_dir: Path, priority_rows: Sequence[dict[str, str]]) -> Path:
    output_path = output_dir / "final_validation_report_template.md"
    top_rows = list(priority_rows[:6])
    lines = [
        "# brightness-first 最终验证报告模板",
        "",
        "## 1. 当前候选来源说明",
        "- 候选来自 brightness-first v2 AlphaFold pack 与 mainline rescue v3 小库。",
        "- v2 侧覆盖 sfGFP balanced、高亮探索、稳定性代表和 companion exploration。",
        "- v3 侧重点验证 000715 mainline rescue 方向及其亮度对照。",
        "",
        "## 2. 官方 sfGFP baseline",
        f"- brightness = {OFFICIAL_SFGFP_BRIGHTNESS}",
        f"- SaProt PLL = {OFFICIAL_SFGFP_PLL}",
        "",
        "## 3. 亮度与 SaProt 预测结果",
        "| rank | candidate_id | role | brightness | PLL | mutations |",
        "|---:|---|---|---:|---:|---|",
    ]
    for row in top_rows:
        lines.append(
            f"| {row['priority_rank']} | {row['candidate_id']} | {row['candidate_role']} | "
            f"{row['brightness_pred']} | {row['saprot_pll']} | {row['mutations_from_sfgfp']} |"
        )
    lines.extend(
        [
            "",
            "## 4. AlphaFold 验证候选清单",
            "- 填入 AlphaFold Server 实际提交候选、提交时间、下载文件名和模型版本。",
            "",
            "## 5. 每条候选结构 QC 结果",
            "- 粘贴 `alphafold_structure_qc.csv` 的关键结论。",
            "- 重点关注 RMSD、发色团 65-67 区域、beta barrel 完整性和突变位点局部 pLDDT。",
            "",
            "## 6. 最终 6 条提交建议",
            "- balanced 主力：",
            "- 高亮探索：",
            "- 稳定性保底：",
            "- mainline rescue 代表：",
            "- 结构风险最低候选：",
            "- 备选候选：",
            "",
            "## 7. 风险说明",
            "- 亮度模型预测风险：LightGBM/ESM2 预测不等同于真实荧光强度。",
            "- SaProt PLL 与真实 72°C 热稳定性不完全等价，只能作为序列-结构合理性代理指标。",
            "- AlphaFold 结构稳定不等于表达后真实折叠、成熟发色团形成或体内荧光。",
            "",
            "## 8. 推荐最终候选分层",
            "- balanced 主力：优先选择低突变、brightness 和 PLL 均过官方 baseline 的候选。",
            "- 高亮探索：保留最高亮度但 PLL 稍弱的候选作为风险收益对照。",
            "- 稳定性保底：保留最高 PLL 或结构 QC 最稳候选。",
            "- mainline rescue 代表：保留 000715/I128S 背景，证明主管线稳定 parent 可被局部增亮。",
        ]
    )
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return output_path


def assert_safe_output_dir(output_dir: Path) -> None:
    resolved = output_dir.resolve()
    protected_files = {
        (PACK_DIR / "brightness_first_v2_alphafold_candidates.csv").resolve(),
        (PACK_DIR / "brightness_first_v2_alphafold_candidates.fa").resolve(),
        (PACK_DIR / "brightness_first_v2_alphafold_report.md").resolve(),
    }
    protected_dirs = [
        (PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library").resolve(),
        (PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2").resolve(),
    ]
    for path in protected_dirs:
        if resolved == path or resolved.is_relative_to(path):
            raise ValueError(f"整理输出不能写入受保护目录：{path}")
    if resolved in protected_files:
        raise ValueError(f"不能覆盖既有 AlphaFold pack 文件：{resolved}")


def prepare_assets(
    *,
    pack_csv: Path,
    v3_metadata_csv: Path,
    v3_pareto_csv: Path,
    output_dir: Path,
    results_dir: Path,
) -> dict[str, object]:
    assert_safe_output_dir(output_dir)
    pack_rows = read_csv_rows(pack_csv)
    v3_rows = load_v3_candidate_rows(v3_metadata_csv, v3_pareto_csv)
    dedup_result = deduplicate_000715(pack_rows, v3_rows)
    priority_rows = build_priority_rows(pack_rows, v3_rows, dedup_result)

    dedup_report = output_dir / "alphafold_candidate_dedup_report.md"
    write_dedup_report(dedup_result, dedup_report)
    priority_csv, priority_fasta = write_priority_outputs(priority_rows, output_dir)
    readme = write_results_readme(results_dir, priority_rows)
    template = write_final_report_template(output_dir, priority_rows)
    return {
        "dedup_result": dedup_result,
        "priority_rows": priority_rows,
        "dedup_report": dedup_report,
        "priority_csv": priority_csv,
        "priority_fasta": priority_fasta,
        "results_readme": readme,
        "final_report_template": template,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="生成 AlphaFold Server 提交优先级表、去重报告、结果目录 README 和最终验证报告模板。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--pack-csv", type=Path, default=DEFAULT_PACK_CSV, help="v2 AlphaFold pack CSV")
    parser.add_argument("--v3-metadata-csv", type=Path, default=DEFAULT_V3_METADATA_CSV, help="v3 metadata CSV")
    parser.add_argument("--v3-pareto-csv", type=Path, default=DEFAULT_V3_PARETO_CSV, help="v3 Pareto selection CSV")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="整理文件输出目录")
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR, help="AlphaFold 下载结果回收目录")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    outputs = prepare_assets(
        pack_csv=args.pack_csv,
        v3_metadata_csv=args.v3_metadata_csv,
        v3_pareto_csv=args.v3_pareto_csv,
        output_dir=args.output_dir,
        results_dir=args.results_dir,
    )
    dedup_result: DedupResult = outputs["dedup_result"]  # type: ignore[assignment]
    priority_rows: list[dict[str, str]] = outputs["priority_rows"]  # type: ignore[assignment]
    print("AlphaFold 验证整理文件已生成")
    print(f"000715/v3 seed 是否重复 = {dedup_result.is_duplicate}")
    print(f"建议提交候选数 = {len(priority_rows)}")
    print(f"去重报告 = {outputs['dedup_report']}")
    print(f"优先级 CSV = {outputs['priority_csv']}")
    print(f"优先级 FASTA = {outputs['priority_fasta']}")
    print(f"结果目录 README = {outputs['results_readme']}")
    print(f"最终报告模板 = {outputs['final_report_template']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
