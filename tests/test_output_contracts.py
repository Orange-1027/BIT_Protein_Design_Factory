# -*- coding: utf-8 -*-
from __future__ import annotations

from pathlib import Path

import pytest

from pipelines.pipeline_smartmask import extract_brightness_prior_mask_indices
from bit_protein_design.result_io import read_csv_fieldnames, read_csv_rows, top_ids


PROJECT_ROOT = Path(__file__).resolve().parents[1]

MANIFEST_COLUMNS = [
    "standardized_id",
    "source",
    "original_header",
    "original_length",
    "standardized_length",
    "starts_with_M",
    "has_TYG_65_67",
    "has_terminal_MDELYK",
    "standard_aa_only",
    "was_deduplicated",
    "dropped",
    "drop_reason",
    "original_sequence",
    "standardized_sequence",
    "esm3_refinement_applied",
    "mpnn_seed_id",
    "smart_mask_ratio",
    "esm3_temperature",
    "esm3_num_steps",
    "brightness_prior_smartmask_enabled",
    "brightness_prior_global_multiplier",
    "brightness_prior_secondary_multiplier",
    "brightness_prior_mask_indices_0based",
    "brightness_prior_template_hint",
    "brightness_prior_fixed_jsonl_used",
    "target_steering_enabled",
    "target_steering_profile",
    "target_steering_mode",
    "target_steering_pairs_238",
    "target_steering_pairs_0based",
    "replaced_XXX_to_TYG",
    "forced_start_M",
    "forced_TYG_65_67",
    "forced_terminal_tail",
    "alignment_identity",
    "aligned_pairs",
    "alignment_score",
]


def _read_csv_or_skip(relative_path: str) -> tuple[list[str], list[dict[str, str]]]:
    path = PROJECT_ROOT / relative_path
    if not path.is_file():
        pytest.skip(f"baseline output file is missing: {relative_path}")

    return read_csv_fieldnames(path), read_csv_rows(path)


@pytest.mark.parametrize(
    ("relative_path", "required_columns", "id_column", "expected_id_prefix"),
    [
        (
            "notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.manifest.csv",
            MANIFEST_COLUMNS,
            "standardized_id",
            "std_sfgfp_238_",
        ),
        (
            "notebook_pipeline_run/mpnn_outputs/candidate_lineage_manifest.csv",
            MANIFEST_COLUMNS,
            "standardized_id",
            "std_sfgfp_238_",
        ),
        (
            "notebook_pipeline_run/esm3_smart_mask_outputs/mpnn_smart_mask_seed_manifest.csv",
            ["seed_id", "original_header", "original_length", "sequence"],
            "seed_id",
            "seed_",
        ),
        (
            "notebook_pipeline_run/brightness_screening/brightness_lgb_scores.csv",
            [
                "Brightness_Rank",
                "Seq_ID",
                "Header",
                "Mutations",
                "Mutation_Count",
                "Hotspot_Count",
                "Elite_Count",
                "Sequence",
                "PredictedBrightness",
            ],
            "Seq_ID",
            "std_sfgfp_238_",
        ),
        (
            "notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/saprot_scores.csv",
            ["Rank", "Seq_ID", "PLL", "PLL_per_residue", "Length", "Sequence", "Description"],
            "Seq_ID",
            "std_sfgfp_238_",
        ),
        (
            "notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/competition_submission.csv",
            ["Team_Name", "Seq_ID", "Sequence"],
            "Seq_ID",
            "std_sfgfp_238_",
        ),
    ],
)
def test_baseline_csv_output_contracts(
    relative_path: str,
    required_columns: list[str],
    id_column: str,
    expected_id_prefix: str,
) -> None:
    """检查当前已生成 CSV 的外部契约，避免重构误改关键列或 ID 形状。

    运行产物的行数和排序会随候选池变化，因此这里不再固定旧批次快照。
    """

    columns, rows = _read_csv_or_skip(relative_path)

    assert set(required_columns).issubset(columns)
    assert rows
    assert all(row_id.startswith(expected_id_prefix) for row_id in top_ids(rows, id_column, limit=min(3, len(rows))))


def _parse_mask_indices(value: str) -> list[int]:
    """解析 manifest 中记录的 0-based mask 位点，保持对逗号和分号分隔的兼容。"""

    normalized = value.strip().strip("[]").replace(";", ",")
    return [int(part.strip()) for part in normalized.split(",") if part.strip()]


def test_extract_brightness_prior_mask_indices_from_smart_mask_log() -> None:
    """确认日志解析只提取记录字段，不依赖 ESM-3、GPU 或联网资源。"""

    log_text = "[BrightnessPrior SmartMask] len=228, mask_count=3, mask_indices_0based=[12, 45, 67]"

    assert extract_brightness_prior_mask_indices(log_text) == "12,45,67"


def test_brightness_prior_mask_indices_are_recorded_for_smart_mask_rows() -> None:
    """Smart Mask manifest 应记录每条候选可追踪的 brightness prior mask 位点。"""

    columns, rows = _read_csv_or_skip(
        "notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.manifest.csv"
    )

    assert "brightness_prior_mask_indices_0based" in columns
    smart_mask_rows = [
        row for row in rows if row.get("source", "").startswith("esm3_smart_mask_seed_")
    ]
    assert smart_mask_rows, "baseline manifest 中应包含 Smart Mask 候选行"

    nonempty_rows = [
        row for row in smart_mask_rows if row.get("brightness_prior_mask_indices_0based", "").strip()
    ]
    assert nonempty_rows, "Smart Mask 行应至少部分记录 brightness prior mask indices"

    for row in nonempty_rows:
        indices = _parse_mask_indices(row["brightness_prior_mask_indices_0based"])
        assert indices, f"{row.get('standardized_id')} 的 mask indices 不应为空"
        assert min(indices) >= 0
        assert max(indices) < len(row["standardized_sequence"])
