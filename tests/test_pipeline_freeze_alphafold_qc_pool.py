# -*- coding: utf-8 -*-
from __future__ import annotations

import csv
import json
from pathlib import Path

from pipelines.pipeline_freeze_alphafold_qc_pool import (
    MANIFEST_FIELDS,
    build_alphafold_qc_frozen_pool,
)
from bit_protein_design.sfgfp_standardization import SFGFP_TAIL_MOTIF, write_fasta_records


def _valid_standard_sequence() -> str:
    """构造满足 frozen pool 结构硬约束的 238 aa 测试序列。"""

    chars = list("A" * 238)
    chars[0] = "M"
    chars[64:67] = list("TYG")
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)
    return "".join(chars)


def _write_existing_frozen_pool(output_dir: Path, requested_id: str) -> None:
    """写入已存在且可复用的 frozen pool 三件套。"""

    output_dir.mkdir(parents=True, exist_ok=True)
    sequence = _valid_standard_sequence()
    row = {
        "frozen_id": "frozen_afqc_round1_0001",
        "requested_id": requested_id,
        "Seq_ID": requested_id,
        "original_id": requested_id,
        "source": "unit_test",
        "source_group": "unit_test",
        "PredictedBrightness": "3.000000",
        "PLL": "-724.000000",
        "PLL_per_residue": "-3.042017",
        "Mutations": "WT",
        "Mutation_Count": "0",
        "Sequence": sequence,
        "sequence_length": "238",
        "starts_with_m": "True",
        "tyg_intact": "True",
        "c_terminal_tail_ok": "True",
        "standard_238_ok": "True",
        "forbidden_core_acidic_ok": "True",
        "candidate_unique": "True",
        "sequence_unique": "True",
        "recommended_role": "unit_test_baseline",
        "frozen_type": "immutable_frozen_baseline",
        "notes": "unit test fixture",
    }
    with (output_dir / "alphafold_qc_frozen_pool_manifest.csv").open(
        "w",
        encoding="utf-8-sig",
        newline="",
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerow(row)
    write_fasta_records(
        output_dir / "alphafold_qc_frozen_pool.fa",
        [("frozen_afqc_round1_0001", sequence)],
    )
    (output_dir / "alphafold_qc_frozen_pool_summary.md").write_text(
        "# unit test frozen pool\n",
        encoding="utf-8",
    )


def test_build_reuses_valid_existing_outputs_when_top700_merge_is_missing(tmp_path: Path) -> None:
    """Notebook 重跑时，若上游 top700 合并表已清理，应复用已验证的 frozen pool。"""

    output_dir = tmp_path / "frozen_pool"
    requested_id = "candidate_existing"
    _write_existing_frozen_pool(output_dir, requested_id)
    benchmark_manifest = tmp_path / "benchmark_manifest.csv"
    benchmark_manifest.write_text("candidate_id\nbenchmark\n", encoding="utf-8")

    summary = build_alphafold_qc_frozen_pool(
        top700_merged_csv=tmp_path / "missing_top700_brightness_saprot_merged.csv",
        benchmark_manifest=benchmark_manifest,
        output_dir=output_dir,
        frozen_ids=(requested_id,),
    )

    assert summary["candidate_count"] == 1
    assert summary["requested_ids"] == [requested_id]
    assert summary["manifest"] == str(output_dir / "alphafold_qc_frozen_pool_manifest.csv")


def test_notebook_frozen_pool_cell_has_standalone_defaults(capsys) -> None:
    """冻结池 cell 单独重跑时，不应依赖前面参数 cell 已经执行。"""

    notebook_path = Path(__file__).resolve().parents[1] / "multi_agent_protein_design_pipeline.ipynb"
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    matching_sources = [
        "".join(cell.get("source", []))
        for cell in notebook["cells"]
        if "build_alphafold_qc_frozen_pool" in "".join(cell.get("source", []))
        and "ALPHAFOLD_QC_FROZEN_POOL_FASTA" in "".join(cell.get("source", []))
    ]
    assert len(matching_sources) == 1

    namespace: dict[str, object] = {"ALPHAFOLD_QC_FROZEN_POOL_ENABLED": False}
    exec(matching_sources[0], namespace)

    assert namespace["ALPHAFOLD_QC_FROZEN_POOL_OUTPUT_DIR"].name == "alphafold_qc_frozen_pool_round1"
    assert namespace["ALPHAFOLD_QC_FROZEN_POOL_SUMMARY"] == {}
    assert "AlphaFold/QC frozen pool 未启用" in capsys.readouterr().out


def test_notebook_round2_cell_has_standalone_defaults(capsys) -> None:
    """Round2 cell 单独重跑时，不应依赖前面参数 cell 已经执行。"""

    notebook_path = Path(__file__).resolve().parents[1] / "multi_agent_protein_design_pipeline.ipynb"
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    matching_sources = [
        "".join(cell.get("source", []))
        for cell in notebook["cells"]
        if "build_brightness_local_hillclimb_round2_panel" in "".join(cell.get("source", []))
        and "BRIGHTNESS_LOCAL_HILLCLIMB_ROUND2_FASTA" in "".join(cell.get("source", []))
    ]
    assert len(matching_sources) == 1

    namespace: dict[str, object] = {"BRIGHTNESS_LOCAL_HILLCLIMB_ROUND2_ENABLED": False}
    exec(matching_sources[0], namespace)

    assert namespace["BRIGHTNESS_LOCAL_HILLCLIMB_ROUND2_OUTPUT_DIR"].name == "brightness_local_hillclimb_round2"
    assert namespace["BRIGHTNESS_LOCAL_HILLCLIMB_ROUND2_SUMMARY"] == {}
    assert "brightness local hill-climb round2 未启用" in capsys.readouterr().out


def test_notebook_standardization_cell_has_standalone_defaults(capsys) -> None:
    """标准化 cell 单独重跑时，应先补齐路径和工具默认值。"""

    notebook_path = Path(__file__).resolve().parents[1] / "multi_agent_protein_design_pipeline.ipynb"
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    matching_sources = [
        "".join(cell.get("source", []))
        for cell in notebook["cells"]
        if "Pre-scoring standardization" in "".join(cell.get("source", []))
        and "STANDARDIZED_SFGFP_FASTA" in "".join(cell.get("source", []))
    ]
    assert len(matching_sources) == 1

    namespace: dict[str, object] = {"STANDARDIZATION_ENABLED": False}
    exec(matching_sources[0], namespace)

    project_root = namespace["PROJECT_ROOT"]
    assert (project_root / "README.md").is_file()
    assert (project_root / "PDB" / "2b3p.pdb").is_file()
    assert namespace["STANDARDIZED_SFGFP_FASTA"].name == "aligned_unified_sfgfp_238aa.fa"
    assert namespace["STANDARDIZATION_SUMMARY"] == {}
    assert "Pre-scoring standardization 未启用" in capsys.readouterr().out

def test_notebook_brightness_cell_has_standalone_defaults(capsys) -> None:
    """亮度预筛选 cell 单独重跑且显式禁用时，应先补齐路径默认值而不是触发重模型依赖。"""

    notebook_path = Path(__file__).resolve().parents[1] / "multi_agent_protein_design_pipeline.ipynb"
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    matching_sources = [
        "".join(cell.get("source", []))
        for cell in notebook["cells"]
        if "LightGBM 亮度预测预筛选" in "".join(cell.get("source", []))
        and "compute_esm2_t6_mean_embeddings" in "".join(cell.get("source", []))
        and "BRIGHTNESS_PREFILTERED_FASTA" in "".join(cell.get("source", []))
    ]
    assert len(matching_sources) == 1

    namespace: dict[str, object] = {"BRIGHTNESS_SCREENING_ENABLED": False}
    exec(matching_sources[0], namespace)

    assert namespace["BRIGHTNESS_OUTPUT_DIR"].name == "brightness_screening"
    assert namespace["BRIGHTNESS_SCORES_CSV"].name == "brightness_lgb_scores.csv"
    assert namespace["BRIGHTNESS_PREFILTERED_FASTA"].name == "brightness_prefiltered_238aa.fa"
    assert namespace["BRIGHTNESS_SCREENING_SUMMARY"] == {}
    assert "LightGBM 亮度预测预筛选未启用" in capsys.readouterr().out

def test_notebook_saprot_scoring_cell_has_standalone_defaults(capsys) -> None:
    """SaProt 打分 cell 单独重跑且显式禁用时，应先补齐路径默认值而不是触发重模型推理。"""

    notebook_path = Path(__file__).resolve().parents[1] / "multi_agent_protein_design_pipeline.ipynb"
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    matching_sources = [
        "".join(cell.get("source", []))
        for cell in notebook["cells"]
        if "SaProt PLL scoring - standardized 238 aa Smart Mask pool" in "".join(cell.get("source", []))
        and "build_saprot_standardized_command" in "".join(cell.get("source", []))
        and "competition_submission.csv" in "".join(cell.get("source", []))
    ]
    assert len(matching_sources) == 1

    namespace: dict[str, object] = {"SAPROT_SCORING_ENABLED": False}
    exec(matching_sources[0], namespace)

    assert namespace["SAPROT_STANDARDIZED_OUTPUT_DIR"].name == "saprot_outputs_standardized_238_smartmask"
    assert namespace["SAPROT_SUBMISSION"].name == "competition_submission.csv"
    assert namespace["SAPROT_STANDARDIZED_SCORES"].name == "saprot_scores.csv"
    assert namespace["SAPROT_SCORING_SUMMARY"] == {}
    assert "SaProt PLL scoring 未启用" in capsys.readouterr().out

