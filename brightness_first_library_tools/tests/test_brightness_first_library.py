# -*- coding: utf-8 -*-
from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

from brightness_first_library_tools import build_brightness_first_library as library
from brightness_first_library_tools import build_mainline_rescue_v3_library as rescue_v3
from brightness_first_library_tools import analyze_alphafold_structures as af_qc
from brightness_first_library_tools import export_brightness_first_v2_alphafold_pack as alphafold_pack
from brightness_first_library_tools import prepare_alphafold_validation_assets as af_prepare
from brightness_first_library_tools import select_brightness_first_pareto as pareto
from bit_protein_design.sfgfp_standardization import SFGFP_TAIL_MOTIF, load_sfgfp_reference, read_fasta_records


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _wt_seq() -> str:
    wt_seq, _source = load_sfgfp_reference(PROJECT_ROOT)
    return wt_seq


def _noncore_substitution(wt_seq: str, pos: int) -> str:
    """给测试构造一个确定不同于 sfGFP 的标准氨基酸。"""

    return "A" if wt_seq[pos - 1] != "A" else "S"


def _v2_result_paths() -> dict[str, Path]:
    base = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
    return {
        "pareto": base / "brightness_first_pareto_selection.csv",
        "brightness": base / "brightness_first_lgb_scores.csv",
        "saprot": base / "saprot_outputs" / "saprot_scores.csv",
        "metadata": base / "brightness_first_mutation_library_metadata.csv",
    }


def _v3_result_paths() -> dict[str, Path]:
    base = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3"
    return {
        "pack_csv": base / "alphafold_validation_pack" / "brightness_first_v2_alphafold_candidates.csv",
        "metadata": base / "mainline_rescue_v3_metadata.csv",
        "pareto": base / "mainline_rescue_v3_pareto_selection.csv",
    }


def _read_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def _skip_if_v2_outputs_missing() -> dict[str, Path]:
    paths = _v2_result_paths()
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        pytest.skip(f"缺少 v2 实际输出，跳过依赖 v2 结果的测试：{missing}")
    return paths


def _skip_if_v3_outputs_missing() -> dict[str, Path]:
    paths = _v3_result_paths()
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        pytest.skip(f"缺少 v3 实际输出，跳过依赖 v3 结果的测试：{missing}")
    return paths


def test_apply_mutation_set_uses_238aa_coordinates_without_off_by_one() -> None:
    """145、148、206 位必须按官方 1-based 坐标精确替换。"""

    wt_seq = _wt_seq()

    candidate = library.apply_mutation_set(wt_seq, {145: "Y", 148: "S", 206: "K"}, wt_seq=wt_seq)

    assert candidate[145 - 1] == "Y"
    assert candidate[148 - 1] == "S"
    assert candidate[206 - 1] == "K"
    assert candidate[145 - 2] == wt_seq[145 - 2]
    assert candidate[145] == wt_seq[145]
    assert candidate[148 - 2] == wt_seq[148 - 2]
    assert candidate[148] == wt_seq[148]
    assert candidate[206 - 2] == wt_seq[206 - 2]
    assert candidate[206] == wt_seq[206]


def test_hard_constraints_restore_start_tyg_and_tail() -> None:
    """即使请求改写硬保护位点，输出也必须恢复 M、TYG 和 MDELYK。"""

    wt_seq = _wt_seq()

    candidate = library.apply_mutation_set(
        wt_seq,
        {1: "A", 65: "A", 66: "A", 67: "A", 233: "A", 238: "A"},
        wt_seq=wt_seq,
    )

    assert len(candidate) == 238
    assert candidate[0] == "M"
    assert candidate[64:67] == "TYG"
    assert candidate.endswith(SFGFP_TAIL_MOTIF)


def test_sfgfp_parent_generates_r73q_i128s_with_correct_coordinates() -> None:
    """sfGFP parent 必须保留第一轮验证有效的 R73Q:I128S motif。"""

    wt_seq = _wt_seq()
    parent = library.ParentRecord("sfGFP", "sfgfp_reference:unit_test", wt_seq, parent_type="sfgfp_reference")

    records = library.build_candidate_records([parent], wt_seq, parent_policy="auto")

    assert wt_seq[73 - 1] == "R"
    assert wt_seq[128 - 1] == "I"
    core_records = [record for record in records if record.mutations_from_parent == "R73Q:I128S"]
    assert core_records
    assert core_records[0].sequence[73 - 1] == "Q"
    assert core_records[0].sequence[128 - 1] == "S"
    assert core_records[0].motif_name == "R73Q:I128S"


def test_companion_parent_does_not_force_r73q_i128s() -> None:
    """companion parent 默认只做非核心回退，不强行套用 sfGFP 背景 motif。"""

    wt_seq = _wt_seq()
    companion_sequence = library.apply_mutation_set(
        wt_seq,
        {20: _noncore_substitution(wt_seq, 20)},
        wt_seq=wt_seq,
    )
    parent = library.ParentRecord(
        parent_id="companion_no_core",
        parent_source="companion_fasta:test.fa",
        sequence=companion_sequence,
        parent_type="companion_highbright",
    )

    records = library.build_candidate_records([parent], wt_seq)

    assert records
    assert all(not (record.sequence[73 - 1] == "Q" and record.sequence[128 - 1] == "S") for record in records)


def test_companion_parent_keeps_existing_target_site_mutations() -> None:
    """同伴高亮 parent 已有目标位点突变时，本轮枚举不覆盖这些位点。"""

    wt_seq = _wt_seq()
    companion_sequence = library.apply_mutation_set(
        wt_seq,
        {73: "Q", 128: "S", 20: _noncore_substitution(wt_seq, 20)},
        wt_seq=wt_seq,
    )
    parent = library.ParentRecord(
        parent_id="companion_test",
        parent_source="companion_fasta:test.fa",
        sequence=companion_sequence,
        parent_type="companion_highbright",
    )

    records = library.build_candidate_records([parent], wt_seq)

    assert records
    assert all(record.sequence[73 - 1] == "Q" for record in records)
    assert all(record.sequence[128 - 1] == "S" for record in records)
    assert all(record.companion_core_preserved for record in records)


def test_companion_passthrough_is_retained() -> None:
    """companion parent 原序列必须进入 v2 库，供后续亮度和稳定性直接比较。"""

    wt_seq = _wt_seq()
    companion_sequence = library.apply_mutation_set(
        wt_seq,
        {20: _noncore_substitution(wt_seq, 20), 73: "Q"},
        wt_seq=wt_seq,
    )
    parent = library.ParentRecord(
        parent_id="companion_passthrough",
        parent_source="companion_csv:brightness_model.csv",
        sequence=companion_sequence,
        source_name="Parter Design/brightness_model",
        parent_type="companion_highbright",
    )

    records = library.build_candidate_records([parent], wt_seq)

    passthrough = [record for record in records if record.generated_strategy == "companion_parent_passthrough"]
    assert len(passthrough) == 1
    assert passthrough[0].sequence == companion_sequence
    assert passthrough[0].mutations_from_parent == "WT"
    assert passthrough[0].parent_type == "companion_highbright"


def test_library_fasta_metadata_contract_and_dedup(tmp_path: Path) -> None:
    """生成库应去重，且 FASTA 记录数与 metadata 行数一致。"""

    wt_seq = _wt_seq()
    duplicate_parent_a = library.ParentRecord("sfGFP_a", "unit_test", wt_seq)
    duplicate_parent_b = library.ParentRecord("sfGFP_b", "unit_test", wt_seq)

    records = library.build_candidate_records([duplicate_parent_a, duplicate_parent_b], wt_seq)
    fasta_path, metadata_path = library.write_brightness_first_library(records, tmp_path / "brightness_first_library")

    fasta_records = read_fasta_records(fasta_path)
    with metadata_path.open("r", encoding="utf-8-sig", newline="") as handle:
        metadata_rows = list(csv.DictReader(handle))

    sequences = [sequence for _header, sequence in fasta_records]
    assert len(fasta_records) == len(metadata_rows)
    assert len(sequences) == len(set(sequences))
    assert len(records) == len(sequences)

    for header, sequence in fasta_records:
        assert header.startswith("brightness_first_")
        assert len(sequence) == 238
        assert sequence[0] == "M"
        assert sequence[64:67] == "TYG"
        assert sequence.endswith(SFGFP_TAIL_MOTIF)
        assert re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", sequence), header


def test_mainline_saprot_output_dir_is_protected() -> None:
    """防止亮度优先库误写主线 SaProt 结果目录。"""

    protected_dir = PROJECT_ROOT / "notebook_pipeline_run" / "saprot_outputs_standardized_238_smartmask"

    with pytest.raises(ValueError):
        library.write_brightness_first_library([], protected_dir)


def test_v2_default_does_not_overwrite_v1_brightness_first_library() -> None:
    """默认输出目录必须是 v2，且项目内 v1 目录受保护。"""

    assert library.DEFAULT_OUTPUT_DIR.name == "brightness_first_library_v2"
    protected_v1 = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library"

    with pytest.raises(ValueError):
        library.write_brightness_first_library([], protected_v1)


def test_mainline_parent_generates_no_more_than_20_candidates() -> None:
    """mainline/archive parent 只做小规模 rescue probe，不能重新膨胀成大库。"""

    wt_seq = _wt_seq()
    parent_sequence = library.apply_mutation_set(
        wt_seq,
        {20: _noncore_substitution(wt_seq, 20)},
        wt_seq=wt_seq,
    )
    parent = library.ParentRecord(
        "archive_unit",
        "archive_csv:unit.csv",
        parent_sequence,
        parent_type="mainline_or_archive_stability",
    )

    records = library.build_candidate_records([parent], wt_seq)

    assert 1 <= len(records) <= 20
    assert all(record.generated_strategy == "mainline_rescue_probe" for record in records)
    assert all(not record.should_use_for_brightness_main_result for record in records)


def test_companion_parent_type_is_not_written_as_avgfp(tmp_path: Path) -> None:
    """companion 来源必须保留 companion 身份，不应误标为 avGFP。"""

    wt_seq = _wt_seq()
    companion_sequence = library.apply_mutation_set(
        wt_seq,
        {20: _noncore_substitution(wt_seq, 20), 73: "Q"},
        wt_seq=wt_seq,
    )
    parent = library.ParentRecord(
        "companion_from_partner",
        "companion_csv:brightness_model.csv",
        companion_sequence,
        source_name="Parter Design/brightness_model",
        parent_type="companion_highbright",
    )
    records = library.build_candidate_records([parent], wt_seq)
    _fasta_path, metadata_path = library.write_brightness_first_library(records, tmp_path / "brightness_first_library_v2")

    with metadata_path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))

    assert rows
    assert all(row["parent_type"] == "companion_highbright" for row in rows)
    assert all("avgfp" not in row["parent_source"].lower() for row in rows)
    assert all("avgfp" not in row["source_name"].lower() for row in rows)


def test_results_archive_parent_discovery_and_ranked_csv_loading(tmp_path: Path) -> None:
    """results_archive 中的历史 FASTA/CSV 应能按 Top 排名进入 parent 池。"""

    wt_seq = _wt_seq()
    project_root = tmp_path / "project"
    run_dir = project_root / "results_archive" / "run_20260630_010101"
    selection_dir = run_dir / "selection_visualization"
    saprot_dir = run_dir / "saprot_outputs_standardized_238_brightness_prefiltered"
    selection_dir.mkdir(parents=True)
    saprot_dir.mkdir(parents=True)

    fasta_variant = library.apply_mutation_set(wt_seq, {73: "K"}, wt_seq=wt_seq)
    fasta_path = saprot_dir / "saprot_ranked_sequences.fa"
    fasta_path.write_text(f">ranked_001\n{fasta_variant}\n", encoding="utf-8")

    brighter_variant = library.apply_mutation_set(wt_seq, {128: "S"}, wt_seq=wt_seq)
    dimmer_variant = library.apply_mutation_set(wt_seq, {128: "T"}, wt_seq=wt_seq)
    csv_path = selection_dir / "brightness_stability_selection.csv"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["Brightness_Rank", "Seq_ID", "Sequence"])
        writer.writeheader()
        writer.writerow({"Brightness_Rank": "2", "Seq_ID": "dim", "Sequence": dimmer_variant})
        writer.writerow({"Brightness_Rank": "1", "Seq_ID": "bright", "Sequence": brighter_variant})

    fasta_paths, csv_paths = library.default_results_archive_paths(project_root, max_runs=1)
    parents = library.collect_archive_parents(
        project_root,
        fasta_paths,
        csv_paths,
        wt_seq,
        limit=3,
        top_per_file=1,
    )

    assert fasta_path in fasta_paths
    assert csv_path in csv_paths
    assert [parent.parent_id for parent in parents] == ["archive_ranked_001", "archive_bright"]
    assert all(parent.parent_source.startswith("archive_") for parent in parents)


def test_pareto_rank_prefers_non_dominated_candidates() -> None:
    rows = [
        {"candidate_id": "bright", "brightness_pred": 3.1, "PLL": -760.0, "PLL_per_residue": -3.2},
        {"candidate_id": "stable", "brightness_pred": 2.4, "PLL": -700.0, "PLL_per_residue": -2.9},
        {"candidate_id": "dominated", "brightness_pred": 2.3, "PLL": -780.0, "PLL_per_residue": -3.3},
    ]

    pareto.assign_pareto_ranks(rows)
    by_id = {row["candidate_id"]: row for row in rows}

    assert by_id["bright"]["pareto_rank"] == 1
    assert by_id["stable"]["pareto_rank"] == 1
    assert by_id["dominated"]["pareto_rank"] > 1


def test_v2_pareto_recommendation_groups_use_parent_type() -> None:
    rows = [
        {
            "candidate_id": "sfgfp_ok",
            "parent_type": "sfgfp_reference",
            "generated_strategy": "sfgfp_core_R73Q_I128S",
            "brightness_pred": 2.7,
            "PLL": -720.0,
        },
        {
            "candidate_id": "companion_repaired",
            "parent_type": "companion_highbright",
            "generated_strategy": "companion_reversion_scan_2pt",
            "brightness_pred": 3.1,
            "PLL": -720.0,
        },
        {
            "candidate_id": "mainline_success",
            "parent_type": "mainline_or_archive_stability",
            "generated_strategy": "mainline_rescue_probe",
            "brightness_pred": 2.7,
            "PLL": -720.0,
        },
        {
            "candidate_id": "unstable",
            "parent_type": "companion_highbright",
            "generated_strategy": "companion_parent_passthrough",
            "brightness_pred": 3.8,
            "PLL": -800.0,
        },
    ]

    pareto.assign_recommendation_groups(
        rows,
        brightness_threshold=library.OFFICIAL_SFGFP_BRIGHTNESS,
        pll_threshold=library.OFFICIAL_SFGFP_PLL,
    )
    by_id = {row["candidate_id"]: row["recommendation_group"] for row in rows}

    assert by_id["sfgfp_ok"] == "sfgfp_balanced"
    assert by_id["companion_repaired"] == "companion_stability_repaired"
    assert by_id["mainline_success"] == "mainline_rescue_success"
    assert by_id["unstable"] == "reject_low_stability"


def test_alphafold_pack_selection_includes_required_v2_candidates(tmp_path: Path) -> None:
    """AlphaFold pack 必须包含 v2 收敛阶段指定的 4 个关键候选。"""

    paths = _skip_if_v2_outputs_missing()
    pareto_rows = _read_rows(paths["pareto"])
    brightness_rows = _read_rows(paths["brightness"])
    saprot_rows = _read_rows(paths["saprot"])
    metadata_rows = _read_rows(paths["metadata"])

    merged = alphafold_pack.merge_v2_tables(pareto_rows, brightness_rows, saprot_rows, metadata_rows)
    selected = alphafold_pack.select_alphafold_candidates(pareto_rows, merged, min_candidates=18)
    fasta_path, csv_path, report_path = alphafold_pack.write_export_files(selected, tmp_path)
    exported_ids = {row["candidate_id"] for row in selected}

    assert len(selected) >= 18
    assert {
        "brightness_first_v2_000013",
        "brightness_first_v2_000035",
        "brightness_first_v2_000068",
        "brightness_first_v2_000715",
    } <= exported_ids
    assert fasta_path.is_file()
    assert csv_path.is_file()
    assert report_path.is_file()


def test_mainline_rescue_v3_records_keep_000715_and_constraints() -> None:
    """v3 小库必须包含 000715 原序列，且所有候选满足硬约束和 <=4 新突变。"""

    paths = _skip_if_v2_outputs_missing()
    wt_seq = _wt_seq()
    metadata_rows = _read_rows(paths["metadata"])
    pareto_rows = _read_rows(paths["pareto"])
    brightness_rows = _read_rows(paths["brightness"])
    saprot_rows = _read_rows(paths["saprot"])
    context = rescue_v3.locate_seed_context(metadata_rows, pareto_rows, brightness_rows, saprot_rows)
    records = rescue_v3.build_v3_records(
        context,
        wt_seq,
        metadata_rows,
        max_new_mutations=4,
        max_total_mutations_from_sfgfp=20,
        enable_risky_core_brightness_mutations=False,
    )

    sequences = {str(row["sequence"]) for row in records}
    assert context.seed_sequence in sequences
    assert records
    for row in records:
        sequence = str(row["sequence"])
        assert len(sequence) == 238
        assert sequence[0] == "M"
        assert sequence[64:67] == "TYG"
        assert sequence.endswith(SFGFP_TAIL_MOTIF)
        assert re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", sequence)
        assert rescue_v3.mutation_count(str(row["mutations_from_parent"])) <= 4
        assert row["parent_type"] == "mainline_or_archive_stability"
        assert "companion" not in str(row.get("source_name", "")).lower()
        assert "avgfp" not in str(row.get("source_name", "")).lower()


def test_v3_output_dirs_do_not_allow_v1_or_v2_overwrite() -> None:
    """v3 新脚本不得写入 v1/v2 结果目录。"""

    v1_dir = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library"
    v2_dir = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"

    with pytest.raises(ValueError):
        rescue_v3.assert_safe_output_dir(v1_dir)
    with pytest.raises(ValueError):
        rescue_v3.assert_safe_output_dir(v2_dir)
    with pytest.raises(ValueError):
        alphafold_pack.assert_safe_output_dir(v1_dir)
    with pytest.raises(ValueError):
        alphafold_pack.assert_safe_output_dir(v2_dir)


def test_alphafold_priority_outputs_include_required_candidates_and_dedup(tmp_path: Path) -> None:
    """优先提交表包含关键候选，且 000715 与 v3 seed 同序列时 FASTA 不重复写入。"""

    paths = _skip_if_v3_outputs_missing()
    outputs = af_prepare.prepare_assets(
        pack_csv=paths["pack_csv"],
        v3_metadata_csv=paths["metadata"],
        v3_pareto_csv=paths["pareto"],
        output_dir=tmp_path,
        results_dir=tmp_path / "alphafold_results",
    )
    priority_rows = outputs["priority_rows"]
    dedup_result = outputs["dedup_result"]
    exported_ids = {row["candidate_id"] for row in priority_rows}

    assert {
        "brightness_first_v2_000013",
        "brightness_first_v2_000035",
        "brightness_first_v2_000068",
        "brightness_first_v2_000715",
    } <= exported_ids
    assert dedup_result.is_duplicate
    assert "mainline_rescue_v3_000715_seed" not in exported_ids

    fasta_records = read_fasta_records(outputs["priority_fasta"])
    fasta_sequences = [sequence for _header, sequence in fasta_records]
    assert len(fasta_sequences) == len(set(fasta_sequences))


def test_alphafold_qc_empty_results_dir_writes_empty_csv(tmp_path: Path) -> None:
    """AlphaFold 结果目录为空时，结构 QC 脚本应写空表并正常返回。"""

    results_dir = tmp_path / "empty_alphafold_results"
    output_csv = tmp_path / "alphafold_structure_qc.csv"
    rows = af_qc.run_qc(results_dir, PROJECT_ROOT / "PDB" / "2b3p.pdb", output_csv)

    assert rows == []
    assert output_csv.is_file()
    with output_csv.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == af_qc.QC_FIELDS
        assert list(reader) == []


def test_alphafold_prepare_does_not_overwrite_protected_outputs() -> None:
    """AlphaFold 整理脚本不能写入 v1/v2，也不能把输出目录指向既有 pack 文件。"""

    v1_dir = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library"
    v2_dir = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
    existing_pack_csv = (
        PROJECT_ROOT
        / "notebook_pipeline_run"
        / "brightness_first_library_v3"
        / "alphafold_validation_pack"
        / "brightness_first_v2_alphafold_candidates.csv"
    )

    with pytest.raises(ValueError):
        af_prepare.assert_safe_output_dir(v1_dir)
    with pytest.raises(ValueError):
        af_prepare.assert_safe_output_dir(v2_dir)
    with pytest.raises(ValueError):
        af_prepare.assert_safe_output_dir(existing_pack_csv)
