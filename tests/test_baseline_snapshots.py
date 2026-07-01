# -*- coding: utf-8 -*-
from __future__ import annotations

from pathlib import Path

import pytest

from bit_protein_design.result_io import all_standard_amino_acids, read_fasta, sequence_length_distribution


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _read_fasta_or_skip(relative_path: str) -> list[tuple[str, str]]:
    path = PROJECT_ROOT / relative_path
    if not path.is_file():
        pytest.skip(f"baseline FASTA file is missing: {relative_path}")

    return read_fasta(path)


@pytest.mark.parametrize(
    ("relative_path", "expected_length", "expected_id_prefix"),
    [
        (
            "notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.fa",
            238,
            "std_sfgfp_238_",
        ),
        (
            "notebook_pipeline_run/brightness_screening/brightness_prefiltered_238aa.fa",
            238,
            "std_sfgfp_238_",
        ),
        (
            "notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/saprot_ranked_sequences.fa",
            238,
            "std_sfgfp_238_",
        ),
        (
            "notebook_pipeline_run/esm3_candidates.fa",
            228,
            "sfGFP_ESM3_candidate_",
        ),
    ],
)
def test_baseline_fasta_snapshots(
    relative_path: str,
    expected_length: int,
    expected_id_prefix: str,
) -> None:
    """用已有 FASTA 的结构不变量保护当前输出契约。

    这些文件是运行产物，不同 notebook 运行批次的数量和排序可能变化；测试只保护
    下游依赖的长度、ID 前缀和 FASTA 可读性。
    """

    records = _read_fasta_or_skip(relative_path)

    assert records
    assert sequence_length_distribution(records) == {expected_length: len(records)}
    assert all(header.split()[0].startswith(expected_id_prefix) for header, _sequence in records[:3])


def test_standardized_sfgfp_fasta_preserves_submission_constraints() -> None:
    """标准化候选必须保持 238 aa、标准氨基酸和 65-67 位 TYG。"""

    records = _read_fasta_or_skip("notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.fa")
    assert records

    for header, sequence in records:
        assert len(sequence) == 238, header
        assert all_standard_amino_acids(sequence), header
        assert sequence[64:67] == "TYG", header
