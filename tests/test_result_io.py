# -*- coding: utf-8 -*-
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from bit_protein_design import path_config
from bit_protein_design.result_io import (
    all_standard_amino_acids,
    csv_row_count,
    fasta_record_count,
    read_csv_fieldnames,
    read_csv_rows,
    read_fasta,
    sequence_length_distribution,
    top_ids,
    write_fasta,
)


def test_read_fasta_from_small_file(tmp_path: Path) -> None:
    """读取多条 FASTA，并忽略空行和注释行。"""

    fasta_path = tmp_path / "small.fa"
    fasta_path.write_text(
        "# comment\n>seq1 description\nACD\nEFG\n\n>seq2\nhikl\n",
        encoding="utf-8",
    )

    assert read_fasta(fasta_path) == [
        ("seq1 description", "ACDEFG"),
        ("seq2", "HIKL"),
    ]


def test_write_fasta_round_trip(tmp_path: Path) -> None:
    """写出的 FASTA 应能被同一工具稳定读回。"""

    fasta_path = tmp_path / "roundtrip.fa"
    records = [("seq1", "ACDEFGHIK"), ("seq2 note", "LMNPQRSTVWY")]

    write_fasta(records, fasta_path, line_width=4)

    assert read_fasta(fasta_path) == records
    assert fasta_record_count(fasta_path) == 2


def test_sequence_length_distribution_and_standard_amino_acids() -> None:
    """验证长度分布和标准氨基酸检查。"""

    records = [("a", "ACD"), ("b", "EFG"), ("c", "HIKL")]

    assert sequence_length_distribution(records) == {3: 2, 4: 1}
    assert all_standard_amino_acids("ACDEFGHIKLMNPQRSTVWY")
    assert not all_standard_amino_acids("ACDX")


def test_csv_helpers_on_small_file(tmp_path: Path) -> None:
    """读取 CSV 表头、行和 Top ID。"""

    csv_path = tmp_path / "small.csv"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["Seq_ID", "Sequence"])
        writer.writeheader()
        writer.writerow({"Seq_ID": "seq1", "Sequence": "ACD"})
        writer.writerow({"Seq_ID": "seq2", "Sequence": "EFG"})

    rows = read_csv_rows(csv_path)
    assert read_csv_fieldnames(csv_path) == ["Seq_ID", "Sequence"]
    assert csv_row_count(csv_path) == 2
    assert top_ids(rows, "Seq_ID", limit=2) == ["seq1", "seq2"]


def test_baseline_aligned_fasta_can_be_read_when_present() -> None:
    """只读检查当前 baseline 标准化 FASTA；新机器缺少结果时跳过。"""

    fasta_path = path_config.ALIGNED_UNIFIED_FASTA
    if not fasta_path.is_file():
        pytest.skip(f"baseline FASTA is missing: {fasta_path}")

    records = read_fasta(fasta_path)
    assert records
    assert sequence_length_distribution(records) == {238: len(records)}
    assert all(all_standard_amino_acids(sequence) for _header, sequence in records)


def test_baseline_manifest_csv_can_be_read_when_present() -> None:
    """只读检查当前 baseline manifest 的表头、行数和 Top ID。"""

    manifest_path = path_config.ALIGNED_UNIFIED_MANIFEST
    if not manifest_path.is_file():
        pytest.skip(f"baseline manifest is missing: {manifest_path}")

    rows = read_csv_rows(manifest_path)
    fieldnames = read_csv_fieldnames(manifest_path)
    assert "standardized_id" in fieldnames
    assert "standardized_sequence" in fieldnames
    assert csv_row_count(manifest_path) == len(rows)
    assert all(row_id.startswith("std_sfgfp_238_") for row_id in top_ids(rows, "standardized_id", limit=3))
