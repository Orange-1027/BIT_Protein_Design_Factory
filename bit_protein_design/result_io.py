# -*- coding: utf-8 -*-
"""结果文件的轻量读写工具。

这里放通用、无业务语义的 FASTA / CSV 辅助函数，供测试和后续低风险重构复用。
导入本模块不会读取文件、创建目录或触发任何蛋白质设计流程。
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path
from typing import Iterable, Sequence


STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    """读取 FASTA 文件，返回 ``[(record_id, sequence), ...]``。"""

    fasta_path = Path(path)
    records: list[tuple[str, str]] = []
    header: str | None = None
    sequence_parts: list[str] = []

    with fasta_path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence_parts).upper()))
                header = line[1:].strip()
                sequence_parts = []
            else:
                sequence_parts.append(re.sub(r"\s+", "", line).upper())

    if header is not None:
        records.append((header, "".join(sequence_parts).upper()))
    return records


def write_fasta(
    records: Sequence[tuple[str, str]] | Iterable[tuple[str, str]],
    path: str | Path,
    line_width: int = 80,
) -> None:
    """写入 FASTA 文件；调用方负责确认父目录已存在。"""

    if line_width < 1:
        raise ValueError("line_width must be a positive integer")

    fasta_path = Path(path)
    with fasta_path.open("w", encoding="utf-8", newline="") as handle:
        for header, sequence in records:
            compact = re.sub(r"\s+", "", sequence or "").upper()
            handle.write(f">{header}\n")
            for start in range(0, len(compact), line_width):
                handle.write(compact[start : start + line_width] + "\n")


def fasta_record_count(path: str | Path) -> int:
    """统计 FASTA 记录数。"""

    return len(read_fasta(path))


def sequence_length_distribution(records: Sequence[tuple[str, str]]) -> dict[int, int]:
    """统计 FASTA 序列长度分布。"""

    return dict(sorted(Counter(len(sequence) for _header, sequence in records).items()))


def all_standard_amino_acids(sequence: str) -> bool:
    """检查序列是否只包含 20 种标准氨基酸。"""

    return set((sequence or "").upper()) <= STANDARD_AA


def read_csv_rows(path: str | Path) -> list[dict[str, str]]:
    """读取 CSV 为字典列表。"""

    csv_path = Path(path)
    with csv_path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_csv_fieldnames(path: str | Path) -> list[str]:
    """读取 CSV 表头；空文件或无表头时返回空列表。"""

    csv_path = Path(path)
    with csv_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or [])


def csv_row_count(path: str | Path) -> int:
    """统计 CSV 数据行数，不含表头。"""

    return len(read_csv_rows(path))


def top_ids(rows: Sequence[dict[str, str]], id_column: str, limit: int = 3) -> list[str]:
    """返回 CSV 字典行中的前几个候选 ID。"""

    return [row.get(id_column, "") for row in rows[:limit]]
