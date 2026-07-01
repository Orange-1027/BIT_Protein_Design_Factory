#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成 brightness-first v2/v3 benchmark 不可变对照分支。

该 helper 只从既有 CSV/FASTA 中读取六条强对照序列，并做合规性检查。
它不会突变、重排或重新标准化序列，避免把 benchmark 对照悄悄变成新的生成候选。
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import (  # noqa: E402
    SFGFP_TAIL_MOTIF,
    STANDARD_AA_PATTERN,
    load_sfgfp_reference,
    read_fasta_records,
    write_fasta_records,
)


DEFAULT_SEED_IDS = (
    "brightness_first_v2_000013",
    "brightness_first_v2_000068",
    "brightness_first_v2_000035",
    "brightness_first_v2_000018",
    "brightness_first_v2_000715",
    "mainline_rescue_v3_000014",
)
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_benchmark_passthrough"
CSV_SOURCES = (
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2" / "brightness_first_lgb_scores.csv",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "mainline_rescue_v3_lgb_scores.csv",
    PROJECT_ROOT
    / "notebook_pipeline_run"
    / "brightness_first_library_v3"
    / "alphafold_validation_pack"
    / "brightness_first_v2_alphafold_candidates.csv",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2" / "brightness_first_mutation_library_metadata.csv",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "mainline_rescue_v3_metadata.csv",
)
FASTA_SOURCES = (
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2" / "brightness_first_mutation_library_238aa.fa",
    PROJECT_ROOT
    / "notebook_pipeline_run"
    / "brightness_first_library_v3"
    / "alphafold_validation_pack"
    / "brightness_first_v2_alphafold_candidates.fa",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "mainline_rescue_v3_library_238aa.fa",
)

MANIFEST_FIELDS = [
    "candidate_id",
    "source_id",
    "source_file",
    "sequence",
    "sequence_length",
    "mutations_vs_sfgfp",
    "num_mutations_vs_sfgfp",
    "passthrough_type",
    "standard_238_ok",
    "starts_with_m",
    "tyg_intact",
    "c_terminal_tail_ok",
    "notes",
]


@dataclass(frozen=True)
class BenchmarkRecord:
    """一条不可变 benchmark 对照。"""

    candidate_id: str
    source_id: str
    source_file: Path
    sequence: str


def compact_sequence(sequence: object) -> str:
    """仅去除 CSV/FASTA 读取带来的空白字符，不改变氨基酸内容。"""

    return re.sub(r"\s+", "", str(sequence or "")).upper()


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def row_candidate_id(row: dict[str, str]) -> str:
    for key in ("candidate_id", "Seq_ID", "Sequence ID", "standardized_id"):
        value = str(row.get(key) or "").strip()
        if value:
            return value
    return ""


def row_sequence(row: dict[str, str]) -> str:
    for key in ("sequence", "candidate_sequence", "Sequence"):
        value = compact_sequence(row.get(key))
        if value:
            return value
    return ""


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


def sequence_checks(sequence: str) -> dict[str, bool]:
    """返回 benchmark passthrough 所需的硬约束检查结果。"""

    return {
        "standard_238_ok": len(sequence) == 238 and STANDARD_AA_PATTERN.fullmatch(sequence) is not None,
        "starts_with_m": sequence.startswith("M"),
        "tyg_intact": len(sequence) >= 67 and sequence[64:67] == "TYG",
        "c_terminal_tail_ok": sequence.endswith(SFGFP_TAIL_MOTIF),
    }


def load_benchmark_records(
    seed_ids: Sequence[str],
    *,
    csv_sources: Sequence[Path] = CSV_SOURCES,
    fasta_sources: Sequence[Path] = FASTA_SOURCES,
) -> tuple[list[BenchmarkRecord], list[dict[str, str]]]:
    """按 seed_ids 顺序加载序列，CSV 优先，FASTA 兜底。"""

    wanted = list(dict.fromkeys(seed_ids))
    found: dict[str, BenchmarkRecord] = {}
    skipped: list[dict[str, str]] = []

    for path in csv_sources:
        for row in read_csv_rows(path):
            source_id = row_candidate_id(row)
            if source_id not in wanted or source_id in found:
                continue
            sequence = row_sequence(row)
            if not sequence:
                skipped.append({"source_id": source_id, "source_file": str(path), "reason": "empty_sequence"})
                continue
            found[source_id] = BenchmarkRecord(
                candidate_id=f"benchmark_passthrough_{source_id}",
                source_id=source_id,
                source_file=path,
                sequence=sequence,
            )

    for path in fasta_sources:
        if not path.is_file():
            continue
        for header, sequence in read_fasta_records(path):
            source_id = header.split()[0]
            if source_id not in wanted or source_id in found:
                continue
            found[source_id] = BenchmarkRecord(
                candidate_id=f"benchmark_passthrough_{source_id}",
                source_id=source_id,
                source_file=path,
                sequence=compact_sequence(sequence),
            )

    for source_id in wanted:
        if source_id not in found:
            skipped.append({"source_id": source_id, "source_file": "all_default_sources", "reason": "not_found"})
    return [found[source_id] for source_id in wanted if source_id in found], skipped


def build_brightness_benchmark_passthrough(
    *,
    project_root: Path = PROJECT_ROOT,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    seed_ids: Sequence[str] = DEFAULT_SEED_IDS,
) -> dict[str, object]:
    """写出 benchmark passthrough FASTA/manifest/summary，并返回摘要。"""

    wt_seq, wt_source = load_sfgfp_reference(project_root)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_fasta = output_dir / "brightness_benchmark_passthrough.fa"
    manifest_csv = output_dir / "brightness_benchmark_passthrough_manifest.csv"
    summary_md = output_dir / "brightness_benchmark_passthrough_summary.md"

    records, skipped = load_benchmark_records(seed_ids)
    missing_ids = [seed_id for seed_id in seed_ids if seed_id not in {record.source_id for record in records}]
    if missing_ids:
        raise ValueError(f"benchmark passthrough 缺少 seed：{missing_ids}")
    candidate_ids = [record.candidate_id for record in records]
    sequences = [record.sequence for record in records]
    if len(set(candidate_ids)) != len(candidate_ids):
        raise ValueError("benchmark passthrough candidate_id 不唯一。")
    if len(set(sequences)) != len(sequences):
        raise ValueError("benchmark passthrough sequence 不唯一。")

    manifest_rows: list[dict[str, object]] = []
    fasta_records: list[tuple[str, str]] = []
    for record in records:
        checks = sequence_checks(record.sequence)
        if not all(checks.values()):
            raise ValueError(f"{record.source_id} 未通过 passthrough 硬约束检查：{checks}")
        mutations = mutation_tokens(wt_seq, record.sequence)
        source_file = record.source_file
        try:
            source_text = str(source_file.relative_to(project_root))
        except ValueError:
            source_text = str(source_file)
        notes = "immutable_benchmark_passthrough;sequence_loaded_without_mutation_or_standardization"
        manifest_rows.append(
            {
                "candidate_id": record.candidate_id,
                "source_id": record.source_id,
                "source_file": source_text,
                "sequence": record.sequence,
                "sequence_length": len(record.sequence),
                "mutations_vs_sfgfp": mutations,
                "num_mutations_vs_sfgfp": mutation_count(mutations),
                "passthrough_type": "v2_v3_benchmark_control",
                "standard_238_ok": checks["standard_238_ok"],
                "starts_with_m": checks["starts_with_m"],
                "tyg_intact": checks["tyg_intact"],
                "c_terminal_tail_ok": checks["c_terminal_tail_ok"],
                "notes": notes,
            }
        )
        fasta_records.append(
            (
                f"{record.candidate_id} source_id={record.source_id} source=brightness_benchmark_passthrough",
                record.sequence,
            )
        )

    with manifest_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(manifest_rows)
    write_fasta_records(output_fasta, fasta_records)

    lines = [
        "# brightness benchmark passthrough 对照分支",
        "",
        "## 输出概览",
        "",
        f"- sfGFP 参考序列来源：`{wt_source}`",
        f"- benchmark 数量：{len(records)}",
        f"- FASTA：`{output_fasta}`",
        f"- manifest：`{manifest_csv}`",
        "",
        "## benchmark 列表",
        "",
        "| candidate_id | source_id | mutations_vs_sfgfp | source_file |",
        "| --- | --- | --- | --- |",
    ]
    for row in manifest_rows:
        lines.append(
            f"| {row['candidate_id']} | {row['source_id']} | {row['mutations_vs_sfgfp']} | {row['source_file']} |"
        )
    if skipped:
        lines.extend(["", "## 跳过记录", "", "| source_id | source_file | reason |", "| --- | --- | --- |"])
        for row in skipped:
            lines.append(f"| {row['source_id']} | {row['source_file']} | {row['reason']} |")
    summary_md.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return {
        "output_dir": output_dir,
        "fasta": output_fasta,
        "manifest": manifest_csv,
        "summary": summary_md,
        "candidate_count": len(records),
        "source_ids": [record.source_id for record in records],
    }


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=PROJECT_ROOT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--seed-id", action="append", dest="seed_ids")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    summary = build_brightness_benchmark_passthrough(
        project_root=args.project_root,
        output_dir=args.output_dir,
        seed_ids=tuple(args.seed_ids) if args.seed_ids else DEFAULT_SEED_IDS,
    )
    print("brightness benchmark passthrough 生成完成")
    print(f"candidate_count = {summary['candidate_count']}")
    print(f"source_ids = {summary['source_ids']}")
    print(f"fasta = {summary['fasta']}")
    print(f"manifest = {summary['manifest']}")
    print(f"summary = {summary['summary']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
