#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成 brightness-first 低突变局部爬山候选面板。

本脚本只负责从既有 v2/v3 结果中读取 seed 序列，并围绕可信亮度位点做
确定性的 1-2 位局部替换。它不会运行 LightGBM、SaProt、ESM-3 或 AlphaFold，
因此适合接入主 notebook 的生成端候选池扩展步骤。
"""

from __future__ import annotations

import argparse
import csv
import itertools
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import (  # noqa: E402
    SFGFP_TAIL_MOTIF,
    STANDARD_AA_PATTERN,
    load_sfgfp_reference,
    read_fasta_records,
    standardize_to_sfgfp_238,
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
DEFAULT_MAX_PER_SEED = 60
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_local_hillclimb"
DEFAULT_MAX_TOTAL_MUTATIONS = 6

MANIFEST_FIELDS = [
    "candidate_id",
    "parent_id",
    "parent_source",
    "sequence",
    "mutations_vs_sfgfp",
    "mutations_vs_parent",
    "num_mutations_vs_sfgfp",
    "num_mutations_vs_parent",
    "tyg_intact",
    "starts_with_m",
    "standard_238_ok",
    "notes",
]

CSV_SEED_SOURCES = (
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2" / "brightness_first_lgb_scores.csv",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2" / "brightness_first_mutation_library_metadata.csv",
    PROJECT_ROOT
    / "notebook_pipeline_run"
    / "brightness_first_library_v3"
    / "alphafold_validation_pack"
    / "brightness_first_v2_alphafold_candidates.csv",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "mainline_rescue_v3_lgb_scores.csv",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "mainline_rescue_v3_metadata.csv",
)
FASTA_SEED_SOURCES = (
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2" / "brightness_first_mutation_library_238aa.fa",
    PROJECT_ROOT
    / "notebook_pipeline_run"
    / "brightness_first_library_v3"
    / "alphafold_validation_pack"
    / "brightness_first_v2_alphafold_candidates.fa",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "mainline_rescue_v3_library_238aa.fa",
)

# 坐标为官方 sfGFP 238 aa 的 1-based 编号。列表顺序即确定性生成优先级。
SITE_OPTIONS = (
    (73, ("Q", "K"), "global_hotspot_73"),
    (128, ("S", "T"), "secondary_hotspot_128"),
    (158, ("Q", "R"), "global_hotspot_158"),
    (175, ("G", "T"), "global_hotspot_175"),
    (39, ("I", "T", "Y"), "small_scale_39"),
    (145, ("Y",), "optional_F145Y"),
    (149, ("K",), "optional_N149K"),
    (206, ("K",), "low_priority_V206K"),
    (148, ("S",), "low_priority_H148S"),
)
PROTECTED_POSITIONS = {1, 65, 66, 67} | set(range(238 - len(SFGFP_TAIL_MOTIF) + 1, 239))
FORBIDDEN_CORE_ACIDIC = {145, 148, 206}
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass(frozen=True)
class SeedRecord:
    """一个已标准化到 238 aa 的局部爬山 parent。"""

    seed_id: str
    source_path: Path
    source_kind: str
    sequence: str


def compact_sequence(sequence: object) -> str:
    """去掉空白并转成大写，避免 CSV/FASTA 中换行影响序列判断。"""

    return re.sub(r"\s+", "", str(sequence or "")).upper()


def mutation_tokens(reference_sequence: str, candidate_sequence: str) -> str:
    """返回 A12V 风格突变列表；无突变时返回 WT。"""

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


def normalize_seed_sequence(sequence: str, wt_seq: str) -> tuple[str | None, str]:
    """把 seed 投影到 238 aa sfGFP 坐标，并恢复硬约束位点。"""

    compact = compact_sequence(sequence)
    if not compact:
        return None, "empty_sequence"
    if len(compact) == 238 and STANDARD_AA_PATTERN.fullmatch(compact):
        normalized = compact
    else:
        normalized, meta = standardize_to_sfgfp_238(compact, wt_seq)
        if bool(meta.get("dropped", False)):
            return None, str(meta.get("drop_reason") or "standardization_failed")

    chars = list(normalized)
    chars[0] = "M"
    chars[64:67] = list("TYG")
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)
    final = "".join(chars)
    errors = sequence_errors(final)
    if errors:
        return None, ";".join(errors)
    return final, ""


def sequence_errors(sequence: str) -> list[str]:
    """检查比赛主流程在生成端必须保持的 238 aa sfGFP 硬约束。"""

    compact = compact_sequence(sequence)
    errors: list[str] = []
    if len(compact) != 238:
        errors.append(f"length_not_238_{len(compact)}")
    if not compact.startswith("M"):
        errors.append("not_starting_with_M")
    if len(compact) >= 67 and compact[64:67] != "TYG":
        errors.append(f"TYG_65_67_not_intact_{compact[64:67]}")
    if not compact.endswith(SFGFP_TAIL_MOTIF):
        errors.append("terminal_MDELYK_missing")
    if STANDARD_AA_PATTERN.fullmatch(compact) is None:
        errors.append("nonstandard_amino_acid")
    for position in FORBIDDEN_CORE_ACIDIC:
        if len(compact) >= position and compact[position - 1] in {"D", "E"}:
            errors.append(f"forbidden_acidic_core_{position}{compact[position - 1]}")
    return errors


def apply_substitutions(parent_sequence: str, substitutions: Sequence[tuple[int, str]]) -> str:
    """按 1-based 坐标替换 1-2 个位点，并强制恢复 TYG/N 端/C 端硬保护区。"""

    chars = list(compact_sequence(parent_sequence))
    if len(chars) != 238:
        raise ValueError(f"parent length must be 238, got {len(chars)}")
    for position, aa in substitutions:
        if position in PROTECTED_POSITIONS:
            continue
        if aa not in STANDARD_AA:
            raise ValueError(f"{position}: 非标准氨基酸 {aa}")
        if position in FORBIDDEN_CORE_ACIDIC and aa in {"D", "E"}:
            raise ValueError(f"{position}: 禁止引入酸化核心突变 {aa}")
        chars[position - 1] = aa
    chars[0] = "M"
    chars[64:67] = list("TYG")
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)
    return "".join(chars)


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    """读取 UTF-8/UTF-8-SIG CSV；缺失文件返回空列表，便于 notebook 轻量调用。"""

    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def _row_candidate_id(row: dict[str, str]) -> str:
    for key in ("candidate_id", "Seq_ID", "Sequence ID", "standardized_id"):
        value = str(row.get(key) or "").strip()
        if value:
            return value
    return ""


def _row_sequence(row: dict[str, str]) -> str:
    for key in ("sequence", "candidate_sequence", "Sequence"):
        value = compact_sequence(row.get(key))
        if value:
            return value
    return ""


def load_seed_records(
    seed_ids: Sequence[str],
    wt_seq: str,
    *,
    csv_sources: Sequence[Path] = CSV_SEED_SOURCES,
    fasta_sources: Sequence[Path] = FASTA_SEED_SOURCES,
) -> tuple[list[SeedRecord], list[dict[str, str]]]:
    """按 seed_ids 顺序加载 parent，优先使用 CSV，再从 FASTA 兜底。"""

    wanted = list(dict.fromkeys(seed_ids))
    found: dict[str, SeedRecord] = {}
    skipped: list[dict[str, str]] = []

    for path in csv_sources:
        for row in read_csv_rows(path):
            candidate_id = _row_candidate_id(row)
            if candidate_id not in wanted or candidate_id in found:
                continue
            normalized, reason = normalize_seed_sequence(_row_sequence(row), wt_seq)
            if normalized is None:
                skipped.append({"seed_id": candidate_id, "source": str(path), "reason": reason})
                continue
            found[candidate_id] = SeedRecord(candidate_id, path, "csv", normalized)

    for path in fasta_sources:
        if not path.is_file():
            continue
        for header, sequence in read_fasta_records(path):
            candidate_id = header.split()[0]
            if candidate_id not in wanted or candidate_id in found:
                continue
            normalized, reason = normalize_seed_sequence(sequence, wt_seq)
            if normalized is None:
                skipped.append({"seed_id": candidate_id, "source": str(path), "reason": reason})
                continue
            found[candidate_id] = SeedRecord(candidate_id, path, "fasta", normalized)

    for seed_id in wanted:
        if seed_id not in found:
            skipped.append({"seed_id": seed_id, "source": "all_default_sources", "reason": "not_found"})
    return [found[seed_id] for seed_id in wanted if seed_id in found], skipped


def substitution_candidates(parent_sequence: str) -> list[tuple[int, str, str]]:
    """返回当前 parent 可尝试的替换，第三列记录策略标签。"""

    parent = compact_sequence(parent_sequence)
    substitutions: list[tuple[int, str, str]] = []
    for position, options, tag in SITE_OPTIONS:
        current = parent[position - 1]
        for aa in options:
            if aa != current:
                substitutions.append((position, aa, tag))
    return substitutions


def iter_substitution_sets(parent_sequence: str) -> Iterable[tuple[tuple[int, str, str], ...]]:
    """先生成单点，再生成两点组合，保证局部爬山结果可复现。"""

    substitutions = substitution_candidates(parent_sequence)
    for item in substitutions:
        yield (item,)
    for left_index, right_index in itertools.combinations(range(len(substitutions)), 2):
        left = substitutions[left_index]
        right = substitutions[right_index]
        if left[0] != right[0]:
            yield (left, right)


def build_brightness_local_hillclimb_panel(
    *,
    project_root: Path = PROJECT_ROOT,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    seed_ids: Sequence[str] = DEFAULT_SEED_IDS,
    max_per_seed: int = DEFAULT_MAX_PER_SEED,
    max_total_mutations: int = DEFAULT_MAX_TOTAL_MUTATIONS,
) -> dict[str, object]:
    """构建局部爬山候选，并返回 notebook 可直接打印的摘要字典。"""

    wt_seq, wt_source = load_sfgfp_reference(project_root)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_fasta = output_dir / "brightness_local_hillclimb_candidates.fa"
    manifest_csv = output_dir / "brightness_local_hillclimb_manifest.csv"
    summary_md = output_dir / "brightness_local_hillclimb_summary.md"

    seeds, skipped_seeds = load_seed_records(seed_ids, wt_seq)
    if not seeds:
        raise ValueError("没有找到可用于 brightness local hill-climb 的 v2/v3 seed。")

    manifest_rows: list[dict[str, object]] = []
    fasta_records: list[tuple[str, str]] = []
    seen_sequences: dict[str, str] = {}
    per_seed_counts: Counter[str] = Counter()
    skipped_candidate_reasons: Counter[str] = Counter()

    for seed in seeds:
        accepted_for_seed = 0
        for substitution_set in iter_substitution_sets(seed.sequence):
            if accepted_for_seed >= max_per_seed:
                break
            plain_substitutions = tuple((position, aa) for position, aa, _tag in substitution_set)
            sequence = apply_substitutions(seed.sequence, plain_substitutions)
            errors = sequence_errors(sequence)
            if errors:
                skipped_candidate_reasons[";".join(errors)] += 1
                continue

            mutations_vs_parent = mutation_tokens(seed.sequence, sequence)
            num_vs_parent = mutation_count(mutations_vs_parent)
            if not 1 <= num_vs_parent <= 2:
                skipped_candidate_reasons["not_1_to_2_mutations_vs_parent"] += 1
                continue

            mutations_vs_sfgfp = mutation_tokens(wt_seq, sequence)
            num_vs_sfgfp = mutation_count(mutations_vs_sfgfp)
            if num_vs_sfgfp > max_total_mutations:
                skipped_candidate_reasons["too_many_total_mutations_vs_sfgfp"] += 1
                continue
            if sequence in seen_sequences:
                skipped_candidate_reasons["duplicate_sequence"] += 1
                continue

            candidate_id = f"brightness_local_hillclimb_{len(manifest_rows) + 1:06d}"
            seen_sequences[sequence] = candidate_id
            accepted_for_seed += 1
            per_seed_counts[seed.seed_id] += 1
            tags = ",".join(tag for _position, _aa, tag in substitution_set)
            changed = ":".join(f"{seed.sequence[position - 1]}{position}{aa}" for position, aa in plain_substitutions)
            notes = f"deterministic_local_hillclimb;changed={changed};tags={tags}"
            manifest_rows.append(
                {
                    "candidate_id": candidate_id,
                    "parent_id": seed.seed_id,
                    "parent_source": f"{seed.source_kind}:{seed.source_path.relative_to(project_root)}",
                    "sequence": sequence,
                    "mutations_vs_sfgfp": mutations_vs_sfgfp,
                    "mutations_vs_parent": mutations_vs_parent,
                    "num_mutations_vs_sfgfp": num_vs_sfgfp,
                    "num_mutations_vs_parent": num_vs_parent,
                    "tyg_intact": sequence[64:67] == "TYG",
                    "starts_with_m": sequence.startswith("M"),
                    "standard_238_ok": len(sequence) == 238 and STANDARD_AA_PATTERN.fullmatch(sequence) is not None,
                    "notes": notes,
                }
            )
            header = (
                f"{candidate_id} parent_id={seed.seed_id} "
                f"mutations_vs_sfgfp={mutations_vs_sfgfp} mutations_vs_parent={mutations_vs_parent}"
            )
            fasta_records.append((header, sequence))

    with manifest_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(manifest_rows)
    write_fasta_records(output_fasta, fasta_records)

    summary_lines = [
        "# brightness-first local hill-climb 低突变分支",
        "",
        "## 输出概览",
        "",
        f"- sfGFP 参考序列来源：`{wt_source}`",
        f"- seed 数量：{len(seeds)}",
        f"- 候选总数：{len(manifest_rows)}",
        f"- 每个 seed 上限：{max_per_seed}",
        f"- 相对 parent 突变数：1-2",
        f"- 相对 sfGFP 总突变数上限：{max_total_mutations}",
        f"- FASTA：`{output_fasta}`",
        f"- manifest：`{manifest_csv}`",
        "",
        "## seed 计数",
        "",
        "| seed_id | source | generated |",
        "| --- | --- | --- |",
    ]
    for seed in seeds:
        summary_lines.append(f"| {seed.seed_id} | {seed.source_kind}:{seed.source_path.relative_to(project_root)} | {per_seed_counts[seed.seed_id]} |")
    if skipped_seeds:
        summary_lines.extend(["", "## 跳过的 seed", "", "| seed_id | source | reason |", "| --- | --- | --- |"])
        for row in skipped_seeds:
            summary_lines.append(f"| {row['seed_id']} | {row['source']} | {row['reason']} |")
    if skipped_candidate_reasons:
        summary_lines.extend(["", "## 候选过滤原因", "", "| reason | count |", "| --- | --- |"])
        for reason, count in sorted(skipped_candidate_reasons.items()):
            summary_lines.append(f"| {reason} | {count} |")
    summary_md.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    return {
        "output_dir": output_dir,
        "fasta": output_fasta,
        "manifest": manifest_csv,
        "summary": summary_md,
        "seed_ids": [seed.seed_id for seed in seeds],
        "candidate_count": len(manifest_rows),
        "per_seed_counts": dict(per_seed_counts),
        "skipped_seed_count": len(skipped_seeds),
        "skipped_candidate_reasons": dict(skipped_candidate_reasons),
    }


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("value must be positive")
    return parsed


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=PROJECT_ROOT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--max-per-seed", type=positive_int, default=DEFAULT_MAX_PER_SEED)
    parser.add_argument("--max-total-mutations", type=positive_int, default=DEFAULT_MAX_TOTAL_MUTATIONS)
    parser.add_argument("--seed-id", action="append", dest="seed_ids", help="可重复传入；默认使用 v2/v3 可靠 seed。")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    summary = build_brightness_local_hillclimb_panel(
        project_root=args.project_root,
        output_dir=args.output_dir,
        seed_ids=tuple(args.seed_ids) if args.seed_ids else DEFAULT_SEED_IDS,
        max_per_seed=args.max_per_seed,
        max_total_mutations=args.max_total_mutations,
    )
    print("brightness local hill-climb 生成完成")
    print(f"seed = {summary['seed_ids']}")
    print(f"candidate_count = {summary['candidate_count']}")
    print(f"fasta = {summary['fasta']}")
    print(f"manifest = {summary['manifest']}")
    print(f"summary = {summary['summary']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
