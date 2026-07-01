#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成 brightness-first local hill-climb round2 小面板。

Round2 只围绕 frozen AF/QC 基准盘中的 8 条 parent 做低突变确定性搜索。
它不调用 LightGBM、SaProt、ProteinMPNN、ESM-3 或 AlphaFold，只负责生成
后续主 notebook 可统一标准化和评分的候选 FASTA/manifest。
"""

from __future__ import annotations

import argparse
import csv
import itertools
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from pipelines.pipeline_freeze_alphafold_qc_pool import (  # noqa: E402
    DEFAULT_OUTPUT_DIR as DEFAULT_FROZEN_POOL_DIR,
    build_alphafold_qc_frozen_pool,
)
from bit_protein_design.sfgfp_standardization import (  # noqa: E402
    SFGFP_TAIL_MOTIF,
    STANDARD_AA_PATTERN,
    load_sfgfp_reference,
    write_fasta_records,
)


RUN_DIR = PROJECT_ROOT / "notebook_pipeline_run"
DEFAULT_FROZEN_MANIFEST = DEFAULT_FROZEN_POOL_DIR / "alphafold_qc_frozen_pool_manifest.csv"
DEFAULT_OUTPUT_DIR = RUN_DIR / "brightness_local_hillclimb_round2"
DEFAULT_MAX_TOTAL = 600
HARD_MAX_TOTAL = 800
DEFAULT_MAX_MUTATIONS_VS_SFGFP = 6

# 主动搜索位置只限 round2 指定 motif；H148S/V206K 不在此处新增。
SITE_OPTIONS: dict[int, tuple[str, ...]] = {
    39: ("I", "T", "Y"),
    73: ("Q", "K"),
    128: ("S", "T"),
    145: ("Y",),
    158: ("Q", "R"),
    175: ("G", "T"),
}

MOTIF_OPERATIONS: tuple[tuple[str, tuple[tuple[int, str], ...]], ...] = (
    ("high_K158Q_S175G", ((158, "Q"), (175, "G"))),
    ("high_R73Q_I128S", ((73, "Q"), (128, "S"))),
    ("high_N39Y_I128S", ((39, "Y"), (128, "S"))),
    ("stability_R73K_I128S", ((73, "K"), (128, "S"))),
    ("stability_K158R", ((158, "R"),)),
    ("stability_S175T", ((175, "T"),)),
    ("stability_S175G", ((175, "G"),)),
    ("optional_F145Y", ((145, "Y"),)),
)

FORBIDDEN_CORE_ACIDIC = {145, 148, 206}
MANIFEST_FIELDS = [
    "candidate_id",
    "parent_id",
    "parent_seq_id",
    "parent_source_group",
    "parent_role",
    "sequence",
    "mutations_vs_sfgfp",
    "mutations_vs_parent",
    "num_mutations_vs_sfgfp",
    "num_mutations_vs_parent",
    "num_motif_adjustments_vs_parent",
    "motif_adjustments",
    "axis_tags",
    "candidate_layer",
    "tyg_intact",
    "starts_with_m",
    "c_terminal_tail_ok",
    "standard_238_ok",
    "forbidden_core_acidic_ok",
    "notes",
]


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv_rows(path: Path, fieldnames: Sequence[str], rows: Iterable[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def compact_sequence(sequence: object) -> str:
    return re.sub(r"\s+", "", str(sequence or "")).upper()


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


def apply_substitutions(parent_sequence: str, substitutions: Sequence[tuple[int, str]]) -> str:
    chars = list(compact_sequence(parent_sequence))
    if len(chars) != 238:
        raise ValueError(f"parent length must be 238, got {len(chars)}")
    for position, aa in substitutions:
        if position in FORBIDDEN_CORE_ACIDIC and aa in {"D", "E"}:
            raise ValueError(f"{position}: 禁止引入酸化核心突变 {aa}")
        chars[position - 1] = aa
    chars[0] = "M"
    chars[64:67] = list("TYG")
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)
    return "".join(chars)


def sequence_checks(sequence: str) -> dict[str, bool]:
    return {
        "tyg_intact": len(sequence) >= 67 and sequence[64:67] == "TYG",
        "starts_with_m": sequence.startswith("M"),
        "c_terminal_tail_ok": sequence.endswith(SFGFP_TAIL_MOTIF),
        "standard_238_ok": len(sequence) == 238 and STANDARD_AA_PATTERN.fullmatch(sequence) is not None,
        "forbidden_core_acidic_ok": all(
            len(sequence) < position or sequence[position - 1] not in {"D", "E"}
            for position in FORBIDDEN_CORE_ACIDIC
        ),
    }


def axis_tags(sequence: str) -> list[str]:
    tags: list[str] = []
    if sequence[157] == "Q" and sequence[174] == "G":
        tags.append("high_K158Q_S175G")
    if sequence[72] == "Q" and sequence[127] == "S":
        tags.append("high_R73Q_I128S")
    if sequence[38] == "Y" and sequence[127] == "S":
        tags.append("high_N39Y_I128S")
    if sequence[38] == "I" and sequence[127] == "S":
        tags.append("probe_N39I_I128S")
    if sequence[38] == "T" and sequence[127] == "S":
        tags.append("probe_N39T_I128S")
    if sequence[127] == "T":
        tags.append("probe_I128T")
    if sequence[72] == "K" and sequence[127] == "S":
        tags.append("stability_R73K_I128S")
    if sequence[157] == "R":
        tags.append("stability_K158R")
    if sequence[174] == "T":
        tags.append("stability_S175T")
    if sequence[174] == "G":
        tags.append("stability_S175G")
    if sequence[144] == "Y":
        tags.append("optional_F145Y")
    return tags


def candidate_layer(tags: Sequence[str]) -> str:
    has_high = any(tag.startswith("high_") for tag in tags)
    has_stability = any(tag.startswith("stability_") for tag in tags)
    if has_high and has_stability:
        return "round2_balanced_mainline"
    if has_high:
        return "round2_high_brightness"
    if has_stability:
        return "round2_stability_guard"
    return "round2_stability_guard"


def site_level_adjustments(parent_sequence: str) -> Iterable[tuple[str, tuple[tuple[int, str], ...]]]:
    choices: list[tuple[int, str]] = []
    for position in sorted(SITE_OPTIONS):
        for aa in SITE_OPTIONS[position]:
            if parent_sequence[position - 1] != aa:
                choices.append((position, aa))
    for size in (1, 2):
        for combo in itertools.combinations(choices, size):
            label = "site_" + "+".join(f"{position}{aa}" for position, aa in combo)
            yield label, tuple(combo)


def motif_level_adjustments(parent_sequence: str) -> Iterable[tuple[str, tuple[tuple[int, str], ...]]]:
    del parent_sequence
    for size in (1, 2, 3):
        for combo in itertools.combinations(MOTIF_OPERATIONS, size):
            if size == 3 and all(label != "optional_F145Y" for label, _substitutions in combo):
                continue
            substitutions: dict[int, str] = {}
            labels: list[str] = []
            conflict = False
            for label, motif_substitutions in combo:
                labels.append(label)
                for position, aa in motif_substitutions:
                    if position in substitutions and substitutions[position] != aa:
                        conflict = True
                        break
                    substitutions[position] = aa
                if conflict:
                    break
            if conflict:
                continue
            yield "+".join(labels), tuple(sorted(substitutions.items()))


def load_frozen_parents(frozen_manifest: Path) -> list[dict[str, str]]:
    if not frozen_manifest.is_file():
        build_alphafold_qc_frozen_pool(output_dir=frozen_manifest.parent)
    rows = read_csv_rows(frozen_manifest)
    if len(rows) != 8:
        raise ValueError(f"frozen pool 应为 8 条，实际 {len(rows)} 条：{frozen_manifest}")
    for row in rows:
        sequence = compact_sequence(row.get("Sequence"))
        checks = sequence_checks(sequence)
        if not all(checks.values()):
            raise ValueError(f"frozen parent QC 未通过：{row.get('requested_id') or row.get('Seq_ID')} -> {checks}")
    return rows


def build_candidate_rows(
    parents: Sequence[dict[str, str]],
    wt_sequence: str,
    *,
    max_total: int = DEFAULT_MAX_TOTAL,
    max_mutations_vs_sfgfp: int = DEFAULT_MAX_MUTATIONS_VS_SFGFP,
) -> list[dict[str, object]]:
    if max_total > HARD_MAX_TOTAL:
        raise ValueError(f"max_total 不能超过硬上限 {HARD_MAX_TOTAL}，实际 {max_total}")

    rows: list[dict[str, object]] = []
    seen_sequences: set[str] = set()
    derivations = (site_level_adjustments, motif_level_adjustments)

    for parent in parents:
        parent_sequence = compact_sequence(parent.get("Sequence"))
        parent_id = str(parent.get("requested_id") or parent.get("frozen_id") or parent.get("Seq_ID"))
        for adjustment_factory in derivations:
            for adjustment_label, substitutions in adjustment_factory(parent_sequence):
                candidate_sequence = apply_substitutions(parent_sequence, substitutions)
                if candidate_sequence == parent_sequence or candidate_sequence in seen_sequences:
                    continue
                mutations_vs_sfgfp = mutation_tokens(wt_sequence, candidate_sequence)
                mutations_vs_parent = mutation_tokens(parent_sequence, candidate_sequence)
                num_mutations_vs_sfgfp = mutation_count(mutations_vs_sfgfp)
                if num_mutations_vs_sfgfp > max_mutations_vs_sfgfp:
                    continue
                checks = sequence_checks(candidate_sequence)
                if not all(checks.values()):
                    continue
                tags = axis_tags(candidate_sequence)
                seen_sequences.add(candidate_sequence)
                rows.append(
                    {
                        "candidate_id": f"round2_brightness_hillclimb_{len(rows) + 1:06d}",
                        "parent_id": parent_id,
                        "parent_seq_id": str(parent.get("Seq_ID") or ""),
                        "parent_source_group": str(parent.get("source_group") or ""),
                        "parent_role": str(parent.get("recommended_role") or ""),
                        "sequence": candidate_sequence,
                        "mutations_vs_sfgfp": mutations_vs_sfgfp,
                        "mutations_vs_parent": mutations_vs_parent,
                        "num_mutations_vs_sfgfp": num_mutations_vs_sfgfp,
                        "num_mutations_vs_parent": mutation_count(mutations_vs_parent),
                        "num_motif_adjustments_vs_parent": adjustment_label.count("+") + 1,
                        "motif_adjustments": adjustment_label,
                        "axis_tags": ";".join(tags) if tags else "none",
                        "candidate_layer": candidate_layer(tags),
                        **checks,
                        "notes": "round2 deterministic low-mutation panel; no H148S/V206K expansion",
                    }
                )
                if len(rows) >= max_total:
                    return rows
    return rows


def fasta_header(row: dict[str, object]) -> str:
    return (
        f"{row['candidate_id']} source=brightness_local_hillclimb_round2 "
        f"parent_id={row['parent_id']} parent_seq_id={row['parent_seq_id']} "
        f"candidate_layer={row['candidate_layer']} axis_tags={row['axis_tags']} "
        f"motif_adjustments={row['motif_adjustments']} mutations={row['mutations_vs_sfgfp']}"
    )


def write_summary(path: Path, rows: Sequence[dict[str, object]], parents: Sequence[dict[str, str]]) -> None:
    layer_counts = Counter(str(row["candidate_layer"]) for row in rows)
    parent_counts = Counter(str(row["parent_id"]) for row in rows)
    warning = ""
    if len(rows) < 300:
        warning = "\n- warning: 去重和 <=6 总突变约束后唯一候选少于 300，保留实际唯一候选数。\n"
    layer_lines = "\n".join(f"- {name}: {count}" for name, count in sorted(layer_counts.items()))
    parent_lines = "\n".join(f"- {name}: {count}" for name, count in sorted(parent_counts.items()))
    text = f"""# brightness local hill-climb round2

## Summary

- parent_count: {len(parents)}
- candidate_count: {len(rows)}
- max_total_mutations_vs_sfgfp: {DEFAULT_MAX_MUTATIONS_VS_SFGFP}
- active_sites: {sorted(SITE_OPTIONS)}
{warning}
## Candidate layers

{layer_lines}

## Parent contribution

{parent_lines}
"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def build_brightness_local_hillclimb_round2_panel(
    *,
    frozen_manifest: Path = DEFAULT_FROZEN_MANIFEST,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    max_total: int = DEFAULT_MAX_TOTAL,
    project_root: Path = PROJECT_ROOT,
) -> dict[str, object]:
    parents = load_frozen_parents(frozen_manifest)
    wt_sequence, wt_path = load_sfgfp_reference(project_root)
    rows = build_candidate_rows(parents, wt_sequence, max_total=max_total)
    if not rows:
        raise RuntimeError("round2 未生成任何候选，请检查 frozen parent 和 motif 配置。")

    output_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = output_dir / "brightness_local_hillclimb_round2_candidates.fa"
    manifest_path = output_dir / "brightness_local_hillclimb_round2_manifest.csv"
    summary_path = output_dir / "brightness_local_hillclimb_round2_summary.md"

    write_fasta_records(fasta_path, [(fasta_header(row), str(row["sequence"])) for row in rows])
    write_csv_rows(manifest_path, MANIFEST_FIELDS, rows)
    write_summary(summary_path, rows, parents)

    return {
        "candidate_count": len(rows),
        "parent_count": len(parents),
        "fasta": str(fasta_path),
        "manifest": str(manifest_path),
        "summary": str(summary_path),
        "wt_reference": str(wt_path),
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen-manifest", type=Path, default=DEFAULT_FROZEN_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--max-total", type=int, default=DEFAULT_MAX_TOTAL)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = build_brightness_local_hillclimb_round2_panel(
        frozen_manifest=args.frozen_manifest,
        output_dir=args.output_dir,
        max_total=args.max_total,
    )
    print(summary)


if __name__ == "__main__":
    main()
