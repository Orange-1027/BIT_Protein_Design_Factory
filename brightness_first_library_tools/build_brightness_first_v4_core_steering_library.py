#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""构建 brightness-first v4 targeted core steering 小库。

v4 只生成可追溯候选，不在脚本内运行 LightGBM、SaProt 或 AlphaFold。
所有输出固定写入新的 v4 目录，避免覆盖 v2/v3 和主线结果。
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import random
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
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


DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v4"
DEFAULT_V2_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
DEFAULT_V3_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3"
DEFAULT_BASIC_TUTORIAL_DIR = PROJECT_ROOT / "basic_tutorial"
SEED_V2_ID = "brightness_first_v2_000715"
DEFAULT_TOTAL_LIBRARY_CAP = 500

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
PROTECTED_POSITIONS_238 = {1, 65, 66, 67} | set(range(238 - len(SFGFP_TAIL_MOTIF) + 1, 239))
TYG_POSITIONS_238 = {65, 66, 67}

CORE_POSITIONS_238 = (39, 73, 128, 145, 148, 149, 158, 175, 206)
RISKY_CORE_TARGETS_238 = {145: "Y", 148: "S", 206: "K"}
REQUIRED_SFGFP_BACKGROUND_238 = {73: "Q", 128: "S"}
SFGFP_AUXILIARY_OPTIONS_238 = {
    39: ("I", "T"),
    149: ("K",),
    158: ("R", "Q", "K"),
    175: ("G", "T"),
}

# v4 companion repair 的临时外围位点列表：优先选择 v2 companion 扫描中反复出现、
# 且避开发色团、核心高亮位点和 C 端硬保护尾部的位置。后续若接入 SASA/loop
# annotation，可替换为结构标注驱动的列表。
CONSERVATIVE_PERIPHERAL_REPAIR_POSITIONS_238 = (
    7,
    12,
    16,
    23,
    30,
    33,
    35,
    80,
    99,
    101,
    105,
    153,
    163,
    171,
    178,
    180,
    191,
    207,
    211,
    213,
    218,
    223,
    232,
)

MANIFEST_FIELDS = [
    "candidate_id",
    "library_group",
    "parent_id",
    "parent_source",
    "parent_sequence",
    "candidate_sequence",
    "sequence_length",
    "mutations_vs_sfgfp",
    "mutations_vs_parent",
    "num_mutations_vs_sfgfp",
    "num_mutations_vs_parent",
    "injected_core_mutations",
    "preserved_core_mutations",
    "auxiliary_mutations",
    "forbidden_mutation_violation",
    "tyg_intact",
    "starts_with_m",
    "standard_238_ok",
    "notes",
]

OUTPUT_FILES = [
    "brightness_first_v4_all_candidates.fa",
    "brightness_first_v4_all_candidates.csv",
    "brightness_first_v4_manifest.csv",
    "brightness_first_v4_generation_summary.json",
    "README_v4_core_steering.md",
]


@dataclass(frozen=True)
class ParentRecord:
    """进入 v4 小库的标准化 parent。"""

    parent_id: str
    parent_source: str
    sequence: str
    score_hint: float | None = None
    notes: str = ""


@dataclass(frozen=True)
class CandidateDraft:
    """策略分支生成的候选草稿，稍后统一 QC、去重和编号。"""

    library_group: str
    id_prefix: str
    parent: ParentRecord
    sequence: str
    injected_positions: tuple[int, ...]
    auxiliary_positions: tuple[int, ...] = ()
    notes: str = ""


def compact_sequence(sequence: str) -> str:
    """统一去掉空白并转成大写序列。"""

    return re.sub(r"\s+", "", sequence or "").upper()


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    """读取 UTF-8/UTF-8-SIG CSV；缺失时返回空列表。"""

    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def normalize_parent_sequence(sequence: str, wt_seq: str) -> tuple[str | None, str]:
    """把输入 parent 投影到 238 aa sfGFP 坐标；失败时返回原因。"""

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
    """返回候选违反 238 aa 硬约束的原因。"""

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
    return errors


def is_standard_238(sequence: str) -> bool:
    return not sequence_errors(sequence)


def mutation_tokens(reference_sequence: str, candidate_sequence: str) -> str:
    """生成 A12V 风格突变列表；无突变时返回 WT。"""

    tokens = [
        f"{ref}{position}{cand}"
        for position, (ref, cand) in enumerate(zip(reference_sequence, candidate_sequence), start=1)
        if ref != cand
    ]
    return ":".join(tokens) if tokens else "WT"


def mutation_count(mutations: str) -> int:
    if not mutations or mutations == "WT":
        return 0
    return len([token for token in mutations.split(":") if token])


def parse_mutations(mutations: str) -> dict[int, tuple[str, str]]:
    parsed: dict[int, tuple[str, str]] = {}
    if not mutations or mutations == "WT":
        return parsed
    for token in mutations.split(":"):
        match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", token)
        if match:
            old, pos_text, new = match.groups()
            parsed[int(pos_text)] = (old, new)
    return parsed


def apply_substitutions(parent_sequence: str, substitutions: dict[int, str]) -> str:
    """按 1-based 238 aa 坐标应用替换，并强制恢复硬保护位点。"""

    chars = list(compact_sequence(parent_sequence))
    if len(chars) != 238:
        raise ValueError(f"parent length must be 238, got {len(chars)}")
    for pos, aa in substitutions.items():
        if not 1 <= int(pos) <= 238:
            raise ValueError(f"position out of range: {pos}")
        if pos in PROTECTED_POSITIONS_238:
            continue
        if aa not in STANDARD_AA:
            raise ValueError(f"{pos}: 非标准氨基酸 {aa}")
        chars[pos - 1] = aa
    chars[0] = "M"
    chars[64:67] = list("TYG")
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)
    return "".join(chars)


def substitution_tokens_for_positions(
    reference_sequence: str,
    candidate_sequence: str,
    positions: Iterable[int],
) -> list[str]:
    tokens: list[str] = []
    for pos in sorted(set(int(item) for item in positions)):
        old = reference_sequence[pos - 1]
        new = candidate_sequence[pos - 1]
        if old != new:
            tokens.append(f"{old}{pos}{new}")
    return tokens


def _row_candidate_id(row: dict[str, str]) -> str:
    return row.get("candidate_id") or row.get("Seq_ID") or row.get("Sequence ID") or row.get("id") or ""


def _row_sequence(row: dict[str, str]) -> str:
    for key in ("candidate_sequence", "sequence", "Sequence", "parent_sequence", "standardized_sequence"):
        if row.get(key):
            return str(row[key])
    return ""


def _row_score(row: dict[str, str]) -> float | None:
    for key in ("brightness_pred", "predicted_brightness", "brightness_score", "PredictedBrightness"):
        value = row.get(key)
        if value in (None, ""):
            continue
        try:
            return float(value)
        except ValueError:
            continue
    return None


def locate_mainline_000715_parent(wt_seq: str, skipped: list[dict[str, str]]) -> ParentRecord:
    """从 v2 metadata 追溯 000715 parent，失败时降级为 v3 parent seed 或 000715 本身。"""

    v2_metadata = DEFAULT_V2_DIR / "brightness_first_mutation_library_metadata.csv"
    for row in read_csv_rows(v2_metadata):
        if _row_candidate_id(row) != SEED_V2_ID:
            continue
        parent_sequence, reason = normalize_parent_sequence(row.get("parent_sequence", ""), wt_seq)
        if parent_sequence is None:
            skipped.append(
                {
                    "parent_id": row.get("parent_id", SEED_V2_ID),
                    "source": str(v2_metadata),
                    "reason": reason,
                }
            )
            break
        return ParentRecord(
            parent_id=row.get("parent_id") or "archive_std_sfgfp_238_0500",
            parent_source=f"v2_metadata:{v2_metadata}",
            sequence=parent_sequence,
            notes=f"从 {SEED_V2_ID} metadata 追溯 parent",
        )

    v3_metadata = DEFAULT_V3_DIR / "mainline_rescue_v3_metadata.csv"
    for row in read_csv_rows(v3_metadata):
        if row.get("candidate_id") != "mainline_rescue_v3_parent_seed":
            continue
        sequence, reason = normalize_parent_sequence(row.get("sequence", ""), wt_seq)
        if sequence is None:
            skipped.append({"parent_id": "mainline_rescue_v3_parent_seed", "source": str(v3_metadata), "reason": reason})
            break
        return ParentRecord(
            parent_id=row.get("parent_id") or "mainline_rescue_v3_parent_seed",
            parent_source=f"v3_metadata:{v3_metadata}",
            sequence=sequence,
            notes="v2 parent 缺失时降级使用 v3 parent seed",
        )

    for row in read_csv_rows(v3_metadata):
        if row.get("candidate_id") != "mainline_rescue_v3_000715_seed":
            continue
        sequence, reason = normalize_parent_sequence(row.get("sequence", ""), wt_seq)
        if sequence is None:
            skipped.append({"parent_id": "mainline_rescue_v3_000715_seed", "source": str(v3_metadata), "reason": reason})
            break
        return ParentRecord(
            parent_id="mainline_rescue_v3_000715_seed",
            parent_source=f"v3_metadata:{v3_metadata}",
            sequence=sequence,
            notes="未找到原始 parent，降级使用 000715 seed 本身",
        )

    skipped.append({"parent_id": SEED_V2_ID, "source": str(v2_metadata), "reason": "mainline_parent_not_found"})
    return ParentRecord(
        parent_id="sfGFP_fallback_for_mainline_000715",
        parent_source="fallback:official_sfgfp",
        sequence=wt_seq,
        notes="未找到 000715 parent，降级使用官方 sfGFP",
    )


def collect_companion_parents(wt_seq: str, skipped: list[dict[str, str]], *, limit: int = 3) -> list[ParentRecord]:
    """自动搜索现有 companion 高亮 parent，优先复用 v2 已标准化 parent。"""

    candidates: list[ParentRecord] = []
    seen_sequences: set[str] = set()

    def add_parent(parent_id: str, source: str, sequence: str, score: float | None, notes: str) -> None:
        normalized, reason = normalize_parent_sequence(sequence, wt_seq)
        if normalized is None:
            skipped.append({"parent_id": parent_id, "source": source, "reason": reason})
            return
        if normalized in seen_sequences:
            return
        seen_sequences.add(normalized)
        candidates.append(
            ParentRecord(
                parent_id=parent_id,
                parent_source=source,
                sequence=normalized,
                score_hint=score,
                notes=notes,
            )
        )

    # v2 metadata 中的 parent_sequence 已经被标准化过，且能保留外部 Parter Design 来源。
    v2_lgb = DEFAULT_V2_DIR / "brightness_first_lgb_scores.csv"
    for row in read_csv_rows(v2_lgb):
        if row.get("parent_type") != "companion_highbright":
            continue
        if not row.get("parent_sequence"):
            continue
        add_parent(
            parent_id=row.get("parent_id") or _row_candidate_id(row) or f"companion_v2_{len(candidates) + 1:03d}",
            source=f"v2_lgb_parent:{v2_lgb}",
            sequence=row.get("parent_sequence", ""),
            score=_row_score(row),
            notes="来自 v2 companion 高亮 parent 或其已评分派生序列",
        )

    v2_metadata = DEFAULT_V2_DIR / "brightness_first_mutation_library_metadata.csv"
    for row in read_csv_rows(v2_metadata):
        if row.get("parent_type") != "companion_highbright":
            continue
        add_parent(
            parent_id=row.get("parent_id") or f"companion_v2_meta_{len(candidates) + 1:03d}",
            source=f"v2_metadata_parent:{v2_metadata}",
            sequence=row.get("parent_sequence", ""),
            score=None,
            notes="来自 v2 metadata 的 companion parent_sequence",
        )

    # Basic Tutorial 输出作为降级来源：若带 predicted_brightness 则按分数排序，否则按文件顺序。
    for path in (
        DEFAULT_BASIC_TUTORIAL_DIR / "ranked_sfGFP_candidates.csv",
        DEFAULT_BASIC_TUTORIAL_DIR / "my_top_brightness_candidates.csv",
        DEFAULT_BASIC_TUTORIAL_DIR / "ranked_avGFP_candidates.csv",
    ):
        for index, row in enumerate(read_csv_rows(path), start=1):
            add_parent(
                parent_id=_row_candidate_id(row) or f"basic_tutorial_{path.stem}_{index:03d}",
                source=f"basic_tutorial:{path}",
                sequence=_row_sequence(row),
                score=_row_score(row),
                notes="companion 高亮 parent 缺失时的 Basic Tutorial 降级来源",
            )

    def sort_key(parent: ParentRecord) -> tuple[float, str]:
        score = parent.score_hint if parent.score_hint is not None else -1.0
        return (-score, parent.parent_id)

    def unique_parent_ids(parents: Sequence[ParentRecord]) -> list[ParentRecord]:
        selected: list[ParentRecord] = []
        seen_parent_ids: set[str] = set()
        for parent in sorted(parents, key=sort_key):
            if parent.parent_id in seen_parent_ids:
                continue
            seen_parent_ids.add(parent.parent_id)
            selected.append(parent)
            if len(selected) >= limit:
                return selected
        return selected

    preferred = [
        parent
        for parent in candidates
        if parent.parent_source.startswith(("v2_metadata_parent:", "v2_lgb_parent:"))
    ]
    if len(preferred) >= limit:
        unique_preferred = unique_parent_ids(preferred)
        if len(unique_preferred) >= limit:
            return unique_preferred[:limit]
        return sorted(preferred, key=sort_key)[:limit]

    unique_candidates = unique_parent_ids(candidates)
    if len(unique_candidates) >= limit:
        return unique_candidates[:limit]
    return sorted(candidates, key=sort_key)[:limit]


def iter_sfgfp_core_drafts(wt_seq: str, *, max_records: int) -> Iterable[CandidateDraft]:
    """生成 sfGFP core-high-bright v4 候选。"""

    parent = ParentRecord(
        parent_id="sfGFP",
        parent_source="official_sfgfp_reference",
        sequence=wt_seq,
        notes="官方 sfGFP 238 aa parent",
    )
    risky_items = sorted(RISKY_CORE_TARGETS_238.items())
    auxiliary_items = [(pos, aa) for pos, aas in sorted(SFGFP_AUXILIARY_OPTIONS_238.items()) for aa in aas]
    emitted = 0
    seen_keys: set[tuple[tuple[int, str], ...]] = set()

    for risky_size in range(1, len(risky_items) + 1):
        for risky_subset in itertools.combinations(risky_items, risky_size):
            max_aux_size = 6 - len(REQUIRED_SFGFP_BACKGROUND_238) - risky_size
            for aux_size in range(0, max_aux_size + 1):
                for aux_subset in itertools.combinations(auxiliary_items, aux_size):
                    positions = [pos for pos, _aa in aux_subset]
                    if len(positions) != len(set(positions)):
                        continue
                    substitutions = dict(REQUIRED_SFGFP_BACKGROUND_238)
                    substitutions.update(dict(risky_subset))
                    substitutions.update(dict(aux_subset))
                    clean = {
                        pos: aa
                        for pos, aa in substitutions.items()
                        if wt_seq[pos - 1] != aa and pos not in PROTECTED_POSITIONS_238
                    }
                    if not (3 <= len(clean) <= 6):
                        continue
                    key = tuple(sorted(clean.items()))
                    if key in seen_keys:
                        continue
                    seen_keys.add(key)
                    sequence = apply_substitutions(wt_seq, clean)
                    yield CandidateDraft(
                        library_group="sfGFP_core_high_bright_v4",
                        id_prefix="sfcore_v4",
                        parent=parent,
                        sequence=sequence,
                        injected_positions=tuple(pos for pos, _aa in risky_subset),
                        auxiliary_positions=tuple(pos for pos, _aa in aux_subset),
                        notes="R73Q/I128S 背景 + risky core 定向枚举",
                    )
                    emitted += 1
                    if emitted >= max_records:
                        return


def iter_mainline_core_extension_drafts(
    parent: ParentRecord,
    *,
    max_records: int,
) -> Iterable[CandidateDraft]:
    """在 000715 稳定 parent 上注入 I128S 和 145Y/148S/206K。"""

    core_items = sorted(RISKY_CORE_TARGETS_238.items())
    emitted = 0
    seen_keys: set[tuple[tuple[int, str], ...]] = set()
    for size in range(1, len(core_items) + 1):
        for subset in itertools.combinations(core_items, size):
            substitutions = {128: "S"}
            substitutions.update(dict(subset))
            clean = {
                pos: aa
                for pos, aa in substitutions.items()
                if parent.sequence[pos - 1] != aa and pos not in PROTECTED_POSITIONS_238
            }
            if len(clean) > 4:
                continue
            key = tuple(sorted(clean.items()))
            if key in seen_keys:
                continue
            seen_keys.add(key)
            sequence = apply_substitutions(parent.sequence, clean)
            yield CandidateDraft(
                library_group="mainline_000715_core_extension_v4",
                id_prefix="main715_coreext_v4",
                parent=parent,
                sequence=sequence,
                injected_positions=tuple(pos for pos, _aa in subset),
                notes="000715 稳定 parent + I128S + 高亮核心扩展",
            )
            emitted += 1
            if emitted >= max_records:
                return


def _repairable_positions(parent_sequence: str, wt_seq: str) -> list[int]:
    locked = set(CORE_POSITIONS_238) | TYG_POSITIONS_238 | PROTECTED_POSITIONS_238
    positions = []
    for pos in CONSERVATIVE_PERIPHERAL_REPAIR_POSITIONS_238:
        if pos in locked:
            continue
        if parent_sequence[pos - 1] != wt_seq[pos - 1]:
            positions.append(pos)
    return positions


def iter_companion_repair_drafts(
    parents: Sequence[ParentRecord],
    wt_seq: str,
    *,
    max_records: int,
    random_seed: int,
) -> Iterable[CandidateDraft]:
    """锁住 companion 高亮核心，只做外围/loop/surface 小步回退修复。"""

    rng = random.Random(random_seed)
    emitted = 0
    for parent in parents:
        yield CandidateDraft(
            library_group="companion_high_bright_repair_v4",
            id_prefix="companion_repair_v4",
            parent=parent,
            sequence=apply_substitutions(parent.sequence, {}),
            injected_positions=(),
            notes="companion parent passthrough，高亮核心全部保留",
        )
        emitted += 1
        if emitted >= max_records:
            return

        positions = _repairable_positions(parent.sequence, wt_seq)
        # 固定优先级后再用 seed 做轻微稳定打散，避免总是只覆盖同一批 N 端位点。
        ordered_positions = sorted(positions, key=lambda pos: (pos not in {30, 80, 99, 105, 153, 163, 171, 191, 232}, pos))
        tail = ordered_positions[9:]
        rng.shuffle(tail)
        ordered_positions = ordered_positions[:9] + tail
        max_positions = min(len(ordered_positions), 14)
        ordered_positions = ordered_positions[:max_positions]

        for size in range(1, min(3, len(ordered_positions)) + 1):
            for subset in itertools.combinations(ordered_positions, size):
                substitutions = {pos: wt_seq[pos - 1] for pos in subset}
                sequence = apply_substitutions(parent.sequence, substitutions)
                yield CandidateDraft(
                    library_group="companion_high_bright_repair_v4",
                    id_prefix="companion_repair_v4",
                    parent=parent,
                    sequence=sequence,
                    injected_positions=(),
                    auxiliary_positions=tuple(subset),
                    notes=f"外围修复回退 {mutation_tokens(parent.sequence, sequence)}",
                )
                emitted += 1
                if emitted >= max_records:
                    return


def forbidden_violations(
    draft: CandidateDraft,
    wt_seq: str,
) -> list[str]:
    """检查 v4 禁止条件，返回可写入 manifest 的违规列表。"""

    sequence = draft.sequence
    violations: list[str] = []
    violations.extend(sequence_errors(sequence))

    if sequence[64:67] != "TYG":
        violations.append("TYG_65_67_modified")

    for pos in (145, 148, 206):
        if sequence[pos - 1] in {"D", "E"}:
            violations.append(f"acidic_core_{pos}{sequence[pos - 1]}")

    if draft.library_group == "sfGFP_core_high_bright_v4":
        for pos, aa in REQUIRED_SFGFP_BACKGROUND_238.items():
            if sequence[pos - 1] != aa:
                violations.append(f"missing_required_background_{wt_seq[pos - 1]}{pos}{aa}")
        if not any(sequence[pos - 1] == aa for pos, aa in RISKY_CORE_TARGETS_238.items()):
            violations.append("missing_risky_core")

    if draft.library_group == "mainline_000715_core_extension_v4":
        if sequence[127] != "S":
            violations.append("missing_I128S")
        if not any(sequence[pos - 1] == aa for pos, aa in RISKY_CORE_TARGETS_238.items()):
            violations.append("missing_core_extension")
        if mutation_count(mutation_tokens(draft.parent.sequence, sequence)) > 4:
            violations.append("too_many_new_mutations_vs_parent")

    if draft.library_group == "companion_high_bright_repair_v4":
        for pos in CORE_POSITIONS_238:
            if sequence[pos - 1] != draft.parent.sequence[pos - 1]:
                violations.append(f"companion_core_reverted_{pos}")
        if mutation_count(mutation_tokens(draft.parent.sequence, sequence)) > 3:
            violations.append("too_many_repairs_vs_companion_parent")

    return sorted(set(violations))


def draft_to_manifest_row(
    draft: CandidateDraft,
    candidate_id: str,
    wt_seq: str,
) -> dict[str, object]:
    mutations_vs_sfgfp = mutation_tokens(wt_seq, draft.sequence)
    mutations_vs_parent = mutation_tokens(draft.parent.sequence, draft.sequence)
    injected_core = substitution_tokens_for_positions(draft.parent.sequence, draft.sequence, draft.injected_positions)
    preserved_core = [
        f"{draft.parent.sequence[pos - 1]}{pos}"
        for pos in CORE_POSITIONS_238
        if draft.sequence[pos - 1] == draft.parent.sequence[pos - 1]
    ]
    auxiliary = substitution_tokens_for_positions(draft.parent.sequence, draft.sequence, draft.auxiliary_positions)
    violations = forbidden_violations(draft, wt_seq)
    return {
        "candidate_id": candidate_id,
        "library_group": draft.library_group,
        "parent_id": draft.parent.parent_id,
        "parent_source": draft.parent.parent_source,
        "parent_sequence": draft.parent.sequence,
        "candidate_sequence": draft.sequence,
        "sequence_length": len(draft.sequence),
        "mutations_vs_sfgfp": mutations_vs_sfgfp,
        "mutations_vs_parent": mutations_vs_parent,
        "num_mutations_vs_sfgfp": mutation_count(mutations_vs_sfgfp),
        "num_mutations_vs_parent": mutation_count(mutations_vs_parent),
        "injected_core_mutations": ":".join(injected_core) if injected_core else "none",
        "preserved_core_mutations": ":".join(preserved_core) if preserved_core else "none",
        "auxiliary_mutations": ":".join(auxiliary) if auxiliary else "none",
        "forbidden_mutation_violation": ";".join(violations),
        "tyg_intact": draft.sequence[64:67] == "TYG",
        "starts_with_m": draft.sequence.startswith("M"),
        "standard_238_ok": is_standard_238(draft.sequence),
        "notes": "; ".join(item for item in (draft.notes, draft.parent.notes) if item),
    }


def build_records(
    *,
    wt_seq: str,
    max_sfgfp_core: int,
    max_mainline_coreext: int,
    max_companion_repair: int,
    include_sfgfp_core: bool,
    include_mainline_coreext: bool,
    include_companion_repair: bool,
    random_seed: int,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    """生成三类小库并统一 QC/去重。"""

    skipped_parents: list[dict[str, str]] = []
    drafts: list[CandidateDraft] = []
    mainline_parent: ParentRecord | None = None
    companion_parents: list[ParentRecord] = []

    if include_sfgfp_core:
        drafts.extend(iter_sfgfp_core_drafts(wt_seq, max_records=max_sfgfp_core))

    if include_mainline_coreext:
        mainline_parent = locate_mainline_000715_parent(wt_seq, skipped_parents)
        drafts.extend(iter_mainline_core_extension_drafts(mainline_parent, max_records=max_mainline_coreext))

    if include_companion_repair:
        companion_parents = collect_companion_parents(wt_seq, skipped_parents, limit=3)
        if companion_parents:
            companion_limit = min(max_companion_repair, max(0, DEFAULT_TOTAL_LIBRARY_CAP - len(drafts)))
            drafts.extend(
                iter_companion_repair_drafts(
                    companion_parents,
                    wt_seq,
                    max_records=companion_limit,
                    random_seed=random_seed,
                )
            )
        else:
            skipped_parents.append(
                {
                    "parent_id": "companion_high_bright_repair_v4",
                    "source": "auto_search",
                    "reason": "no_companion_parent_found",
                }
            )

    records: list[dict[str, object]] = []
    sequence_to_id: dict[str, str] = {}
    id_counters: Counter[str] = Counter()
    duplicates: list[dict[str, str]] = []

    for draft in drafts:
        if draft.sequence in sequence_to_id:
            duplicates.append(
                {
                    "duplicate_of": sequence_to_id[draft.sequence],
                    "library_group": draft.library_group,
                    "parent_id": draft.parent.parent_id,
                }
            )
            continue
        id_counters[draft.id_prefix] += 1
        candidate_id = f"{draft.id_prefix}_{id_counters[draft.id_prefix]:06d}"
        row = draft_to_manifest_row(draft, candidate_id, wt_seq)
        sequence_to_id[draft.sequence] = candidate_id
        records.append(row)

    group_counts = Counter(str(row["library_group"]) for row in records)
    violation_counts = Counter(
        str(row["library_group"])
        for row in records
        if str(row.get("forbidden_mutation_violation") or "")
    )
    summary = {
        "random_seed": random_seed,
        "raw_draft_count": len(drafts),
        "deduped_candidate_count": len(records),
        "duplicate_dropped_count": len(duplicates),
        "group_counts": dict(group_counts),
        "forbidden_violation_counts": dict(violation_counts),
        "all_tyg_intact": all(bool(row["tyg_intact"]) for row in records),
        "all_start_with_m": all(bool(row["starts_with_m"]) for row in records),
        "all_standard_238": all(bool(row["standard_238_ok"]) for row in records),
        "all_candidate_ids_unique": len({row["candidate_id"] for row in records}) == len(records),
        "all_sequences_unique": len({row["candidate_sequence"] for row in records}) == len(records),
        "mainline_parent": mainline_parent.__dict__ if mainline_parent else None,
        "companion_parent_count": len(companion_parents),
        "companion_parents": [parent.__dict__ for parent in companion_parents],
        "skipped_parents": skipped_parents,
        "duplicates": duplicates[:50],
    }
    return records, summary


def assert_can_write(output_dir: Path, *, force: bool) -> None:
    """只有显式 --force 时才允许覆盖 v4 输出目录中的同名文件。"""

    existing = [output_dir / name for name in OUTPUT_FILES if (output_dir / name).exists()]
    if existing and not force:
        joined = "\n".join(str(path) for path in existing)
        raise FileExistsError(f"v4 输出文件已存在；如需覆盖请加 --force：\n{joined}")


def write_csv(path: Path, rows: Sequence[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(records: Sequence[dict[str, object]], summary: dict[str, object], output_dir: Path) -> dict[str, str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = output_dir / "brightness_first_v4_all_candidates.fa"
    all_csv_path = output_dir / "brightness_first_v4_all_candidates.csv"
    manifest_path = output_dir / "brightness_first_v4_manifest.csv"
    summary_path = output_dir / "brightness_first_v4_generation_summary.json"
    readme_path = output_dir / "README_v4_core_steering.md"

    fasta_records = [
        (
            (
                f"{row['candidate_id']} group={row['library_group']} "
                f"parent={row['parent_id']} mutations={row['mutations_vs_sfgfp']}"
            ),
            str(row["candidate_sequence"]),
        )
        for row in records
    ]
    write_fasta_records(fasta_path, fasta_records)
    write_csv(all_csv_path, records)
    write_csv(manifest_path, records)
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    readme_path.write_text(build_readme(records, summary, output_dir), encoding="utf-8")
    return {
        "fasta": str(fasta_path),
        "all_candidates_csv": str(all_csv_path),
        "manifest_csv": str(manifest_path),
        "summary_json": str(summary_path),
        "readme": str(readme_path),
    }


def _example_lines(records: Sequence[dict[str, object]], group: str, limit: int = 3) -> list[str]:
    lines = []
    for row in [item for item in records if item["library_group"] == group][:limit]:
        lines.append(f"- {row['candidate_id']}: {row['mutations_vs_sfgfp']}")
    return lines or ["- 未生成"]


def build_readme(records: Sequence[dict[str, object]], summary: dict[str, object], output_dir: Path) -> str:
    """生成 v4 README，包含后续评分入口但不实际运行重模型。"""

    counts = summary.get("group_counts", {})
    lines = [
        "# brightness-first v4 core steering library",
        "",
        "## 生成目标",
        "",
        "v4 小库用于系统探索 sfGFP 145Y / 148S / 206K 高亮核心，同时保留 R73Q / I128S 背景，并为 companion 高亮 parent 生成外围稳定性修复候选。",
        "",
        "## 输出文件",
        "",
        "- `brightness_first_v4_all_candidates.fa`：所有去重后候选 FASTA。",
        "- `brightness_first_v4_all_candidates.csv`：候选序列与 lineage 元数据。",
        "- `brightness_first_v4_manifest.csv`：与 all_candidates 同步的可追溯 manifest。",
        "- `brightness_first_v4_generation_summary.json`：生成统计、QC 和降级记录。",
        "",
        "## 小库数量",
        "",
        f"- sfGFP_core_high_bright_v4: {counts.get('sfGFP_core_high_bright_v4', 0)}",
        f"- mainline_000715_core_extension_v4: {counts.get('mainline_000715_core_extension_v4', 0)}",
        f"- companion_high_bright_repair_v4: {counts.get('companion_high_bright_repair_v4', 0)}",
        f"- 总候选数: {summary.get('deduped_candidate_count', 0)}",
        "",
        "## 代表候选",
        "",
        "### sfGFP core-high-bright",
        *_example_lines(records, "sfGFP_core_high_bright_v4"),
        "",
        "### mainline 000715 core-extension",
        *_example_lines(records, "mainline_000715_core_extension_v4"),
        "",
        "### companion high-bright repair",
        *_example_lines(records, "companion_high_bright_repair_v4"),
        "",
        "## 后续评分命令",
        "",
        "1. LightGBM 亮度评分：",
        "",
        "```powershell",
        "python brightness_first_library_tools/score_brightness_first_library.py `",
        f"  --input-fasta {output_dir / 'brightness_first_v4_all_candidates.fa'} `",
        f"  --metadata-csv {output_dir / 'brightness_first_v4_manifest.csv'} `",
        f"  --output-dir {output_dir} `",
        "  --output-prefix brightness_first_v4 `",
        f"  --output-csv {output_dir / 'brightness_lgb_scores.csv'} `",
        f"  --prefiltered-fasta {output_dir / 'brightness_first_v4_prefiltered_238aa.fa'} `",
        f"  --summary-txt {output_dir / 'brightness_first_v4_lgb_summary.txt'}",
        "```",
        "",
        "2. SaProt PLL scoring：",
        "",
        "```powershell",
        "python brightness_first_library_tools/run_brightness_first_saprot.py `",
        f"  --input-fasta {output_dir / 'brightness_first_v4_prefiltered_238aa.fa'} `",
        f"  --output-dir {output_dir / 'saprot_outputs'} `",
        f"  --command-txt {output_dir / 'saprot_command.txt'}",
        "```",
        "",
        "3. 合并 brightness_score 和 saprot_pll，并做 Pareto-front 多目标筛选：",
        "",
        "```powershell",
        "python brightness_first_library_tools/select_brightness_first_v4_pareto.py `",
        f"  --candidate-csv {output_dir / 'brightness_first_v4_all_candidates.csv'} `",
        f"  --brightness-csv {output_dir / 'brightness_lgb_scores.csv'} `",
        f"  --saprot-csv {output_dir / 'saprot_outputs' / 'saprot_scores.csv'} `",
        f"  --output-csv {output_dir / 'brightness_first_v4_pareto_ranked.csv'} `",
        f"  --top10-fasta {output_dir / 'brightness_first_v4_top10_for_alphafold.fa'}",
        "```",
        "",
        "4. 从 Pareto ranked 表中选 Top 10 做 AlphaFold pack，最终结合 v2/v3 benchmark 对照选 6 条提交候选。",
        "",
        "## QC 摘要",
        "",
        f"- TYG 全部 intact: {summary.get('all_tyg_intact')}",
        f"- 全部以 M 开头: {summary.get('all_start_with_m')}",
        f"- 全部 238 aa 标准化通过: {summary.get('all_standard_238')}",
        f"- candidate_id 唯一: {summary.get('all_candidate_ids_unique')}",
        f"- 序列唯一: {summary.get('all_sequences_unique')}",
        f"- forbidden mutation violation 分组计数: {summary.get('forbidden_violation_counts', {})}",
        "",
        "## 降级与跳过记录",
        "",
    ]
    skipped = summary.get("skipped_parents") or []
    if skipped:
        for item in skipped:
            lines.append(f"- {item}")
    else:
        lines.append("- 无")
    return "\n".join(lines) + "\n"


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="构建 brightness-first v4 targeted core steering 238 aa 小库。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="v4 输出目录")
    parser.add_argument("--max-sfgfp-core", type=positive_int, default=300, help="sfGFP core-high-bright 最大候选数")
    parser.add_argument("--max-mainline-coreext", type=positive_int, default=100, help="mainline 000715 core-extension 最大候选数")
    parser.add_argument("--max-companion-repair", type=positive_int, default=300, help="companion repair 最大候选数")
    parser.add_argument("--random-seed", type=int, default=2026, help="确定性排序和 companion repair 轻微打散 seed")
    parser.add_argument("--dry-run", action="store_true", help="只生成统计并打印，不写输出文件")
    parser.add_argument("--force", action="store_true", help="允许覆盖 v4 输出目录中的同名文件")
    parser.add_argument(
        "--include-companion-repair",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="是否生成 companion high-bright repair 分支",
    )
    parser.add_argument(
        "--include-mainline-coreext",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="是否生成 mainline 000715 core-extension 分支",
    )
    parser.add_argument(
        "--include-sfgfp-core",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="是否生成 sfGFP core-high-bright 分支",
    )
    return parser.parse_args()


def print_summary(records: Sequence[dict[str, object]], summary: dict[str, object], output_paths: dict[str, str] | None) -> None:
    group_counts = summary.get("group_counts", {})
    print("brightness-first v4 targeted core steering 小库生成完成")
    print(f"sfGFP_core_high_bright_v4 = {group_counts.get('sfGFP_core_high_bright_v4', 0)}")
    print(f"mainline_000715_core_extension_v4 = {group_counts.get('mainline_000715_core_extension_v4', 0)}")
    print(f"companion_high_bright_repair_v4 = {group_counts.get('companion_high_bright_repair_v4', 0)}")
    print(f"总候选数 = {len(records)}")
    print(f"去重后候选数 = {summary.get('deduped_candidate_count')}")
    print(f"TYG 是否全部 intact = {summary.get('all_tyg_intact')}")
    print(f"238 aa 是否全部通过 = {summary.get('all_standard_238')}")
    print(f"是否存在 forbidden mutation violation = {bool(summary.get('forbidden_violation_counts'))}")
    if output_paths:
        for label, path in output_paths.items():
            print(f"{label} = {path}")
    else:
        print("dry-run 模式：未写出文件")


def main() -> int:
    args = parse_args()
    random.seed(args.random_seed)
    wt_seq, wt_source = load_sfgfp_reference(PROJECT_ROOT)
    records, summary = build_records(
        wt_seq=wt_seq,
        max_sfgfp_core=args.max_sfgfp_core,
        max_mainline_coreext=args.max_mainline_coreext,
        max_companion_repair=args.max_companion_repair,
        include_sfgfp_core=args.include_sfgfp_core,
        include_mainline_coreext=args.include_mainline_coreext,
        include_companion_repair=args.include_companion_repair,
        random_seed=args.random_seed,
    )
    summary["sfgfp_reference_source"] = str(wt_source)
    summary["output_dir"] = str(args.output_dir)

    if not records:
        raise ValueError("v4 小库为空，请检查输入 parent 和 include 参数。")
    if summary.get("forbidden_violation_counts"):
        raise AssertionError(f"存在 forbidden mutation violation：{summary['forbidden_violation_counts']}")

    output_paths: dict[str, str] | None = None
    if not args.dry_run:
        assert_can_write(args.output_dir, force=args.force)
        output_paths = write_outputs(records, summary, args.output_dir)
    print_summary(records, summary, output_paths)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
