#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""构建 parent-aware 的 brightness-first sfGFP 238 aa 突变库。

v2 版本把第一轮“所有 parent 共用同一套亮度突变”的逻辑拆成三类策略：

* 官方 sfGFP parent：围绕已验证的 R73Q + I128S motif 做低突变扩展。
* companion high-bright parent：锁住已有高亮核心，只做非核心回退扫描。
* mainline/archive stability parent：只做小规模 rescue probe，避免库规模失控。

脚本只写入 brightness_first_library_v2，且不调用 ESM-3、ProteinMPNN 或 SaProt。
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


OFFICIAL_SFGFP_BRIGHTNESS = 2.5920704734323987
OFFICIAL_SFGFP_PLL = -726.847674
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
DEFAULT_MAX_ARCHIVE_RUNS = 6
DEFAULT_MAX_ARCHIVE_PARENTS = 120
DEFAULT_ARCHIVE_TOP_PER_FILE = 20
DEFAULT_MAX_COMPANION_REVERSION_POSITIONS = 24
DEFAULT_MAX_COMPANION_TRIPLE_REVERSION_SETS = 200

# 内置兜底序列来自比赛材料 AAseqs of 5 GFP proteins_20260511.txt 的 sfGFP 记录。
FALLBACK_SFGFP_238 = (
    "MSKGEELFTGVVPILVELDGDVNGHKFSVRGEGEGDATNGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFSRYPDHMKR"
    "HDFFKSAMPEGYVQERTISFKDDGTYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNFNSHNVYITADKQKNG"
    "IKANFKIRHNVEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSVLSKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
)

REQUIRED_KEEP_238 = {
    1: "M",
    65: "T",
    66: "Y",
    67: "G",
}

BRIGHTNESS_OPTIONS_SFGFP_238 = {
    39: ["I", "T"],
    73: ["Q", "K"],
    128: ["S", "T"],
    149: ["K"],
    158: ["R", "Q", "K"],
    175: ["G", "T"],
    206: ["K", "V"],
}

RISKY_CORE_OPTIONS_238 = {
    145: ["Y"],
    148: ["S"],
}

BRIGHTNESS_TARGET_OPTIONS_238 = {
    **BRIGHTNESS_OPTIONS_SFGFP_238,
    **RISKY_CORE_OPTIONS_238,
}

KNOWN_BRIGHTNESS_CORE_POSITIONS_238 = {39, 73, 128, 145, 148, 149, 158, 175, 206}
PROTECTED_HARD_POSITIONS_238 = set(REQUIRED_KEEP_238) | set(range(238 - len(SFGFP_TAIL_MOTIF) + 1, 239))
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

PARENT_POLICIES = (
    "auto",
    "sfgfp_brightness",
    "companion_stability_repair",
    "mainline_rescue",
)

METADATA_FIELDS = [
    "candidate_id",
    "parent_id",
    "parent_source",
    "source_name",
    "parent_type",
    "mutation_policy",
    "locked_core_positions",
    "generated_strategy",
    "motif_name",
    "should_use_for_brightness_main_result",
    "parent_sequence",
    "candidate_sequence",
    "mutations_from_parent",
    "mutations_from_sfgfp",
    "injected_brightness_mutations",
    "companion_core_preserved",
    "companion_core_positions",
    "companion_reversion_positions",
    "companion_reversion_count",
    "companion_added_repair_mutations",
    "sequence_length",
    "has_M_start",
    "has_TYG_65_67",
    "has_C_terminal_MDELYK",
    "is_valid_238",
]

PROTECTED_OUTPUT_DIRS = [
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library",
    PROJECT_ROOT / "notebook_pipeline_run" / "saprot_outputs_standardized_238_smartmask",
    PROJECT_ROOT / "notebook_pipeline_run" / "saprot_outputs_standardized_238_brightness_prefiltered",
    PROJECT_ROOT / "notebook_pipeline_run" / "brightness_screening",
]


@dataclass(frozen=True)
class ParentRecord:
    """进入局部枚举的标准化 parent 序列。"""

    parent_id: str
    parent_source: str
    sequence: str
    source_name: str = ""
    parent_type: str = "auto"


@dataclass(frozen=True)
class CandidateDraft:
    """策略分支产生的候选草稿，稍后统一去重并分配 candidate_id。"""

    sequence: str
    generated_strategy: str
    motif_name: str
    locked_core_positions: tuple[int, ...] = ()
    companion_reversion_positions: tuple[int, ...] = ()
    companion_added_repair_mutations: tuple[str, ...] = ()


@dataclass(frozen=True)
class CandidateRecord:
    """一条去重后的 parent-aware brightness-first 候选。"""

    candidate_id: str
    parent: ParentRecord
    sequence: str
    mutations_from_parent: str
    mutations_from_sfgfp: str
    injected_brightness_mutations: str
    is_valid_238: bool
    parent_type: str
    mutation_policy: str
    locked_core_positions: str = ""
    generated_strategy: str = ""
    motif_name: str = ""
    should_use_for_brightness_main_result: bool = False
    companion_core_preserved: bool = False
    companion_core_positions: str = ""
    companion_reversion_positions: str = ""
    companion_reversion_count: int = 0
    companion_added_repair_mutations: str = "none"


def compact_sequence(sequence: str) -> str:
    """统一去掉空白并转成大写氨基酸序列。"""

    return re.sub(r"\s+", "", sequence or "").upper()


def load_reference_sequence(project_root: Path = PROJECT_ROOT) -> tuple[str, str]:
    """读取官方 sfGFP；项目文件缺失时使用内置比赛材料序列兜底。"""

    try:
        sequence, source_path = load_sfgfp_reference(project_root)
        return sequence, str(source_path)
    except (FileNotFoundError, AssertionError):
        _assert_valid_238(FALLBACK_SFGFP_238, "fallback_sfGFP_238")
        return FALLBACK_SFGFP_238, "embedded_competition_material_sfGFP"


def _assert_valid_238(sequence: str, label: str) -> None:
    if len(sequence) != 238:
        raise AssertionError(f"{label}: length is {len(sequence)}, expected 238")
    if sequence[0] != "M":
        raise AssertionError(f"{label}: first residue is not M")
    if sequence[64:67] != "TYG":
        raise AssertionError(f"{label}: positions 65-67 are not TYG")
    if not sequence.endswith(SFGFP_TAIL_MOTIF):
        raise AssertionError(f"{label}: C-terminal {SFGFP_TAIL_MOTIF} is missing")
    if STANDARD_AA_PATTERN.fullmatch(sequence) is None:
        raise AssertionError(f"{label}: non-standard amino acid found")


def is_valid_brightness_first_sequence(sequence: str) -> bool:
    """检查候选是否满足 v2 硬约束。"""

    compact = compact_sequence(sequence)
    return (
        len(compact) == 238
        and compact.startswith("M")
        and compact[64:67] == "TYG"
        and compact.endswith(SFGFP_TAIL_MOTIF)
        and STANDARD_AA_PATTERN.fullmatch(compact) is not None
    )


def normalize_parent_sequence(sequence: str, wt_seq: str, label: str) -> str | None:
    """把 parent 尽量投影到 238 aa sfGFP 坐标，并修复硬保护位点。"""

    compact = compact_sequence(sequence)
    if not compact:
        return None

    if len(compact) == 238 and STANDARD_AA_PATTERN.fullmatch(compact):
        normalized = compact
    else:
        standardized, meta = standardize_to_sfgfp_238(compact, wt_seq)
        if bool(meta.get("dropped", False)):
            print(f"[WARN] 跳过无法标准化的 parent：{label}；原因={meta.get('drop_reason')}")
            return None
        normalized = standardized

    return apply_safety_constraints(normalized, normalized, wt_seq)


def apply_safety_constraints(sequence: str, parent_sequence: str, wt_seq: str) -> str:
    """强制恢复 M、TYG 和 C 端尾部，避免策略误改硬约束位点。"""

    chars = list(compact_sequence(sequence))
    if len(chars) != 238:
        raise ValueError(f"sequence length must be 238, got {len(chars)}")

    chars[0] = REQUIRED_KEEP_238[1]
    for pos in (65, 66, 67):
        chars[pos - 1] = REQUIRED_KEEP_238[pos]
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)

    candidate = "".join(chars)
    if candidate[64:67] != wt_seq[64:67]:
        raise AssertionError("safety constraints failed to preserve TYG")
    return candidate


def mutation_tokens(reference_sequence: str, candidate_sequence: str) -> str:
    """生成 A12V 风格突变列表；无突变时返回 WT。"""

    tokens = [
        f"{ref}{position}{cand}"
        for position, (ref, cand) in enumerate(zip(reference_sequence, candidate_sequence), start=1)
        if ref != cand
    ]
    return ":".join(tokens) if tokens else "WT"


def injected_brightness_tokens(parent_sequence: str, candidate_sequence: str) -> str:
    """记录亮度核心位点上相对 parent 实际注入的替换。"""

    tokens = []
    for pos in sorted(BRIGHTNESS_TARGET_OPTIONS_238):
        old = parent_sequence[pos - 1]
        new = candidate_sequence[pos - 1]
        if old != new:
            tokens.append(f"{pos}{old}>{new}")
    return ",".join(tokens) if tokens else "none"


def apply_mutation_set(parent_sequence: str, substitutions: dict[int, str], wt_seq: str | None = None) -> str:
    """按官方 238 aa 1-based 坐标应用突变，调用方可用它测试坐标是否错位。"""

    wt = wt_seq or FALLBACK_SFGFP_238
    chars = list(compact_sequence(parent_sequence))
    if len(chars) != 238:
        raise ValueError(f"parent sequence length must be 238, got {len(chars)}")
    for pos, aa in substitutions.items():
        if not 1 <= int(pos) <= 238:
            raise ValueError(f"mutation position out of range: {pos}")
        if pos in PROTECTED_HARD_POSITIONS_238:
            continue
        if aa not in STANDARD_AA:
            raise ValueError(f"non-standard target amino acid at {pos}: {aa}")
        chars[pos - 1] = aa
    return apply_safety_constraints("".join(chars), parent_sequence, wt)


def _format_positions(positions: Iterable[int]) -> str:
    ordered = sorted(set(int(pos) for pos in positions))
    return ";".join(str(pos) for pos in ordered)


def _format_repair_tokens(tokens: Iterable[str]) -> str:
    values = [str(token) for token in tokens if str(token)]
    return ";".join(values) if values else "none"


def _mutation_count(mutations: str) -> int:
    return 0 if mutations == "WT" or not mutations else mutations.count(":") + 1


def infer_parent_type(parent: ParentRecord) -> str:
    """根据 parent id/source 自动识别 parent_type。"""

    if parent.parent_type and parent.parent_type != "auto":
        return parent.parent_type

    text = " ".join(
        [
            parent.parent_id or "",
            parent.parent_source or "",
            parent.source_name or "",
        ]
    ).lower()

    companion_keywords = ("companion", "partner", "parter design", "brightness_model")
    if any(keyword in text for keyword in companion_keywords):
        return "companion_highbright"

    parent_id = (parent.parent_id or "").strip().lower()
    if (
        parent_id in {"sfgfp", "official_sfgfp", "sfgfp_reference"}
        or "sfgfp_reference" in text
        or (parent.parent_source or "").startswith("official_reference:")
    ):
        return "sfgfp_reference"

    stability_keywords = ("mainline", "mpnn", "esm3", "saprot", "archive", "results_archive")
    if any(keyword in text for keyword in stability_keywords):
        return "mainline_or_archive_stability"

    return "unknown"


def resolve_mutation_policy(parent_type: str, parent_policy: str) -> str:
    """把 CLI policy 和 parent_type 合并成实际生成策略。"""

    if parent_policy != "auto":
        return parent_policy
    if parent_type == "sfgfp_reference":
        return "sfgfp_brightness"
    if parent_type == "companion_highbright":
        return "companion_stability_repair"
    return "mainline_rescue"


def companion_locked_core_positions(parent_sequence: str, wt_seq: str) -> tuple[int, ...]:
    """找出 companion 相对 sfGFP 已经不同的高亮核心位点。"""

    return tuple(
        pos
        for pos in sorted(KNOWN_BRIGHTNESS_CORE_POSITIONS_238)
        if parent_sequence[pos - 1] != wt_seq[pos - 1]
    )


def _target_choices_for_sfgfp(parent_sequence: str, *, enable_risky_core: bool) -> dict[int, list[str]]:
    options = dict(BRIGHTNESS_OPTIONS_SFGFP_238)
    if enable_risky_core:
        options.update(RISKY_CORE_OPTIONS_238)

    choices: dict[int, list[str]] = {}
    for pos, aas in options.items():
        parent_aa = parent_sequence[pos - 1]
        choices[pos] = [aa for aa in aas if aa != parent_aa]
    return choices


def _motif_name_for_substitutions(wt_seq: str, substitutions: dict[int, str], fallback: str) -> str:
    if substitutions == {73: "Q"}:
        return "R73Q"
    if substitutions == {128: "S"}:
        return "I128S"
    if substitutions.get(73) == "Q" and substitutions.get(128) == "S":
        extras = sorted(pos for pos in substitutions if pos not in {73, 128})
        return "R73Q:I128S" if not extras else f"R73Q:I128S_plus_{len(extras)}"
    tokens = [f"{wt_seq[pos - 1]}{pos}{aa}" for pos, aa in sorted(substitutions.items())]
    return ":".join(tokens) if tokens else fallback


def iter_sfgfp_brightness_drafts(
    parent: ParentRecord,
    wt_seq: str,
    *,
    max_mutations: int,
    enable_risky_core: bool,
) -> Iterable[CandidateDraft]:
    """sfGFP parent 专用：优先输出 R73Q/I128S 及其低突变扩展。"""

    choices_by_pos = _target_choices_for_sfgfp(parent.sequence, enable_risky_core=enable_risky_core)
    active_positions = [pos for pos in sorted(choices_by_pos) if choices_by_pos[pos]]
    seen_substitution_keys: set[tuple[tuple[int, str], ...]] = set()

    def emit(substitutions: dict[int, str], strategy: str) -> CandidateDraft | None:
        substitutions = {
            pos: aa
            for pos, aa in substitutions.items()
            if parent.sequence[pos - 1] != aa and pos not in PROTECTED_HARD_POSITIONS_238
        }
        if not substitutions or len(substitutions) > max_mutations:
            return None
        key = tuple(sorted(substitutions.items()))
        if key in seen_substitution_keys:
            return None
        seen_substitution_keys.add(key)
        sequence = apply_mutation_set(parent.sequence, substitutions, wt_seq=wt_seq)
        return CandidateDraft(
            sequence=sequence,
            generated_strategy=strategy,
            motif_name=_motif_name_for_substitutions(wt_seq, substitutions, strategy),
        )

    # 单点优先，确保 R73Q 和 I128S 这两个第一轮有效单点可直接追踪。
    for pos in active_positions:
        for aa in choices_by_pos[pos]:
            draft = emit({pos: aa}, "sfgfp_single")
            if draft is not None:
                yield draft

    # 明确插入核心双点，再输出普通双点，保证 R73Q:I128S 一定存在且排序靠前。
    core_draft = emit({73: "Q", 128: "S"}, "sfgfp_core_R73Q_I128S")
    if core_draft is not None:
        yield core_draft

    for positions in itertools.combinations(active_positions, 2):
        for aas in itertools.product(*(choices_by_pos[pos] for pos in positions)):
            draft = emit(dict(zip(positions, aas)), "sfgfp_pair")
            if draft is not None:
                yield draft

    base = {73: "Q", 128: "S"}
    extra_positions = [pos for pos in active_positions if pos not in base]
    for extra_count in range(1, max(0, max_mutations - len(base)) + 1):
        for positions in itertools.combinations(extra_positions, extra_count):
            for aas in itertools.product(*(choices_by_pos[pos] for pos in positions)):
                substitutions = dict(base)
                substitutions.update(dict(zip(positions, aas)))
                draft = emit(substitutions, f"sfgfp_R73Q_I128S_expansion_{len(substitutions)}mut")
                if draft is not None:
                    yield draft


def _companion_reversion_positions(
    parent_sequence: str,
    wt_seq: str,
    *,
    preserve_companion_core: bool,
    max_positions: int,
) -> list[int]:
    locked = set(companion_locked_core_positions(parent_sequence, wt_seq)) if preserve_companion_core else set()
    positions: list[int] = []
    for pos, (parent_aa, wt_aa) in enumerate(zip(parent_sequence, wt_seq), start=1):
        if parent_aa == wt_aa:
            continue
        if pos in PROTECTED_HARD_POSITIONS_238:
            continue
        if pos in KNOWN_BRIGHTNESS_CORE_POSITIONS_238:
            continue
        if pos in locked:
            continue
        positions.append(pos)
    return positions[:max_positions]


def iter_companion_repair_drafts(
    parent: ParentRecord,
    wt_seq: str,
    *,
    max_mutations: int,
    preserve_companion_core: bool,
    enable_reversion_scan: bool,
    enable_core_mutation: bool,
    max_reversion_positions: int,
    max_triple_sets: int,
) -> Iterable[CandidateDraft]:
    """companion parent 专用：保留 parent 本身，并只扫描非核心回退。"""

    locked = companion_locked_core_positions(parent.sequence, wt_seq)
    locked_for_metadata = locked if preserve_companion_core and not enable_core_mutation else ()

    yield CandidateDraft(
        sequence=apply_safety_constraints(parent.sequence, parent.sequence, wt_seq),
        generated_strategy="companion_parent_passthrough",
        motif_name="companion_parent_passthrough",
        locked_core_positions=locked_for_metadata,
    )

    if not enable_reversion_scan or max_mutations <= 0:
        return

    reversion_positions = _companion_reversion_positions(
        parent.sequence,
        wt_seq,
        preserve_companion_core=preserve_companion_core and not enable_core_mutation,
        max_positions=max_reversion_positions,
    )
    if not reversion_positions:
        return

    # 单点、双点和少量三点回退；不引入新的非 parent 氨基酸。
    for size in range(1, min(3, max_mutations, len(reversion_positions)) + 1):
        emitted_triples = 0
        for positions in itertools.combinations(reversion_positions, size):
            if size == 3:
                if emitted_triples >= max_triple_sets:
                    break
                emitted_triples += 1
            substitutions = {pos: wt_seq[pos - 1] for pos in positions}
            sequence = apply_mutation_set(parent.sequence, substitutions, wt_seq=wt_seq)
            yield CandidateDraft(
                sequence=sequence,
                generated_strategy=f"companion_reversion_scan_{size}pt",
                motif_name=f"companion_noncore_reversion_{size}pt",
                locked_core_positions=locked_for_metadata,
                companion_reversion_positions=tuple(positions),
            )


MAINLINE_RESCUE_SUBSTITUTION_SETS = [
    ({}, "parent_passthrough"),
    ({73: "Q"}, "R73Q"),
    ({128: "S"}, "I128S"),
    ({73: "Q", 128: "S"}, "R73Q:I128S"),
    ({73: "Q", 128: "S", 149: "K"}, "R73Q:I128S:149K"),
    ({73: "Q", 128: "S", 158: "R"}, "R73Q:I128S:158R"),
    ({73: "Q", 128: "S", 175: "G"}, "R73Q:I128S:175G"),
    ({73: "Q", 128: "S", 206: "K"}, "R73Q:I128S:206K"),
]


def iter_mainline_rescue_drafts(
    parent: ParentRecord,
    wt_seq: str,
    *,
    max_mutations: int,
    enable_mainline_rescue: bool,
) -> Iterable[CandidateDraft]:
    """mainline/archive parent 专用：最多 20 条以内的小规模 rescue probe。"""

    if not enable_mainline_rescue:
        yield CandidateDraft(
            sequence=apply_safety_constraints(parent.sequence, parent.sequence, wt_seq),
            generated_strategy="mainline_rescue_probe",
            motif_name="parent_passthrough",
        )
        return

    emitted = 0
    for substitutions, motif_name in MAINLINE_RESCUE_SUBSTITUTION_SETS:
        sequence = apply_mutation_set(parent.sequence, substitutions, wt_seq=wt_seq)
        mutation_count = _mutation_count(mutation_tokens(parent.sequence, sequence))
        if mutation_count > max_mutations:
            continue
        yield CandidateDraft(
            sequence=sequence,
            generated_strategy="mainline_rescue_probe",
            motif_name=motif_name,
        )
        emitted += 1
        if emitted >= 20:
            break


def iter_parent_drafts(
    parent: ParentRecord,
    wt_seq: str,
    *,
    parent_policy: str,
    max_mutations_sfgfp_parent: int,
    max_mutations_companion_parent: int,
    max_mutations_mainline_parent: int,
    preserve_companion_core: bool,
    enable_companion_reversion_scan: bool,
    enable_companion_core_mutation: bool,
    enable_mainline_rescue: bool,
    enable_risky_core_brightness_mutations: bool,
    max_companion_reversion_positions: int,
    max_companion_triple_reversion_sets: int,
) -> tuple[str, str, Iterable[CandidateDraft]]:
    parent_type = infer_parent_type(parent)
    mutation_policy = resolve_mutation_policy(parent_type, parent_policy)

    if mutation_policy == "sfgfp_brightness":
        drafts = iter_sfgfp_brightness_drafts(
            parent,
            wt_seq,
            max_mutations=max_mutations_sfgfp_parent,
            enable_risky_core=enable_risky_core_brightness_mutations,
        )
    elif mutation_policy == "companion_stability_repair":
        drafts = iter_companion_repair_drafts(
            parent,
            wt_seq,
            max_mutations=max_mutations_companion_parent,
            preserve_companion_core=preserve_companion_core,
            enable_reversion_scan=enable_companion_reversion_scan,
            enable_core_mutation=enable_companion_core_mutation,
            max_reversion_positions=max_companion_reversion_positions,
            max_triple_sets=max_companion_triple_reversion_sets,
        )
    else:
        drafts = iter_mainline_rescue_drafts(
            parent,
            wt_seq,
            max_mutations=max_mutations_mainline_parent,
            enable_mainline_rescue=enable_mainline_rescue,
        )

    return parent_type, mutation_policy, drafts


def _companion_core_preserved(parent_sequence: str, candidate_sequence: str, locked_positions: Sequence[int]) -> bool:
    return all(parent_sequence[pos - 1] == candidate_sequence[pos - 1] for pos in locked_positions)


def build_candidate_library(
    parents: Sequence[ParentRecord],
    wt_seq: str,
    *,
    parent_policy: str = "auto",
    max_mutations_sfgfp_parent: int = 6,
    max_mutations_companion_parent: int = 4,
    max_mutations_mainline_parent: int = 4,
    preserve_companion_core: bool = True,
    enable_companion_reversion_scan: bool = True,
    enable_companion_core_mutation: bool = False,
    enable_mainline_rescue: bool = True,
    enable_risky_core_brightness_mutations: bool = False,
    max_companion_reversion_positions: int = DEFAULT_MAX_COMPANION_REVERSION_POSITIONS,
    max_companion_triple_reversion_sets: int = DEFAULT_MAX_COMPANION_TRIPLE_REVERSION_SETS,
) -> tuple[list[CandidateRecord], dict[str, object]]:
    """从 parent 集合生成去重候选，并返回 v2 汇总统计。"""

    seen_sequences: set[str] = set()
    records: list[CandidateRecord] = []
    parent_type_counts: Counter[str] = Counter()
    candidate_parent_type_counts: Counter[str] = Counter()
    strategy_counts: Counter[str] = Counter()
    raw_valid_count = 0
    raw_generated_count = 0
    duplicate_count = 0
    invalid_count = 0

    for parent in parents:
        parent_type, mutation_policy, drafts = iter_parent_drafts(
            parent,
            wt_seq,
            parent_policy=parent_policy,
            max_mutations_sfgfp_parent=max_mutations_sfgfp_parent,
            max_mutations_companion_parent=max_mutations_companion_parent,
            max_mutations_mainline_parent=max_mutations_mainline_parent,
            preserve_companion_core=preserve_companion_core,
            enable_companion_reversion_scan=enable_companion_reversion_scan,
            enable_companion_core_mutation=enable_companion_core_mutation,
            enable_mainline_rescue=enable_mainline_rescue,
            enable_risky_core_brightness_mutations=enable_risky_core_brightness_mutations,
            max_companion_reversion_positions=max_companion_reversion_positions,
            max_companion_triple_reversion_sets=max_companion_triple_reversion_sets,
        )
        parent_type_counts[parent_type] += 1

        for draft in drafts:
            raw_generated_count += 1
            candidate_sequence = compact_sequence(draft.sequence)
            if not is_valid_brightness_first_sequence(candidate_sequence):
                invalid_count += 1
                continue
            raw_valid_count += 1
            if candidate_sequence in seen_sequences:
                duplicate_count += 1
                continue

            mutations_from_parent = mutation_tokens(parent.sequence, candidate_sequence)
            seen_sequences.add(candidate_sequence)
            candidate_id = f"brightness_first_v2_{len(records) + 1:06d}"
            locked_positions_text = _format_positions(draft.locked_core_positions)
            companion_reversion_positions_text = _format_positions(draft.companion_reversion_positions)
            companion_added_repair_text = _format_repair_tokens(draft.companion_added_repair_mutations)
            companion_core_ok = _companion_core_preserved(
                parent.sequence,
                candidate_sequence,
                draft.locked_core_positions,
            )
            should_use_main = parent_type in {"sfgfp_reference", "companion_highbright"}

            record = CandidateRecord(
                candidate_id=candidate_id,
                parent=parent,
                sequence=candidate_sequence,
                mutations_from_parent=mutations_from_parent,
                mutations_from_sfgfp=mutation_tokens(wt_seq, candidate_sequence),
                injected_brightness_mutations=injected_brightness_tokens(parent.sequence, candidate_sequence),
                is_valid_238=True,
                parent_type=parent_type,
                mutation_policy=mutation_policy,
                locked_core_positions=locked_positions_text,
                generated_strategy=draft.generated_strategy,
                motif_name=draft.motif_name,
                should_use_for_brightness_main_result=should_use_main,
                companion_core_preserved=companion_core_ok if parent_type == "companion_highbright" else False,
                companion_core_positions=locked_positions_text if parent_type == "companion_highbright" else "",
                companion_reversion_positions=(
                    companion_reversion_positions_text if parent_type == "companion_highbright" else ""
                ),
                companion_reversion_count=(
                    len(draft.companion_reversion_positions) if parent_type == "companion_highbright" else 0
                ),
                companion_added_repair_mutations=(
                    companion_added_repair_text if parent_type == "companion_highbright" else "none"
                ),
            )
            records.append(record)
            candidate_parent_type_counts[parent_type] += 1
            strategy_counts[draft.generated_strategy] += 1

    stats: dict[str, object] = {
        "parent_total": len(parents),
        "parent_type_counts": dict(parent_type_counts),
        "candidate_parent_type_counts": dict(candidate_parent_type_counts),
        "strategy_counts": dict(strategy_counts),
        "raw_generated_count": raw_generated_count,
        "pre_dedup_candidate_count": raw_valid_count,
        "deduped_candidate_count": len(records),
        "duplicate_count": duplicate_count,
        "invalid_count": invalid_count,
    }
    return records, stats


def build_candidate_records(
    parents: Sequence[ParentRecord],
    wt_seq: str,
    *,
    max_new_mutations: int = 8,
    parent_policy: str = "auto",
    max_mutations_sfgfp_parent: int | None = None,
    max_mutations_companion_parent: int | None = None,
    max_mutations_mainline_parent: int | None = None,
    preserve_companion_core: bool = True,
    enable_companion_reversion_scan: bool = True,
    enable_companion_core_mutation: bool = False,
    enable_mainline_rescue: bool = True,
    enable_risky_core_brightness_mutations: bool = False,
) -> list[CandidateRecord]:
    """兼容旧测试入口；新代码建议调用 build_candidate_library 以获取统计。"""

    records, _stats = build_candidate_library(
        parents,
        wt_seq,
        parent_policy=parent_policy,
        max_mutations_sfgfp_parent=max_mutations_sfgfp_parent or min(6, max_new_mutations),
        max_mutations_companion_parent=max_mutations_companion_parent or min(4, max_new_mutations),
        max_mutations_mainline_parent=max_mutations_mainline_parent or min(4, max_new_mutations),
        preserve_companion_core=preserve_companion_core,
        enable_companion_reversion_scan=enable_companion_reversion_scan,
        enable_companion_core_mutation=enable_companion_core_mutation,
        enable_mainline_rescue=enable_mainline_rescue,
        enable_risky_core_brightness_mutations=enable_risky_core_brightness_mutations,
    )
    return records


def _read_csv_sequence_rows(path: Path, limit: int | None = None) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    return rows[:limit] if limit else rows


def _read_ranked_csv_sequence_rows(path: Path, limit: int | None = None) -> list[dict[str, str]]:
    """读取可能已经排序的结果 CSV，并按可识别的排名/分数字段保守排序。"""

    rows = _read_csv_sequence_rows(path)
    if not rows:
        return []

    first_row = rows[0]
    rank_columns = (
        "selection_rank",
        "Combined_Rank",
        "Thermostability_Rank",
        "Eligible_Brightness_Rank",
        "Brightness_Rank",
        "Rank",
        "rank",
    )
    for column in rank_columns:
        if column in first_row:
            rows.sort(key=lambda row: _safe_float(row.get(column), default=float("inf")))
            return rows[:limit] if limit else rows

    score_columns = (
        "brightness_pred",
        "PredictedBrightness",
        "Combined_Selection_Score",
        "PLL",
        "PLL_per_residue",
    )
    for column in score_columns:
        if column in first_row:
            rows.sort(key=lambda row: _safe_float(row.get(column), default=float("-inf")), reverse=True)
            return rows[:limit] if limit else rows

    return rows[:limit] if limit else rows


def _safe_float(value: object, *, default: float) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def _sequence_from_row(row: dict[str, str]) -> str:
    for column in ("Sequence", "sequence", "candidate_sequence", "standardized_sequence", "Brightness_Sequence"):
        value = row.get(column)
        if value:
            return value
    return ""


def _parent_id_from_row(row: dict[str, str], fallback: str) -> str:
    for column in ("Seq_ID", "candidate_id", "standardized_id", "id"):
        value = row.get(column)
        if value:
            return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    return fallback


def _append_parent(
    parents: list[ParentRecord],
    seen_sequences: set[str],
    *,
    parent_id: str,
    parent_source: str,
    sequence: str,
    wt_seq: str,
    source_name: str = "",
    parent_type: str = "auto",
) -> None:
    normalized = normalize_parent_sequence(sequence, wt_seq, f"{parent_source}:{parent_id}")
    if normalized is None:
        return
    if normalized in seen_sequences:
        return
    seen_sequences.add(normalized)
    parents.append(
        ParentRecord(
            parent_id=parent_id,
            parent_source=parent_source,
            sequence=normalized,
            source_name=source_name or parent_source,
            parent_type=parent_type,
        )
    )


def collect_current_stability_parents(
    project_root: Path,
    wt_seq: str,
    *,
    limit: int = 20,
) -> list[ParentRecord]:
    """从主项目已有综合筛选或 SaProt 结果中取前 N 条高稳定 parent。"""

    parents: list[ParentRecord] = []
    seen_sequences: set[str] = set()
    run_dir = project_root / "notebook_pipeline_run"
    selection_csv = run_dir / "selection_visualization" / "brightness_stability_selection.csv"
    ranked_fasta = run_dir / "saprot_outputs_standardized_238_smartmask" / "saprot_ranked_sequences.fa"
    submission_csv = run_dir / "saprot_outputs_standardized_238_smartmask" / "competition_submission.csv"

    if selection_csv.is_file():
        for index, row in enumerate(_read_csv_sequence_rows(selection_csv, limit=limit), start=1):
            _append_parent(
                parents,
                seen_sequences,
                parent_id=_parent_id_from_row(row, f"stable_{index:03d}"),
                parent_source="mainline_current_brightness_stability_selection",
                sequence=_sequence_from_row(row),
                wt_seq=wt_seq,
                source_name=str(selection_csv),
                parent_type="mainline_or_archive_stability",
            )
        return parents

    if ranked_fasta.is_file():
        for index, (header, sequence) in enumerate(read_fasta_records(ranked_fasta)[:limit], start=1):
            _append_parent(
                parents,
                seen_sequences,
                parent_id=header.split()[0] if header else f"stable_{index:03d}",
                parent_source="mainline_current_saprot_ranked_sequences",
                sequence=sequence,
                wt_seq=wt_seq,
                source_name=str(ranked_fasta),
                parent_type="mainline_or_archive_stability",
            )
        return parents

    if submission_csv.is_file():
        for index, row in enumerate(_read_csv_sequence_rows(submission_csv, limit=limit), start=1):
            _append_parent(
                parents,
                seen_sequences,
                parent_id=_parent_id_from_row(row, f"stable_{index:03d}"),
                parent_source="mainline_current_competition_submission",
                sequence=_sequence_from_row(row),
                wt_seq=wt_seq,
                source_name=str(submission_csv),
                parent_type="mainline_or_archive_stability",
            )

    return parents


def default_companion_paths(project_root: Path) -> tuple[list[Path], list[Path]]:
    """自动识别同级 Parter/Partner Design 目录中的同伴模型结果。"""

    fasta_paths: list[Path] = []
    csv_paths: list[Path] = []
    for folder_name in ("Parter Design", "Partner Design"):
        base = project_root.parent / folder_name
        for run_name in ("saprot_thermostability_rank_6_v4", "saprot_thermostability_rank_50"):
            run_dir = base / run_name
            if not run_dir.is_dir():
                continue
            for candidate in (
                run_dir / "brightness_candidates_for_saprot.fa",
                run_dir / "brightness_top50_for_saprot.fa",
                run_dir / "saprot_outputs" / "saprot_ranked_sequences.fa",
            ):
                if candidate.is_file():
                    fasta_paths.append(candidate)
            for candidate in (
                run_dir / "brightness_candidates_manifest.csv",
                run_dir / "brightness_top50_manifest.csv",
                run_dir / "thermostability_ranked_top50.csv",
            ):
                if candidate.is_file():
                    csv_paths.append(candidate)
    return fasta_paths, csv_paths


ARCHIVE_FASTA_RELATIVE_PATHS = (
    "selection_visualization/top15_standardized_238_saprot.for_alphafold.fa",
    "manual_alphafold_candidates/top15_standardized_238_saprot.for_alphafold.fa",
    "brightness_screening/brightness_prefiltered_238aa.fa",
    "mpnn_outputs/aligned_unified_sfgfp_238aa.fa",
)

ARCHIVE_FASTA_GLOBS = (
    "saprot_outputs*/saprot_ranked_sequences.fa",
    "manual_alphafold_candidates/*.fa",
)

ARCHIVE_CSV_RELATIVE_PATHS = (
    "selection_visualization/brightness_stability_selection.csv",
    "selection_visualization/brightness_stability_top_candidates.csv",
    "brightness_screening/brightness_lgb_eligible_scores.csv",
    "brightness_screening/brightness_lgb_scores.csv",
    "saprot_outputs_standardized_238_brightness_prefiltered/saprot_scores.csv",
    "saprot_outputs_standardized_238_smartmask/saprot_scores.csv",
    "saprot_outputs_standardized_238/competition_submission.csv",
    "saprot_outputs_standardized_238_brightness_prefiltered/competition_submission.csv",
    "saprot_outputs_standardized_238_smartmask/competition_submission.csv",
)

ARCHIVE_CSV_GLOBS = (
    "saprot_outputs*/saprot_scores.csv",
    "saprot_outputs*/competition_submission.csv",
    "manual_alphafold_candidates/*.csv",
)


def _dedupe_paths(paths: Iterable[Path]) -> list[Path]:
    seen: set[Path] = set()
    deduped: list[Path] = []
    for path in paths:
        resolved = path.resolve()
        if resolved in seen:
            continue
        seen.add(resolved)
        deduped.append(path)
    return deduped


def default_results_archive_paths(
    project_root: Path,
    *,
    max_runs: int = DEFAULT_MAX_ARCHIVE_RUNS,
) -> tuple[list[Path], list[Path]]:
    """自动识别 results_archive 中适合当 parent 的历史结果文件。"""

    archive_dir = project_root / "results_archive"
    if not archive_dir.is_dir():
        return [], []

    run_dirs = [
        path
        for path in archive_dir.iterdir()
        if path.is_dir() and path.name.startswith("run_")
    ]
    # 归档目录名自带时间戳，倒序即可优先读取最新结果。
    run_dirs = sorted(run_dirs, key=lambda path: path.name, reverse=True)
    if max_runs > 0:
        run_dirs = run_dirs[:max_runs]

    fasta_paths: list[Path] = []
    csv_paths: list[Path] = []
    for run_dir in run_dirs:
        for relative_path in ARCHIVE_FASTA_RELATIVE_PATHS:
            candidate = run_dir / relative_path
            if candidate.is_file():
                fasta_paths.append(candidate)
        for pattern in ARCHIVE_FASTA_GLOBS:
            fasta_paths.extend(path for path in run_dir.glob(pattern) if path.is_file())

        for relative_path in ARCHIVE_CSV_RELATIVE_PATHS:
            candidate = run_dir / relative_path
            if candidate.is_file():
                csv_paths.append(candidate)
        for pattern in ARCHIVE_CSV_GLOBS:
            csv_paths.extend(path for path in run_dir.glob(pattern) if path.is_file())

    return _dedupe_paths(fasta_paths), _dedupe_paths(csv_paths)


def collect_companion_parents(
    fasta_paths: Sequence[Path],
    csv_paths: Sequence[Path],
    wt_seq: str,
    *,
    limit: int | None = 60,
) -> list[ParentRecord]:
    """读取可选同伴模型高亮候选作为 parent。"""

    parents: list[ParentRecord] = []
    seen_sequences: set[str] = set()

    for path in fasta_paths:
        if not path.is_file():
            print(f"[WARN] companion FASTA 不存在，跳过：{path}")
            continue
        for index, (header, sequence) in enumerate(read_fasta_records(path), start=1):
            if limit is not None and len(parents) >= limit:
                return parents
            parent_id = f"companion_{re.sub(r'[^A-Za-z0-9_.-]+', '_', header.split()[0] if header else str(index))}"
            _append_parent(
                parents,
                seen_sequences,
                parent_id=parent_id,
                parent_source=f"companion_fasta:{path.name}",
                sequence=sequence,
                wt_seq=wt_seq,
                source_name=str(path),
                parent_type="companion_highbright",
            )

    for path in csv_paths:
        if not path.is_file():
            print(f"[WARN] companion CSV 不存在，跳过：{path}")
            continue
        for index, row in enumerate(_read_csv_sequence_rows(path), start=1):
            if limit is not None and len(parents) >= limit:
                return parents
            _append_parent(
                parents,
                seen_sequences,
                parent_id=f"companion_{_parent_id_from_row(row, f'csv_{index:03d}')}",
                parent_source=f"companion_csv:{path.name}",
                sequence=_sequence_from_row(row),
                wt_seq=wt_seq,
                source_name=str(path),
                parent_type="companion_highbright",
            )

    return parents


def _archive_source_label(project_root: Path, path: Path, kind: str) -> str:
    try:
        relative = path.relative_to(project_root / "results_archive")
    except ValueError:
        relative = path.name
    return f"archive_{kind}:{relative}"


def collect_archive_parents(
    project_root: Path,
    fasta_paths: Sequence[Path],
    csv_paths: Sequence[Path],
    wt_seq: str,
    *,
    limit: int | None = DEFAULT_MAX_ARCHIVE_PARENTS,
    top_per_file: int = DEFAULT_ARCHIVE_TOP_PER_FILE,
) -> list[ParentRecord]:
    """读取 results_archive 中的历史高分候选作为 parent。"""

    parents: list[ParentRecord] = []
    seen_sequences: set[str] = set()

    for path in fasta_paths:
        if not path.is_file():
            print(f"[WARN] archive FASTA 不存在，跳过：{path}")
            continue
        for index, (header, sequence) in enumerate(read_fasta_records(path)[:top_per_file], start=1):
            if limit is not None and len(parents) >= limit:
                return parents
            parent_id = f"archive_{re.sub(r'[^A-Za-z0-9_.-]+', '_', header.split()[0] if header else str(index))}"
            _append_parent(
                parents,
                seen_sequences,
                parent_id=parent_id,
                parent_source=_archive_source_label(project_root, path, "fasta"),
                sequence=sequence,
                wt_seq=wt_seq,
                source_name=str(path),
                parent_type="mainline_or_archive_stability",
            )

    for path in csv_paths:
        if not path.is_file():
            print(f"[WARN] archive CSV 不存在，跳过：{path}")
            continue
        for index, row in enumerate(_read_ranked_csv_sequence_rows(path, limit=top_per_file), start=1):
            if limit is not None and len(parents) >= limit:
                return parents
            _append_parent(
                parents,
                seen_sequences,
                parent_id=f"archive_{_parent_id_from_row(row, f'csv_{index:03d}')}",
                parent_source=_archive_source_label(project_root, path, "csv"),
                sequence=_sequence_from_row(row),
                wt_seq=wt_seq,
                source_name=str(path),
                parent_type="mainline_or_archive_stability",
            )

    return parents


def collect_parent_records(
    project_root: Path = PROJECT_ROOT,
    *,
    companion_fasta_paths: Sequence[Path] = (),
    companion_csv_paths: Sequence[Path] = (),
    auto_companion: bool = True,
    auto_results_archive: bool = True,
    max_current_parents: int = 20,
    max_companion_parents: int | None = 60,
    max_archive_runs: int = DEFAULT_MAX_ARCHIVE_RUNS,
    max_archive_parents: int | None = DEFAULT_MAX_ARCHIVE_PARENTS,
    archive_top_per_file: int = DEFAULT_ARCHIVE_TOP_PER_FILE,
) -> tuple[list[ParentRecord], str, str]:
    """按 sfGFP、主项目高稳定、历史归档、同伴高亮的优先级收集 parent。"""

    wt_seq, wt_source = load_reference_sequence(project_root)
    parents = [
        ParentRecord(
            parent_id="sfGFP",
            parent_source=f"sfgfp_reference:{wt_source}",
            source_name=str(wt_source),
            sequence=wt_seq,
            parent_type="sfgfp_reference",
        )
    ]
    seen = {wt_seq}

    for parent in collect_current_stability_parents(project_root, wt_seq, limit=max_current_parents):
        if parent.sequence not in seen:
            parents.append(parent)
            seen.add(parent.sequence)

    if auto_results_archive:
        archive_fastas, archive_csvs = default_results_archive_paths(project_root, max_runs=max_archive_runs)
        for parent in collect_archive_parents(
            project_root,
            archive_fastas,
            archive_csvs,
            wt_seq,
            limit=max_archive_parents,
            top_per_file=archive_top_per_file,
        ):
            if parent.sequence not in seen:
                parents.append(parent)
                seen.add(parent.sequence)

    fasta_paths = list(companion_fasta_paths)
    csv_paths = list(companion_csv_paths)
    if auto_companion:
        auto_fastas, auto_csvs = default_companion_paths(project_root)
        fasta_paths.extend(auto_fastas)
        csv_paths.extend(auto_csvs)

    for parent in collect_companion_parents(fasta_paths, csv_paths, wt_seq, limit=max_companion_parents):
        if parent.sequence not in seen:
            parents.append(parent)
            seen.add(parent.sequence)

    return parents, wt_seq, wt_source


def assert_safe_output_dir(output_dir: Path) -> None:
    """防止误把 v2 新库写进 v1 或主线结果目录。"""

    resolved = output_dir.resolve()
    for protected in PROTECTED_OUTPUT_DIRS:
        protected_resolved = protected.resolve()
        if resolved == protected_resolved or resolved.is_relative_to(protected_resolved):
            raise ValueError(f"输出目录不能位于受保护结果目录内：{protected_resolved}")


def write_brightness_first_library(
    records: Sequence[CandidateRecord],
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> tuple[Path, Path]:
    """写出 FASTA 和 metadata CSV。"""

    assert_safe_output_dir(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = output_dir / "brightness_first_mutation_library_238aa.fa"
    metadata_path = output_dir / "brightness_first_mutation_library_metadata.csv"

    fasta_records = [
        (
            (
                f"{record.candidate_id} parent={record.parent.parent_id} "
                f"parent_type={record.parent_type} strategy={record.generated_strategy} "
                f"motif={record.motif_name}"
            ),
            record.sequence,
        )
        for record in records
    ]
    write_fasta_records(fasta_path, fasta_records)

    with metadata_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=METADATA_FIELDS)
        writer.writeheader()
        for record in records:
            writer.writerow(
                {
                    "candidate_id": record.candidate_id,
                    "parent_id": record.parent.parent_id,
                    "parent_source": record.parent.parent_source,
                    "source_name": record.parent.source_name,
                    "parent_type": record.parent_type,
                    "mutation_policy": record.mutation_policy,
                    "locked_core_positions": record.locked_core_positions,
                    "generated_strategy": record.generated_strategy,
                    "motif_name": record.motif_name,
                    "should_use_for_brightness_main_result": record.should_use_for_brightness_main_result,
                    "parent_sequence": record.parent.sequence,
                    "candidate_sequence": record.sequence,
                    "mutations_from_parent": record.mutations_from_parent,
                    "mutations_from_sfgfp": record.mutations_from_sfgfp,
                    "injected_brightness_mutations": record.injected_brightness_mutations,
                    "companion_core_preserved": record.companion_core_preserved,
                    "companion_core_positions": record.companion_core_positions,
                    "companion_reversion_positions": record.companion_reversion_positions,
                    "companion_reversion_count": record.companion_reversion_count,
                    "companion_added_repair_mutations": record.companion_added_repair_mutations,
                    "sequence_length": len(record.sequence),
                    "has_M_start": record.sequence.startswith("M"),
                    "has_TYG_65_67": record.sequence[64:67] == "TYG",
                    "has_C_terminal_MDELYK": record.sequence.endswith(SFGFP_TAIL_MOTIF),
                    "is_valid_238": record.is_valid_238,
                }
            )

    return fasta_path, metadata_path


def _companion_mislabeled_as_avgfp(parents: Sequence[ParentRecord], records: Sequence[CandidateRecord]) -> bool:
    parent_hit = any(
        infer_parent_type(parent) == "companion_highbright"
        and "avgfp" in f"{parent.parent_id} {parent.parent_source} {parent.source_name}".lower()
        for parent in parents
    )
    record_hit = any(
        record.parent_type == "companion_highbright"
        and "avgfp" in f"{record.parent.parent_id} {record.parent.parent_source} {record.parent.source_name}".lower()
        for record in records
    )
    return parent_hit or record_hit


def write_v2_summary(
    records: Sequence[CandidateRecord],
    parents: Sequence[ParentRecord],
    stats: dict[str, object],
    output_dir: Path,
) -> Path:
    """写出 v2 库统计 Markdown，便于后续评分前快速审计。"""

    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = output_dir / "brightness_first_v2_library_summary.md"
    parent_type_counts = Counter({key: int(value) for key, value in dict(stats["parent_type_counts"]).items()})
    candidate_counts = Counter({key: int(value) for key, value in dict(stats["candidate_parent_type_counts"]).items()})
    strategy_counts = Counter({key: int(value) for key, value in dict(stats["strategy_counts"]).items()})
    illegal_count = sum(1 for record in records if not is_valid_brightness_first_sequence(record.sequence))
    mislabeled_avgfp = _companion_mislabeled_as_avgfp(parents, records)

    ordered_parent_types = [
        "sfgfp_reference",
        "companion_highbright",
        "mainline_or_archive_stability",
        "unknown",
    ]
    lines = [
        "# brightness-first v2 library summary",
        "",
        f"- parent 总数：{stats['parent_total']}",
        "- 每类 parent 数量：",
    ]
    for parent_type in ordered_parent_types:
        lines.append(f"  - {parent_type}: {parent_type_counts.get(parent_type, 0)}")

    lines.extend(
        [
            "- 每类 parent 生成候选数量（去重后）：",
        ]
    )
    for parent_type in ordered_parent_types:
        lines.append(f"  - {parent_type}: {candidate_counts.get(parent_type, 0)}")

    lines.extend(
        [
            f"- 去重前候选数量：{stats['pre_dedup_candidate_count']}",
            f"- 去重后候选数量：{stats['deduped_candidate_count']}",
            f"- companion passthrough 数量：{strategy_counts.get('companion_parent_passthrough', 0)}",
            f"- companion reversion scan 数量：{sum(count for strategy, count in strategy_counts.items() if 'companion_reversion_scan' in strategy)}",
            f"- mainline rescue probe 数量：{strategy_counts.get('mainline_rescue_probe', 0)}",
            f"- 是否存在非法序列：{'是' if illegal_count else '否'}",
            f"- 是否误把 companion 标为 avGFP：{'是' if mislabeled_avgfp else '否'}",
            f"- raw generated candidates：{stats['raw_generated_count']}",
            f"- duplicate dropped：{stats['duplicate_count']}",
            f"- invalid dropped：{stats['invalid_count']}",
            "",
            "## generated_strategy 统计",
        ]
    )
    for strategy, count in sorted(strategy_counts.items()):
        lines.append(f"- {strategy}: {count}")

    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return summary_path


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="构建 parent-aware brightness-first v2 突变库，输出 238 aa FASTA 和 metadata CSV。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="brightness-first v2 输出目录")
    parser.add_argument("--parent-policy", choices=PARENT_POLICIES, default="auto", help="parent-aware 生成策略")
    parser.add_argument("--companion-fasta", type=Path, nargs="*", default=[], help="额外同伴模型 FASTA")
    parser.add_argument("--companion-csv", type=Path, nargs="*", default=[], help="额外同伴模型 CSV")
    parser.add_argument(
        "--no-auto-companion",
        action="store_true",
        help="不自动读取同级 Parter/Partner Design 目录",
    )
    parser.add_argument(
        "--no-auto-results-archive",
        action="store_true",
        help="不自动读取 results_archive 历史结果作为 parent",
    )
    parser.add_argument("--max-current-parents", type=positive_int, default=20, help="主项目高稳定 parent 数")
    parser.add_argument("--max-companion-parents", type=positive_int, default=60, help="同伴模型 parent 数")
    parser.add_argument("--max-archive-runs", type=positive_int, default=DEFAULT_MAX_ARCHIVE_RUNS, help="最多读取最近多少个归档 run")
    parser.add_argument("--max-archive-parents", type=positive_int, default=DEFAULT_MAX_ARCHIVE_PARENTS, help="results_archive parent 数")
    parser.add_argument("--archive-top-per-file", type=positive_int, default=DEFAULT_ARCHIVE_TOP_PER_FILE, help="每个归档结果文件最多读取多少条")
    parser.add_argument("--max-mutations-sfgfp-parent", type=positive_int, default=6, help="sfGFP parent 相对 parent 最大新增突变数")
    parser.add_argument("--max-mutations-companion-parent", type=positive_int, default=4, help="companion parent 相对 parent 最大新增突变数")
    parser.add_argument("--max-mutations-mainline-parent", type=positive_int, default=4, help="mainline/archive parent 相对 parent 最大新增突变数")
    parser.add_argument(
        "--preserve-companion-core",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="是否锁定 companion 已有高亮核心位点",
    )
    parser.add_argument(
        "--enable-companion-reversion-scan",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="是否启用 companion 非核心 sfGFP 回退扫描",
    )
    parser.add_argument(
        "--enable-companion-core-mutation",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="是否允许 companion 高亮核心位点被策略改写",
    )
    parser.add_argument(
        "--enable-mainline-rescue",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="是否启用 mainline/archive 小规模 rescue probe",
    )
    parser.add_argument(
        "--enable-risky-core-brightness-mutations",
        action="store_true",
        help="允许 sfGFP parent 默认加入 145Y/148S 探索位点",
    )
    parser.add_argument(
        "--max-companion-reversion-positions",
        type=positive_int,
        default=DEFAULT_MAX_COMPANION_REVERSION_POSITIONS,
        help="每个 companion parent 最多纳入多少个非核心回退位点",
    )
    parser.add_argument(
        "--max-companion-triple-reversion-sets",
        type=positive_int,
        default=DEFAULT_MAX_COMPANION_TRIPLE_REVERSION_SETS,
        help="每个 companion parent 最多生成多少个三点回退组合",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    parents, wt_seq, wt_source = collect_parent_records(
        PROJECT_ROOT,
        companion_fasta_paths=args.companion_fasta,
        companion_csv_paths=args.companion_csv,
        auto_companion=not args.no_auto_companion,
        auto_results_archive=not args.no_auto_results_archive,
        max_current_parents=args.max_current_parents,
        max_companion_parents=args.max_companion_parents,
        max_archive_runs=args.max_archive_runs,
        max_archive_parents=args.max_archive_parents,
        archive_top_per_file=args.archive_top_per_file,
    )
    records, stats = build_candidate_library(
        parents,
        wt_seq,
        parent_policy=args.parent_policy,
        max_mutations_sfgfp_parent=args.max_mutations_sfgfp_parent,
        max_mutations_companion_parent=args.max_mutations_companion_parent,
        max_mutations_mainline_parent=args.max_mutations_mainline_parent,
        preserve_companion_core=args.preserve_companion_core,
        enable_companion_reversion_scan=args.enable_companion_reversion_scan,
        enable_companion_core_mutation=args.enable_companion_core_mutation,
        enable_mainline_rescue=args.enable_mainline_rescue,
        enable_risky_core_brightness_mutations=args.enable_risky_core_brightness_mutations,
        max_companion_reversion_positions=args.max_companion_reversion_positions,
        max_companion_triple_reversion_sets=args.max_companion_triple_reversion_sets,
    )
    if not records:
        raise ValueError("没有生成任何 brightness-first v2 候选，请检查 parent 输入。")

    fasta_path, metadata_path = write_brightness_first_library(records, args.output_dir)
    summary_path = write_v2_summary(records, parents, stats, args.output_dir)

    print("brightness-first v2 parent-aware 突变库已生成")
    print(f"sfGFP 参考来源 = {wt_source}")
    print(f"parent 数量 = {len(parents)}")
    print(f"parent_type 统计 = {stats['parent_type_counts']}")
    print(f"去重前候选数量 = {stats['pre_dedup_candidate_count']}")
    print(f"去重后候选数量 = {len(records)}")
    print(f"generated_strategy 统计 = {stats['strategy_counts']}")
    print(f"FASTA = {fasta_path}")
    print(f"metadata CSV = {metadata_path}")
    print(f"summary = {summary_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
