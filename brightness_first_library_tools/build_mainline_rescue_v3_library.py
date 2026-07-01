#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""围绕 brightness_first_v2_000715 构建 mainline rescue v3 小库。"""

from __future__ import annotations

import argparse
import csv
import itertools
import re
import sys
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
    write_fasta_records,
)


OFFICIAL_SFGFP_BRIGHTNESS = 2.5920704734323987
OFFICIAL_SFGFP_PLL = -726.847674
SEED_V2_ID = "brightness_first_v2_000715"
DEFAULT_V2_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3"
DEFAULT_V2_METADATA_CSV = DEFAULT_V2_DIR / "brightness_first_mutation_library_metadata.csv"
DEFAULT_V2_PARETO_CSV = DEFAULT_V2_DIR / "brightness_first_pareto_selection.csv"
DEFAULT_V2_BRIGHTNESS_CSV = DEFAULT_V2_DIR / "brightness_first_lgb_scores.csv"
DEFAULT_V2_SAPROT_CSV = DEFAULT_V2_DIR / "saprot_outputs" / "saprot_scores.csv"

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
CORE_ALLOWED_OPTIONS_238 = {
    73: ["Q", "R", "K"],
    128: ["S", "T", "I"],
    149: ["K", "N"],
    158: ["R", "Q", "K", "N"],
    175: ["G", "T", "S"],
    206: ["K", "V"],
    39: ["I", "T", "N"],
}
RISKY_CORE_OPTIONS_238 = {
    145: ["Y"],
    148: ["S"],
}
PROTECTED_POSITIONS_238 = {1, 65, 66, 67} | set(range(238 - len(SFGFP_TAIL_MOTIF) + 1, 239))

METADATA_FIELDS = [
    "candidate_id",
    "parent_id",
    "parent_source",
    "source_name",
    "parent_type",
    "seed_id",
    "seed_type",
    "sequence",
    "mutations_from_parent",
    "mutations_from_sfgfp",
    "total_mutations_from_sfgfp",
    "inherited_success_motif_from_000715",
    "added_v3_mutations",
    "generated_strategy",
    "is_valid_238",
    "has_M_start",
    "has_TYG_65_67",
    "has_C_terminal_MDELYK",
]


@dataclass(frozen=True)
class SeedContext:
    """000715 及其 parent 的完整上下文。"""

    seed_id: str
    seed_sequence: str
    parent_id: str
    parent_source: str
    source_name: str
    parent_sequence: str
    mutations_from_parent: str
    mutations_from_sfgfp: str
    injected_brightness_mutations: str
    generated_strategy: str
    brightness_pred: str = ""
    saprot_pll: str = ""
    saprot_pll_per_residue: str = ""


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def compact_sequence(sequence: str) -> str:
    return re.sub(r"\s+", "", sequence or "").upper()


def is_valid_238(sequence: str) -> bool:
    compact = compact_sequence(sequence)
    return (
        len(compact) == 238
        and compact[0] == "M"
        and compact[64:67] == "TYG"
        and compact.endswith(SFGFP_TAIL_MOTIF)
        and STANDARD_AA_PATTERN.fullmatch(compact) is not None
    )


def assert_valid_238(sequence: str, label: str) -> None:
    if not is_valid_238(sequence):
        raise AssertionError(f"{label}: 不是合法 238 aa sfGFP 序列")


def mutation_tokens(reference_sequence: str, candidate_sequence: str) -> str:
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


def parse_mutation_positions(mutations: str) -> dict[int, tuple[str, str]]:
    parsed: dict[int, tuple[str, str]] = {}
    if not mutations or mutations == "WT":
        return parsed
    for token in mutations.split(":"):
        match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", token)
        if not match:
            continue
        old, pos_text, new = match.groups()
        parsed[int(pos_text)] = (old, new)
    return parsed


def apply_mutations(parent_sequence: str, substitutions: dict[int, str]) -> str:
    chars = list(compact_sequence(parent_sequence))
    if len(chars) != 238:
        raise ValueError("parent sequence length must be 238")
    for pos, aa in substitutions.items():
        if pos in PROTECTED_POSITIONS_238:
            continue
        if aa not in STANDARD_AA:
            raise ValueError(f"{pos}: 非标准氨基酸 {aa}")
        chars[pos - 1] = aa
    chars[0] = "M"
    chars[64:67] = list("TYG")
    chars[-len(SFGFP_TAIL_MOTIF) :] = list(SFGFP_TAIL_MOTIF)
    return "".join(chars)


def _row_by_id(rows: Sequence[dict[str, str]], candidate_id: str) -> dict[str, str] | None:
    for row in rows:
        if row.get("candidate_id") == candidate_id or row.get("Seq_ID") == candidate_id:
            return row
    return None


def locate_seed_context(
    metadata_rows: Sequence[dict[str, str]],
    pareto_rows: Sequence[dict[str, str]],
    brightness_rows: Sequence[dict[str, str]],
    saprot_rows: Sequence[dict[str, str]],
    *,
    seed_id: str = SEED_V2_ID,
) -> SeedContext:
    """从 v2 结果精确定位 000715；缺少 parent_sequence 时直接报错。"""

    metadata = _row_by_id(metadata_rows, seed_id)
    if metadata is None:
        raise KeyError(f"v2 metadata 中找不到 {seed_id}")

    parent_sequence = compact_sequence(metadata.get("parent_sequence", ""))
    if not parent_sequence:
        raise ValueError(f"{seed_id} metadata 缺少 parent_sequence，不能猜测 parent")
    seed_sequence = compact_sequence(metadata.get("candidate_sequence", ""))
    pareto = _row_by_id(pareto_rows, seed_id) or {}
    brightness = _row_by_id(brightness_rows, seed_id) or {}
    saprot = _row_by_id(saprot_rows, seed_id) or {}
    if not seed_sequence:
        seed_sequence = compact_sequence(pareto.get("sequence") or saprot.get("Sequence") or brightness.get("sequence") or "")

    assert_valid_238(parent_sequence, f"{seed_id}.parent_sequence")
    assert_valid_238(seed_sequence, f"{seed_id}.seed_sequence")
    return SeedContext(
        seed_id=seed_id,
        seed_sequence=seed_sequence,
        parent_id=metadata.get("parent_id", ""),
        parent_source=metadata.get("parent_source", ""),
        source_name=metadata.get("source_name", ""),
        parent_sequence=parent_sequence,
        mutations_from_parent=metadata.get("mutations_from_parent", ""),
        mutations_from_sfgfp=metadata.get("mutations_from_sfgfp", ""),
        injected_brightness_mutations=metadata.get("injected_brightness_mutations", ""),
        generated_strategy=metadata.get("generated_strategy", ""),
        brightness_pred=brightness.get("brightness_pred") or pareto.get("brightness_pred", ""),
        saprot_pll=saprot.get("PLL") or pareto.get("PLL", ""),
        saprot_pll_per_residue=saprot.get("PLL_per_residue") or pareto.get("PLL_per_residue", ""),
    )


def find_scores_by_sequence(
    sequence: str,
    brightness_rows: Sequence[dict[str, str]],
    saprot_rows: Sequence[dict[str, str]],
) -> tuple[str, str]:
    """尝试从已评分结果中按序列找 parent 原始 brightness/PLL。"""

    compact = compact_sequence(sequence)
    brightness = ""
    pll = ""
    for row in brightness_rows:
        if compact_sequence(row.get("sequence", "")) == compact:
            brightness = row.get("brightness_pred", "")
            break
    for row in saprot_rows:
        if compact_sequence(row.get("Sequence", "")) == compact:
            pll = row.get("PLL", "")
            break
    return brightness, pll


def write_seed_analysis(
    context: SeedContext,
    wt_seq: str,
    output_path: Path,
    *,
    parent_brightness: str = "",
    parent_pll: str = "",
) -> None:
    """写出 000715 成功模式分析。"""

    output_path.parent.mkdir(parents=True, exist_ok=True)
    from_parent = parse_mutation_positions(context.mutations_from_parent)
    from_sfgfp = parse_mutation_positions(context.mutations_from_sfgfp)
    brightness_like_positions = {39, 73, 128, 149, 158, 175, 206}
    brightness_mutations = [
        f"{old}{pos}{new}" for pos, (old, new) in sorted(from_parent.items()) if pos in brightness_like_positions
    ]
    inherited_context = [
        f"{old}{pos}{new}" for pos, (old, new) in sorted(from_sfgfp.items()) if pos not in from_parent
    ]
    has_r73q = context.seed_sequence[73 - 1] == "Q" and wt_seq[73 - 1] == "R"
    has_i128s = context.seed_sequence[128 - 1] == "S" and wt_seq[128 - 1] == "I"
    helper_hits = []
    for pos in (149, 158, 175, 206):
        if context.seed_sequence[pos - 1] != wt_seq[pos - 1]:
            helper_hits.append(f"{wt_seq[pos - 1]}{pos}{context.seed_sequence[pos - 1]}")

    lines = [
        "# brightness_first_v2_000715 mainline rescue 分析",
        "",
        f"- seed_id: {context.seed_id}",
        f"- parent_id: {context.parent_id}",
        f"- parent_source: {context.parent_source}",
        f"- source_name: {context.source_name}",
        f"- parent brightness: {parent_brightness or '不可获得'}",
        f"- parent PLL: {parent_pll or '不可获得'}",
        f"- 000715 brightness: {context.brightness_pred or '不可获得'}",
        f"- 000715 PLL: {context.saprot_pll or '不可获得'}",
        "",
        "## 相对 parent 的突变",
        f"- {context.mutations_from_parent or 'WT'}",
        "",
        "## 相对 sfGFP 的突变",
        f"- {context.mutations_from_sfgfp or 'WT'}",
        "",
        "## 可能负责提高亮度的突变",
        f"- {':'.join(brightness_mutations) if brightness_mutations else '未命中预设亮度位点'}",
        "",
        "## 可能保留稳定性的背景突变",
        f"- {':'.join(inherited_context) if inherited_context else '无额外继承背景突变'}",
        "",
        "## motif 检查",
        f"- 是否包含 R73Q: {'是' if has_r73q else '否'}",
        f"- 是否包含 I128S: {'是' if has_i128s else '否'}",
        f"- 是否包含 R73Q:I128S: {'是' if has_r73q and has_i128s else '否'}",
        f"- 是否包含 149K/158R/Q/K/175G/T/206K 辅助位点: {':'.join(helper_hits) if helper_hits else '否'}",
    ]
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def success_substitutions_from_parent(context: SeedContext) -> dict[int, str]:
    return {pos: new for pos, (_old, new) in parse_mutation_positions(context.mutations_from_parent).items()}


def iter_local_substitution_sets(
    parent_sequence: str,
    success_substitutions: dict[int, str],
    *,
    max_new_mutations: int,
    enable_risky_core_brightness_mutations: bool,
) -> Iterable[dict[int, str]]:
    """围绕 000715 成功组合枚举 4 突变以内的小库。"""

    options_by_pos = dict(CORE_ALLOWED_OPTIONS_238)
    if enable_risky_core_brightness_mutations:
        options_by_pos.update(RISKY_CORE_OPTIONS_238)

    # 先输出 parent 和 000715 成功组合，再输出全部 <=4 的局部变体。
    yielded: set[tuple[tuple[int, str], ...]] = set()
    for substitutions in ({}, success_substitutions):
        clean = {
            pos: aa
            for pos, aa in substitutions.items()
            if parent_sequence[pos - 1] != aa and pos not in PROTECTED_POSITIONS_238
        }
        key = tuple(sorted(clean.items()))
        if key not in yielded and len(clean) <= max_new_mutations:
            yielded.add(key)
            yield clean

    positions = sorted(options_by_pos)
    for size in range(1, min(max_new_mutations, len(positions)) + 1):
        for chosen_positions in itertools.combinations(positions, size):
            choices = []
            for pos in chosen_positions:
                choices.append([aa for aa in options_by_pos[pos] if aa != parent_sequence[pos - 1]])
            if any(not item for item in choices):
                continue
            for aas in itertools.product(*choices):
                substitutions = dict(zip(chosen_positions, aas))
                key = tuple(sorted(substitutions.items()))
                if key in yielded:
                    continue
                yielded.add(key)
                yield substitutions


def same_parent_v2_seed_rows(
    metadata_rows: Sequence[dict[str, str]],
    context: SeedContext,
    *,
    max_mutations_from_parent: int,
) -> list[dict[str, str]]:
    rows = []
    for row in metadata_rows:
        if row.get("parent_id") != context.parent_id:
            continue
        if row.get("candidate_id") == context.seed_id:
            continue
        if mutation_count(row.get("mutations_from_parent", "")) > max_mutations_from_parent:
            continue
        sequence = compact_sequence(row.get("candidate_sequence", ""))
        if is_valid_238(sequence):
            rows.append(row)
    return rows


def _added_v3_mutations(seed_sequence: str, sequence: str) -> str:
    tokens = mutation_tokens(seed_sequence, sequence)
    return "none" if tokens == "WT" else tokens.replace(":", ";")


def _inherited_success_motif(sequence: str, success_substitutions: dict[int, str]) -> bool:
    return all(sequence[pos - 1] == aa for pos, aa in success_substitutions.items())


def build_v3_records(
    context: SeedContext,
    wt_seq: str,
    metadata_rows: Sequence[dict[str, str]],
    *,
    max_new_mutations: int,
    max_total_mutations_from_sfgfp: int,
    enable_risky_core_brightness_mutations: bool,
) -> list[dict[str, object]]:
    """生成 v3 去重小库记录。"""

    success_substitutions = success_substitutions_from_parent(context)
    records: list[dict[str, object]] = []
    seen_sequences: set[str] = set()

    def append_record(sequence: str, *, candidate_id: str | None, seed_id: str, seed_type: str) -> None:
        compact = compact_sequence(sequence)
        if compact in seen_sequences:
            return
        if not is_valid_238(compact):
            return
        mutations_from_parent = mutation_tokens(context.parent_sequence, compact)
        if mutation_count(mutations_from_parent) > max_new_mutations:
            return
        mutations_from_sfgfp = mutation_tokens(wt_seq, compact)
        total_from_sfgfp = mutation_count(mutations_from_sfgfp)
        if total_from_sfgfp > max_total_mutations_from_sfgfp:
            return
        seen_sequences.add(compact)
        final_id = candidate_id or f"mainline_rescue_v3_{len(records) + 1:06d}"
        records.append(
            {
                "candidate_id": final_id,
                "parent_id": context.parent_id,
                "parent_source": context.parent_source,
                "source_name": context.source_name,
                "parent_type": "mainline_or_archive_stability",
                "seed_id": seed_id,
                "seed_type": seed_type,
                "sequence": compact,
                "mutations_from_parent": mutations_from_parent,
                "mutations_from_sfgfp": mutations_from_sfgfp,
                "total_mutations_from_sfgfp": total_from_sfgfp,
                "inherited_success_motif_from_000715": _inherited_success_motif(compact, success_substitutions),
                "added_v3_mutations": _added_v3_mutations(context.seed_sequence, compact),
                "generated_strategy": "mainline_rescue_v3_local_refinement",
                "is_valid_238": True,
                "has_M_start": compact.startswith("M"),
                "has_TYG_65_67": compact[64:67] == "TYG",
                "has_C_terminal_MDELYK": compact.endswith(SFGFP_TAIL_MOTIF),
            }
        )

    append_record(
        context.seed_sequence,
        candidate_id="mainline_rescue_v3_000715_seed",
        seed_id=context.seed_id,
        seed_type="v2_000715_success_seed",
    )
    append_record(
        context.parent_sequence,
        candidate_id="mainline_rescue_v3_parent_seed",
        seed_id=context.parent_id,
        seed_type="000715_original_parent",
    )

    for row in same_parent_v2_seed_rows(metadata_rows, context, max_mutations_from_parent=max_new_mutations):
        append_record(
            row["candidate_sequence"],
            candidate_id=None,
            seed_id=row["candidate_id"],
            seed_type="same_parent_v2_candidate",
        )

    for substitutions in iter_local_substitution_sets(
        context.parent_sequence,
        success_substitutions,
        max_new_mutations=max_new_mutations,
        enable_risky_core_brightness_mutations=enable_risky_core_brightness_mutations,
    ):
        sequence = apply_mutations(context.parent_sequence, substitutions)
        append_record(
            sequence,
            candidate_id=None,
            seed_id=context.seed_id,
            seed_type="enumerated_local_variant",
        )

    return records


def write_v3_library(records: Sequence[dict[str, object]], output_dir: Path) -> tuple[Path, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = output_dir / "mainline_rescue_v3_library_238aa.fa"
    metadata_path = output_dir / "mainline_rescue_v3_metadata.csv"
    fasta_records = [
        (
            (
                f"{row['candidate_id']} parent={row['parent_id']} seed={row['seed_id']} "
                f"strategy={row['generated_strategy']}"
            ),
            str(row["sequence"]),
        )
        for row in records
    ]
    write_fasta_records(fasta_path, fasta_records)
    with metadata_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=METADATA_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    return fasta_path, metadata_path


def assert_safe_output_dir(output_dir: Path) -> None:
    resolved = output_dir.resolve()
    protected = [
        DEFAULT_V2_DIR.resolve(),
        (PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library").resolve(),
    ]
    for path in protected:
        if resolved == path or resolved.is_relative_to(path):
            raise ValueError(f"v3 小库不能写入受保护目录：{path}")


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="围绕 brightness_first_v2_000715 构建 mainline rescue v3 小库。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--v2-metadata-csv", type=Path, default=DEFAULT_V2_METADATA_CSV, help="v2 metadata CSV")
    parser.add_argument("--v2-pareto-csv", type=Path, default=DEFAULT_V2_PARETO_CSV, help="v2 Pareto selection CSV")
    parser.add_argument("--v2-brightness-csv", type=Path, default=DEFAULT_V2_BRIGHTNESS_CSV, help="v2 LightGBM scores CSV")
    parser.add_argument("--v2-saprot-csv", type=Path, default=DEFAULT_V2_SAPROT_CSV, help="v2 SaProt scores CSV")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="v3 输出目录")
    parser.add_argument("--seed-id", default=SEED_V2_ID, help="v2 mainline rescue 成功候选 ID")
    parser.add_argument("--max-new-mutations", type=positive_int, default=4, help="相对 000715 parent 最大新增突变数")
    parser.add_argument("--max-total-mutations-from-sfgfp", type=positive_int, default=20, help="相对 sfGFP 总突变数上限")
    parser.add_argument(
        "--enable-risky-core-brightness-mutations",
        action="store_true",
        help="允许纳入 145Y/148S 风险核心探索",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    assert_safe_output_dir(args.output_dir)
    wt_seq, wt_source = load_sfgfp_reference(PROJECT_ROOT)
    metadata_rows = read_csv_rows(args.v2_metadata_csv)
    pareto_rows = read_csv_rows(args.v2_pareto_csv)
    brightness_rows = read_csv_rows(args.v2_brightness_csv)
    saprot_rows = read_csv_rows(args.v2_saprot_csv)
    context = locate_seed_context(
        metadata_rows,
        pareto_rows,
        brightness_rows,
        saprot_rows,
        seed_id=args.seed_id,
    )
    parent_brightness, parent_pll = find_scores_by_sequence(context.parent_sequence, brightness_rows, saprot_rows)
    analysis_path = args.output_dir / "mainline_rescue_000715_analysis.md"
    write_seed_analysis(
        context,
        wt_seq,
        analysis_path,
        parent_brightness=parent_brightness,
        parent_pll=parent_pll,
    )
    records = build_v3_records(
        context,
        wt_seq,
        metadata_rows,
        max_new_mutations=args.max_new_mutations,
        max_total_mutations_from_sfgfp=args.max_total_mutations_from_sfgfp,
        enable_risky_core_brightness_mutations=args.enable_risky_core_brightness_mutations,
    )
    if not records:
        raise ValueError("v3 小库为空，请检查 000715 parent 和枚举参数。")
    fasta_path, metadata_path = write_v3_library(records, args.output_dir)

    if context.seed_sequence not in {str(row["sequence"]) for row in records}:
        raise AssertionError("v3 小库未包含 000715 原序列")

    print("mainline rescue v3 小库已生成")
    print(f"sfGFP 参考来源 = {wt_source}")
    print(f"seed = {context.seed_id}")
    print(f"parent_id = {context.parent_id}")
    print(f"候选数量 = {len(records)}")
    print(f"analysis = {analysis_path}")
    print(f"FASTA = {fasta_path}")
    print(f"metadata CSV = {metadata_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
