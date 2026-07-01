from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path
from typing import Mapping, Sequence

from Bio.Align import PairwiseAligner


STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
STANDARD_AA_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
SFGFP_TAIL_MOTIF = "MDELYK"

MANIFEST_FIELDS = [
    "standardized_id",
    "source",
    "original_header",
    "original_length",
    "standardized_length",
    "starts_with_M",
    "has_TYG_65_67",
    "has_terminal_MDELYK",
    "standard_aa_only",
    "was_deduplicated",
    "dropped",
    "drop_reason",
    "original_sequence",
    "standardized_sequence",
    "esm3_refinement_applied",
    "mpnn_seed_id",
    "smart_mask_ratio",
    "esm3_temperature",
    "esm3_num_steps",
    "brightness_prior_smartmask_enabled",
    "brightness_prior_global_multiplier",
    "brightness_prior_secondary_multiplier",
    "brightness_prior_mask_indices_0based",
    "brightness_prior_template_hint",
    "brightness_prior_fixed_jsonl_used",
    "target_steering_enabled",
    "target_steering_profile",
    "target_steering_mode",
    "target_steering_pairs_238",
    "target_steering_pairs_0based",
    "replaced_XXX_to_TYG",
    "forced_start_M",
    "forced_TYG_65_67",
    "forced_terminal_tail",
    "alignment_identity",
    "aligned_pairs",
    "alignment_score",
]


def read_fasta_records(path: Path) -> list[tuple[str, str]]:
    """读取 FASTA 记录，并忽略空行和以 # 开头的注释行。"""

    records: list[tuple[str, str]] = []
    header: str | None = None
    seq_parts: list[str] = []

    with path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_parts).upper()))
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)

    if header is not None:
        records.append((header, "".join(seq_parts).upper()))
    return records


def write_fasta_records(path: Path, records: Sequence[tuple[str, str]]) -> None:
    """按 80 字符换行写出 FASTA。"""

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def load_sfgfp_reference(project_root: Path) -> tuple[str, Path]:
    """从项目文件读取并校验官方 sfGFP 238 aa 参考序列。"""

    reference_paths = [
        project_root / "题目材料" / "AAseqs of 5 GFP proteins_20260511.txt",
        project_root
        / "basic_tutorial"
        / "2026proteindesign_data"
        / "AAseqs of 5 GFP proteins_20260511.txt",
    ]
    loaded: list[tuple[str, Path]] = []

    for path in reference_paths:
        if not path.is_file():
            continue
        records = read_fasta_records(path)
        by_name = {header.split()[0]: sequence for header, sequence in records}
        if "sfGFP" not in by_name:
            continue
        sequence = by_name["sfGFP"]
        _assert_valid_wt_sfgfp(sequence, path)
        loaded.append((sequence, path))

    if not loaded:
        raise FileNotFoundError("Could not find an sfGFP record in the project AAseqs files.")

    first_sequence, first_path = loaded[0]
    for sequence, path in loaded[1:]:
        if sequence != first_sequence:
            raise AssertionError(f"sfGFP reference mismatch between {first_path} and {path}")
    return first_sequence, first_path


def _assert_valid_wt_sfgfp(sequence: str, source_path: Path) -> None:
    if len(sequence) != 238:
        raise AssertionError(f"sfGFP reference length is not 238 aa in {source_path}: {len(sequence)}")
    if not sequence.startswith("M"):
        raise AssertionError(f"sfGFP reference does not start with M in {source_path}")
    if sequence[64:67] != "TYG":
        raise AssertionError(f"sfGFP reference positions 65-67 are not TYG in {source_path}")
    if not sequence.endswith(SFGFP_TAIL_MOTIF):
        raise AssertionError(f"sfGFP reference does not end with {SFGFP_TAIL_MOTIF} in {source_path}")
    if STANDARD_AA_PATTERN.fullmatch(sequence) is None:
        raise AssertionError(f"sfGFP reference contains non-standard amino acids in {source_path}")


def standardize_to_sfgfp_238(designed_seq: str, wt_seq: str) -> tuple[str, dict[str, object]]:
    """将候选序列对齐到 sfGFP 238 aa 坐标系，并恢复关键位点。

    空白字符会被忽略。特殊的 GFP 发色团占位符 XXX 会先恢复为 TYG；
    之后如果仍含有非标准氨基酸符号，则丢弃该候选。
    """

    _assert_valid_wt_sfgfp(wt_seq, Path("<wt_seq>"))
    meta: dict[str, object] = {
        "original_length": 0,
        "standardized_length": 0,
        "starts_with_M": False,
        "has_TYG_65_67": False,
        "has_terminal_MDELYK": False,
        "standard_aa_only": False,
        "replaced_XXX_to_TYG": False,
        "forced_start_M": False,
        "forced_TYG_65_67": False,
        "forced_terminal_tail": False,
        "alignment_identity": "",
        "aligned_pairs": 0,
        "alignment_score": "",
        "dropped": False,
        "drop_reason": "",
    }

    compact = re.sub(r"\s+", "", designed_seq or "").upper()
    meta["original_length"] = len(compact)
    if not compact:
        return _drop(meta, "empty_sequence")

    if "XXX" in compact:
        compact = compact.replace("XXX", "TYG")
        meta["replaced_XXX_to_TYG"] = True

    nonstandard = sorted(set(compact) - STANDARD_AA)
    if nonstandard:
        meta["nonstandard_symbols"] = "".join(nonstandard)
        return _drop(meta, "nonstandard_amino_acid")

    if not 180 <= len(compact) <= 280:
        return _drop(meta, f"unreliable_length_{len(compact)}")

    alignment = _align_to_wt(wt_seq, compact)
    final_chars = list(wt_seq)
    aligned_pairs = 0
    identical_pairs = 0

    for (wt_start, wt_end), (query_start, query_end) in zip(*alignment.aligned):
        block_length = wt_end - wt_start
        if block_length != query_end - query_start:
            return _drop(meta, "unexpected_alignment_block")
        for offset in range(block_length):
            wt_index = wt_start + offset
            query_index = query_start + offset
            residue = compact[query_index]
            final_chars[wt_index] = residue
            aligned_pairs += 1
            if residue == wt_seq[wt_index]:
                identical_pairs += 1

    identity = identical_pairs / aligned_pairs if aligned_pairs else 0.0
    meta["aligned_pairs"] = aligned_pairs
    meta["alignment_identity"] = f"{identity:.6f}"
    meta["alignment_score"] = f"{float(alignment.score):.6f}"

    if aligned_pairs < 200:
        return _drop(meta, f"low_alignment_coverage_{aligned_pairs}")
    if identity < 0.35:
        return _drop(meta, f"low_alignment_identity_{identity:.3f}")

    if final_chars[0] != wt_seq[0]:
        final_chars[0] = wt_seq[0]
        meta["forced_start_M"] = True

    if "".join(final_chars[64:67]) != wt_seq[64:67]:
        final_chars[64:67] = list(wt_seq[64:67])
        meta["forced_TYG_65_67"] = True

    if "".join(final_chars[-6:]) != wt_seq[-6:]:
        final_chars[-6:] = list(wt_seq[-6:])
        meta["forced_terminal_tail"] = True

    final_seq = "".join(final_chars)
    errors = _standardized_sequence_errors(final_seq, wt_seq)
    if errors:
        return _drop(meta, ";".join(errors))

    meta["standardized_length"] = len(final_seq)
    meta["starts_with_M"] = final_seq.startswith("M")
    meta["has_TYG_65_67"] = final_seq[64:67] == "TYG"
    meta["has_terminal_MDELYK"] = final_seq.endswith(wt_seq[-6:]) or SFGFP_TAIL_MOTIF in final_seq[-12:]
    meta["standard_aa_only"] = STANDARD_AA_PATTERN.fullmatch(final_seq) is not None
    return final_seq, meta


def _drop(meta: dict[str, object], reason: str) -> tuple[str, dict[str, object]]:
    meta["dropped"] = True
    meta["drop_reason"] = reason
    return "", meta


def _align_to_wt(wt_seq: str, query_seq: str):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -0.5
    try:
        aligner.end_deletion_score = 0.0
        aligner.end_insertion_score = 0.0
    except AttributeError:
        aligner.query_end_gap_score = 0.0
        aligner.target_end_gap_score = 0.0
    return aligner.align(wt_seq, query_seq)[0]


def _standardized_sequence_errors(sequence: str, wt_seq: str) -> list[str]:
    errors: list[str] = []
    if len(sequence) != 238:
        errors.append(f"length_not_238_{len(sequence)}")
    if not sequence.startswith("M"):
        errors.append("not_starting_with_M")
    if sequence[64:67] != "TYG":
        errors.append(f"TYG_65_67_missing_found_{sequence[64:67]}")
    if not (sequence.endswith(wt_seq[-6:]) or SFGFP_TAIL_MOTIF in sequence[-12:]):
        errors.append("terminal_MDELYK_missing")
    if STANDARD_AA_PATTERN.fullmatch(sequence) is None:
        errors.append("nonstandard_amino_acid")
    return errors


def build_standardized_candidate_pool(
    source_fastas: Sequence[tuple[str, Path]],
    wt_seq: str,
    output_fasta: Path,
    manifest_csv: Path,
    source_metadata: Mapping[str, Mapping[str, object]] | None = None,
) -> dict[str, object]:
    """标准化、去重并写出统一的 238 aa 候选池。"""

    manifest_rows: list[dict[str, object]] = []
    kept_records: list[tuple[str, str]] = []
    seen_sequences: dict[str, str] = {}
    source_counts: Counter[str] = Counter()
    drop_reason_counts: Counter[str] = Counter()
    skipped_sources: list[str] = []
    raw_candidate_count = 0
    standardized_success_count = 0
    deduplicated_count = 0
    source_metadata = source_metadata or {}

    for source_name, fasta_path in source_fastas:
        if not fasta_path.is_file():
            skipped_sources.append(f"{source_name}:{fasta_path}")
            continue

        records = read_fasta_records(fasta_path)
        source_counts[source_name] += len(records)
        raw_candidate_count += len(records)

        for header, original_sequence in records:
            final_seq, meta = standardize_to_sfgfp_238(original_sequence, wt_seq)
            row = _manifest_row(
                source_name,
                header,
                original_sequence,
                final_seq,
                meta,
                source_metadata.get(source_name) or source_metadata.get(str(fasta_path)) or {},
            )

            if bool(meta["dropped"]):
                drop_reason_counts[str(meta["drop_reason"])] += 1
                manifest_rows.append(row)
                continue

            standardized_success_count += 1
            if final_seq in seen_sequences:
                deduplicated_count += 1
                row["standardized_id"] = seen_sequences[final_seq]
                row["was_deduplicated"] = True
                row["dropped"] = True
                row["drop_reason"] = "duplicate_standardized_sequence"
                drop_reason_counts["duplicate_standardized_sequence"] += 1
                manifest_rows.append(row)
                continue

            standardized_id = f"std_sfgfp_238_{len(kept_records) + 1:04d}"
            seen_sequences[final_seq] = standardized_id
            row["standardized_id"] = standardized_id
            manifest_rows.append(row)
            kept_records.append(
                (
                    f"{standardized_id} source={source_name} original_header={header}",
                    final_seq,
                )
            )

    manifest_csv.parent.mkdir(parents=True, exist_ok=True)
    with manifest_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(manifest_rows)

    write_fasta_records(output_fasta, kept_records)

    if not kept_records:
        raise ValueError(f"No standardized 238-aa sfGFP candidates were retained; see {manifest_csv}")

    kept_sequences = [sequence for _header, sequence in kept_records]
    summary = {
        "raw_candidate_count": raw_candidate_count,
        "standardized_success_count": standardized_success_count,
        "dropped_count": sum(1 for row in manifest_rows if row["dropped"]),
        "deduplicated_count": deduplicated_count,
        "kept_count": len(kept_records),
        "source_counts": dict(source_counts),
        "skipped_sources": skipped_sources,
        "drop_reason_counts": dict(drop_reason_counts),
        "length_distribution": dict(sorted(Counter(map(len, kept_sequences)).items())),
        "tyg_65_67_pass_count": sum(1 for sequence in kept_sequences if sequence[64:67] == "TYG"),
        "terminal_mdel_yk_pass_count": sum(1 for sequence in kept_sequences if sequence.endswith(wt_seq[-6:])),
    }
    return summary


def _manifest_row(
    source_name: str,
    header: str,
    original_sequence: str,
    final_seq: str,
    meta: dict[str, object],
    lineage_meta: Mapping[str, object] | None = None,
) -> dict[str, object]:
    lineage_meta = lineage_meta or {}
    return {
        "standardized_id": "",
        "source": source_name,
        "original_header": header,
        "original_length": meta.get("original_length", len(original_sequence)),
        "standardized_length": len(final_seq) if final_seq else 0,
        "starts_with_M": bool(final_seq.startswith("M")) if final_seq else False,
        "has_TYG_65_67": bool(final_seq[64:67] == "TYG") if len(final_seq) >= 67 else False,
        "has_terminal_MDELYK": bool(final_seq.endswith(SFGFP_TAIL_MOTIF)) if final_seq else False,
        "standard_aa_only": STANDARD_AA_PATTERN.fullmatch(final_seq) is not None if final_seq else False,
        "was_deduplicated": False,
        "dropped": bool(meta.get("dropped", False)),
        "drop_reason": meta.get("drop_reason", ""),
        "original_sequence": re.sub(r"\s+", "", original_sequence or "").upper(),
        "standardized_sequence": final_seq,
        "esm3_refinement_applied": lineage_meta.get("esm3_refinement_applied", ""),
        "mpnn_seed_id": lineage_meta.get("mpnn_seed_id", ""),
        "smart_mask_ratio": lineage_meta.get("smart_mask_ratio", ""),
        "esm3_temperature": lineage_meta.get("esm3_temperature", ""),
        "esm3_num_steps": lineage_meta.get("esm3_num_steps", ""),
        "brightness_prior_smartmask_enabled": lineage_meta.get("brightness_prior_smartmask_enabled", ""),
        "brightness_prior_global_multiplier": lineage_meta.get("brightness_prior_global_multiplier", ""),
        "brightness_prior_secondary_multiplier": lineage_meta.get("brightness_prior_secondary_multiplier", ""),
        "brightness_prior_mask_indices_0based": lineage_meta.get("brightness_prior_mask_indices_0based", ""),
        "brightness_prior_template_hint": lineage_meta.get("brightness_prior_template_hint", ""),
        "brightness_prior_fixed_jsonl_used": lineage_meta.get("brightness_prior_fixed_jsonl_used", ""),
        "target_steering_enabled": lineage_meta.get("target_steering_enabled", ""),
        "target_steering_profile": lineage_meta.get("target_steering_profile", ""),
        "target_steering_mode": lineage_meta.get("target_steering_mode", ""),
        "target_steering_pairs_238": lineage_meta.get("target_steering_pairs_238", ""),
        "target_steering_pairs_0based": lineage_meta.get("target_steering_pairs_0based", ""),
        "replaced_XXX_to_TYG": bool(meta.get("replaced_XXX_to_TYG", False)),
        "forced_start_M": bool(meta.get("forced_start_M", False)),
        "forced_TYG_65_67": bool(meta.get("forced_TYG_65_67", False)),
        "forced_terminal_tail": bool(meta.get("forced_terminal_tail", False)),
        "alignment_identity": meta.get("alignment_identity", ""),
        "aligned_pairs": meta.get("aligned_pairs", 0),
        "alignment_score": meta.get("alignment_score", ""),
    }


def expand_visible_3di_to_sfgfp_238(
    raw_3di: str,
    *,
    first_atom_resseq: int = 2,
    last_atom_resseq: int = 232,
    chromophore_resseq: set[int] | None = None,
    full_length: int = 238,
) -> str:
    """把 mini3di 对 2B3P 可见普通残基生成的 3Di 扩展到 sfGFP 238 aa 全长坐标。"""

    chromophore_resseq = chromophore_resseq or {65, 66, 67}
    raw = re.sub(r"\s+", "", raw_3di or "").lower()
    visible_positions = [
        resseq
        for resseq in range(first_atom_resseq, last_atom_resseq + 1)
        if resseq not in chromophore_resseq
    ]
    if len(raw) != len(visible_positions):
        raise ValueError(
            "Unexpected raw 3Di length for full238 expansion: "
            f"raw={len(raw)}, expected={len(visible_positions)}"
        )

    full_tokens = ["#"] * full_length
    raw_index = 0
    for resseq in range(first_atom_resseq, last_atom_resseq + 1):
        index = resseq - 1
        if resseq in chromophore_resseq:
            full_tokens[index] = "#"
        else:
            full_tokens[index] = raw[raw_index]
            raw_index += 1

    if raw_index != len(raw):
        raise ValueError("Not all raw 3Di tokens were consumed during full238 expansion.")
    full_3di = "".join(full_tokens)
    if len(full_3di) != full_length:
        raise ValueError(f"Expanded 3Di length is {len(full_3di)}, expected {full_length}.")
    if "#" not in full_3di:
        raise ValueError("Expanded full238 3Di cache unexpectedly contains no # tokens.")
    return full_3di


def export_top_saprot_for_alphafold(
    saprot_scores_csv: Path,
    wt_seq: str,
    output_fasta: Path,
    output_csv: Path,
    *,
    top_n: int = 15,
    source_fasta: Path | None = None,
) -> dict[str, object]:
    """导出 SaProt Top 记录给 AlphaFold，且不改变任何已打分序列。"""

    with saprot_scores_csv.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        ranked_rows = list(reader)

    export_rows: list[dict[str, object]] = []
    fasta_records: list[tuple[str, str]] = []

    for fallback_rank, row in enumerate(ranked_rows[:top_n], start=1):
        original_id = row.get("Seq_ID") or row.get("seq_id") or f"rank_{fallback_rank}"
        rank = int(float(row.get("Rank") or fallback_rank))
        scored_sequence = re.sub(r"\s+", "", row.get("Sequence") or row.get("sequence") or "").upper()
        exported_sequence = scored_sequence

        if scored_sequence != exported_sequence:
            raise AssertionError(f"{original_id}: scored and exported sequence differ")

        errors = _standardized_sequence_errors(exported_sequence, wt_seq)
        if errors:
            raise AssertionError(f"{original_id}: invalid AlphaFold export sequence: {';'.join(errors)}")

        candidate_id = f"candidate_{fallback_rank:03d}"
        export_rows.append(
            {
                "candidate_id": candidate_id,
                "original_id": original_id,
                "rank": rank,
                "pll": row.get("PLL") or row.get("pll") or "",
                "pll_per_residue": row.get("PLL_per_residue") or row.get("pll_per_residue") or "",
                "original_scored_sequence": scored_sequence,
                "exported_sequence": exported_sequence,
                "source_fasta": str(source_fasta) if source_fasta else "",
                "stage": "standardized_238_saprot_for_manual_alphafold_export",
            }
        )
        fasta_records.append(
            (
                f"{candidate_id}|original_id={original_id}|rank={rank}|length={len(exported_sequence)}",
                exported_sequence,
            )
        )

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        fieldnames = [
            "candidate_id",
            "original_id",
            "rank",
            "pll",
            "pll_per_residue",
            "original_scored_sequence",
            "exported_sequence",
            "source_fasta",
            "stage",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(export_rows)

    write_fasta_records(output_fasta, fasta_records)
    return {"exported_count": len(export_rows), "output_fasta": str(output_fasta), "output_csv": str(output_csv)}


def validate_standardized_submission_csv(
    submission_path: Path,
    wt_seq: str,
    *,
    max_candidates: int = 15,
) -> list[dict[str, str]]:
    """校验标准化 238 aa 分支的比赛提交 CSV。"""

    expected_columns = ["Team_Name", "Seq_ID", "Sequence"]
    banned_symbols = set("*XBZJUO")
    with submission_path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != expected_columns:
            raise AssertionError(f"Unexpected submission columns: {reader.fieldnames}")
        rows = list(reader)

    if len(rows) > max_candidates:
        raise AssertionError(f"Too many candidates: {len(rows)} > {max_candidates}")

    for row in rows:
        sequence_id = row["Seq_ID"]
        sequence = row["Sequence"]
        if len(sequence) != 238:
            raise AssertionError(f"{sequence_id}: length is {len(sequence)}, expected 238")
        if not 220 <= len(sequence) <= 250:
            raise AssertionError(f"{sequence_id}: length outside 220-250 aa range")
        if not sequence.startswith("M"):
            raise AssertionError(f"{sequence_id}: sequence does not start with M")
        if STANDARD_AA_PATTERN.fullmatch(sequence) is None:
            raise AssertionError(f"{sequence_id}: sequence contains non-standard amino acids")
        bad_found = sorted(set(sequence) & banned_symbols)
        if bad_found:
            raise AssertionError(f"{sequence_id}: banned symbols present: {''.join(bad_found)}")
        if sequence[64:67] != "TYG":
            raise AssertionError(f"{sequence_id}: positions 65-67 are {sequence[64:67]}, expected TYG")
        if not sequence.endswith(wt_seq[-6:]):
            raise AssertionError(f"{sequence_id}: sfGFP C-terminal tail is not preserved")
    return rows
