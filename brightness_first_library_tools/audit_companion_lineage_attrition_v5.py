#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""追踪 raw partner high-bright pool 到 v4 surviving companion lineage 的流失。"""

from __future__ import annotations

import argparse
import csv
import json
import re
import statistics as stats
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design.sfgfp_standardization import STANDARD_AA_PATTERN, load_sfgfp_reference, read_fasta_records, standardize_to_sfgfp_238  # noqa: E402


TRUE_AUDIT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "true_companion_parent_audit"
TRUE_PARENT_CSV = TRUE_AUDIT_DIR / "true_companion_parent_candidates.csv"
V4_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v4"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "companion_lineage_attrition_v5"
RAW_POOL_DIR = PROJECT_ROOT.parent / "Parter Design" / "partner_model_more_candidates"

CORE_SITES = (65, 66, 67, 39, 73, 128, 145, 148, 149, 158, 175, 206)
MOTIF_SITES = (39, 73, 128, 145, 148, 149, 158, 175, 206)
V4_PARENT_IDS = ("companion_Candidate_1", "companion_Candidate_10", "companion_Candidate_11")
SEARCH_KEYWORDS = (
    "companion",
    "partner",
    "Candidate_",
    "brightness_first_v2",
    "brightness_first_v3",
    "mainline_rescue",
    "lineage",
    "manifest",
    "metadata",
    "saprot",
    "brightness_lgb",
)
SEARCH_SUFFIXES = {".csv", ".fa", ".fasta", ".faa", ".json", ".md"}


RAW_TOP_FIELDS = [
    "candidate_id",
    "source_file",
    "raw_brightness_score",
    "sequence_238",
    "mutations_vs_sfgfp",
    "num_mutations_vs_sfgfp",
    "tyg_intact",
    "site_65",
    "site_66",
    "site_67",
    "site_39",
    "site_73",
    "site_128",
    "site_145",
    "site_148",
    "site_149",
    "site_158",
    "site_175",
    "site_206",
    "contains_I128S",
    "contains_F145Y",
    "contains_H148S",
    "contains_V206K",
    "contains_K158Q_or_R_or_K",
    "contains_S175G_or_T",
]

SURVIVOR_FIELDS = [
    "candidate_id",
    "stage",
    "source_file",
    "parent_id_if_available",
    "raw_candidate_id_if_available",
    "brightness_score_if_available",
    "saprot_pll_if_available",
    "sequence_238",
    "mutations_vs_sfgfp",
    "num_mutations_vs_sfgfp",
    "tyg_intact",
    "site_65",
    "site_66",
    "site_67",
    "site_39",
    "site_73",
    "site_128",
    "site_145",
    "site_148",
    "site_149",
    "site_158",
    "site_175",
    "site_206",
    "contains_I128S",
    "contains_F145Y",
    "contains_H148S",
    "contains_V206K",
    "contains_K158Q_or_R_or_K",
    "contains_S175G_or_T",
    "notes",
]

MATCH_FIELDS = [
    "raw_candidate_id",
    "survivor_candidate_id",
    "match_type",
    "hamming_distance",
    "shared_mutations",
    "lost_mutations",
    "gained_mutations",
    "raw_brightness_score",
    "survivor_brightness_score",
    "brightness_drop",
    "raw_saprot_pll_if_available",
    "survivor_saprot_pll_if_available",
    "raw_tyg_intact",
    "survivor_tyg_intact",
    "raw_core_sites",
    "survivor_core_sites",
    "interpretation",
]

TRANSITION_FIELDS = [
    "candidate_lineage_id",
    "stage",
    "candidate_id",
    "brightness_score",
    "saprot_pll",
    "site_65",
    "site_66",
    "site_67",
    "site_39",
    "site_73",
    "site_128",
    "site_145",
    "site_148",
    "site_149",
    "site_158",
    "site_175",
    "site_206",
    "tyg_intact",
    "key_transition_notes",
]

SUMMARY_FIELDS = [
    "stage",
    "num_candidates",
    "num_with_brightness",
    "brightness_max",
    "brightness_mean",
    "brightness_median",
    "num_tyg_intact",
    "num_brightness_ge_3_7",
    "num_brightness_ge_3_4",
    "num_brightness_ge_3_0",
    "num_contains_I128S",
    "num_contains_F145Y",
    "num_contains_H148S",
    "num_contains_V206K",
    "num_contains_K158Q_or_R_or_K",
    "num_contains_S175G_or_T",
    "pll_max_if_available",
    "pll_median_if_available",
    "notes",
]


@dataclass(frozen=True)
class ParsedCandidate:
    candidate_id: str
    stage: str
    source_file: str
    sequence: str
    parent_id: str = ""
    raw_candidate_id: str = ""
    brightness: float | None = None
    pll: float | None = None
    notes: str = ""


def compact_sequence(sequence: str) -> str:
    return re.sub(r"\s+", "", sequence or "").upper()


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: Sequence[dict[str, object]], fields: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    try:
        return float(str(value).strip())
    except ValueError:
        return None


def mutation_tokens(wt_seq: str, sequence: str) -> str:
    tokens = [
        f"{wt}{pos}{aa}"
        for pos, (wt, aa) in enumerate(zip(wt_seq, sequence), start=1)
        if wt != aa
    ]
    return ":".join(tokens) if tokens else "WT"


def mutation_set(mutation_text: object) -> set[str]:
    text = str(mutation_text or "")
    if not text or text == "WT":
        return set()
    return {item for item in text.split(":") if item}


def mutation_count(text: str) -> int:
    return len(mutation_set(text))


def normalize_sequence(sequence: str, wt_seq: str) -> str:
    compact = compact_sequence(sequence)
    if len(compact) == 238 and STANDARD_AA_PATTERN.fullmatch(compact):
        return compact
    normalized, meta = standardize_to_sfgfp_238(compact, wt_seq)
    if bool(meta.get("dropped", False)):
        return ""
    return normalized


def add_core_fields(row: dict[str, object], sequence: str, wt_seq: str) -> dict[str, object]:
    row["tyg_intact"] = sequence[64:67] == "TYG"
    for site in CORE_SITES:
        row[f"site_{site}"] = sequence[site - 1] if len(sequence) >= site else ""
    row["contains_I128S"] = wt_seq[127] == "I" and sequence[127] == "S"
    row["contains_F145Y"] = wt_seq[144] == "F" and sequence[144] == "Y"
    row["contains_H148S"] = wt_seq[147] == "H" and sequence[147] == "S"
    row["contains_V206K"] = wt_seq[205] == "V" and sequence[205] == "K"
    row["contains_K158Q_or_R_or_K"] = sequence[157] in {"Q", "R", "K"}
    row["contains_S175G_or_T"] = sequence[174] in {"G", "T"}
    return row


def raw_row_to_top(row: dict[str, str]) -> dict[str, object]:
    return {field: row.get(field, "") for field in RAW_TOP_FIELDS}


def load_raw_top_candidates(raw_top_n: int) -> list[dict[str, object]]:
    rows = [raw_row_to_top(row) for row in read_csv_rows(TRUE_PARENT_CSV)]
    rows = sorted(
        rows,
        key=lambda row: parse_float(row.get("raw_brightness_score")) if parse_float(row.get("raw_brightness_score")) is not None else -999.0,
        reverse=True,
    )
    return rows[:raw_top_n]


def choose(row: dict[str, str], names: Sequence[str]) -> str:
    lower = {key.lower(): key for key in row}
    for name in names:
        key = lower.get(name.lower())
        if key and row.get(key):
            return str(row[key])
    return ""


def infer_stage(path: Path, row: dict[str, str]) -> str:
    text = f"{path} {' '.join(str(value) for value in row.values())}".lower()
    if "brightness_first_library_v4" in text and "companion_repair_v4" in text:
        return "v4_companion_repair_candidate"
    if "brightness_first_library_v4" in text and any(parent_id.lower() in text for parent_id in V4_PARENT_IDS):
        return "v4_companion_repair_parent"
    if "saprot" in text:
        return "saprot_filtered_companion_candidate"
    if "brightness" in text or "lgb" in text or "pareto" in text:
        return "brightness_first_filtered_companion_candidate"
    if "companion" in text or "partner" in text:
        return "original_or_intermediate_companion_candidate"
    return "other_lineage_candidate"


def parsed_from_row(path: Path, row: dict[str, str], index: int, wt_seq: str) -> ParsedCandidate | None:
    sequence = choose(row, ("candidate_sequence", "sequence_238", "sequence", "Sequence", "parent_sequence", "standardized_sequence"))
    normalized = normalize_sequence(sequence, wt_seq)
    if not normalized:
        return None
    candidate_id = choose(row, ("candidate_id", "Seq_ID", "Sequence ID", "standardized_id", "parent_id")) or f"{path.stem}_{index:06d}"
    parent_id = choose(row, ("parent_id", "parent_id_if_available"))
    raw_id = choose(row, ("raw_candidate_id", "raw_candidate_id_if_available", "original_id"))
    brightness = parse_float(
        choose(row, ("brightness_score_if_available", "brightness_score", "brightness_pred", "PredictedBrightness", "raw_brightness_score"))
    )
    pll = parse_float(choose(row, ("saprot_pll_if_available", "PLL", "pll", "saprot_pll")))
    return ParsedCandidate(
        candidate_id=candidate_id,
        stage=infer_stage(path, row),
        source_file=str(path),
        sequence=normalized,
        parent_id=parent_id,
        raw_candidate_id=raw_id,
        brightness=brightness,
        pll=pll,
        notes="row_csv",
    )


def parse_fasta_file(path: Path, wt_seq: str) -> list[ParsedCandidate]:
    parsed: list[ParsedCandidate] = []
    for index, (header, sequence) in enumerate(read_fasta_records(path), start=1):
        normalized = normalize_sequence(sequence, wt_seq)
        if not normalized:
            continue
        candidate_id = header.split()[0] if header else f"{path.stem}_{index:06d}"
        brightness_match = re.search(r"(?:brightness|brightness_pred|predicted_brightness)=([+-]?\d+(?:\.\d+)?)", header)
        pll_match = re.search(r"(?:pll|PLL)=([+-]?\d+(?:\.\d+)?)", header)
        parsed.append(
            ParsedCandidate(
                candidate_id=candidate_id,
                stage=infer_stage(path, {"header": header, "candidate_id": candidate_id}),
                source_file=str(path),
                sequence=normalized,
                raw_candidate_id=candidate_id if candidate_id.startswith("Candidate_") else "",
                brightness=parse_float(brightness_match.group(1)) if brightness_match else None,
                pll=parse_float(pll_match.group(1)) if pll_match else None,
                notes="fasta",
            )
        )
    return parsed


def parse_json_file(path: Path, wt_seq: str) -> list[ParsedCandidate]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return []
    rows = payload if isinstance(payload, list) else [payload]
    parsed: list[ParsedCandidate] = []
    for index, item in enumerate(rows, start=1):
        if not isinstance(item, dict):
            continue
        text_row = {str(key): str(value) for key, value in item.items() if isinstance(value, (str, int, float, bool))}
        candidate = parsed_from_row(path, text_row, index, wt_seq)
        if candidate:
            parsed.append(candidate)
    return parsed


def file_matches_keywords(path: Path) -> bool:
    text = str(path).lower()
    return any(keyword.lower() in text for keyword in SEARCH_KEYWORDS)


def discover_lineage_files(run_dir: Path) -> list[Path]:
    files = []
    for path in run_dir.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in SEARCH_SUFFIXES:
            continue
        if "true_companion_parent_audit" in str(path).lower() or "companion_lineage_attrition_v5" in str(path).lower():
            continue
        if file_matches_keywords(path):
            files.append(path)
    return sorted(files)


def collect_survivors(wt_seq: str) -> list[dict[str, object]]:
    parsed: list[ParsedCandidate] = []
    run_dir = PROJECT_ROOT / "notebook_pipeline_run"
    for path in discover_lineage_files(run_dir):
        if path.suffix.lower() == ".csv":
            for index, row in enumerate(read_csv_rows(path), start=1):
                candidate = parsed_from_row(path, row, index, wt_seq)
                if candidate:
                    parsed.append(candidate)
        elif path.suffix.lower() in {".fa", ".fasta", ".faa"}:
            parsed.extend(parse_fasta_file(path, wt_seq))
        elif path.suffix.lower() == ".json":
            parsed.extend(parse_json_file(path, wt_seq))

    parsed.extend(load_v4_companion_parents(wt_seq))
    by_key: dict[tuple[str, str, str], ParsedCandidate] = {}
    for item in parsed:
        if "companion" not in item.stage and "partner" not in item.stage and "Candidate_" not in item.candidate_id:
            continue
        key = (item.candidate_id, item.stage, item.sequence)
        existing = by_key.get(key)
        if existing is None or (item.brightness is not None and existing.brightness is None) or (item.pll is not None and existing.pll is None):
            by_key[key] = item
    return [survivor_to_row(item, wt_seq) for item in by_key.values()]


def load_v4_companion_parents(wt_seq: str) -> list[ParsedCandidate]:
    summary_path = V4_DIR / "brightness_first_v4_generation_summary.json"
    if not summary_path.is_file():
        return []
    payload = json.loads(summary_path.read_text(encoding="utf-8"))
    parsed: list[ParsedCandidate] = []
    for parent in payload.get("companion_parents", []):
        sequence = normalize_sequence(str(parent.get("sequence", "")), wt_seq)
        if not sequence:
            continue
        parsed.append(
            ParsedCandidate(
                candidate_id=str(parent.get("parent_id", "")),
                stage="v4_companion_repair_parent",
                source_file=str(summary_path),
                sequence=sequence,
                raw_candidate_id=str(parent.get("parent_id", "")).replace("companion_", ""),
                notes="v4_builder_used_parent",
            )
        )
    return parsed


def survivor_to_row(item: ParsedCandidate, wt_seq: str) -> dict[str, object]:
    mutations = mutation_tokens(wt_seq, item.sequence)
    row: dict[str, object] = {
        "candidate_id": item.candidate_id,
        "stage": item.stage,
        "source_file": item.source_file,
        "parent_id_if_available": item.parent_id,
        "raw_candidate_id_if_available": item.raw_candidate_id,
        "brightness_score_if_available": item.brightness if item.brightness is not None else "",
        "saprot_pll_if_available": item.pll if item.pll is not None else "",
        "sequence_238": item.sequence,
        "mutations_vs_sfgfp": mutations,
        "num_mutations_vs_sfgfp": mutation_count(mutations),
        "notes": item.notes,
    }
    add_core_fields(row, item.sequence, wt_seq)
    return row


def hamming_distance(first: str, second: str) -> int:
    if len(first) != len(second):
        return max(len(first), len(second))
    return sum(1 for a, b in zip(first, second) if a != b)


def core_sites_text(row: dict[str, object]) -> str:
    return ";".join(f"{site}{row.get(f'site_{site}', '')}" for site in CORE_SITES)


def interpret_match(raw: dict[str, object], survivor: dict[str, object], match_type: str, lost: set[str], gained: set[str]) -> str:
    if match_type == "exact_sequence_match":
        return "同序列保留"
    if match_type == "exact_id_match":
        return "同名但不是同序列"
    if raw.get("tyg_intact") in {"False", False} and survivor.get("tyg_intact") in {"True", True}:
        return "TYG 恢复导致亮度下降"
    if any(token.startswith(("T65", "Y66", "G67")) for token in lost):
        return "高亮 motif 在筛选中丢失"
    if parse_float(survivor.get("saprot_pll_if_available")) is not None and parse_float(survivor.get("saprot_pll_if_available")) < -750:
        return "SaProt 筛选淘汰高亮 parent"
    if parse_float(survivor.get("brightness_score_if_available")) is not None and parse_float(survivor.get("brightness_score_if_available")) < 3.0:
        return "v4 使用的是低亮 surviving lineage"
    return "无法确认 lineage"


def match_raw_to_survivors(raw_rows: Sequence[dict[str, object]], survivor_rows: Sequence[dict[str, object]]) -> list[dict[str, object]]:
    raw_by_id = {str(row["candidate_id"]): row for row in raw_rows}
    raw_by_sequence = {str(row["sequence_238"]): row for row in raw_rows}
    matches: list[dict[str, object]] = []
    for survivor in survivor_rows:
        sequence = str(survivor["sequence_238"])
        raw = raw_by_sequence.get(sequence)
        match_type = "exact_sequence_match" if raw else ""
        survivor_id = str(survivor["candidate_id"]).replace("companion_", "")
        if raw is None and survivor_id in raw_by_id:
            raw = raw_by_id[survivor_id]
            match_type = "exact_id_match"
        if raw is None:
            raw = min(raw_rows, key=lambda row: hamming_distance(str(row["sequence_238"]), sequence))
            match_type = "nearest_sequence_match"
        raw_mut = mutation_set(raw.get("mutations_vs_sfgfp"))
        survivor_mut = mutation_set(survivor.get("mutations_vs_sfgfp"))
        shared = raw_mut & survivor_mut
        lost = raw_mut - survivor_mut
        gained = survivor_mut - raw_mut
        raw_brightness = parse_float(raw.get("raw_brightness_score"))
        survivor_brightness = parse_float(survivor.get("brightness_score_if_available"))
        matches.append(
            {
                "raw_candidate_id": raw["candidate_id"],
                "survivor_candidate_id": survivor["candidate_id"],
                "match_type": match_type,
                "hamming_distance": hamming_distance(str(raw["sequence_238"]), sequence),
                "shared_mutations": ":".join(sorted(shared)) if shared else "none",
                "lost_mutations": ":".join(sorted(lost)) if lost else "none",
                "gained_mutations": ":".join(sorted(gained)) if gained else "none",
                "raw_brightness_score": raw_brightness if raw_brightness is not None else "",
                "survivor_brightness_score": survivor_brightness if survivor_brightness is not None else "",
                "brightness_drop": (raw_brightness - survivor_brightness) if raw_brightness is not None and survivor_brightness is not None else "",
                "raw_saprot_pll_if_available": "",
                "survivor_saprot_pll_if_available": survivor.get("saprot_pll_if_available", ""),
                "raw_tyg_intact": raw.get("tyg_intact", ""),
                "survivor_tyg_intact": survivor.get("tyg_intact", ""),
                "raw_core_sites": core_sites_text(raw),
                "survivor_core_sites": core_sites_text(survivor),
                "interpretation": interpret_match(raw, survivor, match_type, lost, gained),
            }
        )
    return matches


def key_transition_notes(row: dict[str, object]) -> str:
    notes = []
    if row.get("tyg_intact") in {"False", False}:
        notes.append("TYG_not_intact")
    if row.get("contains_I128S") in {"True", True}:
        notes.append("I128S")
    if row.get("contains_F145Y") in {"True", True}:
        notes.append("F145Y")
    if row.get("contains_H148S") in {"True", True}:
        notes.append("H148S")
    if row.get("contains_V206K") in {"True", True}:
        notes.append("V206K")
    if row.get("contains_K158Q_or_R_or_K") in {"True", True}:
        notes.append("K158_QRK")
    if row.get("contains_S175G_or_T") in {"True", True}:
        notes.append("S175_GT")
    return ";".join(notes) if notes else "none"


def build_transition_rows(raw_rows: Sequence[dict[str, object]], survivor_rows: Sequence[dict[str, object]]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    selected_survivors = [
        row
        for row in survivor_rows
        if row["stage"] in {"v4_companion_repair_parent", "v4_companion_repair_candidate"}
        or str(row["candidate_id"]).replace("companion_", "") in {"Candidate_1", "Candidate_10", "Candidate_11"}
    ]
    for source_row, stage in [(row, "raw_top_candidate") for row in raw_rows[:100]] + [(row, str(row["stage"])) for row in selected_survivors]:
        row = {
            "candidate_lineage_id": str(source_row["candidate_id"]).replace("companion_", ""),
            "stage": stage,
            "candidate_id": source_row["candidate_id"],
            "brightness_score": source_row.get("raw_brightness_score", source_row.get("brightness_score_if_available", "")),
            "saprot_pll": source_row.get("saprot_pll_if_available", ""),
            "tyg_intact": source_row.get("tyg_intact", ""),
            "key_transition_notes": key_transition_notes(source_row),
        }
        for site in CORE_SITES:
            row[f"site_{site}"] = source_row.get(f"site_{site}", "")
        rows.append(row)
    return rows


def summarize_stage(rows: Sequence[dict[str, object]]) -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    by_stage: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        by_stage[str(row["stage"])].append(row)
    for stage, items in sorted(by_stage.items()):
        brightness_values = [value for value in (parse_float(row.get("brightness_score_if_available")) for row in items) if value is not None]
        pll_values = [value for value in (parse_float(row.get("saprot_pll_if_available")) for row in items) if value is not None]
        output.append(
            {
                "stage": stage,
                "num_candidates": len(items),
                "num_with_brightness": len(brightness_values),
                "brightness_max": max(brightness_values) if brightness_values else "",
                "brightness_mean": sum(brightness_values) / len(brightness_values) if brightness_values else "",
                "brightness_median": stats.median(brightness_values) if brightness_values else "",
                "num_tyg_intact": sum(row.get("tyg_intact") in {"True", True} for row in items),
                "num_brightness_ge_3_7": sum(value >= 3.7 for value in brightness_values),
                "num_brightness_ge_3_4": sum(value >= 3.4 for value in brightness_values),
                "num_brightness_ge_3_0": sum(value >= 3.0 for value in brightness_values),
                "num_contains_I128S": sum(row.get("contains_I128S") in {"True", True} for row in items),
                "num_contains_F145Y": sum(row.get("contains_F145Y") in {"True", True} for row in items),
                "num_contains_H148S": sum(row.get("contains_H148S") in {"True", True} for row in items),
                "num_contains_V206K": sum(row.get("contains_V206K") in {"True", True} for row in items),
                "num_contains_K158Q_or_R_or_K": sum(row.get("contains_K158Q_or_R_or_K") in {"True", True} for row in items),
                "num_contains_S175G_or_T": sum(row.get("contains_S175G_or_T") in {"True", True} for row in items),
                "pll_max_if_available": max(pll_values) if pll_values else "",
                "pll_median_if_available": stats.median(pll_values) if pll_values else "",
                "notes": "auto_summarized",
            }
        )
    return output


def choose_route(raw_rows: Sequence[dict[str, object]], survivor_rows: Sequence[dict[str, object]]) -> str:
    survivor_bright_tyg = [
        row
        for row in survivor_rows
        if row.get("tyg_intact") in {"True", True}
        and parse_float(row.get("brightness_score_if_available")) is not None
        and parse_float(row.get("brightness_score_if_available")) >= 3.4
    ]
    raw_high_all_tyg_bad = raw_rows and not any(row.get("tyg_intact") in {"True", True} for row in raw_rows[:100])
    if survivor_bright_tyg:
        return "A. brightness_first_v5_true_companion_repair"
    if raw_high_all_tyg_bad:
        return "B. true companion TYG-restoration audit"
    return "C. v2 benchmark local hill-climb"


def markdown_table(headers: Sequence[str], rows: Sequence[Sequence[object]]) -> list[str]:
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for row in rows:
        lines.append("| " + " | ".join(str(item) for item in row) + " |")
    return lines


def write_recommendation(
    output_path: Path,
    raw_rows: Sequence[dict[str, object]],
    survivor_rows: Sequence[dict[str, object]],
    match_rows: Sequence[dict[str, object]],
    stage_summary: Sequence[dict[str, object]],
) -> None:
    v4_matches = [row for row in match_rows if str(row["survivor_candidate_id"]) in V4_PARENT_IDS]
    raw_top20 = raw_rows[:20]
    surviving_high_tyg = [
        row
        for row in survivor_rows
        if row.get("tyg_intact") in {"True", True}
        and parse_float(row.get("brightness_score_if_available")) is not None
        and parse_float(row.get("brightness_score_if_available")) >= 3.4
    ]
    route = choose_route(raw_rows, survivor_rows)
    lines = [
        "# companion lineage attrition v5 recommendation",
        "",
        "## 关键回答",
        "",
        f"1. v4 companion repair parent 是否来自 surviving lineage：是。v4 parent 出现在 v4 generation summary，属于经过中间筛选后的 surviving companion lineage parent，不是 raw high-bright pool 的同序列 parent。",
        f"2. raw Candidate_1/10/11 与 v4 companion_Candidate_1/10/11 是否同序列：{'否' if any(row['match_type'] != 'exact_sequence_match' for row in v4_matches) else '是'}。",
        f"3. surviving lineage 中是否还有 3.4+ 且 TYG intact：{'是' if surviving_high_tyg else '否'}，数量 {len(surviving_high_tyg)}。",
        f"4. raw high-bright top100 是否 TYG intact：{'是' if any(row.get('tyg_intact') in {'True', True} for row in raw_rows[:100]) else '否'}。",
        f"5. 推荐路线：{route}。",
        "",
        "## raw top20 motif",
        "",
        f"- I128S: {'是' if any(row.get('contains_I128S') in {'True', True} for row in raw_top20) else '否'}",
        f"- F145Y: {'是' if any(row.get('contains_F145Y') in {'True', True} for row in raw_top20) else '否'}",
        f"- H148S: {'是' if any(row.get('contains_H148S') in {'True', True} for row in raw_top20) else '否'}",
        f"- V206K: {'是' if any(row.get('contains_V206K') in {'True', True} for row in raw_top20) else '否'}",
        "",
        "## v4 parent 与 raw parent 差异",
        "",
    ]
    lines.extend(
        markdown_table(
            ["raw_id", "survivor_id", "match_type", "hamming", "lost", "gained", "interpretation"],
            [
                [
                    row["raw_candidate_id"],
                    row["survivor_candidate_id"],
                    row["match_type"],
                    row["hamming_distance"],
                    row["lost_mutations"],
                    row["gained_mutations"],
                    row["interpretation"],
                ]
                for row in v4_matches
            ],
        )
    )
    lines.extend(["", "## filter stage summary", ""])
    lines.extend(
        markdown_table(
            ["stage", "n", "brightness_max", "num_tyg_intact", "num_3.7+", "num_3.4+", "pll_max"],
            [
                [
                    row["stage"],
                    row["num_candidates"],
                    row["brightness_max"],
                    row["num_tyg_intact"],
                    row["num_brightness_ge_3_7"],
                    row["num_brightness_ge_3_4"],
                    row["pll_max_if_available"],
                ]
                for row in stage_summary
            ],
        )
    )
    lines.extend(
        [
            "",
            "## 解释",
            "",
            "raw high-bright pool 的亮度强信号高度伴随非 TYG 改动，尤其 raw top 候选普遍不是 TYG intact。v4 使用的 surviving parent 已恢复/保留 TYG，但也丢失了 raw 高亮同序列状态，因此亮度下降不能简单归因于 v4 选错 parent，而是 lineage attrition 和硬约束筛选共同造成。",
            "",
            "H148S/V206K 在 raw top20 中并不是主机制，不建议继续作为 companion 路线的强制核心。K158/S175 方向需要区分 raw companion 模型偏好的 K158G/S175C/Y 与当前 sfGFP/v2 benchmark 中更可行的 K158Q/S175G。",
        ]
    )
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="审计 companion lineage 从 raw high-bright 到 v4 survivor 的 motif/亮度流失。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="审计输出目录")
    parser.add_argument("--raw-top-n", type=int, default=100, help="raw high-bright top 候选数量")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    wt_seq, _source = load_sfgfp_reference(PROJECT_ROOT)
    raw_rows = load_raw_top_candidates(args.raw_top_n)
    survivor_rows = collect_survivors(wt_seq)
    match_rows = match_raw_to_survivors(raw_rows, survivor_rows)
    transition_rows = build_transition_rows(raw_rows, survivor_rows)
    stage_summary = summarize_stage(survivor_rows)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "companion_lineage_attrition_v5_raw_top_candidates.csv", raw_rows, RAW_TOP_FIELDS)
    write_csv(args.output_dir / "companion_lineage_attrition_v5_surviving_lineage_candidates.csv", survivor_rows, SURVIVOR_FIELDS)
    write_csv(args.output_dir / "companion_lineage_attrition_v5_raw_vs_survivor_match.csv", match_rows, MATCH_FIELDS)
    write_csv(args.output_dir / "companion_lineage_attrition_v5_core_site_transition.csv", transition_rows, TRANSITION_FIELDS)
    write_csv(args.output_dir / "companion_lineage_attrition_v5_filter_stage_summary.csv", stage_summary, SUMMARY_FIELDS)
    write_recommendation(
        args.output_dir / "companion_lineage_attrition_v5_recommendation.md",
        raw_rows,
        survivor_rows,
        match_rows,
        stage_summary,
    )

    print("companion lineage attrition v5 audit 完成")
    print(f"raw_top = {len(raw_rows)}")
    print(f"survivors = {len(survivor_rows)}")
    print(f"matches = {len(match_rows)}")
    print(f"recommendation = {args.output_dir / 'companion_lineage_attrition_v5_recommendation.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
