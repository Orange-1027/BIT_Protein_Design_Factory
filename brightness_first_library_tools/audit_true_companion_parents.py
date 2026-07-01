#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""审计 Parter Design 原始高亮 companion parent 是否被 v4 正确使用。

本脚本只读取已有 companion 输出和 v4 manifest/summary，不生成新小库，不运行
AlphaFold，也不覆盖 v2/v3/v4 结果。
"""

from __future__ import annotations

import argparse
import csv
import json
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
    STANDARD_AA_PATTERN,
    load_sfgfp_reference,
    standardize_to_sfgfp_238,
    write_fasta_records,
)


DEFAULT_TRUE_PARENT_DIR = PROJECT_ROOT.parent / "Parter Design" / "partner_model_more_candidates"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "true_companion_parent_audit"
DEFAULT_V4_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v4"
CORE_SITES = (39, 73, 128, 145, 148, 149, 158, 175, 206)
V4_USED_PARENT_IDS = ("companion_Candidate_1", "companion_Candidate_10", "companion_Candidate_11")

SEQUENCE_PATTERN = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{180,280}")
BRIGHTNESS_PATTERN = re.compile(
    r"(?:predicted[_ -]?brightness|brightness(?:_score)?|PredictedBrightness)\s*[=:]\s*([+-]?\d+(?:\.\d+)?)",
    re.IGNORECASE,
)

AUDIT_FIELDS = [
    "candidate_id",
    "source_file",
    "raw_brightness_score",
    "standardized_brightness_score_if_rescored",
    "sequence_length_raw",
    "sequence_length_standardized",
    "standard_238_ok",
    "starts_with_m",
    "tyg_intact",
    "sequence_238",
    "mutations_vs_sfgfp",
    "num_mutations_vs_sfgfp",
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


@dataclass(frozen=True)
class RawCandidate:
    """从任意 companion 文件中解析出的原始候选。"""

    candidate_id: str
    source_file: str
    sequence: str
    raw_brightness_score: float | None
    notes: str = ""


def compact_sequence(sequence: str) -> str:
    return re.sub(r"\s+", "", sequence or "").upper()


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            return list(csv.DictReader(handle))
    except UnicodeDecodeError:
        with path.open("r", encoding="utf-8", errors="ignore", newline="") as handle:
            return list(csv.DictReader(handle))


def parse_float(value: object) -> float | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def choose_column(row: dict[str, str], candidates: Sequence[str]) -> str:
    lower_to_key = {key.lower(): key for key in row}
    for name in candidates:
        key = lower_to_key.get(name.lower())
        if key and row.get(key):
            return str(row[key])
    return ""


def candidate_id_from_row(row: dict[str, str], fallback: str) -> str:
    value = choose_column(
        row,
        (
            "candidate_id",
            "Sequence ID",
            "Seq_ID",
            "id",
            "Generated_Index",
            "Brightness_Rank",
        ),
    )
    if not value:
        return fallback
    if value.isdigit() and row.get("Generated_Index"):
        return f"generated_{value}"
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


def sequence_from_row(row: dict[str, str]) -> str:
    return choose_column(
        row,
        (
            "sequence",
            "Sequence",
            "Full Sequence",
            "candidate_sequence",
            "standardized_sequence",
        ),
    )


def brightness_from_row(row: dict[str, str]) -> float | None:
    for key in (
        "PredictedBrightness",
        "predicted_brightness",
        "brightness_score",
        "Brightness",
        "raw_brightness_score",
    ):
        value = choose_column(row, (key,))
        parsed = parse_float(value)
        if parsed is not None:
            return parsed
    return None


def parse_csv_file(path: Path) -> list[RawCandidate]:
    candidates: list[RawCandidate] = []
    for index, row in enumerate(read_csv_rows(path), start=1):
        sequence = compact_sequence(sequence_from_row(row))
        if not sequence:
            continue
        candidates.append(
            RawCandidate(
                candidate_id=candidate_id_from_row(row, f"{path.stem}_{index:06d}"),
                source_file=str(path),
                sequence=sequence,
                raw_brightness_score=brightness_from_row(row),
                notes="csv" if brightness_from_row(row) is not None else "csv;no_score",
            )
        )
    return candidates


def parse_fasta_header(header: str) -> tuple[str, float | None, str]:
    parts = header.split()
    candidate_id = parts[0] if parts else "fasta_candidate"
    score = None
    match = BRIGHTNESS_PATTERN.search(header)
    if match:
        score = parse_float(match.group(1))
    return candidate_id, score, "fasta" if score is not None else "fasta;no_score"


def parse_fasta_file(path: Path) -> list[RawCandidate]:
    candidates: list[RawCandidate] = []
    header: str | None = None
    seq_parts: list[str] = []
    with path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    candidate_id, score, notes = parse_fasta_header(header)
                    candidates.append(RawCandidate(candidate_id, str(path), compact_sequence("".join(seq_parts)), score, notes))
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)
    if header is not None:
        candidate_id, score, notes = parse_fasta_header(header)
        candidates.append(RawCandidate(candidate_id, str(path), compact_sequence("".join(seq_parts)), score, notes))
    return candidates


def walk_json_values(payload: object) -> Iterable[dict[str, object]]:
    if isinstance(payload, dict):
        yield payload
        for value in payload.values():
            yield from walk_json_values(value)
    elif isinstance(payload, list):
        for item in payload:
            yield from walk_json_values(item)


def parse_json_file(path: Path) -> list[RawCandidate]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8-sig"))
    except (json.JSONDecodeError, UnicodeDecodeError, OSError):
        return []
    candidates: list[RawCandidate] = []
    for index, row in enumerate(walk_json_values(payload), start=1):
        text_row = {str(key): str(value) for key, value in row.items() if isinstance(value, (str, int, float))}
        sequence = compact_sequence(sequence_from_row(text_row))
        if not sequence:
            continue
        score = brightness_from_row(text_row)
        candidates.append(
            RawCandidate(
                candidate_id=candidate_id_from_row(text_row, f"{path.stem}_{index:06d}"),
                source_file=str(path),
                sequence=sequence,
                raw_brightness_score=score,
                notes="json" if score is not None else "json;no_score",
            )
        )
    return candidates


def parse_text_file(path: Path) -> list[RawCandidate]:
    text = path.read_text(encoding="utf-8-sig", errors="ignore")
    candidates: list[RawCandidate] = []
    for index, match in enumerate(SEQUENCE_PATTERN.finditer(text), start=1):
        prefix = text[max(0, match.start() - 180) : match.start()]
        id_match = re.search(r"(Candidate[_-]?\d+|generated[_-]?\d+|Seq[_-]?\d+)", prefix, re.IGNORECASE)
        score_match = BRIGHTNESS_PATTERN.search(prefix)
        candidates.append(
            RawCandidate(
                candidate_id=id_match.group(1) if id_match else f"{path.stem}_text_{index:06d}",
                source_file=str(path),
                sequence=match.group(0),
                raw_brightness_score=parse_float(score_match.group(1)) if score_match else None,
                notes="text" if score_match else "text;no_score",
            )
        )
    return candidates


def parse_candidate_file(path: Path) -> list[RawCandidate]:
    suffix = path.suffix.lower()
    if suffix == ".csv":
        return parse_csv_file(path)
    if suffix in {".fa", ".fasta", ".faa"}:
        return parse_fasta_file(path)
    if suffix in {".json", ".ipynb"}:
        return parse_json_file(path)
    if suffix in {".txt", ".md", ".log"}:
        return parse_text_file(path)
    return []


def discover_candidate_dirs(project_root: Path) -> tuple[Path | None, list[Path]]:
    exact = project_root.parent / "Parter Design" / "partner_model_more_candidates"
    searched = [
        project_root / "Parter Design" / "partner_model_more_candidates",
        exact,
        project_root.parent / "Partner Design" / "partner_model_more_candidates",
    ]
    if exact.is_dir():
        return exact, searched
    for path in searched:
        if path.is_dir():
            return path, searched
    for base in (project_root, project_root.parent):
        for path in base.rglob("partner_model_more_candidates"):
            if path.is_dir():
                searched.append(path)
                return path, searched
    return None, searched


def normalize_sequence(sequence: str, wt_seq: str) -> tuple[str, str]:
    compact = compact_sequence(sequence)
    if len(compact) == 238 and STANDARD_AA_PATTERN.fullmatch(compact):
        normalized = compact
    else:
        normalized, meta = standardize_to_sfgfp_238(compact, wt_seq)
        if bool(meta.get("dropped", False)):
            return "", str(meta.get("drop_reason") or "standardization_failed")
    if len(normalized) != 238:
        return "", f"length_not_238_{len(normalized)}"
    return normalized, ""


def mutation_tokens(reference_sequence: str, candidate_sequence: str) -> str:
    tokens = [
        f"{ref}{pos}{aa}"
        for pos, (ref, aa) in enumerate(zip(reference_sequence, candidate_sequence), start=1)
        if ref != aa
    ]
    return ":".join(tokens) if tokens else "WT"


def mutation_count(mutations: str) -> int:
    return 0 if not mutations or mutations == "WT" else len([item for item in mutations.split(":") if item])


def better_raw_candidate(existing: dict[str, object], incoming: RawCandidate) -> bool:
    existing_score = existing.get("raw_brightness_score")
    if incoming.raw_brightness_score is not None and existing_score in ("", None):
        return True
    if incoming.raw_brightness_score is not None and existing_score not in ("", None):
        return incoming.raw_brightness_score > float(existing_score)
    if str(existing.get("candidate_id", "")).startswith(("generated_", "partner_model_all_scores")):
        return incoming.candidate_id.startswith("Candidate_")
    return False


def build_candidate_rows(raw_candidates: Sequence[RawCandidate], wt_seq: str) -> list[dict[str, object]]:
    rows_by_sequence: dict[str, dict[str, object]] = {}
    for raw in raw_candidates:
        normalized, reason = normalize_sequence(raw.sequence, wt_seq)
        if not normalized:
            continue
        mutations = mutation_tokens(wt_seq, normalized)
        source_note = raw.notes if not reason else f"{raw.notes};{reason}"
        row = {
            "candidate_id": raw.candidate_id,
            "source_file": raw.source_file,
            "raw_brightness_score": raw.raw_brightness_score if raw.raw_brightness_score is not None else "",
            "standardized_brightness_score_if_rescored": "",
            "sequence_length_raw": len(compact_sequence(raw.sequence)),
            "sequence_length_standardized": len(normalized),
            "standard_238_ok": len(normalized) == 238 and STANDARD_AA_PATTERN.fullmatch(normalized) is not None,
            "starts_with_m": normalized.startswith("M"),
            "tyg_intact": normalized[64:67] == "TYG",
            "sequence_238": normalized,
            "mutations_vs_sfgfp": mutations,
            "num_mutations_vs_sfgfp": mutation_count(mutations),
            "notes": source_note if raw.raw_brightness_score is not None else f"{source_note};no_score",
        }
        for site in CORE_SITES:
            row[f"site_{site}"] = normalized[site - 1]
        row["contains_I128S"] = wt_seq[127] == "I" and normalized[127] == "S"
        row["contains_F145Y"] = wt_seq[144] == "F" and normalized[144] == "Y"
        row["contains_H148S"] = wt_seq[147] == "H" and normalized[147] == "S"
        row["contains_V206K"] = wt_seq[205] == "V" and normalized[205] == "K"
        row["contains_K158Q_or_R_or_K"] = normalized[157] in {"Q", "R", "K"}
        row["contains_S175G_or_T"] = normalized[174] in {"G", "T"}

        existing = rows_by_sequence.get(normalized)
        if existing is None:
            rows_by_sequence[normalized] = row
            continue
        existing["source_file"] = f"{existing['source_file']};{raw.source_file}"
        existing["notes"] = f"{existing['notes']};duplicate_sequence"
        if better_raw_candidate(existing, raw):
            keep_sources = existing["source_file"]
            keep_notes = existing["notes"]
            row["source_file"] = keep_sources
            row["notes"] = keep_notes
            rows_by_sequence[normalized] = row
    return sorted(
        rows_by_sequence.values(),
        key=lambda row: (
            float(row["raw_brightness_score"]) if row["raw_brightness_score"] != "" else -999.0,
            str(row["candidate_id"]),
        ),
        reverse=True,
    )


def rescore_top_rows(rows: list[dict[str, object]], wt_seq: str, top_n: int) -> str:
    if top_n <= 0:
        return "rescore_disabled"
    try:
        from brightness_first_library_tools.score_brightness_first_library import (  # noqa: WPS433
            DEFAULT_ESM_MODEL_NAME,
            DEFAULT_MODEL_PATH,
            describe_sfgfp_mutations,
            score_rows,
        )
    except Exception as exc:
        return f"rescore_import_failed:{exc}"

    try:
        score_input = []
        for row in rows[:top_n]:
            mutations, mutation_count_value, hotspot_count, elite_count = describe_sfgfp_mutations(
                wt_seq,
                str(row["sequence_238"]),
            )
            score_input.append(
                {
                    "candidate_id": row["candidate_id"],
                    "sequence": row["sequence_238"],
                    "mutation_count": mutation_count_value,
                    "hotspot_count": hotspot_count,
                    "elite_count": elite_count,
                    "mutations_from_sfgfp": mutations,
                }
            )
        scored = score_rows(
            score_input,
            model_path=DEFAULT_MODEL_PATH,
            esm_model_name=DEFAULT_ESM_MODEL_NAME,
            batch_size_cpu=8,
            batch_size_gpu=16,
        )
        rescored_by_id = {str(row["candidate_id"]): float(row["brightness_pred"]) for row in scored}
        for row in rows:
            if str(row["candidate_id"]) in rescored_by_id:
                row["standardized_brightness_score_if_rescored"] = rescored_by_id[str(row["candidate_id"])]
        return f"rescored_top_{len(scored)}"
    except Exception as exc:
        return f"rescore_failed:{exc}"


def write_csv(path: Path, rows: Sequence[dict[str, object]], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_v4_used_parents(v4_dir: Path) -> list[dict[str, object]]:
    summary_path = v4_dir / "brightness_first_v4_generation_summary.json"
    if not summary_path.is_file():
        return []
    payload = json.loads(summary_path.read_text(encoding="utf-8"))
    parents = payload.get("companion_parents") or []
    return [parent for parent in parents if str(parent.get("parent_id", "")) in V4_USED_PARENT_IDS]


def compare_v4_parents(
    candidate_rows: Sequence[dict[str, object]],
    v4_dir: Path,
    wt_seq: str,
) -> list[dict[str, object]]:
    by_sequence = {str(row["sequence_238"]): row for row in candidate_rows}
    by_id = {str(row["candidate_id"]): row for row in candidate_rows}
    comparison_rows: list[dict[str, object]] = []
    for parent in load_v4_used_parents(v4_dir):
        parent_id = str(parent.get("parent_id", ""))
        sequence = str(parent.get("sequence", ""))
        match = by_sequence.get(sequence)
        id_without_prefix = parent_id.replace("companion_", "")
        id_match = by_id.get(id_without_prefix)
        raw_score = match.get("raw_brightness_score", "") if match else ""
        id_score = id_match.get("raw_brightness_score", "") if id_match else ""
        selected_wrong = not (match and raw_score != "" and float(raw_score) >= 3.7)
        comparison_rows.append(
            {
                "v4_parent_id": parent_id,
                "v4_parent_source": parent.get("parent_source", ""),
                "sequence_matches_true_candidate": bool(match),
                "matched_true_candidate_id": match.get("candidate_id", "") if match else "",
                "matched_raw_brightness_score": raw_score,
                "same_id_true_candidate_raw_brightness_score": id_score,
                "same_id_sequence_matches": bool(id_match and id_match.get("sequence_238") == sequence),
                "v4_parent_mutations_vs_sfgfp": mutation_tokens(wt_seq, sequence) if sequence else "",
                "assessment": "likely_wrong_parent" if selected_wrong else "matches_true_high_bright_parent",
            }
        )
    return comparison_rows


def format_float(value: object) -> str:
    if value in ("", None):
        return ""
    try:
        return f"{float(value):.6f}"
    except (TypeError, ValueError):
        return str(value)


def markdown_table(headers: Sequence[str], rows: Sequence[Sequence[object]]) -> list[str]:
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for row in rows:
        lines.append("| " + " | ".join(str(item) for item in row) + " |")
    return lines


def write_summary(
    path: Path,
    *,
    target_dir: Path | None,
    searched_dirs: Sequence[Path],
    candidate_rows: Sequence[dict[str, object]],
    comparison_rows: Sequence[dict[str, object]],
    rescore_status: str,
) -> None:
    scored_rows = [row for row in candidate_rows if row["raw_brightness_score"] != ""]
    top20 = list(candidate_rows[:20])
    has_37 = any(row["raw_brightness_score"] != "" and float(row["raw_brightness_score"]) >= 3.7 for row in candidate_rows)
    has_39 = any(row["raw_brightness_score"] != "" and float(row["raw_brightness_score"]) >= 3.9 for row in candidate_rows)
    wrong_count = sum(1 for row in comparison_rows if row["assessment"] == "likely_wrong_parent")

    lines = [
        "# true companion parent audit summary",
        "",
        f"- 是否找到 Parter Design/partner_model_more_candidates：{'是' if target_dir else '否'}",
        f"- 实际读取目录：{target_dir if target_dir else '未找到'}",
        f"- 搜索过的相近目录：{'; '.join(str(path) for path in searched_dirs)}",
        f"- 共解析出唯一标准化候选：{len(candidate_rows)}",
        f"- 有 raw brightness 分数的候选：{len(scored_rows)}",
        f"- 是否存在 3.7+ 候选：{'是' if has_37 else '否'}",
        f"- 是否存在 3.9+ 候选：{'是' if has_39 else '否'}",
        f"- top 候选重评分状态：{rescore_status}",
        "",
        "## 原始 brightness top20",
        "",
    ]
    lines.extend(
        markdown_table(
            ["rank", "candidate_id", "raw_brightness", "rescored", "mutations_vs_sfgfp"],
            [
                [
                    index,
                    row["candidate_id"],
                    format_float(row["raw_brightness_score"]),
                    format_float(row["standardized_brightness_score_if_rescored"]),
                    row["mutations_vs_sfgfp"],
                ]
                for index, row in enumerate(top20, start=1)
            ],
        )
    )
    lines.extend(["", "## top20 核心位点残基", ""])
    lines.extend(
        markdown_table(
            ["candidate_id", *[str(site) for site in CORE_SITES], "I128S", "F145Y", "H148S", "V206K"],
            [
                [
                    row["candidate_id"],
                    *[row[f"site_{site}"] for site in CORE_SITES],
                    row["contains_I128S"],
                    row["contains_F145Y"],
                    row["contains_H148S"],
                    row["contains_V206K"],
                ]
                for row in top20
            ],
        )
    )
    lines.extend(
        [
            "",
            "## top20 motif 判断",
            "",
            f"- top20 是否包含 I128S：{'是' if any(row['contains_I128S'] for row in top20) else '否'}",
            f"- top20 是否包含 F145Y：{'是' if any(row['contains_F145Y'] for row in top20) else '否'}",
            f"- top20 是否包含 H148S：{'是' if any(row['contains_H148S'] for row in top20) else '否'}",
            f"- top20 是否包含 V206K：{'是' if any(row['contains_V206K'] for row in top20) else '否'}",
            "",
            "## v4 companion parent 对比",
            "",
        ]
    )
    lines.extend(
        markdown_table(
            [
                "v4_parent_id",
                "sequence_match",
                "matched_true_candidate_id",
                "matched_raw_brightness",
                "same_id_raw_brightness",
                "same_id_sequence_matches",
                "assessment",
            ],
            [
                [
                    row["v4_parent_id"],
                    row["sequence_matches_true_candidate"],
                    row["matched_true_candidate_id"],
                    format_float(row["matched_raw_brightness_score"]),
                    format_float(row["same_id_true_candidate_raw_brightness_score"]),
                    row["same_id_sequence_matches"],
                    row["assessment"],
                ]
                for row in comparison_rows
            ],
        )
    )
    if wrong_count:
        lines.extend(
            [
                "",
                "## 建议",
                "",
                "v4 companion repair 使用的 parent 与 Parter Design/partner_model_more_candidates 中的真实 3.7-3.9 高亮 parent 不一致。建议下一步新建 `brightness_first_v5_true_companion_repair`，以真实 high-bright parent 为底盘重做 companion repair，而不是继续沿用 v4 companion repair。",
            ]
        )
    else:
        lines.extend(["", "## 建议", "", "v4 companion parent 与真实高亮 parent 匹配，暂不需要因此重做 companion repair。"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="审计真实 companion high-bright parent，并对比 v4 使用的 companion parent。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--true-parent-dir", type=Path, default=None, help="真实 companion parent 目录")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="审计输出目录")
    parser.add_argument("--v4-dir", type=Path, default=DEFAULT_V4_DIR, help="v4 输出目录")
    parser.add_argument("--rescore-top-n", type=int, default=20, help="尝试用本项目 LightGBM 重评分的 top 候选数")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    wt_seq, _wt_source = load_sfgfp_reference(PROJECT_ROOT)
    discovered_dir, searched_dirs = discover_candidate_dirs(PROJECT_ROOT)
    target_dir = args.true_parent_dir or discovered_dir
    raw_candidates: list[RawCandidate] = []
    if target_dir and target_dir.is_dir():
        for path in sorted(target_dir.rglob("*")):
            if path.is_file() and path.suffix.lower() in {".csv", ".fa", ".fasta", ".faa", ".json", ".ipynb", ".txt", ".md", ".log"}:
                raw_candidates.extend(parse_candidate_file(path))

    candidate_rows = build_candidate_rows(raw_candidates, wt_seq)
    rescore_status = rescore_top_rows(candidate_rows, wt_seq, args.rescore_top_n)
    comparison_rows = compare_v4_parents(candidate_rows, args.v4_dir, wt_seq)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    candidates_csv = args.output_dir / "true_companion_parent_candidates.csv"
    top20_fasta = args.output_dir / "true_companion_parent_top20.fa"
    core_sites_csv = args.output_dir / "true_companion_parent_core_sites.csv"
    comparison_csv = args.output_dir / "true_companion_parent_vs_v4_used_parents.csv"
    summary_md = args.output_dir / "true_companion_parent_audit_summary.md"

    write_csv(candidates_csv, candidate_rows, AUDIT_FIELDS)
    write_fasta_records(
        top20_fasta,
        [
            (
                f"{row['candidate_id']} raw_brightness={format_float(row['raw_brightness_score'])} mutations={row['mutations_vs_sfgfp']}",
                str(row["sequence_238"]),
            )
            for row in candidate_rows[:20]
        ],
    )
    write_csv(core_sites_csv, candidate_rows, ["candidate_id", "raw_brightness_score", *[f"site_{site}" for site in CORE_SITES]])
    write_csv(
        comparison_csv,
        comparison_rows,
        [
            "v4_parent_id",
            "v4_parent_source",
            "sequence_matches_true_candidate",
            "matched_true_candidate_id",
            "matched_raw_brightness_score",
            "same_id_true_candidate_raw_brightness_score",
            "same_id_sequence_matches",
            "v4_parent_mutations_vs_sfgfp",
            "assessment",
        ],
    )
    write_summary(
        summary_md,
        target_dir=target_dir if target_dir and target_dir.is_dir() else None,
        searched_dirs=searched_dirs,
        candidate_rows=candidate_rows,
        comparison_rows=comparison_rows,
        rescore_status=rescore_status,
    )

    scored_count = sum(1 for row in candidate_rows if row["raw_brightness_score"] != "")
    best = candidate_rows[0] if candidate_rows else {}
    print("true companion parent audit 完成")
    print(f"target_dir = {target_dir if target_dir else '未找到'}")
    print(f"unique_candidates = {len(candidate_rows)}")
    print(f"with_raw_score = {scored_count}")
    print(f"best_candidate = {best.get('candidate_id', '')}")
    print(f"best_raw_brightness = {format_float(best.get('raw_brightness_score', ''))}")
    print(f"rescore_status = {rescore_status}")
    print(f"summary = {summary_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
