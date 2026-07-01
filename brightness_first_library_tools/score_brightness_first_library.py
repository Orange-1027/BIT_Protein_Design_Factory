#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""使用现有 LightGBM 亮度模型批量评分亮度优先突变库。"""

from __future__ import annotations

import argparse
import csv
import gc
import re
import sys
from pathlib import Path
from typing import Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import numpy as np  # noqa: E402

from bit_protein_design.sfgfp_standardization import (  # noqa: E402
    STANDARD_AA_PATTERN,
    load_sfgfp_reference,
    read_fasta_records,
    write_fasta_records,
)


OFFICIAL_SFGFP_BRIGHTNESS = 2.5920704734323987
DEFAULT_LIBRARY_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v2"
DEFAULT_INPUT_FASTA = DEFAULT_LIBRARY_DIR / "brightness_first_mutation_library_238aa.fa"
DEFAULT_METADATA_CSV = DEFAULT_LIBRARY_DIR / "brightness_first_mutation_library_metadata.csv"
DEFAULT_OUTPUT_CSV = DEFAULT_LIBRARY_DIR / "brightness_first_lgb_scores.csv"
DEFAULT_PREFILTERED_FASTA = DEFAULT_LIBRARY_DIR / "brightness_first_prefiltered_238aa.fa"
DEFAULT_SUMMARY_TXT = DEFAULT_LIBRARY_DIR / "brightness_first_lgb_summary.txt"
DEFAULT_MODEL_PATH = PROJECT_ROOT / "brightness_lgb" / "brightness_lgb.pkl"
DEFAULT_ESM_MODEL_NAME = "esm2_t6_8M_UR50D"
DEFAULT_OUTPUT_PREFIX = "brightness_first"

# 与 notebook 第 7.5 节保持一致：LightGBM 训练时使用这些人工特征。
IMPORTANT_SITES_238 = {73, 128, 158, 163, 175, 206, 232}
ELITE_SITES_238 = {73, 128, 158, 163, 175, 206, 232}

SCORE_FIELDS = [
    "brightness_rank",
    "candidate_id",
    "sequence",
    "brightness_pred",
    "parent_id",
    "parent_source",
    "source_name",
    "parent_type",
    "seed_id",
    "seed_type",
    "mutation_policy",
    "locked_core_positions",
    "generated_strategy",
    "motif_name",
    "should_use_for_brightness_main_result",
    "mutations_from_parent",
    "mutations_from_sfgfp",
    "total_mutations_from_sfgfp",
    "inherited_success_motif_from_000715",
    "added_v3_mutations",
    "injected_brightness_mutations",
    "companion_core_preserved",
    "companion_core_positions",
    "companion_reversion_positions",
    "companion_reversion_count",
    "companion_added_repair_mutations",
    "mutation_count",
    "hotspot_count",
    "elite_count",
]

METADATA_PASSTHROUGH_FIELDS = [
    "source_name",
    "parent_type",
    "seed_id",
    "seed_type",
    "mutation_policy",
    "locked_core_positions",
    "generated_strategy",
    "motif_name",
    "should_use_for_brightness_main_result",
    "total_mutations_from_sfgfp",
    "inherited_success_motif_from_000715",
    "added_v3_mutations",
    "companion_core_preserved",
    "companion_core_positions",
    "companion_reversion_positions",
    "companion_reversion_count",
    "companion_added_repair_mutations",
]


def read_metadata_by_candidate(path: Path | None) -> dict[str, dict[str, str]]:
    """读取生成库 metadata；文件不存在时允许继续用 FASTA header 评分。"""

    if path is None or not path.is_file():
        return {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return {
            row["candidate_id"]: row
            for row in csv.DictReader(handle)
            if row.get("candidate_id")
        }


def describe_sfgfp_mutations(wt_seq: str, sequence: str) -> tuple[str, int, int, int]:
    """生成相对官方 sfGFP 的突变字符串，并统计 LightGBM 人工特征。"""

    mutation_tokens: list[str] = []
    mutated_sites: set[int] = set()
    for position, (wt_aa, candidate_aa) in enumerate(zip(wt_seq, sequence), start=1):
        if wt_aa == candidate_aa:
            continue
        mutation_tokens.append(f"{wt_aa}{position}{candidate_aa}")
        mutated_sites.add(position)

    mutation_text = ":".join(mutation_tokens) if mutation_tokens else "WT"
    hotspot_count = len(mutated_sites & IMPORTANT_SITES_238)
    elite_count = len(mutated_sites & ELITE_SITES_238)
    return mutation_text, len(mutated_sites), hotspot_count, elite_count


def build_brightness_rows(
    input_fasta: Path,
    metadata_csv: Path | None,
    wt_seq: str,
) -> list[dict[str, object]]:
    """把 FASTA 和 metadata 合并成评分前的行记录。"""

    records = read_fasta_records(input_fasta)
    if not records:
        raise ValueError(f"亮度评分输入 FASTA 为空：{input_fasta}")

    metadata_by_candidate = read_metadata_by_candidate(metadata_csv)
    rows: list[dict[str, object]] = []
    for header, sequence in records:
        candidate_id = header.split()[0]
        compact = re.sub(r"\s+", "", sequence or "").upper()
        if len(compact) != 238:
            raise AssertionError(f"{candidate_id}: 序列长度不是 238 aa，实际 {len(compact)}")
        if compact[0] != "M":
            raise AssertionError(f"{candidate_id}: 第 1 位不是 M")
        if compact[64:67] != "TYG":
            raise AssertionError(f"{candidate_id}: 65-67 位不是 TYG")
        if STANDARD_AA_PATTERN.fullmatch(compact) is None:
            raise AssertionError(f"{candidate_id}: 含有非标准氨基酸")

        metadata = metadata_by_candidate.get(candidate_id, {})
        mutations, mutation_count, hotspot_count, elite_count = describe_sfgfp_mutations(wt_seq, compact)
        row = {
            "candidate_id": candidate_id,
            "header": header,
            "sequence": compact,
            "parent_id": metadata.get("parent_id", ""),
            "parent_source": metadata.get("parent_source", ""),
            "mutations_from_parent": metadata.get("mutations_from_parent", ""),
            "mutations_from_sfgfp": metadata.get("mutations_from_sfgfp") or mutations,
            "injected_brightness_mutations": metadata.get("injected_brightness_mutations", ""),
            "mutation_count": mutation_count,
            "hotspot_count": hotspot_count,
            "elite_count": elite_count,
        }
        # v2 metadata 需要一路传到 Pareto 分类，避免评分后丢失 lineage 信息。
        for field in METADATA_PASSTHROUGH_FIELDS:
            row[field] = metadata.get(field, "")
        if not row.get("total_mutations_from_sfgfp"):
            row["total_mutations_from_sfgfp"] = mutation_count
        rows.append(row)
    return rows


def load_brightness_model(model_path: Path):
    """加载 LightGBM 模型，并确认输入维度仍是 323。"""

    if not model_path.is_file():
        raise FileNotFoundError(f"找不到 LightGBM 亮度模型：{model_path}")
    try:
        import joblib
    except ImportError as exc:
        raise ImportError("当前环境缺少 joblib，无法加载 brightness_lgb.pkl。") from exc

    try:
        model = joblib.load(model_path)
    except ModuleNotFoundError as exc:
        if exc.name == "lightgbm":
            raise ModuleNotFoundError("当前环境缺少 lightgbm，请安装后再运行亮度评分。") from exc
        raise

    feature_count = getattr(model, "n_features_in_", None)
    if feature_count != 323:
        raise AssertionError(f"亮度模型输入维度应为 323，实际为 {feature_count}")
    return model


def load_esm2_t6_model(esm_model_name: str):
    """加载 brightness_lgb.pkl 训练时使用的 ESM2-t6 模型。"""

    try:
        import esm

        pretrained = getattr(esm, "pretrained", None)
        if pretrained is not None and hasattr(pretrained, "esm2_t6_8M_UR50D"):
            model, alphabet = pretrained.esm2_t6_8M_UR50D()
            return "fair-esm", model, alphabet
        if pretrained is not None and hasattr(pretrained, "load_model_and_alphabet"):
            model, alphabet = pretrained.load_model_and_alphabet(esm_model_name)
            return "fair-esm", model, alphabet
    except Exception as exc:
        print(f"fair-esm 加载 ESM2-t6 失败，将尝试 Transformers fallback：{exc}")

    try:
        from transformers import AutoModel, AutoTokenizer
    except ImportError as exc:
        raise ImportError(
            "当前环境没有可用的 ESM2-t6 加载后端。请安装 fair-esm，或安装 transformers 并本地缓存 "
            "facebook/esm2_t6_8M_UR50D。"
        ) from exc

    hf_model_name = "facebook/esm2_t6_8M_UR50D"
    try:
        tokenizer = AutoTokenizer.from_pretrained(hf_model_name, local_files_only=True)
        model = AutoModel.from_pretrained(hf_model_name, local_files_only=True)
    except Exception as exc:
        raise RuntimeError(
            "本地没有 ESM2-t6 权重缓存。请先下载/cache facebook/esm2_t6_8M_UR50D；"
            "本脚本不会自动联网下载大型模型。"
        ) from exc
    return "transformers", model, tokenizer


def _compute_fair_esm_mean_embeddings(
    model,
    alphabet,
    sequences: Sequence[str],
    device,
    batch_size: int,
) -> np.ndarray:
    """使用 fair-esm 接口计算第 6 层 mean pooling embedding。"""

    batch_converter = alphabet.get_batch_converter()
    model = model.to(device)
    model.eval()
    pooled_batches: list[np.ndarray] = []
    for start in range(0, len(sequences), batch_size):
        batch_sequences = list(sequences[start : start + batch_size])
        batch_labels = [f"brightness_first_{start + offset:05d}" for offset in range(len(batch_sequences))]
        _labels, _strings, tokens = batch_converter(list(zip(batch_labels, batch_sequences)))
        tokens = tokens.to(device)
        with torch_no_grad():
            result = model(tokens, repr_layers=[6], return_contacts=False)
        representations = result["representations"][6]
        batch_embeddings = []
        for row_index, sequence in enumerate(batch_sequences):
            token_embeddings = representations[row_index, 1 : len(sequence) + 1]
            batch_embeddings.append(token_embeddings.mean(dim=0).detach().cpu().numpy())
        pooled_batches.append(np.asarray(batch_embeddings, dtype=np.float32))
        print(f"ESM2-t6 embedding 进度：{min(start + batch_size, len(sequences))}/{len(sequences)}")
    return np.vstack(pooled_batches).astype(np.float32)


def _compute_transformers_esm_mean_embeddings(
    model,
    tokenizer,
    sequences: Sequence[str],
    device,
    batch_size: int,
) -> np.ndarray:
    """使用 Transformers 接口计算第 6 层 mean pooling embedding。"""

    model = model.to(device)
    model.eval()
    pooled_batches: list[np.ndarray] = []
    for start in range(0, len(sequences), batch_size):
        batch_sequences = list(sequences[start : start + batch_size])
        encoded = tokenizer(batch_sequences, return_tensors="pt", padding=True, add_special_tokens=True)
        encoded = {key: value.to(device) for key, value in encoded.items()}
        with torch_no_grad():
            outputs = model(**encoded, output_hidden_states=True)
        hidden = outputs.hidden_states[6]
        attention_mask = encoded["attention_mask"]
        batch_embeddings = []
        for row_index, sequence in enumerate(batch_sequences):
            token_mask = attention_mask[row_index].bool().clone()
            token_mask[0] = False
            token_mask[len(sequence) + 1 :] = False
            token_embeddings = hidden[row_index][token_mask]
            if token_embeddings.shape[0] != len(sequence):
                raise AssertionError(
                    f"ESM2 token 数与序列长度不一致：tokens={token_embeddings.shape[0]}, length={len(sequence)}"
                )
            batch_embeddings.append(token_embeddings.mean(dim=0).detach().cpu().numpy())
        pooled_batches.append(np.asarray(batch_embeddings, dtype=np.float32))
        print(f"ESM2-t6 embedding 进度：{min(start + batch_size, len(sequences))}/{len(sequences)}")
    return np.vstack(pooled_batches).astype(np.float32)


def torch_no_grad():
    """延迟导入 torch，避免单元测试导入脚本时强依赖 GPU/torch。"""

    import torch

    return torch.no_grad()


def compute_esm2_t6_mean_embeddings(
    sequences: Sequence[str],
    *,
    esm_model_name: str,
    batch_size_cpu: int,
    batch_size_gpu: int,
) -> np.ndarray:
    """使用 ESM2-t6 对 238 aa sfGFP 序列做 mean pooling，返回 320 维 embedding。"""

    import torch

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    batch_size = batch_size_gpu if device.type == "cuda" else batch_size_cpu
    backend, model, tokenizer_or_alphabet = load_esm2_t6_model(esm_model_name)
    print(f"ESM2-t6 后端 = {backend}")
    print(f"ESM2-t6 设备 = {device}")
    print(f"ESM2-t6 batch size = {batch_size}")
    try:
        if backend == "fair-esm":
            embeddings = _compute_fair_esm_mean_embeddings(model, tokenizer_or_alphabet, sequences, device, batch_size)
        else:
            embeddings = _compute_transformers_esm_mean_embeddings(
                model,
                tokenizer_or_alphabet,
                sequences,
                device,
                batch_size,
            )
    finally:
        del model
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    expected_shape = (len(sequences), 320)
    if embeddings.shape != expected_shape:
        raise AssertionError(f"ESM2 embedding shape 应为 {expected_shape}，实际为 {embeddings.shape}")
    return embeddings.astype(np.float32)


def score_rows(
    rows: list[dict[str, object]],
    *,
    model_path: Path,
    esm_model_name: str,
    batch_size_cpu: int,
    batch_size_gpu: int,
) -> list[dict[str, object]]:
    """计算 LightGBM 亮度分并按预测值降序排序。"""

    model = load_brightness_model(model_path)
    sequences = [str(row["sequence"]) for row in rows]
    embeddings = compute_esm2_t6_mean_embeddings(
        sequences,
        esm_model_name=esm_model_name,
        batch_size_cpu=batch_size_cpu,
        batch_size_gpu=batch_size_gpu,
    )
    manual_features = np.asarray(
        [
            [
                float(row["mutation_count"]) / 10.0,
                float(row["hotspot_count"]) / 5.0,
                float(row["elite_count"]) / 5.0,
            ]
            for row in rows
        ],
        dtype=np.float32,
    )
    features = np.hstack([embeddings, manual_features]).astype(np.float32)
    expected_shape = (len(rows), 323)
    if features.shape != expected_shape:
        raise AssertionError(f"LightGBM 输入特征 shape 应为 {expected_shape}，实际为 {features.shape}")

    predictions = model.predict(features)
    scored_rows = []
    for row, prediction in zip(rows, predictions):
        updated = dict(row)
        updated["brightness_pred"] = float(prediction)
        scored_rows.append(updated)

    scored_rows.sort(key=lambda item: float(item["brightness_pred"]), reverse=True)
    for rank, row in enumerate(scored_rows, start=1):
        row["brightness_rank"] = rank
    return scored_rows


def write_scores_csv(scored_rows: Sequence[dict[str, object]], output_csv: Path) -> None:
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SCORE_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(scored_rows)


def select_prefiltered_rows(
    scored_rows: Sequence[dict[str, object]],
    *,
    threshold: float,
    top_n: int,
) -> tuple[list[dict[str, object]], str]:
    """按官方 sfGFP 亮度阈值保留候选；无命中时回退到 Top N。"""

    passing = [row for row in scored_rows if float(row["brightness_pred"]) >= threshold]
    if not passing:
        message = "未达到 sfGFP 亮度阈值，已回退保留 brightness_pred Top 200。"
        return list(scored_rows[:top_n]), message
    if len(passing) > top_n:
        return passing[:top_n], f"达到 sfGFP 亮度阈值的候选超过 {top_n} 条，已保留亮度 Top {top_n}。"
    return passing, f"达到 sfGFP 亮度阈值的候选数量 = {len(passing)}。"


def write_prefiltered_fasta(rows: Sequence[dict[str, object]], output_fasta: Path) -> None:
    fasta_records = [
        (
            (
                f"{row['candidate_id']} brightness_rank={row['brightness_rank']} "
                f"brightness_pred={float(row['brightness_pred']):.6f} parent={row.get('parent_id', '')}"
            ),
            str(row["sequence"]),
        )
        for row in rows
    ]
    write_fasta_records(output_fasta, fasta_records)


def write_summary(path: Path, lines: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="对亮度优先突变库运行现有 LightGBM 亮度模型，并生成 SaProt 预筛 FASTA。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_LIBRARY_DIR, help="亮度评分输出目录")
    parser.add_argument("--output-prefix", default=DEFAULT_OUTPUT_PREFIX, help="输出文件名前缀")
    parser.add_argument("--input-fasta", type=Path, default=DEFAULT_INPUT_FASTA, help="亮度优先突变库 FASTA")
    parser.add_argument("--metadata-csv", type=Path, default=DEFAULT_METADATA_CSV, help="亮度优先突变库 metadata CSV")
    parser.add_argument("--output-csv", type=Path, default=None, help="亮度预测输出 CSV")
    parser.add_argument("--prefiltered-fasta", type=Path, default=None, help="进入 SaProt 的预筛 FASTA")
    parser.add_argument("--summary-txt", type=Path, default=None, help="预筛摘要日志")
    parser.add_argument("--model-path", type=Path, default=DEFAULT_MODEL_PATH, help="brightness_lgb.pkl 路径")
    parser.add_argument("--esm-model-name", default=DEFAULT_ESM_MODEL_NAME, help="ESM2-t6 模型名")
    parser.add_argument("--batch-size-cpu", type=positive_int, default=8, help="CPU embedding batch size")
    parser.add_argument("--batch-size-gpu", type=positive_int, default=16, help="GPU embedding batch size")
    parser.add_argument("--threshold", type=float, default=OFFICIAL_SFGFP_BRIGHTNESS, help="官方 sfGFP 亮度阈值")
    parser.add_argument("--top-n", type=positive_int, default=200, help="最多保留候选数")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.output_csv = args.output_csv or args.output_dir / f"{args.output_prefix}_lgb_scores.csv"
    args.prefiltered_fasta = args.prefiltered_fasta or args.output_dir / f"{args.output_prefix}_prefiltered_238aa.fa"
    args.summary_txt = args.summary_txt or args.output_dir / f"{args.output_prefix}_lgb_summary.txt"
    wt_seq, wt_source = load_sfgfp_reference(PROJECT_ROOT)
    rows = build_brightness_rows(args.input_fasta, args.metadata_csv, wt_seq)
    scored_rows = score_rows(
        rows,
        model_path=args.model_path,
        esm_model_name=args.esm_model_name,
        batch_size_cpu=args.batch_size_cpu,
        batch_size_gpu=args.batch_size_gpu,
    )
    write_scores_csv(scored_rows, args.output_csv)
    prefiltered_rows, message = select_prefiltered_rows(scored_rows, threshold=args.threshold, top_n=args.top_n)
    write_prefiltered_fasta(prefiltered_rows, args.prefiltered_fasta)

    best = scored_rows[0]
    summary_lines = [
        "LightGBM 亮度评分完成",
        f"sfGFP 参考来源 = {wt_source}",
        f"输入候选数 = {len(rows)}",
        f"最高亮度候选 = {best['candidate_id']} ({float(best['brightness_pred']):.6f})",
        f"官方 sfGFP 亮度阈值 = {args.threshold}",
        message,
        f"输出 CSV = {args.output_csv}",
        f"预筛 FASTA = {args.prefiltered_fasta}",
    ]
    write_summary(args.summary_txt, summary_lines)
    print("\n".join(summary_lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
