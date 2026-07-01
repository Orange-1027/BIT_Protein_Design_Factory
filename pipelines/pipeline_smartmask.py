# -*- coding: utf-8 -*-
from __future__ import annotations

import re
from collections.abc import Sequence as SequenceABC
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from bit_protein_design.sfgfp_standardization import read_fasta_records


STANDARD_OR_UNKNOWN_AA = set("ACDEFGHIKLMNPQRSTVWYX")
SMART_MASK_FASTA_RE = re.compile(
    r"^esm3_smart_mask_(seed_\d{4})(?:_profile(?P<profile>[A-Za-z0-9_.-]+))?"
    r"_mask(?P<mask>\d+(?:\.\d+)?)_t(?P<temperature>\d+(?:\.\d+)?)\.fa$"
)
BRIGHTNESS_PRIOR_MASK_INDICES_RE = re.compile(
    r"mask_indices_0based=\[(?P<indices>[^\]]*)\]"
)
TARGET_STEERING_RE = re.compile(
    r"\[TargetSteering\]\s+enabled=(?P<enabled>\S+)\s+profile=(?P<profile>\S+)\s+"
    r"mode=(?P<mode>\S+)\s+pairs_238=(?P<pairs_238>\S*)\s+pairs_0based=(?P<pairs_0based>\S*)"
)


def extract_brightness_prior_mask_indices(log_text: str) -> str:
    """从 Smart Mask 日志中提取实际使用的 brightness prior mask 位点。

    返回值保持 manifest 既有风格：用英文逗号连接 0-based 整数下标。
    该函数只解析日志用于结果追踪，不参与 mask 选择、采样、评分或排序。
    """

    if not log_text:
        return ""

    match = BRIGHTNESS_PRIOR_MASK_INDICES_RE.search(log_text)
    if not match:
        return ""

    indices: list[str] = []
    for token in match.group("indices").split(","):
        token = token.strip()
        if not token:
            continue
        try:
            indices.append(str(int(token)))
        except ValueError:
            continue
    return ",".join(indices)


def extract_target_steering_metadata(log_text: str) -> dict[str, object]:
    if not log_text:
        return {}
    match = TARGET_STEERING_RE.search(log_text)
    if not match:
        return {}
    enabled_text = match.group("enabled").strip().lower()
    return {
        "target_steering_enabled": enabled_text in {"1", "true", "yes", "on"},
        "target_steering_profile": match.group("profile"),
        "target_steering_mode": match.group("mode"),
        "target_steering_pairs_238": match.group("pairs_238"),
        "target_steering_pairs_0based": match.group("pairs_0based"),
    }


@dataclass(frozen=True)
class MpnnSeedRecord:
    seed_id: str
    original_header: str
    sequence: str
    original_length: int


def read_mpnn_seed_records(
    mpnn_fasta: Path,
    top_n: int | None = None,
    allowed_lengths: set[int] | None = None,
) -> list[MpnnSeedRecord]:
    """读取可安全传给 --mpnn-seq 的 ProteinMPNN seed 记录。"""

    if top_n is not None and top_n < 1:
        top_n = None

    seeds: list[MpnnSeedRecord] = []
    for header, sequence in read_fasta_records(mpnn_fasta):
        compact = re.sub(r"\s+", "", sequence or "").upper()
        if not compact:
            continue
        if set(compact) - STANDARD_OR_UNKNOWN_AA:
            continue
        if allowed_lengths is not None and len(compact) not in allowed_lengths:
            continue

        seed_index = len(seeds) + 1
        seeds.append(
            MpnnSeedRecord(
                seed_id=f"seed_{seed_index:04d}",
                original_header=header,
                sequence=compact,
                original_length=len(compact),
            )
        )
        if top_n is not None and len(seeds) >= top_n:
            break

    return seeds


def smart_mask_output_fasta_path(
    output_dir: Path,
    seed_id: str,
    mask_ratio: float,
    temperature: float,
    target_steering_profile: str | None = None,
) -> Path:
    """为单条 MPNN seed 生成确定性的 Smart Mask FASTA 输出路径。"""

    output_dir.mkdir(parents=True, exist_ok=True)
    safe_seed_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", seed_id)
    profile_suffix = ""
    if target_steering_profile:
        safe_profile = re.sub(r"[^A-Za-z0-9_.-]+", "_", target_steering_profile)
        profile_suffix = f"_profile{safe_profile}"
    return output_dir / f"esm3_smart_mask_{safe_seed_id}{profile_suffix}_mask{mask_ratio:.2f}_t{temperature:.2f}.fa"


def collect_smart_mask_fastas(output_dir: Path) -> list[tuple[str, Path]]:
    """收集 Smart Mask FASTA，作为 build_standardized_candidate_pool 的来源输入。"""

    if not output_dir.is_dir():
        return []

    collected: list[tuple[str, Path]] = []
    for fasta_path in sorted(output_dir.glob("esm3_smart_mask_seed_*_mask*_t*.fa")):
        match = SMART_MASK_FASTA_RE.match(fasta_path.name)
        if not match:
            continue
        seed_id = match.group(1)
        profile = match.group("profile")
        source_id = f"esm3_smart_mask_{seed_id}"
        if profile:
            source_id = f"{source_id}_{profile}"
        collected.append((source_id, fasta_path))
    return collected


def smart_mask_source_metadata(
    seed: MpnnSeedRecord,
    *,
    mask_ratio: float,
    temperature: float,
    num_steps: int,
    brightness_prior_enabled: bool | None = None,
    brightness_prior_global_multiplier: float | None = None,
    brightness_prior_secondary_multiplier: float | None = None,
    brightness_prior_mask_indices_0based: Sequence[int] | str | None = None,
    brightness_prior_template_hint: str | None = None,
    brightness_prior_fixed_jsonl_used: str | Path | None = None,
    target_steering_enabled: bool | None = None,
    target_steering_profile: str | None = None,
    target_steering_mode: str | None = None,
    target_steering_pairs_238: str | None = None,
    target_steering_pairs_0based: str | None = None,
) -> dict[str, object]:
    """为一份 Smart Mask 来源 FASTA 生成谱系追踪元数据。"""

    metadata: dict[str, object] = {
        "esm3_refinement_applied": True,
        "mpnn_seed_id": seed.seed_id,
        "smart_mask_ratio": f"{mask_ratio:.2f}",
        "esm3_temperature": f"{temperature:.2f}",
        "esm3_num_steps": num_steps,
    }
    if brightness_prior_enabled is not None:
        metadata.update(
            {
                "brightness_prior_smartmask_enabled": bool(brightness_prior_enabled),
                "brightness_prior_global_multiplier": (
                    f"{brightness_prior_global_multiplier:.2f}"
                    if brightness_prior_global_multiplier is not None
                    else ""
                ),
                "brightness_prior_secondary_multiplier": (
                    f"{brightness_prior_secondary_multiplier:.2f}"
                    if brightness_prior_secondary_multiplier is not None
                    else ""
                ),
                "brightness_prior_mask_indices_0based": (
                    ",".join(str(index) for index in brightness_prior_mask_indices_0based)
                    if isinstance(brightness_prior_mask_indices_0based, SequenceABC)
                    and not isinstance(brightness_prior_mask_indices_0based, str)
                    else (brightness_prior_mask_indices_0based or "")
                ),
                "brightness_prior_template_hint": brightness_prior_template_hint or "",
                "brightness_prior_fixed_jsonl_used": (
                    str(brightness_prior_fixed_jsonl_used) if brightness_prior_fixed_jsonl_used else ""
                ),
            }
        )
    if target_steering_enabled is not None:
        metadata.update(
            {
                "target_steering_enabled": bool(target_steering_enabled),
                "target_steering_profile": target_steering_profile or "",
                "target_steering_mode": target_steering_mode or "",
                "target_steering_pairs_238": target_steering_pairs_238 or "",
                "target_steering_pairs_0based": target_steering_pairs_0based or "",
            }
        )
    return metadata


def build_saprot_standardized_command(
    *,
    python_executable: str,
    saprot_script: Path,
    input_fasta: Path,
    output_dir: Path,
    pdb_path: Path,
    foldseek_cache: Path,
    team_name: str,
    top_k: int,
    mask_batch_size: int,
    dtype: str,
) -> list[str]:
    """构建只面向标准化 238 aa 候选的 SaProt 命令。"""

    return [
        python_executable,
        str(saprot_script),
        "--input",
        str(input_fasta),
        "--output-dir",
        str(output_dir),
        "--pdb",
        str(pdb_path),
        "--foldseek-cache",
        str(foldseek_cache),
        "--foldseek-mode",
        "local",
        "--team-name",
        team_name,
        "--top-k",
        str(top_k),
        "--mask-batch-size",
        str(mask_batch_size),
        "--dtype",
        dtype,
    ]


def count_fasta_records(path: Path) -> int:
    """统计 FASTA 记录数量；文件不存在时返回 0。"""

    if not path.is_file():
        return 0
    return len(read_fasta_records(path))


def count_source_records(source_fastas: Sequence[tuple[str, Path]]) -> dict[str, int]:
    """按来源统计记录数，不触发任何模型加载。"""

    return {source_name: count_fasta_records(path) for source_name, path in source_fastas}
