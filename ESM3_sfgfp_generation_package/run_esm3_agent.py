#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_esm3_agent.py
=================

用途
----
本脚本用于 2026 合成生物学挑战赛中的 sfGFP 候选序列探索：
读取同目录下的 2b3p.pdb 结构模板，将三维结构坐标作为 ESM-3 的
Structure Prompt，并让 ESM-3 在“序列轨道(sequence track)”上进行
零样本生成 / 逆折叠式生成，输出一批新的氨基酸序列。

设计思想
--------
ESM-3 是多模态蛋白质生成模型。一个蛋白可以被拆成多条“轨道”：
1. sequence：一维氨基酸序列
2. structure：三维结构坐标 / 结构 token
3. function：功能注释、motif 或其他功能相关信息

这里我们保留 2B3P 的结构轨道，清空序列轨道，让模型在给定骨架的
条件下重新生成氨基酸序列。对 GFP 这样的 beta-barrel 蛋白，结构提示
可以帮助维持整体折叠，同时 temperature=0.7 左右可以引入一定多样性。

依赖
----
    pip install esm

鉴权
----
脚本会按以下优先级读取 API Key：
1. 环境变量 ESM_API_KEY（推荐，最安全，适合服务器或 CI）
2. 同目录下的密钥文本文件，例如：
   - ESM3-API Key.txt
   - ESM_API_KEY.txt
   - esm_api_key.txt

密钥文本文件可以只写一行 key，也可以写成：
    ESM_API_KEY=你的密钥

注意：脚本永远不会把密钥打印到控制台。
"""

from __future__ import annotations

import argparse
import os
import random
import re
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping


PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


# ---------------------------------------------------------------------------
# 1. 全局常量区
# ---------------------------------------------------------------------------
# 默认模型名称。这里使用 ESM-3 Forge API 中常见的 medium 模型。
# 如果比赛阶段官方模型名有更新，可以通过命令行 --model 或环境变量 ESM_MODEL 覆盖。
DEFAULT_MODEL = "esm3-medium-2024-08"

# 默认读取脚本同目录下的 sfGFP 结构模板。
# 2B3P 是常用的 superfolder GFP 结构模板之一。
DEFAULT_PDB = "2b3p.pdb"

# 默认输出 FASTA 文件名。
# FASTA 是后续 ProteinMPNN、Foldseek、BLAST、AlphaFold/ESMFold 等工具常用格式。
DEFAULT_OUTPUT = "esm3_candidates.fa"

# 题目检查点：sfGFP 候选序列长度应落在 220-250 aa 之间。
# 这里把它写成默认过滤条件，避免后续手工筛选时漏掉不合格序列。
DEFAULT_MIN_LENGTH = 220
DEFAULT_MAX_LENGTH = 250

# 题目检查点：候选氨基酸序列必须以蛋氨酸 M 开头。
# ESM-3 在纯结构逆折叠时不一定自然给出起始 M，所以需要后处理过滤。
DEFAULT_REQUIRED_START = "M"

# 脚本会尝试从这些同目录文本文件中读取 API Key。
# 你的文件夹里已有 “ESM3-API Key.txt”，因此放在第一位。
API_KEY_FILE_CANDIDATES = (
    "ESM3-API Key.txt",
    "ESM_API_KEY.txt",
    "esm_api_key.txt",
)

# 用正则表达式检查生成结果是否只包含 20 种标准氨基酸。
# 这样可以避免把 mask、gap、未知字符 X 等意外写入候选 FASTA。
STANDARD_AA_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")

# ---------------------------------------------------------------------------
# Smart Masking 规则常量
# ---------------------------------------------------------------------------
# 这些位点来自 GFP / sfGFP 设计经验和题目中给定的文献规则。
# key 使用“生物学 1-based 编号”，也就是论文和 PDB 注释里最常见的残基编号；
# 后面真正访问 Python 字符串时，统一写成 position - 1，避免把编号体系混在一起。
SMART_MASK_FORCED_RESIDUES = {
    # 起始密码子对应的蛋氨酸。即使 2B3P 的可见结构从成熟蛋白第 2 位开始，
    # 提交/合成序列时仍然希望保留 N 端 M。
    1: "M",
    # Superfolder GFP golden mutations：提高折叠效率和稳定性。
    30: "R",
    39: "N",
    # chromophore triad：GFP 发色团来源三联体，必须强制为 TYG。
    # 注意 2B3P 结构文件里成熟发色团常被写成 HETATM 的 CRO A 66，
    # 但序列提示仍然按 65/66/67 三个位点固定。
    65: "T",
    66: "Y",
    67: "G",
    # 继续列出 sfGFP 关键稳定化突变位点。
    105: "T",
    145: "F",
    171: "V",
    206: "V",
}

# 发色团来源位点。Priority 2 会以这些位点/CRO 的所有 heavy atom 为中心，
# 搜索 5 Å 内的一层邻近残基并锁定它们。
SMART_MASK_CHROMOPHORE_POSITIONS = (65, 66, 67)

# TGP supercharging 思路：表面带正电或极性残基可能增加聚集风险或电荷分布不佳。
# 因此 K/R/N/Q 如果被判定在表面，就给更高 mask 概率，让 ESM-3 重新考虑
# 是否应换成 D/E 等更利于水溶性和热稳定性的残基。
SMART_MASK_SURFACE_REDESIGN_AAS = set("KRNQ")
SMART_MASK_SURFACE_PROBABILITY = 0.8

# ProteinMPNN 输出有时会包含 X（未知/不可设计位置，例如成熟 chromophore 的 CRO）。
# 这里允许 X 进入函数，但后续会把 X 转成 "_"，而不是把 X 当作真实氨基酸保留。
SMART_MASK_STANDARD_OR_UNKNOWN = set("ACDEFGHIKLMNPQRSTVWYX")


def _iter_heavy_atoms(residue):
    """遍历 Biopython residue 中的非氢原子。

    做距离判断时只看 heavy atoms，可以避免氢原子缺失或命名差异带来的噪声。
    """

    for atom in residue.get_atoms():
        element = (getattr(atom, "element", "") or "").strip().upper()
        atom_name = atom.get_name().strip().upper()
        if element == "H" or atom_name.startswith("H"):
            continue
        yield atom


def _residue_position(residue) -> int | None:
    """读取 residue 的 1-based 生物学/PDB 残基编号。"""

    try:
        return int(residue.id[1])
    except (TypeError, ValueError, IndexError):
        return None


def _load_pdb_residue_context(wt_pdb_path: str | Path, sequence_length: int) -> tuple[set[int], set[int]]:
    """从 PDB 中识别发色团一层邻近残基和表面暴露残基。

    2B3P 会把成熟发色团写成异源残基 CRO A 66，而不是普通的 65/66/67
    三个 ATOM 残基。因此这里把 65-67 号残基和 residue name 为 CRO 的原子
    都纳入“发色团原子池”，用于 5 Å first-shell 搜索。
    """

    try:
        from Bio.PDB import NeighborSearch, PDBParser
        from Bio.PDB.Polypeptide import is_aa
    except ImportError as exc:
        raise RuntimeError("Smart Masking 需要 Biopython，请先安装：pip install biopython") from exc

    # QUIET=True 可以隐藏 PDB 文件中常见的格式警告，避免比赛运行日志被刷屏。
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("wt_sfgfp", str(wt_pdb_path))

    # 2B3P 这类单体模板通常只需要第一个 model。若未来换成 NMR 多模型结构，
    # 也建议先挑一个代表性 model，而不是混用多个 model 的坐标。
    model = next(structure.get_models())

    residues = list(model.get_residues())

    # heavy_atoms：整条结构里所有非氢原子，用于 NeighborSearch 的搜索空间。
    # chromophore_atoms：发色团相关原子，用作搜索中心。
    # ca_records：每个普通氨基酸残基的 CA 坐标，用于粗略判断表面暴露程度。
    heavy_atoms = []
    chromophore_atoms = []
    ca_records: list[tuple[int, object]] = []

    for residue in residues:
        position = _residue_position(residue)
        resname = residue.get_resname().strip().upper()
        residue_heavy_atoms = list(_iter_heavy_atoms(residue))
        heavy_atoms.extend(residue_heavy_atoms)

        if position in SMART_MASK_CHROMOPHORE_POSITIONS or resname == "CRO":
            chromophore_atoms.extend(residue_heavy_atoms)

        # Smart Mask 返回的是序列 prompt，因此只保留能映射到 mpnn_seq 的位置。
        # PDB 里的水、离子、配体、编号超出序列长度的残基都跳过。
        if position is None or not 1 <= position <= sequence_length:
            continue
        if is_aa(residue, standard=False) and residue.has_id("CA"):
            ca_records.append((position, residue["CA"]))

    first_shell_positions: set[int] = set()
    if heavy_atoms and chromophore_atoms:
        # NeighborSearch 使用 KD-tree，比手写双重循环更清晰也更快。
        # level="R" 表示把命中的原子向上归并到 residue 层级，最终得到残基集合。
        atom_search = NeighborSearch(heavy_atoms)
        for chromophore_atom in chromophore_atoms:
            for nearby_residue in atom_search.search(chromophore_atom.coord, 5.0, level="R"):
                position = _residue_position(nearby_residue)
                if position is not None and 1 <= position <= sequence_length:
                    first_shell_positions.add(position)

    surface_positions: set[int] = set()
    if ca_records:
        # 这里没有强依赖 FreeSASA，是为了让脚本在普通比赛环境中更容易复现。
        # 启发式分两层：
        # 1. CA 距离结构几何中心越远，越可能在 barrel 外表面；
        # 2. 10 Å 内 CA 邻居越少，局部越疏松/暴露。
        # 这不是严格 SASA，但足够用于“提高表面 K/R/N/Q mask 概率”的软约束。
        coords = [atom.coord for _position, atom in ca_records]
        centroid = sum(coords) / len(coords)
        radius_by_position = {
            position: float(((atom.coord - centroid) ** 2).sum() ** 0.5)
            for position, atom in ca_records
        }

        # 取半径排名靠外的约 35% 作为一类表面候选。
        # 对 beta-barrel 来说，这比固定距离阈值更稳，因为不同 PDB 的坐标尺度/
        # 截取范围可能略有差异。
        sorted_radii = sorted(radius_by_position.values())
        surface_cutoff = sorted_radii[int(0.65 * (len(sorted_radii) - 1))]

        for position, atom in ca_records:
            neighbor_count = 0
            for _other_position, other_atom in ca_records:
                distance = float(((atom.coord - other_atom.coord) ** 2).sum() ** 0.5)
                if distance <= 10.0:
                    neighbor_count += 1

            # 满足“整体靠外”或“局部邻居较少”任一条件，都认为该位点值得作为表面位点。
            if radius_by_position[position] >= surface_cutoff or neighbor_count <= 16:
                surface_positions.add(position)

    return first_shell_positions, surface_positions


@dataclass(frozen=True)
class SmartMaskPromptSeed:
    sequence: str
    pdb_to_prompt_position: dict[int, int] | None
    removed_pdb_positions: tuple[int, ...]


def project_mpnn_sequence_to_structure_prompt(mpnn_seq: str, prompt_length: int) -> SmartMaskPromptSeed:
    """把 ProteinMPNN sfGFP 序列投影到 ESM-3 可见结构 prompt 坐标。"""

    sequence = re.sub(r"\s+", "", mpnn_seq or "").upper()
    if len(sequence) == prompt_length:
        return SmartMaskPromptSeed(sequence, None, ())

    if len(sequence) - prompt_length != 3:
        raise ValueError(
            "mpnn_seq length is not compatible with the ESM-3 structure prompt: "
            f"mpnn_seq={len(sequence)}, prompt={prompt_length}"
        )

    # 2B3P 的 ProteinMPNN 输出通常覆盖 PDB 2-232 位，并把成熟 CRO/发色团
    # 来源三联体编码为序列中的第 64-66 位。ESMProtein.from_pdb 会排除这些
    # 非标准坐标，因此 Smart Mask sequence prompt 必须精确去掉这 3 个占位。
    chromophore_start = 63
    chromophore_end = chromophore_start + 3
    chromophore_token = sequence[chromophore_start:chromophore_end]
    if chromophore_token not in {"XXX", "TYG"}:
        raise ValueError(
            "mpnn_seq has a 3-aa length surplus, but positions 64-66 are not "
            f"the expected XXX/TYG chromophore placeholder: {chromophore_token!r}"
        )

    pdb_residue_numbers = list(range(2, 2 + len(sequence)))
    projected_sequence = sequence[:chromophore_start] + sequence[chromophore_end:]
    projected_residue_numbers = pdb_residue_numbers[:chromophore_start] + pdb_residue_numbers[chromophore_end:]
    pdb_to_prompt_position = {
        residue_number: prompt_index
        for prompt_index, residue_number in enumerate(projected_residue_numbers, start=1)
    }
    removed_pdb_positions = tuple(pdb_residue_numbers[chromophore_start:chromophore_end])

    if len(projected_sequence) != prompt_length:
        raise ValueError(
            "Projected mpnn_seq still does not match the ESM-3 prompt length: "
            f"projected={len(projected_sequence)}, prompt={prompt_length}"
        )

    return SmartMaskPromptSeed(projected_sequence, pdb_to_prompt_position, removed_pdb_positions)


def _project_positions(
    positions: set[int],
    pdb_to_prompt_position: Mapping[int, int] | None,
) -> set[int]:
    if pdb_to_prompt_position is None:
        return positions
    return {
        prompt_position
        for pdb_position in positions
        if (prompt_position := pdb_to_prompt_position.get(pdb_position)) is not None
    }


def _project_forced_residues(
    sequence_length: int,
    pdb_to_prompt_position: Mapping[int, int] | None,
) -> dict[int, str]:
    if pdb_to_prompt_position is None:
        return {
            position: aa
            for position, aa in SMART_MASK_FORCED_RESIDUES.items()
            if 1 <= position <= sequence_length
        }

    projected = {
        prompt_position: aa
        for pdb_position, aa in SMART_MASK_FORCED_RESIDUES.items()
        if (prompt_position := pdb_to_prompt_position.get(pdb_position)) is not None
        and 1 <= prompt_position <= sequence_length
    }

    # 成熟 2B3P 坐标中没有 N 端起始 M。这里仍把第一个可见 prompt 位点设为
    # M，以保留脚本原有的 required-start 行为；下游 238 aa 标准化会在
    # SaProt 打分前恢复精确的全长坐标系。
    projected.setdefault(1, "M")
    return projected


def _resolve_target_steering(
    sequence_length: int,
    template_hint: str | None,
    profile: str | Mapping[int, str] | None,
) -> tuple[str, dict[int, str], str, str]:
    """把 238 aa 坐标下的目标 motif 映射成当前 ESM prompt 坐标。"""

    from bit_protein_design.brightness_mutation_prior import (
        format_target_steering_pairs_238,
        get_target_steering_map,
        resolve_target_steering_profile,
    )

    profile_name, _target_238 = resolve_target_steering_profile(profile)
    target_map = get_target_steering_map(
        sequence_length,
        template_hint=template_hint,
        profile=profile,
    )
    pairs_238 = format_target_steering_pairs_238(profile)
    pairs_0based = ",".join(f"{index}{aa}" for index, aa in sorted(target_map.items()))
    return profile_name, target_map, pairs_238, pairs_0based


def _target_steering_metadata(
    *,
    enabled: bool,
    profile: str,
    mode: str,
    pairs_238: str,
    pairs_0based: str,
    required_residues_0based: Mapping[int, str] | None = None,
) -> dict[str, object]:
    return {
        "target_steering_enabled": bool(enabled),
        "target_steering_profile": profile,
        "target_steering_mode": mode,
        "target_steering_pairs_238": pairs_238,
        "target_steering_pairs_0based": pairs_0based,
        "target_steering_required_residues_0based": dict(required_residues_0based or {}),
    }


def generate_smart_mask_sequence(
    wt_pdb_path: str | Path,
    mpnn_seq: str,
    base_mask_ratio: float = 0.3,
    pdb_to_prompt_position: Mapping[int, int] | None = None,
    brightness_prior_enabled: bool = False,
    brightness_prior_fixed_jsonl: str | Path | None = None,
    brightness_prior_template_hint: str | None = None,
    brightness_prior_protein_name_hint: str | None = None,
    brightness_prior_chain_id: str = "A",
    brightness_prior_global_multiplier: float = 5.0,
    brightness_prior_secondary_multiplier: float = 3.0,
    target_steering_enabled: bool = False,
    target_steering_profile: str | Mapping[int, str] = "balanced_v2",
    target_steering_mode: str = "prompt_lock",
    target_steering_template_hint: str | None = None,
    return_metadata: bool = False,
) -> str | tuple[str, dict[str, object]]:
    """把 ProteinMPNN 序列和 sfGFP 结构规则融合成 ESM-3 Sequence Prompt。

    所有规则里的位置都按 1-based 生物学编号处理，例如第 65 位对应
    ``mpnn_seq[64]``。返回值只包含标准氨基酸字母和 ``_``：
    - 字母：保留 ProteinMPNN 设计或强制指定的保守位点
    - ``_``：交给 ESM-3 重新设计

    brightness prior 只替换 Priority 5 的普通随机 mask 位点选择；更高优先级的
    发色团、邻域、末端和表面 K/R/N/Q 逻辑保持原样。
    """

    if not 0.0 <= base_mask_ratio <= 1.0:
        raise ValueError("base_mask_ratio 必须在 0.0 到 1.0 之间")

    sequence = re.sub(r"\s+", "", mpnn_seq).upper()
    if not sequence:
        raise ValueError("mpnn_seq 不能为空")

    invalid_chars = sorted(set(sequence) - SMART_MASK_STANDARD_OR_UNKNOWN)
    if invalid_chars:
        raise ValueError(f"mpnn_seq 含有不支持的字符：{''.join(invalid_chars)!r}")

    sequence_length = len(sequence)
    target_steering_mode = (target_steering_mode or "prompt_lock").strip()
    if target_steering_mode not in {"prompt_lock", "mask_only"}:
        raise ValueError(f"unsupported target_steering_mode: {target_steering_mode!r}")

    target_profile_name = "disabled"
    target_map_0based: dict[int, str] = {}
    target_pairs_238 = ""
    target_pairs_0based = ""
    if target_steering_enabled:
        target_profile_name, target_map_0based, target_pairs_238, target_pairs_0based = _resolve_target_steering(
            sequence_length,
            target_steering_template_hint or brightness_prior_template_hint,
            target_steering_profile,
        )
    target_positions_1based = {index + 1 for index in target_map_0based}
    target_metadata = _target_steering_metadata(
        enabled=target_steering_enabled,
        profile=target_profile_name,
        mode=target_steering_mode,
        pairs_238=target_pairs_238,
        pairs_0based=target_pairs_0based,
        required_residues_0based=target_map_0based if target_steering_enabled and target_steering_mode == "prompt_lock" else {},
    )
    print(
        "[TargetSteering] "
        f"enabled={str(target_steering_enabled).lower()} "
        f"profile={target_profile_name} "
        f"mode={target_steering_mode} "
        f"pairs_238={target_pairs_238} "
        f"pairs_0based={target_pairs_0based}"
    )

    # 先以 ProteinMPNN 序列作为底稿；如果 MPNN 输出里带有 X，则先转成 mask，
    # 避免把未知残基直接送进 ESM-3。
    prompt = [aa if aa in "ACDEFGHIKLMNPQRSTVWY" else "_" for aa in sequence]
    all_positions = set(range(1, sequence_length + 1))

    # Priority 1：绝对保守位点。这里直接覆盖 MPNN 序列，确保发色团三联体、
    # superfolder golden mutations 和起始 M 不会被随机 masking 逻辑影响。
    forced_positions = _project_forced_residues(sequence_length, pdb_to_prompt_position)
    if target_steering_enabled and target_steering_mode == "prompt_lock":
        # target prompt lock 的优先级高于旧 forced residue，例如允许 145F -> 145Y、206V -> 206K。
        for position in target_positions_1based:
            forced_positions.pop(position, None)

    # Priority 2/4 需要结构信息：first_shell_positions 用于锁定发色团近邻，
    # surface_positions 用于识别可能适合重新设计电荷/极性的表面残基。
    context_length = max(pdb_to_prompt_position) if pdb_to_prompt_position else sequence_length
    first_shell_positions, surface_positions = _load_pdb_residue_context(wt_pdb_path, context_length)
    first_shell_positions = _project_positions(first_shell_positions, pdb_to_prompt_position)
    surface_positions = _project_positions(surface_positions, pdb_to_prompt_position)
    locked_positions = set(forced_positions) | first_shell_positions
    if target_steering_enabled and target_steering_mode == "prompt_lock":
        # Forge SDK 当前不暴露 logits，因此用“写入 prompt + 排除 mask + 生成后校验”实现稳健引导。
        locked_positions.update(target_positions_1based)
    elif target_steering_enabled and target_steering_mode == "mask_only":
        locked_positions.difference_update(target_positions_1based)

    for position, aa in forced_positions.items():
        prompt[position - 1] = aa
    if target_steering_enabled and target_steering_mode == "prompt_lock":
        for index, aa in target_map_0based.items():
            prompt[index] = aa

    # Priority 3：N/C 端柔性区域全部 mask，但第 1 位 M 属于 Priority 1，
    # 因此从 terminal mask 集合中排除。
    termini_positions = set(range(1, min(10, sequence_length) + 1))
    termini_positions.update(range(max(1, sequence_length - 9), sequence_length + 1))
    termini_positions.discard(1)

    priority3_masked = 0
    for position in sorted(termini_positions - locked_positions):
        if prompt[position - 1] != "_":
            priority3_masked += 1
        prompt[position - 1] = "_"

    priority4_candidates = 0
    priority4_masked = 0
    priority5_masked = 0
    priority5_candidate_positions: list[int] = []

    # Priority 4/5：先处理表面 K/R/N/Q 的高概率 mask，再对普通 barrel 位点
    # 按 base_mask_ratio 做随机 mask。locked 和 termini 已经在更高优先级处理。
    for position in sorted(all_positions - locked_positions - termini_positions):
        aa = sequence[position - 1]

        if position in surface_positions and aa in SMART_MASK_SURFACE_REDESIGN_AAS:
            priority4_candidates += 1
            if random.random() < SMART_MASK_SURFACE_PROBABILITY:
                if prompt[position - 1] != "_":
                    priority4_masked += 1
                prompt[position - 1] = "_"
            continue

        if aa not in "ACDEFGHIKLMNPQRSTVWY":
            if prompt[position - 1] != "_":
                priority5_masked += 1
            prompt[position - 1] = "_"
            continue

        priority5_candidate_positions.append(position)

    if brightness_prior_enabled and priority5_candidate_positions:
        try:
            from bit_protein_design.brightness_mutation_prior import choose_weighted_mask_indices

            allowed_indices = {position - 1 for position in priority5_candidate_positions}
            blocked_indices = {
                position - 1
                for position in locked_positions | termini_positions
                if 1 <= position <= sequence_length
            }
            mask_indices = choose_weighted_mask_indices(
                seed_seq=sequence,
                mask_ratio=base_mask_ratio,
                template_hint=brightness_prior_template_hint,
                fixed_positions_jsonl=brightness_prior_fixed_jsonl,
                protein_name_hint=brightness_prior_protein_name_hint,
                chain_id=brightness_prior_chain_id,
                min_masks=1,
                global_hotspot_multiplier=brightness_prior_global_multiplier,
                secondary_hotspot_multiplier=brightness_prior_secondary_multiplier,
                allowed_indices=allowed_indices,
                blocked_indices=blocked_indices,
            )
            for index in mask_indices:
                if prompt[index] != "_":
                    priority5_masked += 1
                prompt[index] = "_"
            print(
                "[BrightnessPrior SmartMask] "
                f"len={sequence_length}, mask_count={len(mask_indices)}, "
                f"mask_indices_0based={mask_indices}, "
                f"template_hint={brightness_prior_template_hint!r}, "
                f"fixed_jsonl={brightness_prior_fixed_jsonl}"
            )
        except Exception as exc:
            print(f"[WARN] Brightness prior Smart Mask failed; fallback to random mask. Error: {exc}")
            for position in priority5_candidate_positions:
                if random.random() < base_mask_ratio:
                    if prompt[position - 1] != "_":
                        priority5_masked += 1
                    prompt[position - 1] = "_"
    else:
        for position in priority5_candidate_positions:
            if random.random() < base_mask_ratio:
                if prompt[position - 1] != "_":
                    priority5_masked += 1
                prompt[position - 1] = "_"

    print(
        "[smart-mask] Priority 1 强制保守位点数："
        f"{len(forced_positions)}；Priority 2 发色团一层锁定位点数："
        f"{len(first_shell_positions - set(forced_positions))}"
    )
    print(
        "[smart-mask] Priority 3 末端 mask 数："
        f"{priority3_masked}；Priority 4 表面高概率 mask 数："
        f"{priority4_masked}/{priority4_candidates}；Priority 5 随机/清理 mask 数："
        f"{priority5_masked}"
    )

    smart_sequence = "".join(prompt)
    if return_metadata:
        return smart_sequence, target_metadata
    return smart_sequence


# ---------------------------------------------------------------------------
# 2. 数据结构区
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class GenerationJob:
    """单条候选序列生成任务的参数集合。

    用 dataclass 的好处是让参数传递更清楚，尤其适合教学分享：
    - index：当前生成第几条序列
    - temperature：采样温度，越高越发散，越低越保守
    - num_steps：ESM-3 迭代解码步数
    - max_retries：网络/API 失败时最多重试几次
    - retry_sleep：第一次重试前等待秒数，之后指数退避
    - min_length/max_length：比赛允许的 sfGFP 序列长度范围
    - required_start：题目要求的起始氨基酸，默认是 M
    - max_filter_attempts：为了得到一条合格序列，最多允许丢弃多少次不合格生成结果
    """

    index: int
    temperature: float
    num_steps: int
    max_retries: int
    retry_sleep: float
    min_length: int
    max_length: int
    required_start: str
    max_filter_attempts: int
    required_residues_0based: dict[int, str] = field(default_factory=dict)


# ---------------------------------------------------------------------------
# 3. 通用工具函数
# ---------------------------------------------------------------------------
def log(message: str) -> None:
    """输出带时间戳的中文日志。

    flush=True 可以让日志立刻显示出来，适合长时间 API 调用时观察进度。
    """

    now = time.strftime("%H:%M:%S")
    print(f"[{now}] {message}", flush=True)


def positive_int(value: str) -> int:
    """argparse 类型检查：保证某个命令行参数是正整数。"""

    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def bounded_temperature(value: str) -> float:
    """argparse 类型检查：保证采样温度大于 0。"""

    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("temperature 必须大于 0")
    return parsed


def parse_args() -> argparse.Namespace:
    """解析命令行参数。

    所有参数都给了默认值，因此最简单的用法是：
        python run_esm3_agent.py

    常见比赛探索用法是：
        python run_esm3_agent.py --num-candidates 32 --temperature 0.7

    如果只想用结构中的某个残基区间作为 prompt，可以加：
        python run_esm3_agent.py --start 1 --end 238
    """

    script_dir = Path(__file__).resolve().parent

    parser = argparse.ArgumentParser(
        description="调用 ESM-3 Forge API，从 sfGFP 结构模板生成候选氨基酸序列。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # 输入/输出相关参数
    parser.add_argument("--pdb", type=Path, default=script_dir / DEFAULT_PDB, help="输入 PDB 文件路径")
    parser.add_argument("--output", type=Path, default=script_dir / DEFAULT_OUTPUT, help="输出 FASTA 文件路径")

    # ESM-3 API 相关参数
    parser.add_argument("--model", default=os.environ.get("ESM_MODEL", DEFAULT_MODEL), help="ESM-3 Forge 模型名")
    parser.add_argument("--chain", default="detect", help="PDB 链 ID；detect 表示让 SDK 自动检测")

    # 生成策略相关参数
    parser.add_argument("--num-candidates", type=positive_int, default=8, help="生成候选序列数量")
    parser.add_argument("--temperature", type=bounded_temperature, default=0.7, help="采样温度")
    parser.add_argument("--num-steps", type=positive_int, default=32, help="迭代解码步数")
    parser.add_argument("--min-length", type=positive_int, default=DEFAULT_MIN_LENGTH, help="候选序列最小允许长度")
    parser.add_argument("--max-length", type=positive_int, default=DEFAULT_MAX_LENGTH, help="候选序列最大允许长度")
    parser.add_argument("--required-start", default=DEFAULT_REQUIRED_START, help="候选序列必须以该氨基酸开头；留空表示不限制")
    parser.add_argument("--mpnn-seq", default=None, help="ProteinMPNN 生成的序列；提供后会构建 Smart Mask 序列提示")
    parser.add_argument("--smart-mask-base-ratio", type=float, default=0.3, help="Smart Mask 中普通非关键残基的基础 mask 概率")
    parser.add_argument(
        "--brightness-prior-smart-mask",
        "--brightness-prior-smart-mask-enabled",
        dest="brightness_prior_smart_mask_enabled",
        action="store_true",
        help="启用亮度突变位点先验加权的 Smart Mask 位点抽样",
    )
    parser.add_argument(
        "--brightness-prior-fixed-jsonl",
        type=Path,
        default=None,
        help="ProteinMPNN fixed_positions.jsonl 路径，用于避免 Smart Mask 改写固定位点",
    )
    parser.add_argument(
        "--brightness-prior-template-hint",
        default=None,
        help="seed 坐标系提示，例如 2b3p 或 2b3p_projected_prompt",
    )
    parser.add_argument("--brightness-prior-protein-name", default=None, help="fixed_positions.jsonl 中的结构名提示")
    parser.add_argument("--brightness-prior-chain", default="A", help="fixed_positions.jsonl 中的链 ID")
    parser.add_argument("--brightness-prior-global-multiplier", type=float, default=5.0, help="global hotspot mask 权重倍数")
    parser.add_argument("--brightness-prior-secondary-multiplier", type=float, default=3.0, help="secondary hotspot mask 权重倍数")
    parser.add_argument(
        "--enable-target-steering",
        "--target-steering",
        dest="enable_target_steering",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="启用按亮度 motif 写入 sequence prompt 的 target steering",
    )
    parser.add_argument("--target-steering-profile", default="balanced_v2", help="target steering profile 名称")
    parser.add_argument(
        "--target-steering-mode",
        choices=("prompt_lock", "mask_only"),
        default="prompt_lock",
        help="target steering 应用方式；当前主管线默认 prompt_lock",
    )
    parser.add_argument("--max-filter-attempts", type=positive_int, default=80, help="为得到每条合格候选，最多尝试生成多少次")

    # 网络容错相关参数
    parser.add_argument("--max-retries", type=positive_int, default=3, help="每条序列的最大 API 重试次数")
    parser.add_argument("--retry-sleep", type=float, default=5.0, help="首次重试前等待秒数，后续指数退避")

    # 结构截取相关参数
    # ESM-3 可以接受整条结构，也可以接受局部结构片段。
    # start/end 是 1-based，符合生物学残基编号的直觉。
    parser.add_argument("--start", type=positive_int, default=None, help="可选：截取结构提示的起始残基，1-based 且包含")
    parser.add_argument("--end", type=positive_int, default=None, help="可选：截取结构提示的结束残基，1-based 且包含")

    # 输出管理相关参数
    parser.add_argument("--append", action="store_true", help="追加写入 FASTA，而不是覆盖")

    return parser.parse_args()


# ---------------------------------------------------------------------------
# 4. API Key 与依赖加载
# ---------------------------------------------------------------------------
def read_api_key_from_text_file(path: Path) -> str | None:
    """从文本文件读取 API Key。

    支持两种写法：
    1. 文件里只有一行密钥
    2. 文件里写 ESM_API_KEY=密钥

    同时允许空行和 # 注释行，方便团队分享模板文件。
    """

    if not path.exists() or not path.is_file():
        return None

    # utf-8-sig 可以兼容 Windows 记事本可能写入的 BOM。
    # 如果用户用其他编码保存，errors="ignore" 可以避免脚本直接崩溃。
    content = path.read_text(encoding="utf-8-sig", errors="ignore")
    for raw_line in content.splitlines():
        line = raw_line.strip()

        # 跳过空行和注释行。
        if not line or line.startswith("#"):
            continue

        # 支持 KEY=VALUE 格式。
        if "=" in line:
            key_name, key_value = line.split("=", 1)
            if key_name.strip() in {"ESM_API_KEY", "API_KEY", "TOKEN"}:
                return key_value.strip().strip('"').strip("'")

        # 如果不是 KEY=VALUE，就把第一条非空非注释行当作密钥。
        return line.strip('"').strip("'")

    return None


def load_api_key(script_dir: Path) -> str:
    """按优先级读取 ESM API Key。

    安全策略：
    - 优先读环境变量，避免把密钥落盘。
    - 如果环境变量不存在，再读同目录密钥文本文件。
    - 日志只告诉用户“从哪里读取到了密钥”，绝不打印密钥本身。
    """

    env_token = os.environ.get("ESM_API_KEY")
    if env_token:
        log("已从环境变量 ESM_API_KEY 读取 API Key。")
        return env_token.strip()

    for file_name in API_KEY_FILE_CANDIDATES:
        key_file = script_dir / file_name
        file_token = read_api_key_from_text_file(key_file)
        if file_token:
            log(f"已从同目录密钥文件读取 API Key：{key_file.name}")
            return file_token

    candidates = "、".join(API_KEY_FILE_CANDIDATES)
    raise SystemExit(
        "未检测到 ESM API Key。\n"
        "请设置环境变量 ESM_API_KEY，或在脚本同目录创建密钥文本文件："
        f"{candidates}"
    )


def import_esm_sdk():
    """延迟导入 esm 官方 SDK。

    把 import 放在函数里有两个好处：
    1. 如果用户只是运行 --help，不必立刻要求已安装 esm。
    2. 报错信息可以写得更清楚，便于同学复现环境。
    """

    try:
        import esm
        from esm.sdk.api import ESMProteinError, GenerationConfig
    except ImportError as exc:
        raise SystemExit("未找到 esm 官方 SDK。请先安装依赖：pip install esm") from exc

    return esm, ESMProteinError, GenerationConfig


# ---------------------------------------------------------------------------
# 5. 输入检查与 ESM-3 客户端初始化
# ---------------------------------------------------------------------------
def validate_inputs(args: argparse.Namespace) -> None:
    """检查输入参数是否合理。

    这里不做 API Key 检查，因为 API Key 由 load_api_key 单独负责。
    """

    if not args.pdb.exists():
        raise SystemExit(f"未找到结构模板文件：{args.pdb}")

    if args.start is not None and args.end is not None and args.start > args.end:
        raise SystemExit("--start 不能大于 --end。")

    if args.min_length > args.max_length:
        raise SystemExit("--min-length 不能大于 --max-length。")

    args.required_start = args.required_start.strip().upper()
    if args.required_start and not STANDARD_AA_PATTERN.match(args.required_start):
        raise SystemExit("--required-start 必须是标准氨基酸字母，例如 M；留空表示不限制。")

    if not 0.0 <= args.smart_mask_base_ratio <= 1.0:
        raise SystemExit("--smart-mask-base-ratio 必须在 0.0 到 1.0 之间。")

    if args.brightness_prior_global_multiplier <= 0:
        raise SystemExit("--brightness-prior-global-multiplier 必须大于 0。")
    if args.brightness_prior_secondary_multiplier <= 0:
        raise SystemExit("--brightness-prior-secondary-multiplier 必须大于 0。")

    if args.enable_target_steering:
        if not args.mpnn_seq:
            raise SystemExit("--enable-target-steering 需要同时提供 --mpnn-seq。")
        try:
            from bit_protein_design.brightness_mutation_prior import resolve_target_steering_profile

            resolve_target_steering_profile(args.target_steering_profile)
        except Exception as exc:
            raise SystemExit(f"--target-steering-profile 无效：{exc}") from exc

    if args.mpnn_seq:
        args.mpnn_seq = re.sub(r"\s+", "", args.mpnn_seq).upper()

    if args.retry_sleep < 0:
        raise SystemExit("--retry-sleep 不能为负数。")

    # 如果输出目录不存在，自动创建。
    # parents=True 表示可以递归创建多层目录。
    args.output.parent.mkdir(parents=True, exist_ok=True)


def build_client(esm_module, model: str, token: str):
    """创建 ESM-3 Forge 客户端。

    官方 SDK 版本可能会变化，所以这里写了两层兼容：
    1. 首选官方 README 推荐的 esm.sdk.client(...)
    2. 如果该 helper 不存在，则退回到 ESM3ForgeInferenceClient
    """

    try:
        from esm.sdk import client as sdk_client

        return sdk_client(model, token=token)
    except (ImportError, AttributeError):
        if hasattr(esm_module, "sdk") and hasattr(esm_module.sdk, "client"):
            return esm_module.sdk.client(model, token=token)

    from esm.sdk.forge import ESM3ForgeInferenceClient

    return ESM3ForgeInferenceClient(
        model=model,
        url="https://forge.evolutionaryscale.ai",
        token=token,
    )


# ---------------------------------------------------------------------------
# 6. 构建 Structure Prompt
# ---------------------------------------------------------------------------
def load_structure_prompt(args: argparse.Namespace):
    """从 PDB 文件构建 ESMProtein 结构提示。

    关键步骤：
    1. 用 ESMProtein.from_pdb 读取 PDB。
    2. 如果用户指定 --start/--end，则截取结构片段。
    3. 将 protein.sequence 设为 None，表示序列轨道未知。
    4. 保留结构坐标，让 ESM-3 根据结构条件生成序列。
    """

    from esm.sdk.api import ESMProtein

    log(f"正在加载结构模板：{args.pdb}")

    # chain_id="detect" 会让 SDK 尝试自动选择链。
    # 如果 PDB 有多条链，建议显式指定 --chain A 之类的链 ID。
    protein = ESMProtein.from_pdb(args.pdb, chain_id=args.chain)

    original_length = len(protein)

    # 如果用户指定了残基范围，就只保留对应结构片段。
    # 这一步适合做局部 scaffold、局部 motif 周围序列重设计等探索。
    if args.start is not None or args.end is not None:
        start_idx = 0 if args.start is None else args.start - 1
        end_idx = original_length if args.end is None else args.end

        if start_idx >= original_length:
            raise SystemExit(f"--start 超出结构长度：结构长度为 {original_length}")
        if end_idx > original_length:
            raise SystemExit(f"--end 超出结构长度：结构长度为 {original_length}")

        log(f"正在截取坐标片段：残基 {start_idx + 1}-{end_idx}")

        # ESMProtein 自身不一定在所有 SDK 版本中都支持切片。
        # 转成 ProteinChain 后切片，再转回 ESMProtein，更稳定。
        protein_chain = protein.to_protein_chain()[start_idx:end_idx]
        protein = ESMProtein.from_protein_chain(protein_chain)

    prompt_length = len(protein)

    # 这是本脚本最关键的一段：
    # 如果题目要求序列必须以 M 开头，就把 sequence track 的第一个位置固定为 M，
    # 其余位置使用 "_" 作为 mask，交给 ESM-3 补全。
    #
    # 这样比“生成后不断过滤”更高效，因为 2B3P 的 PDB 结构通常从成熟蛋白的
    # 第一个可见残基开始，并不天然包含翻译起始蛋氨酸；纯结构逆折叠时模型
    # 很容易反复生成 A/G 等成熟蛋白首位残基。
    args.target_steering_metadata = _target_steering_metadata(
        enabled=False,
        profile="disabled",
        mode="prompt_lock",
        pairs_238="",
        pairs_0based="",
    )
    if args.mpnn_seq:
        try:
            smart_seed = project_mpnn_sequence_to_structure_prompt(args.mpnn_seq, prompt_length)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc

        if smart_seed.removed_pdb_positions:
            log(
                "Smart Mask 已将 ProteinMPNN seed 投影到 ESM-3 可见结构坐标；"
                f"移除 PDB 位点 {list(smart_seed.removed_pdb_positions)} 的 CRO/发色团占位。"
            )

        smart_sequence, target_steering_metadata = generate_smart_mask_sequence(
            args.pdb,
            smart_seed.sequence,
            args.smart_mask_base_ratio,
            pdb_to_prompt_position=smart_seed.pdb_to_prompt_position,
            brightness_prior_enabled=args.brightness_prior_smart_mask_enabled,
            brightness_prior_fixed_jsonl=args.brightness_prior_fixed_jsonl,
            brightness_prior_template_hint=args.brightness_prior_template_hint,
            brightness_prior_protein_name_hint=args.brightness_prior_protein_name or args.pdb.stem,
            brightness_prior_chain_id=args.brightness_prior_chain,
            brightness_prior_global_multiplier=args.brightness_prior_global_multiplier,
            brightness_prior_secondary_multiplier=args.brightness_prior_secondary_multiplier,
            target_steering_enabled=getattr(args, "enable_target_steering", False),
            target_steering_profile=getattr(args, "target_steering_profile", "balanced_v2"),
            target_steering_mode=getattr(args, "target_steering_mode", "prompt_lock"),
            target_steering_template_hint=args.brightness_prior_template_hint,
            return_metadata=True,
        )
        args.target_steering_metadata = target_steering_metadata
        if len(smart_sequence) != prompt_length:
            raise SystemExit(
                "Smart Mask 序列长度与结构提示长度不一致："
                f"序列 {len(smart_sequence)} 个残基，结构 {prompt_length} 个残基。"
            )
        protein.sequence = smart_sequence
        log(
            f"已构建 Smart Mask Sequence Prompt：{prompt_length} 个残基；"
            f"mask 数量 {smart_sequence.count('_')}，ProteinMPNN 保留/强制位点 {prompt_length - smart_sequence.count('_')}。"
        )
    elif args.required_start:
        protein.sequence = args.required_start + "_" * (prompt_length - len(args.required_start))
        log(
            f"已构建 Structure Prompt：{prompt_length} 个残基坐标；"
            f"序列首位固定为 {args.required_start}，其余位置交给 ESM-3 生成。"
        )
    else:
        protein.sequence = None
        log(f"已构建 Structure Prompt：{prompt_length} 个残基坐标；序列轨道已清空。")
    return protein


# ---------------------------------------------------------------------------
# 7. API 调用、结果抽取与重试
# ---------------------------------------------------------------------------
def extract_sequence(result) -> str:
    """从 ESM-3 返回对象中提取一维氨基酸序列。

    有些模型输出中可能带有特殊符号，例如：
    - "_"：mask 或占位符
    - "|"：链分隔符

    对单链 sfGFP 候选序列，我们将这些符号去掉，并检查剩余字符是否为
    20 种标准氨基酸。
    """

    sequence = getattr(result, "sequence", None)
    if not sequence:
        raise ValueError("ESM-3 返回结果中没有 sequence 字段。")

    sequence = sequence.replace("_", "").replace("|", "").upper()

    if not STANDARD_AA_PATTERN.match(sequence):
        bad_chars = "".join(sorted(set(sequence) - set("ACDEFGHIKLMNPQRSTVWY")))
        raise ValueError(f"生成序列包含非标准氨基酸字符：{bad_chars!r}")

    return sequence


def validate_candidate_sequence(sequence: str, job: GenerationJob) -> tuple[bool, str]:
    """检查生成序列是否满足题目约束。

    当前默认约束来自用户检查点：
    1. 长度必须在 220-250 aa 之间。
    2. 序列必须以蛋氨酸 M 开头。

    返回 (是否合格, 原因)。原因会进入中文日志，方便复盘为什么某条序列被丢弃。
    """

    if len(sequence) < job.min_length or len(sequence) > job.max_length:
        return False, f"长度 {len(sequence)} aa 不在 {job.min_length}-{job.max_length} aa 范围内"

    if job.required_start and not sequence.startswith(job.required_start):
        first_aa = sequence[0] if sequence else "空"
        return False, f"首位氨基酸为 {first_aa}，不是要求的 {job.required_start}"

    for index, aa in sorted(job.required_residues_0based.items()):
        if not 0 <= index < len(sequence):
            return False, f"target steering 位点 {index} 超出生成序列长度 {len(sequence)}"
        if sequence[index] != aa:
            return False, f"target steering 位点 {index} 为 {sequence[index]}，不是要求的 {aa}"

    return True, "通过"


def generate_one(client, prompt, config_cls, error_cls, job: GenerationJob) -> str:
    """生成单条候选序列，并在失败时自动重试。

    为什么要重试？
    - 网络请求可能超时
    - API 服务可能短暂繁忙
    - 大模型生成接口偶尔会返回临时错误

    这里采用“指数退避 + 随机抖动”：
    第一次失败等约 retry_sleep 秒，第二次失败等约 2*retry_sleep 秒。
    加一点随机数可以避免多人同时请求时一起重试。
    """

    last_error: Exception | None = None
    last_reject_reason = "尚未生成序列"

    for filter_attempt in range(1, job.max_filter_attempts + 1):
        for api_attempt in range(1, job.max_retries + 1):
            try:
                log(
                    f"正在请求第 {job.index} 条合格序列"
                    f"（筛选尝试 {filter_attempt}/{job.max_filter_attempts}，"
                    f"API 尝试 {api_attempt}/{job.max_retries}，temperature={job.temperature}）..."
                )

                # 每次请求都 copy 一份 prompt，避免 SDK 在 generate 内部原地修改对象。
                # 这点对循环生成很重要：如果 SDK 把 mask 原地替换成生成序列，
                # 下一轮就不再是同一个 Structure/Sequence Prompt 了。
                prompt_copy = prompt.copy()

                sequence_prompt = getattr(prompt_copy, "sequence", None)
                unmasked_sequence = sequence_prompt.replace("_", "") if sequence_prompt else ""
                # 只有首位 M 时，仍把它视作“近似纯结构逆折叠”的辅助过滤条件；
                # Smart Mask 模式会保留大量非 mask 字母，此时才真正需要让 ESM-3
                # 同时条件化结构和序列提示。
                has_sequence_constraints = len(unmasked_sequence) > 1

                # GenerationConfig 是 ESM SDK 的生成参数对象。
                # track="sequence" 表示只生成序列轨道。
                # 如果存在非 mask 的序列提示位点，就同时条件化结构和序列；
                # 否则回到纯结构 inverse folding / design 场景。
                result = client.generate(
                    prompt_copy,
                    config_cls(
                        track="sequence",
                        num_steps=job.num_steps,
                        temperature=job.temperature,
                        top_p=1.0,
                        condition_on_coordinates_only=not has_sequence_constraints,
                    ),
                )

                # 某些 SDK 版本会以 ESMProteinError 对象返回 API 错误。
                # 这里将其转成 Python 异常，交给统一重试逻辑处理。
                if isinstance(result, error_cls):
                    raise RuntimeError(f"ESM API 错误 {result.error_code}: {result.error_msg}")

                sequence = extract_sequence(result)
                passed, reason = validate_candidate_sequence(sequence, job)
                if passed:
                    log(f"第 {job.index} 条序列通过题目检查，长度 {len(sequence)} aa，首位 {sequence[0]}。")
                    return sequence

                # 生成成功但不满足题目硬约束时，不算 API 故障；
                # 直接进入下一轮 filter_attempt，重新采样一条候选。
                last_reject_reason = reason
                log(f"丢弃第 {job.index} 条候选的本次生成结果：{reason}。")
                break

            except Exception as exc:  # 网络/API/结果解析失败都进入统一容错流程。
                last_error = exc

                # 如果只是本次 API 请求失败，则按指数退避重试。
                if api_attempt >= job.max_retries:
                    last_reject_reason = f"API 连续失败：{exc}"
                    log(f"第 {job.index} 条候选本轮 API 请求失败次数已达上限：{exc}。")
                    break

                sleep_s = job.retry_sleep * (2 ** (api_attempt - 1)) + random.uniform(0, 1)
                log(f"第 {job.index} 条序列 API 调用失败：{exc}；{sleep_s:.1f} 秒后重试。")
                time.sleep(sleep_s)

    raise RuntimeError(
        f"第 {job.index} 条合格序列在 {job.max_filter_attempts} 次筛选尝试后仍未获得；"
        f"最后原因：{last_reject_reason}；最后异常：{last_error}"
    )


# ---------------------------------------------------------------------------
# 8. FASTA 输出
# ---------------------------------------------------------------------------
def fasta_records(
    sequences: Iterable[str],
    model: str,
    temperature: float,
    source_pdb: Path,
    extra_header_fields: Mapping[str, object] | None = None,
) -> str:
    """把候选序列转换成规范 FASTA 文本。

    FASTA 格式要求：
    - 每条序列以 > 开头的 header 行起始
    - 后续行为氨基酸序列

    这里每 80 个字符换行一次，便于阅读，也兼容多数生物信息学工具。
    """

    lines: list[str] = []
    extra_header_text = ""
    if extra_header_fields:
        fields: list[str] = []
        for key, value in extra_header_fields.items():
            if isinstance(value, dict):
                continue
            if isinstance(value, bool):
                value_text = str(value).lower()
            else:
                value_text = str(value)
            value_text = re.sub(r"\s+", "_", value_text)
            fields.append(f"{key}={value_text}")
        if fields:
            extra_header_text = " " + " ".join(fields)

    for idx, sequence in enumerate(sequences, start=1):
        header = (
            f">sfGFP_ESM3_candidate_{idx:03d} "
            f"model={model} temperature={temperature} source={source_pdb.name}"
            f"{extra_header_text}"
        )
        lines.append(header)
        lines.extend(sequence[i : i + 80] for i in range(0, len(sequence), 80))

    return "\n".join(lines) + "\n"


def write_fasta(path: Path, records: str, append: bool) -> None:
    """写入 FASTA 文件。

    append=False：覆盖旧文件，适合一次完整生成实验。
    append=True：追加到旧文件末尾，适合分批跑 API。
    """

    mode = "a" if append else "w"

    with path.open(mode, encoding="utf-8", newline="\n") as handle:
        if append and path.exists() and path.stat().st_size > 0:
            handle.write("\n")
        handle.write(records)


# ---------------------------------------------------------------------------
# 9. 主流程
# ---------------------------------------------------------------------------
def main() -> int:
    """脚本主入口。

    主流程顺序：
    1. 解析命令行参数
    2. 检查 PDB / 输出目录等输入
    3. 读取 API Key
    4. 导入 esm SDK
    5. 连接 ESM-3 Forge API
    6. 构建 Structure Prompt
    7. 循环生成候选序列
    8. 保存 FASTA
    """

    args = parse_args()
    script_dir = Path(__file__).resolve().parent

    validate_inputs(args)
    token = load_api_key(script_dir)
    esm_module, ESMProteinError, GenerationConfig = import_esm_sdk()

    log("正在连接 ESM-3 服务器...")
    client = build_client(esm_module, args.model, token)
    log(f"已初始化 Forge 客户端：{args.model}")

    prompt = load_structure_prompt(args)
    target_steering_metadata = getattr(args, "target_steering_metadata", {})
    required_residues_0based = target_steering_metadata.get("target_steering_required_residues_0based", {})
    target_header_fields = {
        key: target_steering_metadata.get(key, "")
        for key in (
            "target_steering_enabled",
            "target_steering_profile",
            "target_steering_mode",
            "target_steering_pairs_238",
            "target_steering_pairs_0based",
        )
    }

    sequences: list[str] = []

    # 逐条请求，而不是一次性并发请求。
    # 这样更容易控制 API 限流、重试和日志输出；也便于比赛中观察每条序列状态。
    # 如果之后要批量扩大搜索规模，可以在外层任务调度器里并行启动多个脚本实例，
    # 而不是把单个脚本内部改成无上限并发。
    for idx in range(1, args.num_candidates + 1):
        job = GenerationJob(
            index=idx,
            temperature=args.temperature,
            num_steps=args.num_steps,
            max_retries=args.max_retries,
            retry_sleep=args.retry_sleep,
            min_length=args.min_length,
            max_length=args.max_length,
            required_start=args.required_start,
            max_filter_attempts=args.max_filter_attempts,
            required_residues_0based=dict(required_residues_0based),
        )
        sequence = generate_one(client, prompt, GenerationConfig, ESMProteinError, job)
        sequences.append(sequence)

    records = fasta_records(
        sequences,
        args.model,
        args.temperature,
        args.pdb,
        extra_header_fields=target_header_fields,
    )
    write_fasta(args.output, records, append=args.append)

    log(f"成功生成 {len(sequences)} 条 de novo 序列。")
    log(f"FASTA 文件已保存：{args.output}")

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        # Ctrl+C 中断时返回 130，这是命令行工具的常见约定。
        log("用户中断执行。")
        raise SystemExit(130)
