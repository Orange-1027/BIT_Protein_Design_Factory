# -*- coding: utf-8 -*-
from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Any, Mapping

import numpy as np


GLOBAL_HOTSPOTS_238 = {73, 158, 175}
SECONDARY_HOTSPOTS_238 = {128, 232}
BLOCKED_PRIOR_POSITIONS_238 = {65, 66, 67, 163, 206}

# 与 mpnn_outputs/scripts/run_mpnn_sfgfp.py 中的 MANDATORY_FIXED_PDB_RESSEQ 保持一致。
# 这些位点属于发色团双壳层硬锁定区域，即使不是亮度 prior 的 blocked 位点，
# Smart Mask 也不应主动改写。
MANDATORY_FIXED_PDB_RESSEQ_238 = {
    42,
    44,
    46,
    60,
    61,
    62,
    63,
    64,
    65,
    66,
    67,
    68,
    69,
    92,
    94,
    96,
    112,
    121,
    145,
    146,
    147,
    148,
    150,
    165,
    167,
    183,
    203,
    205,
    220,
    222,
}

SAFETY_CRITICAL_POSITIONS_238 = BLOCKED_PRIOR_POSITIONS_238 | MANDATORY_FIXED_PDB_RESSEQ_238
_PROJECTED_2B3P_REMOVED_POSITIONS_238 = (65, 66, 67)

# target steering 用已验证的亮度 motif 直接引导 ESM sequence prompt；
# 65-67 是发色团来源三联体，只允许保持 TYG，不允许任何 profile 主动改写。
TARGET_STEERING_BLOCKED_POSITIONS_238 = {65, 66, 67}
TARGET_STEERING_PROFILES_238: dict[str, dict[int, str]] = {
    "balanced_v2": {73: "Q", 128: "S"},
    "high_brightness_probe": {39: "Y", 73: "Q", 128: "S", 158: "Q"},
    "f145y_balanced": {73: "Q", 128: "S", 145: "Y", 158: "R"},
    "stability_guard": {73: "K", 128: "S", 158: "R"},
}
DEFAULT_TARGET_STEERING_PROFILE = "balanced_v2"


def _warn(message: str) -> None:
    print(f"[WARN] brightness_mutation_prior: {message}")


def _normalise_hint(template_hint: str | None) -> str:
    return (template_hint or "").strip().lower()


def _looks_like_2b3p(hint: str) -> bool:
    return "2b3p" in hint


def _looks_like_projected_2b3p_prompt(seed_len: int, hint: str) -> bool:
    return seed_len == 228 or (_looks_like_2b3p(hint) and any(token in hint for token in ("project", "prompt", "visible")))


def standard_238_position_to_seed_index(
    pos_238: int,
    seed_len: int,
    template_hint: str | None = None,
) -> int | None:
    """把官方 238 aa 坐标系位点映射到当前 Smart Mask seed 的 0-based index。

    已知模板坐标：
    - 238 aa 标准序列：idx = pos_238 - 1；
    - 2B3P / 231 aa MPNN seed：PDB A 链可见普通残基约对应官方 2-232 位；
    - 2B3P / 228 aa ESM-3 可见 prompt：在 231 aa seed 基础上移除了 65-67；
    - 234 aa 旧 aligned seed：约对应官方 1-234 位。

    无法判断的 seed 长度只为安全关键位点返回最可能 index；普通热点返回 None，
    避免在坐标系不可靠时盲目提高 mask 权重。
    """

    try:
        pos = int(pos_238)
        length = int(seed_len)
    except (TypeError, ValueError):
        _warn(f"invalid mapping input: pos_238={pos_238!r}, seed_len={seed_len!r}")
        return None

    if pos < 1 or length < 1:
        return None

    hint = _normalise_hint(template_hint)

    if length == 238:
        index = pos - 1
        return index if 0 <= index < length else None

    if _looks_like_projected_2b3p_prompt(length, hint):
        if pos in _PROJECTED_2B3P_REMOVED_POSITIONS_238:
            return None
        if not 2 <= pos <= 232:
            return None
        removed_before = sum(1 for removed in _PROJECTED_2B3P_REMOVED_POSITIONS_238 if removed < pos)
        index = (pos - 2) - removed_before
        return index if 0 <= index < length else None

    if _looks_like_2b3p(hint) or length == 231:
        if not 2 <= pos <= 232:
            return None
        index = pos - 2
        return index if 0 <= index < length else None

    if length == 234:
        if not 1 <= pos <= 234:
            return None
        index = pos - 1
        return index if 0 <= index < length else None

    _warn(
        "unknown seed coordinate system; "
        f"pos_238={pos}, seed_len={length}, template_hint={template_hint!r}"
    )
    if pos not in SAFETY_CRITICAL_POSITIONS_238:
        return None

    # 对保护位点宁可保守多锁一点：优先按 238/旧 aligned seed 一一映射，其次尝试 2B3P 偏移。
    for index in (pos - 1, pos - 2):
        if 0 <= index < length:
            return index
    return None


def resolve_target_steering_profile(
    profile: str | Mapping[int, str] | None = DEFAULT_TARGET_STEERING_PROFILE,
) -> tuple[str, dict[int, str]]:
    if isinstance(profile, Mapping):
        resolved: dict[int, str] = {}
        for pos_238, aa in profile.items():
            aa_string = str(aa).strip().upper()
            if len(aa_string) != 1 or aa_string not in "ACDEFGHIKLMNPQRSTVWY":
                raise ValueError(f"invalid target steering amino acid: {aa!r}")
            resolved[int(pos_238)] = aa_string
        return "custom", resolved

    profile_name = (profile or DEFAULT_TARGET_STEERING_PROFILE).strip()
    if profile_name not in TARGET_STEERING_PROFILES_238:
        available = ", ".join(sorted(TARGET_STEERING_PROFILES_238))
        raise ValueError(f"unknown target steering profile {profile_name!r}; available: {available}")
    return profile_name, dict(TARGET_STEERING_PROFILES_238[profile_name])


def format_target_steering_pairs_238(profile: str | Mapping[int, str] | None = DEFAULT_TARGET_STEERING_PROFILE) -> str:
    _profile_name, target_238 = resolve_target_steering_profile(profile)
    pairs = [
        f"{pos_238}{aa}"
        for pos_238, aa in sorted(target_238.items())
        if int(pos_238) not in TARGET_STEERING_BLOCKED_POSITIONS_238
    ]
    return ",".join(pairs)


def get_target_steering_map(
    seed_len: int,
    template_hint: str | None = None,
    profile: str | Mapping[int, str] | None = DEFAULT_TARGET_STEERING_PROFILE,
) -> dict[int, str]:
    """将 target steering profile 从 238 aa 坐标映射到当前 seed 的 0-based 下标。"""

    _profile_name, target_238 = resolve_target_steering_profile(profile)
    mapped: dict[int, str] = {}
    for pos_238, aa in sorted(target_238.items()):
        pos = int(pos_238)
        if pos in TARGET_STEERING_BLOCKED_POSITIONS_238:
            continue
        index = standard_238_position_to_seed_index(pos, seed_len, template_hint=template_hint)
        if index is not None:
            mapped[index] = aa
    return mapped


def _coerce_position_values(raw_value: Any) -> set[int]:
    positions: set[int] = set()
    if raw_value is None:
        return positions

    if isinstance(raw_value, dict):
        for value in raw_value.values():
            positions.update(_coerce_position_values(value))
        return positions

    if isinstance(raw_value, str):
        tokens = raw_value.replace(",", " ").split()
        for token in tokens:
            try:
                positions.add(int(token))
            except ValueError:
                continue
        return positions

    if isinstance(raw_value, (list, tuple, set)):
        for item in raw_value:
            try:
                positions.add(int(item))
            except (TypeError, ValueError):
                continue
        return positions

    try:
        positions.add(int(raw_value))
    except (TypeError, ValueError):
        pass
    return positions


def _iter_jsonl_records(path: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            try:
                payload = json.loads(line)
            except json.JSONDecodeError as exc:
                _warn(f"skip invalid JSONL line {line_number} in {path}: {exc}")
                continue
            if isinstance(payload, dict):
                records.append(payload)
            else:
                _warn(f"skip non-dict JSONL line {line_number} in {path}")
    return records


def load_fixed_positions_jsonl(
    fixed_positions_jsonl: str | Path,
    protein_name_hint: str | None = None,
    chain_id: str = "A",
) -> set[int]:
    """
    读取 ProteinMPNN fixed_positions.jsonl。
    返回 ProteinMPNN 链内 1-based 固定位点集合。
    如果读取失败，返回空集合并打印 warning，不要中断 pipeline。
    """

    path = Path(fixed_positions_jsonl)
    if not path.is_file():
        _warn(f"fixed_positions_jsonl not found: {path}")
        return set()

    try:
        records = _iter_jsonl_records(path)
    except OSError as exc:
        _warn(f"failed to read fixed_positions_jsonl {path}: {exc}")
        return set()

    if not records:
        _warn(f"fixed_positions_jsonl has no usable records: {path}")
        return set()

    target_hint = (protein_name_hint or "").strip().lower()
    target_chain = (chain_id or "A").strip()
    fixed_positions: set[int] = set()

    for record in records:
        candidate_items = record.items()
        if target_hint:
            candidate_items = [
                (name, value)
                for name, value in record.items()
                if str(name).strip().lower() == target_hint
            ]
            if not candidate_items:
                continue

        for _protein_name, protein_payload in candidate_items:
            if isinstance(protein_payload, dict):
                if target_chain in protein_payload:
                    fixed_positions.update(_coerce_position_values(protein_payload[target_chain]))
                else:
                    # 若链名缺失，保守地合并所有链；ProteinMPNN 单链输入通常只有 A 链。
                    fixed_positions.update(_coerce_position_values(protein_payload))
            else:
                fixed_positions.update(_coerce_position_values(protein_payload))

    if not fixed_positions:
        _warn(
            "no fixed positions found in "
            f"{path} for protein_name_hint={protein_name_hint!r}, chain_id={chain_id!r}"
        )
    return fixed_positions


def fixed_mpnn_positions_to_seed_indices(
    fixed_mpnn_positions: set[int],
    seed_len: int,
) -> set[int]:
    """
    将 ProteinMPNN 链内 1-based 固定位点转换为当前 seed 的 0-based index。
    一般情况下 seed index = mpnn_position - 1。
    超出 seed_len 的自动忽略。
    """

    indices: set[int] = set()
    for position in fixed_mpnn_positions:
        try:
            index = int(position) - 1
        except (TypeError, ValueError):
            continue
        if 0 <= index < seed_len:
            indices.add(index)
    return indices


def _fixed_mpnn_positions_to_template_seed_indices(
    fixed_mpnn_positions: set[int],
    seed_len: int,
    template_hint: str | None,
) -> set[int]:
    hint = _normalise_hint(template_hint)
    if _looks_like_projected_2b3p_prompt(seed_len, hint) or _looks_like_2b3p(hint):
        indices: set[int] = set()
        for mpnn_position in fixed_mpnn_positions:
            try:
                # 2B3P 中 ProteinMPNN 位置 1 对应官方/PDB 2 位。
                pos_238 = int(mpnn_position) + 1
            except (TypeError, ValueError):
                continue
            index = standard_238_position_to_seed_index(pos_238, seed_len, template_hint)
            if index is not None:
                indices.add(index)
        return indices
    return fixed_mpnn_positions_to_seed_indices(fixed_mpnn_positions, seed_len)


def _map_positions_to_indices(
    positions_238: set[int],
    seed_len: int,
    template_hint: str | None,
    *,
    context: str,
) -> set[int]:
    indices: set[int] = set()
    for pos_238 in sorted(positions_238):
        index = standard_238_position_to_seed_index(pos_238, seed_len, template_hint)
        if index is None:
            _warn(
                f"skip {context} position {pos_238}: "
                f"cannot map to seed_len={seed_len}, template_hint={template_hint!r}"
            )
            continue
        indices.add(index)
    return indices


def build_smart_mask_position_weights(
    seed_seq: str,
    template_hint: str | None = None,
    fixed_positions_jsonl: str | Path | None = None,
    protein_name_hint: str | None = None,
    chain_id: str = "A",
    base_weight: float = 1.0,
    global_hotspot_multiplier: float = 5.0,
    secondary_hotspot_multiplier: float = 3.0,
    blocked_positions_238: set[int] | None = None,
) -> np.ndarray:
    """
    为 ESM-3 Smart Mask 构建每个 seed index 的抽样权重。

    逻辑：
    - 初始所有位置权重为 base_weight；
    - 238 坐标系中的 global hotspots 映射到 seed 后，权重乘以 5；
    - secondary hotspots 映射到 seed 后，权重乘以 3；
    - 发色团 65-67、163、206、fixed_positions.jsonl 中的位点，权重强制设为 0；
    - 如果某个位点映射失败，不报错，只跳过并打印 warning；
    - 返回长度等于 len(seed_seq) 的 numpy array。
    """

    seed_len = len(seed_seq or "")
    weights = np.full(seed_len, float(base_weight), dtype=float)
    if seed_len == 0:
        return weights

    blocked_238 = set(blocked_positions_238 or BLOCKED_PRIOR_POSITIONS_238)
    blocked_238.update(MANDATORY_FIXED_PDB_RESSEQ_238)

    for index in _map_positions_to_indices(
        GLOBAL_HOTSPOTS_238 - blocked_238,
        seed_len,
        template_hint,
        context="global hotspot",
    ):
        weights[index] *= float(global_hotspot_multiplier)

    for index in _map_positions_to_indices(
        SECONDARY_HOTSPOTS_238 - blocked_238,
        seed_len,
        template_hint,
        context="secondary hotspot",
    ):
        weights[index] *= float(secondary_hotspot_multiplier)

    blocked_indices = _map_positions_to_indices(
        blocked_238,
        seed_len,
        template_hint,
        context="blocked",
    )

    if fixed_positions_jsonl is not None:
        fixed_positions = load_fixed_positions_jsonl(
            fixed_positions_jsonl,
            protein_name_hint=protein_name_hint,
            chain_id=chain_id,
        )
        blocked_indices.update(
            _fixed_mpnn_positions_to_template_seed_indices(fixed_positions, seed_len, template_hint)
        )

    for index in blocked_indices:
        if 0 <= index < seed_len:
            weights[index] = 0.0

    return weights


def _conservative_blocked_indices(
    seed_len: int,
    template_hint: str | None,
    fixed_positions_jsonl: str | Path | None,
    protein_name_hint: str | None,
    chain_id: str,
    blocked_indices: set[int] | None,
) -> set[int]:
    blocked = set(blocked_indices or set())
    blocked.update(
        _map_positions_to_indices(
            SAFETY_CRITICAL_POSITIONS_238,
            seed_len,
            template_hint,
            context="fallback blocked",
        )
    )
    if fixed_positions_jsonl is not None:
        fixed_positions = load_fixed_positions_jsonl(
            fixed_positions_jsonl,
            protein_name_hint=protein_name_hint,
            chain_id=chain_id,
        )
        blocked.update(_fixed_mpnn_positions_to_template_seed_indices(fixed_positions, seed_len, template_hint))
    return {index for index in blocked if 0 <= index < seed_len}


def _random_fallback_indices(
    seed_len: int,
    mask_num: int,
    rng_seed: int | None,
    *,
    allowed_indices: set[int] | None,
    blocked_indices: set[int],
) -> list[int]:
    if seed_len <= 0 or mask_num <= 0:
        return []

    allowed = set(range(seed_len)) if allowed_indices is None else {int(index) for index in allowed_indices}
    allowed = {index for index in allowed if 0 <= index < seed_len and index not in blocked_indices}
    if not allowed:
        return []

    count = min(mask_num, len(allowed))
    rng = random.Random(rng_seed)
    return sorted(rng.sample(sorted(allowed), count))


def choose_weighted_mask_indices(
    seed_seq: str,
    mask_ratio: float,
    rng_seed: int | None = None,
    template_hint: str | None = None,
    fixed_positions_jsonl: str | Path | None = None,
    protein_name_hint: str | None = None,
    chain_id: str = "A",
    min_masks: int = 1,
    max_masks: int | None = None,
    global_hotspot_multiplier: float = 5.0,
    secondary_hotspot_multiplier: float = 3.0,
    allowed_indices: set[int] | None = None,
    blocked_indices: set[int] | None = None,
) -> list[int]:
    """
    根据 brightness prior 权重选择 mask 位点。

    要求：
    - mask_num = round(len(seed_seq) * mask_ratio)，至少 min_masks；
    - 如果 max_masks 不为 None，则不能超过 max_masks；
    - 只能从权重 > 0 的位置中选择；
    - 如果可选位点数量小于 mask_num，则自动缩小 mask_num；
    - 如果权重全为 0 或发生异常，则 fallback 到普通随机采样；
    - 返回 0-based index list，排序后返回，方便日志和复现。
    """

    seed_len = len(seed_seq or "")
    if seed_len == 0:
        return []

    try:
        ratio = float(mask_ratio)
    except (TypeError, ValueError):
        _warn(f"invalid mask_ratio={mask_ratio!r}; fallback to 0.0")
        ratio = 0.0
    ratio = min(max(ratio, 0.0), 1.0)

    mask_num = int(round(seed_len * ratio))
    mask_num = max(int(min_masks), mask_num)
    if max_masks is not None:
        mask_num = min(mask_num, int(max_masks))
    if mask_num <= 0:
        return []

    conservative_blocked = _conservative_blocked_indices(
        seed_len,
        template_hint,
        fixed_positions_jsonl,
        protein_name_hint,
        chain_id,
        blocked_indices,
    )

    try:
        weights = build_smart_mask_position_weights(
            seed_seq=seed_seq,
            template_hint=template_hint,
            fixed_positions_jsonl=fixed_positions_jsonl,
            protein_name_hint=protein_name_hint,
            chain_id=chain_id,
            global_hotspot_multiplier=global_hotspot_multiplier,
            secondary_hotspot_multiplier=secondary_hotspot_multiplier,
        )

        if len(weights) != seed_len:
            raise ValueError(f"weight length mismatch: weights={len(weights)}, seed={seed_len}")
        if not np.all(np.isfinite(weights)):
            raise ValueError("weights contain NaN or inf")

        effective_weights = np.asarray(weights, dtype=float).copy()
        effective_weights[effective_weights < 0.0] = 0.0

        if allowed_indices is not None:
            allowed: set[int] = set()
            for raw_index in allowed_indices:
                try:
                    index = int(raw_index)
                except (TypeError, ValueError):
                    continue
                if 0 <= index < seed_len:
                    allowed.add(index)
            disallowed = np.ones(seed_len, dtype=bool)
            for index in allowed:
                disallowed[index] = False
            effective_weights[disallowed] = 0.0

        for index in conservative_blocked:
            effective_weights[index] = 0.0

        selectable = np.flatnonzero(effective_weights > 0.0)
        if len(selectable) == 0:
            raise ValueError("all Smart Mask weights are zero")

        count = min(mask_num, len(selectable))
        probabilities = effective_weights[selectable] / effective_weights[selectable].sum()
        rng = np.random.RandomState(rng_seed) if rng_seed is not None else np.random
        chosen = rng.choice(selectable, size=count, replace=False, p=probabilities)
        return sorted(int(index) for index in chosen.tolist())
    except Exception as exc:
        _warn(f"weighted mask selection failed; fallback to random sampling. Error: {exc}")
        return _random_fallback_indices(
            seed_len,
            mask_num,
            rng_seed,
            allowed_indices=allowed_indices,
            blocked_indices=conservative_blocked,
        )


def apply_mask_to_sequence(
    seed_seq: str,
    mask_indices: list[int],
    mask_token: str = "_",
) -> str:
    """
    把指定 index 替换成 mask_token。
    如果现有 ESM-3 代码使用其他 mask 表示方式，请不要强行改变调用协议；
    这个函数只作为辅助，不一定必须在 notebook 中使用。
    """

    chars = list(seed_seq)
    for index in mask_indices:
        try:
            parsed_index = int(index)
        except (TypeError, ValueError):
            continue
        if 0 <= parsed_index < len(chars):
            chars[parsed_index] = mask_token
    return "".join(chars)
