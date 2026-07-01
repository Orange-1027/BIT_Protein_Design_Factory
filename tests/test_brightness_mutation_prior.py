# -*- coding: utf-8 -*-
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from bit_protein_design import brightness_mutation_prior as prior


def write_fixed_jsonl(path: Path, positions: list[int], protein_name: str = "2b3p", chain_id: str = "A") -> Path:
    path.write_text(
        json.dumps({protein_name: {chain_id: positions}}, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return path


def test_standard_238_position_to_seed_index_known_lengths() -> None:
    assert prior.standard_238_position_to_seed_index(73, 238) == 72
    assert prior.standard_238_position_to_seed_index(73, 231) == 71
    assert prior.standard_238_position_to_seed_index(73, 231, template_hint="2B3P") == 71
    assert prior.standard_238_position_to_seed_index(73, 234) == 72
    assert prior.standard_238_position_to_seed_index(73, 234, template_hint="5JZL_aligned") == 72

    assert prior.standard_238_position_to_seed_index(1, 231, template_hint="2B3P") is None
    assert prior.standard_238_position_to_seed_index(235, 234, template_hint="5JZL_aligned") is None


def test_standard_238_position_to_projected_2b3p_prompt_index() -> None:
    # run_esm3_agent.py 会把 231 aa 的 2B3P seed 移除 65-67 后投影成 228 aa prompt。
    assert prior.standard_238_position_to_seed_index(65, 228, template_hint="2b3p_projected_prompt") is None
    assert prior.standard_238_position_to_seed_index(68, 228, template_hint="2b3p_projected_prompt") == 63
    assert prior.standard_238_position_to_seed_index(73, 228, template_hint="2b3p_projected_prompt") == 68


def test_target_steering_profiles_map_known_coordinate_systems() -> None:
    """目标残基引导必须复用现有坐标转换，避免 238/231/228 坐标混用。"""

    assert prior.get_target_steering_map(238, profile="balanced_v2") == {
        72: "Q",
        127: "S",
    }
    assert prior.get_target_steering_map(231, template_hint="2b3p", profile="high_brightness_probe") == {
        37: "Y",
        71: "Q",
        126: "S",
        156: "Q",
    }
    assert prior.get_target_steering_map(
        228,
        template_hint="2b3p_projected_prompt",
        profile="f145y_balanced",
    ) == {
        68: "Q",
        123: "S",
        140: "Y",
        153: "R",
    }


def test_target_steering_never_maps_chromophore_triad() -> None:
    """即使自定义 profile 误传 65-67 位，也不能引导改写 TYG 发色团。"""

    steer = prior.get_target_steering_map(
        238,
        profile={
            65: "A",
            66: "F",
            67: "A",
            73: "Q",
            206: "K",
        },
    )

    assert 64 not in steer
    assert 65 not in steer
    assert 66 not in steer
    assert steer == {72: "Q", 205: "K"}


def test_build_smart_mask_position_weights_blocks_and_prioritizes_238(tmp_path: Path) -> None:
    fixed_jsonl = write_fixed_jsonl(tmp_path / "fixed_positions.jsonl", [10])
    seed_seq = "A" * 238

    weights = prior.build_smart_mask_position_weights(
        seed_seq,
        fixed_positions_jsonl=fixed_jsonl,
        protein_name_hint="2b3p",
        chain_id="A",
    )

    assert isinstance(weights, np.ndarray)
    assert len(weights) == len(seed_seq)

    for pos_238 in [65, 66, 67, 163, 206]:
        index = prior.standard_238_position_to_seed_index(pos_238, len(seed_seq))
        assert index is not None
        assert weights[index] == 0.0

    for pos_238 in [73, 158, 175]:
        index = prior.standard_238_position_to_seed_index(pos_238, len(seed_seq))
        assert index is not None
        assert weights[index] > weights[19]

    for pos_238 in [128, 232]:
        index = prior.standard_238_position_to_seed_index(pos_238, len(seed_seq))
        assert index is not None
        assert weights[index] > weights[19]

    assert weights[9] == 0.0


def test_build_smart_mask_position_weights_uses_2b3p_fixed_mapping_for_231(tmp_path: Path) -> None:
    fixed_jsonl = write_fixed_jsonl(tmp_path / "fixed_positions.jsonl", [64, 65, 66])
    seed_seq = "A" * 231

    weights = prior.build_smart_mask_position_weights(
        seed_seq,
        template_hint="2b3p",
        fixed_positions_jsonl=fixed_jsonl,
        protein_name_hint="2b3p",
    )

    # 2B3P ProteinMPNN position 64 对应官方 65 位，映射到 raw seed index 63。
    assert weights[63] == 0.0
    assert weights[64] == 0.0
    assert weights[65] == 0.0


def test_choose_weighted_mask_indices_respects_blocked_and_fixed_positions(tmp_path: Path) -> None:
    fixed_jsonl = write_fixed_jsonl(tmp_path / "fixed_positions.jsonl", [10, 20])
    seed_seq = "A" * 238

    chosen = prior.choose_weighted_mask_indices(
        seed_seq,
        mask_ratio=0.20,
        rng_seed=42,
        fixed_positions_jsonl=fixed_jsonl,
        protein_name_hint="2b3p",
    )

    blocked = {
        prior.standard_238_position_to_seed_index(pos_238, len(seed_seq))
        for pos_238 in prior.BLOCKED_PRIOR_POSITIONS_238
    }
    assert all(index is not None and 0 <= index < len(seed_seq) for index in chosen)
    assert not (set(chosen) & blocked)
    assert 9 not in chosen
    assert 19 not in chosen
    assert chosen == sorted(chosen)


def test_choose_weighted_mask_indices_missing_fixed_jsonl_does_not_raise(tmp_path: Path) -> None:
    chosen = prior.choose_weighted_mask_indices(
        "A" * 238,
        mask_ratio=0.05,
        rng_seed=7,
        fixed_positions_jsonl=tmp_path / "does_not_exist.jsonl",
    )

    assert chosen
    assert all(0 <= index < 238 for index in chosen)


def test_choose_weighted_mask_indices_fallback_when_weights_fail(monkeypatch) -> None:
    def boom(*args, **kwargs):
        raise RuntimeError("synthetic weight failure")

    monkeypatch.setattr(prior, "build_smart_mask_position_weights", boom)

    seed_seq = "A" * 238
    chosen = prior.choose_weighted_mask_indices(seed_seq, mask_ratio=0.05, rng_seed=11)
    blocked = {
        prior.standard_238_position_to_seed_index(pos_238, len(seed_seq))
        for pos_238 in prior.BLOCKED_PRIOR_POSITIONS_238
    }

    assert chosen
    assert chosen == sorted(chosen)
    assert all(0 <= index < len(seed_seq) for index in chosen)
    assert not (set(chosen) & blocked)


def test_apply_mask_to_sequence() -> None:
    assert prior.apply_mask_to_sequence("ABCDE", [1, 3]) == "A_C_E"
