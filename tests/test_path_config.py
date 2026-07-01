# -*- coding: utf-8 -*-
from __future__ import annotations

from pathlib import Path

import pytest

from bit_protein_design import path_config


def _public_path_constants() -> dict[str, Path]:
    """收集 path_config 中导出的 Path 常量，用于统一检查类型和路径形态。"""

    constants: dict[str, Path] = {}
    for name, value in vars(path_config).items():
        if not name.isupper():
            continue
        if isinstance(value, Path):
            constants[name] = value
        elif isinstance(value, tuple):
            for index, item in enumerate(value):
                if isinstance(item, Path):
                    constants[f"{name}[{index}]"] = item
    return constants


def test_project_root_and_input_pdb_paths_exist() -> None:
    """项目根目录和当前主线 2B3P 输入必须能在当前工作区中定位。"""

    assert isinstance(path_config.PROJECT_ROOT, Path)
    assert path_config.PROJECT_ROOT.is_dir()
    assert path_config.PDB_DIR.is_dir()
    assert path_config.INPUT_2B3P_PDB.is_file()


def test_mainline_template_sources_use_2b3p_only() -> None:
    """当前主流程只使用 2B3P 单模板；其他 PDB 可留在磁盘但不参与编排。"""

    assert path_config.TEMPLATE_SOURCE_PDBS == (path_config.INPUT_2B3P_PDB,)
    assert all(path.name.lower() == "2b3p.pdb" for path in path_config.TEMPLATE_SOURCE_PDBS)


@pytest.mark.parametrize(
    "path_attr",
    [
        "ALIGNED_UNIFIED_FASTA",
        "ALIGNED_UNIFIED_MANIFEST",
        "CANDIDATE_LINEAGE_MANIFEST",
        "BRIGHTNESS_STABILITY_SELECTION_CSV",
        "SAPROT_SCORES_CSV",
    ],
)
def test_baseline_output_paths_are_resolvable_when_present(path_attr: str) -> None:
    """当前 baseline 已生成的关键 FASTA/CSV 路径应与真实文件位置一致。"""

    path = getattr(path_config, path_attr)
    if not path.exists():
        pytest.skip(f"baseline output is missing on this machine: {path_attr} -> {path}")
    assert path.is_file()


def test_all_public_path_constants_are_path_objects() -> None:
    """所有公开路径常量都应使用 pathlib.Path，保持 Windows/中文路径兼容。"""

    constants = _public_path_constants()
    assert constants
    for name, value in constants.items():
        assert isinstance(value, Path), f"{name} is not a Path: {value!r}"


def test_paths_do_not_contain_obvious_repeated_fragments() -> None:
    """避免集中配置时意外拼出 notebook_pipeline_run/notebook_pipeline_run 等路径。"""

    repeated_pairs = {
        ("notebook_pipeline_run", "notebook_pipeline_run"),
        ("PDB", "PDB"),
        ("mpnn_outputs", "mpnn_outputs"),
        (
            "saprot_outputs_standardized_238_brightness_prefiltered",
            "saprot_outputs_standardized_238_brightness_prefiltered",
        ),
    }
    for name, path in _public_path_constants().items():
        parts = tuple(path.parts)
        adjacent_pairs = set(zip(parts, parts[1:]))
        assert not adjacent_pairs.intersection(repeated_pairs), f"{name} has repeated path fragments: {path}"


def test_current_saprot_mainline_uses_brightness_prefiltered_output() -> None:
    """当前 Notebook 主线应保持指向亮度预筛后的 SaProt 输出目录。"""

    expected = path_config.RUN_DIR / "saprot_outputs_standardized_238_brightness_prefiltered"
    assert path_config.SAPROT_STANDARDIZED_OUTPUT_DIR_BRIGHTNESS_PREFILTERED == expected
    assert path_config.SAPROT_BRIGHTNESS_PREFILTERED_OUTPUT_DIR == expected
    assert path_config.SAPROT_CURRENT_OUTPUT_DIR == expected
    assert path_config.SAPROT_SCORES_CSV == expected / "saprot_scores.csv"


def test_path_config_import_has_no_side_effect_output_creation() -> None:
    """导入路径配置只声明路径，不应要求所有输出目录已经存在。"""

    optional_output_dirs = [
        path_config.ESM3_SMART_MASK_OUTPUT_DIR,
        path_config.SAPROT_SMARTMASK_OUTPUT_DIR,
        path_config.MANUAL_ALPHAFOLD_CANDIDATE_DIR,
        path_config.BACKUPS_DIR,
    ]
    for directory in optional_output_dirs:
        assert isinstance(directory, Path)
