#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""整理项目文件和 notebook_pipeline_run 中的低风险散落文件。

本脚本只做文件归位、缓存清理和 Notebook 路径常量同步，不修改蛋白质设计
管线的核心算法逻辑。
"""

from __future__ import annotations

import shutil
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
RUN_DIR = PROJECT_ROOT / "notebook_pipeline_run"
RUN_INPUT_DIR = RUN_DIR / "inputs"
NOTEBOOK_PATH = PROJECT_ROOT / "multi_agent_protein_design_pipeline.ipynb"


def unique_target(path: Path) -> Path:
    """目标已存在时追加序号，避免覆盖人工保留的文件。"""

    if not path.exists():
        return path
    stem = path.stem
    suffix = path.suffix
    parent = path.parent
    for index in range(1, 1000):
        candidate = parent / f"{stem}.{index}{suffix}"
        if not candidate.exists():
            return candidate
    raise RuntimeError(f"无法为 {path} 生成唯一目标路径")


def move_file(source: Path, target: Path, actions: list[str]) -> None:
    if not source.is_file():
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    final_target = unique_target(target)
    shutil.move(str(source), str(final_target))
    actions.append(f"MOVE {source.relative_to(PROJECT_ROOT)} -> {final_target.relative_to(PROJECT_ROOT)}")


def remove_tree(path: Path, actions: list[str]) -> None:
    if path.is_dir():
        shutil.rmtree(path)
        actions.append(f"REMOVE_DIR {path.relative_to(PROJECT_ROOT)}")


def remove_file(path: Path, actions: list[str]) -> None:
    if path.is_file():
        path.unlink()
        actions.append(f"REMOVE_FILE {path.relative_to(PROJECT_ROOT)}")


def update_notebook_paths(actions: list[str]) -> None:
    """把主 Notebook 的运行 PDB 复制位置同步到 notebook_pipeline_run/inputs。"""

    old_text = '''    "# 准备独立运行目录，避免覆盖项目根目录中的历史输出。\\n",
    "RUN_DIR.mkdir(parents=True, exist_ok=True)\\n",
    "\\n",
    "RUN_PDBS = []\\n",
    "for src in TEMPLATE_SOURCE_PDBS:\\n",
    "    dst = RUN_DIR / src.name\\n",
    "    shutil.copy2(src, dst)\\n",
    "    RUN_PDBS.append(dst)\\n",
    "    assert_file(dst, f\\"本次运行使用的模板 PDB：{src.name}\\")\\n",
    "\\n",
    "PDB_PATH = RUN_DIR / \\"2b3p.pdb\\"\\n",
    "\\n",
    "print(f\\"RUN_DIR = {RUN_DIR}\\")\\n",
    "assert_file(PDB_PATH, \\"后续 ESM-3 / SaProt / AlphaFold Server 手动验证主结构 PDB\\")\\n"'''
    new_text = '''    "# 准备独立运行目录，避免覆盖项目根目录中的历史输出。\\n",
    "RUN_DIR.mkdir(parents=True, exist_ok=True)\\n",
    "pc.RUN_INPUT_DIR.mkdir(parents=True, exist_ok=True)\\n",
    "\\n",
    "RUN_PDBS = []\\n",
    "for src in TEMPLATE_SOURCE_PDBS:\\n",
    "    dst = pc.RUN_INPUT_DIR / src.name\\n",
    "    shutil.copy2(src, dst)\\n",
    "    RUN_PDBS.append(dst)\\n",
    "    assert_file(dst, f\\"本次运行使用的模板 PDB：{src.name}\\")\\n",
    "\\n",
    "PDB_PATH = pc.RUN_2B3P_PDB\\n",
    "\\n",
    "print(f\\"RUN_DIR = {RUN_DIR}\\")\\n",
    "print(f\\"RUN_INPUT_DIR = {pc.RUN_INPUT_DIR}\\")\\n",
    "assert_file(PDB_PATH, \\"后续 ESM-3 / SaProt / AlphaFold Server 手动验证主结构 PDB\\")\\n"'''
    text = NOTEBOOK_PATH.read_text(encoding="utf-8")
    if new_text in text:
        return
    if old_text not in text:
        raise RuntimeError("未找到需要更新的 Notebook PDB 准备 cell，已停止以避免误改。")
    NOTEBOOK_PATH.write_text(text.replace(old_text, new_text, 1), encoding="utf-8")
    actions.append("UPDATE multi_agent_protein_design_pipeline.ipynb PDB input cell")


def remove_duplicate_root_api_key(actions: list[str]) -> None:
    """包内已有同名密钥且内容一致时，删除项目根目录的重复副本。"""

    root_key = PROJECT_ROOT / "ESM3-API Key.txt"
    package_key = PROJECT_ROOT / "ESM3_sfgfp_generation_package" / "ESM3-API Key.txt"
    if not root_key.is_file() or not package_key.is_file():
        return
    if root_key.read_text(encoding="utf-8") == package_key.read_text(encoding="utf-8"):
        remove_file(root_key, actions)


def main() -> int:
    actions: list[str] = []

    update_notebook_paths(actions)

    for filename in ("2b3p.pdb",):
        move_file(RUN_DIR / filename, RUN_INPUT_DIR / filename, actions)

    notebook_backup_dir = PROJECT_ROOT / "backups" / "notebook_backups"
    for source in sorted(PROJECT_ROOT.glob("multi_agent_protein_design_pipeline.ipynb.bak_*")):
        move_file(source, notebook_backup_dir / source.name, actions)

    remove_duplicate_root_api_key(actions)

    for cache_dir in [
        PROJECT_ROOT / ".pytest_cache",
        PROJECT_ROOT / "__pycache__",
        PROJECT_ROOT / "brightness_first_library_tools" / "__pycache__",
        PROJECT_ROOT / "brightness_first_library_tools" / "tests" / "__pycache__",
        PROJECT_ROOT / "ESM3_sfgfp_generation_package" / "__pycache__",
        PROJECT_ROOT / "ProteinMPNN-main" / "__pycache__",
        PROJECT_ROOT / "SaProt_critic_agent" / "__pycache__",
        PROJECT_ROOT / "tests" / "__pycache__",
    ]:
        remove_tree(cache_dir, actions)

    report_path = PROJECT_ROOT / "backups" / "file_organization_report.txt"
    report_path.write_text("\n".join(actions) + "\n", encoding="utf-8")
    print("\n".join(actions))
    print(f"REPORT {report_path.relative_to(PROJECT_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
