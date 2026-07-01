#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""对亮度优先预筛 FASTA 运行 SaProt PLL 打分。"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bit_protein_design import path_config as pc  # noqa: E402
from pipelines.pipeline_smartmask import build_saprot_standardized_command  # noqa: E402


DEFAULT_LIBRARY_DIR = pc.RUN_DIR / "brightness_first_library_v2"
DEFAULT_INPUT_FASTA = DEFAULT_LIBRARY_DIR / "brightness_first_prefiltered_238aa.fa"
DEFAULT_OUTPUT_DIR = DEFAULT_LIBRARY_DIR / "saprot_outputs"
DEFAULT_COMMAND_TXT = DEFAULT_LIBRARY_DIR / "saprot_command.txt"


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def existing_pdb_default() -> Path:
    """优先使用 notebook run 目录里的 PDB，缺失时回退到项目输入 PDB。"""

    if pc.RUN_2B3P_PDB.is_file():
        return pc.RUN_2B3P_PDB
    return pc.INPUT_2B3P_PDB


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="复用主项目 SaProt 命令构建方式，对亮度优先预筛 FASTA 评分。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input-fasta", type=Path, default=DEFAULT_INPUT_FASTA, help="亮度预筛 FASTA")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="SaProt 输出目录")
    parser.add_argument("--pdb", type=Path, default=existing_pdb_default(), help="用于 3Di 的 PDB")
    parser.add_argument("--foldseek-cache", type=Path, default=pc.SAPROT_FULL238_3DI_CACHE, help="238 aa 3Di 缓存")
    parser.add_argument("--saprot-script", type=Path, default=pc.SAPROT_AGENT_SCRIPT, help="SaProt agent 脚本")
    parser.add_argument("--team-name", default=os.environ.get("TEAM_NAME", "Brightness_First_Draft"), help="提交 CSV 队伍名")
    parser.add_argument("--top-k", type=positive_int, default=200, help="SaProt competition_submission.csv 保留数量")
    parser.add_argument("--mask-batch-size", type=positive_int, default=1, help="SaProt mask batch size")
    parser.add_argument("--dtype", choices=("float16", "float32"), default="float16", help="SaProt 模型精度")
    parser.add_argument("--python-executable", default=sys.executable, help="运行 SaProt 的 Python")
    parser.add_argument("--command-txt", type=Path, default=None, help="保存实际命令的文本文件")
    parser.add_argument("--dry-run", action="store_true", help="只打印和保存命令，不实际运行 SaProt")
    return parser.parse_args()


def build_command(args: argparse.Namespace) -> list[str]:
    """构建 SaProt 命令；保持与 notebook 主线同一套参数约定。"""

    return build_saprot_standardized_command(
        python_executable=args.python_executable,
        saprot_script=args.saprot_script,
        input_fasta=args.input_fasta,
        output_dir=args.output_dir,
        pdb_path=args.pdb,
        foldseek_cache=args.foldseek_cache,
        team_name=args.team_name,
        top_k=args.top_k,
        mask_batch_size=args.mask_batch_size,
        dtype=args.dtype,
    )


def main() -> int:
    args = parse_args()
    if args.command_txt is None:
        args.command_txt = args.output_dir.parent / "saprot_command.txt"
    if not args.input_fasta.is_file():
        raise FileNotFoundError(f"找不到亮度预筛 FASTA：{args.input_fasta}")
    if not args.saprot_script.is_file():
        raise FileNotFoundError(f"找不到 SaProt agent 脚本：{args.saprot_script}")
    if not args.pdb.is_file():
        raise FileNotFoundError(f"找不到 PDB 文件：{args.pdb}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    command = build_command(args)
    command_text = " ".join(f'"{part}"' if " " in str(part) else str(part) for part in command)
    args.command_txt.parent.mkdir(parents=True, exist_ok=True)
    args.command_txt.write_text(command_text + "\n", encoding="utf-8")

    print("SaProt 命令已构建")
    print(f"命令记录 = {args.command_txt}")
    print(command_text)
    if args.dry_run:
        print("dry-run 模式：未运行 SaProt。")
        return 0

    completed = subprocess.run(command, cwd=PROJECT_ROOT, check=False)
    return int(completed.returncode)


if __name__ == "__main__":
    raise SystemExit(main())
