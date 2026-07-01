#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sfGFP / 2B3P 的 ProteinMPNN 本地调用脚手架。

阅读提示：
本脚本不是在“训练”一个新模型，而是在本地调用已经训练好的 ProteinMPNN 模型。
它的核心作用是把我们的生物物理约束整理成 ProteinMPNN 能读懂的输入文件，
然后自动执行官方的 protein_mpnn_run.py。

本脚本完成四件事：
1. 用 Biopython 读取 2B3P 结构，并按 PDB 文件中的实际 A 链编号识别发色团邻域。
2. 将 PDB 实际残基编号转换为 ProteinMPNN 官方要求的链内 1-based 位置编号。
3. 生成两个配置文件：fixed_positions.jsonl 和 bias_AA.jsonl。
4. 调用官方 ProteinMPNN 脚本，生成 10 条候选 sfGFP 设计序列。
"""

from __future__ import annotations

import argparse

# json：用于写 ProteinMPNN 需要的 jsonl 配置文件。
import json

# subprocess：用于从当前 Python 脚本里调用官方 protein_mpnn_run.py。
import subprocess

# sys：用于拿到当前 Python 解释器路径，保证调用 ProteinMPNN 时使用同一个环境。
import sys

# pathlib.Path：比字符串路径更稳，尤其是在 Windows 中文路径下更不容易出错。
from pathlib import Path

# Iterable：仅用于类型标注，帮助读代码的人理解参数是一个可迭代列表。
from typing import Iterable

# Biopython 是解析 PDB 结构文件的核心依赖。
# PDBParser 负责读取 PDB 文件，is_aa 用来判断一个 residue 是否为氨基酸残基。
try:
    from Bio.PDB import PDBParser
    from Bio.PDB.Polypeptide import is_aa
except ImportError as exc:
    # 如果 Biopython 没安装，提前给出清晰报错，避免后面出现难懂的 import 错误。
    raise SystemExit(
        "Biopython is required. Install it in the ProteinMPNN environment with:\n"
        "  pip install biopython"
    ) from exc


# =============================================================================
# 1. 路径基准
# =============================================================================
# 这个脚本被放在：
#   mpnn_outputs/scripts/run_mpnn_sfgfp.py
#
# 项目根目录在脚本目录的上两级：
#   mpnn_outputs/scripts/../..
#
# 为什么要这样写？
# 如果在 VSCode 里从不同工作目录运行脚本，普通相对路径可能会失效。
# 用 __file__ 反推出项目根目录，可以让脚本无论从哪里启动都能找到 PDB、ProteinMPNN 和输出目录。
SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent.parent


def project_path(relative_path: str | Path) -> Path:
    """将项目内相对路径解析为绝对路径。

    示例：
        project_path("2b3p.pdb")
    会得到：
        D:/.../2026Protein Design/2b3p.pdb

    这样后续代码不用担心当前命令行所在目录是什么。
    """
    return PROJECT_ROOT / Path(relative_path)


# =============================================================================
# 2. 配置区
# =============================================================================
# 常用可调参数都集中在这里。
# 如果换 PDB、换链、换输出目录、换固定半径，优先改这里，不需要深入函数内部。

# 输入结构文件。这里写的是相对项目根目录的路径。
# 默认使用 PDB 目录中的 2B3P；命令行 --pdb 仍可覆盖。
PDB_FILE = "PDB/2b3p.pdb"

# ProteinMPNN 的总输出目录。
# 我们把 configs、docs、scripts、seqs 都放在 mpnn_outputs 下，保持项目根目录干净。
OUT_FOLDER = "mpnn_outputs"

# 目标设计链。sfGFP 在 2B3P 中使用 A 链。
TARGET_CHAIN = "A"

# sfGFP 发色团来自第 65、66、67 位残基。
# 注意：这是生物学上的发色团来源位点，不代表 PDB 中一定有三个普通 ATOM 残基。
CHROMOPHORE_RESIDUES = [65, 66, 67]

# 发色团保护半径，单位为 Å。
# 所有距离发色团任一原子 5 Å 以内的残基都会被固定，不允许 ProteinMPNN 改序列。
DISTANCE_THRESHOLD_A = 5.0

# ProteinMPNN 官方入口脚本。
# 它来自解压后的 ProteinMPNN-main.zip。
MPNN_SCRIPT = "ProteinMPNN-main/protein_mpnn_run.py"

# ProteinMPNN 模型权重目录。
# Windows 下官方脚本自动推导权重路径时可能出错，所以这里显式传入权重目录。
MPNN_MODEL_WEIGHTS = "ProteinMPNN-main/vanilla_model_weights"

# 固定位置配置文件。
# ProteinMPNN 官方参数叫 fixed_positions_jsonl，因此文件扩展名也使用 .jsonl。
FIXED_POSITIONS_JSONL = "mpnn_outputs/configs/fixed_positions.jsonl"

# 氨基酸偏置配置文件。
# 这个文件告诉 ProteinMPNN 在采样时提高或降低某些氨基酸的倾向。
BIAS_AA_JSONL = "mpnn_outputs/configs/bias_AA.jsonl"

# 全局氨基酸采样偏置。
# D/E 是带负电氨基酸，通常有利于提升表面亲水性，降低高温聚集风险。
# M 容易氧化，C 可能形成非预期二硫键，因此轻微惩罚。
# 这里的数值会加到 ProteinMPNN 的采样 logits 上，不是直接百分比。
DEFAULT_ACIDIC_BIAS = 0.5
DEFAULT_M_BIAS = -0.2
DEFAULT_C_BIAS = -0.2
AA_BIAS = {
    "D": DEFAULT_ACIDIC_BIAS,
    "E": DEFAULT_ACIDIC_BIAS,
    "M": DEFAULT_M_BIAS,
    "C": DEFAULT_C_BIAS,
}

# 报告指定的发色团双壳层硬锁定位点。
# 注意：这些是 PDB 文件中的实际残基编号，不是 ProteinMPNN 链内编号。
MANDATORY_FIXED_PDB_RESSEQ = [
    42, 44, 46,
    60, 61, 62, 63, 64, 65, 66, 67, 68, 69,
    92, 94, 96,
    112, 121,
    145, 146, 147, 148, 150,
    165, 167, 183,
    203, 205, 220, 222,
]


def build_aa_bias(acidic_bias: float = DEFAULT_ACIDIC_BIAS) -> dict[str, float]:
    """构建 ProteinMPNN 全局氨基酸偏置，允许主管线降低 D/E 酸化强度。"""

    parsed = float(acidic_bias)
    if parsed < 0:
        raise ValueError("acidic_bias must be non-negative")
    return {
        "D": parsed,
        "E": parsed,
        "M": DEFAULT_M_BIAS,
        "C": DEFAULT_C_BIAS,
    }


# =============================================================================
# 3. 小工具函数
# =============================================================================
# 这些函数本身很短，但可以让主逻辑更容易读。

def _residue_sort_key(residue) -> tuple[int, str, str]:
    """给 Biopython residue 提供稳定排序键。

    Biopython 中 residue.id 通常长这样：
        (" ", 66, " ")
    三个字段分别表示：
        hetflag：普通 ATOM 残基通常是空格，HETATM 残基可能是 H_CRO。
        resseq：PDB 文件中的实际残基编号，例如 66。
        icode：插入码，绝大多数情况下为空格。

    这里把它整理成一个 tuple，用于 sorted(...) 排序。
    """
    hetflag, resseq, icode = residue.id
    return (int(resseq), str(icode).strip(), str(hetflag).strip())


def _fixed_record_sort_key(record: tuple[int, str, int]) -> tuple[int, str]:
    """固定位置记录的排序键。

    fixed_records 中每条记录格式是：
        (PDB 实际编号, 用于打印的标签, ProteinMPNN 位置)

    排序时优先使用 PDB 实际编号，这样终端输出最符合结构生物学直觉。
    """
    pdb_resseq, label, _mpnn_position = record
    return (pdb_resseq, label)


def _residue_label(residue) -> str:
    """把 residue 转成易读的 PDB 残基标签。

    常见情况：
        residue.id = (" ", 66, " ")
        返回 "66"

    如果 PDB 有插入码，例如 66A，则返回 "66A"。
    """
    _hetflag, resseq, icode = residue.id
    suffix = str(icode).strip()
    return f"{resseq}{suffix}" if suffix else str(resseq)


def _iter_atoms(residues: Iterable) -> list:
    """展开一组残基中的所有原子。

    为什么需要这个函数？
    发色团保护不是只看 CA 原子，而是看发色团所有原子和周围残基所有原子的最近距离。
    因此需要把 residue 里面的 atom 全部拿出来，做原子级距离搜索。
    """
    return [atom for residue in residues for atom in residue.get_atoms()]


def _proteinmpnn_position(residue, first_atom_resseq: int) -> int:
    """将 PDB 实际残基编号转换为 ProteinMPNN 链内 1-based 位置。

    关键背景：
    ProteinMPNN 的 fixed_positions_jsonl 不接受 PDB 原始 residue id。
    它要求的是“该残基在被解析链中的第几个位置”，并且从 1 开始计数。

    对 2B3P 链 A 来说，第一个有坐标的普通残基是 SER A 2。
    因此：
        PDB 2  -> MPNN 1
        PDB 66 -> MPNN 65

    通用公式：
        MPNN_position = PDB_resseq - first_atom_resseq + 1
    """
    return int(residue.id[1]) - first_atom_resseq + 1


# =============================================================================
# 4. 核心函数：计算固定位置
# =============================================================================

def compute_fixed_positions(
    pdb_path: str | Path,
    chain_id: str,
    chromophore_residues: Iterable[int],
    threshold_a: float,
    release_active_site_resseq: Iterable[int] | None = None,
) -> tuple[list[int], list[str], list[str], list[str], dict[str, object]]:
    """计算 ProteinMPNN 固定位置，并返回用于人工核对的信息。

    返回值一共有五项：
        fixed_positions：
            写入 fixed_positions.jsonl 的 ProteinMPNN 链内位置。

        fixed_pdb_labels：
            终端打印用的 PDB 实际编号，方便人检查。

        mapping_labels：
            终端打印用的映射关系，例如 "PDB 66 -> MPNN 65"。

        notes：
            关于 2B3P 发色团 CRO 表示方式的提示信息。

        diagnostics：
            first_atom_resseq、last_atom_resseq 和 CRO records 等日志信息。
    """
    # Path(...) 可以接受字符串或 Path 对象。这里统一转成 Path，后续判断文件是否存在更方便。
    pdb_path = Path(pdb_path)

    # 先检查 PDB 文件是否存在，避免后面 Biopython 抛出更难理解的错误。
    if not pdb_path.is_file():
        raise FileNotFoundError(
            f"PDB file not found: {pdb_path}\n"
            f"Expected the sfGFP structure at: {project_path(PDB_FILE)}"
        )

    # QUIET=True 表示忽略 PDB 中一些非致命格式警告，让终端输出更干净。
    parser = PDBParser(QUIET=True)

    # get_structure 的第一个参数只是结构名字，第二个参数才是 PDB 文件路径。
    structure = parser.get_structure("sfGFP", str(pdb_path))

    # PDB 可以有多个 model，但 X-ray 晶体结构通常只有一个。
    # next(structure.get_models()) 取第一个 model。
    model = next(structure.get_models())

    # 确认目标链存在。若链 ID 写错，直接给出可用链列表。
    if chain_id not in model:
        available = ", ".join(chain.id for chain in model.get_chains())
        raise ValueError(f"Chain {chain_id!r} not found. Available chains: {available}")

    # 取出目标链 A。
    chain = model[chain_id]

    # chain.get_residues() 会返回普通氨基酸、HETATM 发色团、水、金属离子等所有 residue。
    residues = list(chain.get_residues())

    # ProteinMPNN 官方 parser 只读取 ATOM 记录。
    # residue.id[0] == " " 通常表示普通 ATOM 残基。
    atom_residues = [residue for residue in residues if residue.id[0] == " "]

    # 进一步筛选“ProteinMPNN 真正可以设计的蛋白残基”。
    # 条件 1：is_aa(..., standard=False) 表示它像氨基酸，包括一些非标准氨基酸。
    # 条件 2：必须有 N、CA、C、O 四个主链原子，因为 ProteinMPNN 需要主链几何。
    protein_residues = [
        residue
        for residue in atom_residues
        if is_aa(residue, standard=False) and {"N", "CA", "C", "O"}.issubset(residue.child_dict)
    ]

    # 如果连一个可设计蛋白残基都没有，说明 PDB 或链 ID 有问题。
    if not protein_residues:
        raise ValueError(f"No amino-acid residues found in chain {chain_id!r}.")

    # 记录链中普通 ATOM 残基的最小和最大 PDB 编号。
    # 对 2B3P 链 A，first_atom_resseq 是 2。
    first_atom_resseq = min(int(residue.id[1]) for residue in atom_residues)
    last_atom_resseq = max(int(residue.id[1]) for residue in atom_residues)

    # 把发色团来源位点列表转成 set，方便去重和 membership 判断。
    chromophore_residue_set = {int(resseq) for resseq in chromophore_residues}

    # 从 PDB 中收集发色团相关 residue。
    #
    # 2B3P 的特殊点：
    #   发色团不是三个普通残基 THR65/TYR66/GLY67。
    #   它主要以 HETATM CRO A 66 的形式出现。
    #
    # 所以这里允许两类 residue 被当作发色团参考：
    #   1. 普通 ATOM residue.id[0] == " "
    #   2. residue 名字是 CRO 的 HETATM
    chromophore = [
        residue
        for residue in residues
        if int(residue.id[1]) in chromophore_residue_set
        and (residue.id[0] == " " or residue.get_resname().strip() == "CRO")
    ]

    # 用于日志：实际在 PDB 中观察到了哪些发色团相关 residue。
    observed_chromophore_labels = [_residue_label(residue) for residue in sorted(chromophore, key=_residue_sort_key)]

    # 用于日志：PDB 中所有 CRO 记录，方便核对发色团表示方式。
    cro_records = [
        f"{residue.get_resname().strip()} {chain_id} {_residue_label(residue)} "
        f"hetflag={residue.id[0].strip() or 'ATOM'}"
        for residue in sorted(residues, key=_residue_sort_key)
        if residue.get_resname().strip() == "CRO"
    ]

    # 用于日志：哪些理论发色团来源位点没有独立 residue 记录。
    # 对 2B3P，65 和 67 通常会显示为 missing，因为它们被环化进 CRO A 66。
    missing = sorted(chromophore_residue_set - {int(residue.id[1]) for residue in chromophore})

    # 展开发色团相关 residue 中所有原子。
    # 后续 5 Å 搜索就是拿这些原子作为中心。
    chromophore_atoms = _iter_atoms(chromophore)

    # 如果没有任何发色团原子，就不能继续做距离搜索。
    if not chromophore_atoms:
        raise ValueError(
            "No atoms found for chromophore residues. "
            f"Tried PDB residue IDs: {sorted(chromophore_residue_set)}"
        )

    # fixed_records 用字典保存固定残基。
    #
    # key：
    #   PDB 实际编号，例如 66。
    #
    # value：
    #   (PDB 实际编号, 打印标签, ProteinMPNN 位置)
    #
    # 用字典的好处：
    #   如果同一个残基既被 5 Å 邻域命中，又属于发色团来源位点，只会保留一条记录。
    fixed_records: dict[int, tuple[int, str, int]] = {}

    # 使用平方距离判断是否在 5 Å 内。
    # 这样避免每次都开平方，计算更直接。
    threshold_sq = threshold_a * threshold_a

    # 对每一个可设计蛋白残基做检查。
    for residue in protein_residues:
        # 一个 residue 有多个原子。只要其中任意原子靠近发色团，就固定整个 residue。
        for atom in residue.get_atoms():
            # Biopython 的 Atom 对象相减会返回两个原子的欧氏距离。
            # 这里再平方后与 threshold_sq 比较。
            if any((atom - chrom_atom) ** 2 <= threshold_sq for chrom_atom in chromophore_atoms):
                pdb_resseq = int(residue.id[1])

                # 将该 PDB 残基编号转换成 ProteinMPNN 链内编号。
                fixed_records[pdb_resseq] = (
                    pdb_resseq,
                    _residue_label(residue),
                    _proteinmpnn_position(residue, first_atom_resseq),
                )

                # 当前 residue 已经确定要固定，不需要继续检查它的其他原子。
                break

    # 发色团来源位点 65/66/67 必须强制固定。
    #
    # 重要：
    # 2B3P 中 65 和 67 没有独立坐标 residue，但它们对应的序列位置不能被设计改变。
    # 所以即使没有原子坐标，也把它们对应的 ProteinMPNN 位置写入 fixed_positions.jsonl。
    for resseq in chromophore_residue_set:
        # 只固定落在链编号范围内的位置，防止用户误填了不存在的 residue id。
        if first_atom_resseq <= resseq <= last_atom_resseq:
            fixed_records[resseq] = (
                resseq,
                f"{resseq} (chromophore actual chain number)",
                resseq - first_atom_resseq + 1,
            )

    # 报告指定的发色团双壳层硬锁定位点也必须固定。
    # 这里继续使用通用偏移公式，保证 2B3P 与 5JZL_aligned 的编号都正确。
    for resseq in MANDATORY_FIXED_PDB_RESSEQ:
        if first_atom_resseq <= resseq <= last_atom_resseq:
            fixed_records[resseq] = (
                resseq,
                f"{resseq} (mandatory active-site shell)",
                resseq - first_atom_resseq + 1,
            )

    # release 在距离锁定和 mandatory shell 之后执行，确保 145/148 这类亮度探索位点能真正放开；
    # 但发色团来源 65/66/67 始终不可释放，避免破坏 TYG 核心。
    requested_release_resseq = {int(resseq) for resseq in (release_active_site_resseq or [])}
    protected_release_resseq = requested_release_resseq & chromophore_residue_set
    effective_release_resseq = requested_release_resseq - protected_release_resseq
    released_active_site_resseq: list[int] = []
    for resseq in sorted(effective_release_resseq):
        if resseq in fixed_records:
            fixed_records.pop(resseq)
            released_active_site_resseq.append(resseq)

    # 按 PDB 实际编号排序，保证输出稳定，也方便人工检查。
    sorted_fixed_records = sorted(fixed_records.values(), key=_fixed_record_sort_key)

    # fixed_positions 是真正写给 ProteinMPNN 的列表。
    fixed_positions = [record[2] for record in sorted_fixed_records]

    # fixed_pdb_labels 是给人看的 PDB 编号列表。
    fixed_pdb_labels = [record[1] for record in sorted_fixed_records]

    # mapping_labels 明确展示 PDB 编号和 MPNN 编号的对应关系。
    mapping_labels = [f"PDB {record[0]} -> MPNN {record[2]}" for record in sorted_fixed_records]

    # notes 用于解释 2B3P 的 CRO 表示，避免误以为 65/67 “丢了”。
    notes = []
    if observed_chromophore_labels:
        notes.append(f"Observed chromophore residue records: {', '.join(observed_chromophore_labels)}")
    if missing:
        notes.append(
            "PDB has no separate atom record for chromophore component residue(s): "
            f"{missing}; the chromophore is represented as a CRO record when present."
        )

    diagnostics = {
        "first_atom_resseq": first_atom_resseq,
        "last_atom_resseq": last_atom_resseq,
        "cro_records": cro_records,
        "chromophore_lock_radius_a": float(threshold_a),
        "requested_release_active_site_resseq": sorted(requested_release_resseq),
        "released_active_site_resseq": released_active_site_resseq,
        "protected_release_resseq": sorted(protected_release_resseq),
        "final_fixed_position_count": len(fixed_positions),
    }

    return fixed_positions, fixed_pdb_labels, mapping_labels, notes, diagnostics


# =============================================================================
# 5. 写 JSONL 配置文件
# =============================================================================

def write_jsonl(path: str | Path, payload: dict) -> Path:
    """写出 ProteinMPNN 官方 JSONL 格式。

    JSONL 的意思是 JSON Lines，每一行是一个完整 JSON。
    ProteinMPNN 的 fixed_positions_jsonl 和 bias_AA_jsonl 都按这个格式读取。

    本任务中每个文件只有一行 JSON。
    """
    output_path = Path(path)

    # 确保父目录存在，例如 mpnn_outputs/configs。
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # sort_keys=True 让输出 JSON 的 key 顺序稳定，方便版本比较和人工检查。
    # 末尾加 "\n" 是 JSONL 的常见格式习惯。
    output_path.write_text(json.dumps(payload, sort_keys=True) + "\n", encoding="utf-8")

    return output_path


# =============================================================================
# 6. 拼接 ProteinMPNN 命令
# =============================================================================

def build_mpnn_command(
    pdb_path: Path,
    out_folder: Path,
    fixed_positions_path: Path,
    bias_aa_path: Path,
    target_chain: str,
    num_seq_per_target: int,
    sampling_temp: float,
    seed: int,
    batch_size: int,
) -> list[str]:
    """拼接官方 ProteinMPNN 命令。

    返回 list[str] 而不是一整条字符串，是为了让 subprocess.run 更安全地处理路径。
    特别是本项目路径中包含中文和空格，list 形式更稳。
    """
    return [
        # 使用当前运行脚本的 Python 解释器，确保 torch、Biopython 等依赖来自同一环境。
        sys.executable,

        # 官方 ProteinMPNN 入口脚本。
        project_path(MPNN_SCRIPT).as_posix(),

        # 显式指定模型权重目录，规避 Windows 下官方脚本路径推导问题。
        "--path_to_model_weights",
        project_path(MPNN_MODEL_WEIGHTS).as_posix(),

        # 单个 PDB 输入。
        "--pdb_path",
        pdb_path.as_posix(),

        # 只设计 A 链。
        "--pdb_path_chains",
        target_chain,

        # ProteinMPNN 输出目录。
        "--out_folder",
        out_folder.as_posix(),

        # 固定位置文件。注意官方参数名是 fixed_positions_jsonl，不是 fixed_positions_json。
        "--fixed_positions_jsonl",
        fixed_positions_path.as_posix(),

        # 氨基酸全局偏置文件。注意官方参数名是 bias_AA_jsonl。
        "--bias_AA_jsonl",
        bias_aa_path.as_posix(),

        # 每个目标结构生成 10 条序列。
        "--num_seq_per_target",
        str(num_seq_per_target),

        # 采样温度。0.2 偏保守，适合先做稳定性导向设计。
        "--sampling_temp",
        str(sampling_temp),

        # 固定随机种子，方便复现实验。
        "--seed",
        str(seed),

        # batch_size=1 对 CPU 或小显存环境更稳。
        "--batch_size",
        str(batch_size),
    ]


# =============================================================================
# 7. 主流程
# =============================================================================

def positive_int(value: str) -> int:
    """argparse 类型检查：正整数。"""

    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return parsed


def positive_float(value: str) -> float:
    """argparse 类型检查：正浮点数。"""

    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be a positive number")
    return parsed


def nonnegative_float(value: str) -> float:
    parsed = float(value)
    if parsed < 0:
        raise argparse.ArgumentTypeError("must be a non-negative number")
    return parsed


def parse_resseq_csv(value: str | None) -> set[int]:
    if value is None:
        return set()
    tokens = str(value).replace(";", ",").replace(" ", ",").split(",")
    parsed: set[int] = set()
    for token in tokens:
        token = token.strip()
        if not token:
            continue
        try:
            parsed.add(int(token))
        except ValueError as exc:
            raise argparse.ArgumentTypeError(f"invalid residue number: {token!r}") from exc
    return parsed


def parse_args() -> argparse.Namespace:
    """解析命令行参数；默认值保持原有脚本行为不变。

    这些参数主要服务两种场景：
    - 手工运行：直接使用项目默认路径和 2B3P 模板；
    - 自动测试/批处理：用命令行覆盖 PDB、输出目录和生成条数，避免污染正式结果。
    """

    parser = argparse.ArgumentParser(
        description="Run the local sfGFP ProteinMPNN generation step.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--pdb", type=Path, default=project_path(PDB_FILE), help="input PDB path")
    parser.add_argument("--out-folder", type=Path, default=project_path(OUT_FOLDER), help="ProteinMPNN output folder")
    parser.add_argument(
        "--fixed-positions-jsonl",
        type=Path,
        default=project_path(FIXED_POSITIONS_JSONL),
        help="output fixed_positions.jsonl path",
    )
    parser.add_argument(
        "--bias-aa-jsonl",
        type=Path,
        default=project_path(BIAS_AA_JSONL),
        help="output bias_AA.jsonl path",
    )
    parser.add_argument("--target-chain", default=TARGET_CHAIN, help="PDB chain to design")
    parser.add_argument(
        "--num_seq_per_target",
        "--num-seq-per-target",
        dest="num_seq_per_target",
        type=positive_int,
        default=10,
        help="number of ProteinMPNN sequences to generate per target",
    )
    parser.add_argument("--sampling-temp", type=positive_float, default=0.2, help="ProteinMPNN sampling temperature")
    parser.add_argument(
        "--chromophore-lock-radius-a",
        type=positive_float,
        default=DISTANCE_THRESHOLD_A,
        help="distance cutoff in Angstrom for chromophore-neighborhood fixed positions",
    )
    parser.add_argument(
        "--release-active-site-resseq",
        type=parse_resseq_csv,
        default=set(),
        help="comma-separated PDB residue numbers to release after active-site locking; chromophore 65-67 stay fixed",
    )
    parser.add_argument(
        "--acidic-bias",
        type=nonnegative_float,
        default=DEFAULT_ACIDIC_BIAS,
        help="ProteinMPNN global sampling bias for D/E",
    )
    parser.add_argument("--seed", type=int, default=42, help="random seed")
    parser.add_argument("--batch-size", type=positive_int, default=1, help="ProteinMPNN batch size")
    return parser.parse_args()


def main() -> None:
    """脚本主入口。

    执行顺序：
    1. 解析所有路径。
    2. 计算固定位置并写 fixed_positions.jsonl。
    3. 写 bias_AA.jsonl。
    4. 检查 ProteinMPNN 脚本和权重是否存在。
    5. 调用 ProteinMPNN 并打印结果。
    """

    args = parse_args()

    # 路径可由命令行覆盖，便于 pytest 在 tmp_path 中隔离执行。
    # 这里不把这些路径写死在全局常量里，是为了让同一套脚本既能用于正式运行，
    # 也能被端到端测试安全复用。
    pdb_path = args.pdb
    out_folder = args.out_folder
    fixed_positions_jsonl = args.fixed_positions_jsonl
    bias_aa_jsonl = args.bias_aa_jsonl
    mpnn_script = project_path(MPNN_SCRIPT)
    mpnn_model_weights = project_path(MPNN_MODEL_WEIGHTS)

    # 确保输出目录存在。
    out_folder.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # 第一步：计算发色团邻域固定位置
    # -------------------------------------------------------------------------
    print("[1/4] Computing sfGFP chromophore neighborhood...")
    print(f"      Input PDB path: {pdb_path}")
    print(f"      Chain: {args.target_chain}")

    fixed_positions, fixed_pdb_labels, fixed_mapping_labels, fixed_notes, fixed_diagnostics = compute_fixed_positions(
        pdb_path=pdb_path,
        chain_id=args.target_chain,
        chromophore_residues=CHROMOPHORE_RESIDUES,
        threshold_a=args.chromophore_lock_radius_a,
        release_active_site_resseq=args.release_active_site_resseq,
    )

    # ProteinMPNN 的 fixed_positions_jsonl 外层 key 必须是结构名字。
    # 对 2b3p.pdb 来说，pdb_path.stem 是 "2b3p"。
    protein_name = pdb_path.stem

    # ProteinMPNN 期望的格式示例：
    #   {"2b3p": {"A": [41, 43, 45, ...]}}
    fixed_payload = {protein_name: {args.target_chain: fixed_positions}}

    # 写出固定位置 JSONL。
    fixed_path = write_jsonl(fixed_positions_jsonl, fixed_payload)

    # 下面这些 print 是给人看的核对信息。
    # 它们不会影响 ProteinMPNN，只是帮助确认固定范围是否符合预期。
    print(f"      first_atom_resseq: {fixed_diagnostics['first_atom_resseq']}")
    print(f"      last_atom_resseq: {fixed_diagnostics['last_atom_resseq']}")
    print(f"      chromophore_lock_radius_a: {fixed_diagnostics['chromophore_lock_radius_a']}")
    print(f"      requested_release_active_site_resseq: {fixed_diagnostics['requested_release_active_site_resseq']}")
    print(f"      released_active_site_resseq: {fixed_diagnostics['released_active_site_resseq']}")
    print(f"      protected_release_resseq: {fixed_diagnostics['protected_release_resseq']}")
    print(f"      final_fixed_position_count: {fixed_diagnostics['final_fixed_position_count']}")
    cro_records = fixed_diagnostics["cro_records"]
    cro_record_text = ", ".join(cro_records) if cro_records else "(none)"
    print(f"      CRO records: {cro_record_text}")
    print(f"      PDB residues fixed in chain {args.target_chain}: {', '.join(fixed_pdb_labels)}")
    print(f"      Actual PDB numbering map: {', '.join(fixed_mapping_labels)}")
    for note in fixed_notes:
        print(f"      Note: {note}")
    print(f"      ProteinMPNN positions fixed: {fixed_positions}")
    print(f"      Wrote fixed positions: {fixed_path}")

    # -------------------------------------------------------------------------
    # 第二步：生成氨基酸采样偏置
    # -------------------------------------------------------------------------
    print("[2/4] Building amino-acid bias for aggregation resistance...")
    aa_bias = build_aa_bias(args.acidic_bias)

    # 写出 bias_AA.jsonl。
    bias_path = write_jsonl(bias_aa_jsonl, aa_bias)

    # 同时在终端打印 JSON 字符串，方便直接看到 D/E/M/C 的偏置。
    bias_json_string = json.dumps(aa_bias, sort_keys=True)
    print(f"      Bias JSON string: {bias_json_string}")
    print(f"      bias_AA.jsonl content: {bias_path.read_text(encoding='utf-8').strip()}")
    print(f"      Wrote amino-acid bias: {bias_path}")

    # -------------------------------------------------------------------------
    # 第三步：运行前检查
    # -------------------------------------------------------------------------
    # 如果 ProteinMPNN 没解压或路径不对，这里会提前报错。
    if not mpnn_script.is_file():
        raise FileNotFoundError(
            f"ProteinMPNN entry script not found: {mpnn_script}\n"
            "Extract ProteinMPNN-main.zip fully, or update MPNN_SCRIPT in this script."
        )

    # 如果模型权重缺失，ProteinMPNN 会在 torch.load 时失败。
    # 提前检查能让错误信息更清楚。
    if not mpnn_model_weights.is_dir():
        raise FileNotFoundError(
            f"ProteinMPNN model weight folder not found: {mpnn_model_weights}\n"
            "Extract ProteinMPNN-main.zip fully, or update MPNN_MODEL_WEIGHTS in this script."
        )

    # -------------------------------------------------------------------------
    # 第四步：调用官方 ProteinMPNN
    # -------------------------------------------------------------------------
    print("[3/4] Launching ProteinMPNN...")

    # 生成最终命令。
    command = build_mpnn_command(
        pdb_path=pdb_path,
        out_folder=out_folder,
        fixed_positions_path=fixed_path,
        bias_aa_path=bias_path,
        target_chain=args.target_chain,
        num_seq_per_target=args.num_seq_per_target,
        sampling_temp=args.sampling_temp,
        seed=args.seed,
        batch_size=args.batch_size,
    )

    # 打印命令，便于调试和复现。
    # 如果需要手动运行 ProteinMPNN，可以参考这里打印出的命令。
    print("      " + " ".join(command))

    try:
        # check=True：如果 ProteinMPNN 返回非 0 状态码，会抛出 CalledProcessError。
        # text=True：stdout/stderr 按文本处理，而不是 bytes。
        # capture_output=True：捕获官方脚本输出，成功或失败后统一打印。
        completed = subprocess.run(command, check=True, text=True, capture_output=True)
    except subprocess.CalledProcessError as exc:
        # 失败时打印 stdout 和 stderr。
        # 很多 ProteinMPNN/torch 错误只在 stderr 里，必须保留下来。
        print("[ERROR] ProteinMPNN failed.", file=sys.stderr)
        if exc.stdout:
            print("\n[stdout]\n" + exc.stdout, file=sys.stderr)
        if exc.stderr:
            print("\n[stderr]\n" + exc.stderr, file=sys.stderr)
        raise SystemExit(exc.returncode) from exc

    # 成功运行到这里，说明 ProteinMPNN 已生成序列。
    print("[4/4] ProteinMPNN completed successfully.")

    # 打印官方脚本的 stdout/stderr，方便查看生成了多少序列、用了哪个模型等信息。
    if completed.stdout:
        print("\n[stdout]\n" + completed.stdout)
    if completed.stderr:
        print("\n[stderr]\n" + completed.stderr)

    print(f"Outputs are in: {out_folder}")


# Python 文件被直接运行时，__name__ 会等于 "__main__"。
# 这是一种标准写法，表示只有直接运行该脚本时才执行 main()。
# 如果未来别的脚本 import 这里的函数，不会自动启动 ProteinMPNN。
if __name__ == "__main__":
    main()
