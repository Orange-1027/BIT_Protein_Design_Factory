#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_saprot_agent.py
===================

用途
----
本脚本是多智能体蛋白设计工作流中的 Critic Agent：
读取 ESM-3 生成的 sfGFP 候选序列，调用西湖大学开源 SaProt 650M 模型
westlake-repl/SaProt_650M_AF2，在 GPU 上计算每条候选序列的
Pseudo-Log-Likelihood, PLL，并按分数从高到低筛选前 6 条作为比赛提交序列。

重要提醒
--------
Windows 上自动编译/调用本地 Foldseek 经常失败，因此这里采用 Foldseek Web API：
脚本会自动把 2b3p.pdb 提交到 https://search.foldseek.com/api/ticket，
轮询任务状态并缓存解析出的 3Di 字符串。WT_3DI_STRING 仍保留为手动兜底。
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


# ---------------------------------------------------------------------------
# 1. 必填的野生型 3Di 结构字符串
# ---------------------------------------------------------------------------
# 可选手动兜底：如果你已经有 2b3p.pdb 的 3Di 字符串，可以直接填入这里。
# 留空时脚本会自动调用 Foldseek Web API 获取，并缓存到 saprot_outputs/foldseek_2b3p_3di.txt。
# 注意：SaProt 官方逻辑会把氨基酸大写字母与 Foldseek/3Di 小写字母交织，例如：
# AA 序列 "MEV" + 3Di 序列 "#vp" -> combined_seq "M#EvVp"
WT_3DI_STRING = ""


# ---------------------------------------------------------------------------
# 2. 默认配置
# ---------------------------------------------------------------------------
DEFAULT_MODEL = "westlake-repl/SaProt_650M_AF2"
DEFAULT_INPUT_FASTA = "esm3_candidates.fa"
DEFAULT_ESM3_DIR = "ESM3_sfgfp_generation_package"
DEFAULT_OUTPUT_DIR = "saprot_outputs"
DEFAULT_TEAM_NAME = os.environ.get("TEAM_NAME", "Your_Team_Name")
DEFAULT_TOP_K = 6
DEFAULT_MASK_BATCH_SIZE = 4
DEFAULT_PDB = "2b3p.pdb"
DEFAULT_FOLDSEEK_API = "https://search.foldseek.com/api"
DEFAULT_FOLDSEEK_MODE = "local"
DEFAULT_FOLDSEEK_API_MODE = "3diaa"
DEFAULT_FOLDSEEK_DATABASES = (
    "afdb50",
    "afdb-swissprot",
    "afdb-proteome",
    "pdb100",
    "BFVD",
    "mgnify_esm30",
    "cath50",
    "gmgcl_id",
    "bfmd",
)
DEFAULT_HF_CACHE_DIR = Path(os.environ.get("SAPROT_HF_CACHE_DIR", r"D:\hf_cache\hub"))
EXCLUSION_DIR_NAME = "\u9898\u76ee\u6750\u6599"
DEFAULT_EXCLUSION_FILE = "Exclusion_List.csv"

STANDARD_AA_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
THREE_TO_ONE_AA = {
    "ALA": "A",
    "CYS": "C",
    "ASP": "D",
    "GLU": "E",
    "PHE": "F",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LYS": "K",
    "LEU": "L",
    "MET": "M",
    "ASN": "N",
    "PRO": "P",
    "GLN": "Q",
    "ARG": "R",
    "SER": "S",
    "THR": "T",
    "VAL": "V",
    "TRP": "W",
    "TYR": "Y",
}


@dataclass(frozen=True)
class FastaRecord:
    """FASTA 中的一条候选序列。"""

    seq_id: str
    description: str
    sequence: str


@dataclass(frozen=True)
class ScoreRecord:
    """SaProt 打分后的结果。"""

    seq_id: str
    description: str
    sequence: str
    pll: float
    pll_per_residue: float
    length: int


@dataclass(frozen=True)
class ThreeDiRecord:
    """解析后的野生型 3Di 结构序列及其来源。

    sequence 是真正传给 SaProt 的结构 token 字符串；
    source 用来区分 env/cache/mini3di/foldseek_api，便于复盘某次打分到底依赖了哪份结构信息；
    chain_id 和 cache_path 只在能确定时填写，日志中会展示出来。
    """

    sequence: str
    source: str
    chain_id: str | None = None
    cache_path: Path | None = None


def log(message: str) -> None:
    """打印带时间戳的中文日志，便于长时间推理时观察进度。"""

    now = time.strftime("%H:%M:%S")
    print(f"[{now}] {message}", flush=True)


def print_foldseek_notice() -> None:
    """打印醒目的 3Di 提取提醒。"""

    banner = "=" * 78
    print(f"\n{banner}")
    print("【3Di】脚本会优先读取环境变量 WT_3DI_STRING 或本地缓存；")
    print("      默认使用本地 mini3di 从 --pdb 生成 3Di，不再默认调用 Foldseek API。")
    print("      如需 API 备用，可使用 --foldseek-mode auto；只用 API 可使用 --foldseek-mode api。")
    print(f"{banner}\n")


def positive_int(value: str) -> int:
    """argparse 类型检查：正整数。"""

    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("必须是正整数")
    return parsed


def default_exclusion_list_path(project_dir: Path) -> Path | None:
    """自动寻找题目提供的 Exclusion_List.csv。

    比赛通常要求候选序列不能与排除列表完全一致。项目里可能存在两份数据目录：
    - 题目材料/Exclusion_List.csv：原始题目包；
    - basic_tutorial/2026proteindesign_data/Exclusion_List.csv：教程拷贝。

    找到任意一份就作为默认过滤依据；找不到则返回 None，由后续逻辑跳过过滤。
    """

    candidates = [
        project_dir / EXCLUSION_DIR_NAME / DEFAULT_EXCLUSION_FILE,
        project_dir / "basic_tutorial" / "2026proteindesign_data" / DEFAULT_EXCLUSION_FILE,
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return None


def parse_args() -> argparse.Namespace:
    """解析命令行参数。"""

    script_dir = Path(__file__).resolve().parent
    project_dir = script_dir.parent
    default_input = project_dir / DEFAULT_ESM3_DIR / DEFAULT_INPUT_FASTA
    if not default_input.exists():
        default_input = script_dir / DEFAULT_INPUT_FASTA

    default_pdb = project_dir / DEFAULT_PDB
    if not default_pdb.exists():
        esm3_pdb = project_dir / DEFAULT_ESM3_DIR / DEFAULT_PDB
        default_pdb = esm3_pdb if esm3_pdb.exists() else script_dir / DEFAULT_PDB

    parser = argparse.ArgumentParser(
        description="使用 SaProt_650M_AF2 对 sfGFP 候选序列进行零样本 PLL 稳定性排序。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=default_input,
        help="输入候选序列 FASTA 文件",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=script_dir / DEFAULT_OUTPUT_DIR,
        help="输出文件夹，competition_submission.csv 会写入该目录",
    )
    parser.add_argument("--team-name", default=DEFAULT_TEAM_NAME, help="提交 CSV 中的 Team_Name")
    parser.add_argument(
        "--exclusion-list",
        type=Path,
        default=default_exclusion_list_path(project_dir),
        help="CSV with a Sequence column; matching candidates are removed before scoring/output",
    )
    parser.add_argument("--model", default=DEFAULT_MODEL, help="Hugging Face SaProt 模型名或本地模型目录")
    parser.add_argument("--top-k", type=positive_int, default=DEFAULT_TOP_K, help="输出前多少条精英序列")
    parser.add_argument(
        "--hf-cache-dir",
        type=Path,
        default=DEFAULT_HF_CACHE_DIR if DEFAULT_HF_CACHE_DIR.exists() else None,
        help="Hugging Face model cache directory; defaults to SAPROT_HF_CACHE_DIR or D:\\hf_cache\\hub when present",
    )
    parser.add_argument(
        "--local-files-only",
        action=argparse.BooleanOptionalAction,
        default=DEFAULT_HF_CACHE_DIR.exists(),
        help="Only load SaProt from local Hugging Face cache and do not attempt network downloads",
    )
    parser.add_argument(
        "--pdb",
        type=Path,
        default=default_pdb,
        help="用于自动调用 Foldseek API 提取 3Di 的 PDB/mmCIF 文件",
    )
    parser.add_argument(
        "--chain-id",
        default=None,
        help="指定从 PDB 中提取 3Di 的链 ID，例如 A；未指定时自动选择单链、A 链或残基最多的链",
    )
    parser.add_argument(
        "--foldseek-cache",
        type=Path,
        default=None,
        help="Foldseek 3Di 缓存文件；默认写到 output-dir/foldseek_2b3p_3di.txt",
    )
    parser.add_argument("--foldseek-api", default=DEFAULT_FOLDSEEK_API, help="Foldseek Web API 根地址")
    parser.add_argument(
        "--foldseek-mode",
        choices=("local", "api", "auto"),
        default=DEFAULT_FOLDSEEK_MODE,
        help="3Di 获取模式：local 只用 mini3di；api 只用 Foldseek API；auto 优先 mini3di，失败后调用 API",
    )
    parser.add_argument("--foldseek-api-mode", default=DEFAULT_FOLDSEEK_API_MODE, help="Foldseek API mode 参数")
    parser.add_argument(
        "--foldseek-timeout",
        type=positive_int,
        default=900,
        help="等待 Foldseek Web API 完成的最长秒数",
    )
    parser.add_argument(
        "--foldseek-poll-interval",
        type=positive_int,
        default=5,
        help="轮询 Foldseek ticket 状态的间隔秒数",
    )
    parser.add_argument(
        "--no-foldseek-api",
        action="store_true",
        help="禁用 Foldseek API 自动调用，只使用 WT_3DI_STRING 或缓存",
    )
    parser.add_argument(
        "--mask-batch-size",
        type=positive_int,
        default=DEFAULT_MASK_BATCH_SIZE,
        help="一次并行 mask 多少个位点；8GB 显存建议 1-4",
    )
    parser.add_argument(
        "--dtype",
        choices=("float16", "float32"),
        default="float16",
        help="模型权重加载精度；8GB 显存建议 float16",
    )
    parser.add_argument(
        "--allow-nonstandard-aa",
        action="store_true",
        help="允许包含 X/B/Z/U/O 等非标准氨基酸；默认跳过这些序列",
    )
    return parser.parse_args()


def read_fasta(path: Path) -> list[FastaRecord]:
    """读取标准 FASTA 文件，支持多行序列。"""

    if not path.exists():
        raise FileNotFoundError(f"找不到输入 FASTA 文件：{path}")

    records: list[FastaRecord] = []
    current_header: str | None = None
    current_seq_parts: list[str] = []

    with path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if current_header is not None:
                    records.append(_build_fasta_record(current_header, current_seq_parts, len(records) + 1))
                current_header = line[1:].strip()
                current_seq_parts = []
            else:
                current_seq_parts.append(line)

    if current_header is not None:
        records.append(_build_fasta_record(current_header, current_seq_parts, len(records) + 1))

    if not records:
        raise ValueError(f"FASTA 文件为空或格式不正确：{path}")
    return records


def _build_fasta_record(header: str, seq_parts: list[str], index: int) -> FastaRecord:
    """从 header 和多行序列构造 FastaRecord。"""

    sequence = "".join(seq_parts).replace(" ", "").upper()
    seq_id = header.split()[0] if header else f"candidate_{index:03d}"
    return FastaRecord(seq_id=seq_id, description=header, sequence=sequence)


def normalize_sequence(sequence: str) -> str:
    """在排除列表精确匹配前，统一序列文本格式。

    这里只去掉空白和 FASTA 中偶尔出现的连字符，不做生物学意义上的模糊匹配；
    因为 Exclusion_List 的规则通常是“完全相同序列不可提交”。
    """

    return re.sub(r"[\s\-]", "", sequence).upper()


def load_exclusion_sequences(path: Path | None) -> set[str]:
    """从官方 Exclusion_List.csv 中读取不可提交序列集合。"""

    if path is None:
        return set()
    if not path.exists():
        raise FileNotFoundError(f"Exclusion list not found: {path}")

    # utf-8-sig 兼容 Excel 另存为 CSV 时写入的 BOM。
    # DictReader 通过列名读取，避免列顺序变化影响过滤逻辑。
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "Sequence" not in reader.fieldnames:
            raise ValueError(f"Exclusion list must contain a Sequence column: {path}")
        return {
            normalized
            for row in reader
            if (normalized := normalize_sequence(row.get("Sequence") or ""))
        }


def filter_excluded_records(records: list[FastaRecord], exclusion_sequences: set[str]) -> list[FastaRecord]:
    """移除与官方排除列表完全一致的候选序列。"""

    if not exclusion_sequences:
        return records

    # 过滤前后都保留候选顺序，避免影响上游生成编号与日志对应关系。
    kept = [record for record in records if normalize_sequence(record.sequence) not in exclusion_sequences]
    removed = len(records) - len(kept)
    log(f"Exclusion_List filter: removed {removed} of {len(records)} candidate sequence(s)")
    if not kept:
        raise ValueError("All candidate sequences are present in Exclusion_List.csv")
    return kept


def read_pdb_atom_sequence(path: Path) -> str:
    """从 PDB ATOM 记录中提取第一条链的标准氨基酸序列，用于避免误把 AA 当成 3Di。"""

    if not path.exists():
        return ""

    residues: list[str] = []
    seen: set[tuple[str, str, str]] = set()
    first_chain: str | None = None

    with path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue

            atom_name = line[12:16].strip()
            if atom_name != "CA":
                continue

            chain_id = line[21].strip() or "_"
            if first_chain is None:
                first_chain = chain_id
            if chain_id != first_chain:
                continue

            res_name = line[17:20].strip().upper()
            res_seq = line[22:26].strip()
            insertion_code = line[26].strip()
            residue_key = (chain_id, res_seq, insertion_code)
            if residue_key in seen:
                continue
            seen.add(residue_key)

            aa = THREE_TO_ONE_AA.get(res_name)
            if aa:
                residues.append(aa)

    return "".join(residues)


def _chain_label(chain: object) -> str:
    """把 Biopython chain id 规范化成稳定可打印的标签。"""

    chain_id = getattr(chain, "id", "")
    return str(chain_id).strip() or "_"


def _count_standard_chain_residues(chain: object) -> int:
    """统计一条链中标准氨基酸残基数量，用于多链 PDB 的自动选择。"""

    count = 0
    for residue in chain:
        if residue.get_id()[0] != " ":
            continue
        if residue.get_resname().strip().upper() in THREE_TO_ONE_AA:
            count += 1
    return count


def _load_pdb_chains(pdb_path: Path) -> list[object]:
    """读取 PDB 第一组 model 中的所有 chain。"""

    if not pdb_path.exists():
        raise FileNotFoundError(f"PDB file not found: {pdb_path}")

    try:
        from Bio.PDB import PDBParser
    except ImportError as exc:
        raise ImportError(
            "缺少 mini3di 或 biopython。请先安装：python -m pip install mini3di biopython"
        ) from exc

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("wt", str(pdb_path))
    for model in structure:
        chains = list(model)
        if chains:
            return chains
    raise ValueError(f"PDB 中没有可用 chain：{pdb_path}")


def select_pdb_chain_for_3di(pdb_path: Path, chain_id: str | None = None) -> object:
    """为 mini3di/Foldseek 结构编码选择一条 PDB 链。

    选择策略尽量贴合 sfGFP 单链场景：
    1. 用户显式指定 --chain-id 时严格匹配；
    2. 单链 PDB 直接使用唯一链；
    3. 多链 PDB 优先选择 A 链；
    4. 如果没有 A 链，则选择标准残基最多的链。
    """

    chains = _load_pdb_chains(pdb_path)
    chain_labels = [_chain_label(chain) for chain in chains]

    if chain_id:
        requested = chain_id.strip()
        for chain in chains:
            if _chain_label(chain) == requested or getattr(chain, "id", "") == chain_id:
                return chain
        raise ValueError(
            f"指定的 chain_id 不存在：{chain_id}。PDB 中实际存在的 chain id：{', '.join(chain_labels)}"
        )

    if len(chains) == 1:
        return chains[0]

    for chain in chains:
        if _chain_label(chain) == "A":
            return chain

    return max(chains, key=_count_standard_chain_residues)


def get_mini3di_cache_path(output_dir: Path, chain_id: str) -> Path:
    """根据链 ID 生成 mini3di 缓存文件名。"""

    # 文件名中只保留安全字符，避免链 ID 中的空格或特殊字符破坏路径。
    safe_chain_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", chain_id or "_")
    return output_dir / f"wt_3di_mini3di_chain_{safe_chain_id}.txt"


def generate_3di_with_mini3di(pdb_path: str, chain_id: str | None = None) -> str:
    """用本地 mini3di 从单条 PDB 链生成野生型 3Di 字符串。"""

    try:
        import mini3di
    except ImportError as exc:
        raise ImportError(
            "缺少 mini3di 或 biopython。请先安装：python -m pip install mini3di biopython"
        ) from exc

    pdb = Path(pdb_path)
    chain = select_pdb_chain_for_3di(pdb, chain_id)

    # mini3di 的输出是 Foldseek/SaProt 兼容的结构字母序列；
    # 后续会与候选 AA 序列交织成 SaProt combined sequence。
    encoder = mini3di.Encoder()
    states = encoder.encode_chain(chain)
    seq3di = encoder.build_sequence(states)
    actual_chain_id = _chain_label(chain)
    log(f"[mini3di] PDB = {pdb}")
    log(f"[mini3di] chain = {actual_chain_id}")
    log(f"[mini3di] 3Di length = {len(seq3di)}")
    return seq3di


def warn_if_3di_length_mismatch(seq3di: str, expected_length: int) -> None:
    """当 3Di 长度与候选序列长度不一致时给出诊断日志。"""

    if len(seq3di) == expected_length:
        return

    diff = abs(len(seq3di) - expected_length)
    log(
        f"WARNING: WT 3Di 长度 = {len(seq3di)}，候选序列长度 = {expected_length}，"
        "可能是 PDB 链选择错误或 PDB 残基缺失。"
    )
    if diff > 5:
        log("WARNING: 3Di 与候选序列长度差异超过 5 个残基，建议使用 --chain-id 指定正确链。")


def log_3di_status(record: ThreeDiRecord) -> None:
    """集中打印当前使用的 3Di 来源，方便复现实验。"""

    log(f"[3Di] source = {record.source}")
    log(f"[3Di] chain = {record.chain_id or 'N/A'}")
    log(f"[3Di] length = {len(record.sequence)}")
    log(f"[3Di] cache = {record.cache_path if record.cache_path else 'N/A'}")


def read_pdb_observed_residue_numbers(path: Path, expected_length: int) -> list[int]:
    """读取 PDB 第一条链中有标准 CA 坐标的残基编号。

    2B3P 有几个对 SaProt 很关键的细节：
    - 1 号残基和 C 端部分残基在晶体结构中缺坐标；
    - 65-67 位形成 CRO 发色团，PDB 中以 HETATM/CRO 表示，而不是标准 ATOM CA；
    - Foldseek 通常只给有坐标、可识别的标准残基返回 3Di。

    因此 Foldseek 返回的 3Di 可能短于候选序列。这个函数提供“返回字符 -> 原始残基编号”
    的映射，后续可以把缺失位置补成 SaProt 的未知结构 token `#`。
    """

    if not path.exists():
        return []

    observed: list[int] = []
    seen: set[tuple[str, int, str]] = set()
    first_chain: str | None = None

    with path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue

            atom_name = line[12:16].strip()
            if atom_name != "CA":
                continue

            chain_id = line[21].strip() or "_"
            if first_chain is None:
                first_chain = chain_id
            if chain_id != first_chain:
                continue

            res_name = line[17:20].strip().upper()
            if res_name not in THREE_TO_ONE_AA:
                continue

            res_seq_text = line[22:26].strip()
            if not res_seq_text or not re.fullmatch(r"-?\d+", res_seq_text):
                continue
            res_seq = int(res_seq_text)
            if res_seq < 1 or res_seq > expected_length:
                continue

            insertion_code = line[26].strip()
            residue_key = (chain_id, res_seq, insertion_code)
            if residue_key in seen:
                continue
            seen.add(residue_key)
            observed.append(res_seq)

    return observed


def normalize_3di_string(raw_3di: str) -> str:
    """清理手工粘贴的 3Di 字符串。"""

    # 允许用户从网页复制时带入空格、换行或 FASTA 风格 header。
    cleaned_parts: list[str] = []
    for raw_line in raw_3di.splitlines():
        line = raw_line.strip()
        if not line or line.startswith(">"):
            continue
        cleaned_parts.append(re.sub(r"\s+", "", line))
    return "".join(cleaned_parts).lower()


def looks_like_pdb_text(text: str) -> bool:
    """判断用户是否误把 PDB 文件内容粘到了 WT_3DI_STRING。"""

    pdb_markers = ("HEADER", "TITLE", "ATOM", "HETATM", "SEQRES", "CONECT", "CRYST1")
    upper_text = text.upper()
    return any(marker in upper_text for marker in pdb_markers)


def normalize_or_expand_3di(
    raw_3di: str,
    pdb_path: Path,
    expected_length: int,
    source_name: str,
) -> str:
    """清理 3Di，并在必要时把 Foldseek 坐标残基 3Di 扩展到完整候选长度。"""

    if looks_like_pdb_text(raw_3di):
        raise ValueError(
            f"{source_name} 看起来是 PDB 文件内容，不是 3Di 字符串。"
            "请保留为空并让脚本自动调用 Foldseek API，或填入真正的 3Di 字符串。"
        )

    foldseek_seq = normalize_3di_string(raw_3di)
    if not foldseek_seq:
        return ""

    return expand_3di_to_expected_length(
        foldseek_seq=foldseek_seq,
        pdb_path=pdb_path,
        expected_length=expected_length,
        source_name=source_name,
    )


def expand_3di_to_expected_length(
    foldseek_seq: str,
    pdb_path: Path,
    expected_length: int,
    source_name: str,
) -> str:
    """把 Foldseek 返回的有坐标残基 3Di 扩展到候选序列长度。

    如果长度已经等于候选序列，直接返回。
    如果长度等于 PDB 中有标准 CA 坐标的残基数，则按残基编号放回原位，缺失位置填 `#`。
    """

    foldseek_seq = foldseek_seq.lower()
    if len(foldseek_seq) == expected_length:
        return foldseek_seq

    observed_numbers = read_pdb_observed_residue_numbers(pdb_path, expected_length)
    if observed_numbers and len(foldseek_seq) == len(observed_numbers):
        expanded = ["#"] * expected_length
        for token, residue_number in zip(foldseek_seq, observed_numbers):
            expanded[residue_number - 1] = token
        log(
            f"{source_name} 长度为 {len(foldseek_seq)}，已按 PDB 坐标残基编号扩展到 "
            f"{expected_length}；缺坐标位置使用 #。"
        )
        return "".join(expanded)

    warn_if_3di_length_mismatch(foldseek_seq, expected_length)
    log(
        f"{source_name} 的 3Di 长度为 {len(foldseek_seq)}，既不等于候选序列长度 "
        f"{expected_length}，也不等于 PDB 可观测标准残基数 {len(observed_numbers)}；将继续后续检查。"
    )
    return foldseek_seq


def load_or_fetch_foldseek_3di(
    args: argparse.Namespace,
    output_dir: Path,
    expected_length: int,
    reject_sequences: Iterable[str],
) -> str:
    """按优先级解析野生型 3Di：环境变量/手工值 -> 缓存 -> mini3di -> Foldseek API。

    这样设计有两个目的：
    1. 可复现：如果已经有明确的 3Di 或缓存，就不重新请求外部服务；
    2. 易运行：默认先尝试本地 mini3di，只有 auto/api 模式才需要联网调用 Foldseek。
    """

    output_dir.mkdir(parents=True, exist_ok=True)

    # 最高优先级是环境变量，便于在服务器或 notebook 中临时覆盖；
    # WT_3DI_STRING 常量则作为脚本内手工兜底。
    env_3di = os.environ.get("WT_3DI_STRING", "").strip()
    raw_manual_3di = env_3di or WT_3DI_STRING
    manual_source = "env" if env_3di else "WT_3DI_STRING"

    manual_3di = normalize_or_expand_3di(
        raw_3di=raw_manual_3di,
        pdb_path=args.pdb,
        expected_length=expected_length,
        source_name=manual_source,
    )
    if manual_3di:
        record = ThreeDiRecord(sequence=manual_3di, source="env")
        warn_if_3di_length_mismatch(record.sequence, expected_length)
        log_3di_status(record)
        return record.sequence

    # 缓存候选包含三类：
    # - 用户显式传入的 --foldseek-cache；
    # - 当前链 ID 对应的 mini3di 缓存；
    # - 旧版本脚本留下的 foldseek_2b3p_3di.txt。
    cache_candidates: list[tuple[Path, str | None]] = []
    if args.foldseek_cache:
        cache_candidates.append((args.foldseek_cache, args.chain_id))

    chain_id_for_cache: str | None = args.chain_id
    mini3di_cache_path: Path | None = None
    if args.foldseek_mode != "api":
        if args.chain_id:
            mini3di_cache_path = get_mini3di_cache_path(output_dir, args.chain_id)
        else:
            try:
                selected_chain = select_pdb_chain_for_3di(args.pdb, args.chain_id)
                chain_id_for_cache = _chain_label(selected_chain)
                mini3di_cache_path = get_mini3di_cache_path(output_dir, chain_id_for_cache)
            except Exception as exc:
                if args.foldseek_mode == "local":
                    raise
                log(f"mini3di 链选择失败，auto 模式将尝试 Foldseek API：{exc}")

    if mini3di_cache_path:
        cache_candidates.append((mini3di_cache_path, chain_id_for_cache))
    legacy_cache_path = output_dir / "foldseek_2b3p_3di.txt"
    if not args.foldseek_cache and legacy_cache_path != mini3di_cache_path:
        cache_candidates.append((legacy_cache_path, args.chain_id))

    for cache_path, cache_chain_id in cache_candidates:
        if not cache_path.exists():
            continue

        # 缓存文件也走 normalize_or_expand_3di，确保旧缓存长度较短时仍能按 PDB
        # 可观测残基编号扩展到完整候选长度。
        cached_3di = normalize_or_expand_3di(
            raw_3di=cache_path.read_text(encoding="utf-8-sig", errors="ignore"),
            pdb_path=args.pdb,
            expected_length=expected_length,
            source_name=f"3Di cache {cache_path}",
        )
        if cached_3di:
            record = ThreeDiRecord(
                sequence=cached_3di,
                source="cache",
                chain_id=cache_chain_id,
                cache_path=cache_path,
            )
            warn_if_3di_length_mismatch(record.sequence, expected_length)
            log_3di_status(record)
            return record.sequence

    if args.foldseek_mode != "api":
        try:
            # local/auto 模式优先本地生成，避免 Foldseek Web API 的网络不确定性。
            generated_3di = normalize_or_expand_3di(
                raw_3di=generate_3di_with_mini3di(str(args.pdb), args.chain_id),
                pdb_path=args.pdb,
                expected_length=expected_length,
                source_name="mini3di",
            )
            selected_chain = select_pdb_chain_for_3di(args.pdb, args.chain_id)
            actual_chain_id = _chain_label(selected_chain)
            cache_path = mini3di_cache_path or get_mini3di_cache_path(output_dir, actual_chain_id)
            cache_path.write_text(generated_3di + "\n", encoding="utf-8")
            record = ThreeDiRecord(
                sequence=generated_3di,
                source="mini3di",
                chain_id=actual_chain_id,
                cache_path=cache_path,
            )
            warn_if_3di_length_mismatch(record.sequence, expected_length)
            log_3di_status(record)
            return record.sequence
        except Exception as exc:
            if args.foldseek_mode == "auto":
                log(f"mini3di 生成 3Di 失败，auto 模式将 fallback 到 Foldseek API：{exc}")
            else:
                raise RuntimeError(f"mini3di 生成 WT 3Di 失败：{exc}") from exc

    if args.no_foldseek_api or args.foldseek_mode == "local":
        raise RuntimeError("未找到 WT_3DI_STRING 或 3Di 缓存，且当前模式不允许调用 Foldseek API。")

    if not args.pdb.exists():
        raise FileNotFoundError(f"找不到用于 Foldseek API 的结构文件：{args.pdb}")

    # API fallback 会同时缓存最终 3Di 和原始 JSON，方便以后离线复现或排查解析问题。
    api_cache_path = args.foldseek_cache or (output_dir / "foldseek_2b3p_3di.txt")
    foldseek_3di, ticket_id, raw_payload = fetch_3di_from_foldseek_api(
        pdb_path=args.pdb,
        api_root=args.foldseek_api,
        mode=args.foldseek_api_mode,
        expected_length=expected_length,
        reject_sequences=reject_sequences,
        timeout_seconds=args.foldseek_timeout,
        poll_interval=args.foldseek_poll_interval,
    )

    api_cache_path.write_text(foldseek_3di + "\n", encoding="utf-8")
    raw_json_path = output_dir / f"foldseek_ticket_{ticket_id}_raw.json"
    raw_json_path.write_text(json.dumps(raw_payload, ensure_ascii=False, indent=2), encoding="utf-8")
    log(f"Foldseek 3Di 已缓存：{api_cache_path}")
    log(f"Foldseek 原始结果已保存：{raw_json_path}")
    record = ThreeDiRecord(sequence=foldseek_3di, source="foldseek_api", cache_path=api_cache_path)
    warn_if_3di_length_mismatch(record.sequence, expected_length)
    log_3di_status(record)
    return record.sequence


def fetch_3di_from_foldseek_api(
    pdb_path: Path,
    api_root: str,
    mode: str,
    expected_length: int,
    reject_sequences: Iterable[str],
    timeout_seconds: int,
    poll_interval: int,
) -> tuple[str, str, dict]:
    """调用 search.foldseek.com API，并从返回结果中提取 query 的 3Di 字符串。

    Foldseek API 的返回结构会随模式和数据库略有差异，所以这里不假设固定 JSON 路径；
    后续通过 extract_3di_from_payload 在完整 payload 中搜索可信的 3Di 候选。
    """

    try:
        import requests
    except ImportError as exc:
        raise ImportError("缺少 requests。请先安装：pip install requests") from exc

    api_root = api_root.rstrip("/")
    ticket_url = f"{api_root}/ticket"
    databases = list(DEFAULT_FOLDSEEK_DATABASES)
    data = [("mode", mode)] + [("database[]", database) for database in databases]

    # 第一次请求只提交结构并拿 ticket id；真正结果需要轮询状态接口。
    log(f"正在提交结构到 Foldseek API：{pdb_path}")
    with pdb_path.open("rb") as handle:
        response = requests.post(ticket_url, files={"q": handle}, data=data, timeout=120)
    response.raise_for_status()
    ticket_payload = response.json()
    ticket_id = str(ticket_payload.get("id") or ticket_payload.get("ticket") or "").strip()
    if not ticket_id:
        raise RuntimeError(f"Foldseek API 未返回 ticket id：{ticket_payload}")

    log(f"Foldseek ticket id：{ticket_id}")
    status_payload = poll_foldseek_ticket(
        api_root=api_root,
        ticket_id=ticket_id,
        timeout_seconds=timeout_seconds,
        poll_interval=poll_interval,
    )

    result_payloads = fetch_foldseek_result_payloads(api_root, ticket_id)
    combined_payload = {
        "ticket": ticket_payload,
        "status": status_payload,
        "results": result_payloads,
    }

    # 3Di 合法长度通常有两种：完整候选长度，或 PDB 中实际有 CA 坐标的残基数。
    # 后者后续可以通过 expand_3di_to_expected_length 填补缺坐标位点。
    observed_numbers = read_pdb_observed_residue_numbers(pdb_path, expected_length)
    allowed_lengths = [expected_length]
    if observed_numbers:
        allowed_lengths.append(len(observed_numbers))

    foldseek_3di = extract_3di_from_payload(
        combined_payload,
        allowed_lengths=allowed_lengths,
        reject_sequences=reject_sequences,
    )
    foldseek_3di = expand_3di_to_expected_length(
        foldseek_seq=foldseek_3di,
        pdb_path=pdb_path,
        expected_length=expected_length,
        source_name="Foldseek API 返回 3Di",
    )
    log(f"已从 Foldseek API 解析 3Di 字符串，长度：{len(foldseek_3di)}")
    return foldseek_3di, ticket_id, combined_payload


def poll_foldseek_ticket(
    api_root: str,
    ticket_id: str,
    timeout_seconds: int,
    poll_interval: int,
) -> dict:
    """轮询 Foldseek ticket 状态，直到 COMPLETE/ERROR 或超时。"""

    import requests

    status_url = f"{api_root}/ticket/{ticket_id}"
    started_at = time.time()
    last_payload: dict = {}

    while True:
        response = requests.get(status_url, timeout=60)
        response.raise_for_status()
        payload = response.json()
        last_payload = payload
        status = str(payload.get("status") or payload.get("state") or "").upper()

        if status in {"COMPLETE", "COMPLETED", "DONE", "FINISHED"}:
            log("Foldseek 任务已完成。")
            return payload
        if status in {"ERROR", "FAILED", "FAILURE"}:
            raise RuntimeError(f"Foldseek 任务失败：{payload}")

        elapsed = time.time() - started_at
        if elapsed > timeout_seconds:
            raise TimeoutError(f"等待 Foldseek ticket 超时，最后状态：{last_payload}")

        log(f"Foldseek 任务状态：{status or 'UNKNOWN'}，{poll_interval} 秒后继续查询。")
        time.sleep(poll_interval)


def fetch_foldseek_result_payloads(api_root: str, ticket_id: str) -> list[object]:
    """拉取 Foldseek result；不同部署可能支持不同 result URL，因此做多端点尝试。"""

    import requests

    payloads: list[object] = []
    candidate_urls = [
        f"{api_root}/result/{ticket_id}/0",
        f"{api_root}/result/{ticket_id}",
    ]

    for url in candidate_urls:
        try:
            response = requests.get(url, timeout=120)
            if response.status_code == 404:
                continue
            response.raise_for_status()
        except requests.RequestException as exc:
            log(f"读取 Foldseek result 端点失败，继续尝试下一个：{url}；{exc}")
            continue

        content_type = response.headers.get("content-type", "")
        if "json" in content_type.lower():
            payloads.append(response.json())
        else:
            payloads.append({"url": url, "text": response.text})

    if not payloads:
        raise RuntimeError("Foldseek ticket 完成，但未能从 result 端点读取结果。")
    return payloads


def extract_3di_from_payload(payload: object, allowed_lengths: Iterable[int], reject_sequences: Iterable[str]) -> str:
    """从 Foldseek 返回 JSON/text 中尽量稳健地提取 query 3Di 字符串。"""

    allowed_length_set = {length for length in allowed_lengths if length > 0}
    reject_normalized = {sequence.strip().lower() for sequence in reject_sequences if sequence.strip()}
    preferred_keys = ("3di", "foldseek", "struc", "struct", "qseq", "query", "sequence")
    keyed_candidates: list[tuple[int, str]] = []
    loose_candidates: list[str] = []

    def visit(value: object, key_hint: str = "") -> None:
        if isinstance(value, dict):
            for key, child in value.items():
                visit(child, str(key))
            return

        if isinstance(value, list):
            for child in value:
                visit(child, key_hint)
            return

        if not isinstance(value, str):
            return

        for candidate in extract_sequence_like_strings(value):
            cleaned = normalize_3di_string(candidate.replace("-", ""))
            if len(cleaned) not in allowed_length_set:
                continue
            if cleaned in reject_normalized:
                continue
            if not re.fullmatch(r"[a-z#]+", cleaned):
                continue

            score = 1 if any(token in key_hint.lower() for token in preferred_keys) else 0
            if score:
                keyed_candidates.append((score, cleaned))
            else:
                loose_candidates.append(cleaned)

    visit(payload)

    if keyed_candidates:
        keyed_candidates.sort(key=lambda item: item[0], reverse=True)
        return keyed_candidates[0][1]
    if loose_candidates:
        return loose_candidates[0]

    raise RuntimeError(
        "无法从 Foldseek API 返回结果中自动识别 3Di 字符串。"
        "请查看 saprot_outputs/foldseek_ticket_*_raw.json，或手动填写 WT_3DI_STRING。"
    )


def extract_sequence_like_strings(text: str) -> list[str]:
    """从普通字符串、FASTA 或 JSON 文本片段里提取可能的序列。"""

    candidates: list[str] = []
    lines = [line.strip() for line in text.splitlines()]
    fasta_parts: list[str] = []

    for line in lines:
        if not line:
            continue
        if line.startswith(">"):
            if fasta_parts:
                candidates.append("".join(fasta_parts))
                fasta_parts = []
            continue
        if re.fullmatch(r"[A-Za-z#\-\s]+", line):
            fasta_parts.append(re.sub(r"\s+", "", line))

    if fasta_parts:
        candidates.append("".join(fasta_parts))

    candidates.extend(re.findall(r"[A-Za-z#-]{20,}", text))
    return candidates


def foldseek_seq_to_combined_seq(aa_seq: str, foldseek_seq: str) -> str:
    """按 SaProt 官方规范组合 AA 序列和 Foldseek/3Di 序列。

    官方 utils.foldseek_util.get_struc_seq 的核心逻辑是：
        combined_seq = "".join([a + b.lower() for a, b in zip(seq, struc_seq)])

    也就是说，每个残基由两个字符组成：氨基酸大写字母 + 3Di 小写字母。
    """

    aa_seq = aa_seq.upper()
    foldseek_seq = foldseek_seq.lower()
    if len(aa_seq) != len(foldseek_seq):
        raise ValueError(f"AA 序列长度 {len(aa_seq)} 与 3Di 长度 {len(foldseek_seq)} 不一致")
    return "".join([aa + di for aa, di in zip(aa_seq, foldseek_seq)])


def find_subsequence(haystack: list[int], needle: list[int]) -> int:
    """在 token id 序列中定位不含 special token 的主体序列起点。"""

    if not needle:
        raise ValueError("needle 为空，无法定位主体 token")
    limit = len(haystack) - len(needle) + 1
    for start in range(max(0, limit)):
        if haystack[start : start + len(needle)] == needle:
            return start
    raise ValueError("无法在 tokenizer 输出中定位 combined sequence 的主体 token")


def load_saprot_model(
    model_name: str,
    dtype: str,
    hf_cache_dir: Path | None = None,
    local_files_only: bool = False,
):
    """加载 SaProt tokenizer 和 MLM 模型，并强制放到 CUDA。

    SaProt_650M_AF2 是 masked language model，本脚本只做推理打分，不训练模型。
    dtype 默认 float16 是为了节省显存；如果遇到数值稳定性问题，可以用 --dtype float32。
    """

    try:
        import torch
        from transformers import EsmForMaskedLM, EsmTokenizer
    except ImportError as exc:
        raise ImportError(
            "缺少依赖。请先安装：pip install torch transformers tqdm"
        ) from exc

    if not torch.cuda.is_available():
        raise RuntimeError("未检测到 CUDA GPU。根据任务要求，SaProt 模型和张量必须通过 .to('cuda') 放到显卡上。")

    torch_dtype = torch.float16 if dtype == "float16" else torch.float32

    # Hugging Face 的 from_pretrained 会自动忽略值为 None 的 cache_dir；
    # local_files_only=True 适合比赛现场断网或已提前下载模型的环境。
    cache_kwargs = {
        "cache_dir": str(hf_cache_dir) if hf_cache_dir else None,
        "local_files_only": local_files_only,
    }
    if hf_cache_dir:
        log(f"SaProt Hugging Face cache: {hf_cache_dir}")
    if local_files_only:
        log("SaProt model loading is restricted to local files only.")
    log(f"正在从 Hugging Face 加载 SaProt 模型：{model_name}")
    try:
        tokenizer = EsmTokenizer.from_pretrained(model_name, **cache_kwargs)
        model = EsmForMaskedLM.from_pretrained(model_name, torch_dtype=torch_dtype, **cache_kwargs)
    except OSError as exc:
        # local-only 模式下最常见的问题是只下载了部分权重/配置文件。
        # 给出可执行的修复提示，比直接暴露 transformers 的长错误栈更友好。
        cache_hint = f" in {hf_cache_dir}" if hf_cache_dir else ""
        if local_files_only:
            raise RuntimeError(
                f"SaProt model files are incomplete or missing{cache_hint}. "
                "Finish downloading westlake-repl/SaProt_650M_AF2, or rerun with "
                "--no-local-files-only to allow Hugging Face to fetch missing files."
            ) from exc
        raise
    model.eval()
    model.to("cuda")
    log(f"模型已加载到 GPU：{torch.cuda.get_device_name(0)}，dtype={dtype}")
    return tokenizer, model, torch


def score_combined_sequence(
    combined_seq: str,
    tokenizer,
    model,
    torch_module,
    mask_batch_size: int,
) -> tuple[float, float]:
    """用 MLM 伪对数似然计算 combined sequence 的全局分数。

    PLL 的计算方式：
    1. 对第 i 个结构感知 token 进行 mask；
    2. 用 SaProt 预测该位置原始 token 的 log probability；
    3. 对所有位置累加，得到 pll；
    4. 同时返回按长度归一化的 pll_per_residue，便于不同长度序列比较。
    """

    import torch.nn.functional as F

    device = "cuda"
    body_tokens = tokenizer.tokenize(combined_seq)
    body_encoding = tokenizer(combined_seq, add_special_tokens=False, return_tensors="pt")
    full_encoding = tokenizer(combined_seq, return_tensors="pt")

    body_ids = body_encoding["input_ids"][0].tolist()
    full_ids_cpu = full_encoding["input_ids"]
    attention_mask_cpu = full_encoding["attention_mask"]

    if len(body_tokens) != len(body_ids):
        raise ValueError("tokenizer 结果异常：body_tokens 与 body_ids 数量不一致")

    body_start = find_subsequence(full_ids_cpu[0].tolist(), body_ids)
    body_positions = list(range(body_start, body_start + len(body_ids)))
    mask_token_id = tokenizer.mask_token_id
    if mask_token_id is None:
        raise ValueError("当前 tokenizer 没有 mask_token_id，无法执行 MLM PLL 打分")

    full_ids = full_ids_cpu.to(device)
    attention_mask = attention_mask_cpu.to(device)
    pll_values: list[float] = []

    # torch.no_grad() 避免构建计算图，显著节省显存。
    with torch_module.no_grad():
        for start in range(0, len(body_positions), mask_batch_size):
            batch_positions = body_positions[start : start + mask_batch_size]
            batch_size = len(batch_positions)

            # 对同一条 combined sequence 复制 batch_size 份，每一份只 mask 一个位置。
            # 这样一次前向传播可以同时评估多个位置的 log probability。
            input_ids = full_ids.repeat(batch_size, 1)
            batch_attention_mask = attention_mask.repeat(batch_size, 1)
            pos_tensor = torch_module.tensor(batch_positions, dtype=torch_module.long, device=device)

            # 先保存原始 token id 作为监督目标，再把对应位置替换成 [MASK]。
            target_ids = input_ids[torch_module.arange(batch_size, device=device), pos_tensor].clone()
            input_ids[torch_module.arange(batch_size, device=device), pos_tensor] = mask_token_id

            outputs = model(input_ids=input_ids, attention_mask=batch_attention_mask)
            masked_logits = outputs.logits[torch_module.arange(batch_size, device=device), pos_tensor, :]
            log_probs = F.log_softmax(masked_logits.float(), dim=-1)

            # 只取模型对“原始正确 token”的 log probability；所有位置求和即 PLL。
            token_log_probs = log_probs.gather(1, target_ids.unsqueeze(1)).squeeze(1)
            pll_values.extend(token_log_probs.detach().cpu().tolist())

    pll = float(sum(pll_values))
    pll_per_residue = pll / max(1, len(pll_values))
    return pll, pll_per_residue


def iter_valid_records(
    records: Iterable[FastaRecord],
    foldseek_seq: str,
    allow_nonstandard_aa: bool,
) -> Iterable[tuple[FastaRecord, str]]:
    """检查候选序列并生成 SaProt combined sequence。

    这里不直接抛出单条候选的错误，而是记录日志后跳过；
    因为批量生成时少数候选不合格不应该阻断整批评分。
    """

    for record in records:
        if not record.sequence:
            log(f"跳过空序列：{record.seq_id}")
            continue

        if not allow_nonstandard_aa and STANDARD_AA_PATTERN.fullmatch(record.sequence) is None:
            log(f"跳过含非标准氨基酸的序列：{record.seq_id}")
            continue

        try:
            combined_seq = foldseek_seq_to_combined_seq(record.sequence, foldseek_seq)
        except ValueError as exc:
            log(f"跳过长度不匹配的序列：{record.seq_id}；{exc}")
            continue

        yield record, combined_seq


def write_outputs(
    output_dir: Path,
    team_name: str,
    scored_records: list[ScoreRecord],
    top_k: int,
) -> tuple[Path, Path, Path]:
    """写出提交 CSV、完整打分 CSV 和排序 FASTA。

    三类输出各有用途：
    - competition_submission.csv：比赛最终提交；
    - saprot_scores.csv：保留全部分数，便于画图和复盘；
    - saprot_ranked_sequences.fa：给 AlphaFold/人工检查等后续工具继续使用。
    """

    output_dir.mkdir(parents=True, exist_ok=True)
    ranked = sorted(scored_records, key=lambda item: item.pll, reverse=True)
    top_records = ranked[:top_k]

    submission_path = output_dir / "competition_submission.csv"
    scores_path = output_dir / "saprot_scores.csv"
    fasta_path = output_dir / "saprot_ranked_sequences.fa"

    # 比赛提交文件：列名严格为 Team_Name, Seq_ID, Sequence。
    with submission_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=["Team_Name", "Seq_ID", "Sequence"])
        writer.writeheader()
        for record in top_records:
            writer.writerow({"Team_Name": team_name, "Seq_ID": record.seq_id, "Sequence": record.sequence})

    # 完整打分文件：用于复盘、画图和团队交流。
    with scores_path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "Rank",
                "Seq_ID",
                "PLL",
                "PLL_per_residue",
                "Length",
                "Sequence",
                "Description",
            ],
        )
        writer.writeheader()
        for rank, record in enumerate(ranked, start=1):
            writer.writerow(
                {
                    "Rank": rank,
                    "Seq_ID": record.seq_id,
                    "PLL": f"{record.pll:.6f}",
                    "PLL_per_residue": f"{record.pll_per_residue:.6f}",
                    "Length": record.length,
                    "Sequence": record.sequence,
                    "Description": record.description,
                }
            )

    with fasta_path.open("w", encoding="utf-8") as handle:
        for rank, record in enumerate(ranked, start=1):
            # FASTA header 中保留排名和分数，方便后续只看序列文件也能知道筛选依据。
            handle.write(
                f">{record.seq_id} rank={rank} pll={record.pll:.6f} "
                f"pll_per_residue={record.pll_per_residue:.6f}\n"
            )
            for start in range(0, len(record.sequence), 80):
                handle.write(record.sequence[start : start + 80] + "\n")

    return submission_path, scores_path, fasta_path


def main() -> int:
    """主流程：读入 FASTA -> 获取 3Di -> 加载 SaProt -> PLL 打分 -> 输出 Top K。"""

    args = parse_args()
    print_foldseek_notice()

    # 候选 FASTA 来自 ESM-3 或其他生成器；后续评分只依赖序列本身和 WT 3Di。
    records = read_fasta(args.input)
    exclusion_sequences = load_exclusion_sequences(args.exclusion_list)
    if exclusion_sequences:
        log(f"Loaded Exclusion_List sequences: {len(exclusion_sequences)} from {args.exclusion_list}")
        records = filter_excluded_records(records, exclusion_sequences)
    log(f"已读取候选序列：{len(records)} 条")

    # Foldseek API 结果中可能混入 query AA 序列或原始 PDB AA 序列；
    # reject_sequences 用来帮助 extract_3di_from_payload 排除这些“看起来像序列但不是 3Di”的字符串。
    pdb_sequence = read_pdb_atom_sequence(args.pdb)
    reject_sequences = [records[0].sequence]
    if pdb_sequence:
        reject_sequences.append(pdb_sequence)

    # 3Di 只取一份 WT 结构编码，所有候选都与这份结构信息组合后送入 SaProt。
    # 如果未来要逐条使用预测结构，需要在这里改成 per-record 的 3Di 生成逻辑。
    foldseek_seq = load_or_fetch_foldseek_3di(
        args=args,
        output_dir=args.output_dir,
        expected_length=len(records[0].sequence),
        reject_sequences=reject_sequences,
    )
    log(f"Foldseek/3Di 字符串长度：{len(foldseek_seq)}")

    tokenizer, model, torch_module = load_saprot_model(
        args.model,
        args.dtype,
        hf_cache_dir=args.hf_cache_dir,
        local_files_only=args.local_files_only,
    )

    try:
        from tqdm import tqdm
    except ImportError as exc:
        raise ImportError("缺少 tqdm。请先安装：pip install tqdm") from exc

    valid_items = list(iter_valid_records(records, foldseek_seq, args.allow_nonstandard_aa))
    if not valid_items:
        raise ValueError("没有可打分的候选序列。请检查 FASTA 序列长度是否与 Foldseek/3Di 字符串一致。")

    scored_records: list[ScoreRecord] = []
    for record, combined_seq in tqdm(valid_items, desc="SaProt PLL 打分", unit="seq"):
        # PLL 越高表示 SaProt 在给定结构 token 条件下越“认可”这条序列。
        # 注意它不是绝对实验亮度或稳定性，只是结构感知语言模型的相对评分。
        pll, pll_per_residue = score_combined_sequence(
            combined_seq=combined_seq,
            tokenizer=tokenizer,
            model=model,
            torch_module=torch_module,
            mask_batch_size=args.mask_batch_size,
        )
        scored_records.append(
            ScoreRecord(
                seq_id=record.seq_id,
                description=record.description,
                sequence=record.sequence,
                pll=pll,
                pll_per_residue=pll_per_residue,
                length=len(record.sequence),
            )
        )

    # 清理 PyTorch CUDA 缓存，方便后续 Agent 或脚本继续使用 GPU。
    torch_module.cuda.empty_cache()

    submission_path, scores_path, fasta_path = write_outputs(
        output_dir=args.output_dir,
        team_name=args.team_name,
        scored_records=scored_records,
        top_k=args.top_k,
    )

    best = max(scored_records, key=lambda item: item.pll)
    log(f"打分完成。最高 PLL：{best.seq_id} = {best.pll:.6f}")
    log(f"比赛提交文件：{submission_path}")
    log(f"完整打分文件：{scores_path}")
    log(f"排序 FASTA 文件：{fasta_path}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        log("用户中断运行。")
        raise SystemExit(130)
    except Exception as exc:
        log(f"运行失败：{exc}")
        raise
