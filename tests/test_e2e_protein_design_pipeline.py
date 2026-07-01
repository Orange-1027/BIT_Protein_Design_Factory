from __future__ import annotations

"""真实多智能体蛋白设计流水线的端到端测试。

这个测试不会在普通 `pytest` 中自动跑完整流程，因为它会依赖：
- ProteinMPNN 本地推理；
- ESM-3 Forge API；
- SaProt GPU 打分；
- 真实的 2B3P 结构文件。

因此默认通过 pytest marker 和环境变量双重保护，避免 CI 或课堂演示时误触发
耗时、联网、占 GPU 的真实任务。
"""

import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


# 项目根目录。测试中所有脚本都从项目根目录启动，保证相对路径行为和手工运行一致。
PROJECT_ROOT = Path(__file__).resolve().parents[1]

# E2E 测试使用一份临时复制的 PDB，避免真实运行时把输出写回仓库根目录。
SOURCE_PDB = PROJECT_ROOT / "PDB" / "2b3p.pdb"

# 三个 Agent 的真实入口：MPNN 负责提出结构约束设计，ESM3 负责生成/修饰候选，
# SaProt 负责按结构感知语言模型分数筛选并导出提交文件。
MPNN_SCRIPT = PROJECT_ROOT / "mpnn_outputs" / "scripts" / "run_mpnn_sfgfp.py"
ESM3_SCRIPT = PROJECT_ROOT / "ESM3_sfgfp_generation_package" / "run_esm3_agent.py"
SAPROT_SCRIPT = PROJECT_ROOT / "SaProt_critic_agent" / "run_saprot_agent.py"

# 比赛提交 CSV 的列名是外部契约，测试中单独固定下来，防止后续重构时误改。
EXPECTED_COLUMNS = ["Team_Name", "Seq_ID", "Sequence"]
SEQUENCE_PATTERN = re.compile(r"^[A-Za-z]+$")


# 标记为 e2e 后，普通单元测试可以用 `pytest -m "not e2e"` 跳过它。
pytestmark = pytest.mark.e2e


def run_checked(command: list[str]) -> None:
    """在项目根目录运行子命令，并让失败立即冒泡为测试失败。"""

    subprocess.run(command, cwd=PROJECT_ROOT, check=True)


def require_e2e_prerequisites() -> None:
    """检查真实 E2E 所需的外部条件，不满足时跳过而不是失败。"""

    if os.environ.get("RUN_PROTEIN_PIPELINE_E2E") != "1":
        pytest.skip("Set RUN_PROTEIN_PIPELINE_E2E=1 to run the real API/GPU E2E pipeline test.")

    # SaProt 的 650M 模型在本流程中强制放到 CUDA 上，因此没有 GPU 时不执行。
    torch = pytest.importorskip("torch")
    if not torch.cuda.is_available():
        pytest.skip("SaProt E2E scoring requires a CUDA GPU.")


def test_real_multi_agent_pipeline_e2e(tmp_path: Path) -> None:
    """串起 ProteinMPNN -> ESM3 -> SaProt，验证最终提交文件满足比赛格式。"""

    require_e2e_prerequisites()

    # 所有中间文件都放进 pytest 提供的临时目录，避免污染工作区中的正式结果。
    pdb_path = tmp_path / "2b3p.pdb"
    shutil.copy2(SOURCE_PDB, pdb_path)

    mpnn_output_dir = tmp_path / "mpnn_outputs"
    esm3_fasta = tmp_path / "esm3_candidates.fa"
    saprot_output_dir = tmp_path / "saprot_outputs"

    # 第一步：运行 ProteinMPNN，并生成固定发色团邻域后的初始候选序列。
    # 这里把生成数量和 batch size 压到 1，让测试只验证流水线契约，不追求搜索规模。
    run_checked(
        [
            sys.executable,
            str(MPNN_SCRIPT),
            "--pdb",
            str(pdb_path),
            "--out-folder",
            str(mpnn_output_dir),
            "--fixed-positions-jsonl",
            str(mpnn_output_dir / "configs" / "fixed_positions.jsonl"),
            "--bias-aa-jsonl",
            str(mpnn_output_dir / "configs" / "bias_AA.jsonl"),
            "--num_seq_per_target",
            "1",
            "--batch-size",
            "1",
        ]
    )
    mpnn_fasta = mpnn_output_dir / "seqs" / "2b3p.fa"
    assert mpnn_fasta.is_file()

    # 第二步：运行 ESM-3 候选生成。num_steps/max_retries 都压低，降低真实 E2E 的成本。
    # 测试关注的是 API 调用、过滤和 FASTA 写出是否能打通。
    run_checked(
        [
            sys.executable,
            str(ESM3_SCRIPT),
            "--pdb",
            str(pdb_path),
            "--output",
            str(esm3_fasta),
            "--num-candidates",
            "1",
            "--num-steps",
            "1",
            "--temperature",
            "0.7",
            "--max-filter-attempts",
            "5",
            "--max-retries",
            "1",
            "--retry-sleep",
            "1",
        ]
    )
    assert esm3_fasta.is_file()

    # 第三步：运行 SaProt Critic Agent，读取 ESM3 FASTA 并输出比赛提交 CSV。
    # top-k=1 让测试只需要验证一条候选也能完成格式化和打分排序。
    run_checked(
        [
            sys.executable,
            str(SAPROT_SCRIPT),
            "--input",
            str(esm3_fasta),
            "--output-dir",
            str(saprot_output_dir),
            "--pdb",
            str(pdb_path),
            "--top-k",
            "1",
            "--mask-batch-size",
            "1",
        ]
    )
    saprot_submission = saprot_output_dir / "competition_submission.csv"
    assert saprot_submission.is_file()

    # utf-8-sig 兼容 Excel 打开的 BOM，同时 csv.DictReader 会保留列名顺序用于断言。
    with saprot_submission.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == EXPECTED_COLUMNS
        rows = list(reader)

    # 最终文件必须满足比赛硬约束：最多提交 6 条，序列长度 220-250，且以 M 开头。
    assert 1 <= len(rows) <= 6
    for row in rows:
        assert list(row.keys()) == EXPECTED_COLUMNS
        sequence = row["Sequence"]
        assert 220 <= len(sequence) <= 250
        assert sequence.startswith("M")
        assert "*" not in sequence
        assert SEQUENCE_PATTERN.fullmatch(sequence)
