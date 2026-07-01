# -*- coding: utf-8 -*-
"""项目路径集中声明。

本模块只负责把当前流水线已经在使用的目录和文件名集中到一处，方便后续
逐步减少 Notebook 和脚本中的硬编码路径。导入本模块不会创建目录、移动文件、
读取密钥或触发任何蛋白质设计计算。
"""

from __future__ import annotations

import os
from pathlib import Path


# 项目根目录：本文件位于 bit_protein_design 包内，因此仓库根目录在上一级。
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# 固定输入目录和结构模板。
PDB_DIR = PROJECT_ROOT / "PDB"
INPUT_2B3P_PDB = PDB_DIR / "2b3p.pdb"
# 主线只编排 2B3P 单模板；其他 PDB 文件可保留在磁盘上作为历史材料。
TEMPLATE_SOURCE_PDBS = (INPUT_2B3P_PDB,)

# 官方比赛排除列表。亮度预筛和 SaProt 最终过滤共用同一份规则来源，
# 避免不可提交序列占用后续评分名额。
EXCLUSION_LIST_CSV = PROJECT_ROOT / "题目材料" / "Exclusion_List.csv"

# Notebook 主运行目录。保持当前默认输出位置不变。
RUN_DIR = PROJECT_ROOT / "notebook_pipeline_run"
# 运行目录中的固定输入单独放在 inputs 下，避免与各阶段输出文件混在一起。
RUN_INPUT_DIR = RUN_DIR / "inputs"
RUN_2B3P_PDB = RUN_INPUT_DIR / "2b3p.pdb"

# 编排脚本位置。
MPNN_WRAPPER_SCRIPT = PROJECT_ROOT / "mpnn_outputs" / "scripts" / "run_mpnn_sfgfp.py"
ESM3_AGENT_SCRIPT = PROJECT_ROOT / "ESM3_sfgfp_generation_package" / "run_esm3_agent.py"
SAPROT_AGENT_SCRIPT = PROJECT_ROOT / "SaProt_critic_agent" / "run_saprot_agent.py"

# ProteinMPNN 输出与配置。这里区分根目录 wrapper 脚本和 Notebook 运行输出目录。
MPNN_OUTPUT_DIR = RUN_DIR / "mpnn_outputs"
MPNN_MERGED_FASTA = MPNN_OUTPUT_DIR / "mpnn_2b3p.fa"
CLEAN_MPNN_FASTA = MPNN_OUTPUT_DIR / "mpnn_2b3p.clean.fa"
BRIGHTNESS_PRIOR_FIXED_JSONL = MPNN_OUTPUT_DIR / "configs" / "fixed_positions.jsonl"

# 标准化 238 aa 候选池与 lineage manifest。
ALIGNED_UNIFIED_FASTA = MPNN_OUTPUT_DIR / "aligned_unified_sfgfp_238aa.fa"
ALIGNED_UNIFIED_MANIFEST = MPNN_OUTPUT_DIR / "aligned_unified_sfgfp_238aa.manifest.csv"
CANDIDATE_LINEAGE_MANIFEST = MPNN_OUTPUT_DIR / "candidate_lineage_manifest.csv"
SAPROT_FULL238_3DI_CACHE = MPNN_OUTPUT_DIR / "2b3p_full238_for_saprot.3di.txt"

# ESM-3 structure-only 与 Smart Mask 输出。目录名保持现有 Notebook 约定。
ESM3_FASTA = RUN_DIR / "esm3_candidates.fa"
ESM3_SMART_MASK_OUTPUT_DIR = RUN_DIR / "esm3_smart_mask_outputs"
SMARTMASK_OUTPUT_DIR = ESM3_SMART_MASK_OUTPUT_DIR
SMARTMASK_SEED_MANIFEST = ESM3_SMART_MASK_OUTPUT_DIR / "mpnn_smart_mask_seed_manifest.csv"

# LightGBM 亮度筛选输出。
BRIGHTNESS_MODEL_PATH = PROJECT_ROOT / "brightness_lgb" / "brightness_lgb.pkl"
BRIGHTNESS_OUTPUT_DIR = RUN_DIR / "brightness_screening"
BRIGHTNESS_SCORES_CSV = BRIGHTNESS_OUTPUT_DIR / "brightness_lgb_scores.csv"
BRIGHTNESS_PREFILTERED_FASTA = BRIGHTNESS_OUTPUT_DIR / "brightness_prefiltered_238aa.fa"

# SaProt 输出分支。当前主线在启用亮度预筛后使用 brightness_prefiltered 分支。
SAPROT_OUTPUT_DIR = RUN_DIR / "saprot_outputs"
SAPROT_LEGACY_STANDARDIZED_OUTPUT_DIR = RUN_DIR / "saprot_outputs_standardized_238"
SAPROT_SMARTMASK_OUTPUT_DIR = RUN_DIR / "saprot_outputs_standardized_238_smartmask"
SAPROT_STANDARDIZED_OUTPUT_DIR = SAPROT_SMARTMASK_OUTPUT_DIR
SAPROT_BRIGHTNESS_PREFILTERED_OUTPUT_DIR = (
    RUN_DIR / "saprot_outputs_standardized_238_brightness_prefiltered"
)
SAPROT_STANDARDIZED_OUTPUT_DIR_BRIGHTNESS_PREFILTERED = SAPROT_BRIGHTNESS_PREFILTERED_OUTPUT_DIR
SAPROT_CURRENT_OUTPUT_DIR = SAPROT_BRIGHTNESS_PREFILTERED_OUTPUT_DIR
SAPROT_SCORES_CSV = SAPROT_CURRENT_OUTPUT_DIR / "saprot_scores.csv"
SAPROT_SUBMISSION_CSV = SAPROT_CURRENT_OUTPUT_DIR / "competition_submission.csv"
SAPROT_RANKED_FASTA = SAPROT_CURRENT_OUTPUT_DIR / "saprot_ranked_sequences.fa"

# 亮度-稳定性综合筛选与手动 AlphaFold 导出。
SELECTION_VISUALIZATION_OUTPUT_DIR = RUN_DIR / "selection_visualization"
BRIGHTNESS_STABILITY_SELECTION_CSV = (
    SELECTION_VISUALIZATION_OUTPUT_DIR / "brightness_stability_selection.csv"
)
BRIGHTNESS_STABILITY_TOP_CANDIDATES_CSV = (
    SELECTION_VISUALIZATION_OUTPUT_DIR / "brightness_stability_top_candidates.csv"
)
MANUAL_ALPHAFOLD_CANDIDATE_DIR = RUN_DIR / "manual_alphafold_candidates"
TOP_STANDARDIZED_FASTA = (
    MANUAL_ALPHAFOLD_CANDIDATE_DIR / "top15_standardized_238_saprot.for_alphafold.fa"
)
TOP_STANDARDIZED_CSV = (
    MANUAL_ALPHAFOLD_CANDIDATE_DIR / "top15_standardized_238_saprot.for_alphafold.csv"
)

# 缓存、模型、密钥和外部依赖路径。只声明，不读取内容。
ESM3_PACKAGE_DIR = PROJECT_ROOT / "ESM3_sfgfp_generation_package"
ESM3_API_KEY_FILE = ESM3_PACKAGE_DIR / "ESM3-API Key.txt"
ROOT_ESM3_API_KEY_FILE = PROJECT_ROOT / "ESM3-API Key.txt"
PROTEIN_MPNN_ROOT = PROJECT_ROOT / "ProteinMPNN-main"
PROTEIN_MPNN_SCRIPT = PROTEIN_MPNN_ROOT / "protein_mpnn_run.py"
PROTEIN_MPNN_WEIGHTS_DIR = PROTEIN_MPNN_ROOT / "vanilla_model_weights"
SAPROT_HF_CACHE_DIR = Path(os.environ.get("SAPROT_HF_CACHE_DIR", r"D:\hf_cache\hub"))
EXTERNAL_RESOURCES_DIR = PROJECT_ROOT / "external_resources"

# 归档与备份目录。
RESULTS_ARCHIVE_DIR = PROJECT_ROOT / "results_archive"
BACKUPS_DIR = PROJECT_ROOT / "backups"
