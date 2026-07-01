# 2026 Protein Design sfGFP 多智能体蛋白设计项目

本项目面向 2026 合成生物学蛋白质设计赛，围绕 sfGFP / 2B3P 建立了一套候选序列生成、低突变亮度探索、全长标准化、亮度预筛选、热稳定性评分和 AlphaFold Server 结构验证衔接流程。项目当前包含官方题目材料、参考文献、ProteinMPNN 本地设计脚本、ESM-3 structure-only 与 Smart Mask 生成脚本、brightness-first local hill-climb 低突变分支、LightGBM 亮度预筛选模型、SaProt 稳定性评分脚本，以及一个可复盘全流程的主管线 notebook。

当前主管线采用“稳健双目标 + 低突变亮度探索”策略：ProteinMPNN 保留发色团 65-67/TYG 的硬保护，同时把发色团邻域锁定半径收紧到 3.0 A、释放 145/148 作为亮度探索位点，并把 D/E 酸化偏置降到 0.1；ESM-3 Smart Mask 在 brightness prior 选 mask 的基础上增加 target steering，用经过当前结果验证的亮度 motif 直接写入 sequence prompt；brightness-first local hill-climb 分支围绕 v2/v3 高亮 seed 和 frozen AF/QC 基准盘做 1-2 位低突变扩展。后续仍由 LightGBM 亮度模型和 SaProt PLL/PLL per residue 的 Pareto tier 共同筛选，目标是得到高亮且高热稳定的标准化 238 aa sfGFP 候选。

## 开源发布副本说明

本目录已按公开 GitHub 仓库整理：保留源码、Notebook、测试、PDB 模板、官方题目材料和项目内 `brightness_lgb/brightness_lgb.pkl` 亮度模型；排除 `.git`、运行缓存、历史输出、外部大模型目录和真实 API Key。公开仓库 URL 生成后，可直接作为比赛要求中的 GitHub / GitLab / HuggingFace 开源项目链接提交。

除 `mpnn_outputs/seqs/2b3p.fa`、`basic_tutorial/competition_submission.csv` 等轻量示例外，`notebook_pipeline_run/`、`results_archive/`、`AlphaFold/` 下的历史推理结果不随公开仓库发布。下文提到这些目录时，均指复现运行后生成或本地可选归档的位置。

快速复现建议从以下步骤开始：

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
Copy-Item .\.env.example .\.env
```

随后按 `MODEL_ASSETS.md` 准备 ProteinMPNN、SaProt 和 ESM-3 API Key，再运行本文“命令行运行”中的 ProteinMPNN、ESM-3、brightness-first 低突变分支和 SaProt 推理命令。brightness-first library 的发现过程见 `docs/brightness_first_library_discovery.md`。上传前请按 `GITHUB_UPLOAD_CHECKLIST.md` 做密钥和编码检查。

## 项目结构

下方结构图描述完整复现环境的推荐布局；公开仓库默认不提交 `ProteinMPNN-main/`、`notebook_pipeline_run/`、`results_archive/` 和外部缓存目录，这些目录可按 `MODEL_ASSETS.md` 本地准备或由推理流程重新生成。

```text
.
├── README.md
├── requirements.txt
├── .env.example
├── MODEL_ASSETS.md
├── GITHUB_UPLOAD_CHECKLIST.md
├── multi_agent_protein_design_pipeline.ipynb
├── bit_protein_design/
│   ├── path_config.py
│   ├── brightness_mutation_prior.py
│   ├── sfgfp_standardization.py
│   └── result_io.py
├── pipelines/
│   ├── pipeline_smartmask.py
│   ├── pipeline_freeze_alphafold_qc_pool.py
│   ├── pipeline_brightness_*.py
│   └── run_partner_top100_saprot_selection.py
├── PDB/
│   ├── 2b3p.pdb
│   ├── 5JZK.pdb
│   └── 5jzl_aligned.pdb
├── brightness_lgb/
│   └── brightness_lgb.pkl
├── ESM3_sfgfp_generation_package/
│   └── run_esm3_agent.py
├── SaProt_critic_agent/
│   ├── run_saprot_agent.py
│   ├── README_RUN_SAPROT.md
│   └── SAPROT_AGENT_TECHNICAL_DOC.md
├── mpnn_outputs/
│   ├── scripts/run_mpnn_sfgfp.py
│   ├── configs/
│   ├── docs/
│   └── seqs/2b3p.fa
├── brightness_first_library_tools/
├── docs/
│   └── brightness_first_library_discovery.md
├── basic_tutorial/
├── tests/
├── tools/
├── scripts/
├── 题目材料/
├── ProteinMPNN-main/          # 本地下载，不随公开仓库提交
├── notebook_pipeline_run/     # 运行后生成，不随公开仓库提交
└── results_archive/           # 可选归档输出，不随公开仓库提交
```

重要目录说明：

| 路径 | 作用 | 公开仓库状态 |
|---|---|---|
| `题目材料/` | 比赛官方材料、GFP 数据、排除列表、提交模板和基础教程。 | 已保留 |
| `PDB/` | 当前主管线使用 `2b3p.pdb`；其它已对齐模板保留为探索/对照材料。 | 已保留 |
| `basic_tutorial/` | 基于题目材料的基础分析与示例提交结果。 | 已保留轻量文件；重复大数据由 `.gitignore` 排除 |
| `ProteinMPNN-main/` | 开源 ProteinMPNN 官方代码、模型权重和示例。 | 不随仓库提交，按 `MODEL_ASSETS.md` 本地下载 |
| `mpnn_outputs/scripts/run_mpnn_sfgfp.py` | 本项目封装的 ProteinMPNN sfGFP 结构约束生成脚本。 | 已保留 |
| `ESM3_sfgfp_generation_package/run_esm3_agent.py` | 调用 ESM-3 Forge API 生成 structure-only 候选或对 ProteinMPNN seed 做 Smart Mask 局部修补。 | 已保留；生成 FASTA 不随仓库提交 |
| `bit_protein_design/` | 项目核心 Python 包，包含路径配置、FASTA/CSV I/O、sfGFP 标准化和亮度突变 prior。 | 已保留 |
| `pipelines/` | 辅助流水线、局部爬山、AlphaFold QC 池和 partner 候选选择脚本。 | 已保留 |
| `brightness_first_library_tools/` | brightness-first v2/v3/v4 候选库构建、评分、Pareto 选择、AlphaFold pack 和 companion 审计工具。 | 已保留源码；运行输出不随仓库提交 |
| `docs/brightness_first_library_discovery.md` | 记录 brightness-first library 从 v2、v3 rescue、v4 companion 审计到 round2 local hill-climb 的发现过程。 | 已保留 |
| `pipelines/pipeline_smartmask.py` | notebook 级联辅助函数：读取 MPNN seed、生成 Smart Mask 输出路径、收集 refined FASTA、组装标准化 SaProt 命令。 | 已保留 |
| `bit_protein_design/sfgfp_standardization.py` | 把多来源候选统一投影到官方 sfGFP 238 aa 坐标系，并校验提交 CSV。 | 已保留 |
| `brightness_lgb/brightness_lgb.pkl` | LightGBM 亮度预筛选模型，输入为 ESM2-t6 mean-pooled embedding 加人工突变特征。 | 已保留 |
| `SaProt_critic_agent/run_saprot_agent.py` | 使用 SaProt 650M AF2 对候选序列计算 PLL 并排序。 | 已保留 |
| `multi_agent_protein_design_pipeline.ipynb` | 推荐入口，串联生成、标准化、亮度预筛、SaProt、Pareto 选择、合规检查和 AlphaFold 导出。 | 已保留 |
| `notebook_pipeline_run/` | Notebook 独立运行目录，保存 ESM-3、Smart Mask、标准化、亮度筛选和 SaProt 输出。 | 运行后生成，不随仓库提交 |
| `results_archive/` | Notebook 归档当前主线 FASTA/CSV/PNG 输出后的历史 run 目录。 | 可选生成，不随仓库提交 |
| `referencepaper/` | 可选参考文献资料目录。 | 公开发布副本默认未包含 |
| `tests/` | 端到端测试和 sfGFP 标准化测试；真实端到端测试需要 ESM-3 API、SaProt GPU 和显式环境变量开关。 | 已保留 |

## 整体工作流

当前项目推荐优先通过 `multi_agent_protein_design_pipeline.ipynb` 串联完整流程。公开仓库默认只提供源码、模型配置和轻量示例；下图中的 `notebook_pipeline_run/`、`results_archive/` 以及 AlphaFold 结果目录均由复现运行生成，或由参赛队本地归档保存：

```text
PDB/2b3p.pdb
  │
  ├─ ProteinMPNN Agent
  │   ├─ 对 2B3P A 链运行结构约束设计
  │   ├─ 发色团来源 65/66/67 永远固定，保持 TYG 核心
  │   ├─ chromophore lock radius 默认 3.0 A，减少对亮度核心外层位点的过度硬锁
  │   ├─ release 145/148，允许 F145Y 等亮度相关探索
  │   ├─ D/E acidic bias 默认 0.1，M/C 仍保持 -0.2
  │   └─ 输出 fixed_positions.jsonl、bias_AA.jsonl 和 mpnn_2b3p.fa
  │
  ├─ ESM-3 Generation Agent
  │   ├─ 使用 2B3P 结构作为 structure prompt
  │   ├─ structure-only 分支生成候选序列
  │   └─ 输出 notebook_pipeline_run/esm3_candidates.fa
  │
  ├─ ESM-3 Smart Mask Agent
  │   ├─ 自动读取 ProteinMPNN Top seed
  │   ├─ brightness prior 继续加权热点 mask 选择
  │   ├─ target steering 默认使用 prompt_lock，把目标亮度 motif 写入 sequence prompt
  │   ├─ 默认探索 high_brightness_probe、f145y_balanced、stability_guard 三个 profile
  │   └─ 输出 esm3_smart_mask_outputs/esm3_smart_mask_seed_*_profile*.fa
  │
  ├─ brightness-first 低突变探索与冻结基准
  │   ├─ v2 从 sfGFP、历史主线和 companion 高亮候选中收集 parent，构建低突变亮度库
  │   ├─ v3 mainline rescue 保留 000715 等关键候选，并限制相对 parent 的新增突变数
  │   ├─ benchmark passthrough 把 v2/v3 强对照作为不可变序列并入候选池
  │   ├─ AlphaFold/QC frozen pool 冻结已通过结构/QC 的基准 parent
  │   └─ round2 local hill-climb 只围绕 frozen parent 做 1-2 位低突变扩展
  │
  ├─ Pre-scoring 238 aa 标准化
  │   ├─ 合并 ProteinMPNN、ESM-3 structure-only、Smart Mask、brightness-first、benchmark 和 round2 候选
  │   ├─ 统一投影到官方 sfGFP 238 aa 坐标系
  │   ├─ 恢复 N 端 M、65-67 位 TYG 和 C 端 MDELYK 尾区
  │   └─ 输出 aligned_unified_sfgfp_238aa.fa 与 candidate_lineage_manifest.csv
  │
  ├─ LightGBM 亮度预筛选
  │   ├─ 使用 ESM2-t6 320 维 mean-pooled embedding
  │   ├─ 拼接突变数量、热点位点数和 elite 位点数等人工特征
  │   ├─ 默认保留亮度 Top 1500
  │   └─ 输出 brightness_prefiltered_238aa.fa 与 brightness_lgb_scores.csv
  │
  ├─ SaProt Critic Agent
  │   ├─ 只评分当前 SCREENING_INPUT_FASTA 指向的标准化 238 aa FASTA
  │   ├─ 使用 full238 3Di cache 保持序列和结构长度一致
  │   ├─ 计算 PLL / PLL per residue 并排序
  │   └─ 输出 saprot_outputs_standardized_238_brightness_prefiltered/competition_submission.csv
  │
  ├─ 亮度与热稳定性综合选择
  │   ├─ 合并 LightGBM 亮度分数和 SaProt 稳定性分数
  │   ├─ 保持现有 Pareto tier 选择逻辑，不改成线性加权主排序
  │   └─ 输出 selection_visualization/ 下的 PNG 与 CSV
  │
  ├─ AlphaFold Server 手动验证导出
  │   ├─ 导出标准化 SaProt Top 15
  │   ├─ 提交到 AlphaFold Server 做 3D 结构预测
  │   └─ 使用 PyMOL 与 2B3P 计算 RMSD 并检查发色团邻域
  │
  ├─ 最终 CSV 合规检查
  │   └─ 确认候选为 238 aa、M 起始、65-67 位 TYG，且保留 MDELYK 尾区
  │
  └─ 归档当前运行输出
      ├─ 只收集当前主线 FASTA / CSV / PNG
      └─ 写入 results_archive/run_YYYYMMDD_HHMMSS/
```

关键不变量是：`SaProt 打分序列 == AlphaFold/提交导出序列`。启用 target steering、brightness-first 低突变分支和亮度预筛选后，这个不变量仍然成立，只是候选来源更丰富，且 SaProt 输入会先缩小为亮度 Top N。

## 环境准备

建议使用独立 Python 环境。当前项目在 Windows + PowerShell 环境下开发，已有运行记录使用过 Python 3.14；如果重新配置环境，建议优先使用 Python 3.10-3.12，兼容性通常更稳。

基础依赖：

```powershell
pip install -r requirements.txt
```

安装 PyTorch。若只运行 ProteinMPNN，可以先使用 CPU 版；若运行 SaProt，强烈建议使用 CUDA 版 PyTorch：

```powershell
# CPU 版示例
pip install torch torchvision

# CUDA 版示例，按本机 CUDA 版本选择对应 index-url
pip install torch torchvision --index-url https://download.pytorch.org/whl/cu126
```

SaProt 模型很大，建议提前准备 Hugging Face 缓存。脚本默认会检测：

```text
D:\hf_cache\hub
```

也可以显式设置：

```powershell
$env:SAPROT_HF_CACHE_DIR="D:\hf_cache\hub"
```

## 密钥与环境变量

本项目会用到外部模型 API。建议优先通过环境变量配置密钥，不要把密钥提交到仓库。
可以复制 `.env.example` 到本地 `.env` 作为个人配置草稿；`.env` 已被 `.gitignore` 排除。

| 变量 | 用途 |
|---|---|
| `ESM_API_KEY` | ESM-3 Forge API Key。`run_esm3_agent.py` 会优先读取该变量。 |
| `ESM_MODEL` | 可选，覆盖默认 ESM-3 模型名，默认是 `esm3-medium-2024-08`。 |
| `TEAM_NAME` | 可选，SaProt 输出提交 CSV 时使用的队伍名。 |
| `SAPROT_HF_CACHE_DIR` | 可选，SaProt 本地模型缓存目录。 |
| `WT_3DI_STRING` | 可选，手动提供野生型 2B3P 的 3Di 字符串，跳过自动提取。 |

PowerShell 示例：

```powershell
$env:ESM_API_KEY="你的 ESM Forge API Key"
$env:TEAM_NAME="Your_Team_Name"
```

注意：项目中目前存在 `ESM3-API Key.txt` 这类密钥文件。公开仓库、提交压缩包或共享给他人前，请务必确认其中没有真实密钥，最好改用环境变量并将密钥文件加入 `.gitignore`。

## 快速开始：使用 Notebook

最方便的入口是：

```text
multi_agent_protein_design_pipeline.ipynb
```

该 notebook 会把所有中间结果写入：

```text
notebook_pipeline_run/
```

当前 notebook 的默认设置偏向正式搜索；如果只想 smoke test，请先在 `1.4 运行参数` 中临时调小生成数量、Smart Mask seed 数量和 batch。

| 参数 | 当前默认值 | 说明 |
|---|---:|---|
| `MPNN_NUM_SEQ_PER_TARGET` | 1000 | 2B3P ProteinMPNN 采样数量；smoke test 可先改为 50 或更低。 |
| `MPNN_BATCH_SIZE` | 7 | ProteinMPNN batch size；显存或内存紧张时调小到 4 或 1。 |
| `MPNN_CHROMOPHORE_LOCK_RADIUS_A` | 3.0 | 发色团邻域固定半径；当前用较小半径减少亮度核心外层过锁。 |
| `MPNN_RELEASE_ACTIVE_SITE_RESSEQ` | `145,148` | 在 mandatory shell 之后释放的 PDB 残基；65-67 始终不可释放。 |
| `MPNN_ACIDIC_BIAS` | 0.1 | ProteinMPNN D/E 采样偏置；M/C 仍为 -0.2。 |
| `ESM3_NUM_CANDIDATES` | 300 | ESM-3 structure-only 候选数量；会消耗 Forge API 配额。 |
| `SMART_MASK_TOP_N` | 300 | 从 ProteinMPNN clean FASTA 中选取 Top N 条 seed 做局部修补。 |
| `SMART_MASK_BASE_RATIO` | 0.2 | 普通非关键位点的基础 mask 概率。 |
| `SMART_MASK_NUM_CANDIDATES_PER_SEED` | 3 | 每条 MPNN seed 每个 target steering profile 生成的 refined 候选数量。 |
| `BRIGHTNESS_PRIOR_SMART_MASK_ENABLED` | `True` | 是否启用亮度热点 prior 来加权 Smart Mask 位点抽样。 |
| `TARGET_STEERING_ENABLED` | `True` | 是否把亮度 motif 作为 ESM sequence prompt target。 |
| `TARGET_STEERING_PROFILES` | 3 profiles | 默认跑 `high_brightness_probe`、`f145y_balanced`、`stability_guard`。 |
| `TARGET_STEERING_MODE` | `prompt_lock` | 目标残基直接写入 prompt，并从锁定/随机 mask 集合中排除。 |
| `BRIGHTNESS_LOCAL_HILLCLIMB_ENABLED` | `True` | 是否启用围绕 v2/v3 可信 seed 的低突变局部爬山分支。 |
| `BRIGHTNESS_LOCAL_HILLCLIMB_MAX_PER_SEED` | 200 | 每个 seed 最多保留的局部爬山候选数。 |
| `BRIGHTNESS_LOCAL_HILLCLIMB_ROUND2_MAX_TOTAL` | 1000 | round2 frozen parent 局部爬山最多保留的候选总数。 |
| `BRIGHTNESS_ENABLE_PREFILTER` | `True` | 是否在 SaProt 前启用 LightGBM 亮度预筛选。 |
| `BRIGHTNESS_PREFILTER_TOP_N` | 1500 | 默认保留亮度预测 Top 1500 进入 SaProt。 |
| `SAPROT_TOP_K` | 10 | SaProt 输出的高分候选数量；后续合规检查最多支持 Top 15。 |
| `SAPROT_MASK_BATCH_SIZE` | 6 | SaProt mask batch；显存不足时调小到 1。 |

推荐先用小规模参数确认环境、API、GPU 和路径都能跑通，再恢复默认值做正式搜索。

## 命令行运行

以下命令均在项目根目录执行。

### 1. ProteinMPNN 结构约束生成

```powershell
python .\mpnn_outputs\scripts\run_mpnn_sfgfp.py
```

默认行为：

- 命令行脚本默认读取 `PDB/2b3p.pdb`；notebook 主管线当前只跑 2B3P 单模板。
- 设计 A 链。
- 识别 GFP 发色团来源位点 `65/66/67`，这些位置永远固定，防止 TYG 核心被改写。
- 使用可调 `--chromophore-lock-radius-a` 生成发色团邻域固定列表；notebook 默认使用 `3.0`。
- 在距离锁定和 mandatory shell 之后应用 `--release-active-site-resseq`；notebook 默认释放 `145,148`，但 65-67 不可释放。
- 生成 `bias_AA.jsonl`；notebook 默认将 D/E bias 降到 `0.1`，M/C 仍保持 `-0.2`。
- 调用 `ProteinMPNN-main/protein_mpnn_run.py`。
- 命令行输出 `mpnn_outputs/seqs/2b3p.fa`；notebook 输出到 `notebook_pipeline_run/mpnn_outputs/` 并合并为 `mpnn_2b3p.fa`。

常用参数：

```powershell
python .\mpnn_outputs\scripts\run_mpnn_sfgfp.py `
  --pdb .\PDB\2b3p.pdb `
  --out-folder .\mpnn_outputs `
  --target-chain A `
  --num-seq-per-target 10 `
  --sampling-temp 0.2 `
  --chromophore-lock-radius-a 3.0 `
  --release-active-site-resseq 145,148 `
  --acidic-bias 0.1 `
  --seed 42 `
  --batch-size 1
```

关键输出：

| 文件 | 说明 |
|---|---|
| `mpnn_outputs/configs/fixed_positions.jsonl` | ProteinMPNN 固定位点，使用链内 1-based 编号；日志会记录半径、释放位点和最终固定数。 |
| `mpnn_outputs/configs/bias_AA.jsonl` | 全局氨基酸采样偏置。 |
| `mpnn_outputs/seqs/2b3p.fa` | ProteinMPNN 生成的候选 FASTA。 |

### 2. ESM-3 候选序列生成

```powershell
python .\ESM3_sfgfp_generation_package\run_esm3_agent.py --num-candidates 8 --temperature 0.7
```

默认行为：

- 命令行脚本可读取 `ESM3_sfgfp_generation_package/2b3p.pdb` 或显式传入 `PDB/2b3p.pdb`；notebook 主管线使用本次运行目录中的 `notebook_pipeline_run/inputs/2b3p.pdb`。
- 使用结构作为 ESM-3 structure prompt。
- 默认模型为 `esm3-medium-2024-08`，可通过 `ESM_MODEL` 覆盖。
- structure-only 分支生成长度在 `220-250 aa` 范围内、以 `M` 起始且只含标准氨基酸的候选。
- Smart Mask 分支读取 ProteinMPNN seed，通过 `--mpnn-seq` 对非关键位点做局部修补。
- 启用 `--enable-target-steering` 后，ESM-3 会按指定 profile 把目标亮度 motif 写入 sequence prompt；当前默认 mode 是 `prompt_lock`。
- target steering 会覆盖旧 forced residue，例如允许 `145F -> 145Y`、`206V -> 206K`；发色团 65-67 不会进入 steering map。
- FASTA header 和 manifest 会记录 profile、mode、238 坐标 target pairs、prompt 坐标 target pairs。
- 命令行默认输出 `ESM3_sfgfp_generation_package/esm3_candidates.fa`；notebook 主线输出 `notebook_pipeline_run/esm3_candidates.fa` 和 `notebook_pipeline_run/esm3_smart_mask_outputs/`。

常用 structure-only 参数：

```powershell
python .\ESM3_sfgfp_generation_package\run_esm3_agent.py `
  --pdb .\PDB\2b3p.pdb `
  --output .\esm3_candidates.fa `
  --num-candidates 32 `
  --temperature 0.7 `
  --num-steps 32 `
  --min-length 220 `
  --max-length 250 `
  --required-start M
```

如果希望在命令行手动结合 ProteinMPNN 序列做 Smart Mask 和 target steering，可以提供：

```powershell
python .\ESM3_sfgfp_generation_package\run_esm3_agent.py `
  --pdb .\PDB\2b3p.pdb `
  --mpnn-seq "MPNN生成的氨基酸序列" `
  --smart-mask-base-ratio 0.2 `
  --brightness-prior-smart-mask `
  --brightness-prior-template-hint 2b3p_projected_prompt `
  --enable-target-steering `
  --target-steering-profile f145y_balanced `
  --target-steering-mode prompt_lock `
  --num-candidates 8
```

可用 target steering profiles：

| Profile | 238 aa target pairs | 设计用途 |
|---|---|---|
| `balanced_v2` | `73Q,128S` | 默认平衡 profile，适合作为保守亮度引导。 |
| `high_brightness_probe` | `39Y,73Q,128S,158Q` | 更激进的亮度探针。 |
| `f145y_balanced` | `73Q,128S,145Y,158R` | 包含 F145Y 的稳健探索路线。 |
| `stability_guard` | `73K,128S,158R` | 偏向保留稳定性保护的亮度探索。 |

### 3. brightness-first 低突变分支与对照池

brightness-first 相关脚本分为两类：一类用于复盘 v2/v3/v4 library 的发现过程，另一类用于 notebook 主线中把低突变候选、不可变 benchmark、frozen AF/QC parent 和 round2 小面板接入统一标准化候选池。详细发现过程见 `docs/brightness_first_library_discovery.md`。

复盘 discovery library 时，可按本地已有结果和模型环境选择运行：

```powershell
python .\brightness_first_library_tools\build_brightness_first_library.py
python .\brightness_first_library_tools\score_brightness_first_library.py
python .\brightness_first_library_tools\select_brightness_first_pareto.py
python .\brightness_first_library_tools\build_mainline_rescue_v3_library.py
```

接入当前 notebook 主线的低突变分支：

```powershell
python .\pipelines\pipeline_brightness_local_hillclimb.py
python .\pipelines\pipeline_brightness_benchmark_passthrough.py
python .\pipelines\pipeline_freeze_alphafold_qc_pool.py
python .\pipelines\pipeline_brightness_local_hillclimb_round2.py
```

默认行为：

- v2/v3 discovery 输出不随公开仓库提交；复现时需要先生成或从团队内部归档恢复 `notebook_pipeline_run/brightness_first_library_v2/` 与 `notebook_pipeline_run/brightness_first_library_v3/`。
- local hill-climb 只围绕可信 v2/v3 seed 做 1-2 位低突变扩展，不运行 ProteinMPNN、ESM-3、SaProt 或 AlphaFold。
- benchmark passthrough 不突变、不重排、不重新标准化，只保留关键对照序列在主分析中可见。
- frozen pool 只冻结已通过结构/QC 的候选，round2 再围绕这些 parent 做小范围 motif 调整。
- 这些分支的 FASTA 会在 notebook 第 9 节统一进入 238 aa 标准化和 lineage manifest。

关键输出：

| 路径 | 说明 |
|---|---|
| `notebook_pipeline_run/brightness_local_hillclimb/brightness_local_hillclimb_candidates.fa` | v2/v3 seed 的低突变局部爬山候选。 |
| `notebook_pipeline_run/brightness_benchmark_passthrough/brightness_benchmark_passthrough.fa` | 不可变 benchmark 对照候选。 |
| `notebook_pipeline_run/alphafold_qc_frozen_pool_round1/alphafold_qc_frozen_pool.fa` | AlphaFold/QC frozen parent 基准盘。 |
| `notebook_pipeline_run/brightness_local_hillclimb_round2/brightness_local_hillclimb_round2_candidates.fa` | round2 低突变小面板。 |

### 4. SaProt 稳定性评分

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py --team-name "Your_Team_Name"
```

默认行为：

- 命令行脚本可直接读取任意候选 FASTA；notebook 主线只把标准化后的 238 aa FASTA 交给 SaProt。
- notebook 中 `SCREENING_INPUT_FASTA` 默认先指向 `notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.fa`，启用亮度预筛选后会切换到 `notebook_pipeline_run/brightness_screening/brightness_prefiltered_238aa.fa`。
- notebook 使用 `notebook_pipeline_run/mpnn_outputs/2b3p_full238_for_saprot.3di.txt`，确保 SaProt 3Di 与 238 aa 序列长度一致。
- 默认使用 `westlake-repl/SaProt_650M_AF2`。
- notebook 主线输出目录为 `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/`。

常用参数：

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py `
  --input .\notebook_pipeline_run\mpnn_outputs\aligned_unified_sfgfp_238aa.fa `
  --output-dir .\notebook_pipeline_run\saprot_outputs_standardized_238_brightness_prefiltered `
  --pdb .\notebook_pipeline_run\2b3p.pdb `
  --team-name "Your_Team_Name" `
  --top-k 6 `
  --mask-batch-size 4 `
  --dtype float16
```

显存不足时：

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py --dtype float16 --mask-batch-size 1
```

只使用本地 Hugging Face 缓存：

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py `
  --hf-cache-dir D:\hf_cache\hub `
  --local-files-only
```

需要 Foldseek API 作为 3Di 备用来源时：

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py --foldseek-mode auto
```

关键输出：

| 文件 | 说明 |
|---|---|
| `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/saprot_scores.csv` | 每条标准化候选的 PLL、PLL per residue、长度等评分。 |
| `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/saprot_ranked_sequences.fa` | 按 SaProt 分数排序后的 FASTA。 |
| `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/competition_submission.csv` | 比赛提交格式候选 CSV，包含 `Team_Name,Seq_ID,Sequence`。 |

### 5. AlphaFold Server 手动结构验证

本项目已移除本地低精度结构验证脚本。SaProt 完成排序后，请直接使用更高质量的 AlphaFold Server 做最终 3D 结构验证。

推荐操作：

- 打开 `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/competition_submission.csv`。
- 使用 notebook 导出的标准化 SaProt Top 15，路径通常位于 `notebook_pipeline_run/manual_alphafold_candidates/`。
- 将序列提交到 AlphaFold Server 预测 3D 结构；导出后不要再改变长度或序列内容。
- 下载预测结构后，用 PyMOL 与 `PDB/2b3p.pdb` A 链对齐并计算 RMSD。
- 将 AlphaFold 结构质量、RMSD、发色团邻域观察和亮度/稳定性综合排序写入最终报告。

## 提交文件格式

比赛提交 CSV 应包含三列：

```csv
Team_Name,Seq_ID,Sequence
```

项目中的最终提交候选来自 SaProt 输出：

```text
notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/competition_submission.csv
```

每条序列建议满足：

- 当前主线标准化候选长度为 `238 aa`。
- 以 `M` 起始。
- 只包含标准 20 种氨基酸字母。
- 不包含终止符 `*`。
- 不在官方 `Exclusion_List.csv` 中。
- 65-67 位保持 `TYG`，并保留 sfGFP C 端 `MDELYK` 尾区。

## 端到端测试

项目包含真实端到端测试：

```text
tests/test_e2e_protein_design_pipeline.py
```

该测试会依次调用：

1. `mpnn_outputs/scripts/run_mpnn_sfgfp.py`
2. `ESM3_sfgfp_generation_package/run_esm3_agent.py`
3. `SaProt_critic_agent/run_saprot_agent.py`

由于它会调用真实 ESM-3 API 和 SaProt GPU 推理，默认跳过。要运行需显式开启：

```powershell
$env:RUN_PROTEIN_PIPELINE_E2E="1"
python -m pytest -m e2e .\tests\test_e2e_protein_design_pipeline.py -s -rs
```

运行前请确认：

- `ESM_API_KEY` 已设置或本地密钥文件可用。
- CUDA 版 PyTorch 可用，且 `torch.cuda.is_available()` 返回 `True`。
- SaProt 模型可从本地缓存加载，或允许联网下载。

## 常见问题

### ProteinMPNN 找不到模型权重

确认以下目录存在：

```text
ProteinMPNN-main/vanilla_model_weights/
```

且至少包含：

```text
v_48_020.pt
```

### Windows 下 ProteinMPNN 权重路径异常

官方脚本在 Windows 上自动推导权重路径时可能出错。本项目脚本已经显式传入：

```text
--path_to_model_weights ProteinMPNN-main/vanilla_model_weights
```

如果仍失败，优先检查当前工作目录、路径中空格和 Python 环境。

### `fixed_positions.jsonl` 中的位点编号和 PDB 编号不同

ProteinMPNN 使用链内 1-based 位置，不直接使用 PDB residue id。2B3P A 链第一个普通残基是 `SER A 2`，所以常见映射是：

```text
ProteinMPNN_position = PDB_resseq - 1
```

例如：

```text
PDB 65 -> MPNN 64
PDB 66 -> MPNN 65
PDB 67 -> MPNN 66
```

### 2B3P 中看不到普通的 65/66/67 三个发色团残基

2B3P 中成熟 GFP 发色团通常表示为异源残基：

```text
CRO A 66
```

脚本会识别 `CRO`，同时把发色团来源位点 `65/66/67` 纳入保护逻辑。

### ESM-3 没有生成足够合格序列

可以尝试：

```powershell
python .\ESM3_sfgfp_generation_package\run_esm3_agent.py `
  --num-candidates 16 `
  --temperature 0.6 `
  --max-filter-attempts 120
```

如果不强制起始 `M`，会更容易生成候选，但比赛提交前仍需人工确认：

```powershell
python .\ESM3_sfgfp_generation_package\run_esm3_agent.py --required-start ""
```

### SaProt 显存不足

降低 batch：

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py --dtype float16 --mask-batch-size 1
```

如果仍然不足，减少输入候选数量，或在更大显存 GPU 上运行。

### SaProt 模型下载慢或失败

建议提前下载模型到本地 Hugging Face 缓存，并使用：

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py `
  --hf-cache-dir D:\hf_cache\hub `
  --local-files-only
```

如果需要临时允许联网补齐缺失文件：

```powershell
python .\SaProt_critic_agent\run_saprot_agent.py --no-local-files-only
```

## 运行后生成的关键结果路径

公开发布副本默认不包含 `notebook_pipeline_run/`、`results_archive/`、`AlphaFold/` 等历史运行目录，也不包含 ESM-3 API 生成的历史 FASTA。这样可以避免公开仓库体积过大、混入过期分支结果或泄露本地运行痕迹。

下表说明复现流程会生成或可选保留的关键结果位置：

| 路径 | 公开仓库状态 | 内容 |
|---|---|---|
| `mpnn_outputs/seqs/2b3p.fa` | 已保留轻量示例 | ProteinMPNN 生成的 2B3P 候选序列，可用于快速查看格式。 |
| `ESM3_sfgfp_generation_package/esm3_candidates.fa` | 不随仓库提交 | 命令行 ESM-3 structure-only 分支输出，运行 `run_esm3_agent.py` 后生成。 |
| `notebook_pipeline_run/esm3_candidates.fa` | 运行后生成 | Notebook 跑出的 ESM-3 候选。 |
| `notebook_pipeline_run/esm3_smart_mask_outputs/` | 运行后生成 | Notebook 自动用 ProteinMPNN seed 触发的 ESM-3 Smart Mask refined 候选。 |
| `notebook_pipeline_run/brightness_first_library_v2/` | 可选生成 | brightness-first v2 parent-aware 低突变库、LightGBM/SaProt 评分和 Pareto 选择结果。 |
| `notebook_pipeline_run/brightness_first_library_v3/` | 可选生成 | mainline rescue v3 小库和 AlphaFold validation pack。 |
| `notebook_pipeline_run/brightness_local_hillclimb/` | 运行后生成 | 围绕 v2/v3 可信 seed 的 1-2 位低突变局部爬山候选。 |
| `notebook_pipeline_run/brightness_benchmark_passthrough/` | 运行后生成 | v2/v3 强对照的不可变 passthrough FASTA/manifest。 |
| `notebook_pipeline_run/alphafold_qc_frozen_pool_round1/` | 运行后生成 | frozen AF/QC parent 基准盘。 |
| `notebook_pipeline_run/brightness_local_hillclimb_round2/` | 运行后生成 | 围绕 frozen parent 的 round2 低突变小面板。 |
| `notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.fa` | 运行后生成 | ProteinMPNN、structure-only ESM-3、Smart Mask refined、brightness-first 和 round2 候选合并后的 238 aa SaProt 输入。 |
| `notebook_pipeline_run/mpnn_outputs/candidate_lineage_manifest.csv` | 运行后生成 | 标准化候选谱系记录，可追溯来源、seed、mask ratio、temperature 和 num steps。 |
| `notebook_pipeline_run/brightness_screening/brightness_lgb_scores.csv` | 运行后生成 | LightGBM 亮度预测分数表。 |
| `notebook_pipeline_run/brightness_screening/brightness_prefiltered_238aa.fa` | 运行后生成 | 进入 SaProt 的亮度 Top N 标准化 FASTA。 |
| `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/competition_submission.csv` | 运行后生成 | 当前主线的 SaProt 提交格式文件。 |
| `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/saprot_scores.csv` | 运行后生成 | 当前主线的 SaProt 分数表。 |
| `notebook_pipeline_run/selection_visualization/` | 运行后生成 | 亮度与热稳定性综合可视化 PNG/CSV。 |
| `notebook_pipeline_run/manual_alphafold_candidates/` | 运行后生成 | 从标准化 SaProt 结果导出的 AlphaFold Server 手动验证候选。 |
| `notebook_pipeline_run/saprot_outputs*/` | 运行后生成 | 历史或对照分支输出，不能直接当作最新主线结果。 |
| `results_archive/README.md` | 可选归档生成 | 归档目录说明，标注某次 run 中哪些输出是当前结果、哪些是历史残留。 |
| `basic_tutorial/competition_submission.csv` | 已保留轻量示例 | 基础教程生成的示例提交文件，不代表当前主线最终候选。 |

如果需要对照历史运行结果，请使用原始工作区或团队内部归档；公开仓库以可复现流程和必要轻量资产为主。

## 设计原则

本项目在设计 sfGFP 候选时采用以下约束：

- 发色团来源位点 `65/66/67` 永远保护，并在标准化后保持 `TYG`。
- 发色团邻域固定半径当前默认使用 `3.0 A`，避免过度锁死亮度核心外层探索位点。
- `145/148` 默认在 MPNN active-site shell 中释放，用于 F145Y 等亮度相关探索；65-67 不可释放。
- ProteinMPNN 的 D/E 酸化偏置默认降为 `0.1`，减少过强酸化带来的亮度风险；M/C 氧化/二硫键风险惩罚保持不变。
- ESM-3 Smart Mask 继续使用 brightness prior 决定 mask 位置，并用 target steering profiles 直接引导已验证亮度 motif。
- brightness-first local hill-climb 只围绕可信 seed 和 frozen parent 做低突变扩展，用于补齐生成模型没有直接优化亮度时留下的局部搜索空白。
- 当前不把 companion true-parent 修复作为主线，除非后续实验重新证明 TYG intact 后仍能保持高亮。
- 先统一到官方 sfGFP 238 aa 坐标系，再进行亮度和稳定性筛选，避免不同长度候选不可比。
- 通过 LightGBM 亮度模型减少进入 SaProt 的候选规模。
- 通过 SaProt PLL 对标准化候选做稳定性排序，并保留 Pareto tier 作为亮度/稳定性双目标选择主逻辑。
- 通过 AlphaFold Server 和 PyMOL RMSD 做最终结构复核。
- 输出严格匹配比赛提交格式。

## 后续优化方向

可以继续扩展：

- 跑完当前三个 target steering profiles 后，按 LightGBM + SaProt Pareto tier 回看哪些 motif 真正兼顾高亮和高稳定。
- 对 Smart Mask 的 `temperature`、`mask ratio`、seed 数量和每 seed 候选数做批量网格搜索。
- 对 `balanced_v2`、`high_brightness_probe`、`f145y_balanced`、`stability_guard` 做实验反馈后的 profile 收缩或组合。
- 继续优化 LightGBM 亮度预筛选阈值、特征解释和与 SaProt 排名的综合选择策略。
- 对 brightness-first v4 companion repair 分支继续做 true-parent、TYG intact 和实验可解释性复核，确认后再决定是否回到主线。
- 引入 SASA 或 DSSP，对表面残基做更精确的电荷重设计。
- 使用 FoldX、Rosetta 或本地结构预测工具复核热稳定性。
- 批量整理 AlphaFold Server 预测结果与 PyMOL RMSD 记录，便于最终报告复盘。

## 安全与提交前检查

提交代码、打包项目或共享给队友前，请检查：

- 删除或脱敏 `ESM3-API Key.txt` 等密钥文件。
- 不要提交 `.pytest_cache/`、`__pycache__/`、临时 PDB 和大型中间文件，除非确实需要复现实验。
- 确认最终 CSV 只有 `Team_Name,Seq_ID,Sequence` 三列。
- 确认 `Team_Name` 已替换为真实队名。
- 确认最终序列不包含非标准氨基酸、空格、换行或终止符。
- 对最终 Top 候选保留生成参数、SaProt 评分表、AlphaFold 结构和 PyMOL RMSD 记录，便于答辩和复盘。
