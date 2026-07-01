# 外部模型与数据资产说明

本仓库保留项目源码、Notebook、PDB 模板、官方小材料和项目内亮度模型。密钥、运行缓存、历史输出和外部大模型不提交到公开仓库。

## 已随仓库保留

| 路径 | 用途 |
|---|---|
| `PDB/2b3p.pdb` | sfGFP 结构模板，ProteinMPNN、ESM-3 和 SaProt 流程共用。 |
| `题目材料/` | 官方题目 PDF、提交模板、GFP 序列资料和排除列表。 |
| `brightness_lgb/brightness_lgb.pkl` | LightGBM 亮度预筛选模型，用于 SaProt 前的候选缩小。 |
| `mpnn_outputs/scripts/run_mpnn_sfgfp.py` | 本项目的 ProteinMPNN 调用封装。 |

## 需要本地准备

### ProteinMPNN

仓库不直接提交 `ProteinMPNN-main/`。复现时请在仓库根目录准备官方 ProteinMPNN 代码和权重：

```powershell
git clone https://github.com/dauparas/ProteinMPNN.git ProteinMPNN-main
```

确认以下文件存在：

```text
ProteinMPNN-main/protein_mpnn_run.py
ProteinMPNN-main/vanilla_model_weights/v_48_020.pt
```

### SaProt

SaProt 默认模型为 `westlake-repl/SaProt_650M_AF2`。建议提前下载到 Hugging Face 缓存，并用 `SAPROT_HF_CACHE_DIR` 指向缓存目录：

```powershell
hf download westlake-repl/SaProt_650M_AF2 --cache-dir D:\hf_cache\hub
$env:SAPROT_HF_CACHE_DIR="D:\hf_cache\hub"
```

### ESM-3 Forge API

ESM-3 生成脚本只从环境变量或本地未提交密钥文件读取 API Key。公开仓库不要提交任何真实密钥：

```powershell
$env:ESM_API_KEY="your_esm_forge_api_key"
```

### 运行输出

`notebook_pipeline_run/`、`results_archive/`、`AlphaFold/` 和 `saprot_outputs*/` 都是可重新生成的运行输出，默认由 `.gitignore` 排除。
