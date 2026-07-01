# SaProt Critic Agent 技术文档

## 1. 脚本目标

`run_saprot_agent.py` 是多智能体蛋白设计流程中的 Critic Agent，用于对 `esm3_candidates.fa` 中的 sfGFP 候选序列进行零样本稳定性排序。

脚本使用 Hugging Face 上的西湖大学 SaProt 模型：

```text
westlake-repl/SaProt_650M_AF2
```

核心输出位于：

```text
SaProt_critic_agent/
├── run_saprot_agent.py
├── SAPROT_AGENT_TECHNICAL_DOC.md
└── saprot_outputs/
    ├── competition_submission.csv      # 比赛提交文件，列名严格为 Team_Name, Seq_ID, Sequence
    ├── saprot_scores.csv               # 全量 PLL 打分表
    ├── saprot_ranked_sequences.fa      # 按 SaProt 分数排序后的 FASTA
    ├── foldseek_2b3p_3di.txt           # Foldseek Web API 自动获取的 3Di 缓存
    └── foldseek_ticket_*_raw.json      # Foldseek 原始返回，便于接口变动时排查
```

默认输入来自 ESM-3 生成模块：

```text
ESM3_sfgfp_generation_package/esm3_candidates.fa
```

默认结构文件来自项目根目录：

```text
2b3p.pdb
```

因此推荐目录结构为：

```text
2026Protein Design/
├── 2b3p.pdb
├── ESM3_sfgfp_generation_package/
│   └── esm3_candidates.fa
├── SaProt_critic_agent/
│   ├── run_saprot_agent.py
│   └── saprot_outputs/
└── mpnn_outputs/
```

老版本文档中提到的相对输出：

```text
saprot_outputs/
├── competition_submission.csv      # 比赛提交文件，列名严格为 Team_Name, Seq_ID, Sequence
├── saprot_scores.csv               # 全量 PLL 打分表
├── saprot_ranked_sequences.fa      # 按 SaProt 分数排序后的 FASTA
├── foldseek_2b3p_3di.txt           # Foldseek Web API 自动获取的 3Di 缓存
└── foldseek_ticket_*_raw.json      # Foldseek 原始返回，便于接口变动时排查
```

## 2. 安装环境

建议在独立 Conda 环境或 venv 中运行。Windows + NVIDIA GPU 推荐安装 CUDA 版 PyTorch，例如：

```powershell
pip install torch --index-url https://download.pytorch.org/whl/cu121
pip install transformers tqdm requests
```

确认 GPU 可用：

```powershell
python -c "import torch; print(torch.cuda.is_available()); print(torch.cuda.get_device_name(0))"
```

脚本会显式检查 CUDA，并用 `.to("cuda")` 把模型和输入张量放到 GPU 上。

## 3. Foldseek Web API 自动获取 3Di

由于 Windows 上自动编译或调用本地 Foldseek 容易失败，本脚本默认调用 Foldseek Web API 获取 `2b3p.pdb` 的 3Di 结构特征。

默认优先级：

1. 读取 `run_saprot_agent.py` 顶部的 `WT_3DI_STRING`
2. 如果为空，读取 `saprot_outputs/foldseek_2b3p_3di.txt`
3. 如果缓存不存在，自动向 `https://search.foldseek.com/api/ticket` 提交 `2b3p.pdb`
4. 轮询 `https://search.foldseek.com/api/ticket/{ticket_id}`
5. 读取 `https://search.foldseek.com/api/result/{ticket_id}/0`
6. 自动解析 3Di 字符串并缓存

最常用命令：

```powershell
python .\run_saprot_agent.py --team-name "你的队伍名"
```

自动 Foldseek API 相关参数：

```powershell
python .\run_saprot_agent.py `
  --pdb .\2b3p.pdb `
  --foldseek-timeout 900 `
  --foldseek-poll-interval 5
```

如果比赛现场网络不稳定，或你已经手动准备好缓存，可以禁用 API 自动调用：

```powershell
python .\run_saprot_agent.py --no-foldseek-api
```

手动兜底仍然保留：把 3Di 字符串填入脚本顶部：

```python
WT_3DI_STRING = "这里粘贴 2b3p.pdb 的 3Di 字符串"
```

注意：`WT_3DI_STRING` 里不能粘贴完整 PDB 文件内容。完整 PDB 会包含 `HEADER`、`ATOM`、`HETATM`、`CONECT` 等记录；3Di 字符串只是一条结构字母序列，通常由小写字母和 `#` 组成。

2B3P 的晶体结构存在缺坐标残基，并且发色团 65-67 位以 CRO 形式出现。Foldseek Web API 可能只返回有标准 CA 坐标的残基 3Di，长度短于候选序列。脚本会自动按 PDB 残基编号把这类 3Di 扩展到候选长度，缺结构的位置用 SaProt 的未知结构 token `#` 补齐。

## 4. SaProt 联合编码规则

SaProt 使用结构感知词表，每个残基对应一个二字符 token：

```text
氨基酸大写字母 + 3Di 小写字母
```

脚本中的实现与 SaProt 官方工具函数一致：

```python
combined_seq = "".join([aa + di.lower() for aa, di in zip(aa_seq, foldseek_seq)])
```

示例：

```text
AA 序列:      M E V
3Di 序列:     # v p
combined_seq: M#EvVp
```

候选序列长度必须与 Foldseek/3Di 字符串长度完全一致，否则脚本会跳过该序列并在控制台打印原因。

## 5. PLL 打分原理

脚本使用 Masked Language Modeling 计算 Pseudo-Log-Likelihood, PLL：

1. 将候选序列与 Foldseek/3Di 字符串合成为 SaProt combined sequence。
2. 每次 mask 一个结构感知 token。
3. 用 SaProt 预测被 mask 位置的原始 token。
4. 取该原始 token 的 log probability。
5. 对所有残基位置累加，得到 `PLL`。
6. 同时计算 `PLL_per_residue = PLL / length`。

排序严格使用总 `PLL` 从高到低，符合“全局分数优先”的筛选要求。脚本仍额外输出 `PLL_per_residue`，便于长度不完全一致时做人工复盘。

## 6. 运行方法

8GB 显存推荐：

```powershell
python .\run_saprot_agent.py --team-name "你的队伍名" --dtype float16 --mask-batch-size 4
```

如果遇到 CUDA out of memory：

```powershell
python .\run_saprot_agent.py --team-name "你的队伍名" --dtype float16 --mask-batch-size 1
```

自定义输入和输出目录：

```powershell
python .\run_saprot_agent.py `
  --input .\esm3_candidates.fa `
  --output-dir .\saprot_outputs `
  --team-name "你的队伍名"
```

## 7. 输出文件说明

### competition_submission.csv

比赛提交文件，只包含三列：

```text
Team_Name,Seq_ID,Sequence
```

脚本默认输出 Top 6：

```powershell
python .\run_saprot_agent.py --top-k 6
```

### saprot_scores.csv

完整打分表，包含：

```text
Rank, Seq_ID, PLL, PLL_per_residue, Length, Sequence, Description
```

建议团队讨论时主要看 `Rank`、`PLL`、`PLL_per_residue` 和序列本身。

### saprot_ranked_sequences.fa

按 SaProt 分数从高到低排序的 FASTA，方便继续接入 AlphaFold、ESMFold、ProteinMPNN 复核或人工检查。

## 8. 方法局限

本脚本复用 `2b3p.pdb` 的 3Di 字符串。该策略适合 ESM-3 在同一 sfGFP 骨架附近生成的候选序列，但有几个边界：

- 如果候选序列发生大插入或大删除，长度不一致时不能直接打分。
- 如果候选序列导致骨架明显改变，复用 WT 3Di 会低估结构变化。
- PLL 是语言模型兼容性分数，不替代 AlphaFold/ESMFold 结构预测、Rosetta 能量评估或实验验证。

推荐后续流程：

```text
ESM-3 生成候选
-> Foldseek Web API 获取 2b3p 3Di
-> SaProt PLL 快速排序
-> Top 序列做 AlphaFold/ESMFold 结构复核
-> 检查 chromophore 相关位点与 beta-barrel 完整性
-> 选择最终实验候选
```
