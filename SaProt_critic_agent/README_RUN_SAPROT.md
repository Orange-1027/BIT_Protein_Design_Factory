# SaProt Critic Agent 独立运行说明

本目录是独立的 SaProt 稳定性评估模块，用于在 ESM-3 / ProteinMPNN 产生候选序列后进行全局 PLL 排序。

## 快速运行

在本目录打开 PowerShell：

```powershell
pip install transformers tqdm requests
python .\run_saprot_agent.py --team-name "你的队伍名"
```

如果使用 CUDA 版 PyTorch：

```powershell
pip install torch --index-url https://download.pytorch.org/whl/cu121
```

默认读取：

```text
../ESM3_sfgfp_generation_package/esm3_candidates.fa
../2b3p.pdb
```

默认输出：

```text
saprot_outputs/competition_submission.csv
saprot_outputs/saprot_scores.csv
saprot_outputs/saprot_ranked_sequences.fa
```

## 常用参数

8GB 显存推荐：

```powershell
python .\run_saprot_agent.py --dtype float16 --mask-batch-size 4
```

显存不足时：

```powershell
python .\run_saprot_agent.py --dtype float16 --mask-batch-size 1
```

指定其他候选序列：

```powershell
python .\run_saprot_agent.py --input ..\mpnn_outputs\candidates.fa
```

禁用 Foldseek Web API，只使用本地缓存或手填 `WT_3DI_STRING`：

```powershell
python .\run_saprot_agent.py --no-foldseek-api
```

## 本地 SaProt 缓存

如果已经把 `westlake-repl/SaProt_650M_AF2` 下载到 `D:\hf_cache\hub`，脚本会自动使用该目录，并默认只从本地缓存加载模型，不再尝试联网下载。

也可以显式指定：

```powershell
python .\run_saprot_agent.py --hf-cache-dir D:\hf_cache\hub --local-files-only
```

如果需要临时允许 Hugging Face 联网补文件：

```powershell
python .\run_saprot_agent.py --hf-cache-dir D:\hf_cache\hub --no-local-files-only
```
