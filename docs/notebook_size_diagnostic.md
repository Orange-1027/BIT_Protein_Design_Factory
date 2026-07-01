# Notebook 体积诊断报告

本报告只记录当前 `multi_agent_protein_design_pipeline.ipynb` 的体积状态，未清空输出、未重写 Notebook、未改变任何流程逻辑。

## 当前摘要

- Notebook 文件：`multi_agent_protein_design_pipeline.ipynb`
- Cell 数量：34
- 源码行数：1762
- 保存输出字符数：约 2,198,958
- 文件大小：约 2.65 MB

## 输出最大的 Cell

| Cell | 类型 | 源码行数 | 输出对象数 | 输出字符数 | 开头 |
| --- | --- | ---: | ---: | ---: | --- |
| 16 | code | 92 | 1 | 1,640,309 | `from pipelines.pipeline_smartmask import (` |
| 26 | code | 390 | 3 | 362,699 | `# 综合可视化：同时查看 LightGBM 亮度预测和 SaProt 热稳定性评分。` |
| 14 | code | 20 | 1 | 76,158 | `# ESM-3 structure-only 输入：RUN_DIR/2b3p.pdb` |
| 18 | code | 106 | 1 | 69,999 | `# Pre-scoring standardization: every SaProt input sequence must be 238-aa sfGFP.` |
| 22 | code | 24 | 1 | 18,816 | `# SaProt 输入：统一标准化后的 238 aa sfGFP FASTA。` |
| 11 | code | 39 | 1 | 13,456 | `# ProteinMPNN 输入：RUN_PDBS 中的单模板 PDB` |
| 20 | code | 232 | 4 | 9,972 | `# LightGBM 亮度预测预筛选：只改变后续 SaProt 输入，不改变 ESM-3 生成逻辑。` |

## 诊断结论

- Cell 16 保存了大量 Smart Mask 长命令、绝对路径和逐 seed 日志，是 Notebook 体积膨胀的主要来源。
- Cell 26 保存了可视化表格和图形输出，也明显增大 Notebook。
- 当前 Notebook 日志中能看到本机绝对路径和“从密钥文件读取 API Key”的提示；未发现密钥明文输出，但公开共享前仍建议清理输出。

## 后续建议

- 第 3 阶段再处理输出清理；本阶段不要直接清空 Notebook。
- 清理前先备份 Notebook，例如复制为带时间戳的 `.ipynb.bak`。
- 可选方案一：使用 `jupyter nbconvert --clear-output --inplace multi_agent_protein_design_pipeline.ipynb`。
- 可选方案二：使用 UTF-8 Python 脚本读取 JSON，清空每个 cell 的 `outputs` 和 `execution_count`，并用 `ensure_ascii=False` 写回。
- 清理输出后继续保留 Notebook 作为参数配置、流程调用和关键结果展示入口。
