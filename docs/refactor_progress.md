# 安全重构进度记录

本文档用于重新开启 Codex 对话时快速接续当前蛋白质设计比赛项目的安全重构状态。

## 1. 当前分支名称

`refactor-safe-cleanup`

## 2. 当前安全重构目标

在不改变 ProteinMPNN、ESM-3、Smart Mask、LightGBM brightness prior、SaProt PLL、标准化到 238 aa、排序和 AlphaFold 导出等核心算法逻辑的前提下，分小步提升项目的可维护性、可观测性和接续安全性。

当前重构重点是：

- 集中路径配置，减少 Notebook 和测试中的硬编码路径。
- 抽取通用结果 IO 工具，复用 FASTA / CSV 读取、行数统计、列名展示、Top ID 展示和序列长度分布检查。
- 保持 Notebook 输出为空，避免大输出污染版本历史。
- 通过测试和编码检查确认低风险改动没有影响主线结果契约。

## 3. 已完成 commit 列表

- `74155ae` baseline: current working protein design pipeline before safe refactor
- `1b6d9ce` fix: record brightness prior mask indices in smart mask manifest
- `7e26cb55b3271b5ada0a54173e4b5bb1d7ce1168` chore: clear notebook outputs without changing source
- `b1a9fb979dcbf955fdbbb8ab0f542cb9447f087b` refactor: add centralized path configuration
- `d9a231357d755b3191286d873905413ffe15343c` refactor: use centralized paths in notebook config
- `a633307eabeafe7fff1cb96f8ecfd5480b304f2e` refactor: add shared result IO utilities
- `a7b647cdcb1317e2bcb32657d2d58e51275bb2a8` refactor: reuse shared result IO utilities in tests
- `bd5bd557bf64027a17f81fb12e1f3e91e6f4985c` refactor: reuse result IO utilities in notebook checks
- `a26d1c997f594f25526b3206943825ef55af28a9` docs: record safe refactor progress

本文件已记录到文档初始提交 `a26d1c997f594f25526b3206943825ef55af28a9`。后续若仅为记录最新文档提交而再次提交，会形成递归更新；收尾时以 `git log --oneline` 为准。

## 4. 当前测试状态

- `python -m pytest -m "not e2e" -q` -> `47 passed, 1 deselected`
- `python scripts/check_chinese_comments_encoding.py` -> 通过

## 5. 已建立的保护机制

- 已有 baseline commit，可用于对照安全重构前状态。
- 已切换到安全重构分支 `refactor-safe-cleanup`。
- `.gitignore` 已排除运行结果目录、缓存、密钥、大模型和备份文件。
- Notebook 输出已清空，源码保留。
- 关键结果文件仍保存在磁盘，但不纳入本轮重构修改范围。
- `path_config.py` 已集中声明项目路径和主线输出路径。
- `result_io.py` 已提供通用 FASTA / CSV 轻量读写和检查工具。
- 测试已覆盖 CSV 列名、行数、Top ID、FASTA 长度分布、238 aa 约束、brightness prior 字段等结果契约。
- 每个低风险改动后运行非 e2e 测试和中文编码检查。

## 6. 当前主线结果文件

- `notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.fa`
- `notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.manifest.csv`
- `notebook_pipeline_run/mpnn_outputs/candidate_lineage_manifest.csv`
- `notebook_pipeline_run/brightness_stability_selection.csv`
- `notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/saprot_scores.csv`

特别注意：当前 SaProt 主线目录是：

```text
notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/
```

不要误改成旧目录：

```text
notebook_pipeline_run/saprot_outputs_standardized_238/
```

## 7. 当前禁止修改的高风险逻辑

- 不要改 ProteinMPNN 调用参数。
- 不要改 ESM-3 调用逻辑。
- 不要改 Smart Mask mask 选择逻辑。
- 不要改 brightness prior 权重。
- 不要改 SaProt PLL 评分。
- 不要改标准化到 238 aa 的逻辑。
- 不要改 TYG 恢复、C 端恢复、固定点映射。
- 不要改排序逻辑。
- 不要重新跑 ProteinMPNN、SaProt、AlphaFold、ESM-3 API。
- 不要修改任何 CSV / FASTA / manifest 结果文件。
- 不要清空或删除历史结果。
- 不要大规模重构 Notebook。
- 不要一次性替换业务脚本中的 IO 逻辑。

## 8. 下一步建议任务

- 继续保持单次小提交，只做低风险、可验证的重构。
- 优先补充文档、测试断言或纯检查逻辑复用，避免触碰生成流程。
- 如需继续复用 `result_io.py`，只在结果预览、检查和测试辅助代码中逐点替换。
- 后续可以单独评估 Notebook 中历史 fallback 路径是否需要统一到 brightness prefiltered 主线；这应作为独立任务处理，并先写清楚风险边界。
- 每次改动后都运行：
  - `python -m pytest -m "not e2e" -q`
  - `python scripts/check_chinese_comments_encoding.py`

## 9. 给未来 Codex 的注意事项

- 先读本文件和最近几条 commit，再接续任务；不要重新大规模审查全部项目。
- 任何修改前先确认 `git status`，只 stage 本轮明确允许的文件。
- 当前工作区可能存在未跟踪资料或脚本，除非用户明确要求，不要删除、移动或提交它们。
- 本项目包含中文路径、中文注释和中文文档；所有文本读写必须显式使用 UTF-8。
- 修改 `.ipynb` 时优先用 Python `json` 模块，`ensure_ascii=False`，并确认 cell 数、outputs 和 execution_count 没有意外变化。
- 修改后检查是否出现替换符、连续四个问号、拉丁扩展误解码字符或明显乱码。
- 不要把当前 SaProt 主线误退回 `saprot_outputs_standardized_238/`。
- 不要为了重构而重跑高成本模型或覆盖结果文件。
