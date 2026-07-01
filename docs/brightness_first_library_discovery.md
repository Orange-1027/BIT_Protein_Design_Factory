# brightness-first library 发现过程说明

本文档说明 brightness-first library 如何从探索性候选库发展为当前 notebook 主线中的低突变分支。它记录的是发现逻辑、筛选证据和复现入口；历史运行输出默认不随公开仓库提交。

## 1. 为什么需要 brightness-first

ProteinMPNN 和 ESM-3 能快速扩展结构合理的 sfGFP 候选，但它们本身没有直接优化亮度。项目中已有的 LightGBM 亮度模型可以用 ESM2-t6 mean-pooled embedding 加突变特征快速预估亮度，因此我们把它作为低成本前置筛选器，用来发现“离可信 parent 很近、但亮度可能更好”的局部突变组合。

这一分支的目标不是替代 SaProt 或 AlphaFold，而是在进入 SaProt 前补齐一批低突变、高亮概率、可追溯来源明确的 238 aa 候选。

## 2. v2 parent-aware brightness-first library

v2 库从四类 parent 出发：sfGFP reference、当前主线或历史归档中的高稳定候选、可选 companion 高亮候选，以及保留约束后的历史优选序列。脚本会先把 parent 标准化到 238 aa，恢复 N 端 M、65-67 位 TYG 和 C 端 MDELYK，再围绕亮度相关位点做低突变组合。

主要约束：

- 65-67 位 TYG 不可破坏。
- 输出必须是 238 aa 标准化序列。
- sfGFP parent、mainline/archive parent 和 companion parent 使用不同的新增突变上限。
- companion parent 保留自身身份，不误标为 avGFP 或 sfGFP。
- 所有候选写入 metadata，记录 parent_id、parent_source、parent_type、generated_strategy 和 mutations_from_parent。

常用入口：

```powershell
python .\brightness_first_library_tools\build_brightness_first_library.py
python .\brightness_first_library_tools\score_brightness_first_library.py
python .\brightness_first_library_tools\select_brightness_first_pareto.py
python .\brightness_first_library_tools\export_brightness_first_v2_alphafold_pack.py
```

v2 阶段用于 AlphaFold pack 和后续 benchmark 的代表性候选包括 `brightness_first_v2_000013`、`brightness_first_v2_000035`、`brightness_first_v2_000068`、`brightness_first_v2_000715`，以及稳定性/亮度平衡较好的其它 v2 候选。

## 3. v3 mainline rescue

v3 的目的不是重新生成大库，而是围绕 v2 收敛出的主线候选做更保守的 rescue 小库。它保留 `brightness_first_v2_000715` 等关键 seed，并要求每条候选相对 parent 的新增突变数不超过 4。测试中也明确检查 v3 不写回 v1/v2 输出目录，不把 companion 来源混入 mainline rescue。

常用入口：

```powershell
python .\brightness_first_library_tools\build_mainline_rescue_v3_library.py
python .\brightness_first_library_tools\prepare_alphafold_validation_assets.py
```

v3 输出用于形成后续 notebook 主线的可信 seed 和 AlphaFold validation pack，例如 `mainline_rescue_v3_000014`。

## 4. companion 与 v4 审计结论

v4 继续探索 companion high-bright parent 的修复潜力，但后续审计发现 companion 分支需要更谨慎处理：部分候选更像是经过谱系筛选后留下的 surviving lineage，而不是可以直接当作 true high-bright parent 的原始序列。为了避免把不确定来源强行并入主线，当前 README 和 notebook 不把 companion true-parent repair 作为默认主线。

相关审计入口：

```powershell
python .\brightness_first_library_tools\audit_true_companion_parents.py
python .\brightness_first_library_tools\audit_companion_lineage_attrition_v5.py
python .\brightness_first_library_tools\audit_true_companion_tyg_restoration.py
python .\brightness_first_library_tools\build_brightness_first_v4_core_steering_library.py
```

当前决策是：v4 companion repair 保留为未来实验方向，只有在 true-parent、TYG intact 和实验解释都更清楚后才回到主线。

## 5. 接入 notebook 主线的低突变分支

notebook 中第 8 组模块把 discovery 结果整理成四个可复现分支：

| 模块 | 脚本 | 作用 |
|---|---|---|
| 8.1 local hill-climb | `pipelines/pipeline_brightness_local_hillclimb.py` | 从 v2/v3 可信 seed 读取 parent，围绕亮度位点追加 1-2 位低突变。 |
| 8.2 benchmark passthrough | `pipelines/pipeline_brightness_benchmark_passthrough.py` | 把 v2/v3 强对照原样纳入候选池，不突变、不重排、不重新标准化。 |
| 8.3 frozen pool | `pipelines/pipeline_freeze_alphafold_qc_pool.py` | 冻结已通过结构/QC 的 benchmark/local 候选，作为 round2 parent。 |
| 8.4 round2 local hill-climb | `pipelines/pipeline_brightness_local_hillclimb_round2.py` | 围绕 frozen parent 做最多 1000 条低突变小面板。 |

这些脚本只生成 FASTA、manifest 和 summary，不调用 ProteinMPNN、ESM-3、SaProt 或 AlphaFold。所有候选随后在第 9 节统一进入 238 aa 标准化，再交给 LightGBM 和 SaProt。

## 6. 输出与公开仓库策略

公开仓库保留源码、模型说明和轻量示例，不提交历史运行大目录。复现时会生成或可选恢复以下目录：

| 路径 | 用途 |
|---|---|
| `notebook_pipeline_run/brightness_first_library_v2/` | v2 低突变库、亮度分数、SaProt 分数、Pareto 结果。 |
| `notebook_pipeline_run/brightness_first_library_v3/` | mainline rescue 小库和 AlphaFold validation pack。 |
| `notebook_pipeline_run/brightness_first_library_v4/` | companion/core steering 探索结果，当前不作为默认主线。 |
| `notebook_pipeline_run/brightness_local_hillclimb/` | 当前主线接入的低突变候选。 |
| `notebook_pipeline_run/brightness_benchmark_passthrough/` | 不可变 benchmark 对照。 |
| `notebook_pipeline_run/alphafold_qc_frozen_pool_round1/` | frozen AF/QC parent 基准盘。 |
| `notebook_pipeline_run/brightness_local_hillclimb_round2/` | round2 低突变小面板。 |

公开上传前仍需确认 `.env`、ESM-3 API Key、Hugging Face token、本地缓存和 AlphaFold 手动下载结果没有进入 Git 暂存区。

## 7. 当前主线结论

当前主线采用 v2/v3 可信低突变候选、benchmark passthrough、frozen pool 和 round2 local hill-climb 作为候选来源之一；所有来源必须经过统一 238 aa 标准化、LightGBM 亮度预筛、SaProt PLL 稳定性评分、Pareto tier 综合排序和 AlphaFold Server 手动结构验证。这样做的核心好处是保持候选可追溯、低突变、亮度导向明确，同时不破坏“SaProt 打分序列 == AlphaFold/提交导出序列”这个提交不变量。
