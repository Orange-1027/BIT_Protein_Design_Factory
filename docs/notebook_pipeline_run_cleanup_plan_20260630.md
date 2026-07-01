# notebook_pipeline_run 整理建议（2026-06-30）

本报告是只读盘点结果，不代表已经移动或删除 `notebook_pipeline_run/` 中的文件。当前目录约 623 个文件、289.82 MB。

## 主要结论

- 最大空间来自少数历史实验 CSV：`brightness_first_library/`、`companion_lineage_attrition_v5/`、`true_companion_parent_audit/` 三类合计约 237 MB。
- 大量小目录不是空间问题，而是视觉混乱：`saprot_outputs*`、`*_probe`、旧 smoke 测试目录、`manual_alphafold_candidates` 等可以合并归档。
- 许多目录名被 notebook、`path_config.py`、`scripts/analyze_round2_pareto.py`、`brightness_first_library_tools/*.py` 硬编码引用。直接重命名活目录会导致现有 notebook 或脚本找不到文件。
- 推荐先做“保守整理”：删除明确可再生成/无价值的小诊断目录，归档历史大实验，保留当前主线目录名。

## 建议立即删除

这些目录/文件体积小、属于诊断或 smoke test，中长期复现价值较低。删除它们主要减少视觉混乱，释放空间不多。

```text
notebook_pipeline_run/wt_sfgfp_probe/
notebook_pipeline_run/avGFP_probe/
notebook_pipeline_run/旧 smoke 测试目录/
```

可选删除：

```text
notebook_pipeline_run/esm3_smart_mask_outputs/
```

说明：`esm3_smart_mask_outputs/` 有 302 个小 FASTA/CSV 文件但只有约 0.42 MB。如果后续还要追溯每个 seed 的 ESM-3 输出，建议归档而不是删除。

## 建议归档或合并

这些不是垃圾，但应该从主运行目录移走，放到统一归档目录，降低 `notebook_pipeline_run/` 顶层混乱。

推荐目标结构：

```text
notebook_pipeline_run/_archive/
  diagnostics/
    wt_sfgfp_probe/
    avGFP_probe/
    old_smoke_test/
    partner_top100_saprot_pll_20260630_004648/
  historical_brightness/
    brightness_first_library/
    brightness_first_library_v2/
  audits/
    true_companion_parent_audit/
    true_companion_tyg_restoration_audit/
    companion_lineage_attrition_v5/
  exploratory_round2/
    brightness_local_hillclimb/
    brightness_local_hillclimb_round2/
    brightness_benchmark_passthrough/
    alphafold_qc_frozen_pool_round1/
```

推荐只保留在顶层的当前主线目录：

```text
notebook_pipeline_run/inputs/
notebook_pipeline_run/mpnn_outputs/
notebook_pipeline_run/esm3_candidates.fa
notebook_pipeline_run/brightness_screening/
notebook_pipeline_run/saprot_outputs_standardized_238_brightness_prefiltered/
notebook_pipeline_run/saprot_outputs_standardized_238_smartmask/
notebook_pipeline_run/saprot_top700_brightness_prefiltered/
notebook_pipeline_run/round2_global_pareto_analysis/
notebook_pipeline_run/manual_alphafold_candidates/
notebook_pipeline_run/selection_visualization/
notebook_pipeline_run/brightness_first_library_v3/
notebook_pipeline_run/brightness_first_library_v4/
```

## 省空间候选

这些目录最占空间，但删除前建议确认是否已归档到 `results_archive/` 或还要继续分析。

```text
notebook_pipeline_run/brightness_first_library/             96.36 MB
notebook_pipeline_run/companion_lineage_attrition_v5/       79.72 MB
notebook_pipeline_run/true_companion_parent_audit/          61.36 MB
notebook_pipeline_run/brightness_first_library_v3/          25.95 MB
notebook_pipeline_run/brightness_first_library_v2/          10.36 MB
```

保守建议：

- `brightness_first_library/`：旧 v1 大库，若 v2/v3/v4 已成为主线，可移入 `_archive/historical_brightness/`；确认不再需要后再删除。
- `companion_lineage_attrition_v5/`：审计中间表很大，建议保留 `.md` 总结和小型 summary CSV，删除或压缩两个大 CSV。
- `true_companion_parent_audit/`：10 万行候选和 core site 大表占 61 MB，建议归档压缩；若只需要结论，可保留 `true_companion_parent_audit_summary.md` 和 top20 FASTA。
- `brightness_first_library_v3/alphafold_validation_pack/`：包含 AlphaFold Server 结果，建议保留，不建议自动删除。

## 可合并但不建议直接重命名的目录

这些目录功能相近，但当前代码/Notebook 有硬编码引用，不能简单改名。

```text
saprot_outputs/
saprot_outputs_standardized_238/
saprot_outputs_standardized_238_brightness_prefiltered/
saprot_outputs_standardized_238_smartmask/
brightness_first_library/*/saprot_outputs*/
partner_top100_saprot_pll_20260630_004648/saprot_raw/
partner_top100_saprot_pll_20260630_004648/saprot_repaired/
```

建议后续做法：

1. 当前活目录保持原路径。
2. 历史或诊断 SaProt 输出移动到 `_archive/saprot_runs/`。
3. 若要彻底改结构，需要同步修改 `path_config.py`、notebook 中的路径说明和相关工具脚本。

## 重复文件观察

以下文件内容完全相同，但删除收益小；除非先确认下游引用，否则不建议直接删。

```text
notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.manifest.csv
notebook_pipeline_run/mpnn_outputs/candidate_lineage_manifest.csv

notebook_pipeline_run/round2_global_pareto_analysis/round2_global_merged.csv
notebook_pipeline_run/round2_global_pareto_analysis/round2_global_pareto_ranked.csv

notebook_pipeline_run/brightness_first_library_v4/brightness_first_v4_all_candidates.csv
notebook_pipeline_run/brightness_first_library_v4/brightness_first_v4_manifest.csv
```

## 推荐执行顺序

1. 先移动诊断类小目录到 `_archive/diagnostics/`，或直接删除 `wt_sfgfp_probe/`、`avGFP_probe/` 和旧 smoke 测试目录。
2. 将 `brightness_first_library/`、`brightness_first_library_v2/` 移到 `_archive/historical_brightness/`，保留 v3/v4 在顶层。
3. 将审计类目录移到 `_archive/audits/`；若要释放空间，再单独删除或压缩其中大 CSV。
4. 暂不改 `path_config.py` 和主 notebook 路径，避免当前工作区已有修改被扩大。
5. 整理后运行 `git status --short` 和 `python scripts/check_chinese_comments_encoding.py --root .` 验证范围和编码。
