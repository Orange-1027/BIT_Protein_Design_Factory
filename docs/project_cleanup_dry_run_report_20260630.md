# 项目文件整理干跑清单（2026-06-30）

本报告只用于人工复核，不执行删除、移动或覆盖操作。分类依据来自 `git status --short`、`git clean -nd`、`git clean -ndX`、文件名模式和目录体积盘点。

## 摘要

- 当前分支：`refactor-safe-cleanup`
- 当前已有未提交 tracked 修改：5 个文件，均不列入删除候选
- 备份删除候选：34 个文件，约 11.35 MB
- 大目录策略：本轮保留目录本体，仅标记其中明确的 `.bak*` 备份文件
- 未跟踪源码、文档、PDB、题目材料：全部列入 `KEEP_REVIEW_LATER`

## DELETE_CANDIDATE_BACKUP

这些文件符合“旧备份全删”的候选规则：文件名匹配 `.bak*`，或位于 `backups/` 目录中。它们只是候选清单，本报告不删除它们。

```text
multi_agent_protein_design_pipeline.ipynb.bak_20260630_204035
scripts/analyze_round2_pareto.py.bak_20260630_212605
brightness_first_library_tools/analyze_alphafold_structures.py.20260630_123321.bak
brightness_first_library_tools/build_brightness_first_library.py.20260630_012352.bak
brightness_first_library_tools/score_brightness_first_library.py.20260630_015358.bak
brightness_first_library_tools/select_brightness_first_pareto.py.20260630_015358.bak
brightness_first_library_tools/tests/test_brightness_first_library.py.20260630_012352.bak
brightness_first_library_tools/tests/test_brightness_first_library.py.20260630_015358.bak
brightness_first_library_tools/tests/test_brightness_first_library.py.20260630_120911.bak
backups/file_organization_report.txt
backups/multi_agent_protein_design_pipeline_before_clear_outputs_20260629_125433.ipynb
backups/brightness_first_archive_parent_backups/build_brightness_first_library.py.bak_20260630_000308
backups/brightness_first_archive_parent_backups/test_brightness_first_library.py.bak_20260630_000308
backups/brightness_first_library_test_backups/test_baseline_snapshots.py.bak_20260629_235825
backups/brightness_first_library_test_backups/test_output_contracts.py.bak_20260629_235825
backups/brightness_first_library_test_backups/test_result_io.py.bak_20260629_235825
backups/file_organization_20260630_192341/multi_agent_protein_design_pipeline.ipynb.bak
backups/file_organization_20260630_192341/path_config.py.bak
backups/file_organization_20260630_192341/run_partner_top100_saprot_selection.py.bak
backups/notebook_backups/multi_agent_protein_design_pipeline.ipynb.bak_20260630_150044
backups/notebook_backups/multi_agent_protein_design_pipeline.ipynb.bak_20260630_150131
backups/notebook_backups/multi_agent_protein_design_pipeline.ipynb.bak_20260630_182636
notebook_pipeline_run/mpnn_outputs/aligned_unified_sfgfp_238aa.manifest.csv.phase3.bak
notebook_pipeline_run/mpnn_outputs/candidate_lineage_manifest.csv.phase3.bak
notebook_pipeline_run/brightness_local_hillclimb_round2/round2_brightness_saprot_merged.csv.bak_20260630_212654
notebook_pipeline_run/brightness_local_hillclimb_round2/round2_pareto_ranked.csv.bak_20260630_212654
notebook_pipeline_run/brightness_local_hillclimb_round2/round2_scoring_summary.md.bak_20260630_212656
notebook_pipeline_run/brightness_local_hillclimb_round2/round2_source_group_summary.csv.bak_20260630_212654
notebook_pipeline_run/round2_global_pareto_analysis/round2_global_merged.csv.bak_20260630_212655
notebook_pipeline_run/round2_global_pareto_analysis/round2_global_pareto_ranked.csv.bak_20260630_212655
notebook_pipeline_run/round2_global_pareto_analysis/round2_global_source_group_summary.csv.bak_20260630_212655
notebook_pipeline_run/round2_global_pareto_analysis/round2_recommended_af_qc_candidates.csv.bak_20260630_212655
notebook_pipeline_run/round2_global_pareto_analysis/round2_recommended_af_qc_candidates.fa.bak_20260630_212655
notebook_pipeline_run/round2_global_pareto_analysis/round2_vs_benchmark_decision_summary.md.bak_20260630_212656
```

## DELETE_CANDIDATE_CACHE

这些目录是缓存候选，通常可以再生成。本报告只列出，不清理。

```text
.pytest_cache/
__pycache__/
tests/__pycache__/
scripts/__pycache__/
ESM3_sfgfp_generation_package/__pycache__/
SaProt_critic_agent/__pycache__/
brightness_first_library_tools/__pycache__/
brightness_first_library_tools/tests/__pycache__/
```

## KEEP_LARGE_DIR

这些目录占空间较多，但按本轮策略保留目录本体。后续如果要释放空间，应单独确认。

```text
notebook_pipeline_run/      294.30 MB
external_resources/         200.74 MB
ProteinMPNN-main/            95.04 MB
results_archive/             46.28 MB
题目材料/                    38.35 MB
basic_tutorial/              35.73 MB
AlphaFold/                   26.03 MB
brightness_lgb/              11.52 MB
backups/                      5.43 MB
```

## KEEP_REVIEW_LATER

这些文件或目录是未跟踪内容，但可能包含近期实验成果、文档、题目材料或可复用工具。不要用 `git clean -fd` 直接清理。

```text
.agents/
ESM3_sfgfp_generation_package/2b3p.pdb
ESM3_sfgfp_generation_package/ESM3_AGENT_TECHNICAL_DOC.md
ESM3_sfgfp_generation_package/README_RUN.md
ESM3_sfgfp_generation_package/run_saprot_agent.py
PDB/5JZK.pdb
SaProt_critic_agent/README_RUN_SAPROT.md
SaProt_critic_agent/SAPROT_AGENT_TECHNICAL_DOC.md
basic_tutorial/
brightness_first_library_tools/
mpnn_outputs/docs/
pipeline_brightness_benchmark_passthrough.py
pipeline_brightness_local_hillclimb.py
pipeline_brightness_local_hillclimb_round2.py
pipeline_brightness_top700_saprot_analysis.py
pipeline_freeze_alphafold_qc_pool.py
run_partner_top100_saprot_selection.py
scripts/analyze_round2_pareto.py
scripts/organize_project_files.py
tools/
题目材料/2026Protein Design in Synbio challenges.pdf
题目材料/Basic Tutorial on Protein Design.ipynb
```

## 当前 tracked 修改（保留）

这些是当前工作区已有修改，不属于本轮清理对象。

```text
multi_agent_protein_design_pipeline.ipynb
path_config.py
tests/test_baseline_snapshots.py
tests/test_output_contracts.py
tests/test_result_io.py
```

## 后续建议

1. 如果只想减少视觉混乱，可先删除 `DELETE_CANDIDATE_BACKUP`。
2. 如果只想释放少量安全空间，可再删除 `DELETE_CANDIDATE_CACHE`。
3. 如果要显著释放空间，再单独复核 `KEEP_LARGE_DIR`，优先判断 `notebook_pipeline_run/`、`external_resources/`、`ProteinMPNN-main/` 是否可重建或已另行归档。
4. 在任何实际删除前，先确认 `KEEP_REVIEW_LATER` 中哪些文件需要加入 git、移动到文档目录或归档。
