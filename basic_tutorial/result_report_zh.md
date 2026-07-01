# 本次生成结果说明

## 1. 结论摘要
- 本次最终提交序列的设计底盘：`sfGFP`。
- 训练数据来源：`GFP_data.xlsx` 的 brightness sheet，使用类型：amacGFP, avGFP, cgreGFP, ppluGFP。
- 最终提交文件：`competition_submission.csv`。
- 候选排序文件：`ranked_sfGFP_candidates.csv`。
- 提交校验状态：通过；共 6 条序列。

## 2. 当前 agent 架构
- 主 agent：Codex，在本地工作区读写 notebook、运行 Python 验证、生成结果文件。
- 数据处理模块：读取 FASTA、Excel、CSV，解析突变字符串，自动推断突变编号到完整序列的偏移。
- 建模模块：用本地 scikit-learn RandomForestRegressor 学习亮度排序特征，不依赖在线下载模型权重。
- 设计模块：从训练数据中提取经验突变池，再筛选为与 sfGFP 参考残基兼容的突变组合。
- 验证模块：检查模板列、行数、Seq_ID、长度、标准氨基酸、重复、排除名单、训练集重复和突变数。
- 导出模块：写出 competition CSV、候选排序 CSV 和本中文说明文档。

## 3. 用户提出的 agent/流程要求落实情况
- 以今年对照 sfGFP 作为最终设计底盘：已实现：所有 final/submission 序列均从 sfGFP 参考序列突变得到
- 继续使用 GFP_data.xlsx 训练本地排序模型：已实现：使用 avGFP/amacGFP/cgreGFP/ppluGFP 全部可解析亮度数据
- 生成并排序候选序列：已实现：生成 20,000 条 sfGFP-backbone 候选并按模型分数排序
- 过滤 Exclusion_List.csv：已实现：剔除 1 条官方排除序列
- 导出 submission_template.csv 格式：已实现：导出 competition_submission.csv，列为 ['Team_Name', 'Seq_ID', 'Sequence']
- 每次生成结果附中文说明文档：已实现：导出 result_report_zh.md

## 4. 本次关键指标
- 清洗后训练行数：141,144
- 训练类型分布：{'avGFP': 51715, 'amacGFP': 33511, 'ppluGFP': 31402, 'cgreGFP': 24516}
- 验证集 R2：0.9073
- 验证集 MAE：0.1601
- sfGFP 兼容突变池大小：737
- 生成候选数：20,000
- 可提交候选数：19,999

## 5. 注意事项
- 当前数据包没有 sfGFP 实测亮度训练行，因此模型分数应理解为本地经验排序分数，而不是严格校准的 sfGFP 实验亮度。
- 正式提交前请把 notebook 第一节中的 `TEAM_NAME` 改为真实队名。
