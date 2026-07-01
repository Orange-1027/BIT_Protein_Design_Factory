# run_mpnn_sfgfp.py 技术文档

## 1. 文档目的

本文档说明 `run_mpnn_sfgfp.py` 的设计目标、运行环境、核心算法、输入输出文件、ProteinMPNN 参数、编号转换逻辑与常见问题排查。

该脚本用于本地自动化调用开源 ProteinMPNN，对 sfGFP 结构 `2b3p.pdb` 的 A 链进行逆向折叠设计。设计目标是在保护 sfGFP 发色团及其空间邻域的前提下，对其余可设计区域进行序列采样，并通过氨基酸全局偏置提高带负电残基采样概率，降低潜在氧化或聚集风险残基的采样概率。

## 2. 文件位置

主脚本：

```text
mpnn_outputs/scripts/run_mpnn_sfgfp.py
```

技术文档：

```text
run_mpnn_sfgfp_技术文档.md
```

默认输入 PDB：

```text
2b3p.pdb
```

ProteinMPNN 官方入口：

```text
ProteinMPNN-main/protein_mpnn_run.py
```

默认输出目录：

```text
mpnn_outputs/
```

当前输出目录结构：

```text
mpnn_outputs/
  scripts/
    run_mpnn_sfgfp.py
  configs/
    fixed_positions.jsonl
    bias_AA.jsonl
  docs/
    run_mpnn_sfgfp_技术文档.md
  seqs/
    2b3p.fa
```

## 3. 运行环境

已验证解释器：

```text
C:\Users\17138\AppData\Local\Python\pythoncore-3.14-64\python.exe
```

关键 Python 依赖：

```text
biopython
torch
numpy
```

当前已验证版本：

```text
Bio 1.87
torch 2.12.0+cpu
```

运行前应确认：

```powershell
& "C:\Users\17138\AppData\Local\Python\pythoncore-3.14-64\python.exe" -c "import Bio, torch; print(Bio.__version__); print(torch.__version__)"
```

## 4. 生物物理任务定义

### 4.1 目标蛋白

目标蛋白为 sfGFP，结构文件为 `2b3p.pdb`，目标链为 A 链。

### 4.2 固定发色团及其邻域

sfGFP 发色团来源于第 65、66、67 位残基。脚本配置为：

```python
CHROMOPHORE_RESIDUES = [65, 66, 67]
DISTANCE_THRESHOLD_A = 5.0
```

脚本会使用 Biopython 读取 PDB，并以发色团原子为中心，寻找 A 链中距离发色团任一原子不超过 5 Å 的蛋白残基。所有命中残基连同发色团来源位点一起固定，不交给 ProteinMPNN 重新设计。

### 4.3 2B3P 中发色团的实际表示

2B3P 中发色团不是普通的三个 ATOM 残基 `65/66/67`，而是以异源原子记录：

```text
HETATM ... CRO A 66
```

PDB 注释中说明：

```text
CHROMOPHORE CRO 66 RESULTS FROM THE CYCLIZATION
DEHYDRATION OF RESIDUES THR65-TYR66-GLY67.
```

因此脚本按实际 PDB 编号搜索 `CRO A 66` 的原子坐标，同时仍将发色团来源的 `65/66/67` 三个位点纳入固定集合。

## 5. 关键编号规则

这是本脚本最重要的实现细节。

### 5.1 PDB 实际链编号

PDB 文件中 A 链第一个有坐标的普通残基是：

```text
SER A 2
```

也就是说，PDB 实际编号从 2 开始。

### 5.2 ProteinMPNN 链内位置编号

ProteinMPNN 的 `fixed_positions_jsonl` 不使用 PDB 原始 residue id，而使用链内 1-based 序列位置。

由于 `SER A 2` 是 ProteinMPNN 解析到的第 1 个残基，因此映射关系为：

```text
ProteinMPNN_position = PDB_resseq - 2 + 1
ProteinMPNN_position = PDB_resseq - 1
```

示例：

```text
PDB 42 -> MPNN 41
PDB 66 -> MPNN 65
PDB 222 -> MPNN 221
```

脚本运行时会在终端打印完整映射，便于人工核对。

## 6. 脚本配置区说明

脚本顶部集中定义运行参数：

```python
PDB_FILE = "./2b3p.pdb"
OUT_FOLDER = "./mpnn_outputs"
TARGET_CHAIN = "A"
CHROMOPHORE_RESIDUES = [65, 66, 67]
DISTANCE_THRESHOLD_A = 5.0

MPNN_SCRIPT = "./ProteinMPNN-main/protein_mpnn_run.py"
MPNN_MODEL_WEIGHTS = "./ProteinMPNN-main/vanilla_model_weights/"
FIXED_POSITIONS_JSONL = "./mpnn_outputs/configs/fixed_positions.jsonl"
BIAS_AA_JSONL = "./mpnn_outputs/configs/bias_AA.jsonl"
```

如需切换 PDB 或输出目录，只需要修改这些常量。

Windows 下官方 ProteinMPNN 脚本自动推导权重路径时可能产生错误路径，例如将 `protein_mpnn_run.py` 错切为 `protein_mpnn_run.p`。因此本脚本显式传入：

```python
MPNN_MODEL_WEIGHTS = "./ProteinMPNN-main/vanilla_model_weights/"
```

## 7. 固定位置计算流程

函数：

```python
compute_fixed_positions(...)
```

主要步骤：

1. 使用 `Bio.PDB.PDBParser` 读取 `2b3p.pdb`。
2. 选中第一个 model 中的 A 链。
3. 收集 A 链全部 residue 记录，包括普通 ATOM 残基与 HETATM 发色团。
4. 识别 ProteinMPNN 可设计的普通蛋白残基，即包含 `N/CA/C/O` 主链原子的 ATOM 残基。
5. 按实际 PDB 编号 `[65, 66, 67]` 查找发色团相关残基，其中 2B3P 中主要命中 `CRO A 66`。
6. 展开发色团相关残基的所有原子。
7. 对所有普通蛋白残基执行原子级距离搜索。
8. 若某残基任一原子距离发色团任一原子小于等于 5 Å，则加入固定集合。
9. 将发色团来源位点 `65/66/67` 强制加入固定集合。
10. 将 PDB 实际编号转换为 ProteinMPNN 1-based 链内位置。
11. 写出 `mpnn_outputs/configs/fixed_positions.jsonl`。

距离判断使用平方距离，避免不必要的平方根计算：

```python
threshold_sq = threshold_a * threshold_a
if any((atom - chrom_atom) ** 2 <= threshold_sq for chrom_atom in chromophore_atoms):
    ...
```

## 8. 当前固定位置结果

当前脚本对 `2b3p.pdb` A 链计算得到的固定 PDB 实际编号为：

```text
42, 44, 46, 60, 61, 62, 63, 64,
65, 66, 67,
68, 69, 92, 94, 96, 112, 121,
145, 146, 147, 148, 150, 165, 167,
183, 203, 205, 220, 222
```

对应 ProteinMPNN 固定位置为：

```text
41, 43, 45, 59, 60, 61, 62, 63,
64, 65, 66,
67, 68, 91, 93, 95, 111, 120,
144, 145, 146, 147, 149, 164, 166,
182, 202, 204, 219, 221
```

生成的 `mpnn_outputs/configs/fixed_positions.jsonl` 内容为：

```json
{"2b3p": {"A": [41, 43, 45, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 91, 93, 95, 111, 120, 144, 145, 146, 147, 149, 164, 166, 182, 202, 204, 219, 221]}}
```

注意：该 JSONL 中必须是 ProteinMPNN 位置，而不是 PDB residue id。

## 9. 氨基酸偏置策略

脚本生成全局 amino acid bias：

```python
AA_BIAS = {
    "D": 0.5,
    "E": 0.5,
    "M": -0.2,
    "C": -0.2,
}
```

对应输出文件 `mpnn_outputs/configs/bias_AA.jsonl`：

```json
{"C": -0.2, "D": 0.5, "E": 0.5, "M": -0.2}
```

含义：

- `D +0.5`：提高天冬氨酸采样概率。
- `E +0.5`：提高谷氨酸采样概率。
- `M -0.2`：降低甲硫氨酸采样概率，减少氧化敏感位点。
- `C -0.2`：降低半胱氨酸采样概率，减少非天然二硫键或聚集风险。

ProteinMPNN 会将这些 bias 加到采样 logits 上，因此数值不是最终频率，而是采样偏置强度。

## 10. ProteinMPNN 调用参数

脚本最终通过 `subprocess.run` 调用：

```text
python ProteinMPNN-main/protein_mpnn_run.py
  --path_to_model_weights ProteinMPNN-main/vanilla_model_weights
  --pdb_path 2b3p.pdb
  --pdb_path_chains A
  --out_folder mpnn_outputs
  --fixed_positions_jsonl mpnn_outputs/configs/fixed_positions.jsonl
  --bias_AA_jsonl mpnn_outputs/configs/bias_AA.jsonl
  --num_seq_per_target 10
  --sampling_temp 0.2
  --seed 42
  --batch_size 1
```

参数说明：

| 参数 | 作用 |
|---|---|
| `--path_to_model_weights` | 显式指定 ProteinMPNN 权重目录，避免 Windows 路径推导错误 |
| `--pdb_path` | 输入单个 PDB 文件 |
| `--pdb_path_chains` | 指定需要设计的链，本任务为 A |
| `--out_folder` | 输出目录 |
| `--fixed_positions_jsonl` | 固定位置 JSONL，官方参数名 |
| `--bias_AA_jsonl` | 氨基酸全局偏置 JSONL，官方参数名 |
| `--num_seq_per_target 10` | 每个目标结构生成 10 条序列 |
| `--sampling_temp 0.2` | 采样温度较低，偏保守 |
| `--seed 42` | 固定随机种子，便于复现 |
| `--batch_size 1` | CPU 或小显存环境下更稳妥 |

## 11. 运行方式

在 VSCode 终端中进入脚本所在目录：

```powershell
cd "."
```

使用当前解释器运行：

```powershell
& "C:\Users\17138\AppData\Local\Python\pythoncore-3.14-64\python.exe" .\mpnn_outputs\scripts\run_mpnn_sfgfp.py
```

成功时终端会显示类似：

```text
[1/4] Computing sfGFP chromophore neighborhood...
[2/4] Building amino-acid bias for aggregation resistance...
[3/4] Launching ProteinMPNN...
[4/4] ProteinMPNN completed successfully.
10 sequences of length 231 generated
```

## 12. 输出文件说明

运行后会产生：

```text
mpnn_outputs/
  configs/
    fixed_positions.jsonl
    bias_AA.jsonl
  seqs/
    2b3p.fa
```

ProteinMPNN 生成的 FASTA 文件位于：

```text
mpnn_outputs/seqs/2b3p.fa
```

`2b3p.fa` 中通常包含原始结构序列、设计序列及 ProteinMPNN 打分信息。后续可以将这些序列导入稳定性预测、亮度保留预测、结构重建或合成生物学筛选流程。

## 13. 异常捕获与日志

脚本使用：

```python
subprocess.run(command, check=True, text=True, capture_output=True)
```

如果 ProteinMPNN 调用失败，会打印：

```text
[ERROR] ProteinMPNN failed.
[stdout]
...
[stderr]
...
```

这样可以完整看到官方脚本的错误输出，便于定位缺包、缺权重、PDB 解析失败或 CUDA/CPU 环境问题。

## 14. 常见问题

### 14.1 找不到 `2b3p.pdb`

错误表现：

```text
PDB file not found: 2b3p.pdb
```

处理方式：

将 `2b3p.pdb` 放到 `run_mpnn_sfgfp.py` 同级目录，或修改：

```python
PDB_FILE = "./2b3p.pdb"
```

### 14.2 找不到 ProteinMPNN 权重

错误表现：

```text
ProteinMPNN model weight folder not found
```

处理方式：

确认以下目录存在：

```text
ProteinMPNN-main/vanilla_model_weights/
```

并包含：

```text
v_48_020.pt
```

### 14.3 Windows 下权重路径被推错

官方脚本在 Windows 下可能将路径推成：

```text
protein_mpnn_run.p/vanilla_model_weights/v_48_020.pt
```

本脚本已经通过显式传入：

```text
--path_to_model_weights ProteinMPNN-main/vanilla_model_weights
```

规避该问题。

### 14.4 为什么 `fixed_positions.jsonl` 里不是 65、66、67

因为 ProteinMPNN 要求的是链内 1-based 位置，不是 PDB 实际编号。

在 2B3P 中 A 链第一个有坐标普通残基为 `SER A 2`，所以：

```text
PDB 65 -> MPNN 64
PDB 66 -> MPNN 65
PDB 67 -> MPNN 66
```

脚本终端日志会打印完整映射，避免混淆。

### 14.5 为什么 2B3P 没有普通残基 65 和 67

2B3P 将 THR65-TYR66-GLY67 环化脱水后的发色团表示为：

```text
CRO A 66
```

因此普通 ATOM 记录中不会以三个独立残基出现完整的 `65/66/67`。脚本会识别 CRO，并强制固定其来源位点。

## 15. 可扩展方向

后续可以在本脚本基础上扩展：

1. 加入 SASA 计算，仅对表面非固定残基施加 D/E 偏置。
2. 使用 `bias_by_res_jsonl` 做逐位点偏置，而不是全局 `bias_AA_jsonl`。
3. 对不同 `sampling_temp` 批量生成多样性序列。
4. 对候选序列接入 FoldX、Rosetta、ESMFold 或 ProteinMPNN score-only 复评估。
5. 对生成 FASTA 自动汇总为比赛提交模板。

## 16. 当前验证状态

已使用解释器：

```text
C:\Users\17138\AppData\Local\Python\pythoncore-3.14-64\python.exe
```

完成验证：

```text
Biopython 可导入
torch 可导入
脚本语法检查通过
ProteinMPNN 成功生成 10 条长度为 231 的序列
```

输出 FASTA：

```text
mpnn_outputs/seqs/2b3p.fa
```
