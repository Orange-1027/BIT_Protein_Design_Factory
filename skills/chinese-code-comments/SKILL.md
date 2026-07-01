---
name: chinese-code-comments
description: Add clear UTF-8-safe Chinese comments, Chinese notebook markdown, defensive checks, Chinese runtime messages, and robust file/model/data handling when writing or editing code. Use when the user asks for more Chinese comments, Chinese code explanations, Chinese annotations, UTF-8 encoding safety, defensive programming, detailed logs, robust scientific/data/ML/protein-design scripts, or wants future coding work to be easier for Chinese-speaking teammates to read.
---

# Chinese Code Comments

Use this skill when editing or generating code for a Chinese-speaking user who wants the code to be easier to read and maintain.

## Core Rule

Write concise Chinese comments for important implementation intent, assumptions, checkpoints, validation, and non-obvious logic. Keep names, APIs, and framework conventions unchanged unless the user asks otherwise.

## Encoding Safety / 编码安全

All files that contain Chinese comments, Chinese Markdown, Chinese logs, Chinese prompt text, or Chinese argparse/help text must be saved as UTF-8.

- When Python reads or writes text files, explicitly pass `encoding="utf-8"`.
- When writing CSV, FASTA, TXT, JSON, Markdown, YAML, or scripts that export notebook content, explicitly use UTF-8.
- Do not rely on the Windows system default encoding for Chinese content.
- Do not save new files containing Chinese comments as ANSI, latin-1, cp936, GBK, or similar legacy encodings unless the user explicitly asks for compatibility with an old system.
- When editing `.ipynb` files, keep the notebook JSON parseable and verify Chinese Markdown or Chinese comments did not become question marks or mojibake.
- When handling Windows paths or Chinese paths, preserve readable path text and avoid encoding conversions that damage the displayed path.

```python
# 使用 UTF-8 读取文本，避免 Windows 默认编码导致中文乱码。
with open(input_path, "r", encoding="utf-8") as f:
    text = f.read()

# 使用 UTF-8 写入文本，确保中文注释和中文日志不会变成问号。
with open(output_path, "w", encoding="utf-8", newline="") as f:
    f.write(text)
```

## Mojibake Detection / 乱码识别

Before and after edits that add Chinese text, check for likely encoding damage:

- consecutive question marks such as `???` or `????` <!-- encoding-check: ignore-intentional-example -->
- the replacement character `�` <!-- encoding-check: ignore-intentional-example -->
- common mojibake fragments such as `鍙`, `涓`, `鏂`, `鎴`, `鐢`, `寰`, `ä¸`, and `å` <!-- encoding-check: ignore-intentional-example -->
- unreadable characters appearing where a Chinese comment or Chinese explanation should be
- meaningless placeholder English or garbled text in places that should contain Chinese explanation

If suspected mojibake is found:

1. Report the file path and approximate location first.
2. If the original meaning is recoverable from context, rewrite it as accurate Chinese.
3. If the original meaning is unclear, do not invent the original sentence; replace it with a new accurate Chinese explanation.
4. Scan again after the fix.

## Workflow

1. Before editing, identify the parts of the code that a future teammate would need help understanding:
   - configuration and user-editable parameters
   - data loading and cleaning
   - tricky indexing, coordinate transforms, or file-path resolution
   - model training, scoring, filtering, validation, and export steps
   - error handling or safety checks

2. Add Chinese comments or docstrings at those points:
   - Use short comments before a block to explain why the block exists.
   - Use docstrings for helper functions whose purpose is not obvious.
   - Prefer comments that explain intent and constraints, not comments that restate a single line of code.
   - Keep technical identifiers in their original form, for example `Seq_ID`, `RandomForestRegressor`, `submission_template.csv`.

3. For notebooks:
   - Make the opening markdown Chinese by default.
   - Make section markdown Chinese and explain the goal of each stage.
   - Keep checkpoint/output labels readable; Chinese labels are preferred when they do not break downstream parsing.

4. Avoid over-commenting:
   - Do not add a comment to every assignment or import.
   - Do not translate library names, column names, or exact file names.
   - Do not add long tutorial paragraphs inside code cells when a short markdown section would be better.
   - Do not write comments such as `# i 加 1`, `# 打印 x`, or `# 调用函数`; explain why the logic exists and which pipeline step it supports.

5. After editing:
   - Validate that code still parses or compiles when practical.
   - For notebooks, validate the notebook JSON after changes.
   - Check for encoding damage such as `????` replacing Chinese text. <!-- encoding-check: ignore-intentional-example -->
   - When practical, run `scripts/check_chinese_comments_encoding.py --root .` from the project root or report why it was not run.

## Defensive Coding / 防御式编程补充

When writing or refactoring scripts in this project, prefer robust, easy-to-debug code rather than terse code. Keep the original algorithm and data contract unchanged unless the user explicitly asks for behavior changes.

Use clear Chinese comments and messages around:

- input paths that may not exist, empty files, missing columns, encoding errors, or invalid FASTA/PDB/CSV/JSONL records
- empty candidate lists, illegal amino-acid symbols, unexpected sequence lengths, duplicate samples, `NaN`, `Inf`, or mismatched result counts
- model files, API calls, GPU availability, CUDA memory pressure, model weight loading, and third-party library failures
- DataFrame, NumPy array, tensor, and embedding shapes, especially before and after model inference
- output paths and saved artifacts, so long-running notebook/script runs are easy to audit

For high-risk operations, use narrow `try...except` blocks with Chinese error messages that preserve the original exception:

```python
try:
    records = read_fasta_records(input_fasta)
except UnicodeDecodeError as exc:
    raise UnicodeDecodeError(
        exc.encoding,
        exc.object,
        exc.start,
        exc.end,
        f"FASTA 文件编码解析失败：{input_fasta}。请确认文件为 UTF-8。原始错误：{exc.reason}",
    ) from exc
```

For scientific, competition, data-processing, and notebook scripts, lightweight Chinese `print()` progress messages are acceptable when the project does not already use `logging`. Prefer messages that report stage, input/output path, sample count, shape, device, filter count, elapsed time, and final save location. Avoid noisy line-by-line narration.

When large objects, model outputs, or GPU tensors are no longer needed, release them deliberately when it is safe:

```python
# 主动释放中间大对象，降低 Notebook 连续运行时的内存压力。
del embeddings

if torch.cuda.is_available():
    torch.cuda.empty_cache()
```

Only add cleanup code when the relevant variables and libraries already exist; do not introduce new failure paths just to clean up.

## Project-Specific Comment Focus

In this protein design project, prefer concise Chinese comments and Chinese notebook Markdown around:

- ProteinMPNN candidate generation
- sfGFP standardization and length normalization
- fixed key residues and bias amino acid settings
- SaProt PLL scoring
- exclusion comparison
- ESM-3 candidate refinement
- ESMFold / AlphaFold validation
- PDB, FASTA, CSV, and JSONL file reading and writing
- candidate sequence filtering, ranking, deduplication, and export
- Chinese Markdown explanations for each key notebook stage

Only add comments and encoding-safety handling in these areas. Do not change the core algorithm, model inference flow, candidate filtering logic, or protein design pipeline behavior just to add comments.

## Comment Style

Good:

```python
# 固定随机种子，保证候选生成和模型验证结果可复现。
random.seed(SEED)
np.random.seed(SEED)

def infer_mutation_position_offset(...):
    """自动推断突变编号到完整 FASTA 序列位置之间的偏移。"""

# 对齐到标准 sfGFP 长度后再评分，避免不同长度候选不可比。
score_candidates(aligned_sequences)

# 固定荧光团附近关键残基，降低功能核心被破坏的风险。
fixed_positions = build_fixed_positions(chromophore_neighbors)
```

Avoid:

```python
# 设置 SEED
SEED = 42

# 调用 fit 函数
model.fit(X_train, y_train)

# 打印 x
print(x)
```

## Final Response

When reporting the work, mention that Chinese comments/markdown were added and state what validation was run.
