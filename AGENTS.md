# 项目协作规则

## Windows / UTF-8 / PowerShell 规则

本项目运行在 Windows 环境，包含大量中文注释、中文文档、中文路径和中文提示词。所有文件读写必须使用 UTF-8，避免中文乱码、问号、异常字符，以及 PowerShell 临时脚本字符串未闭合等问题。

## 强制规则

- 不要使用 PowerShell 的长 `-Command`、复杂 here-string、长字符串替换脚本来批量修改文件。
- 不要把大段中文内容直接塞进 PowerShell 单行命令。
- 不要用 PowerShell 拼接复杂多行字符串来写入 Python、Markdown、Notebook、JSON 或 CSV 文件。
- 修改文件时，优先使用 Python 临时脚本，并显式指定 UTF-8 编码。
- Python 读写文件时必须使用：
  - `Path.read_text(encoding="utf-8")`
  - `Path.write_text(..., encoding="utf-8")`
  - 或 `open(..., encoding="utf-8")`
- 涉及中文字符串替换、Markdown 修改、Python 文件修改、Notebook 修改、CSV 修改时，优先写一个简单 Python 脚本完成，不要写复杂 PowerShell 替换脚本。
- 如果必须使用 PowerShell，脚本开头必须加入：

  ```powershell
  chcp 65001 > $null
  $OutputEncoding = [System.Text.UTF8Encoding]::new($false)
  [Console]::InputEncoding = [System.Text.UTF8Encoding]::new($false)
  [Console]::OutputEncoding = [System.Text.UTF8Encoding]::new($false)
  ```

- PowerShell 写文件时必须显式指定 UTF-8 编码，例如：
  - `Set-Content -Encoding utf8`
  - `Add-Content -Encoding utf8`
  - `Out-File -Encoding utf8`
- 修改前先备份目标文件，备份文件名可以使用 `.bak` 或带时间戳的后缀。
- 修改后必须检查文件中是否出现以下异常字符：
  - `�` <!-- encoding-check: ignore-intentional-example -->
  - `????` <!-- encoding-check: ignore-intentional-example -->
  - `Ã` <!-- encoding-check: ignore-intentional-example -->
  - `Â` <!-- encoding-check: ignore-intentional-example -->
  - 明显乱码
- 如果发现乱码，必须立即停止继续修改，并说明问题来源，不要继续覆盖原文件。
- 对于 `.ipynb` 文件，优先使用 Python 的 `json` 模块读取和写入，并使用 `ensure_ascii=False`，不要直接用 PowerShell 替换 notebook 内容。
- 对于 `.py` 文件，保留或添加 UTF-8 文件头：

  ```python
  # -*- coding: utf-8 -*-
  ```

- 所有新增中文注释必须保持 UTF-8 正常显示，不允许出现问号或乱码。

## 中文注释与编码规范

本项目默认启用 `chinese-code-comments` Skill。

以后所有代码生成、代码修改、Notebook 修改、脚本编写、日志说明、参数说明，必须遵循以下规则：

1. 新增注释默认使用简体中文。
2. 注释要解释实现意图、关键假设、输入输出和容易出错的地方，不要逐行写废话注释。
3. 所有包含中文内容的文件必须使用 UTF-8 编码保存。
4. Python 读写文本文件时必须显式指定 `encoding="utf-8"`。
5. 修改后应运行或至少说明是否运行了 `scripts/check_chinese_comments_encoding.py`。
6. 严禁把中文注释保存成 `????`、`�` 或其他乱码。 <!-- encoding-check: ignore-intentional-example -->

只允许补充注释规范和编码安全处理；不要因此改变 ProteinMPNN、SaProt、ESM-3、ESMFold、AlphaFold、候选筛选或蛋白质设计管线的核心算法逻辑。
