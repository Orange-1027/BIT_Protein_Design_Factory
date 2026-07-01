# GitHub 上传前检查清单

1. 确认根目录包含 `README.md`、`requirements.txt`、`.env.example`、`MODEL_ASSETS.md` 和主要推理脚本。
2. 确认没有真实密钥文件：不要提交 `*API Key*.txt`、`.env`、`*.pem`、`credentials.json` 等文件。
3. 运行敏感关键词扫描：

```powershell
rg -n --hidden -S "(?i)(api[_-]?key|secret|token|password|passwd|hf_token|huggingface[_-]?token|private[_-]?key|access[_-]?key|aws_|sk-[A-Za-z0-9])"
```

4. 运行中文编码检查：

```powershell
python .\scripts\check_chinese_comments_encoding.py
```

5. 初始化并检查待上传文件：

```powershell
git init
git add .
git status --short
```

6. 如果 `git status` 中出现密钥、缓存、历史输出或外部大模型目录，先删除或补充 `.gitignore`，再重新 `git add .`。
