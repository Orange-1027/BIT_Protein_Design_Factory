# -*- coding: utf-8 -*-
"""Create a shallow-path copy and zip package for this project."""

from __future__ import annotations

import argparse
import csv
import fnmatch
import hashlib
import os
import shutil
import sys
import zipfile
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path


SOURCE_SUBDIR = Path(".")
EXTRA_DIRS: list[Path] = []

EXCLUDED_DIR_NAMES = {
    ".git",
    ".pytest_cache",
    ".pytest_tmp_e2e",
    ".ipynb_checkpoints",
    "__pycache__",
}

EXCLUDED_FILE_PATTERNS = [
    "*.pyc",
    "*.pyo",
    "*.tmp",
    "*.bak",
    "*.bak-*",
    ".env",
    ".env.*",
]

SECRET_FILE_PATTERNS = [
    "*API Key*.txt",
    "*api key*.txt",
    "*api_key*.txt",
    "*apikey*.txt",
    "*token*.txt",
    "*secret*.txt",
]

GARBLED_MARKERS = ["\ufffd", "?" * 4, "\u00c3", "\u00c2"]
TEXT_SUFFIXES = {
    ".csv",
    ".fa",
    ".fasta",
    ".json",
    ".jsonl",
    ".md",
    ".py",
    ".txt",
    ".yaml",
    ".yml",
    ".ini",
}


@dataclass
class FileRecord:
    source: str
    target: str
    size: int
    sha256: str


@dataclass
class ExcludedRecord:
    source: str
    reason: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create a clean shallow-path project copy and zip package."
    )
    parser.add_argument(
        "--target",
        default=r"D:\PD2026",
        help=r"Target shallow folder. Default: D:\PD2026",
    )
    parser.add_argument(
        "--no-zip",
        action="store_true",
        help="Only create the folder copy, without a zip package.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print planned actions without copying files.",
    )
    parser.add_argument(
        "--reuse-target",
        action="store_true",
        help="Reuse the target folder if it already exists.",
    )
    parser.add_argument(
        "--include-secrets",
        action="store_true",
        help="Copy local key/token/secret files into the shallow package.",
    )
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def is_excluded(path: Path, include_secrets: bool = False) -> str | None:
    parts = set(path.parts)
    for dirname in EXCLUDED_DIR_NAMES:
        if dirname in parts:
            return f"excluded directory: {dirname}"

    name = path.name
    for pattern in EXCLUDED_FILE_PATTERNS:
        if fnmatch.fnmatch(name, pattern):
            return f"excluded file pattern: {pattern}"
    if not include_secrets:
        for pattern in SECRET_FILE_PATTERNS:
            if fnmatch.fnmatch(name, pattern):
                return f"excluded secret file pattern: {pattern}"
    return None


def unique_target(base: Path) -> Path:
    if not base.exists():
        return base
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    candidate = base.with_name(f"{base.name}_{stamp}")
    counter = 1
    while candidate.exists():
        candidate = base.with_name(f"{base.name}_{stamp}_{counter}")
        counter += 1
    return candidate


def iter_source_files(
    root: Path, rel_prefix: Path, include_secrets: bool = False
) -> tuple[list[Path], list[ExcludedRecord]]:
    files: list[Path] = []
    excluded: list[ExcludedRecord] = []
    for current_root, dirnames, filenames in os.walk(root):
        current = Path(current_root)
        kept_dirs = []
        for dirname in dirnames:
            rel = rel_prefix / current.joinpath(dirname).relative_to(root)
            reason = is_excluded(rel, include_secrets=include_secrets)
            if reason:
                excluded.append(ExcludedRecord(str(rel), reason))
            else:
                kept_dirs.append(dirname)
        dirnames[:] = kept_dirs

        for filename in filenames:
            source = current / filename
            rel = rel_prefix / source.relative_to(root)
            reason = is_excluded(rel, include_secrets=include_secrets)
            if reason:
                excluded.append(ExcludedRecord(str(rel), reason))
                continue
            files.append(source)
    return files, excluded


def scan_text_file_for_garbled(path: Path) -> list[str]:
    if path.suffix.lower() not in TEXT_SUFFIXES:
        return []
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        return ["utf-8 decode failed"]
    lines = text.splitlines()
    findings: list[str] = []
    intent_clues = [
        "异常字符",
        "明显乱码",
        "乱码",
        "严禁",
        "不允许",
        "保存成",
        "encoding-check",
    ]
    for marker in GARBLED_MARKERS:
        for index, line in enumerate(lines):
            if marker not in line:
                continue
            context = "\n".join(lines[max(0, index - 3) : index + 4])
            if any(clue in context for clue in intent_clues):
                continue
            findings.append(marker)
            break
    return findings


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def strip_markdown_title(text: str, title: str) -> str:
    lines = text.splitlines()
    if lines and lines[0].strip() == f"# {title}":
        return "\n".join(lines[1:]).strip()
    return text.strip()


def copy_project(
    workspace: Path, target: Path, include_secrets: bool = False
) -> tuple[list[FileRecord], list[ExcludedRecord], list[str]]:
    source_root = workspace / SOURCE_SUBDIR
    if not source_root.exists():
        raise FileNotFoundError(f"Project source folder not found: {source_root}")

    target.mkdir(parents=True, exist_ok=True)
    all_records: list[FileRecord] = []
    all_excluded: list[ExcludedRecord] = []
    garbled_findings: list[str] = []

    source_sets: list[tuple[Path, Path]] = [(source_root, Path("."))]
    for extra in EXTRA_DIRS:
        extra_path = workspace / extra
        if extra_path.exists():
            source_sets.append((extra_path, extra))

    for root, rel_prefix in source_sets:
        files, excluded = iter_source_files(root, rel_prefix, include_secrets=include_secrets)
        all_excluded.extend(excluded)
        for source in files:
            rel = rel_prefix / source.relative_to(root)
            destination = target / rel
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
            markers = scan_text_file_for_garbled(destination)
            if markers:
                garbled_findings.append(f"{rel}: {', '.join(markers)}")
            all_records.append(
                FileRecord(
                    source=str(source.relative_to(workspace)),
                    target=str(rel),
                    size=destination.stat().st_size,
                    sha256=sha256_file(destination),
                )
            )

    return all_records, all_excluded, garbled_findings


def write_reports(
    workspace: Path,
    target: Path,
    records: list[FileRecord],
    excluded: list[ExcludedRecord],
    zip_path: Path | None,
    garbled_findings: list[str],
    include_secrets: bool,
) -> None:
    manifest_rows = [
        {
            "target": record.target,
            "source": record.source,
            "size_bytes": record.size,
            "sha256": record.sha256,
        }
        for record in sorted(records, key=lambda item: item.target.lower())
    ]
    write_csv(
        target / "MIGRATION_MANIFEST.csv",
        manifest_rows,
        ["target", "source", "size_bytes", "sha256"],
    )

    excluded_rows = [
        {"source": item.source, "reason": item.reason}
        for item in sorted(excluded, key=lambda item: item.source.lower())
    ]
    write_csv(target / "MIGRATION_EXCLUDED_FILES.csv", excluded_rows, ["source", "reason"])

    total_bytes = sum(record.size for record in records)
    max_target_len = max((len(str((target / record.target).resolve())) for record in records), default=0)
    max_source_len = max((len(str((workspace / record.source).resolve())) for record in records), default=0)
    zip_line = f"- Zip 包：`{zip_path}`\n" if zip_path else "- Zip 包：未生成（使用了 --no-zip）。\n"
    garbled_line = (
        "- 乱码检查：未发现 U+FFFD、连续问号、U+00C3、U+00C2 或 UTF-8 解码失败。\n"
        if not garbled_findings
        else "- 乱码检查：发现疑似异常，请查看 `MIGRATION_GARBLED_CHECK.txt`。\n"
    )
    secrets_line = (
        "- 已按 `--include-secrets` 要求复制密钥类文件；请只在本机或可信范围内使用该包。\n"
        if include_secrets
        else "- 已排除密钥类文件；如需本机可运行包，请重新使用 `--include-secrets`。\n"
    )
    readme = f"""# 浅路径迁移包说明

生成时间：{datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

源目录：

```text
{workspace}
```

新目录：

```text
{target}
```

## 本次处理

- 已从当前项目根目录复制文件，保持压平后的目录结构。
- 已排除 `.git`、缓存目录、pytest 临时目录、Python 字节码和旧 `.bak` 文件。
{secrets_line.rstrip()}
- 已生成 `MIGRATION_MANIFEST.csv`，记录复制文件、大小和 SHA-256。
- 已生成 `MIGRATION_EXCLUDED_FILES.csv`，记录被排除的文件或目录。
{zip_line}{garbled_line}
## 路径长度对比

- 原复制范围内最长绝对路径：{max_source_len} 字符
- 新目录内最长绝对路径：{max_target_len} 字符

## 使用建议

以后建议直接在新目录运行：

```powershell
cd /d {target}
```

密钥建议改用环境变量，例如：

```powershell
$env:ESM_API_KEY="你的 ESM Forge API Key"
```

如果确认新目录能正常使用，再考虑手动清理旧的打包目录。原目录本脚本没有删除或移动。

## 规模

- 已复制文件数：{len(records)}
- 已复制体积：{total_bytes / 1024 / 1024:.2f} MB
- 已排除条目数：{len(excluded)}
"""
    (target / "MIGRATION_README.md").write_text(readme, encoding="utf-8")

    garbled_report = "\n".join(garbled_findings) if garbled_findings else "No suspicious garbled text found.\n"
    (target / "MIGRATION_GARBLED_CHECK.txt").write_text(garbled_report, encoding="utf-8")


def make_zip(target: Path, zip_path: Path) -> Path:
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, allowZip64=True) as archive:
        for file_path in target.rglob("*"):
            if file_path.is_file():
                archive.write(file_path, file_path.relative_to(target.parent))
    return zip_path


def main() -> int:
    args = parse_args()
    workspace = Path.cwd().resolve()
    requested_target = Path(args.target).resolve()
    target = requested_target if args.reuse_target else unique_target(requested_target)

    source_root = workspace / SOURCE_SUBDIR
    if not source_root.exists():
        print(f"Source folder not found: {source_root}", file=sys.stderr)
        return 2

    if args.dry_run:
        files, excluded = iter_source_files(source_root, Path("."), include_secrets=args.include_secrets)
        for extra in EXTRA_DIRS:
            extra_path = workspace / extra
            if extra_path.exists():
                extra_files, extra_excluded = iter_source_files(
                    extra_path, extra, include_secrets=args.include_secrets
                )
                files.extend(extra_files)
                excluded.extend(extra_excluded)
        total_bytes = sum(path.stat().st_size for path in files)
        print(f"Workspace: {workspace}")
        print(f"Source: {source_root}")
        print(f"Target: {target}")
        print(f"Files to copy: {len(files)}")
        print(f"Bytes to copy: {total_bytes}")
        print(f"Excluded entries: {len(excluded)}")
        return 0

    records, excluded, garbled_findings = copy_project(
        workspace, target, include_secrets=args.include_secrets
    )
    if args.no_zip:
        zip_path = None
    else:
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        zip_path = target.parent / f"{target.name}_package_{stamp}.zip"
    write_reports(
        workspace, target, records, excluded, zip_path, garbled_findings, args.include_secrets
    )
    if zip_path:
        make_zip(target, zip_path)

    print(f"TARGET={target}")
    print(f"ZIP={zip_path if zip_path else ''}")
    print(f"COPIED_FILES={len(records)}")
    print(f"EXCLUDED_ENTRIES={len(excluded)}")
    print(f"GARBLED_FINDINGS={len(garbled_findings)}")
    print(f"INCLUDE_SECRETS={args.include_secrets}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
