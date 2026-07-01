#!/usr/bin/env python3
"""扫描项目中可能出现的中文编码乱码。"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path
from typing import Iterable, Iterator


SCAN_SUFFIXES = {
    ".py",
    ".ipynb",
    ".md",
    ".txt",
    ".json",
    ".jsonl",
    ".yaml",
    ".yml",
    ".csv",
}

SKIP_DIR_NAMES = {
    ".git",
    ".venv",
    "venv",
    "env",
    "__pycache__",
    ".ipynb_checkpoints",
    "node_modules",
    ".pytest_cache",
    ".pytest_tmp_e2e",
    ".cache",
    "cache",
    "caches",
    "hf_cache",
    "huggingface",
    "model_cache",
    "models",
    "checkpoints",
    "weights",
    "model_weights",
    "vanilla_model_weights",
    "soluble_model_weights",
    "ca_model_weights",
}

SKIP_DIR_KEYWORDS = (
    "esm3_smart_mask_outputs",
    "manual_alphafold_candidates",
)

MAX_FILE_BYTES = 5 * 1024 * 1024
IGNORE_MARKER = "encoding-check: ignore-intentional-example"
QUESTION_RE = re.compile(r"\?{3,}")


def mojibake_patterns() -> dict[str, str]:
    """用 Unicode 码点定义待检片段，避免脚本源码被自身规则误报。"""
    return {
        "replacement-character": "\ufffd",
        "mojibake-fragment": "|".join(
            [
                "\u9359",  # 常见 UTF-8/GBK 错配片段。
                "\u6d93",
                "\u93c2",
                "\u938c",
                "\u9422",
                "\u5bf0",
                "\u00e4\u00b8",
                "\u00e5",
            ]
        ),
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="检查项目中文注释、Markdown 和日志中可能出现的 UTF-8 编码乱码。"
    )
    parser.add_argument(
        "--root",
        default=".",
        help="要扫描的项目目录，默认为当前目录。",
    )
    return parser.parse_args()


def should_skip_dir(path: Path) -> bool:
    name = path.name
    if name in SKIP_DIR_NAMES:
        return True

    lowered = name.lower()
    return any(keyword in lowered for keyword in SKIP_DIR_KEYWORDS)


def iter_scan_files(root: Path) -> Iterator[Path]:
    for current_root, dir_names, file_names in os.walk(root):
        current_path = Path(current_root)
        dir_names[:] = [name for name in dir_names if not should_skip_dir(current_path / name)]

        for file_name in file_names:
            path = current_path / file_name
            if path.suffix.lower() not in SCAN_SUFFIXES:
                continue
            if is_obvious_large_output(path):
                continue
            yield path


def is_obvious_large_output(path: Path) -> bool:
    try:
        size = path.stat().st_size
    except OSError:
        return False

    if size > MAX_FILE_BYTES:
        return True

    lowered_parts = {part.lower() for part in path.parts}
    output_names = {"outputs", "results_archive", "notebook_pipeline_run"}
    return size > 512 * 1024 and bool(lowered_parts & output_names)


def safe_snippet(line: str, limit: int = 120) -> str:
    compact = line.strip().replace("\t", " ")
    if len(compact) <= limit:
        return compact
    return compact[: limit - 3] + "..."


def check_text(path: Path, text: str) -> list[tuple[int, str, str]]:
    issues: list[tuple[int, str, str]] = []
    patterns = mojibake_patterns()

    for line_no, line in enumerate(text.splitlines(), start=1):
        if IGNORE_MARKER in line:
            continue

        if QUESTION_RE.search(line):
            issues.append((line_no, "连续 3 个及以上问号", safe_snippet(line)))

        if patterns["replacement-character"] in line:
            issues.append((line_no, "替换字符 U+FFFD", safe_snippet(line)))

        if re.search(patterns["mojibake-fragment"], line):
            issues.append((line_no, "常见中文乱码片段", safe_snippet(line)))

    return issues


def scan_file(path: Path) -> list[tuple[str, int, str, str]]:
    try:
        raw = path.read_bytes()
    except OSError as exc:
        return [(str(path), 0, f"无法读取文件: {exc}", "")]

    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        snippet = f"byte {exc.start}: {exc.reason}"
        return [(str(path), 0, "UTF-8 解码失败", snippet)]

    return [(str(path), line_no, issue_type, snippet) for line_no, issue_type, snippet in check_text(path, text)]


def scan(root: Path) -> list[tuple[str, int, str, str]]:
    issues: list[tuple[str, int, str, str]] = []
    for path in iter_scan_files(root):
        issues.extend(scan_file(path))
    return issues


def print_issues(issues: Iterable[tuple[str, int, str, str]], root: Path) -> None:
    for file_path, line_no, issue_type, snippet in issues:
        path = Path(file_path)
        try:
            display_path = path.relative_to(root)
        except ValueError:
            display_path = path
        location = f"{display_path}:{line_no}" if line_no else str(display_path)
        print(f"{location} [{issue_type}] {snippet}")


def main() -> int:
    args = parse_args()
    root = Path(args.root).resolve()
    issues = scan(root)

    if not issues:
        print("未发现明显中文编码乱码。")
        return 0

    print_issues(issues, root)
    return 1


if __name__ == "__main__":
    sys.exit(main())
