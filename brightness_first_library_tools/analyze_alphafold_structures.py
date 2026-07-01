#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""AlphaFold 下载结构的轻量结构 QC 模板。

下载 AlphaFold Server 结果后，把每个候选结构放到
`alphafold_results/<candidate_id>/` 子目录，再运行本脚本。脚本会用 Biopython
做 CA 对齐；若结果目录为空，会写出只有表头的 QC CSV 并给出提示。
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


DEFAULT_PACK_DIR = PROJECT_ROOT / "notebook_pipeline_run" / "brightness_first_library_v3" / "alphafold_validation_pack"
DEFAULT_RESULTS_DIR = DEFAULT_PACK_DIR / "alphafold_results"
DEFAULT_REFERENCE_PDB = PROJECT_ROOT / "PDB" / "2b3p.pdb"
DEFAULT_OUTPUT_CSV = DEFAULT_PACK_DIR / "alphafold_structure_qc.csv"
MUTATION_SITE_POSITIONS = [69, 73, 128, 149, 164, 175, 206, 223]
CHROMOPHORE_POSITIONS = [65, 66, 67]

QC_FIELDS = [
    "candidate_id",
    "structure_file",
    "aligned_ca_count",
    "rmsd_to_2b3p",
    "mean_plddt",
    "chromophore_region_status",
    "barrel_integrity_status",
    "mutation_site_status",
    "recommended_for_final_submission",
    "qc_notes",
]


def _structure_priority(path: Path) -> tuple[int, str]:
    name = path.name.lower()
    if "rank001" in name or "rank_001" in name or "model_0" in name or "top" in name:
        return (0, str(path))
    return (1, str(path))


def find_structure_files(results_dir: Path) -> list[Path]:
    """每个候选目录选择一个模型结构，避免把 templates 命中结构当作候选。"""

    if not results_dir.is_dir():
        return []
    selected: list[Path] = []
    for candidate_dir in sorted(path for path in results_dir.iterdir() if path.is_dir()):
        direct_files = [
            path
            for path in candidate_dir.iterdir()
            if path.is_file() and path.suffix.lower() in {".pdb", ".cif", ".mmcif"}
        ]
        if direct_files:
            selected.append(sorted(direct_files, key=_structure_priority)[0])
    return selected


def infer_candidate_id(structure_file: Path, results_dir: Path) -> str:
    """候选 ID 默认取 alphafold_results 下一级子目录名。"""

    try:
        relative = structure_file.relative_to(results_dir)
    except ValueError:
        return structure_file.stem
    if len(relative.parts) >= 2:
        return relative.parts[0]
    return structure_file.stem


def write_qc_rows(rows: Sequence[dict[str, object]], output_csv: Path) -> None:
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=QC_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _load_structure(path: Path):
    from Bio.PDB import MMCIFParser, PDBParser

    if path.suffix.lower() in {".cif", ".mmcif"}:
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    return parser.get_structure(path.stem, str(path))


def _first_model_chain(structure, preferred_chain_id: str | None = None):
    model = next(structure.get_models())
    if preferred_chain_id:
        for chain in model:
            if chain.id == preferred_chain_id:
                return chain
    return next(model.get_chains())


def _ca_atoms_by_resseq(chain) -> dict[int, object]:
    atoms = {}
    for residue in chain:
        hetflag, resseq, _icode = residue.id
        if hetflag.strip():
            continue
        if "CA" in residue:
            atoms[int(resseq)] = residue["CA"]
    return atoms


def _mean(values: Iterable[float]) -> float:
    values = list(values)
    return sum(values) / len(values) if values else float("nan")


def _fmt_float(value: float) -> str:
    if math.isnan(value):
        return ""
    return f"{value:.6f}"


def _local_plddt(ca_atoms: dict[int, object], positions: Sequence[int], radius: int = 2) -> float:
    scores = []
    for pos in positions:
        for nearby in range(pos - radius, pos + radius + 1):
            atom = ca_atoms.get(nearby)
            if atom is not None:
                scores.append(float(atom.get_bfactor()))
    return _mean(scores)


def analyze_structure_file(structure_file: Path, results_dir: Path, reference_pdb: Path) -> dict[str, object]:
    """对单个候选结构执行 CA 对齐和局部置信度检查。"""

    from Bio.PDB import Superimposer

    candidate_id = infer_candidate_id(structure_file, results_dir)
    reference = _load_structure(reference_pdb)
    candidate = _load_structure(structure_file)
    ref_chain = _first_model_chain(reference, preferred_chain_id="A")
    cand_chain = _first_model_chain(candidate)
    ref_ca = _ca_atoms_by_resseq(ref_chain)
    cand_ca = _ca_atoms_by_resseq(cand_chain)

    common_positions = sorted(set(ref_ca) & set(cand_ca))
    ref_atoms = [ref_ca[pos] for pos in common_positions]
    cand_atoms = [cand_ca[pos] for pos in common_positions]
    rmsd = float("nan")
    if len(ref_atoms) >= 3:
        superimposer = Superimposer()
        superimposer.set_atoms(ref_atoms, cand_atoms)
        rmsd = float(superimposer.rms)

    mean_plddt = _mean(float(atom.get_bfactor()) for atom in cand_ca.values())
    chromophore_plddt = _local_plddt(cand_ca, CHROMOPHORE_POSITIONS, radius=2)
    mutation_plddt = _local_plddt(cand_ca, MUTATION_SITE_POSITIONS, radius=2)

    missing_chromophore = [pos for pos in CHROMOPHORE_POSITIONS if pos not in cand_ca]
    missing_mutation = [pos for pos in MUTATION_SITE_POSITIONS if pos not in cand_ca]
    chromophore_status = "ok"
    if missing_chromophore:
        chromophore_status = f"missing_CA_{','.join(map(str, missing_chromophore))}"
    elif not math.isnan(chromophore_plddt) and chromophore_plddt < 70.0:
        chromophore_status = "low_plddt_check"

    barrel_status = "ok"
    if len(common_positions) < 180:
        barrel_status = "low_aligned_ca_count"
    elif not math.isnan(rmsd) and rmsd > 2.5:
        barrel_status = "high_rmsd_check"

    mutation_status = "ok"
    if missing_mutation:
        mutation_status = f"missing_CA_{','.join(map(str, missing_mutation))}"
    elif not math.isnan(mutation_plddt) and mutation_plddt < 70.0:
        mutation_status = "low_mutation_site_plddt_check"

    recommended = (
        chromophore_status == "ok"
        and barrel_status == "ok"
        and mutation_status == "ok"
        and (math.isnan(mean_plddt) or mean_plddt >= 70.0)
    )
    notes = [
        f"chromophore_local_plddt={_fmt_float(chromophore_plddt) or 'NA'}",
        f"mutation_site_local_plddt={_fmt_float(mutation_plddt) or 'NA'}",
    ]
    return {
        "candidate_id": candidate_id,
        "structure_file": str(structure_file),
        "aligned_ca_count": len(common_positions),
        "rmsd_to_2b3p": _fmt_float(rmsd),
        "mean_plddt": _fmt_float(mean_plddt),
        "chromophore_region_status": chromophore_status,
        "barrel_integrity_status": barrel_status,
        "mutation_site_status": mutation_status,
        "recommended_for_final_submission": recommended,
        "qc_notes": "; ".join(notes),
    }


def run_qc(results_dir: Path, reference_pdb: Path, output_csv: Path) -> list[dict[str, object]]:
    """运行结构 QC；空目录时写空表，不抛错。"""

    structure_files = find_structure_files(results_dir)
    if not structure_files:
        write_qc_rows([], output_csv)
        print(f"未发现 AlphaFold 结构文件，已写出空 QC 表：{output_csv}")
        return []
    if not reference_pdb.is_file():
        raise FileNotFoundError(f"找不到参考结构：{reference_pdb}")

    rows = [analyze_structure_file(path, results_dir, reference_pdb) for path in structure_files]
    write_qc_rows(rows, output_csv)
    print(f"结构 QC 完成：{len(rows)} 个结构，输出 = {output_csv}")
    return rows


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="分析 AlphaFold 下载结构，与 2B3P 对齐并输出结构 QC 表。",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR, help="AlphaFold 结果目录")
    parser.add_argument("--reference-pdb", type=Path, default=DEFAULT_REFERENCE_PDB, help="参考 2B3P PDB")
    parser.add_argument("--output-csv", type=Path, default=DEFAULT_OUTPUT_CSV, help="结构 QC 输出 CSV")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    run_qc(args.results_dir, args.reference_pdb, args.output_csv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
