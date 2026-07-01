# -*- coding: utf-8 -*-
from __future__ import annotations

import importlib.util
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
MPNN_SCRIPT = PROJECT_ROOT / "mpnn_outputs" / "scripts" / "run_mpnn_sfgfp.py"
PDB_2B3P = PROJECT_ROOT / "PDB" / "2b3p.pdb"


def load_mpnn_wrapper():
    spec = importlib.util.spec_from_file_location("run_mpnn_sfgfp", MPNN_SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_release_active_site_resseq_removes_only_allowed_mandatory_sites() -> None:
    """释放 145/148 应让亮度核心可设计，但 65-67 TYG 仍必须固定。"""

    mpnn = load_mpnn_wrapper()

    fixed_positions, fixed_labels, _mapping, _notes, diagnostics = mpnn.compute_fixed_positions(
        PDB_2B3P,
        "A",
        mpnn.CHROMOPHORE_RESIDUES,
        threshold_a=3.0,
        release_active_site_resseq={145, 148},
    )

    assert fixed_positions
    assert diagnostics["chromophore_lock_radius_a"] == 3.0
    assert diagnostics["released_active_site_resseq"] == [145, 148]
    assert not any(label.startswith("145 ") for label in fixed_labels)
    assert not any(label.startswith("148 ") for label in fixed_labels)
    assert any(label.startswith("65 ") for label in fixed_labels)
    assert any(label.startswith("66 ") for label in fixed_labels)
    assert any(label.startswith("67 ") for label in fixed_labels)


def test_build_aa_bias_lowers_acidic_bias_without_changing_mc_penalty() -> None:
    """D/E 酸性偏置可配置，M/C 氧化和二硫键风险惩罚保持原值。"""

    mpnn = load_mpnn_wrapper()

    bias = mpnn.build_aa_bias(acidic_bias=0.1)

    assert bias == {"D": 0.1, "E": 0.1, "M": -0.2, "C": -0.2}
