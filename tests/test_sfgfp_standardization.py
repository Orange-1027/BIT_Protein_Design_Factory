from __future__ import annotations

import csv
import sys
from pathlib import Path

from ESM3_sfgfp_generation_package.run_esm3_agent import (
    generate_smart_mask_sequence,
    project_mpnn_sequence_to_structure_prompt,
)
from pipelines.pipeline_smartmask import (
    build_saprot_standardized_command,
    collect_smart_mask_fastas,
    read_mpnn_seed_records,
    smart_mask_source_metadata,
    smart_mask_output_fasta_path,
)
from bit_protein_design.sfgfp_standardization import (
    build_standardized_candidate_pool,
    expand_visible_3di_to_sfgfp_238,
    export_top_saprot_for_alphafold,
    load_sfgfp_reference,
    read_fasta_records,
    standardize_to_sfgfp_238,
    write_fasta_records,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_2b3p_like_231_sequence_standardizes_to_full_238() -> None:
    wt_seq, _source = load_sfgfp_reference(PROJECT_ROOT)
    truncated_2b3p_like = wt_seq[1:232]

    standardized, meta = standardize_to_sfgfp_238(truncated_2b3p_like, wt_seq)

    assert meta["dropped"] is False
    assert standardized == wt_seq
    assert len(standardized) == 238
    assert standardized.startswith("M")
    assert standardized[64:67] == "TYG"
    assert standardized.endswith(wt_seq[-6:])


def test_wt_238_sequence_is_unchanged() -> None:
    wt_seq, _source = load_sfgfp_reference(PROJECT_ROOT)

    standardized, meta = standardize_to_sfgfp_238(wt_seq, wt_seq)

    assert meta["dropped"] is False
    assert standardized == wt_seq
    assert meta["forced_start_M"] is False
    assert meta["forced_TYG_65_67"] is False
    assert meta["forced_terminal_tail"] is False


def test_invalid_or_unalignable_sequences_are_dropped_in_manifest(tmp_path: Path) -> None:
    wt_seq, _source = load_sfgfp_reference(PROJECT_ROOT)
    source_fasta = tmp_path / "mixed.fa"
    output_fasta = tmp_path / "aligned_unified_sfgfp_238aa.fa"
    manifest_csv = tmp_path / "aligned_unified_sfgfp_238aa.manifest.csv"

    write_fasta_records(
        source_fasta,
        [
            ("good_wt", wt_seq),
            ("bad_illegal", wt_seq[:80] + "*BZ" + wt_seq[80:220]),
            ("bad_unalignable", "A" * 238),
        ],
    )

    summary = build_standardized_candidate_pool(
        [("test", source_fasta)],
        wt_seq,
        output_fasta,
        manifest_csv,
    )

    assert summary["kept_count"] == 1
    with manifest_csv.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))

    by_header = {row["original_header"]: row for row in rows}
    assert by_header["good_wt"]["dropped"] == "False"
    assert by_header["bad_illegal"]["dropped"] == "True"
    assert by_header["bad_illegal"]["drop_reason"] == "nonstandard_amino_acid"
    assert by_header["bad_unalignable"]["dropped"] == "True"
    assert by_header["bad_unalignable"]["drop_reason"].startswith("low_alignment_")


def test_full_238_3di_cache_length_and_missing_tokens() -> None:
    raw_visible_3di = "a" * 228

    full_3di = expand_visible_3di_to_sfgfp_238(raw_visible_3di)

    assert len(full_3di) == 238
    assert full_3di[0] == "#"
    assert full_3di[64:67] == "###"
    assert full_3di[232:238] == "######"
    assert full_3di.count("#") >= 1


def test_saprot_input_and_alphafold_export_sequences_are_identical(tmp_path: Path) -> None:
    wt_seq, _source = load_sfgfp_reference(PROJECT_ROOT)
    variant = wt_seq[:10] + ("A" if wt_seq[10] != "A" else "V") + wt_seq[11:]
    saprot_input_fasta = tmp_path / "aligned_unified_sfgfp_238aa.fa"
    saprot_scores_csv = tmp_path / "saprot_scores.csv"
    alphafold_fasta = tmp_path / "top15_standardized_238_saprot.for_alphafold.fa"
    alphafold_csv = tmp_path / "top15_standardized_238_saprot.for_alphafold.csv"

    scored_records = [
        ("std_sfgfp_238_0001", wt_seq),
        ("std_sfgfp_238_0002", variant),
    ]
    write_fasta_records(saprot_input_fasta, scored_records)
    with saprot_scores_csv.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["Rank", "Seq_ID", "PLL", "PLL_per_residue", "Length", "Sequence", "Description"],
        )
        writer.writeheader()
        for rank, (seq_id, sequence) in enumerate(scored_records, start=1):
            writer.writerow(
                {
                    "Rank": rank,
                    "Seq_ID": seq_id,
                    "PLL": f"{-600.0 - rank:.6f}",
                    "PLL_per_residue": "-2.5",
                    "Length": len(sequence),
                    "Sequence": sequence,
                    "Description": "test",
                }
            )

    export_top_saprot_for_alphafold(
        saprot_scores_csv,
        wt_seq,
        alphafold_fasta,
        alphafold_csv,
        top_n=2,
        source_fasta=saprot_input_fasta,
    )

    exported_sequences = [sequence for _header, sequence in read_fasta_records(alphafold_fasta)]
    scored_sequences = [sequence for _seq_id, sequence in scored_records]
    assert exported_sequences == scored_sequences
    with alphafold_csv.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["original_scored_sequence"] for row in rows] == scored_sequences
    assert [row["exported_sequence"] for row in rows] == scored_sequences


def test_mpnn_seed_reader_filters_by_length_and_top_n(tmp_path: Path) -> None:
    source_fasta = tmp_path / "mpnn.clean.fa"
    valid_231 = "A" * 63 + "TYG" + "V" * 165
    valid_234 = "A" * 64 + "TYG" + "V" * 167
    write_fasta_records(
        source_fasta,
        [
            ("valid_231", valid_231),
            ("invalid_symbol", valid_231[:-1] + "*"),
            ("valid_234_but_not_allowed", valid_234),
            ("second_valid_231", valid_231[:-1] + "A"),
        ],
    )

    seeds = read_mpnn_seed_records(source_fasta, top_n=1, allowed_lengths={231})

    assert len(seeds) == 1
    assert seeds[0].seed_id == "seed_0001"
    assert seeds[0].original_header == "valid_231"
    assert seeds[0].original_length == 231


def test_smart_mask_output_fasta_collection_uses_seed_source_names(tmp_path: Path) -> None:
    output_dir = tmp_path / "esm3_smart_mask_outputs"
    first = smart_mask_output_fasta_path(output_dir, "seed_0001", 0.2, 0.7)
    second = smart_mask_output_fasta_path(output_dir, "seed_0002", 0.2, 0.7)
    ignored = output_dir / "esm3_candidates.fa"
    write_fasta_records(first, [("candidate_1", "M" + "A" * 237)])
    write_fasta_records(second, [("candidate_2", "M" + "V" * 237)])
    write_fasta_records(ignored, [("ignored", "M" + "G" * 237)])

    collected = collect_smart_mask_fastas(output_dir)

    assert collected == [
        ("esm3_smart_mask_seed_0001", first),
        ("esm3_smart_mask_seed_0002", second),
    ]


def test_multiple_sources_manifest_tracks_source_and_smartmask_lineage(tmp_path: Path) -> None:
    wt_seq, _source = load_sfgfp_reference(PROJECT_ROOT)
    mpnn_fasta = tmp_path / "mpnn_2b3p.fa"
    smartmask_fasta = tmp_path / "esm3_smart_mask_seed_0001.fa"
    output_fasta = tmp_path / "aligned_unified_sfgfp_238aa.fa"
    manifest_csv = tmp_path / "aligned_unified_sfgfp_238aa.manifest.csv"
    variant = wt_seq[:25] + ("A" if wt_seq[25] != "A" else "V") + wt_seq[26:]

    write_fasta_records(mpnn_fasta, [("mpnn_seed", wt_seq[1:232])])
    write_fasta_records(smartmask_fasta, [("refined_seed_0001", variant)])

    summary = build_standardized_candidate_pool(
        [
            ("mpnn_2b3p", mpnn_fasta),
            ("esm3_smart_mask_seed_0001", smartmask_fasta),
        ],
        wt_seq,
        output_fasta,
        manifest_csv,
        source_metadata={
            "mpnn_2b3p": {"esm3_refinement_applied": False},
            "esm3_smart_mask_seed_0001": {
                "esm3_refinement_applied": True,
                "mpnn_seed_id": "seed_0001",
                "smart_mask_ratio": "0.20",
                "esm3_temperature": "0.70",
                "esm3_num_steps": 8,
            },
        },
    )

    assert summary["kept_count"] == 2
    with manifest_csv.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))

    by_source = {row["source"]: row for row in rows if row["dropped"] == "False"}
    assert set(by_source) == {"mpnn_2b3p", "esm3_smart_mask_seed_0001"}
    assert by_source["esm3_smart_mask_seed_0001"]["esm3_refinement_applied"] == "True"
    assert by_source["esm3_smart_mask_seed_0001"]["mpnn_seed_id"] == "seed_0001"
    assert by_source["esm3_smart_mask_seed_0001"]["smart_mask_ratio"] == "0.20"


def test_smart_mask_source_metadata_records_target_steering() -> None:
    # 只需要一个轻量对象，避免为了 metadata 测试读取真实 FASTA。
    seed_record = type(
        "SeedRecord",
        (),
        {
            "seed_id": "seed_0001",
            "original_header": "seed_0001",
            "original_length": 231,
            "sequence": "A" * 231,
        },
    )()

    metadata = smart_mask_source_metadata(
        seed_record,
        mask_ratio=0.2,
        temperature=0.7,
        num_steps=10,
        target_steering_enabled=True,
        target_steering_profile="balanced_v2",
        target_steering_mode="prompt_lock",
        target_steering_pairs_238="73Q,128S",
        target_steering_pairs_0based="68Q,123S",
    )

    assert metadata["target_steering_enabled"] is True
    assert metadata["target_steering_profile"] == "balanced_v2"
    assert metadata["target_steering_mode"] == "prompt_lock"
    assert metadata["target_steering_pairs_238"] == "73Q,128S"
    assert metadata["target_steering_pairs_0based"] == "68Q,123S"


def test_saprot_command_uses_standardized_238aa_input_path(tmp_path: Path) -> None:
    standardized_fasta = tmp_path / "mpnn_outputs" / "aligned_unified_sfgfp_238aa.fa"
    saprot_script = PROJECT_ROOT / "SaProt_critic_agent" / "run_saprot_agent.py"
    pdb_path = tmp_path / "2b3p.pdb"
    cache_path = tmp_path / "mpnn_outputs" / "2b3p_full238_for_saprot.3di.txt"
    output_dir = tmp_path / "saprot_outputs_standardized_238_smartmask"

    command = build_saprot_standardized_command(
        python_executable=sys.executable,
        saprot_script=saprot_script,
        input_fasta=standardized_fasta,
        output_dir=output_dir,
        pdb_path=pdb_path,
        foldseek_cache=cache_path,
        team_name="UnitTestTeam",
        top_k=15,
        mask_batch_size=1,
        dtype="float16",
    )

    assert command[command.index("--input") + 1] == str(standardized_fasta)
    assert command[command.index("--pdb") + 1] == str(pdb_path)
    assert command[command.index("--foldseek-cache") + 1] == str(cache_path)
    assert command[command.index("--output-dir") + 1] == str(output_dir)
    assert "--exclusion-list" not in command


def test_mpnn_231_seed_projects_to_esm3_visible_prompt_length() -> None:
    mpnn_seq = "A" * 63 + "TYG" + "V" * 165

    projected = project_mpnn_sequence_to_structure_prompt(mpnn_seq, prompt_length=228)

    assert len(projected.sequence) == 228
    assert projected.removed_pdb_positions == (65, 66, 67)
    assert projected.sequence == "A" * 63 + "V" * 165
    assert projected.pdb_to_prompt_position is not None
    assert projected.pdb_to_prompt_position[64] == 63
    assert 65 not in projected.pdb_to_prompt_position
    assert projected.pdb_to_prompt_position[68] == 64


def test_smart_mask_target_steering_prompt_lock_overrides_forced_residues() -> None:
    """target prompt lock 应能覆盖旧 forced residue，并避免这些位点被随机 mask。"""

    pdb_path = PROJECT_ROOT / "PDB" / "2b3p.pdb"
    seed = list("A" * 238)
    seed[0] = "M"
    seed[64:67] = list("TYG")
    seed[144] = "F"
    seed[205] = "V"

    smart_sequence, metadata = generate_smart_mask_sequence(
        pdb_path,
        "".join(seed),
        base_mask_ratio=1.0,
        target_steering_enabled=True,
        target_steering_profile={145: "Y", 206: "K"},
        target_steering_mode="prompt_lock",
        return_metadata=True,
    )

    assert smart_sequence[144] == "Y"
    assert smart_sequence[205] == "K"
    assert smart_sequence[64:67] == "TYG"
    assert metadata["target_steering_enabled"] is True
    assert metadata["target_steering_profile"] == "custom"
    assert metadata["target_steering_mode"] == "prompt_lock"
    assert metadata["target_steering_pairs_238"] == "145Y,206K"
    assert metadata["target_steering_pairs_0based"] == "144Y,205K"
