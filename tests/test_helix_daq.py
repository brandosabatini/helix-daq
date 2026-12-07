from __future__ import annotations

import pytest

from src.daq_trigger import run_genomic_daq_pipeline
from src.dna_repair_ecc import encode_with_repair_parity, verify_and_repair_strand
from src.epigenetics import (
    calculate_gibbs_stability,
    calculate_shannon_entropy,
    evaluate_chromatin_state,
    transcribe_and_translate,
)
from src.fasta import load_fasta
from src.sequence import normalize_dna, reverse_complement, validate_dna


def test_shannon_entropy_uniform():
    assert calculate_shannon_entropy("ACGT") == 2.0


def test_shannon_entropy_constant():
    assert calculate_shannon_entropy("AAAA") == 0.0


def test_shannon_entropy_empty():
    assert calculate_shannon_entropy("") == 0.0


def test_stacking_sum_gc_richer_is_lower_than_at_rich():
    assert calculate_gibbs_stability("GCGCGC") < calculate_gibbs_stability("ATATAT")


def test_stacking_sum_single_base():
    assert calculate_gibbs_stability("A") == 0.0


def test_stacking_rejects_ambiguous_symbols():
    with pytest.raises(ValueError):
        calculate_gibbs_stability("ATGN")


def test_epigenetic_heuristic_low_methylation():
    result = evaluate_chromatin_state("CGCGCGCGCG", methylation_ratio=0.1)
    assert result["chromatin_state"].startswith("Euchromatin")


def test_epigenetic_heuristic_high_methylation():
    result = evaluate_chromatin_state("CGCGCGCGCG", methylation_ratio=0.9)
    assert result["chromatin_state"].startswith("Heterochromatin")
    assert result["relative_transcription_rate"] == 0.0
    assert "heuristic" in result["model_note"].lower()


def test_epigenetic_rejects_out_of_range_methylation():
    with pytest.raises(ValueError):
        evaluate_chromatin_state("ACGT", 1.1)


def test_transcription_and_translation():
    mrna, protein = transcribe_and_translate("ATGGATTTATCTGCTCTTCGCGTT")
    assert mrna.startswith("AUG")
    assert protein.startswith("M-D-L-S-A-L-R-V")


def test_silenced_translation():
    mrna, protein = transcribe_and_translate("ATGGAT", silenced=True)
    assert mrna == ""
    assert protein == "[SILENCED_BY_METHYLATION_HEURISTIC]"


def test_template_guided_repair():
    repaired, count = verify_and_repair_strand("ATGC", "TCCG")
    assert repaired == "AGGC"
    assert count == 1


def test_template_repair_requires_equal_lengths():
    with pytest.raises(ValueError):
        verify_and_repair_strand("ATGC", "TAC")


def test_parity_encoding_groups_bases():
    assert encode_with_repair_parity("ACGT") == "00011011:0"


def test_parity_encoding_rejects_invalid_bases():
    with pytest.raises(ValueError):
        encode_with_repair_parity("ACGN")


def test_sequence_normalization():
    assert normalize_dna(" a c\ngt ") == "ACGT"


def test_sequence_validation():
    assert validate_dna("ACGT").valid
    assert not validate_dna("ACNT").valid


def test_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"


def test_pipeline_nominal():
    sequence = "ATGGATTTATCTGCTCTTCGCGTT"
    template = reverse_complement(sequence)[::-1]
    report = run_genomic_daq_pipeline("NOMINAL", sequence, template, 0.12)
    assert report["l1_trigger"] == "PASS_NOMINAL"
    assert report["hlt_metrics"]["translated_polypeptide_frame_0"].startswith("M-D-L-S-A-L-R-V")


def test_pipeline_reports_mismatch_and_repair_preview():
    report = run_genomic_daq_pipeline("MISMATCH", "ATGC", "TCCG", 0.1)
    assert report["l1_trigger"] == "ALERT_MISMATCH_DETECTED (1)"
    assert report["template_guided_repair_demo"]["corrected_primary_strand"] == "AGGC"


def test_pipeline_rejects_invalid_sequence():
    report = run_genomic_daq_pipeline("INVALID", "ATNX", "TACG", 0.1)
    assert report["l1_trigger"] == "REJECT_INVALID_BASES"


def test_pipeline_rejects_length_mismatch():
    report = run_genomic_daq_pipeline("LENGTH", "ATGC", "TAC", 0.1)
    assert report["l1_trigger"] == "REJECT_LENGTH_MISMATCH"


def test_fasta_reader_loads_bundled_synthetic_examples():
    records = load_fasta("data/demo_sequences.fasta")
    assert list(records) == ["DEMO_AT_RICH_ACTIVE", "DEMO_CPG_RICH_HYPERMETHYLATED"]
    assert records["DEMO_AT_RICH_ACTIVE"].startswith("ATG")


def test_fasta_rejects_sequence_before_header(tmp_path):
    path = tmp_path / "bad.fasta"
    path.write_text("ATGC\n", encoding="utf-8")
    with pytest.raises(ValueError):
        load_fasta(path)


def test_fasta_rejects_duplicate_ids(tmp_path):
    path = tmp_path / "duplicate.fasta"
    path.write_text(">same\nATGC\n>same\nCGTA\n", encoding="utf-8")
    with pytest.raises(ValueError):
        load_fasta(path)
