"""Two-stage educational genomic stream screening pipeline."""

from __future__ import annotations

from typing import Dict

from src.dna_repair_ecc import COMPLEMENT, verify_and_repair_strand
from src.epigenetics import (
    calculate_gibbs_stability,
    calculate_shannon_entropy,
    evaluate_chromatin_state,
    transcribe_and_translate,
)
from src.sequence import normalize_dna, validate_dna


def run_genomic_daq_pipeline(
    seq_id: str,
    dna_seq: str,
    complementary_seq: str,
    methylation_ratio: float,
) -> Dict[str, object]:
    """Run sequence checks followed by educational sequence metrics."""
    primary = normalize_dna(dna_seq)
    template = normalize_dna(complementary_seq)
    validation = validate_dna(primary)
    if not validation.valid:
        return {"seq_id": seq_id, "l1_trigger": "REJECT_INVALID_BASES", "invalid_symbols": validation.invalid_symbols}
    template_validation = validate_dna(template)
    if not template_validation.valid:
        return {"seq_id": seq_id, "l1_trigger": "REJECT_INVALID_TEMPLATE", "invalid_symbols": template_validation.invalid_symbols}
    if len(primary) != len(template):
        return {"seq_id": seq_id, "l1_trigger": "REJECT_LENGTH_MISMATCH", "primary_length": len(primary), "template_length": len(template)}
    mismatches = sum(1 for base, template_base in zip(primary, template) if COMPLEMENT[base] != template_base)
    l1_status = "PASS_NOMINAL" if mismatches == 0 else f"ALERT_MISMATCH_DETECTED ({mismatches})"
    repaired, repairs = verify_and_repair_strand(primary, template)
    entropy = calculate_shannon_entropy(primary)
    stacking_sum = calculate_gibbs_stability(primary)
    epigenetics = evaluate_chromatin_state(primary, methylation_ratio)
    silenced = "Heterochromatin" in str(epigenetics["chromatin_state"])
    mrna, protein = transcribe_and_translate(primary, silenced=silenced)
    return {
        "seq_id": seq_id,
        "l1_trigger": l1_status,
        "template_guided_repair_demo": {
            "repairs_needed": repairs,
            "corrected_primary_strand": repaired,
            "note": "The supplied template is assumed authoritative; this is not a biochemical repair simulation.",
        },
        "hlt_metrics": {
            "shannon_entropy_bits_per_base": round(entropy, 4),
            "gibbs_stacking_sum_kcal_mol": stacking_sum,
            "epigenetic_profile": epigenetics,
            "mrna_frame_0": mrna,
            "translated_polypeptide_frame_0": protein,
        },
    }
