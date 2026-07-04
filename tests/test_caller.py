"""Reproducible checks for pfdhfr-caller.

Run: python3 tests/test_caller.py
Every check states its expected result and fails loudly if reality differs.
No test framework required — plain asserts, so anyone can run it anywhere.
"""
import sys
from pathlib import Path

# make src/ importable
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from call_pfdhfr import DHFR_PANEL, extract_codon, classify, label_kind
from engine import read_fasta, translate_codon, amino_acid_call


def call_sequence(seq: str) -> tuple[list[str], str]:
    """Return (labels, category) for an in-frame CDS string."""
    seq = seq.upper().replace("\n", "").replace(" ", "")
    labels = []
    for codon_number, wt in DHFR_PANEL:
        codon = extract_codon(seq, codon_number)
        obs = translate_codon(codon)
        labels.append(amino_acid_call(wt, obs, codon_number))
    return labels, classify(labels)


def build_cds(overrides: dict[int, str], length: int = 170) -> str:
    codons = ["GCT"] * length
    for pos, cod in overrides.items():
        codons[pos - 1] = cod
    return "".join(codons)


PASS, FAIL = 0, 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  PASS  {name}")
    else:
        FAIL += 1
        print(f"  FAIL  {name}   {detail}")


print("pfdhfr-caller test harness\n")

# --- Check 1: synthetic wild-type -> sensitive ---
labels, cat = call_sequence(build_cds({51: "AAT", 59: "TGT", 108: "AGC", 164: "ATT"}))
check("wild-type: all four codons WT",
      labels == ["N51", "C59", "S108", "I164"], f"got {labels}")
check("wild-type: category sensitive",
      cat.startswith("sensitive"), f"got '{cat}'")

# --- Check 2: synthetic triple mutant -> high-level resistance ---
labels, cat = call_sequence(build_cds({51: "ATT", 59: "CGT", 108: "AAC", 164: "ATT"}))
check("triple mutant: N51I C59R S108N detected, 164 WT",
      labels == ["N51I", "C59R", "S108N", "I164"], f"got {labels}")
check("triple mutant: category high-level resistance",
      cat.startswith("high-level"), f"got '{cat}'")

# --- Check 3: real 3D7 reference (if present) -> sensitive ---
real = Path(__file__).resolve().parent.parent / "data" / "3d7_dhfrts_real.fasta"
if real.exists():
    seq = next(iter(read_fasta(real).values()))
    labels, cat = call_sequence(seq)
    check("real 3D7: codon 108 reads Ser (frame confirmed)",
          labels[2] == "S108", f"got {labels[2]}")
    check("real 3D7: all four codons WT, sensitive",
          labels == ["N51", "C59", "S108", "I164"] and cat.startswith("sensitive"),
          f"got {labels}, '{cat}'")
else:
    print("  SKIP  real 3D7 checks (data/3d7_dhfrts_real.fasta not found)")

# --- Check 4: honest edge case — ambiguous codon -> indeterminate ---
labels, cat = call_sequence(build_cds({51: "AAT", 59: "TGT", 108: "ANC", 164: "ATT"}))
check("ambiguous codon at 108 -> indeterminate (fails safe)",
      label_kind(labels[2]) == "ambig" and cat.startswith("indeterminate"),
      f"got {labels[2]}, '{cat}'")

# --- Check 5: stop codon where a residue is expected -> indeterminate ---
labels, cat = call_sequence(build_cds({51: "AAT", 59: "TGT", 108: "TAA", 164: "ATT"}))
check("stop codon at 108 -> indeterminate (not called as a mutation)",
      label_kind(labels[2]) == "ambig" and cat.startswith("indeterminate"),
      f"got {labels[2]}, '{cat}'")

print(f"\n{PASS} passed, {FAIL} failed")
sys.exit(1 if FAIL else 0)
