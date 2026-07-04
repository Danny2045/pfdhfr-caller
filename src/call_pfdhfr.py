"""pfdhfr-caller: call pyrimethamine-resistance mutations from a dhfr CDS FASTA.

Reuses the proven engine (src/engine.py, lifted from the Rwanda kelch13 pilot):
read_fasta, translate_codon, amino_acid_call. Constants for the four dhfr
resistance codons come from the resistance-rung structural work.

Engine label shapes (from amino_acid_call):
  'S108'   -> wild-type at codon 108
  'S108N'  -> mutation S->N at codon 108
  'S108?'  -> untranslatable/ambiguous codon (contains N, gap, or stop)
"""
import sys
from pathlib import Path

from engine import read_fasta, translate_codon, amino_acid_call

# The classic P. falciparum dhfr pyrimethamine-resistance panel.
# (codon_number, wild_type_aa) — verified against resistance-rung/src/geometry_scan.py
DHFR_PANEL = [(51, "N"), (59, "C"), (108, "S"), (164, "I")]


def label_kind(label: str) -> str:
    """Classify an engine label into 'wt', 'mut', or 'ambig'.

    A trailing '?' (untranslatable codon: N/gap/non-ACGT) or '*' (stop codon
    where a coding residue is expected) is ambiguous -> forces indeterminate.
    The tool refuses to call a biologically impossible/broken codon.
    """
    if label.endswith("?") or label.endswith("*"):
        return "ambig"
    # wild-type is 'AA' + number (e.g. 'S108'); mutation ends in an amino-acid letter
    return "mut" if label[-1].isalpha() and not label[-1].isdigit() else "wt"


def extract_codon(cds: str, codon_number: int) -> str:
    """Pull codon n (1-based) from an in-frame coding sequence."""
    start = (codon_number - 1) * 3
    codon = cds[start:start + 3]
    if len(codon) != 3:
        raise ValueError(
            f"CDS too short: need codon {codon_number} "
            f"(bases {start+1}-{start+3}) but sequence is {len(cds)} bp"
        )
    return codon


def classify(labels: list[str]) -> str:
    """Combined pyrimethamine-resistance category from the label set.

    S108N is the pivotal/primary resistance mutation. Additional mutations
    (N51I, C59R, I164L) stack on top to raise the level of resistance.
    """
    if any(label_kind(l) == "ambig" for l in labels):
        return "indeterminate (one or more codons could not be read)"
    muts = [l for l in labels if label_kind(l) == "mut"]
    has_108 = any(l.startswith("S108") and label_kind(l) == "mut" for l in labels)
    n = len(muts)
    if n == 0:
        return "sensitive (wild-type at all four codons)"
    if has_108 and n >= 3:
        return "high-level pyrimethamine resistance"
    if has_108:
        return "pyrimethamine resistance"
    return "atypical genotype (resistance codons mutated but S108 wild-type)"


def call(fasta_path: str) -> None:
    records = read_fasta(Path(fasta_path))
    if not records:
        sys.exit(f"No sequences found in {fasta_path}")

    for name, seq in records.items():
        seq = seq.upper().replace("\n", "").replace(" ", "")
        print(f"\n>{name}   ({len(seq)} bp)")
        labels = []
        for codon_number, wt in DHFR_PANEL:
            codon = extract_codon(seq, codon_number)
            obs_aa = translate_codon(codon)
            label = amino_acid_call(wt, obs_aa, codon_number)
            labels.append(label)
            print(f"  codon {codon_number:>3}: {codon} -> {obs_aa or '?'}   {label}")
        muts = [l for l in labels if label_kind(l) == "mut"] or ["none"]
        print(f"  mutations: {', '.join(muts)}")
        print(f"  category : {classify(labels)}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python src/call_pfdhfr.py <dhfr_cds.fasta>")
    call(sys.argv[1])
