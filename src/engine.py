from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


GENETIC_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class CodonContext:
    chrom: str
    codon_number: int
    codon_start: int
    codon_end: int
    variant_position: int
    reference_plus_codon: str
    reference_coding_codon: str
    reference_amino_acid: str
    reference_plus_allele: str
    alternate_plus_allele: str
    alternate_coding_codon: str
    alternate_amino_acid: str


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1].upper()


def translate_codon(codon: str) -> str:
    codon = codon.upper()
    if len(codon) != 3 or any(base not in "ACGT" for base in codon):
        return "X"
    return GENETIC_CODE[codon]


def minus_strand_codon_coordinates(cds_start: int, cds_end: int, codon_number: int) -> tuple[int, int]:
    """Return 1-based inclusive genomic bounds for a codon on a single-exon minus-strand CDS."""
    if codon_number < 1:
        raise ValueError("codon_number must be >= 1")
    codon_high = cds_end - ((codon_number - 1) * 3)
    codon_low = codon_high - 2
    if codon_low < cds_start:
        raise ValueError("codon is outside the CDS")
    return codon_low, codon_high


def coding_codon_from_plus_strand(plus_codon: str, strand: str) -> str:
    if strand == "+":
        return plus_codon.upper()
    if strand == "-":
        return reverse_complement(plus_codon)
    raise ValueError(f"invalid strand: {strand}")


def apply_plus_allele_to_codon(plus_codon: str, codon_start: int, position: int, allele: str) -> str:
    offset = position - codon_start
    if offset < 0 or offset >= len(plus_codon):
        raise ValueError("position is outside codon")
    bases = list(plus_codon.upper())
    bases[offset] = allele.upper()
    return "".join(bases)


def amino_acid_call(reference_aa: str, observed_aa: str, codon_number: int) -> str:
    if observed_aa == "X":
        return f"{reference_aa}{codon_number}?"
    if observed_aa == reference_aa:
        return f"{reference_aa}{codon_number}"
    return f"{reference_aa}{codon_number}{observed_aa}"


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name: str | None = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.upper())
    return {key: "".join(value) for key, value in seqs.items()}


def parse_attributes(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in raw.split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        attrs[key] = value
    return attrs


def parse_gff_gene(path: Path, gene_id: str) -> dict[str, str | int]:
    gene: dict[str, str | int] | None = None
    cds_records: list[dict[str, str | int]] = []
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            chrom, source, feature, start, end, score, strand, phase, attributes = fields
            attrs = parse_attributes(attributes)
            if feature == "gene" and attrs.get("ID") == gene_id:
                gene = {
                    "chrom": chrom,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                    "phase": phase,
                    "description": attrs.get("description", ""),
                }
            if feature == "CDS" and gene_id in attrs.get("Parent", ""):
                cds_records.append({
                    "chrom": chrom,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                    "phase": phase,
                })
    if gene is None:
        raise ValueError(f"{gene_id} not found in {path}")
    if len(cds_records) != 1:
        raise ValueError(f"expected one CDS for {gene_id}, found {len(cds_records)}")
    gene["cds_phase"] = cds_records[0]["phase"]
    return gene


def parse_mpileup_bases(bases: str, reference_base: str) -> dict[str, int]:
    counts = {base: 0 for base in "ACGTN"}
    i = 0
    reference_base = reference_base.upper()
    while i < len(bases):
        char = bases[i]
        if char == "^":
            i += 2
            continue
        if char == "$":
            i += 1
            continue
        if char in "+-":
            i += 1
            j = i
            while j < len(bases) and bases[j].isdigit():
                j += 1
            length = int(bases[i:j] or "0")
            i = j + length
            continue
        if char in ".,":  # reference match on forward/reverse strand
            counts[reference_base] += 1
        elif char.upper() in counts:
            counts[char.upper()] += 1
        i += 1
    return counts


def majority_plus_allele(counts: dict[str, int], reference: str) -> str | None:
    observed = {base: count for base, count in counts.items() if base in "ACGT" and count > 0}
    if not observed:
        return None
    max_count = max(observed.values())
    winners = sorted(base for base, count in observed.items() if count == max_count)
    if len(winners) == 1:
        return winners[0]
    reference = reference.upper()
    return reference if reference in winners else winners[0]
