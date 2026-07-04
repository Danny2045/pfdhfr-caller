# pfdhfr-caller

Call the classic pyrimethamine-resistance mutations in *Plasmodium falciparum*
dihydrofolate reductase (dhfr) from an in-frame coding sequence.

Given a FASTA of a dhfr coding sequence (CDS), the tool reads codons 51, 59, 108
and 164, translates each, compares it to the wild-type (3D7) residue, and prints
the per-codon call plus a single combined resistance category.

It is deliberately small. For an explicit statement of what it does and does not
cover, see [`docs/SCOPE.md`](docs/SCOPE.md).

## What it checks

| Codon | Wild-type (3D7) | Canonical resistance mutation |
|------:|:---------------:|:------------------------------|
| 51    | N (Asn)         | N51I                          |
| 59    | C (Cys)         | C59R                          |
| 108   | S (Ser)         | S108N                         |
| 164   | I (Ile)         | I164L                         |

S108N is treated as the pivotal mutation; N51I, C59R and I164L stack on top of it
to raise the level. Any residue that differs from the wild-type counts as a
mutation and is labelled with the amino acid actually observed — not only the
canonical resistance allele.

## Combined categories it can emit

- `sensitive (wild-type at all four codons)`
- `pyrimethamine resistance` — S108 mutated, fewer than three codons mutated
- `high-level pyrimethamine resistance` — S108 mutated and at least three of the four codons mutated
- `atypical genotype (resistance codons mutated but S108 wild-type)`
- `indeterminate (one or more codons could not be read)`

The category is a coarse, rule-based summary of the four-codon genotype, not a
clinical recommendation. See [`docs/SCOPE.md`](docs/SCOPE.md).

## Run it

From the repository root:

```
python3 src/call_pfdhfr.py <dhfr_cds.fasta>
```

Run the tests (plain asserts, no framework required):

```
python3 tests/test_caller.py
```

## Example: real 3D7 reference

```
$ python3 src/call_pfdhfr.py data/3d7_dhfrts_real.fasta

>lcl|XM_001351443.1_cds_XP_001351479.1_1   (1827 bp)
  codon  51: AAT -> N   N51
  codon  59: TGT -> C   C59
  codon 108: AGC -> S   S108
  codon 164: ATA -> I   I164
  mutations: none
  category : sensitive (wild-type at all four codons)
```

The 3D7 reference is wild-type at all four codons. Codon 164 reads `ATA` here —
the same isoleucine reached by a different codon than the synthetic fixtures use
(`ATT`) — which confirms the tool is translating the real sequence rather than
echoing the input.

## Provenance

- **Engine** (`src/engine.py`): the codon-calling core used by this tool —
  `read_fasta`, `translate_codon`, `amino_acid_call` — was adapted from a kelch13
  (artemisinin-resistance) codon-calling pipeline.
- **DHFR panel constants** (codons 51/59/108/164 and their wild-type residues
  N/C/S/I): taken from prior structural work on these resistance positions.
- **Real reference** (`data/3d7_dhfrts_real.fasta`): the *P. falciparum* 3D7
  bifunctional dihydrofolate reductase–thymidylate synthase (dhfr-ts) CDS, NCBI
  RefSeq `XM_001351443.1` (protein `XP_001351479.1`), PlasmoDB locus
  `PF3D7_0417200`, 1827 bp.

## Repository layout

```
src/call_pfdhfr.py    CLI: FASTA CDS -> per-codon calls + combined category
src/engine.py         codon-calling core (adapted from the kelch13 pipeline)
tests/test_caller.py  7 self-contained checks (plain asserts)
data/                 real 3D7 reference + synthetic wild-type and triple-mutant fixtures
docs/SCOPE.md         explicit statement of what is and isn't in scope
```
