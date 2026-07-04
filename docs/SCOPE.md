# Scope

`pfdhfr-caller` is deliberately narrow. This document states exactly what it does
and does not do, so the output is not read as more than it is.

## What it handles

- **Input.** One or more FASTA records, each a *P. falciparum* dhfr **coding
  sequence (CDS)** that is already **in frame** (translation starts at base 1).
  Each record is called independently and treated as a single, clonal sequence.
- **The four classic pyrimethamine-resistance codons: 51, 59, 108, 164**
  (1-based codon numbering). For each it prints the codon, the translated
  residue, and a wild-type/mutation label (e.g. `S108` for wild-type, `S108N`
  for a mutation). Any residue that differs from the 3D7 wild-type counts as a
  mutation and is labelled with the amino acid actually observed — not only the
  canonical resistance allele.
- **One combined category per sequence**, anchored on S108N as the pivotal
  mutation:
  - `sensitive` — wild-type at all four codons
  - `pyrimethamine resistance` — S108 mutated, fewer than three codons mutated
  - `high-level pyrimethamine resistance` — S108 mutated and at least three of the four codons mutated
  - `atypical genotype` — one or more codons mutated but S108 still wild-type
  - `indeterminate` — at least one codon could not be read

## Input assumptions and defensive behaviour

- The sequence is trusted to be a genuine, in-frame dhfr CDS. The tool does
  **not** validate the reading frame or check the start codon — it reads codon
  *n* as bases `3(n-1)+1 .. 3n`. It does, however, refuse to call a codon that
  translates to a stop (`*`) at a coding position, forcing `indeterminate`
  rather than reporting a spurious mutation.
- A codon that is untranslatable (`N`, a gap, or any non-`ACGT` character) or
  that translates to a stop (`*`) at a coding position forces the whole call to
  `indeterminate` (fail-safe — the tool will not guess).
- A CDS too short to reach codon 164 is a hard error, not a silent partial call.

## What it explicitly does NOT handle

- **Mixed / polyclonal infections.** Each sequence is treated as a single clonal
  CDS. There is no heterozygous or mixed-base calling; the tool cannot represent
  "both wild-type and mutant present" at a codon.
- **Raw sequencing reads, alignment, or variant calling.** Input is an
  assembled, in-frame CDS in FASTA — not FASTQ reads, not a BAM/CRAM alignment,
  not a VCF or pileup. (The engine file carries some pileup- and GFF-parsing
  helpers inherited from the source pipeline, but this caller does not use them.)
- **dhps or any other resistance gene.** This is dhfr only. Sulfadoxine–
  pyrimethamine (SP) resistance in practice also depends on dhps (and on local
  epidemiology); those are out of scope here.
- **Rarer dhfr markers.** Only codons 51, 59, 108 and 164 are examined. Other
  reported dhfr positions (for example 16, 50, 140) are not.
- **Genomic sequences that need gene-locating.** The tool does not find the gene,
  strip UTRs, handle introns/exons, or resolve strand. It expects the dhfr CDS to
  have already been extracted and placed in frame.

## Interpretation caveat

The combined category is a coarse, rule-based label — a convenience summary of
the four-codon genotype, not a clinical result. It is not an IC50, not a
treatment recommendation, and not a statement about SP efficacy, which depends on
the full dhfr + dhps haplotype and local context. Use it as a genotype summary,
nothing more.
