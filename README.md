# Bioinformatics-Utilities

A Python package providing object-oriented tools for working with biological sequences (DNA, RNA, proteins) and filtering FASTQ files using Biopython.

---

## Features

- OOP design for biological sequences (DNA, RNA, proteins)
- Sequence validation, complement, reverse, reverse complement operations
- DNA to RNA transcription
- GC content calculation
- Protein molecular weight estimation
- FASTQ filtering using Biopython (GC content, length, quality)

---

## Classes Overview

### BiologicalSequence (abstract)
Base class for all biological sequences providing common interface:
- `__len__()` - get sequence length
- `__getitem__()` - indexing and slicing
- `__str__()` - string representation
- `check_alphabet()` - validate sequence characters

### NucleicAcidSequence
Intermediate class for DNA and RNA sequences:
- `complement()` - get complementary sequence (polymorphic)
- `reverse()` - get reversed sequence
- `reverse_complement()` - get reverse complement
- `gc_content()` - calculate GC percentage

### DNASequence
Class for DNA sequences:
- `transcribe()` - transcribe DNA to RNA

### RNASequence
Class for RNA sequences

### AminoAcidSequence
Class for protein sequences:
- `molecular_weight()` - calculate approximate molecular weight

---

## Working with sequences using OOP

```python
from main import DNASequence, RNASequence, AminoAcidSequence

# DNA operations
dna = DNASequence("ATGC")
print(f"DNA: {dna}")
print(f"Complement: {dna.complement()}")
print(f"Reverse: {dna.reverse()}")
print(f"Reverse complement: {dna.reverse_complement()}")
print(f"GC content: {dna.gc_content()}%")

# Transcription
rna = dna.transcribe()
print(f"Transcribed RNA: {rna}")

# RNA operations
rna2 = RNASequence("AUCG")
print(f"RNA complement: {rna2.complement()}")

# Protein operations
protein = AminoAcidSequence("ACDEFGHIKLMNPQRSTVWY")
print(f"Protein MW: {protein.molecular_weight()} Da")
```

---

## Filtering FASTQ reads with Biopython

Uses Biopython for efficient FASTQ filtering:

```python
from main import filter_fastq

filter_fastq(
    input_fastq="input_reads.fastq",
    output_fastq="filtered_reads.fastq",
    gc_bounds=(40, 60),
    length_bounds=(5, 100),
    quality_threshold=30
)
```

Parameters:

- `input_fastq`: Path to the input FASTQ file.
- `output_fastq`: Path where filtered reads will be saved.
- `gc_bounds`: Allowed GC content range in %, e.g. `(40, 60)` or a single upper bound `60`.
- `length_bounds`: Allowed sequence length range, e.g. `(50, 150)` or single max length `150`.
- `quality_threshold`: Minimum average Phred+33 quality score (default 0).

Output
The function creates a new FASTQ file containing only the reads that pass all specified filters. If no reads pass the filters, an empty file is created.
---

