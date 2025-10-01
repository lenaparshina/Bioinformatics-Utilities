# Bioinformatics-Utilities

A concise Python package providing basic nucleotide sequence operations (DNA/RNA type checking, transcription, reverse, complement, reverse complement) and filtering of reads in FASTQ format by GC content, length, and average quality threshold.

---

## Features

- Validate sequences as DNA or RNA.
- Transcribe DNA to RNA.
- Reverse, complement, and reverse complement nucleotide sequences.
- Filter FASTQ reads based on customizable GC content range, sequence length, and average Phred+33 quality score.

---

### Running sequence tools on nucleotide sequences

Via the `run_dna_rna_tools` function in `main.py`:

```python
from main import run_dna_rna_tools

# Example: check if sequences are nucleic acids
result = run_dna_rna_tools("ATCG", "AUGC", "is_nucleic_acid")

# Transcribe DNA sequences
rna_seq = run_dna_rna_tools("ATCGT", "transcribe")

# Get reverse complements of sequences
rev_comp = run_dna_rna_tools("ATCG", "reverse_complement")
```

Supported procedures (last argument):

- `is_nucleic_acid`
- `transcribe`
- `reverse`
- `complement`
- `reverse_complement`

### Filtering FASTQ reads

Use `filter_fastq` from `main.py` by providing a dictionary of reads with sequence name keys and (sequence, quality) tuples as values:
    
```python    
from main import filter_fastq

fastq_data = {
"read1": ("ATCGATGC", "IIIIIIII"),
"read2": ("GCGTAT", "IIIIII")
}

filtered = filter_fastq(
fastq_data,
gc_bounds=(40, 60),
length_bounds=(5, 100),
quality_threshold=30
)
```

Parameters:

- `gc_bounds`: Allowed GC content range in %, e.g. `(40, 60)` or a single upper bound `60`.
- `length_bounds`: Allowed sequence length range, e.g. `(50, 150)` or single max length `150`.
- `quality_threshold`: Minimum average Phred+33 quality score (default 0).

---

## Contact

For questions or contributions, please open an issue or contact the maintainer at [lena_parshina5@mail.ru].