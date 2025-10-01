from typing import Dict, Tuple, Union, Optional
from modules.sequence_tools import (
    is_nucleic_acid,
    transcribe,
    reverse,
    complement,
    reverse_complement,
)
from modules.filtering import gc_content, average_quality, in_bounds


def run_dna_rna_tools(*args: str):
    """
    Runs a specified procedure on provided sequences.

    Args:
        *args (str): One or more nucleotide sequences followed by the procedure name
                     ('is_nucleic_acid', 'transcribe', 'reverse', 'complement', 'reverse_complement').

    Returns:
        bool, str, or list: Result(s) of the procedure for each input sequence. Single return if one sequence.
    """
    if len(args) < 2:
        return False

    procedure = args[-1]
    sequences = args[:-1]

    results = []
    for seq in sequences:
        valid = is_nucleic_acid(seq)
        if not valid:
            if procedure == "is_nucleic_acid":
                results.append(False)
            else:
                results.append(False)
            continue

        if procedure == "is_nucleic_acid":
            results.append(True)
        elif procedure == "transcribe":
            results.append(transcribe(seq))
        elif procedure == "reverse":
            results.append(reverse(seq))
        elif procedure == "complement":
            results.append(complement(seq))
        elif procedure == "reverse_complement":
            results.append(reverse_complement(seq))
        else:
            raise ValueError(f"Неизвестная процедура: {procedure}")

    if len(results) == 1:
        return results[0]
    return results


def filter_fastq(
    seqs: Dict[str, Tuple[str, str]],
    gc_bounds: Optional[Union[Tuple[float, float], float]] = (0, 100),
    length_bounds: Optional[Union[Tuple[int, int], int]] = (0, 2**32),
    quality_threshold: float = 0,
) -> Dict[str, Tuple[str, str]]:
    """
    Filters FASTQ sequences by GC content, length, and average quality thresholds.

    Args:
        seqs (dict): Dictionary of sequences, keys are sequence names, values are tuples (sequence, quality).
        gc_bounds (tuple or float, optional): Allowed GC content range or upper bound (default (0, 100)).
        length_bounds (tuple or int, optional): Allowed sequence length range or upper bound (default (0, 2**32)).
        quality_threshold (float, optional): Minimum average Phred quality score (default 0).

    Returns:
        dict: Filtered dictionary of sequences satisfying all criteria.
    """
    filtered: Dict[str, Tuple[str, str]] = {}
    for name, (seq, qual) in seqs.items():
        gc = gc_content(seq)
        length = len(seq)
        avg_qual = average_quality(qual)

        if (
            in_bounds(gc, gc_bounds, (0, 100))
            and in_bounds(length, length_bounds, (0, 2**32))
            and avg_qual >= quality_threshold
        ):
            filtered[name] = (seq, qual)
    return filtered
