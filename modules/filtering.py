from typing import Dict, Tuple, Union, Optional

def gc_content(sequence: str) -> float:
    """
    Calculates GC-content percentage of the given nucleotide sequence.

    Args:
        sequence (str): Nucleotide sequence.

    Returns:
        float: GC content as a percentage (0 to 100).
    """
    gc_count = sum(1 for nt in sequence if nt in "GCgc")
    if not sequence:
        return 0
    return (gc_count / len(sequence)) * 100


def average_quality(quality_string: str) -> float:
    """
    Calculates the average quality score of a read on the Phred+33 scale.

    Args:
        quality_string (str): Quality string encoded in Phred+33 format.

    Returns:
        float: Average quality score.
    """
    scores = [ord(char) - 33 for char in quality_string]
    if not scores:
        return 0
    return sum(scores) / len(scores)


def in_bounds(
    value: float,
    bounds: Optional[Union[Tuple[float, float], float]],
    default_bounds: Tuple[float, float],
) -> bool:
    """
    Checks if a value is within the specified bounds.

    Args:
        value (float): Value to check.
        bounds (tuple or float, optional): Range bounds or upper bound.
        default_bounds (tuple): Default bounds to use if 'bounds' is None.

    Returns:
        bool: True if value falls within bounds, otherwise False.
    """
    if bounds is None:
        bounds = default_bounds
    if isinstance(bounds, (int, float)):
        lower, upper = 0, bounds
    else:
        lower, upper = bounds
    return lower <= value <= upper
