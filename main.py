import argparse
import logging
from typing import Dict, Tuple, Union, Optional
import os
from abc import ABC, abstractmethod
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction as GC


def setup_logging(log_file: str = "filter_fastq.log"):
    """Setting up logging to a file and console"""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[
            logging.FileHandler(log_file, encoding="utf-8"),
            logging.StreamHandler(),
        ],
    )


class BiologicalSequence(ABC):
    """
    Base class for biological sequence
    """

    _type = None  # MUST be overridden in child classes!
    _valid_chars = None  # WILL be overridden in child classes

    def __init__(self, sequence: str):
        """
        Sequence initialisation

        Args:
            sequence: biological sequence string
        """
        if self._type is None:
            raise NotImplementedError(
                f"Class {self.__class__.__name__} must define '_type' attribute. "
                f"Use DNASequence, RNASequence, or AminoAcidSequence explicitly."
            )
        self._sequence = sequence.upper()
        self._validate()

    def _validate(self):
        """
        Protected method for checking sequence.
        Uses _valid_chars defined in child classes.
        """
        if self._valid_chars is not None:
            for i, char in enumerate(self._sequence):
                if char not in self._valid_chars:
                    raise ValueError(
                        f"Position {i}: invalid character '{char}' for {self.__class__.__name__}. "
                        f"Only {','.join(sorted(self._valid_chars))} are allowed"
                    )

    def __len__(self) -> int:
        """Returns the sequence length."""
        return len(self._sequence)

    def __getitem__(self, index: Union[int, slice]):
        """Allows indexing and slicing"""
        result = self._sequence[index]
        if isinstance(index, slice):
            return self.__class__(result)
        return result

    def __str__(self) -> str:
        """Representation"""
        return (
            f"{self.__class__.__name__}: {self._sequence[:20]}... (length: {len(self)})"
        )

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}({self._sequence})"

    @abstractmethod
    def check_alphabet(self) -> bool:
        """Check if the sequence alphabet is valid"""
        return self._valid_chars is None or set(self._sequence).issubset(
            self._valid_chars
        )


class NucleicAcidSequence(BiologicalSequence):
    """
    Intermediate class for all nucleic acids (DNA and RNA).
    """

    _type = None  # still abstract, child classes will define
    _valid_chars = set()
    _complement_map = {}  # will be defined in child classes

    def __init__(self, sequence: str):
        """Use super to call the parent's constructor"""
        super().__init__(sequence)

    def complement(self):
        """
        Returns the complement of a nucleic acid sequence.
        Uses polymorphism through _complement_map in child classes.
        """
        if not self._complement_map:
            raise NotImplementedError(
                "Method complement must be called from DNASequence or RNASequence instances"
            )

        complemented = "".join(self._complement_map[base] for base in self._sequence)
        return self.__class__(complemented)

    def reverse(self):
        """Returns the reversed sequence."""
        return self.__class__(self._sequence[::-1])

    def reverse_complement(self):
        """Returns the reverse complement sequence."""
        return self.reverse().complement()

    def gc_content(self) -> float:
        """
        Calculates the GC composition (percentage of guanine and cytosine)
        """
        if len(self) == 0:
            return 0.0
        gc_count = self._sequence.count("G") + self._sequence.count("C")
        return round((gc_count / len(self)) * 100, 2)

    def check_alphabet(self) -> bool:
        """Check if the sequence alphabet is valid"""
        return set(self._sequence).issubset(self._valid_chars)


class DNASequence(NucleicAcidSequence):
    """
    Class for DNA sequence
    """

    _type = "DNA"
    _valid_chars = {"A", "T", "G", "C"}
    _complement_map = {"A": "T", "T": "A", "G": "C", "C": "G"}

    def transcribe(self):
        """Transcription of DNA into RNA (replacement of T with U)."""
        rna_seq = self._sequence.replace("T", "U")
        return RNASequence(rna_seq)


class RNASequence(NucleicAcidSequence):
    """
    Class for RNA sequence
    """

    _type = "RNA"
    _valid_chars = {"A", "U", "G", "C"}
    _complement_map = {"A": "U", "U": "A", "G": "C", "C": "G"}


class AminoAcidSequence(BiologicalSequence):
    """
    Class for protein/amino acid sequence
    """

    _type = "protein"
    _valid_chars = set("ACDEFGHIKLMNPQRSTVWY")

    def molecular_weight(self) -> float:
        """
        Calculates approximate molecular weight of the protein.
        Based on average amino acid mass ~110 Da.
        """
        return round(len(self._sequence) * 110, 2)

    def check_alphabet(self) -> bool:
        """Check if the sequence alphabet is valid"""
        return set(self._sequence).issubset(self._valid_chars)


def filter_fastq(
    input_fastq: str,
    output_fastq: str,
    gc_bounds: Optional[Union[Tuple[float, float], float]] = (0, 100),
    length_bounds: Optional[Union[Tuple[int, int], int]] = (0, 2**32),
    quality_threshold: float = 0,
) -> None:
    """
    Filters FASTQ sequences by GC content, length, and average quality thresholds using Biopython.

    Args:
        input_fastq (str): Path to input FASTQ file.
        output_fastq (str): Path to output FASTQ file.
        gc_bounds (tuple or float, optional): Allowed GC content range or upper bound.
        length_bounds (tuple or int, optional): Allowed sequence length range or upper bound.
        quality_threshold (float, optional): Minimum average Phred quality score.

    Returns:
        None
    """

    logging.info(f"Starting filtering: {input_fastq} -> {output_fastq}")

    # Check input file
    if not os.path.exists(input_fastq):
        logging.error(f"Input file not found: {input_fastq}")
        raise FileNotFoundError(f"Input FASTQ file not found: {input_fastq}")

    # Check output file
    if os.path.exists(output_fastq):
        logging.error(f"Output file already exists: {output_fastq}")
        raise ValueError(f"Output file already exists: {output_fastq}")

    # Process bounds
    if isinstance(gc_bounds, (int, float)):
        gc_bounds = (0, float(gc_bounds))
    elif isinstance(gc_bounds, tuple) and len(gc_bounds) == 2:
        gc_bounds = (gc_bounds[0] / 100, gc_bounds[1] / 100)
    if isinstance(length_bounds, (int, float)):
        length_bounds = (0, int(length_bounds))

    # Create output directory
    output_dir = os.path.dirname(output_fastq)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    total_records = 0
    filtered_records = 0

    # Filter using Biopython
    with open(output_fastq, "w") as out_handle:
        for record in SeqIO.parse(input_fastq, "fastq"):
            total_records += 1
            # Check length
            length = len(record.seq)
            if not (length_bounds[0] <= length <= length_bounds[1]):
                continue

            # Check GC content
            gc = GC(record.seq)
            if not (gc_bounds[0] <= gc <= gc_bounds[1]):
                continue

            # Check quality
            if (
                record.letter_annotations
                and "phred_quality" in record.letter_annotations
            ):
                avg_quality = sum(record.letter_annotations["phred_quality"]) / length
                if avg_quality < quality_threshold:
                    continue

            # Write filtered record
            SeqIO.write(record, out_handle, "fastq")

            filtered_records += 1

    logging.info(
        f"Filtering completed: {filtered_records}/{total_records} sequences kept"
    )


def main():
    parser = argparse.ArgumentParser(
        description="Filter FASTQ sequences by GC content, length, and quality"
    )

    parser.add_argument("--input", "-i", required=True, help="Path to input FASTQ file")

    parser.add_argument(
        "--output", "-o", required=True, help="Path to output FASTQ file"
    )

    parser.add_argument(
        "--gc-bounds",
        "-g",
        type=float,
        nargs="+",
        default=(0, 100),
        help="GC bounds: single value (max) or two values (min max)",
    )

    parser.add_argument(
        "--length-bounds",
        "-l",
        type=int,
        nargs="+",
        default=(0, 2**32),
        help="Length bounds: single value (max) or two values (min max)",
    )

    parser.add_argument(
        "--quality",
        "-q",
        type=float,
        default=0,
        help="Minimum average quality threshold",
    )

    parser.add_argument("--log", default="filter_fastq.log", help="Path to log file")

    args = parser.parse_args()

    setup_logging(args.log)

    logging.info(f"Starting filtering: {args.input} -> {args.output}")

    if len(args.gc_bounds) == 1:
        gc_bounds = (0, args.gc_bounds[0])
    else:
        gc_bounds = (args.gc_bounds[0], args.gc_bounds[1])

    if len(args.length_bounds) == 1:
        length_bounds = (0, args.length_bounds[0])
    else:
        length_bounds = (args.length_bounds[0], args.length_bounds[1])

    try:
        filter_fastq(
            input_fastq=args.input,
            output_fastq=args.output,
            gc_bounds=gc_bounds,
            length_bounds=length_bounds,
            quality_threshold=args.quality,
        )
        logging.info("Filtering completed successfully")
    except Exception as e:
        logging.error(f"Error during filtering: {str(e)}")
        raise


if __name__ == "__main__":
    main()
