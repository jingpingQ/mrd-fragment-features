"""Read the same hg19 bases and coordinates used by the feature scripts."""

from pathlib import Path

import numpy as np

from geometry import chrom


def fasta_index(fasta: Path) -> dict[int, tuple[int, int, int, int]]:
    index = {}
    with Path(str(fasta) + '.fai').open() as file:
        for line in file:
            name, *fields = line.rstrip().split('\t')
            number = chrom(name)
            if number:
                if number in index:
                    raise ValueError(f'Duplicate autosome in FASTA index: {name}')
                index[number] = tuple(map(int, fields[:4]))
    if set(index) != set(range(1, 23)):
        raise ValueError('FASTA index must contain every autosome from 1 through 22')
    return index


class Reference:
    def __init__(self, fasta: Path):
        self.index = fasta_index(fasta)
        self.lengths = {chromosome: record[0] for chromosome, record in self.index.items()}
        self.sequence = np.memmap(fasta, mode='r', dtype=np.uint8)
        self.nucleotides = np.full(256, 4, dtype=np.uint8)
        for base, number in zip('ACGTacgt', (0, 1, 2, 3, 0, 1, 2, 3)):
            self.nucleotides[ord(base)] = number

    def bases(self, chromosome, positions):
        length, start, line_bases, line_bytes = self.index[chromosome]
        if np.any(positions < 0) or np.any(positions >= length):
            raise ValueError('Requested bases extend beyond the FASTA contig')
        positions_in_file = start + (positions // line_bases) * line_bytes + positions % line_bases
        return self.nucleotides[self.sequence[positions_in_file]]
