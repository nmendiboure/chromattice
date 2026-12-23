"""The yeast genome (S. cerevisiae, R64), cut into beads."""

from dataclasses import dataclass

import numpy as np

# name: (length, centromere position), in bp
CHROMOSOMES = {
    "I": (230218, 151465),
    "II": (813184, 238207),
    "III": (316620, 114385),
    "IV": (1531933, 449711),
    "V": (576874, 151987),
    "VI": (270161, 148510),
    "VII": (1090940, 496920),
    "VIII": (562643, 105586),
    "IX": (439888, 355629),
    "X": (745751, 436307),
    "XI": (666816, 440129),
    "XII": (1078177, 150828),
    "XIII": (924431, 268031),
    "XIV": (784333, 628758),
    "XV": (1091291, 326584),
    "XVI": (948066, 555957),
}

# The real rDNA has ~150 copies (> 1 Mb); the reference genome keeps only 2.
# Its real length keeps the two sides of chromosome XII apart. To get this
# effect we cut the chromosome in the middle of the rDNA: 16 chromosomes,
# but 17 chains. Both cut ends stay in the nucleolus (see rules.py).
RDNA_CHROMOSOME = 11  # XII, counting from 0
RDNA_START = 450_000
RDNA_END = 470_000

# Bead types
DNA, CENTROMERE, TELOMERE, RDNA = range(4)
TYPE_NAMES = ["dna", "centromere", "telomere", "rdna"]


@dataclass
class Genome:
    # One value per bead
    chromosome: np.ndarray
    chain: np.ndarray
    start_bp: np.ndarray
    bead_type: np.ndarray
    # One value per chromosome: bead numbers
    first: np.ndarray
    last: np.ndarray
    centromere: np.ndarray


def make_genome(bead_bp):
    length, centromere_bp = np.array(list(CHROMOSOMES.values())).T
    n_beads = -(-length // bead_bp)  # division rounded up
    last = np.cumsum(n_beads) - 1
    first = last - n_beads + 1
    centromere = first + centromere_bp // bead_bp

    chromosome = np.repeat(np.arange(len(CHROMOSOMES)), n_beads)
    start_bp = (np.arange(len(chromosome)) - first[chromosome]) * bead_bp

    in_rdna = (
        (chromosome == RDNA_CHROMOSOME)
        & (start_bp < RDNA_END)
        & (start_bp + bead_bp > RDNA_START)
    )
    rdna = np.flatnonzero(in_rdna)
    cut = rdna[len(rdna) // 2]
    chain = chromosome + (np.arange(len(chromosome)) >= cut)

    bead_type = np.where(in_rdna, RDNA, DNA)
    bead_type[centromere] = CENTROMERE
    bead_type[first] = bead_type[last] = TELOMERE

    return Genome(
        chromosome, chain, start_bp, bead_type, first, last, centromere
    )
