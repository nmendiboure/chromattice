"""Starting position of the chromosomes.

1. Place the 16 chromosomes as short parallel rods, on the SPB side.
2. Lengthen each rod by inserting beads at random places.
"""

from chromattice.lattice import MOVES, N_MOVES

SPACING = 4  # between two rods, in lattice units
MAX_ROUNDS = 100_000


def find_columns(lattice, allowed):
    """List the places for a rod: (x, y, half height)."""
    columns = []
    grid = range(0, lattice.half, SPACING)
    for x in [-v for v in grid if v > 0]:
        for y in sorted({*grid, *(-v for v in grid)}):
            z = 0
            while (allowed[lattice.site((x + z % 2, y, z))]
                   and allowed[lattice.site((x + z % 2, y, -z))]):
                z += 1
            if z > 8:  # shorter ones would be stuck against the wall
                columns.append((x, y, z - 1))
    return columns


def try_insert(path, free, lattice, bond_of_step, rng):
    """Try to insert one bead at a random place of the path."""
    k = rng.integers(len(path) - 1)
    # Replace the bond k -> k+1 by two bonds that lead to the same place.
    # They are the moves of a bead whose bonds are (0, bond).
    bond = bond_of_step[path[k + 1] - path[k]]
    option = rng.integers(N_MOVES[0, bond])
    new = path[k] + lattice.bond_step[MOVES[0, bond, option, 0]]
    if free[new]:
        free[new] = False
        path.insert(k + 1, new)


def place_chromosomes(genome, lattice, allowed, rng):
    """Return the site of each bead."""
    columns = find_columns(lattice, allowed)
    n_chromosomes = len(genome.first)
    if len(columns) < n_chromosomes:
        raise RuntimeError("Nucleus too small to place the 16 chromosomes")
    chosen = rng.permutation(columns)[:n_chromosomes]

    # Each chromosome = two arms that start from the centromere (z = 0). Each
    # arm goes up or down at random, independently: the nucleus remembers it
    # for a long time, so always sending them apart would bias the result.
    free = allowed.copy()
    arms = []
    for c, (x, y, height) in enumerate(chosen):
        left = genome.centromere[c] - genome.first[c] + 1
        right = genome.last[c] - genome.centromere[c] + 1
        inward = -1 if y > 0 else 1
        for n_beads, shift in ((left, 0), (right, inward)):
            side = rng.choice([-1, 1])
            path = [lattice.site((x, y, 0))]
            for z in range(1, min(n_beads, height)):
                # Zigzag between x and x+1, to stay on fcc sites
                xyz = (x + (z + shift) % 2, y + shift, side * z)
                path.append(lattice.site(xyz))
            free[path] = False
            arms.append((path, n_beads))

    # All arms grow together: one after the other, the first ones would
    # trap the last ones.
    bond_of_step = {step: b for b, step in enumerate(lattice.bond_step)}
    for _ in range(MAX_ROUNDS):
        growing = [path for path, n_beads in arms if len(path) < n_beads]
        if not growing:
            break
        for path in growing:
            try_insert(path, free, lattice, bond_of_step, rng)
    else:
        raise RuntimeError("No room left for the chromosomes: lower density")

    sites = []
    for (left, _), (right, _) in zip(arms[::2], arms[1::2]):
        sites += left[::-1] + right[1:]
    return sites
