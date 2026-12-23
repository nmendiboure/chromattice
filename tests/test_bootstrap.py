"""The bootstrap finds the noise we know."""

import numpy as np

from chromattice.analysis import bootstrap


def test_noise_of_a_sum(monkeypatch):
    """100 nuclei with 0 or 1 contact: the total moves by sqrt(100) / 2."""
    monkeypatch.setattr(bootstrap, "N_DRAWS", 2000)
    count = np.arange(100) % 2
    # 1 contact between beads 0 and 1, both in the first bin
    nuclei = [(np.array([1]), np.array([c])) for c in count]
    contacts = bootstrap.stack_nuclei(
        nuclei, np.zeros(3, int), np.arange(3) * 5000, 40_000)
    assert bootstrap.add_up(contacts)[0, 0] == 50
    totals = [m[0, 0] for m in bootstrap.draw_maps(contacts)]
    np.testing.assert_allclose(np.mean(totals), 50, rtol=0.02)
    np.testing.assert_allclose(np.std(totals), 5, rtol=0.1)


def test_map_is_symmetric():
    # beads 0, 1 and 2 in bins 0, 0 and 1: contacts 0-2 (twice) and 1-2
    nuclei = [(np.array([2, 5]), np.array([2, 1]))]
    contacts = bootstrap.stack_nuclei(
        nuclei, np.zeros(3, int), np.array([0, 5000, 10_000]), 10_000)
    m = bootstrap.add_up(contacts)
    assert m[0, 1] == m[1, 0] == 3 and m.sum() == 6
