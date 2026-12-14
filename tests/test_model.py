"""Check the predicted model on made-up ratios."""

import numpy as np
import pandas as pd

from chromattice.model import Model

PARAMETERS = {"a": [0, 1, "linear"], "b": [1, 100, "log"]}


def made_up_scan(n_points=60):
    """Ratio "r1" rises by 35 % along a; "r2" is 1 for b = 10, the middle
    of its range in log scale."""
    rng = np.random.default_rng(1)
    u = rng.random((n_points, 2))
    points = pd.DataFrame({"a": u[:, 0], "b": 100 ** u[:, 1]})
    ratios = pd.DataFrame({
        "r1": np.exp(0.3 * (u[:, 0] - 0.5)),
        "r2": np.exp(-0.2 * (u[:, 1] - 0.5) + 0.4 * (u[:, 1] - 0.5) ** 2),
    })
    return points, ratios


def test_the_model_finds_the_formula_back():
    points, ratios = made_up_scan()
    model = Model(points, ratios, PARAMETERS, pd.Series({"r1": 1, "r2": 1}))
    effects = model.effects()  # rows: a, b; columns: r1, r2
    np.testing.assert_allclose(effects[0, 0], 100 * (np.exp(0.3) - 1))
    np.testing.assert_allclose(effects[1, 0], 0, atol=1e-9)
    np.testing.assert_allclose(model.cross_check(), np.log(ratios), atol=1e-9)


def test_the_best_settings_give_ratios_of_1():
    points, ratios = made_up_scan()
    model = Model(points, ratios, PARAMETERS, pd.Series({"r1": 1, "r2": 1}))
    x = model.find_best()
    assert 0.49 < x[0] < 0.51  # a = 0.5
    assert model.gap_weighted(x)[0] < 1e-3
