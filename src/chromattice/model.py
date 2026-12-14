"""Predicted model: guess the ratios of settings that were not simulated.

For each ratio, a formula is fitted on the points of a scan:

    log(ratio) = a + sum over the settings of (b * x + c * x^2)

x is the place of a setting in its range, from -0.5 (lowest) to +0.5
(highest), in log scale when the range is log. Fitting = choosing a, b, c
by least squares: the ones that make the sum of (measured - predicted)^2
over all the points as small as possible. There is no term mixing two
settings: the model assumes their effects add up.

See docs/scoring.md for how to read what it gives.
"""

import numpy as np
from scipy.optimize import minimize

from chromattice.scan import to_unit

N_GROUPS = 5     # cross-validation: the points are cut in 5 groups
N_STARTS = 200   # random starting places to look for the best settings


def terms(x):
    """1, x and x^2 of each setting: (points, 1 + 2 * settings)."""
    x = np.atleast_2d(x) - 0.5
    return np.column_stack([np.ones(len(x)), x, x ** 2])


def fit(x, log_ratio):
    """Coefficients (a, b..., c...) of one ratio, by least squares.

    Points where the ratio is not a number (no contact at all) are left
    out.
    """
    ok = np.isfinite(log_ratio)
    coefficients, *_ = np.linalg.lstsq(terms(x[ok]), log_ratio[ok],
                                       rcond=None)
    return coefficients


class Model:
    """The formulas of all the ratios, fitted on a scan."""

    def __init__(self, points, ratios, parameters, weight):
        """points: settings of each point. ratios: measured ratios of each
        point. weight: weight of each ratio in gap_weighted."""
        self.parameters = parameters
        self.names = list(ratios.columns)
        self.weight = weight[self.names].to_numpy()
        self.x = to_unit(points, parameters).to_numpy()
        with np.errstate(divide="ignore"):
            self.log_ratio = np.log(ratios.to_numpy())
        self.coefficients = np.column_stack(
            [fit(self.x, y) for y in self.log_ratio.T])

    def predict(self, x):
        """Predicted log ratios: (points, ratios). x: from 0 to 1."""
        return terms(x) @ self.coefficients

    def gap_weighted(self, x):
        """Predicted gap_weighted (see score.py)."""
        return np.abs(self.predict(x)) @ self.weight / self.weight.sum()

    def effects(self):
        """Change of each ratio, in %, when one setting goes from the
        lowest to the highest value of its range, the others in the
        middle. +10 = the ratio is 10 % higher at the top of the range."""
        n = len(self.parameters)
        b = self.coefficients[1:n + 1]  # x^2 is the same at both ends
        return 100 * (np.exp(b) - 1)

    def cross_check(self, seed=0):
        """Predicted log ratio of each point by a model that did not see
        it: the points are cut in 5 groups, each group is predicted by a
        model fitted on the 4 others."""
        rng = np.random.default_rng(seed)
        group = rng.integers(N_GROUPS, size=len(self.x))
        predicted = np.full(self.log_ratio.shape, np.nan)
        for g in range(N_GROUPS):
            train, test = group != g, group == g
            coefficients = np.column_stack(
                [fit(self.x[train], y[train]) for y in self.log_ratio.T])
            predicted[test] = terms(self.x[test]) @ coefficients
        return predicted

    def find_best(self, seed=0):
        """Settings (0 to 1) with the lowest predicted gap_weighted.

        From each of 200 random places, walk downhill (L-BFGS-B, which
        follows the slope and stays inside the ranges) until no step goes
        lower; keep the lowest end.
        """
        def smooth_gap(x):  # |y| has a corner at 0: round it off
            y = self.predict(x)
            return np.sqrt(y ** 2 + 1e-6) @ self.weight / self.weight.sum()

        n = len(self.parameters)
        rng = np.random.default_rng(seed)
        ends = [minimize(smooth_gap, start, bounds=[(0, 1)] * n,
                         method="L-BFGS-B").x
                for start in rng.random((N_STARTS, n))]
        return min(ends, key=lambda x: self.gap_weighted(x)[0])
