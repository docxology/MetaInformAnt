"""Regression tests for the 2026-12-24 deep audit findings."""

from __future__ import annotations

import math

import pytest

from metainformant.math.evolutionary_dynamics.core import replicator_derivative, replicator_step
from metainformant.math.population_genetics.core import (
    mutation_selection_balance_dominant,
    mutation_selection_balance_recessive,
)


class TestReplicatorNormalization:
    def test_non_normalized_input_matches_normalized(self) -> None:
        matrix = [[1.0, 0.0], [0.0, 2.0]]
        from_normalized = replicator_step([0.5, 0.5], matrix, dt=0.1)
        from_unnormalized = replicator_step([2.0, 2.0], matrix, dt=0.1)
        assert from_normalized == pytest.approx([0.4875, 0.5125])
        assert from_unnormalized == pytest.approx(from_normalized)

    def test_derivative_matches_normalized_input(self) -> None:
        matrix = [[1.0, 0.0], [0.0, 2.0]]
        assert replicator_derivative([2.0, 2.0], matrix) == pytest.approx(replicator_derivative([0.5, 0.5], matrix))


class TestReplicatorValidation:
    @pytest.mark.parametrize("bad", [[0.0, 0.0], [1.0, -1.0], [], [float("nan"), 1.0], [float("inf"), 1.0]])
    def test_invalid_frequencies_rejected_in_derivative_and_step(self, bad: list[float]) -> None:
        matrix = [[1.0, 0.0], [0.0, 2.0]]
        with pytest.raises(ValueError):
            replicator_derivative(bad, matrix)
        with pytest.raises(ValueError):
            replicator_step(bad, matrix)

    def test_invalid_fitness_matrix_rejected(self) -> None:
        with pytest.raises(ValueError):
            replicator_derivative([0.5, 0.5], [[1.0, 0.0]])
        with pytest.raises(ValueError):
            replicator_derivative([0.5, 0.5], [[1.0, float("nan")], [0.0, 2.0]])
        with pytest.raises(ValueError):
            replicator_step([0.5, 0.5], [[1.0, 0.0], [0.0, 2.0]], dt=float("nan"))


class TestMutationSelectionValidation:
    @pytest.mark.parametrize("func", [mutation_selection_balance_dominant, mutation_selection_balance_recessive])
    @pytest.mark.parametrize(
        ("mu", "s"),
        [
            (0.01, 0.0),
            (0.01, -0.1),
            (-0.01, 0.1),
            (0.2, 0.1),
            (float("nan"), 0.1),
            (0.01, float("nan")),
            (0.01, float("inf")),
        ],
    )
    def test_invalid_domains_raise_value_error(self, func, mu: float, s: float) -> None:
        with pytest.raises(ValueError):
            func(mu, s)

    def test_valid_values(self) -> None:
        assert mutation_selection_balance_dominant(0.01, 0.1) == pytest.approx(0.1)
        assert mutation_selection_balance_recessive(0.01, 0.1) == pytest.approx(math.sqrt(0.1))
        assert mutation_selection_balance_dominant(0.0, 0.1) == 0.0
