"""Population dynamics functions.

This module provides mathematical functions for population dynamics and chaos theory.
"""

from __future__ import annotations

from typing import List

import numpy as np

from metainformant.core.utils import logging

logger = logging.get_logger(__name__)


def logistic_map(r: float, x0: float, n_iterations: int | None = None, *, steps: int | None = None) -> List[float]:
    """Generate logistic map sequence.

    Args:
        r: Growth parameter (0 < r <= 4)
        x0: Initial population (0 < x0 < 1)
        n_iterations: Number of iterations to generate

    Returns:
        List of population values over time
    """
    if steps is not None:
        n_iterations = steps
    if n_iterations is None:
        raise ValueError("n_iterations or steps must be provided")
    if not (0 < r <= 4):
        raise ValueError("Growth parameter r must be in (0, 4]")
    if not (0 < x0 < 1):
        raise ValueError("Initial population x0 must be in (0, 1)")

    sequence = [x0]
    x = x0

    for _ in range(n_iterations):
        x = r * x * (1 - x)
        sequence.append(x)

    return sequence


def lotka_volterra_step(
    prey: float,
    predator: float,
    alpha: float = 1.0,
    beta: float = 0.1,
    gamma: float = 1.5,
    delta: float = 0.075,
    dt: float = 0.01,
) -> tuple[float, float]:
    """Single step of Lotka-Volterra predator-prey model.

    Args:
        prey: Current prey population
        predator: Current predator population
        alpha: Prey reproduction rate
        beta: Predation rate
        gamma: Predator death rate
        delta: Predator reproduction efficiency
        dt: Time step size

    Returns:
        Tuple of (new_prey, new_predator) after one time step
    """
    if prey < 0 or predator < 0:
        raise ValueError("Population sizes cannot be negative")

    # Lotka-Volterra equations:
    # d(prey)/dt = alpha * prey - beta * prey * predator
    # d(predator)/dt = -gamma * predator + delta * prey * predator

    d_prey = alpha * prey - beta * prey * predator
    d_predator = -gamma * predator + delta * prey * predator

    new_prey = prey + d_prey * dt
    new_predator = predator + d_predator * dt

    # Ensure populations don't go negative
    new_prey = max(0, new_prey)
    new_predator = max(0, new_predator)

    return new_prey, new_predator


def _validated_frequencies(frequencies: List[float]) -> np.ndarray:
    """Return a validated, normalized probability vector."""
    x = np.asarray(frequencies, dtype=float)
    if x.ndim != 1 or x.size == 0:
        raise ValueError("Frequency vector must be a non-empty one-dimensional sequence")
    if not np.all(np.isfinite(x)):
        raise ValueError("Frequencies must be finite numbers")
    if np.any(x < 0):
        raise ValueError("Frequencies must be non-negative")
    total = float(np.sum(x))
    if total <= 0:
        raise ValueError("Frequencies must sum to a positive value")
    if not np.isclose(total, 1.0):
        x = x / total
    return x


def _validated_fitness_matrix(fitness_matrix: np.ndarray, n_strategies: int) -> np.ndarray:
    """Return a finite square (n x n) fitness matrix."""
    matrix = np.asarray(fitness_matrix, dtype=float)
    if matrix.ndim != 2 or matrix.shape != (n_strategies, n_strategies):
        raise ValueError(
            f"Fitness matrix must be a square {n_strategies}x{n_strategies} matrix, got shape {matrix.shape}"
        )
    if not np.all(np.isfinite(matrix)):
        raise ValueError("Fitness matrix entries must be finite numbers")
    return matrix


def replicator_derivative(frequencies: List[float], fitness_matrix: np.ndarray) -> List[float]:
    """Calculate time derivatives for replicator dynamics.

    Args:
        frequencies: List of strategy frequencies (normalized if they do not sum to 1)
        fitness_matrix: Square payoff matrix for strategies

    Returns:
        List of time derivatives (dx/dt)

    Raises:
        ValueError: If frequencies are empty, non-finite, negative, or sum to zero,
            or if the fitness matrix is not square and finite.
    """
    x = _validated_frequencies(frequencies)
    matrix = _validated_fitness_matrix(fitness_matrix, int(x.size))

    # Average fitness of the population: x^T * A * x
    fitness = np.dot(matrix, x)
    avg_fitness = np.dot(x, fitness)

    # Replicator equation: dx_i/dt = x_i * (f_i(x) - phi(x))
    derivatives = x * (fitness - avg_fitness)

    return [float(d) for d in derivatives]


def replicator_step(frequencies: List[float], fitness_matrix: np.ndarray, dt: float = 0.1) -> List[float]:
    """Perform a single step of replicator dynamics.

    Args:
        frequencies: Current strategy frequencies
        fitness_matrix: Payoff matrix
        dt: Time step

    Returned frequencies are normalized from a single validated unit-simplex
    state, so non-normalized inputs follow the same trajectory as their
    normalized equivalents.

    Raises:
        ValueError: If frequencies are invalid or the time step is not a finite
            non-negative number.
    """
    if not np.isfinite(dt) or dt < 0:
        raise ValueError("dt must be a finite non-negative number")
    x = _validated_frequencies(frequencies)
    matrix = _validated_fitness_matrix(fitness_matrix, int(x.size))
    derivs = np.asarray(replicator_derivative([float(v) for v in x], matrix), dtype=float)
    new_freqs = x + derivs * dt

    # Normalize the updated state (the step preserves the unit simplex when dt is small)
    total = float(np.sum(new_freqs))
    if total <= 0:
        raise ValueError("Replicator step produced an invalid frequency vector")
    new_freqs = new_freqs / total

    return [float(f) for f in new_freqs]
