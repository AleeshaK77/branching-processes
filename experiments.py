"""
Experiments for Galton-Watson branching processes.

Experiment 1: Compare generating-function predictions with Monte Carlo simulation.

Experiment 2:  Compare extinction behavior in subcritical, critical, and supercritical
    branching processes.
"""

from __future__ import annotations

import random

from branching import GaltonWatsonProcess
from generating_functions import ProbabilityGeneratingFunction
from simulation import (
    extinction_frequency,
    mean_population,
    simulate_many,
)


def experiment_1(
    probabilities: list[float],
    generations: int = 10,
    trials: int = 10_000,
) -> None:
    """
    Compare theoretical population growth and extinction probabilities
    with Monte Carlo estimates.
    """
    pgf = ProbabilityGeneratingFunction(probabilities)
    process = GaltonWatsonProcess(pgf)

    simulations = simulate_many(
        probabilities,
        initial_population=1,
        generations=generations,
        trials=trials,
    )

    print("=" * 72)
    print("Experiment 1: Theory vs. Monte Carlo")
    print("=" * 72)

    print(f"Offspring mean: {process.mean_offspring:.4f}")
    print(f"Trials: {trials}")
    print()

    print(
        f"{'Generation':>10}"
        f"{'E[Z_n]':>15}"
        f"{'Sim. mean':>15}"
        f"{'P(Z_n=0)':>15}"
        f"{'Sim. extinct':>15}"
    )

    print("-" * 72)

    for generation in range(generations + 1):
        theoretical_mean = process.expected_population(generation)
        empirical_mean = mean_population(simulations, generation)

        theoretical_extinction = process.extinction_by_generation(
            generation
        )
        empirical_extinction = extinction_frequency(
            simulations,
            generation,
        )

        print(
            f"{generation:>10}"
            f"{theoretical_mean:>15.4f}"
            f"{empirical_mean:>15.4f}"
            f"{theoretical_extinction:>15.6f}"
            f"{empirical_extinction:>15.6f}"
        )


def experiment_2(
    generations: int = 10,
    trials: int = 10_000,
) -> None:
    """
    Compare extinction behavior for subcritical, critical, and
    supercritical branching processes.
    """

    processes = {
        "Subcritical": [0.6, 0.4],
        "Critical": [0.5, 0.0, 0.5],
        "Supercritical": [0.25, 0.0, 0.75],
    }

    print()
    print("=" * 72)
    print("Experiment 2: Extinction Regimes")
    print("=" * 72)

    print(
        f"{'Regime':<15}"
        f"{'Mean':>10}"
        f"{'Theory':>15}"
        f"{'Simulation':>15}"
    )

    print("-" * 55)

    for name, probabilities in processes.items():
        pgf = ProbabilityGeneratingFunction(probabilities)
        process = GaltonWatsonProcess(pgf)

        simulations = simulate_many(
            probabilities,
            initial_population=1,
            generations=generations,
            trials=trials,
        )

        theoretical = process.extinction_probability()
        empirical = extinction_frequency(
            simulations,
            generations,
        )

        print(
            f"{name:<15}"
            f"{process.mean_offspring:>10.4f}"
            f"{theoretical:>15.6f}"
            f"{empirical:>15.6f}"
        )

    print()
    print(
        f"Simulation column reports extinction by generation {generations}."
    )
    print(
        "Theory column reports eventual extinction probability."
    )


if __name__ == "__main__":
    random.seed(42)
    experiment_1(
        probabilities = [0.25, 0.0, 0.75],
        generations = 10,
        trials = 10_000,
    )

    experiment_2(
        generations = 10,
        trials = 10_000,
    )
