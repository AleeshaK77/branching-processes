from __future__ import annotations

import random
from typing import Sequence


def simulate_process(
    probabilities: Sequence[float],
    initial_population: int,
    generations: int,
) -> list[int]:
    """
    Simulate one Galton-Watson branching process.

    Parameters
    ----------
    probabilities:
        probabilities[k] = P(X = k), where X is the number of offspring.

    initial_population:
        Population size at generation 0.

    generations:
        Number of generations to simulate.

    Returns
    -------
    list[int]
        Population size at every generation, including generation 0.
    """
    if not probabilities:
        raise ValueError("The probability distribution cannot be empty.")

    if any(p < 0 for p in probabilities):
        raise ValueError("Probabilities must be nonnegative.")

    if abs(sum(probabilities) - 1.0) > 1e-9:
        raise ValueError("Probabilities must sum to 1.")

    if initial_population < 0:
        raise ValueError("Initial population must be nonnegative.")

    if generations < 0:
        raise ValueError("Number of generations must be nonnegative.")

    offspring_values = list(range(len(probabilities)))

    population_history = [initial_population]
    population = initial_population

    for _ in range(generations):
        next_population = 0

        for _ in range(population):
            offspring = random.choices(
                offspring_values,
                weights=probabilities,
                k=1,
            )[0]

            next_population += offspring

        population = next_population
        population_history.append(population)

    return population_history


def simulate_many(
    probabilities: Sequence[float],
    initial_population: int,
    generations: int,
    trials: int,
) -> list[list[int]]:
    """
    Simulate multiple independent branching-process realizations.

    Returns one population trajectory for each trial.
    """
    if trials <= 0:
        raise ValueError("Number of trials must be positive.")

    return [
        simulate_process(
            probabilities,
            initial_population,
            generations,
        )
        for _ in range(trials)
    ]


def mean_population(
    simulations: Sequence[Sequence[int]],
    generation: int,
) -> float:
    """
    Estimate E[Z_n] from simulated trajectories.
    """
    if not simulations:
        raise ValueError("No simulations were provided.")

    if generation < 0:
        raise ValueError("Generation must be nonnegative.")

    if any(generation >= len(simulation) for simulation in simulations):
        raise ValueError("Generation exceeds the simulated range.")

    return sum(
        simulation[generation]
        for simulation in simulations
    ) / len(simulations)


def extinction_frequency(
    simulations: Sequence[Sequence[int]],
    generation: int,
) -> float:
    """
    Estimate P(Z_n = 0) from simulated trajectories.
    """
    if not simulations:
        raise ValueError("No simulations were provided.")

    if generation < 0:
        raise ValueError("Generation must be nonnegative.")

    if any(generation >= len(simulation) for simulation in simulations):
        raise ValueError("Generation exceeds the simulated range.")

    extinct = sum(
        simulation[generation] == 0
        for simulation in simulations
    )

    return extinct / len(simulations)