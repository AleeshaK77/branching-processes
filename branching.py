from __future__ import annotations

from generating_functions import ProbabilityGeneratingFunction


class GaltonWatsonProcess:
    """A Galton-Watson branching process."""

    def __init__(
        self,
        offspring_pgf: ProbabilityGeneratingFunction,
        initial_population: int = 1,
    ):
        """
        Create a branching process.

        Parameters
        ----------
        offspring_pgf:
            PGF of the number of offspring produced by one individual.

        initial_population:
            Number of individuals in generation 0.
        """
        if initial_population < 0:
            raise ValueError("Initial population must be nonnegative.")

        self.offspring_pgf = offspring_pgf
        self.initial_population = initial_population

    @property
    def mean_offspring(self) -> float:
        """Return the expected number of offspring per individual."""
        return self.offspring_pgf.mean()

    def expected_population(self, generation: int) -> float:
        """
        Return E[Z_n].

        For a Galton-Watson process,

            E[Z_n] = Z_0 * mu^n.
        """
        if generation < 0:
            raise ValueError("Generation must be nonnegative.")

        return self.initial_population * self.mean_offspring**generation

    def extinction_by_generation(self, generation: int) -> float:
        """
        Return P(Z_n = 0).

        For one initial individual,

            P(Z_n = 0) = G^(n)(0).

        With Z_0 independent initial individuals, extinction by generation n
        occurs only if all initial lineages are extinct.
        """
        if generation < 0:
            raise ValueError("Generation must be nonnegative.")

        probability = self.offspring_pgf.iterate(generation, 0.0)

        return probability**self.initial_population

    def extinction_probability(self) -> float:
        """
        Return the eventual extinction probability.
        """
        single_lineage = self.offspring_pgf.extinction_probability()

        return single_lineage**self.initial_population

    def population_growth_factor(self, generation: int) -> float:
        """
        Return E[Z_n] / Z_0 = mu^n.

        This is the expected multiplicative growth relative to generation 0.
        """
        if generation < 0:
            raise ValueError("Generation must be nonnegative.")

        return self.mean_offspring**generation