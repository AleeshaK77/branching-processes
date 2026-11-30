from __future__ import annotations

import math
from typing import Sequence


class ProbabilityGeneratingFunction:
    """Probability generating function for a finite-support distribution."""

    def __init__(self, probabilities: Sequence[float]):
        """
        Construct a PGF from a probability mass function.

        probabilities[k] = P(X = k)
        """
        if not probabilities:
            raise ValueError("The probability distribution cannot be empty.")

        if any(p < 0 for p in probabilities):
            raise ValueError("Probabilities must be nonnegative.")

        total = sum(probabilities)
        if not math.isclose(total, 1.0, rel_tol=1e-9, abs_tol=1e-12):
            raise ValueError("Probabilities must sum to 1.")

        self.probabilities = tuple(probabilities)

    def __call__(self, s: float) -> float:
        """Evaluate G(s)."""
        return sum(p * s**k for k, p in enumerate(self.probabilities))

    def mean(self) -> float:
        """Return E[X] = G'(1)."""
        return sum(k * p for k, p in enumerate(self.probabilities))

    def factorial_moment(self, order: int) -> float:
        """
        Return the factorial moment E[X(X-1)...(X-order+1)].

        This equals G^(order)(1).
        """
        if order < 0:
            raise ValueError("The order must be nonnegative.")

        if order == 0:
            return 1.0

        moment = 0.0

        for k, p in enumerate(self.probabilities):
            if k < order:
                continue

            falling_factorial = math.prod(range(k - order + 1, k + 1))
            moment += p * falling_factorial

        return moment

    def variance(self) -> float:
        """Return Var(X)."""
        factorial_second = self.factorial_moment(2)
        mean = self.mean()

        return factorial_second + mean - mean**2

    def compose(self, other: "ProbabilityGeneratingFunction") -> "ComposedGeneratingFunction":
        """
        Return the composition G(H(s)).

        This is represented numerically rather than as a new finite-support
        probability distribution.
        """
        return ComposedGeneratingFunction(self, other)

    def iterate(self, n: int, s: float) -> float:
        """
        Evaluate the n-fold composition G^(n)(s).

        For a Galton-Watson branching process,

            G^(n)(s) = E[s^(Z_n)].
        """
        if n < 0:
            raise ValueError("The number of iterations must be nonnegative.")

        value = s

        for _ in range(n):
            value = self(value)

        return value

    def extinction_probability(self, tolerance: float = 1e-12) -> float:
        """
        Compute the smallest nonnegative solution of

            s = G(s).

        This is the extinction probability for a Galton-Watson branching
        process.
        """
        if tolerance <= 0:
            raise ValueError("Tolerance must be positive.")

        mean = self.mean()

        # If every individual has exactly one offspring, the population
        # never becomes extinct.
        if (
            len(self.probabilities) == 2
            and self.probabilities[0] == 0
            and math.isclose(self.probabilities[1], 1.0)
        ):
            return 0.0

        # Subcritical and critical processes have certain extinction under
        # the conditions of the branching-process theorem.
        if mean <= 1.0:
            return 1.0

        # Supercritical case: iterate G starting from 0 to obtain the
        # smallest fixed point.
        x = 0.0

        for _ in range(100000):
            next_x = self(x)

            if abs(next_x - x) < tolerance:
                return next_x

            x = next_x

        raise RuntimeError("Fixed-point iteration did not converge.")


class ComposedGeneratingFunction:
    """Numerical representation of a composition G(H(s))."""

    def __init__(
        self,
        outer: ProbabilityGeneratingFunction,
        inner: ProbabilityGeneratingFunction,
    ):
        self.outer = outer
        self.inner = inner

    def __call__(self, s: float) -> float:
        """Evaluate G(H(s))."""
        return self.outer(self.inner(s))
