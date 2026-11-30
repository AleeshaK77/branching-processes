# Branching Processes: Generating Functions, Extinction, and Population Growth

This project implements the Galton–Watson branching process and studies it through probability generating functions (PGFs), following the treatment in Chapter 5 of Grimmett and Stirzaker's *Probability and Random Processes*. Generating functions reduce questions about the population at generation $n$ to the iterated composition of a single function, which yields closed-form expressions for the mean population and exact finite-generation extinction probabilities. The project compares these predictions against Monte Carlo simulation and examines how extinction behaviour depends on the mean offspring number.

---

## Project Architecture

| Module | Responsibility |
| :--- | :--- |
| `generating_functions.py` | PGF evaluation, factorial moments, variance, composition, iteration, and fixed-point extinction probability |
| `branching.py` | Galton–Watson model with expected population size and extinction probabilities |
| `simulation.py` | Monte Carlo simulation of independent process trajectories and empirical statistics |
| `experiments.py` | Experiment runners comparing theoretical predictions with simulation |

---

## Theoretical Background

### Probability Generating Functions

For a random variable $X$ taking values in $\{0, 1, 2, \ldots\}$ with $P(X = k) = p_k$, the probability generating function is

$$G(s) = E[s^X] = \sum_{k=0}^{\infty} p_k s^k,$$

which converges at least for $|s| \le 1$. The PGF determines the distribution uniquely, since $p_k = G^{(k)}(0)/k!$. Moments are recovered from derivatives at $s = 1$: the $r$-th factorial moment is

$$G^{(r)}(1) = E[X(X-1)\cdots(X-r+1)],$$

so that $E[X] = G'(1)$ and $\operatorname{Var}(X) = G''(1) + G'(1) - G'(1)^2$. The implementation evaluates these quantities numerically for offspring distributions with finite support.

The property that makes PGFs suited to branching processes concerns random sums. If $X_1, X_2, \ldots$ are independent with common PGF $G_X$, and $N$ is a non-negative integer-valued random variable independent of them with PGF $G_N$, then the sum $S = X_1 + \cdots + X_N$ has PGF

$$G_S(s) = G_N(G_X(s)).$$

---

### The Galton–Watson Process

Let $Z_n$ denote the population size in generation $n$, with $Z_0 = 1$. Each individual in generation $n$ independently produces a random number of offspring with common PGF $G$, and these offspring constitute generation $n+1$. The population at generation $n+1$ is therefore a random sum of $Z_n$ independent offspring counts, and the random-sum result gives the recursion $G_{n+1}(s) = G_n(G(s))$. By induction, the PGF of $Z_n$ is the $n$-fold composition

$$G_n(s) = \underbrace{G(G(\cdots G(s)\cdots))}_{n \text{ times}}.$$

Two consequences follow directly. Differentiating the recursion at $s = 1$ gives $E[Z_n] = \mu^n$, where $\mu = G'(1)$ is the mean offspring number; for an initial population of $Z_0$ individuals this becomes $E[Z_n] = Z_0 \mu^n$. Evaluating at $s = 0$ gives the probability that the population has died out by generation $n$:

$$P(Z_n = 0) = G_n(0).$$

The variance satisfies a similar closed form. Writing $\sigma^2 = \operatorname{Var}(X)$, for $\mu \ne 1$,

$$\operatorname{Var}(Z_n) = \sigma^2 \mu^{n-1} \frac{\mu^n - 1}{\mu - 1},$$

and for $\mu = 1$ the variance grows linearly as $n\sigma^2$. In the supercritical case the variance grows as $\mu^{2n}$, which is relevant to the precision of the simulated means reported below.

---

### Extinction

The events $\{Z_n = 0\}$ are nested, since a population that has died out remains extinct. The eventual extinction probability is therefore the limit

$$\eta = \lim_{n \to \infty} G_n(0).$$

Because $G$ is continuous on $[0, 1]$ and $G_{n+1}(0) = G(G_n(0))$, the limit satisfies $\eta = G(\eta)$. The central result is that $\eta$ is the **smallest** non-negative root of this equation (Grimmett & Stirzaker). Since $G$ is convex on $[0,1]$ and $G(1) = 1$, the location of this root is governed by the slope $G'(1) = \mu$:

| Regime | Condition | Eventual extinction |
| :--- | :--- | :--- |
| Subcritical | $\mu < 1$ | $\eta = 1$ |
| Critical | $\mu = 1$ | $\eta = 1$, provided $\sigma^2 > 0$ |
| Supercritical | $\mu > 1$ | $\eta < 1$ |

The condition $\sigma^2 > 0$ excludes the degenerate case $P(X = 1) = 1$, in which the population remains at size one forever. In the supercritical case the curve $y = G(s)$ crosses the diagonal at a point strictly below one, and $\eta$ is that crossing.

The distinction between $\eta$ and $G_n(0)$ is central to the experiments. The fixed point describes the long-run behaviour of the process, while $G_n(0)$ is the exact probability of extinction within a finite horizon. The rate at which $G_n(0)$ approaches $\eta$ depends on the regime. Away from criticality the convergence is geometric, governed by $G'(\eta)$. At criticality $G'(\eta) = G'(1) = 1$ and the convergence slows to order $1/n$; for a critical process, $P(Z_n > 0) \sim 2/(n\sigma^2)$ as $n \to \infty$.

---

## Experiments

### Generating Functions vs. Monte Carlo

The first experiment uses the offspring distribution $P(X = 0) = 0.25$, $P(X = 2) = 0.75$, with PGF $G(s) = 0.25 + 0.75 s^2$ and mean $\mu = 1.5$. The fixed-point equation $0.75\eta^2 - \eta + 0.25 = 0$ has roots $1/3$ and $1$, so $\eta = 1/3$. Theoretical values of $E[Z_n] = 1.5^n$ and $P(Z_n = 0) = G_n(0)$ were compared with 10,000 simulated trajectories.

| Generation | $E[Z_n]$ | Simulated Mean | $G_n(0)$ | Simulated Extinction |
| :---: | :---: | :---: | :---: | :---: |
| 0 | 1.0000 | 1.0000 | 0.000000 | 0.000000 |
| 1 | 1.5000 | 1.5098 | 0.250000 | 0.245100 |
| 2 | 2.2500 | 2.2748 | 0.296875 | 0.290700 |
| 3 | 3.3750 | 3.4134 | 0.316101 | 0.308400 |
| 4 | 5.0625 | 5.1072 | 0.324940 | 0.317700 |
| 5 | 7.5938 | 7.6582 | 0.329189 | 0.321600 |
| 6 | 11.3906 | 11.4942 | 0.331274 | 0.323900 |
| 7 | 17.0859 | 17.3050 | 0.332307 | 0.325200 |
| 8 | 25.6289 | 25.9816 | 0.332821 | 0.325600 |
| 9 | 38.4434 | 38.9180 | 0.333077 | 0.326000 |
| 10 | 57.6650 | 58.4046 | 0.333205 | 0.326200 |

The simulated means track $1.5^n$ closely. At generation 10 the discrepancy is 0.74, against a standard error of approximately $\sqrt{\operatorname{Var}(Z_{10})/10^4} \approx 0.57$ computed from the variance formula above with $\sigma^2 = 0.75$, a deviation of about 1.3 standard errors. The finite-generation extinction probability converges rapidly toward $\eta = 1/3$, agreeing with $\eta$ to three decimal places by generation 6, consistent with the geometric rate $G'(1/3) = 0.5$.

The simulated extinction frequencies lie slightly below theory at every generation, and the simulated means lie slightly above. These deviations are not independent across rows. Each generation is computed from the same 10,000 trajectories, and extinction is absorbing, so an early sampling fluctuation, such as the deficit of 0.005 at generation 1, persists through every subsequent row. The generation-10 extinction discrepancy of 0.007 is about 1.5 standard errors ($\approx 0.0047$), within ordinary Monte Carlo variation.

---

### Extinction Regimes

The second experiment compares three offspring distributions, one from each regime.

| Regime | Offspring Distribution | $\mu$ | $\eta$ | $G_{10}(0)$ | Simulated Extinction by Gen. 10 |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Subcritical | $P(X{=}0) = 0.6,\ P(X{=}1) = 0.4$ | 0.4 | 1.000000 | 0.999895 | 1.000000 |
| Critical | $P(X{=}0) = 0.5,\ P(X{=}2) = 0.5$ | 1.0 | 1.000000 | 0.861098 | 0.858800 |
| Supercritical | $P(X{=}0) = 0.25,\ P(X{=}2) = 0.75$ | 1.5 | 0.333333 | 0.333205 | 0.328000 |

The simulated frequencies agree with the exact finite-horizon values $G_{10}(0)$ in all regimes. In the subcritical case the expected number of surviving trajectories out of 10,000 is about one, so observing none is unsurprising. The critical and supercritical discrepancies are 0.7 and 1.1 standard errors respectively.

The critical case shows the clearest separation between eventual and finite-horizon extinction. Although $\eta = 1$, roughly 14% of trajectories survive to generation 10. This matches the slow $1/n$ convergence at criticality: with $\sigma^2 = 1$, the asymptotic survival probability $2/(n\sigma^2)$ gives $0.20$ at $n = 10$, of the same order as the exact value $1 - G_{10}(0) \approx 0.139$, with the gap attributable to the asymptotic formula being accurate only for large $n$. The supercritical process, by contrast, has already converged to within $1.3 \times 10^{-4}$ of $\eta$ by generation 10. Criticality is therefore the regime in which conclusions drawn from finite simulation horizons are least reliable as estimates of long-run behaviour.

---

## Scope

The Galton–Watson model is the standard idealisation for populations in which individuals reproduce independently, and it appears in the early-stage analysis of epidemics and of neutron chain reactions. The model originated with the surname-extinction problem posed by Galton and Watson. This project studies the abstract model and does not fit it to empirical data.

---

## Reproduction

The project has no external dependencies. Experiments use a fixed random seed.

```bash
python experiments.py
```

Individual modules include self-tests:

```bash
python generating_functions.py
python branching.py
python simulation.py
```

---

## References

Grimmett, G., & Stirzaker, D. (2020). *Probability and Random Processes* (4th ed.). Oxford University Press. Chapter 5, *Generating Functions and Their Applications*.
