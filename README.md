# Power-saving list edge coloring above the fractional chromatic index

[Qian Peng](mailto:qianpeng@student.unimelb.edu.au) (corresponding author) and Peiwei Wu

## Results

Let $G$ be a finite loopless multigraph of maximum degree $D$ and maximum multiplicity $\mu$. Write $X=\log D$ and $F=\lceil\chi'_f(G)\rceil=\max\{D,\Gamma(G)\}$, where $\Gamma(G)$ is the maximum of $\lceil 2|E(U)|/(|U|-1)\rceil$ over odd vertex sets of size at least three, or zero if there are none. The degree thresholds below are absolute and independent of the number of vertices.

**Theorem 1.** For sufficiently large $D$ and arbitrary multiplicity,

$$
\chi'_\ell(G)\le F+\left\lceil 200\,D^{4/5}X^{100}\right\rceil .
$$

For every fixed $\delta<1/5$, including $\delta=19/100$, the error above $F$ is $O_\delta(D^{1-\delta})$ for all $D\ge2$.

**Theorem 2.** For $0<\eta\le1/2$ and $x\in(1-\eta)\mathcal M(G)$, where $\mathcal M(G)$ is the matching polytope, the unique hard-core activities realizing $x$ satisfy

$$
\lambda_e\le16\eta^{-3}(1000\eta^{-5})^{\lceil 2/\eta\rceil}x_e .
$$

For each $n\ge2$ a simple graph on $2n+1$ vertices with $\eta=10^{-10}/n$ requires $\max_e\lambda_e\ge100\cdot 2^{n-1}$ for some such $x$. After splitting edges to obtain equal per-copy marginals, the lower bound applies to the maximum activity sum of a parallel class.

**Theorem 3.** For sufficiently large $D$ and $1\le\mu\le D^{1/4}X^{-4000000}$,

$$
\chi'_\ell(G)\le D+\left\lceil16\,D^{1/3}\mu^{2/3}X^{2000000}\right\rceil .
$$

For $\mu\le D^\gamma$ with fixed $0\le\gamma<1/4$, the surplus has power $(1+2\gamma)/3<1/2$ up to logarithms. When $\mu\le X$, the factor $\mu^{2/3}$ can be omitted, recovering the [one-third-power bound of Wu and Peng](https://doi.org/10.5281/zenodo.25122068).

## Files

- [main.tex](main.tex) contains the manuscript and analytic proofs.
- [verify_list_goldberg_seymour.py](verify_list_goldberg_seymour.py) contains the exact finite checks.
- [CITATION.cff](CITATION.cff) gives the preferred citation.
- [.zenodo.json](.zenodo.json) contains the preprint metadata.

## Reproducing the finite checks

Run both commands from the repository root with Python 3.9 or later. The script uses only the standard library.

~~~sh
python3 -W error -I -B verify_list_goldberg_seymour.py
python3 -O -W error -I -B verify_list_goldberg_seymour.py
~~~

Both runs should end with `PASS`. The checks use exact integers and rational numbers. They cover small matching polytopes and activity laws, mixing and rounding distributions, survival trajectories, pin transitions, padding, matrix identities, centered updates, and donor switches. The script uses no floating-point literals, assertion statements, or true division operations. Each of 30 named negative controls must fail for its specified reason. The general concentration, asymptotic, and existence arguments are analytic.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
