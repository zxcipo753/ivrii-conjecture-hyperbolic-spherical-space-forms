# Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Billiards in Hyperbolic and Spherical Space Forms

**Qian Peng and Peiwei Wu** · [Read the paper](main.pdf) · [LaTeX source](main.tex)

We study regular trajectories of the specular billiard map $B$ in the simply connected spaces of curvature $-1$ and $+1$, in every dimension $d\ge 2$. A regular itinerary consists of transverse first hits with no intervening contact. The periodic flow statements concern trajectories with collisions.

**Hyperbolic space.** On every bounded smooth table, at each regular fixed point of $B^q$, some positive-order derivative of $B^q-\mathrm{id}$ is nonzero. The regular periodic states lie in countable unions of smooth hypersurfaces and have Liouville measure zero. Geodesic balls attain the Hausdorff dimension bounds $2d-3$ on the collision section and $2d-2$ in the unit interior phase space. The line-return condition of Plakhov also holds only on a null set of rays after a positive finite number of transverse reflections.

**The sphere.** An identity Taylor return requires length $k\pi$ and $q\equiv(d+1)k\pmod 2$. For odd $k$, at least $d+1$ visits have totally geodesic boundary jets to all orders. A connected real-analytic boundary with the table closure in an open hemisphere excludes identity Taylor returns even at resonant lengths.

| Least period $q$ | Dimensions admitting an open family on some smooth spherical table |
| --- | --- |
| Even $q\ge 2$ | All $d\ge 2$ |
| Odd $q$ | Even $d$ with $d+1\le q$ |

For every excluded pair, the full regular fixed set of the iterate is null on every smooth table. An odd deformation of a hemisphere realizes period two. All the other allowed periods occur on smooth tables with closure in an open hemisphere and all flights shorter than $\pi$.

The formal path theorem keeps track of the action of a sequence of reflections on a geodesic frame. Appendix A gives computable order bounds $N(d,q)$ in hyperbolic space, off the spherical resonance, and at every excluded spherical period. For the given iterate, $C^{N+1}$ regularity suffices and the local near-return bound is $O(\epsilon^{1/N})$ on compact subsets of the corresponding regular domain.

The related [Euclidean preprint](https://doi.org/10.5281/zenodo.25222946) develops the incidence method for affine lines.

## Build and verify

Run from the repository root with Tectonic and Python 3.8 or later.

```sh
tectonic main.tex
python3 verify.py
```

[verify.py](verify.py) runs offline using the Python standard library. It checks frame and reflection identities, conic advances and norm counterexamples, discriminant and commutator formulas, and finite instances of the parity and jet tests. Numerical trajectory samples include the deformed hemispheres, folded sectors, orthants and geodesic balls. The script distinguishes failed identities from deliberately false variants and also runs with Python optimization enabled.

The general field induction, the measure arguments and termination of the order search are proved in the paper. The checks do not compute the order bounds.

## Citation and license

Author identifiers and citation details are in [CITATION.cff](CITATION.cff). The paper and accompanying files are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
