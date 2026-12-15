# Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Billiards in Hyperbolic and Spherical Space Forms

**Qian Peng and Peiwei Wu** · [Read the paper](main.pdf) · [LaTeX source](main.tex)

We study regular trajectories of the specular billiard map $B$ in the simply connected spaces of curvature $-1$ and $+1$, in every dimension $d\ge 2$. A regular itinerary consists of transverse first hits with no intervening contact. The periodic flow statements concern trajectories with collisions.

**Hyperbolic space.** On every bounded smooth table, at each regular fixed point of $B^q$, some positive-order derivative of $B^q-\mathrm{id}$ is nonzero. The regular periodic states lie in countable unions of smooth hypersurfaces and have Liouville measure zero. Geodesic balls attain the Hausdorff dimension bounds $2d-3$ on the collision section and $2d-2$ in the unit interior phase space. The line-return condition of Plakhov also holds only on a null set of rays after a positive finite number of transverse reflections.

**The sphere.** An identity Taylor return requires length $k\pi$ and $q\equiv(d+1)k\pmod 2$. For odd $k$, at least $d+1$ visits have totally geodesic boundary jets to all orders.

| Least period $q$ | Dimensions admitting an open family on some smooth spherical table |
| --- | --- |
| Even $q\ge 2$ | All $d\ge 2$ |
| Odd $q$ | Even $d$ with $d+1\le q$ |

For every excluded pair, the full regular fixed set of the iterate is null on every smooth table. An odd deformation of a hemisphere realizes period two. All the other allowed periods occur on smooth tables with closure in an open hemisphere and all flights shorter than $\pi$.

**Analytic and convex tables.** If the table closure lies in an open hemisphere, a connected real-analytic boundary hypersurface rules out identity Taylor returns even at resonant lengths. Section 12.2 proves the same conclusion for several real-analytic boundary components.

On the sphere, an everywhere positive definite outward second fundamental form gives finite-order nondegeneracy and nullity at every length. For smooth weakly convex tables with no relatively open totally geodesic piece, the regular periodic set is still null. Section 14 gives a strictly geodesically convex example in an open hemisphere with an isolated identity Taylor return.

**Uniform order.** Appendix A gives computable order bounds in hyperbolic space, off the spherical resonance, and at every excluded spherical period. For spherical tables with everywhere positive definite second fundamental form, the bound $N_{\mathbb S}^{\mathrm{conv}}(d,q)$ also covers $L_q\in\pi\mathbb Z$. With the applicable bound $N$, a $C^{N+1}$ boundary suffices for the given iterate. The measure of states with return distance at most $\epsilon$ is $O_K(\epsilon^{1/N})$ on compact subsets $K$ of the corresponding regular domain.

The related [Euclidean preprint](https://doi.org/10.5281/zenodo.25222946) develops the incidence method for affine lines.

## Build and verify

Run from the repository root with Tectonic and Python 3.8 or later.

```sh
tectonic main.tex
python3 -O -I -W error -B verify.py
```

[verify.py](verify.py) runs offline using the Python standard library. Exact checks include optical incidence, a cubic norm computed by a multiplication determinant, conic advances, discriminants, curvature commutators and a cap second form. Numerical examples sample deformed hemispheres, folded sectors, orthants and geodesic balls. The sector tests sample cutoff margins along the arcs. The continuous first-hit argument is in Section 13.

The paper proves the field induction, the existence of the four valuation sign choices, the measure conclusions and termination of the order search. The script tests bounded combinations of those signs and selected local jet conditions. It does not construct or decide the full jet systems or compute the order bounds.

## Citation and license

Author identifiers and citation details are in [CITATION.cff](CITATION.cff). The paper and accompanying files are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
