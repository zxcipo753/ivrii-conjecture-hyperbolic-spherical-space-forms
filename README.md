# Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Billiards in Hyperbolic and Spherical Space Forms

**Qian Peng and Peiwei Wu** · [Read the paper](main.pdf) · [LaTeX source](main.tex)

**v2.0.1** · [Zenodo collection](https://doi.org/10.5281/zenodo.25225414) · First published December 15, 2026. Expanded December 25, 2026. This revision clarifies the scope of the companion Lean 4 proofs and preserves the mathematical statements.

We study regular trajectories of the specular billiard map $B$ in the simply connected spaces of curvature $-1$ and $+1$, in every dimension $d\ge 2$. A regular itinerary consists of transverse first hits with no intervening contact. The periodic flow statements concern trajectories with collisions.

**Hyperbolic space.** On every bounded smooth table, at each regular fixed point of $B^q$, some positive-order derivative of $B^q-\mathrm{id}$ is nonzero. The regular periodic states lie in countable unions of smooth hypersurfaces and have Liouville measure zero. Geodesic balls attain the Hausdorff dimension bounds $2d-3$ on the collision section and $2d-2$ in the unit interior phase space. The oriented line-return condition in the hyperbolic analogue of the invisibility problem also holds only on a null set of rays after a positive finite number of transverse reflections.

**The sphere.** An identity Taylor return requires length $k\pi$ and $q\equiv(d+1)k\pmod 2$. For odd $k$, at least $d+1$ visits, counted with multiplicity, have totally geodesic boundary jets to all orders. These conditions concern a single return. The table below classifies existence as the smooth table varies.

| Least period $q$ | Dimensions admitting an open family on some smooth spherical table |
| --- | --- |
| Even $q\ge 2$ | All $d\ge 2$ |
| Odd $q$ | Even $d$ with $d+1\le q$ |

For every excluded pair, the full regular fixed set of the iterate is null on every smooth table. An odd deformation of a hemisphere realizes period two. All the other allowed periods occur on smooth tables with closure in an open hemisphere and all flights shorter than $\pi$.

**Analytic tables.** Open families on some real-analytic spherical table exist exactly for least periods $q\equiv2\pmod 4$. Their length is $(1+q/2)\pi$. Theorem 12.2 characterizes local identity at a periodic state by a single antipodally invariant, side-exchanging boundary component and erasure of adjacent equal projective contacts. It also shows that a Taylor identity for a multiple forces local identity for the least period. A hemisphere, for example, has an identity fourth iterate and least period two. If the closure of a table lies in an open hemisphere, analyticity of all boundary components excludes every identity Taylor return.

**Curvature.** Proposition 14.1 pairs the inertia indices at the impacts. More than half the principal curvatures positive at each visit suffice for finite-order nondegeneracy, even at resonant lengths. Smooth weakly convex tables without relatively open totally geodesic faces have a null regular periodic set. A strictly geodesically convex example in Section 14.5 has an isolated identity Taylor return.

**Uniform order.** Theorem D provides computable upper bounds in hyperbolic space, off spherical length resonance or at excluded smooth periods, for everywhere positive definite spherical second forms, and when the indices at the visits fail the pairing test. With the applicable bound $N$, a $C^{N+1}$ boundary suffices. Near returns of distance at most $\epsilon$ have measure $O_K(\epsilon^{1/N})$ on the compact sets specified there. Appendix A.4 gives algorithms for the least positive bounds in the first, second and fourth regimes. For two reflections the least positive bound is one in all four.

The related [Euclidean preprint](https://doi.org/10.5281/zenodo.25514663) develops the incidence method for affine lines.

## Build and verify

Run from the repository root with Tectonic and Python 3.8 or later.

```sh
tectonic main.tex
python3 -O -I -W error -B verify.py
```

[verify.py](verify.py) runs offline using the Python standard library. Exact checks include optical incidence, a cubic norm computed by a multiplication determinant, conic advances, discriminants, curvature commutators and a cap second form. Numerical examples sample deformed hemispheres, folded sectors, orthants and geodesic balls. The sector tests sample cutoff margins along the arcs. The continuous first-hit argument is in Section 13.

Additional checks enumerate noncrossing pairings through eight pairs, test inertia constraints and two-reflection derivatives, and search numerically for the first hits of the analytic examples and nearby trajectories. Floating-point sampling cannot certify clearance of an entire arc.

The paper proves the field induction, the existence of the four valuation sign choices, the measure conclusions and termination of the order search. The script tests bounded combinations of those signs and selected local jet conditions. It does not construct or decide the full jet systems or compute the order bounds.

## Stage 1 of the Lean 4 formalization

The companion archive `SpaceForms-lean4-stage1-v201.tar.gz` contains the SpaceForms sources and recorded proof exports. None of the 20 numbered results or Remark A.2 has a complete Lean proof. The project proves selected frame and jet identities, conditional erasure and inertia results, and minimization from a computable test with proofs of necessity and realization. The construction of moving first-hit branches, the passage from a physical Taylor return to a formal path, the field induction, the analytic classification, the measure arguments and geometric realization remain on paper.

To check the recorded evidence, put this repository in a directory named `upstream` and place the archive beside it. From their parent directory, use Python 3.12, XZ Utils and shasum.

```sh
mkdir bundle
tar -xzf SpaceForms-lean4-stage1-v201.tar.gz -C bundle
cd bundle
shasum -a 256 -c SHA256SUMS
python3 -B validate.py ../upstream
```

Read `bundle/SCOPE.md` for the hypotheses of each reduction. The two recorded runs refer to the December 25 source. The validator accepts the exact manuscript of either v2.0.0 or v2.0.1 and checks the unchanged statement hashes and verification program. It verifies the supplied files without rerunning a kernel. The bundle README documents how to reproduce the proofs separately.

## Citation and license

Author identifiers and citation details are in [CITATION.cff](CITATION.cff). The paper and accompanying files are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
