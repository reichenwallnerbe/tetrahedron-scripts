# tetrahedron-scripts

Computer-algebra scripts for the paper

B. Reichenwallner, *The expected volume of a random tetrahedron in a tetrahedron with one vertex at the centroid of a facet*.

Let $T$ be a tetrahedron, $C$ the centroid of one of its facets and $X_1,\dots,X_4$ independent uniform random points in $T$. The scripts prove, in exact arithmetic,

$$\kappa=\frac{\mathbb E\,\mathrm{vol}\,\mathrm{conv}(C,X_1,X_2,X_3)}{\mathrm{vol}\,T}=\frac{24307}{6^8}+\frac{4\pi^2+51\log 2+4\log^2 2}{3^{10}}=0.0157715406631541\ldots$$

in two independent ways. The second way also gives the expected numbers of facets of $P=\mathrm{conv}(C,X_1,\dots,X_4)$:

$$F^x=\tfrac{67835}{19683}+\tfrac{1856\pi^2}{177147}-\tfrac{1184\log2}{59049}+\tfrac{1856\log^22}{177147},\qquad
F^\circ=\tfrac{1535495}{629856}-\tfrac{1952\pi^2}{177147}+\tfrac{776\log2}{59049}-\tfrac{1952\log^22}{177147}.$$

Here $F^x$ counts the facets of $P$ that contain $C$, and $F^\circ$ the facets that do not.

## Installation

Python 3.9 or later:

```
pip install -r requirements.txt
```

The C programs in `checks/` need `gcc`. `kappa_sphere_quad.c` also needs `libquadmath`, which is part of GCC on Linux and in MinGW on Windows.

## Reproducing the results

Run from the repository root:

| command | paper | result | time* |
|---|---|---|---|
| `python3 proof1_kappa.py` | Sec. 3, Table 2 | $\kappa$, first proof | ~1 min |
| `python3 proof2_facets_through_C.py` | Sec. 4.2, Table 3 | $F^x$ | ~1 min |
| `python3 proof2_facets_not_through_C.py` | Sec. 4.3, Appendix A | $F^\circ$ | ~6 min |
| `python3 efron_identity.py` | Sec. 4.1 | checks $\kappa=\tfrac34-(F^x+F^\circ)/8$ | seconds |

\* on a laptop.

Each script integrates over every region exactly, checks the total symbolically against the closed form in the paper, and stops with an error if the two differ. It writes a readable report with the exact contribution of every region to `results/<script>.txt`. The reports are part of the repository. Partial results are cached in `results/*.pkl`, so an interrupted run resumes where it stopped.

### Independent checks (`checks/`)

| program | what it checks |
|---|---|
| `kappa_sphere_quad.c` | Quadrature of the integral formula of Section 3 directly on the sphere, in quad precision, without the chart or cells of the proofs. `./kappa_sphere_quad 0.0125` gives 33 correct digits. |
| `highprecision_kappa.py [DPS]` | The exact $b$-integration of the first proof, followed by numerical $t$-integration at `DPS` digits, which avoids the finite-part lemma. With `DPS=220` the result agrees with Theorem 1 to 200 digits. |
| `mc_kappa.c`, `mc_boundary_and_vertices.c`, `mc_facets.c` | Monte Carlo estimates of $\kappa$, $\kappa_a$, $\kappa_\partial$, $\mathbb E f_0(P)$, $\mathbb E f_2(P)$ and $F^x$ (Table 4 of the paper). |

Build and usage instructions are at the top of each file.

## How the exact computation works

The package `tetra/` follows the paper step by step.

* `tetra/geometry.py`: the tetrahedron and its sections. It contains
  * the formulas of Lemma 3 for $\int_T|\ell|$ and for cut-off volumes,
  * Lemma 4: second moments of triangles, the fan formula for $\iint|\det|$, and Deltheil's formula for random triangles in a quadrilateral,
  * the vertex-value coordinates $(b,t)$,
  * the nine cells of planes through $C$ (Table 1) and the 30 regions used for $F^\circ$.

  All quantities are exact elements of a rational function field over $\mathbb Q$. Absolute values are resolved by the sign at a sample point of the region; by construction that sign is constant on the region.
* `tetra/integration.py`: the exact integration.
  * Lemma 6: integration over $b$ by partial fractions.
  * Lemma 7: integration over $t$ by finite parts, with antiderivatives in terms of logarithms and $\mathrm{Re}\,\mathrm{Li}_2$. The values $\mathrm{Li}_2(\tfrac23)$ and $\mathrm{Li}_2(-\tfrac13)$ are reduced to $\mathrm{Li}_2(\tfrac13)$ by classical identities.
* `tetra/pipeline.py`: runs a computation over all regions, with caching, the report and the comparison with the expected value.

No step uses numerical approximation or integer-relation detection. The closed forms follow from the exact sum over the regions.

## Citation

If you use these scripts, please cite the paper above.
