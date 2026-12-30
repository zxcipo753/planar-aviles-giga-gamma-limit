# The Aviles–Giga Γ-limit on planar Lipschitz domains with free and clamped boundary conditions

**Qian Peng and Peiwei Wu** · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Companion checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

## Release history

**v2.4.0 · 2026-12-30** is a minor revision of v2.3.0. The first release, v1.0.0, and the manuscript are dated 2026-12-26. The [earlier edition](https://doi.org/10.5281/zenodo.25703449) and the [concept DOI](https://doi.org/10.5281/zenodo.25659805) identify the publication history.

The revision groups the proof into three numbered sections. It places zero-production rigidity next to the entropy bounds and states the interior approximation target before constructing paths. At each stage the path is extended to within a vanishing error of the greatest duration still possible. One signed turning argument handles disks and polygonal graphs. One integration formula accounts for the interior and boundary parts of an averaged cut. The statements of the three main theorems are unchanged.

## Results

Let $\Omega$ be a bounded Lipschitz domain in the plane. For $v\in W^{2,2}(\Omega)$ put

$$
 A_\epsilon(v)=\int_\Omega\left(\epsilon |D^2v|^2+
             \epsilon^{-1}(1-|Dv|^2)^2\right)\,dx.
$$

Both limits use strong $W^{1,1}$ convergence and also hold in every strong $W^{1,s}$ topology with $1\le s<\infty$.

**Theorem 1. Free boundary and density.** The limit is the lower semicontinuous envelope $\bar F$ of the cubic wall energy on potentials with globally BV unit gradients. It is finite exactly when $p=Du$ has unit length almost everywhere and both polynomial entropy productions in (3) are finite measures. On this class

$$
 \bar F(u)=M_u(\Omega)=\lambda(\Omega)
          =\frac13\int_{J_p}|p^+-p^-|^3\,d\mathcal H^1.
$$

Here $M_u$ is the Euclidean variation of the pair. The jump integral alone is not the finiteness criterion. Semialgebraic approximants on neighborhoods of the closure have locally BV unit gradients, converge uniformly on the closure and strongly in $W^{1,1}$, and have wall measures converging on the closure without boundary excess.

**Theorem 2. Clamped boundary.** At every positive parameter the traces $v=0$ and $\partial_\nu v=-1$ are attainable exactly when the outward normal $\nu$ belongs to $H^{1/2}(\partial\Omega;\mathbb R^2)$. If this fails, all clamped functionals and their limit are infinite. Otherwise, for zero-trace potentials of finite free energy,

$$
 \mathcal D(u)=\lambda(\Omega)+\frac83\mathcal H^1
   \{x\in\partial\Omega:p_{\rm in}(x)=\nu(x)\},
$$

where $p_{\rm in}$ is the strong interior mean trace. Every other potential has infinite clamped cost. The unit square has distance energy $8/3$ with free boundary and an empty clamped class. On a disk the two signs of the distance have zero interior cost, but the negative distance pays along the entire circle.

**Theorem 3. Compactness and selection.** The fourth-power translation estimate has error $C\epsilon A_\epsilon(v)$. Bounded energy gives subsequential compactness in $W^{1,s}$ for $1\le s<6$ after fixing free component means. Concentration can occur at six. Along an admissible sequence converging in $W^{1,1}$, convergence of energies to the finite limit value gives strong $W^{1,6}$ convergence and local equipartition of the limiting measure between bending and potential energy. Almost minimizers are compact at six. Even free almost minimizers can lose compactness above six.

The final part characterizes free zero states, limits of almost minimizers, their energy measures and separation on a fixed domain. For connected domains the clamped minimum vanishes precisely on disks, where the inward distance is the unique minimizer. On $B_R$ the sharp inequality $\int_{B_R}\left|Du+\frac{x}{|x|}\right|^4\,dx\le 3R\mathcal D(u)$ has equality precisely for the two signs of the distance.

## Reading the proof

| Section | Main argument |
| --- | --- |
| 1.1–1.4 | Two polynomial entropies give the necessary measure bounds. Differentiation identifies the jump part. Zero-production rigidity controls blow-ups. |
| 2.1–2.5 | Proposition 7 gives one sequence for every interior compact set. Height intervals charge convex folds. Lemmas 9 and 10 pass from paths to a finite family of sources. |
| 2.6–2.8 | Lemma 11 compares turning with the Laplacian. Pairing opposite sublevels leaves half the crossing count and cancels the boundary variation on each test circle. |
| 2.9–2.13 | Disk repairs finish Proposition 7. Inward-pointing lenses recover the sharp cost at individual jumps. |
| 3.1–3.6 | The trace plane and signed graph turns give free caps of vanishing cost. Proposition 16 yields density on the closure, followed by concentration and diffuse recovery. |
| 3.7–3.10 | The fractional normal condition gives the trace lift. A reversed normal creates an antipodal jump. The distance supplies the reference gradient for clipping. |
| 3.11–3.13 | Lemma 18 identifies the averaged cut measure. A chord of length two contributes $2^4/3$ on a strip of normalized width $1/2$, hence $8/3$ per unit length. Coincident distance walls are counted once. |
| 3.14–3.15 | Tangent balls and weighted variation give $J(d;\{0<d<r\})=o(r)$ and squared translation cost $\lvert h\rvert\,o(r^{1/2})$ on $r<d<2r$ for $\lvert h\rvert\le r/16$. Summation and the lift preserve both traces. |

The argument uses the pointwise structure theorem of De Lellis and Otto. Section 1.2 adapts the fourth-order estimate and angular matching of [Tan, Wang and Wu](https://arxiv.org/abs/2612.40268), Lemmas 2.1–2.2. Lemma 5 is their Lemma 2.2 in gradient coordinates. The density proof uses neither their concentration theorem nor that of [Jin](https://github.com/MColbrook/AIM/pull/207).

## Reproduction

Run in this directory with Python 3 and SymPy installed in the active environment. The source checksums cover the distributed files. This revision was checked with Python 3.9.6 and SymPy 1.14.0.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

The script checks polynomial, determinant, angular, height, profile, turning, clipping, tangent-ball, weighted variation, concentration, equipartition and radial identities. The finite tests include 73,728 signed triangulated disks, 32,768 single-hole configurations and 5,934 level intervals on 288 paired disks with four independently raised open vertex stars. They also include 1,326 rational Fejér checks, 201 tilted graph normals and 3,276 step profiles for 120 weight lists giving 90 distinct laws. This revision adds eight symbolic signed turn sums and 96 exact truncated cut averages. The 504 affine polygon tests use floating-point arithmetic with absolute tolerance $10^{-11}$.

Of 38,148 sector trials, 100 satisfy both sign conditions and trigger the radiality check. For 32 sawtooth slopes the script checks that the horizontal chord displacement exceeds $3a/2$. The $9/32$ check evaluates only the product $(9/8)(1/2)^2$. Auxiliary examples cover 25 rational zigzag grids, 512 gap blocks, 12,810 direction exclusions and 960 ties between sources.

The limiting paths, coverings, traces, clipping and recovery require analytic proofs. The checks do not certify the continuum theorems.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.

## Citation and license

See [CITATION.cff](CITATION.cff) for the citation metadata. The manuscript and companion code are distributed under the [MIT License](LICENSE).
