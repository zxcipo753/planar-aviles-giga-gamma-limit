# The Aviles–Giga Γ-limit on planar Lipschitz domains with free and clamped boundary conditions

**Qian Peng and Peiwei Wu** · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Lean 4 proofs](#lean-4-proofs) · [Companion checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

## Results

Let $\Omega$ be a bounded Lipschitz domain in the plane. The energy of a scalar potential $v\in W^{2,2}(\Omega)$ is

$$
A_\epsilon(v)=\int_\Omega \left(\epsilon |D^2v|^2+
\epsilon^{-1}(1-|Dv|^2)^2\right)\,dx .
$$

Both limits use strong $W^{1,1}$ convergence. Section 35 also gives the same limits in strong $W^{1,s}$ for all $1\le s<\infty$.

**Theorem 1 · Free boundary.** The limit is the lower semicontinuous envelope $\bar F$ of the cubic jump energy on potentials with $Du\in BV(\Omega;\mathbb S^1)$. At every $u$ of finite lower energy,

$$
\bar F(u)=\lambda(\Omega)
=\frac13\int_{J_{Du}} |(Du)^+-(Du)^-|^3\,d\mathcal H^1=M_u(\Omega).
$$

Here $M_u$ is the Euclidean variation of the two polynomial entropy productions defined in equation (3). The approximants are exact unit gradients in global BV. Their potentials converge uniformly on the closure and strongly in $W^{1,1}$. Their cubic wall measures converge on the closure without boundary excess. The jump formula requires the finite-energy hypothesis. Sections 3 and 25 show that this hypothesis is equivalent to $|Du|=1$ almost everywhere and $M_u(\Omega)<\infty$.

**Theorem 2 · Clamped boundary.** At each positive parameter impose $v=0$ and $\partial_\nu v=-1$ in the Sobolev trace sense. The admissible class is nonempty exactly when the outward normal belongs to $H^{1/2}(\partial\Omega;\mathbb R^2)$. If this fails, every clamped functional and its limit are identically infinite. If it holds, for zero-trace $u$ of finite free energy the limit is

$$
\mathcal D(u)=\lambda(\Omega)+\frac83\mathcal H^1\{x\in\partial\Omega:p_{\rm in}(x)=\nu(x)\}.
$$

Here $p_{\rm in}$ is the strong interior mean trace of $Du$. All other potentials have infinite clamped cost. On a square the distance has free energy $8/3$ and the exact clamped class is empty. On a disk the two signs of the distance have zero interior cost, while the negative sign incurs the full boundary penalty.

**Theorem 3 · Compactness and selection.** A fourth-power translation estimate gives subsequential strong $W^{1,4}$ compactness after fixing free component means. The free zero states are characterized by vanishing of all smooth entropy productions. For connected domains the clamped minimum is zero precisely for disks, with the inward distance as unique minimizer. On $B_R$, the estimate $\int_{B_R}\left|Du+\frac{x}{|x|}\right|^4\,dx\le 3R\mathcal D(u)$ is sharp for the negative distance. In the admissible cases the paper characterizes the limits of almost minimizers and convergence of their energy measures. The separation threshold for general domains depends on the domain.

## Reading the proof

| Sections | Main argument |
| --- | --- |
| 1–5 | Statements, entropy bounds, jump differentiation and the cost of local filling |
| 6–10 | Cone extensions, arc traces, disk estimates and replacement at a jump |
| 11–16 | Interior comparison, descent in potential height and finite sets of sources |
| 17–20 | Turning and component counts for opposite signs, followed by interior exhaustion |
| 21–25 | One-sided boundary traces, signed turning on polygonal graphs, global density and free recovery |
| 26–29 | Trace admissibility, the clamped lower bound and contact with the distance |
| 30–34 | Averaged clipping, estimates on shrinking strips and recovery with both traces fixed |
| 35–37 | Quantitative compactness, zero states, the disk estimate and selection |

The interior proof uses the pointwise structure theorem of De Lellis and Otto. Section 2 compares the density result with the concentration results stated by [Jin](https://github.com/MColbrook/AIM/pull/207) and [Tan, Wang and Wu](https://arxiv.org/abs/2612.40268). The density argument does not use either concentration result. For the finite-energy criterion, Section 3 adapts the fourth-order estimate and Taylor expansion of Tan, Wang and Wu, Lemmas 2.1–2.2.

## Lean 4 proofs

Two independent projects cover parts of the argument. Neither proves Theorems 1–3 in full. Each archive contains the Lean sources, dependency pins, a guide to the hypotheses, `SCOPE.md`, the original verification records and a compressed kernel export.

| Archive | Named theorems and lemmas | Declarations including dependencies |
| --- | ---: | ---: |
| [Clamped traces and entropy bounds](aviles-giga-lean4-l91-clamped.tar.xz) | 362 | 53,093 |
| [Lipschitz charts, collars and BV gluing](aviles-giga-lean4-l92-lipcollar.tar.xz) | 292 | 54,726 |

**Clamped traces and entropy bounds.** The first project proves the dual variation estimate for the two polynomial productions in Lemma 5, the graph criterion for fractional regularity and the $8/3$ cost at opposite normals. Admissibility assumes trace, extension and embedding results. The envelope formula at a fixed state requires analytic inputs including lower bounds, structure, sharp density, boundary estimates, BV recovery and clamped recovery on the finite-cost collar class.

**Lipschitz charts, collars and BV gluing.** The second project constructs the local lift and proves its gradient limit along chart curves. On bounded open sets it proves the directional variation bound under Lipschitz charts. With the fractional normal condition it proves the squared increment estimate with $r^{1/4}$ and deduces the dyadic sum. The separate wall estimate requires an integral comparison. BV gluing uses a supplied sequence, cost control on compact sets and compatible patches with area and cost bounds. The local lift and increment estimate alone do not supply the global trace and recovery hypotheses of the first project.

The counts in the last column come from the recorded Nanoda checks. They include shared library dependencies. Both reports set `paper_complete` to `false`. The manuscript hash in those records identifies the source before the companion section and acknowledgment were revised. The mathematical text and its line numbers are unchanged.

## Reproduction

Run the following in the package directory. Verify the original files before rebuilding the PDF, since a new build may change PDF metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
tectonic -X compile main.tex
~~~

The Python checks use the standard library and SymPy. They were tested with Python 3.13.5 and SymPy 1.14.0. The script checks polynomial, angular, profile, height and turning identities, including the angular matching and both radial tests. Its finite tests include 73,728 signed triangulated disks, 32,768 single-hole configurations and 5,934 level intervals on 288 paired disks with four holes. Further checks cover 1,326 rational Fejér cases, 201 tilted graph normals and 3,276 exact step-profile cases for 120 symmetric marginal laws. The 504 affine polygonal examples use floating-point arithmetic with an absolute tolerance of 1e-11.

These symbolic and finite tests are separate from the Lean proofs. They provide no formal certification of the continuum arguments.

To check the archives offline, extract each into its own directory and verify the enclosed manifest. The second project also checks its recorded logs and decoded export with Python.

~~~sh
tar -xJf aviles-giga-lean4-l91-clamped.tar.xz
tar -xJf aviles-giga-lean4-l92-lipcollar.tar.xz
(cd aviles-giga-lean4-l91-clamped && shasum -a 256 -c SHA256SUMS)
(cd aviles-giga-lean4-l92-lipcollar && python3 -I -B check_integrity.py)
~~~

For the original theorem signatures and axiom reports, see `logs/` in the first project and `verification/` in the second. The offline commands check file integrity without replaying proofs.

## Citation and license

See [CITATION.cff](CITATION.cff) for citation metadata. The manuscript, source and companion code are distributed under the [MIT License](LICENSE).
