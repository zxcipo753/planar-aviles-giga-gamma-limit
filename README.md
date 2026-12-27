# The Aviles–Giga Γ-limit on planar Lipschitz domains with free and clamped boundary conditions

**Qian Peng and Peiwei Wu** · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Lean 4 proofs](#lean-4-proofs) · [Companion checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

**Companion v2.2.0** · [Repository](https://github.com/zxcipo753/planar-aviles-giga-gamma-limit) · [Previous release on Zenodo (v2.1.0)](https://doi.org/10.5281/zenodo.25666959)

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

[Download the Deep Lean 4 companion](planar-aviles-giga-v220-deep-lean4-l118.tar.xz) · **Partial formalization** (`paper_complete: false`)

The archive covers parts of Theorems 1–3. Its 123 modules include 19 new modules with 116 new proofs. The mathematical statements of the paper are unchanged. The archive includes the proof sources, dependency pins, compressed kernel export and original verification records.

| Scope | Project modules | Explicit proofs |
| --- | ---: | ---: |
| Selected earlier work | 103 | 606 |
| New work in `Planar` | 19 | 116 |
| Import module `Deep.lean` | 1 | 0 |
| **Total** | **123** | **722** |

The 722 explicit proofs comprise 348 theorems and 374 lemmas, including intermediate steps. The export contains **58,048 declarations** with dependencies. The recorded remote checks cover the build, compiled modules, and replay of the export by the Lean and Nanoda kernels. The axiom inventory for all 1,094 named source declarations uses only `propext`, `Classical.choice` and `Quot.sound`.

### What the proofs establish

**Interior entropy bounds.** For a unit weak gradient with finite paired dual mass, `two_polynomials_suffice` proves two-flux domination on every open subset without an a priori BV assumption. In `entropy_density` one finite measure represents the paired mass. Each smooth entropy's positive dual variation has a bounded density relative to it. Identifying the paired measure with the actual jump measure still requires the continuum argument.

**One-dimensional minimum.** For unit states with the same tangential component and jump size $s$, `jump_calibration` identifies the norm of the pair of normal flux jumps with $j(s)=s^3/3$. For each $\epsilon>0$, `least_wall` proves this is the attained minimum for $C^1$ profiles from $-s/2$ to $s/2$ with a finite limit of the energies on symmetric intervals. Opposite normals give $8/3$.

**Shrinking boxes.** `rectangle_cost` and `shrinking_cost` use active rays from minimizing rim points, integrable wall and side terms, and a signed Gauss identity on a given measurable set. The lens proof identifies the lower and upper source arcs on the two end faces and bounds deviations of the vertical components from $a$ and $-a$ by $\eta$. Strict signs of the components follow from these bounds only if $\eta<a$.

For the lens in Section 9 take $\eta=r$, $0<r<1$ and $r\le a$. The box has half-width $1-r$ and half-height $\kappa r/2$. If the rim error is at most $\kappa r^3/16$ and the integrated chord length is at most $K/r$, the cubic cost on the given set in the box differs from $2j(2a)$ by at most $(22+8K/3)r$. The joins and tips require separate estimates.

**Turning, Euler balance and network exits.** The proofs evaluate signed turning for wedges, unequal saddles and regular fans. Oriented incidence gives an integrated Euler identity. On a finite graph, a prescribed successor map $S$ must take each vertex to the rim in finitely many steps along edges. The integrated count of sublevel components missing the rim for $u$ and $-u$ together is then at most $\sum_i |u(S(i))-u(i)|$. Constructing the continuum descent network remains analytic.

**Lipschitz collars.** From a Lipschitz atlas, nonempty boundary and an $H^{1/2}$ normal, `from_half_normal` gives an $O(r^{1/4})$ bound for the scaled energy of centered moments of the distance gradient on $r<d<2r$. It applies for small $r$, $0<\epsilon\le r/16$, an averaging probability on the closed unit disk, and bounded weights and first derivatives. Identifying the derivative moments with the Hessian of a particular convolution is a separate step.

**Boundary calibration.** Assume a Lipschitz atlas with measurable normal, the interior hypotheses above and the following boundary compactness and classification property. At almost every boundary point, each sequence of positive radii tending to zero has a subsequence along which the gradient converges in mean to one of $\pm\nu$. Lean deduces a strong mean trace $p_{\rm in}$. With exterior state $-\nu$, `least_clamped` characterizes the least finite measure passing the interior and signed boundary tests. It is the interior dual measure plus $\tfrac83\,\mathcal H^1\lfloor\{p_{\rm in}=+\nu\}$.

**The strip with frozen traces.** Write $\sigma$ for boundary arclength. In the rescaled height coordinate $t$, integration uses $d\sigma(x)\,dt$ on $0<t\le B$; on reversed traces the limiting mask selects $0<t<1/2$ almost everywhere. Here $B\ge1$ and the distance cutoff $A$ exceeds one. The proofs assume almost-everywhere convergence of the scaled gap and distance to $2t$ and $t$ on the reversed set. The height measure has mass $B$. The constant $16/3$ integrated over the limiting half-interval gives $8/3$. On matching traces the frozen amplitude vanishes.

**What remains analytic.** The continuum BV structure, the equality $M_u=\lambda$, global trace and extension theory, passage from diffuse limits to the boundary tests, diffuse recovery, compactness and selection, and both full Γ-limit equalities lie outside this formalization.

### Reading the archive

Start at `LEAN_BUNDLE/Deep.lean`. The 19 new modules are directly under `Deep/`. The archive preserves the original `SCOPE.md`. Read its lens and strip descriptions with the source-arc and rescaled-height qualifications above. The exact hypotheses are in `logs/statements.log` and `logs/definitions.log`. Use `logs/targets.json` to locate each declaration and `certificates.md` to compare the formal results with the computations in `verify.py`.

## Reproduction

Check the distributed files before rebuilding the PDF, since a new build may change its metadata. Run these commands in the package directory.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf planar-aviles-giga-v220-deep-lean4-l118.tar.xz
(cd LEAN_BUNDLE && python3 -I -B check_bundle.py)
python3 -I -B -W error verify.py
tectonic main.tex
~~~

The offline bundle check uses the Python standard library. It checks all 166 file digests in the enclosed manifest, the verification records, source inventory, axiom reports and the decompressed export. It does not replay proofs. The SHA-256 of `LEAN_BUNDLE/SHA256SUMS` is `892c2cf0fb8c2c589cc12274e455ed1c0355c3bb72633c00ded6814d96b5849f`.

The Python checks use the standard library and SymPy. They were tested with Python 3.13.5 and SymPy 1.14.0. The script checks polynomial, angular, profile, height and turning identities, including the angular matching and both radial tests. Its finite tests include 73,728 signed triangulated disks, 32,768 single-hole configurations and 5,934 level intervals on 288 paired disks with four holes. Further checks cover 1,326 rational Fejér cases, 201 tilted graph normals and 3,276 exact step-profile cases for 120 symmetric marginal laws. The 504 affine polygonal examples use floating-point arithmetic with an absolute tolerance of 1e-11.

These symbolic and finite tests are separate from the Lean proofs. They provide no formal certification of the continuum arguments.

## Citation and license

See [CITATION.cff](CITATION.cff) for citation metadata. The manuscript, source and companion code are distributed under the [MIT License](LICENSE).
