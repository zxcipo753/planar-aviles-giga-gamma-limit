# The Aviles–Giga Γ-limit on planar Lipschitz domains with free and clamped boundary conditions

**Qian Peng and Peiwei Wu** · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Companion checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

The [published edition](https://doi.org/10.5281/zenodo.25703449) precedes this revision. The [concept DOI](https://doi.org/10.5281/zenodo.25659805) links the editions.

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

**Theorem 3 · Compactness and selection.** A fourth-power translation estimate with error $C\epsilon A_\epsilon(v)$ and the planar sixth-power bound give strong subsequential compactness in $W^{1,s}$ for $1\le s<6$ after fixing free component means. Bounded energy alone permits concentration at $s=6$. Energy convergence to a finite limit value along a convergent sequence of admissible competitors excludes it, and each of the two terms in the energy converges as a measure to half the limiting measure. Almost minimizers are relatively compact at the endpoint. Above the endpoint even free almost minimizers can fail to be compact. The free zero states are characterized by vanishing of all smooth entropy productions. For connected domains the clamped minimum is zero precisely for disks, with the inward distance as unique minimizer. On $B_R$, for finite clamped energy the estimate $\int_{B_R}\left|Du+\frac{x}{|x|}\right|^4\,dx\le 3R\mathcal D(u)$ has equality precisely for the two signs of the distance. In the admissible cases the paper characterizes the limits of almost minimizers and convergence of their energy measures. The separation threshold on general domains depends on the domain.

## Reading the proof

| Sections | Main argument |
| --- | --- |
| 1–5 | Statements, entropy bounds, jump differentiation and the cost of local filling |
| 6–10 | Cone extensions, arc traces, disk estimates and replacement at a jump |
| 11–16 | Interior comparison, descent in potential height and finite sets of sources |
| 17–20 | Turning and component counts for opposite signs, followed by interior exhaustion |
| 21–25 | One-sided boundary traces, signed turning on polygonal graphs, global density and free recovery |
| 26–29 | Trace admissibility, the clamped lower bound and contact with the distance |
| 30–34 | The limiting averaged cut measure, estimates on shrinking strips and recovery with both traces fixed |
| 35–37 | Quantitative compactness, zero states, the disk estimate and selection |

Lemma 18 gives the limiting measure of the averaged cuts on the closure. In Section 33 a tangent ball and weighted BV estimates yield $J(d;\{0<d<r\})=o(r)$ and a squared translation bound $|h|\,o(r^{1/2})$ for the distance gradient on $r<d<2r$ when $|h|\le r/16$ and $\nu\in H^{1/2}$.

The interior proof uses the pointwise structure theorem of De Lellis and Otto. Section 2 compares the density result with the concentration results stated by [Jin](https://github.com/MColbrook/AIM/pull/207) and [Tan, Wang and Wu](https://arxiv.org/abs/2612.40268). The density argument does not use either concentration result. For the finite-energy criterion, Section 3 adapts the fourth-order estimate and Taylor expansion of Tan, Wang and Wu, Lemmas 2.1–2.2.

## Reproduction

Run the following in the package directory. Verify the files before rebuilding the PDF, since a new build may change PDF metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
tectonic main.tex
~~~

The Python checks use the standard library and SymPy. They were tested with Python 3.8.10 and SymPy 1.13.3. The script checks polynomial, angular, profile, height and turning identities, including the angular coefficients and their matching, the off-circle determinant, the norm of the cut flux, the tangent-ball identity, the eigenvalues for the weighted variation estimate, the energy splitting identity, the scaling of concentrated perturbations and both radial tests. Its finite tests include 73,728 signed triangulated disks, 32,768 single-hole configurations and 5,934 level intervals on 288 paired disks with independently raised values on four disjoint open vertex stars. Further checks cover 1,326 rational Fejér cases, 201 tilted graph normals and 3,276 exact step-profile cases for 120 weight lists giving 90 distinct symmetric probability laws. The 504 affine polygonal examples use floating-point arithmetic with an absolute tolerance of 1e-11.

The continuum arguments, including the passage to limiting paths, boundary selection, clipping, Sobolev traces and recovery, are analytic. The program checks selected identities and examples and provides no formal certification of the theorems.

## Citation and license

See [CITATION.cff](CITATION.cff) for citation metadata. The manuscript, source and companion code are distributed under the [MIT License](LICENSE).
