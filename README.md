# The planar Aviles–Giga Γ-limit with free boundary

**Qian Peng and Peiwei Wu** · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Companion checks](verify.py) · [Citation](CITATION.cff)

## Result

Let $\Omega$ be a bounded $C^2$ domain in the plane. For scalar potentials with both traces free, consider

$$
A_\epsilon(u)=\int_\Omega \left(\epsilon |D^2u|^2+
\epsilon^{-1}(1-|Du|^2)^2\right)\,dx.
$$

The strong $W^{1,1}$ Γ-limit is the lower semicontinuous envelope $\bar F$ of the cubic jump energy on potentials with $Du\in BV(\Omega;\mathbb S^1)$. If the Γ-lower limit at $u$ is finite, then

$$
\bar F(u)=\frac13\int_{J_{Du}} |(Du)^+-(Du)^-|^3\,d\mathcal H^1=M_u(\Omega).
$$

Here $M_u$ is the Euclidean variation of the pair of entropy productions in equation (3). The result includes limits whose gradients fail to be locally BV. The jump formula uses the finite lower-energy hypothesis.

The main construction gives exact unit gradients in global BV whose potentials converge uniformly and strongly in $W^{1,1}$. Their cubic wall measures converge to the jump measure on the closed domain, with no boundary excess. Classical recovery for BV gradients then gives the smooth recovery sequence.

## Reading the proof

| Sections | Main argument |
| --- | --- |
| 1–5 | The theorem, the localized lower bound and the obstruction to filling a disk from one side |
| 6–10 | Cone extensions, BV traces, disk estimates and sharp replacement of a jump |
| 11–16 | Descent in potential height, exceptional disks and a finite family of directed sources |
| 17–20 | Integrated turning, the joint boundary count and a single sequence for all interior compact sets |
| 21–22 | Last-contact geometry at the free boundary, sharp global approximation and convergence of the wall measures |

## Reproduction

Use a TeX Live installation with the AMS classes, Latin Modern, Mathtools, Booktabs, Geometry, Microtype and Hyperref. Run the following from the repository root.

~~~sh
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
~~~

The companion script was tested with Python 3.13.5 and SymPy 1.14.0. Install SymPy in the environment used by the isolated interpreter.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
~~~

The script checks identities for the polynomial fluxes, the two determinants, the height cost and signed turning. Finite tests include 73,728 signed triangulated disks, 32,768 single-hole configurations and 5,934 level intervals on 288 paired triangulations. Additional examples in the script test shallow folds, gaps, restricted directions and weighted point sources. The script is self-contained apart from SymPy. It reads no manuscript files.

The measure limits, continuum connectivity arguments, boundary visibility and BV gluing are proved analytically. The program supplies no formal certificate for the theorem.

## Citation and license

The preferred citation is in [CITATION.cff](CITATION.cff). The manuscript, source and companion code are distributed under the [MIT License](LICENSE).
