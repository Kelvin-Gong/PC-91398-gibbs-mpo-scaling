# Sharp MPO bounds for long-range Gibbs states at fixed and increasing accuracy

**Rui-Yang Gong** · Full solution to [Physics Commons PC-91398](https://openrsi.foundation/openrsi-physics/commons/p/PC-091398/)

[Proof (PDF)](submission/proof.pdf) · [LaTeX](submission/proof.tex) · [Work log](log.md) · [Checks](submission/check.py) · [Output](check_output.txt)

**Yes.** For the full class of possibly noncommuting Hamiltonians in [PC-91398](https://github.com/OpenRSI-Foundation/physics-commons/issues/13864), the worst-case log bond dimension at global trace error $1/10$ is $\Theta(N^{1/3})$. At any $0<\epsilon\le 1$, a single positive trace-one MPO in the original order of the $2N$ qubits achieves unhalved trace error at most $\epsilon$ with

$$
\log D=O\!\left(N^{1/3}+\log(1/\epsilon)\right).
$$

For every fixed $0<\delta<1$, this order is optimal uniformly over $\log 10\le\log(1/\epsilon)\le N^{1-\delta}$, even against unrestricted complex approximants. A single diagonal Hamiltonian sequence realizes the crossover. Magnetic blocks set the cost at fixed accuracy and weak independent pairs force the additional rank at high accuracy.

## How the proof works

- **Pages 1–2.** Theorems 1 and 2 give the finite-size constants and accuracy dependence. A bound on the sum of all Schmidt coefficients of the normalized, site-paired vectorization of $\sqrt{\rho_H}$ permits simultaneous truncation at all cuts.
- **Pages 3–8.** The squared singular modes of each crossing interaction are split into groups. In the auxiliary stochastic evolution, only the noise stops at an exit. Keeping the deterministic drift preserves the exact mean. Equation (20) controls the contribution of paths that exit, and (21) treats the leading modes on the remaining paths.
- **Appendix A.** A diagonal model gives the fixed-error lower bound. The worst-case mutual information and all Rényi entropies of the canonical purification of orders $\alpha\ge1/2$, including the min-entropy, scale as $\Theta(N^{1/3})$.
- **Appendix B.** A matrix of Pauli correlations detects the extra rank needed at high accuracy. Equation (22) tests an entire band of correlations. Equation (23) describes the two independent-pair families specifically. The general upper bound is existential.

## Relation to previous work

[Liangchen Yan’s note](https://github.com/alexyan0431/gibbs-mpo-bounds/blob/1c368fa86e1cef198f25e8abbf37184e165f0be7/reference.tex) gives the lower-bound strategy and explains the earlier upper bound from [Feng-Yuan Kuang’s cut estimate](https://github.com/fykuang02/open-problem/blob/b036650a4b4ff4f950a0ca1bb32cecc17d7069c6/problems/PC-5539/README.md). [Submission #14720](https://github.com/OpenRSI-Foundation/physics-commons/issues/14720) also addresses the fixed-error question. Its [short-step argument](https://github.com/gitchw/physics-commons-contributions/blob/c174cc730f8e1b1978e4c4be7d544e4bab2f873c/pc91398/proof.md) uses a relative approximation and a complex moment rule. The present proof controls the entire Schmidt sum before truncation and derives a sharp entropy law.

## Reproduce the checks

From this directory, run

```sh
python3 -B submission/check.py
```

The script uses only the Python 3.9+ standard library. Its 30 checks cover selected constants, a noncommuting matrix identity, finite discrete examples of stopping the noise, and the independent-pair witnesses. The continuous-time argument is proved in the paper and requires expert review. No official checker is provided for this problem.

To rebuild the PDF, run the following in a copy of the directory with a TeX distribution including newtx and microtype.

```sh
cd submission
pdflatex -no-shell-escape -halt-on-error proof.tex
pdflatex -no-shell-escape -halt-on-error proof.tex
```

## Credit and licensing

The work was developed with AI assistance. Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
