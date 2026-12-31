# Mathematical work log for PC-91398

## Bound at one cut

The direct product expansion of the crossing interaction gives a logarithmic cost of order $\sqrt n$, where $n=2N$. Taking the real singular value decomposition of the **negative** crossing interaction in each far shell cancels its cross term in the corrected drift. The full square sum can still have norm $\sqrt n/4$ when a single mode couples two quarters of the chain. The tail vanishes in this example. Controlling the two sums separately in (9) and integrating the leading modes in dyadic groups removes this obstruction.

## From a discarded tail to the exact purification

A small Hilbert–Schmidt error alone allows an uncontrolled sum of very small Schmidt coefficients. The stopped equation (14) retains the original deterministic drift after exit. Freezing the whole process would change the mean. On the exit event, conditional Jensen bounds the stopped endpoint by a Gaussian trace integral. The resulting coefficient of $\sqrt n$ in (20) is $7740+30\cdot256-2^{16}=-50116$. The contribution of the other paths has logarithm at most $(2^{24}+9765)n^{1/3}$ in the large-size regime. The direct estimate covers the remaining sizes.

## Two lower-bound mechanisms

The signed-block construction in [Yan's note](https://github.com/alexyan0431/gibbs-mpo-bounds/blob/1c368fa86e1cef198f25e8abbf37184e165f0be7/reference.tex) motivates the fixed-error example. Hierarchical ferromagnetic couplings give the second moment bound $0.996$ for the magnetization. An information-density event and a determinant bound then handle complex approximants. Applying the same conditional exponential-moment estimate to the square root of the probability table bounds its largest singular value by $\exp(-0.115m/16)$ for $m$ blocks on each side.

For the accuracy cost, $N$ independent pairs yield a diagonal correlation matrix on matching Pauli words. A weight-$k$ submatrix remains nonsingular under global trace error at most $(6N^{5/2})^{-k}$. Combining the two examples on disjoint sets of sites realizes the crossover in one diagonal sequence. The two pair models also allow a separate truncation proof for (23).

## Reproduction

```sh
python3 -B submission/check.py
cd submission
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode proof.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode proof.tex
```

Python 3.9.6 and 3.12.16 gave the same 30 PASS lines in [check_output.txt](check_output.txt). The tests include a two-site noncommuting identity, discrete evolutions with 2, 3 and 6 steps, and thermal coefficient intervals for both pair models at N = 1, 4, 9, 16, 36, 64 and 100. The proof compiles to 12 pages with pdfLaTeX (TeX Live 2026). These checks supplement the analytic proof. PC-91398 has no official checking program.
