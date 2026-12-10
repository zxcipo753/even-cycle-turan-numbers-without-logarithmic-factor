# Even-cycle Turán numbers without a logarithmic factor

**Peiwei Wu and Qian Peng** · December 11, 2026

[Read the paper](even_cycle_turan_without_log.pdf) · [Zenodo version DOI](https://doi.org/10.5281/zenodo.25067014) · [All versions](https://doi.org/10.5281/zenodo.25065193)

For every fixed integer $k\ge4$, let $\gamma_k=\limsup_{n\to\infty}\operatorname{ex}(n,C_{2k})/n^{1+1/k}$. We prove that
$$
\gamma_k\le \frac{4}{5}\sqrt{k}\quad(k\ge4),
\qquad
\gamma_k\le \sqrt{k/2}+O\bigl(k^{1/4}\sqrt{\log k}\bigr),
\qquad
\limsup_{k\to\infty}\frac{\gamma_k}{\sqrt{k}}\le \frac{1}{\sqrt{2}},
$$
with additive error $O_k\bigl(n^{1+1/k-1/[k(k-1)]}\bigr)$. The host may contain cycles of other lengths and chords. A self-contained red/blue colored trilayer embedding with two distinguished parents controls the *sum* of parent degrees in breadth-first search, breaking past the exact limiting spectral radius $2\sqrt{2k}$ of the uncolored rank-by-rank transfer operator $T_k$.

For small even cycles we establish global upper coefficients well below unity for both $C_8$ and $C_{10}$ (with linear additive error $O(n)$) together with tightened bounds for $C_{12},C_{14},C_{16}$ and $k=10{,}000$:

| Cycle | General upper coefficient | Bipartite (total order) | Error order |
| --- | ---: | ---: | --- |
| $C_8$ | $0.773160$ | $0.654671$ | $O(n)$ |
| $C_{10}$ | $0.937580$ | $0.811826$ | $O(n)$ |
| $C_{12}$ | $1.223798$ | $1.090280$ | $O(n^{1+1/6-1/30})$ |
| $C_{14}$ | $1.435525$ | $1.300189$ | $O(n^{1+1/7-1/42})$ |
| $C_{16}$ | $1.646363$ | $1.509722$ | $O(n^{1+1/8-1/56})$ |
| $C_{20000}$ ($k=10{,}000$) | $76.9400$ | $76.9347$ | $O_k(n^{1+1/k-1/[k(k-1)]})$ |

For the unfiltered two-endpoint searches we determine the exact local maxima $9,48,400$ for $C_8,C_{10},C_{12}$, narrow the intervals for $C_{14}$ and $C_{16}$ to $[4320,5184]$ and $[60025,84035]$, prove the exact abstract layered maximum $M(k,d)=d^{k-2}$, and construct regular $C_{2k}$-free graphs in which almost every stationary $k$-walk has at least $d^{\lfloor(k-1)/2\rfloor}$ equal-weight lifts.

## Reproduce the finite certificates

Use Python 3.8 or later and a C++20 compiler with 128-bit integer support (Clang or GCC). Run either command from this directory:

```sh
python3 -I -B verify.py
python3 -O verify.py
```

The driver verifies zero bare `assert` statements across all Python scripts, runs every Python verifier under both `-I -B` and `-O` verifying byte-identical output, and compiles and executes all four C++20 verifiers with `-std=c++20 -O2 -Wall -Wextra -Werror -DNDEBUG`. Its expected output is saved in [verification.txt](verification.txt).

| Program | Finite calculation |
| --- | --- |
| [verify.py](verify.py) | AST assertion check, dual-mode Python replay, and C++20 release compilation driver |
| [verify_spectral.py](verify_spectral.py) | Outward-rounded integer rows for $\rho(T_k)\le 2\sqrt{2k}$ ($4\le k<2500$), Collatz enclosures, uniform $4/5$ certificates ($4\le k\le 1024$), and rational tail ($k\ge 65{,}536$) |
| [verify_uniform.cpp](verify_uniform.cpp) | Exact integer row and initialization certificates for $\gamma_k\le \frac{4}{5}\sqrt{k}$ ($1025\le k\le 65{,}535$, $495$ intervals, $7{,}807{,}769$ rows) and $\gamma_{10000}\le 76.94$ |
| [verify_incidence.py](verify_incidence.py) | All $11$ overlap types for consistent abundant orientations, counterexample for non-disjoint quadruple/pair, $12{,}288$ colored peeling tests, and local weight budgets |
| [verify_structure.py](verify_structure.py) | Maximal-intersection reservations, long-neighbor path extensions, $728$ exact rational stationary four-walk checks, $372$-vertex regular blow-up, and exact interval recursions |
| [verify_blocks.cpp](verify_blocks.cpp) | Exhaustive clean three-step box search across all $80$ endpoint boxes ($4\le k\le 8$) and all $48$ six-edge $k=5$ $K_{2,3}$ survivors |
| [verify_decagon.cpp](verify_decagon.cpp) | Exhaustive $806$-node clean four-step $C_{10}$ ceiling of $16$ |
| [verify_four.cpp](verify_four.cpp) | Exhaustive unfiltered four-step degree-profile ceilings $75,144,245$ for $k=6,7,8$ |

All asymptotic theorems, embedding arguments, and universal graph inequalities are proved analytically in the manuscript.

## Manuscript and license

Build the [LaTeX source](even_cycle_turan_without_log.tex) with `tectonic even_cycle_turan_without_log.tex`. Each release contains the compiled PDF, a source archive, and a SHA-256 manifest. Correspondence may be addressed to Qian Peng at qianpeng@student.unimelb.edu.au.

The verification code is licensed under the MIT License. The manuscript, including its LaTeX source and PDF, is licensed under Creative Commons Attribution 4.0 International. [License terms](LICENSE)
