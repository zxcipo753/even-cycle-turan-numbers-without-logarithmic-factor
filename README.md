# Even-cycle Turán numbers without a logarithmic factor

**Peiwei Wu and Qian Peng** · December 11, 2026

[Read the paper](even_cycle_turan_without_log.pdf) · [Zenodo version DOI](https://doi.org/10.5281/zenodo.25065194) · [All versions](https://doi.org/10.5281/zenodo.25065193)

For every fixed integer $k\ge4$, we prove
$$
\operatorname{ex}(n,C_{2k})\le
\frac{\sqrt6+\operatorname{arsinh}\sqrt2}{2}\sqrt{k}\,n^{1+1/k}
+O_k\!\left(n^{1+1/k-1/[k(k-1)]}\right).
$$
The host may contain cycles of other lengths. The proof bounds the ranks of parents in a breadth-first search, then iterates the resulting estimate with a square-root weight. The manuscript includes the trilayer embedding and the estimates for discarded walks.

For the octagon, the leading coefficients are at most 0.818940 in general graphs and 0.691360 in bipartite graphs of the same total order, with linear additive error. For the decagon, at most 48 paths survive the two endpoint tests at one ordered pair, and this local bound is sharp. It gives the upper coefficient $48^{1/5}/2$. The exact maximum in the abstract intersecting-path model is $d^{k-2}$.

## Reproduce the finite checks

Use Python 3.8 or later and a C++20 compiler with 128-bit integer support (Clang or GCC). Run either command from this directory.

```sh
python3 -I -B verify.py
python3 -O verify.py
```

The driver runs each component in both Python modes, compares its standard output byte-for-byte with the saved transcript, and compiles the C++ census with `-std=c++20 -O2 -Wall -Wextra -Werror -DNDEBUG`. Its own expected output is in [verification.txt](verification.txt).

| Program | Finite calculation | Transcript |
| --- | --- | --- |
| [verify_constants.py](verify_constants.py) | Abstract multiplicities, three-step masks, trilayer recurrence, transfer, and numerical coefficient bounds | [constants.txt](constants.txt) |
| [verify_peeling.py](verify_peeling.py) | Labelled trilayers, root-specific parent orders, threshold deletions, and path witnesses | [peeling.txt](peeling.txt) |
| [verify_stationary.py](verify_stationary.py) | Exact rational raw-walk proxy and both endpoint-oriented masses, rational weighted and wedge inequalities, and an auxiliary numerical entropy check | [stationary.txt](stationary.txt) |
| [verify_graphs.cpp](verify_graphs.cpp) | Graph censuses, exact integer capacities and squared moments, and directed and incoming-wedge mass checks in `long double` at absolute tolerance $10^{-12}$ | [graphs.txt](graphs.txt) |

The proof for arbitrary graphs and parameters is in the manuscript. The graph censuses and arithmetic certificates illustrate the finite cases specified there.

## Manuscript and license

Build the [LaTeX source](even_cycle_turan_without_log.tex) with `tectonic even_cycle_turan_without_log.tex`. The release contains the PDF, a source archive, and a SHA-256 manifest for both files. Correspondence may be addressed to Qian Peng at qianpeng@student.unimelb.edu.au.

The verification code is licensed under the MIT License. The manuscript, including its LaTeX source and PDF, is licensed under Creative Commons Attribution 4.0 International. [License terms](LICENSE)
