# Short character sums at prime powers and polynomial twists for arbitrary moduli

**Qian Peng and Peiwei Wu** · **v1.1.0** · First released January 1, 2027 ([v1 DOI](https://doi.org/10.5281/zenodo.25855085) · [Concept DOI](https://doi.org/10.5281/zenodo.25855084))  
Sole corresponding author: [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation](CITATION.cff) · [License](LICENSE)

## Summary of results

Write $e(t)=\exp(2\pi i t)$ and extend Dirichlet characters by zero off the units.

- **Prime powers $q=p^j$ ($j\ge 3$) below the quarter power (Theorem 1, Corollaries 1.1–1.2).** For every prime power $q=p^j$ with $j\ge 3$ and every fixed degree $d\ge 1$, polynomially twisted sums of nonprincipal Dirichlet characters $\chi$ modulo $q$ achieve a power saving in the conductor $f=\operatorname{cond}(\chi)$ on every interval of length $N\ge q^{1/4 - 3\cdot 10^{-6}}$, uniformly in the phase coefficients of real polynomials $P$ of degree at most $d$. Without a twist the saving is at least $q^{2\cdot 10^{-15}}$ in $q$ even for induced characters. At prime cubes $q=p^3$, every length exponent strictly above $14/57$ is admissible.
- **Arbitrary moduli with polynomial twists (Theorem 2).** For every modulus $q>1$, every primitive character modulo $q$, fixed $d\ge 1$, and fixed $\varepsilon>0$, the same twisted sums satisfy a uniform power saving on every interval of length $N\ge q^{1/4+\varepsilon}$.

## Lean 4 formalization

The accompanying Zenodo archive `charsums-prime-powers-lean4.tar.gz` formalizes all 24 numbered statements of version 1.1.0 in Lean 4.35.0 against Mathlib via 27 public declarations under `CharSums`, independently checked by `leanchecker`, `leanchecker-paranoid`, and `nanoda_bin` using only the three standard axioms (`propext`, `Classical.choice`, `Quot.sound`).

- **Smooth sums.** `Smooth.short_interval` establishes the short reciprocal-sum bound for interval lengths at least $q^{6\rho}$ via a differencing and second-moment unit-selection argument, while `Smooth.all_rational_averages` proves the complete rational averages separately.
- **Branches.** In `Branches.lean`, `Plane.branches` counts smooth contacts modulo $T^u$ in either affine chart over field extensions.

Unnumbered remarks remain outside Lean, and no Lean proof depends on `verify.py`.

## Verification script

Run the standalone Python script offline:

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error ./verify.py
```

## Release files and license

`main.tex`, `main.pdf`, and `verify.py` are distributed under [CC BY 4.0](LICENSE). The accompanying Lean 4 archive `charsums-prime-powers-lean4.tar.gz` carries its own MIT License. `SHA256SUMS.txt` records digests for the six repository files (`CITATION.cff`, `LICENSE`, `README.md`, `main.pdf`, `main.tex`, and `verify.py`).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
