# Short character sums at prime powers and polynomial twists for arbitrary moduli

**Qian Peng and Peiwei Wu** · 2027-01-01  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation](CITATION.cff)

## Results

Write $e(t)=\exp(2\pi i t)$ and extend Dirichlet characters by zero off the units.

**Theorem 1.** Let $q=p^j$ with $p$ prime and $j\ge 3$. Every nonprincipal character modulo $q$ satisfies

$$
\left|\sum_{M<n\le M+N}\chi(n)\right|\ll Nq^{-\eta}
\qquad (N\ge q^{1/4-\delta}).
$$

The implied constant is absolute and the estimate holds on every integer interval. The following exponents are admissible.

| Characters | $\delta$ | $\eta$ |
| --- | --- | --- |
| Nonprincipal, all $p$ and $j\ge 3$ | $1/(2\cdot 10^{10})$ | $10^{-23}$ |
| Primitive, $q=p^3$ | $1/2{,}000{,}000$ | $1/30{,}000{,}000{,}000{,}000$ |

**Corollary 1.1.** For a primitive character modulo $q=p^3$ with $p$ a sufficiently large odd prime, Vinogradov's argument gives

$$
\min\{n\ge1:\chi(n)\notin\{0,1\}\}
\ll q^{1/(4\sqrt{\mathrm e})-1/(4{,}000{,}000\sqrt{\mathrm e})}.
$$

Section 8.1 also gives the stronger elementary estimate $O((\log p)^2)$ for this family using the character order.

**Theorem 2.** Fix an integer $d\ge1$ and $\varepsilon>0$. For any modulus $q>1$, any primitive character modulo $q$, and any real polynomial $P$ of degree at most $d$,

$$
\left|\sum_{M<n\le M+N}\chi(n)e(P(n))\right|
\ll_{d,\varepsilon} Nq^{-\delta(d,\varepsilon)}
\qquad (N\ge q^{1/4+\varepsilon}).
$$

The saving $\delta(d,\varepsilon)>0$ is uniform in the coefficients, the interval location and the factorization of $q$. The primitivity hypothesis matters here. For example, a character induced from modulus $3$ can correlate with $e(n/3)$ on full periods at arbitrarily large powers of $3$.

## Guide to the proofs

- **Sections 2–4** give the contact and spacing estimates, average over progression starts at depths at least five, and reduce the low depths to a count of pairs of digits admitting large values.
- **Sections 5–8** prove the parabola and lifted cubic energy estimates and complete the conductor reduction. The cubic argument uses seven additive directions to recover third differences from fourth differences. Centering the resulting cubes constrains both a set of lifts and its squares.
- **Sections 9–12** group the translates by integer power sums and bound their correlations on a common list. Nested congruence classes treat large primes. Differencing with overlapping factors treats the small primes.
- **Section 13 and Appendix A** explain the limits of the estimates and prove the two complete prime-field sum bounds used in the mixed argument.

## Reproduction

The program uses only the Python 3.8 or later standard library. From this directory, verify the distributed files and run the exact checks with

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
```

To rebuild the manuscript in a separate directory with Tectonic, run

```sh
build_dir=$(mktemp -d)
SOURCE_DATE_EPOCH=1798761600 tectonic -X compile main.tex --outdir "$build_dir"
```

The program checks exponent arithmetic, 1,859 logarithm addition identities, 250,224 prime-cube tuple lifts, 241,400 fourth-power lift identities, the signed inclusion determinant $-47{,}775{,}744$ and the lifted square identity on 240,704 four-dimensional cubes. It also tests moment expansions, interval multiplicities, digit refinements, local correlations, changes of period, grouping by integer power sums and examples over quadratic field extensions.

Of 28 mixed-sum parameter inputs, 12 satisfy $J\le 100{,}000$ and reach the final large-integer checks. The weighted recursion tests include surviving pairs with parent precision $\ell=1$ and child precision $t=2,3$. The 40 root tests include a quartic whose roots modulo $7^6$ occupy four classes modulo 49, two with unit denominator. The filtering tests check deletion and mass bounds in finite examples. The manuscript proves the uniform estimates and limiting arguments.

The manuscript and verification program are licensed under [CC BY 4.0](LICENSE).

