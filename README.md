# A Local–Global Principle for Integral Diagonal Tensors and Their Finite Copy Complexity

**Fahad Alasmari**, independent researcher, December 2026.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24992334.svg)](https://doi.org/10.5281/zenodo.24992334)

This repository contains the paper and everything needed to check its computations.

- The paper: [`paper/paper.pdf`](paper/paper.pdf). The LaTeX source is [`paper/paper.tex`](paper/paper.tex).
- The scripts that reproduce every computational claim.
- The integer certificates used in the proofs.

The proofs have not yet been reviewed by independent experts. Reports of errors, gaps or earlier results are very welcome. Please open an issue.

## Main results

For integer tensors `S`, `T` of order `d`, the paper studies `C_n(S,T)`. This is the least number of direct-sum copies of `S^{⊗n}` that restrict to `T^{⊗n}` by integer matrices on the legs.

1. **Local–global principle (Theorem 1.1).** Let `m ≥ (d−1)(r−1)+2`. Then `D(a_1,…,a_m)` restricts over ℤ to `D(b_1,…,b_r)` if and only if it does so over every localisation ℤ_(p). This holds if and only if, for every prime `p`, the `b_i` can be assigned distinct `a_j` of no larger `p`-adic valuation.
2. **Exact copy complexity (Theorem 1.4).** Let `a_1,…,a_k > 1` be pairwise coprime. In order 3, `C_n(D(a_1,…,a_k), U_k) = ⌈(k/(k−1))^n⌉` for all `k ≥ 2` and `n ≥ 1`. The same holds in order `d ≥ 4` whenever `(k/(k−1))^n > d−2`.
3. **Routing (Theorem 1.5).** Routing combines disjoint groups of source terms by Bézout's identity.
   - It attains the lower bound for `k ∈ {3,4,5}`, and for all large `n` at any fixed `k`.
   - With two copies it succeeds exactly under an explicit counting criterion.
   - It fails for infinitely many `(k,n)`. The smallest `k` is 51, with `(k,n) = (51,35)`.
   - Hence general restriction is strictly stronger than routing.
4. **Local–global obstruction (Theorem 1.8).** Without the size condition the principle fails. For coprime `a,b > 1` and `d ≥ 3`, `D(a,b)^{⊗n}` restricts to `D(1,ab)^{⊗n}` over every ℤ_(p) but never over ℤ.

## Reproducing the computations

You need Python 3.9 or later. Run from the repository root:

```
python scripts/run_all.py
```

The outputs are written to `outputs/`. The repository already contains the outputs of a reference run, so you can compare against them.

| Script | Needs | What it checks | Paper |
|---|---|---|---|
| `scripts/verify.py` | standard library only | Exact integer checks: the 8 coefficients of the explicit restriction of `D(30,154,273,715)` to `U_2`; the thresholds in Table 1; the two-copy criterion for all `3 ≤ k ≤ 250`, giving exactly the 7 failing pairs and the 60-digit counts at `(51,35)`; and all 6 packing certificates | Example 3.1, Tables 1–2, Thm 1.5(ii)–(iii) |
| `scripts/interpolate.py` | standard library only | Builds integer restrictions following the proof of Theorem 1.1, in orders 3, 4 and 5, including targets that are not unit tensors. Every coefficient of the result is checked exactly | Thm 1.1, Thm 1.7 |
| `scripts/dvr_example.py` | standard library only | Exact finite copy costs in Sheshadri's Example 2.22 over a DVR, which tend to `(1+√2)/2` | Relation to earlier work |
| `scripts/audit_volkova.py` | numpy | Floating-point comparison of Lemmas 5.2–5.3 and Volkova's bound with the exact distribution of occupied cells, and an exact check of Volkova's moment formulas | Sect. 5.3 (numerical check only) |
| `scripts/density.py` | numpy | Checks that the predicted window `0 < δ < 2η` matches the actual two-copy failures for `k ≤ 1500` | Remark 5.5 (illustration only) |
| `scripts/find_certificates.py` | numpy, scipy | Searches for the packing certificates by integer programming. Optional: `python scripts/run_all.py --with-search` | Thm 1.5(ii) |

Every proof in the paper is either written out in full or rests on the exact integer checks in `verify.py`. The floating-point scripts are illustrations, and no proof depends on them. The certificates in `certificates/certificates.json` were found by a MILP solver. They are then checked by `verify.py` in exact arithmetic, independently of the solver.

### Certificate format

`certificates/certificates.json` is a list with one entry per case `(k, n)`. Each entry gives:

- `copies`: the number of copies used, which equals the lower bound `⌈(k/(k−1))^n⌉`.
- `groups`: a list of pairs `[family, multiplicity]`.

A family is a list of missing-label sets whose union is `{1,…,k}`. A certificate is valid when two conditions hold:

- The multiplicities sum to `k^n`.
- For every set `M`, the total multiplicity of the families containing `M` is at most `copies · onto(n, k−|M|)`.

`verify.py` checks exactly these conditions.

## Building the paper

`paper/paper.tex` uses only standard packages, and compiles with `pdflatex` (run it twice), `latexmk` or `tectonic`.

## Integrity

`SHA256SUMS` lists checksums of all files. On Linux or macOS, check them with `sha256sum -c SHA256SUMS`.

## Citation

See `CITATION.cff`.

## Use of AI tools

OpenAI GPT-6.2 was used in developing some of the theorems and proofs, and to help with the writing.

## License

The paper (`paper/`) is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts, certificates and outputs are licensed under the MIT License; see [`LICENSE`](LICENSE).
