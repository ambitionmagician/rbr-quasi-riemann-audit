# A 49-Page Proof, Triaged in Public

## What I checked in the new Quasi-Riemann Hypothesis preprint, and what I did not

All source papers are unrefereed preprints. This audit is automated triage, not verification of correctness.

On 5 October 2026, OpenAI released a preprint titled *The Quasi-Riemann Hypothesis*. Theorem 1.1 claims a zero-free half-plane Re s > 11/12 for the Dedekind zeta function of Q(sqrt(-3)) and every finite-order Hecke L-function over that field, including the Riemann zeta function. The paper runs 49 pages, with 24 numbered items.

A claim of this size deserves a fast, honest map before anyone spends months checking it, so I built one. The Radical Blueprinting Research audit package is out today. It separates what a machine can check from what only a human can judge. It does not say whether the proof is right.

## What the machines checked

Four scripts ship with the report, and all four ran cleanly on 14 December 2026.

The shared LaTeX parser found 9 sections, 24 theorem-like items, 348 internal references, 99 citation commands, and 51 bibliography keys. Of those keys, 46 are cited and 5 are never cited: GZ23, LZZ26, Page35, Sie35, Tat51. There are no undefined references and no duplicate labels. Proof references are attached to the item they prove, which gives a dependency graph.

The arithmetic script passed 747 of 747 checks. It covers the Lemma 4.1 identities, reciprocity, multiplicativity of the Gauss sum and ray-class factor, and the local theta identity (A.31) for prime norms 7, 13, 19, and 31.

The ledger script passed 25 of 25 checks. It verifies the exponent bookkeeping from the target D^(2+theta+eps) = D^(1+eps) H through the two square terms, the cube cutoff, the transfer condition, and the final gap.

The idoneal script confirmed that all 65 numbers in Euler's list have class-group exponent dividing 2 for discriminant -4n. Scanning n = 1 to 1848 with the same criterion reproduces the list exactly.

## What the machines did not check

The analytic core. The theta transformation with fixed ray-class twists, the Goldmakher-Louvel quadratic large sieve, the cube reduction, the transfer estimates, and the Mellin argument in Section 3 were read only. None of my code tests them.

I did not build the repository's Lean formalization. It covers the stronger 7/8 paper family from 30 September 2026 and its Landau-Siegel companion. This 11/12 paper is listed as the alternate proof.

I did not audit the external theorems in full or search numerically for zeros. Finite zero data cannot separate Re s > 11/12 from a slightly weaker half-plane anyway.

## Four places to look first

These are places to check, not claims of error.

1. The theta transformation in Proposition 6.2 and Appendix A.2. The local identity passes 48 finite checks, but normalization, the scalar C = -i/81, the Mellin functional equation, and the uniformity in the cusp parameters are not verified.
2. The Goldmakher-Louvel quadratic large sieve in Lemma 6.5 and its use in Lemma 6.6. Does the stated scope cover squarefree conductors in the ray class needed here?
3. The cube reduction in Lemma 5.3 and the transfer estimate in Proposition 5.4. The exponent ledger agrees; the combinatorial regrouping and kernel estimates were read but not checked.
4. The Section 3 deduction from the mean-square bound to the zero-free half-plane, including constants and the logarithmic loss.

## What ships

The package holds the audit report in PDF and DOCX, the four scripts, their JSON and text outputs, a dependency diagram, README with install steps and limitations, citation and Zenodo metadata, and this post. It contains no text from the paper, no copy of the PDF, and no copy of the LaTeX source. Every direct quotation is 15 words or fewer.

- Report DOI: [10.5281/zenodo.25216626](https://doi.org/10.5281/zenodo.25216626)
- Code and data: [https://github.com/ambitionmagician/rbr-quasi-riemann-audit](https://github.com/ambitionmagician/rbr-quasi-riemann-audit)
- Source paper: [OpenAI Math Release preprint](https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/paper2.pdf)

Triage before trust: read the proof, check the chain, cite the source.
