# RBR Audit Package: The Quasi-Riemann Hypothesis

All source papers are unrefereed preprints. This audit is automated triage, not verification of correctness.

This package is an automated triage of the OpenAI Math Release preprint *The Quasi-Riemann Hypothesis* (5 October 2026). It records what was read, what was checked by machine, what was not checked, and where a human should look first. It gives no verdict on whether the proof is correct.

Author: Dr. Brent Allen Jensen, Radical Blueprinting Research (ORCID 0009-0007-1004-0742).

Zenodo DOI: [10.5281/zenodo.25216626](https://doi.org/10.5281/zenodo.25216626)  
GitHub: https://github.com/ambitionmagician/rbr-quasi-riemann-audit

## Contents

| Path | What it is |
| --- | --- |
| `Quasi-Riemann_Audit_Report.pdf` | Audit report, 18 pages, RBR layout. Best for reading and archiving. |
| `Quasi-Riemann_Audit_Report.docx` | Editable version of the same report. |
| `scripts/latex_lemma_graph.py` | Shared LaTeX parser: sections, theorem-like items, labels, references, proof attribution, citations, BibTeX. Standard library only. |
| `scripts/check_arithmetic_identities.py` | Finite checks of Lemma 4.1, reciprocity, multiplicativity, and the local theta identity (A.31). Standard library only. |
| `scripts/check_exponent_ledger.py` | Exact rational checks of exponent and cutoff claims in Proposition 3.1 and Section 5. Needs SymPy. |
| `scripts/check_idoneal_list.py` | Class-group check of Euler's 65 idoneal numbers and scan of n = 1..1848. Standard library only. |
| `data/lemma_graph.json`, `.mmd`, `_summary.txt` | Parser outputs for the source LaTeX. |
| `data/arithmetic_checks.json`, `.txt` | Detailed arithmetic check results and console summary. |
| `data/exponent_ledger.json`, `.txt` | Ledger check results and console summary. |
| `data/idoneal_check.json`, `.txt` | Idoneal list check results and console summary. |
| `data/dependency_diagram.png` | Figure 1 of the report. |
| `CITATION.cff` | Citation metadata for this package. |
| `zenodo.json` | Zenodo deposition metadata, CC-BY-4.0. |
| `medium_post.md` | Plain-language announcement post (about 600 words). |

The source paper, its PDF, and its LaTeX file are not included. The source repository is licensed Apache-2.0; link to it or quote briefly under its terms.

## Requirements

- Python 3.10 or newer. Tested with Python 3.12.3.
- SymPy 1.14.0 for the exponent ledger check. Install it into a virtual environment:
  - Linux and macOS: `python3 -m venv .venv && .venv/bin/pip install sympy==1.14.0`
  - Windows: `py -3 -m venv .venv && .venv\Scripts\pip install sympy==1.14.0`
- The parser, the arithmetic checker, and the idoneal script use only the Python standard library.
- Node.js is not needed to run the scripts. It was used only to build the DOCX report.

Run the commands below from the package root (the folder that contains `scripts/` and `data/`).

## Getting the source file

The parser and the report line numbers refer to the LaTeX source fetched on 14 December 2026 from:

`https://raw.githubusercontent.com/openai/math/main/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/build/paper2.tex`

Save it as `paper2.tex` in the package root:

```bash
curl -L -o paper2.tex https://raw.githubusercontent.com/openai/math/main/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/build/paper2.tex
```

Line numbers and parsed counts can change if the repository is updated.

## Usage

### 1. Lemma-graph parser

```bash
python3 scripts/latex_lemma_graph.py --selftest
python3 scripts/latex_lemma_graph.py paper2.tex --json data/lemma_graph.json --mermaid data/lemma_graph.mmd --summary > data/lemma_graph_summary.txt
```

Example output (built-in self test):

```text
selftest: PASS (3 sections, A.1 numbering, item refs, equation owner, citations)
```

Example output (first lines on `paper2.tex`):

```text
Sections: 9  Items: 24  Refs: 348  Citations: 99
```

The end of the summary reports bibliography keys, for example:

```text
Bibliography keys: 51; cited: 46
Uncited bibliography keys: GZ23, LZZ26, Page35, Sie35, Tat51
```

### 2. Arithmetic identity checks

```bash
python3 scripts/check_arithmetic_identities.py --json data/arithmetic_checks.json | tee data/arithmetic_checks.txt
```

Example output:

```text
group A: 432/432 passed
group C: 264/264 passed
group D: 48/48 passed
group setup: 3/3 passed
ALL CHECKS PASSED (747 checks)
```

`--norm-max 31` is the default upper bound for prime norms; lower it for a faster run.

### 3. Exponent and cutoff ledger

```bash
.venv/bin/python scripts/check_exponent_ledger.py --json data/exponent_ledger.json | tee data/exponent_ledger.txt
```

Example output:

```text
25/25 ledger checks passed
```

The script prints PASS or FAIL for each of the 25 checks, with the compared exponents.

### 4. Idoneal number list

```bash
python3 scripts/check_idoneal_list.py --json data/idoneal_check.json | tee data/idoneal_check.txt
```

Example output:

```text
Euler list entries: 65 (expected 65)
All 65 listed numbers have class-group exponent dividing 2: True
Scan n=1..1848 with the same criterion: 65 numbers; equals Euler's list: True
STATUS: PASS
```

## What the checks cover

- Parser: counts sections, theorem-like items, internal references, citations, and BibTeX keys; attaches proof references to the item they prove; checks for undefined and duplicate labels.
- Arithmetic: Lemma 4.1 identities (Gauss sums, quadratic Gauss formula, reciprocity, ray-class factors), multiplicativity of G and a_xi, and the local theta transformation identity (A.31), for the prime norms 7, 13, 19, and 31 and for the identity class. Tolerance 1e-8 for numerical equalities.
- Ledger: the target exponent D^(2+theta+eps) = D^(1+eps) H, the two square terms, the theta range 0 < theta <= 1/10, H_range, H_c, the short and long parts, the transfer condition, and the final gap.
- Idoneal list: genus theory criterion that the class group of discriminant -4n has exponent dividing 2; comparison of this criterion with Euler's 65 numbers and with the scan n = 1..1848.

## Limitations

- This is triage, not verification. Nothing here confirms or refutes Theorem 1.1.
- Finite checks only sample small prime norms and the identity class. They do not prove an identity for all primes and all ray classes.
- The ledger checks formal consequences of the exponents as stated in the paper. It does not check that the analytic estimates that produce those exponents are valid.
- The idoneal check tests one classical criterion for the given list. It does not audit the external route from Landau-Siegel zeros to the list.
- The analytic core (theta transformation, quadratic large sieve, cube reduction, transfer estimates, Mellin argument) was read only. No code here checks it.
- The Lean formalization in the source repository was not built. It covers the stronger 7/8 paper family, not this 11/12 companion.
- No numerical search for zeta or L-function zeros was run. Finite zero data cannot separate a zero-free half-plane from a slightly weaker one.
- The parser is a lightweight LaTeX reader, not a TeX engine. Counts depend on the source revision. Items are the theorem-like environments it recognizes; inline claims are not counted as items.
- External results (Dunn-Radziwill, Patterson, Goldmakher-Louvel, Iwaniec-Kowalski, Davenport, Landau, and others) were not audited in full. Table 4 of the report states what was checked and what was not.
- Line numbers, labels, and counts refer to the source file as fetched on 14 December 2026.
- Licensed CC BY 4.0 (see LICENSE).

## Source paper

BibTeX entry supplied by the source preprint README:

```bibtex
@misc{OAI:The-Quasi-Riemann-Hypothesis-October-5-2026,
  author={{OpenAI}},
  title={{The Quasi-Riemann Hypothesis}},
  howpublished={OpenAI Math Release preprint \href{https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/paper2.pdf}{OAI:The-Quasi-Riemann-Hypothesis-October-5-2026}},
  year={2026}
}
```

Repository catalogue facts checked on 14 December 2026: `CONTENTS.md` item 003 lists the 30 September 2026 paper (Re s > 7/8) as the main entry with a Lean link, and this 11/12 paper as the alternate proof. `lean/docs/003.md` and `lean/formalization.yaml` cover the 7/8 paper and the 1 October 2026 Landau-Siegel companion. The repository README says papers are raw research data and that some unformalized results could have issues.

## License

Creative Commons Attribution 4.0 International (CC BY 4.0). See `LICENSE`.

GitHub: https://github.com/ambitionmagician/rbr-quasi-riemann-audit
