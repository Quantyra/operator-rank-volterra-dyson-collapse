I'll verify the two Round-02 literature fixes and the attribution polish on the frozen tree, reading only the named package files.

The tree lists the package files. Next I’ll read the Bravyi and Lampert passages in the allowed sources and check that the two literature fixes stay consistent.

The docstring no longer says “adapting Lampert (2024).” I’ll read the bibliography and the Bravyi sentences in full to check whether the section split is consistent.

Long TeX lines are cut in the first pass. I’ll pull the Bravyi, Lampert, and proof-polish sentences in pieces and check them against the primary papers.

# Round-03 review — operator-rank-volterra-dyson-collapse — lens: ADVERSARIAL SCOPE AND PRIMARY LITERATURE (grok)

## Verdict: GO-WITH-NOTES

Both Round-02 literature minors are closed on the frozen tree. `alg_cubezero_3a` is self-contained and no longer says it adapts Lampert (2024). The manuscript now pins Bravyi 2005, Section V, Theorem 1, to the nonsingular Gaussian-operator characterization and pins the \(2k\times 2k\) correlation-matrix update to Sections IV and VI. That split matches Bravyi’s own organization in `quant-ph/0404180`. The surgical proof edits do not add a false priority claim or widen the BPP-versus-BQP, HHL, or Gaussian-boundary scope. One residual range citation remains in the summaries.

## Findings

### BLOCKER

None.

### MAJOR

None.

### MINOR

None.

### NOTE

**Residual “Secs. IV–VI” in the summaries.** The operative sentence in `manuscript.tex` (the Spin(\(2k\)) setup before Lemma 1) is split correctly: Section V, Theorem 1, is the nonsingular characterization, and Sections IV and VI are the \(2k\times 2k\) correlation-matrix update. Bravyi’s introduction uses those words for Theorem 1, defines the \(2n\times 2n\) correlation matrix and the canonical action in Section IV, and defers the output correlation-matrix calculation to Section VI (the general Gaussian-map update). Section VIII only specializes that calculus to fermionic-linear-optics measurements and points back to the unitary case. The abstract’s “Bravyi’s \(O(mk^3)\) covariance calculus” follows the same split and does not call Theorem 1 an update rule.

`README.md`, `.zenodo.json`, and `lean-certification-plan.md` still calibrate the Majorana–Schur packaging against “Bravyi 2005 Secs. IV–VI”. That is a neighborhood citation of the Gaussian-state, characterization, and Gaussian-map block. It does not restate Theorem 1 as the update rule. Theorem 5’s “nonunitary Gaussian-map calculus” and “quadratic Clifford-algebra exponential closure” stay on the operator closure (Section V, Definition 2 and the product corollary), not on the covariance update.

**Cubic-sum comparison is scoped as comparison.** The `alg_cubezero_3a` docstring, Theorem 4(4), `README.md`, and the Lean plan say “self-contained” and “compare” / “situated alongside” Adiprasito–Kazhdan–Ziegler 2021 and Lampert 2025. The bibliography matches the primary records: AKZ, *On the Schmidt and analytic ranks for trilinear forms*, preprint (2021), `arXiv:2102.03659` (still a preprint); Lampert, *Slice rank and analytic rank for trilinear forms*, Discrete Analysis 2025:25, DOI `10.19086/da.145198`, `arXiv:2404.19704`. The written proof does not invoke either theorem. Zenodo names the solver without those authors and lists both records under `related_identifiers`. No “adapting Lampert (2024)” string remains in the allowed files.

The proof-polish sentences stay inside the paper’s own claims: the \(\mathrm{GL}(r,\mathbb{F}_2)\) bijection for \(M_2\), the \(k=64\) value \(\|\mathcal{H}\Delta t\|_F=1/\sqrt{2}\), Taylor-jet pivoting versus an \(O(k^4)\) division-free determinant, Slater input and output for discrete passive \(U(k)\), even-block interleaving in Lemma 1, and a \(4k\times 4k\) Majorana covariance on \(2k\) modes. `CITATION.cff` still marks the work unpublished, not Lean-certified, and not a resolution of BPP versus BQP. The same non-claims appear in the manuscript, README, Zenodo description, and Lean plan (formal coverage zero).

## Verification scope

**Done.** Read `manuscript.tex` (long lines cross-checked on `manuscript.pdf`), `README.md`, `CITATION.cff`, `.zenodo.json`, `lean-certification-plan.md`, and the `verify.py` module header plus the `alg_cubezero_3a` docstring. Checked Bravyi, *Lagrangian representation for fermionic linear optics*, Quantum Inf. Comput. **5** (2005), no. 3, 216–238 (`arXiv:quant-ph/0404180`), against the arXiv HTML section roadmap, Theorem 1, and the correlation-matrix deferral. Checked the AKZ and Lampert bibliographic identities against arXiv and Discrete Analysis.

**Not done.** No shell, so `verify.py` was not executed and the `9a40d35` diff was not replayed. `reviews/` was not opened. No `github.com/Quantyra/...` URL was fetched.

**Limitations.** Section numbers are those of `quant-ph/0404180` (v2), which the QIC 2005 publication follows in the introduction and Theorem 1. This pass judged attribution and claim scope, not a fresh proof audit of the Pfaffian identities or the cubic-sum runtime.
