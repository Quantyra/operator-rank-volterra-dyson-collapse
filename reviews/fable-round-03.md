Status: all six files are read and every revised passage re-derived by hand; the report follows.

# Round-03 review — operator-rank-volterra-dyson-collapse — lens: PROOFS AND QUANTIFIERS (fable)

Frozen commit under review: `9a40d35c790a70f97f8abd91a7bf0601364a3228`. Read-only; nothing was executed and `reviews/` was not opened.

## Verdict: GO

All seven Round-02 minors and notes N1–N4, N8 are resolved as stated. I found no blockers, majors or minors in the revised passages. Five optional notes follow; none affects the correctness of any statement.

## Findings

### BLOCKER
None.

### MAJOR
None.

### MINOR
None.

### Resolution checks (all pass)

| Item | Location | Result |
|---|---|---|
| M1 | Thm 4(3) proof, `manuscript.tex:230` | Correct. With `u' = P u`: `c_i' = P^{-T} c_i`, `w_j' = P w_j`, so `f'_X = f_X∘P^{-1}` and `f'_Z = f_Z∘P^T`. Substituting in the Fourier sums gives `w' ∈ S'_X(b') ⇔ P^T w' ∈ S_X(P^{-1} b')` and `b' ∈ S'_Z(w') ⇔ P^{-1} b' ∈ S_Z(P^T w')`. Hence `(b,w) ↦ (Pb, P^{-T}w)` is a bijection of compatible pairs, and `S'_Z(P^{-T}w) = P·S_Z(w)` preserves cardinality. The mod-8 aggregation and the `c,w ≠ 0` restriction are respected because `P` is invertible. |
| M2 | Thm 3(1), `manuscript.tex:177` | Correct. `‖ℋΔt‖_F = √(2k)·4/k = 4√(2/k)`. For `k=64, Δt=1/16` this is `√128/16 = 1/√2 ≈ 0.7071`; for `k=512, Δt=1/128` it is `32/128 = 1/4`. Both lie on `Δt = 4/k`, with `α = e^{ikΔt/2} = e^{2i}` and `cos 2 < 0`. The quantifier "no dimension-independent Frobenius bound" follows from the norm tending to 0. The sufficient condition is consistent: at `A = I_k` its left side equals `kΔt/2 = 2 > π/2`. |
| M3 | Thm 2 proof, `manuscript.tex:146` | Correct. "Equivalently" is gone. The early return is sound: the determinant's valuation is the sum of the pivot valuations, so a sum of 5 or more gives `0 mod α^5`; this also covers a column vanishing to working precision. Precision `α^9` suffices: column-only pivoting loses at most the accumulated valuation (≤ 4 before return), leaving at least `α^5`. `O(k^4)` for division-free evaluation over the commutative ring `C[α]/(α^5)` is right. |
| M4 | Thm 2(1), `manuscript.tex:122` | Correct. `F_in`, `F_out ∈ C^{k×p}` with orthonormal columns are stated, with the explicit substitution for `|x_in⟩`, `|x_out⟩` in the recurrence. This matches `alg_dyson_flo`, where `F_w† U_cum[r] U_cum[j]† F_u = F_w† U_{r-1←j} F_u`. |
| M5 | `verify.py:1011-1015`, `:792-798`, `:26`, `:1928`, `:1971`, `:2009` | Correct. The `alg_cubezero_3a` docstring says self-contained with "compare" AKZ 2021 / Lampert 2025. The `spin2k_product_vacuum_amp` docstring uses `W^(1)…W^(m)` with leftmost/rightmost convention matching eq. (spin2k-single-pf) and the reversal in `seg_amp`. `4*A_ref` is right: `pp2 = 2|++⟩` is real, so `pp2ᵀ G³ pp2 = 4A_ref` and `cross_gi = 4A_ref·K_{Q1,Q2}`. |
| Bravyi | `manuscript.tex:156`; `README.md:11`; `.zenodo.json:5`; `lean-certification-plan.md:16` | Mutually consistent: the manuscript cites Sec. V Thm 1 plus Secs. IV and VI; the other three compress this to "Secs. IV–VI". See N-1 for what I could not confirm. |
| N1 | Lemma 1, `manuscript.tex:164,168` | Correct. The expansion groups terms by the set `S` of pairs not taking their `E(e)` edge; an adjacent arc crosses nothing, so its sign is `+1`; the restricted `D_w` contributes `∏_{q∈S} w_q`; no division by `e_p`. The interleaving remark is valid, including on each principal submatrix. |
| N2 | Thm 5(2), `manuscript.tex:258` | `K' := (I⊕S)K(I⊕S)^T` is defined before eq. (rank3-elim). `S_2`, `S_3` leave the first row `v_0` intact and `K'_I = K_I`. |
| N3 | Thm 5(2) proof, `manuscript.tex:276` | The fSWAP worldline tracking of `P_v` is stated. The sign claims hold: `P_v` anticommutes with earlier `C_e` on wire `v`, commutes with `D_e`, even single-wire gates and tracked routing, and equals `+1` on the input by hypothesis (iii). `P_v = −γ₁γ₂γ₃γ₄` matches the manuscript's Majorana convention. |
| N4 | Thm 5(2), `manuscript.tex:255` | `4k×4k` covariance on `2k` modes is consistent with two modes per logical qubit and with the later "circuit on `2k` modes". |
| N8 | Thm 2(2), `manuscript.tex:135` | Exactness is now scoped to the inner integral `∫‖r‖² dt`, with only the outer square root left. The degrees are right: `r` has degree ≤ 3, `‖r‖²` degree ≤ 6, 4-point Gauss–Legendre is exact to 7, and 7-point Newton–Cotes is exact to 7 over `Q`. |
| MathJax | `lean-certification-plan.md:16` | The `pmatrix` is present. See N-5 for a rendering caveat. |

### NOTE

- **N-1 (citation, unverified).** I could not confirm from the package that "Section V, Theorem 1" and "Sections IV and VI" are the right locators in Bravyi 2005. The bibliography cites the QIC journal version, whose section numbering may not be Roman; the Roman numerals may be those of the arXiv version. Recommend an author-side check, or citing by theorem or lemma name only.
- **N-2 (wording, `manuscript.tex:146`).** "Arithmetic over `C[α]/(α^5)` … at working precision `α^9`" names two rings. A clearer phrasing is "computed in `C[α]/(α^9)` and reduced mod `α^5`". The pivoting type is also unspecified. Full minimal-valuation pivoting needs only `α^5`; column pivoting needs the stated `α^9`. The claim is correct either way.
- **N-3 (Lemma 1, `manuscript.tex:164`).** The restriction to "even-sized blocks of `M`" is unnecessary. Moving an adjacent pair across a block of any size `n` is `2n` transpositions, hence even. The proof's adjacent-arc argument also applies verbatim to any ordering in which each pair is adjacent. The statement is correct but weaker than it needs to be.
- **N-4 (notation, `manuscript.tex:122,146`).** `F_in` is defined twice in Thm 2(1), once for the discrete and once for the continuous case. In the Thm 2 proof, `r` is both the residual `r(t)` and the exponent in `H^r (0≤r≤4)`. Both are cosmetic.
- **N-5 (rendering, `lean-certification-plan.md:16`).** The `pmatrix` uses `\\` inside inline `$…$`. Some Markdown renderers, GitHub among them as I recall, process backslash escapes before math, which would break the row separator. I did not render it; check the rendered page, or switch to a display block.

## Verification scope

### Done
- Read in full: `manuscript.tex` (all 410 lines), `README.md`, `CITATION.cff`, `.zenodo.json`, `lean-certification-plan.md`.
- Read in `verify.py`: lines 1–972, 1000–1329 and 1690–2019. This covers the header docstring, the Theorem 1–3 engines, `alg_cubezero_3a`, the Theorem 5 helpers, and the `B_6`, CubeZero and Theorem 5 checks in `main`.
- Hand re-derived every item in the table above.
- Spot-checked adjacent unrevised content that the revisions depend on:
  - CZ split: parity-block determinants `i`, `X_1 = 1 − σ₁σ₂(1+i)`, and the `3^b` and `(1+2i)^b` moments.
  - The dual cycle-space separation argument.
  - The halved-derivative formula for `q_{X,b}`.
  - The single-pair Majorana–Schur sanity check, `Pf = cos(θ/2) + i sin(θ/2)`.
  - The `Z[i]` falsifier scaling `4A_ref`, with `β = 2` and target amplitude `1/2`.
- Cross-file consistency of the Bravyi locators, `4A_ref = 8−6i`, `6144+1792i`, `M_2 = 3263/8`, and the `W^(1)…W^(m)` ordering.

### Not done
- No execution of `verify.py`. Reported numerics (e.g. `0.7071` aside, the error magnitudes, `455.3421`, `2.4803`, the `C_s` counts) were not reproduced.
- No PDF build or SHA-256 check.
- `verify.py` lines 973–999 and 1330–1689 were not read. These are the tail of `eval_quad_real_f2` and the Check 1–4 driver code before the `B_6` block.
- No full re-audit of unrevised proofs: Thm 1, Thm 4(1), (2), (4), and the Thm 3(2) Wick argument beyond a sanity check.
- No external literature lookup.

### Limitations
- The frozen commit was not independently confirmed, since no git commands were run. The review covers the working-tree files as read, which the session's git snapshot shows at `9a40d35` with only `reviews/` untracked.
- Section numbers in Bravyi 2005 and the content of the other cited works could not be verified from the package (see N-1).
- The affine-subspace structure of the `Z_4` Fourier supports in Thm 4(3) was taken as stated, as in earlier rounds. Only the basis-invariance argument built on it was re-derived.
