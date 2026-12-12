# Exact-Phase Volterra-Dyson Collapse Across Clifford, Passive U(k), and Singularity-Free Spin(2k) Fermionic Systems, with Common-Disk Conformal Barriers and Gaussian Parity-Cycle Pfaffian Elimination

**Author:** Daniel Fredriksen (Quantyra Inc., ORCID [0009-0002-9123-7435](https://orcid.org/0009-0002-9123-7435)) · [Manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Prospective Lean plan](lean-certification-plan.md) · DOI: [10.5281/zenodo.25136200](https://doi.org/10.5281/zenodo.25136200)

## Summary

This standalone preprint package establishes exact-phase subspace-compression identities and classical simulation algorithms across Clifford, passive $U(k)$, and non-particle-conserving $\mathrm{Spin}(2k)$ systems together with concrete conformal, spectral, algebraic, and Pfaffian-elimination obstructions:

1. **Exact-phase `CH`-form Volterra–Dyson & Gram compression (Theorem 1):** Computes exact amplitudes for Clifford circuits interleaved with bounded-rank phase gates $G_r=I+(e^{i\theta_r}-1)P_r$ in $O((M+1)(c_C k + h_C k^2 + (M+1)k^2))$ field operations (`Alg Dyson-CkZ`), and compresses $f(H)|\psi_{\mathrm{in}}\rangle$ for frustrated stabilizer-projector Hamiltonians $H=\sum_{a=1}^s\lambda_a|\sigma_a\rangle\langle\sigma_a|$ via the intertwining identity $HS=SM_H$ (including $e^{-iHt}$ via the entire block exponential $\phi_1(-itM_H)$ and compressed unnormalized shifted linear solutions $(H+\mu I)^{-1}|\psi_{\mathrm{in}}\rangle$ via Sherman–Morrison–Woodbury push-through, contrasted with HHL; this classical identity does not execute HHL or claim a general dequantization of quantum linear systems), audited against active $64\mathrm{D}$ rank-$6/8$ singular-Gram dense references and executed on active $60$-qubit perturbations.
2. **Passive $U(k)$ fermionic collapse & exact degree-$6$ Cauchy–Schwarz Hermite residual (Theorem 2):** Lifts discrete (`Alg Dyson-FLO`) and continuous (`Alg Volterra-FLO`) Duhamel–Volterra equations to passive $U(k)$ dynamics perturbed by Slater projectors; distinguishes separately extrapolated squared norms ($n_R=1$) from the squared norm of the extrapolated amplitude ($|v_R|^2\approx 2.4803$, error $2.4858$) on a $T=32$ scalar aliasing witness; certifies nodal trajectories via the exact degree-$6$ $4$-point Gauss–Legendre Cauchy–Schwarz Hermite Schrödinger residual upper bound (parameterized by the actual nodal Slater count $R_m$); and verifies an active $40$-mode half-filling ($\binom{40}{20}\approx 1.38\times 10^{11}$) $8$-layer `Alg Dyson-FLO` echo.
3. **Weighted optional-pair Pfaffian lemma & singularity-free Majorana–Schur $\mathrm{Spin}(2k)$ packaging (Lemma 1 & Theorem 3):** Proves a standalone weighted optional-pair Pfaffian identity with mandatory legs (Lemma 1), reproduces the $U(\pi/2)=0$ two-mode Thouless singularity and the $\Delta t=4/k$ ($\operatorname{Re}\alpha<0$) dimension-dependent branch obstruction, and gives a direct singularity-free Majorana–Schur single-Pfaffian packaging in one $2mk\times 2mk$ Pfaffian for any $m$-factor product $\langle 0^k|\hat{W}^{(1)}\cdots\hat{W}^{(m)}|0^k\rangle$ (zero Thouless inversions, zero time stepping, zero sign ambiguity; calibrated against Robledo 2009, Bertsch–Robledo 2012, Avez–Bender 2012, Wimmer 2012, and Bravyi 2005 Secs. IV–VI; verified against $64\mathrm{D}$ Jordan–Wigner single-layer and $4$-layer `Alg Dyson-Spin(2k)` circuits plus $k=12$ cross-half, $k=64$ $\operatorname{Re}<0$, and $k=1$ $10^{-13}$-scale regressions).
4. **Conformal, Schur, exact-integer $B_6$, and cubic-slice results (Theorem 4):** Proves the common-disk conformal harmonic-measure bound on $D=\{|z-1/3|\le 2/3\}$ covering complex multishift expansions; distinguishes literal Schur-complement (`455.3421`, `6.78496`) from reweighted-chain (`6.85410`) condition numbers; gives a self-contained exact $\mathbb{Z}[\zeta_8]$ integer verification of the $6$-qubit nonflat block $B_6$ ($r_T=12$, zero cubic radical on all four layers, certified basis-invariant combinatorial second-moment statistic $M_2=3263/8$) with proved tensor-product multiplicativity; and proves a self-contained exact Las Vegas cubic-sum solver in expected $\mathrm{poly}(d)2^{3a}$ time (`Alg CubeZero-3a`, situated alongside Adiprasito–Kazhdan–Ziegler 2021 and Lampert 2025, with exact $\mathbb{F}_2$ XOR subspace invariants and seed-$259$ regression).
5. **Gaussian parity-cycle replacement & Pfaffian elimination (Theorem 5):** Under wire-wise even-parity Gaussian boundary-state and parity-preserving Gaussian single-wire matchgate hypotheses, constructs the full-rank nonunitary two-mode complex Gaussian split $G_\pm=D\pm C$ (parity-block determinants $i$, full determinant $-1$, via Bravyi 2005) for $\mathrm{CZ}$, proves the exact cycle-space variance identity and $3^b$ second-moment falsifier, proves dual cycle-space parity projection, rank-$\le 3$ four-leg-to-pair Pfaffian elimination (including the zero-pivot branch), and single-Pfaffian optional-pair summation (via Lemma 1), and certifies via exact $\mathbb{Z}[i]$ $24$-term Leibniz determinants the $4$-mode $3$-$\mathrm{CZ}$ rank-$4/4$ falsifier ($4A_{\mathrm{ref}}=8-6i$, $\det(4A_{\mathrm{ref}} K_{Q_1,Q_2})=6144+1792i$).

## Explicit Scope & Non-Claims

- **Ordinary BPP versus BQP remains strictly open.** The bounded-rank simulation methods analyzed here require polynomial departure rank $M=\mathrm{poly}(k)$ and exact-phase free-group overlap access; generic local non-Clifford or Hubbard gates have departure rank $\Theta(2^k)$ and remain outside these regimes.
- **Exact vs. numerical checks:** Exact integer/$\mathbb{Z}[\zeta_8]$/$\mathbb{Z}[i]$/`Fraction` checks cover $B_6$, `Alg CubeZero-3a`, the $\mathrm{CZ}$ split, $3^b$ second moments, and the $4$-mode $3$-$\mathrm{CZ}$ rank-$4/4$ determinant ($6144+1792i$); continuous/matrix-function and Pfaffian-amplitude cross-checks use IEEE-754 double precision. General all-$k$, all-$m$, and asymptotic claims rest on the written analytic proofs.
- **Informal AI-assisted preprint:** Proofs, exposition, and executable checks were developed with AI assistance; this package is **not** Lean-formalized (see [`lean-certification-plan.md`](lean-certification-plan.md)) and has **not** undergone external human peer review.

## Reproducibility

Requires Python 3.10+ (standard library only, zero external packages; tested on Python 3.14.10; deterministic PRNG seeds, subject to standard IEEE-754 floating-point reproducibility on numerical checks; runtime typically ~45–90 seconds):

```bash
python -B -W error verify.py
```

To rebuild `manuscript.pdf` deterministically with Tectonic 0.17.0 using its default TeXLive 2022.0 bundle (`SOURCE_DATE_EPOCH=1797033600`; SHA-256 `B2693A3AB6CF9EB8B77B99AF4D9835F5BC54C7D75419F85B71525FA2C4E7908D`, reproducible bit-for-bit on the same TeX bundle):

```bash
SOURCE_DATE_EPOCH=1797033600 tectonic manuscript.tex
```

On Windows PowerShell:

```powershell
$env:SOURCE_DATE_EPOCH="1797033600"; tectonic manuscript.tex
```

## License

Released under [CC BY 4.0](LICENSE).
