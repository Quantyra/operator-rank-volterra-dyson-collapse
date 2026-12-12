# Exact-Phase Volterra-Dyson Collapse Across Clifford, Passive U(k), and Chart-Safe Spin(2k) Fermionic Systems, with Common-Disk Conformal Barriers and Gaussian Parity-Cycle Pfaffian Elimination

**Author:** Daniel Fredriksen (Quantyra Inc., ORCID [0009-0002-9123-7435](https://orcid.org/0009-0002-9123-7435)) · [Manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Prospective Lean plan](lean-certification-plan.md)

## Summary

This standalone preprint package establishes exact-phase subspace-compression algorithms across Clifford, passive $U(k)$, and non-particle-conserving $\mathrm{Spin}(2k)$ systems together with sharp conformal, algebraic, and Pfaffian-elimination barriers:

1. **Exact-phase `CH`-form Volterra–Dyson & Gram compression (Theorem 1):** Deterministic polynomial-time exact simulation of Clifford circuits interleaved with codimension-$O(\log k)$ multi-controlled phase gates (`Alg Dyson-CkZ`) and frustrated non-commuting stabilizer-projector Hamiltonians (long-time $e^{-iHt}$ via $\phi_1(-itM)$ and exact HHL inversion $(H+\mu I)^{-1}$ under explicit conditioning hypotheses), audited against $64\mathrm{D}$ dense statevectors and executed at $60$ qubits.
2. **Passive $U(k)$ fermionic collapse & certified Hermite Schrödinger residual (Theorem 2):** Lifts discrete (`Alg Dyson-FLO`) and continuous (`Alg Volterra-FLO`) Volterra–Dyson equations to full-rank all-to-all $U(k)$ dynamics perturbed by Slater projectors, reproduces a $T=32$ norm-only Romberg false pass (amplitude error $2.4858$), and certifies true amplitude accuracy via the exact piecewise-cubic Hermite Schrödinger residual bound.
3. **Chart-safe $\mathrm{Spin}(2k)$ Bogoliubov–de Gennes propagation (Theorem 3):** Reproduces the $U(\pi/2)=0$ Thouless singularity on a two-mode pairing generator and repairs it via adaptive pairwise Bogoliubov chart transitions using Robledo's Pfaffian overlap formula (recovering $\alpha(\pi)=-1$ to $3.09\times 10^{-14}$ and matching $64\mathrm{D}$ Jordan–Wigner BdG evolution to $5.12\times 10^{-16}$).
4. **Conformal, Schur, nonflat-block, and cubic-slice barriers (Theorem 4):** Establishes the common-disk conformal harmonic-measure bound on $D=\{|z-1/3|\le 2/3\}$ covering complex multishift products; distinguishes literal Schur-complement (`455.3421`, `6.78496`) from reweighted-chain (`6.85410`) condition numbers; certifies the scalable $6$-qubit nonflat block $B_6$ ($r_T=12$, $M_2=3263/8$) while retiring the defective $4$-qubit block; and proves exact Las Vegas cubic summation in expected $\mathrm{poly}(d)2^{3a}$ time (`Alg CubeZero-3a`, adapting Lampert 2024).
5. **Gaussian parity-cycle replacement & Pfaffian elimination (Theorem 5):** Constructs the full-rank two-mode matchgate split $G_\pm=D\pm C$ ($\det=i$) for $\mathrm{CZ}$, proves the exact cycle-space variance identity and $3^b$ falsifier, proves exact rank-$\le 3$ four-leg-to-pair Pfaffian elimination and single-Pfaffian optional-pair contraction, and exhibits the $4$-mode $3$-$\mathrm{CZ}$ rank-$4/4$ falsifier (scaled determinant $6144+1792i$).

## Explicit Scope & Non-Claims

- **Ordinary BPP versus BQP remains strictly open.** Every tractable simulation algorithm requires bounded non-free perturbation rank $s=\mathrm{poly}(k)$ and exact-phase free-group overlaps; generic local gates have rank $\Theta(2^k)$ and remain outside these regimes.
- **Informal AI-assisted preprint:** Proofs, exposition, and executable checks were developed with AI assistance; this package is **not** Lean-formalized (see [`lean-certification-plan.md`](lean-certification-plan.md)) and has **not** undergone external human peer review.

## Reproducibility

Requires Python 3.10+ (standard library only, zero external packages; machine-dependent runtime ~7 seconds):

```bash
python -B -W error verify.py
```

To rebuild `manuscript.pdf` deterministically with Tectonic 0.17.0:

```bash
SOURCE_DATE_EPOCH=1796688000 tectonic manuscript.tex
```

## License

Released under [CC BY 4.0](LICENSE).
