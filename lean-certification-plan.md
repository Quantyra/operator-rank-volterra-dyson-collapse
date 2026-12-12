# Prospective Full-Manuscript Lean 4 Certification Plan (`P027` / `S039`)

This document defines the prospective formalization target for *Exact-Phase Volterra–Dyson Collapse Across Clifford, Passive $U(k)$, and Chart-Safe $\mathrm{Spin}(2k)$ Fermionic Systems, with Common-Disk Conformal Barriers and Gaussian Parity-Cycle Pfaffian Elimination*. **Formal coverage is currently zero.** Nothing in this repository is Lean-verified; this plan is a C1-first scope specification for PaperMill story `S039`.

## 1. Theorem-to-Target Map

1. **Theorem 1 (Exact-phase `CH`-form Volterra–Dyson and Gram compression):**
   - Formalize the discrete Duhamel telescoping identity for arbitrary interleaved Clifford + rank-$|S_r|$ projections and exact-phase `CH`-form gate updates (Bravyi et al. 2019).
   - Formalize the invariant-subspace identity $H^m|\psi_{\mathrm{in}}\rangle = \sum_a (M^{m-1}\operatorname{diag}(\lambda)u_{\mathrm{in}})_a|\sigma_a\rangle$, the block-exponential $\phi_1(A)$ identity, the exact zero-residual HHL inverse $(H+\mu I)^{-1}|\psi_{\mathrm{in}}\rangle$, and explicit conditioning/precision bit-complexity bounds.
2. **Theorem 2 (Passive $U(k)$ Slater-determinant Volterra–Dyson and Schr\"odinger residual):**
   - Formalize Cauchy–Binet Slater overlaps $\langle\phi(F_b)|\Gamma(U)|\phi(F_a)\rangle = \det(F_b^\dagger U F_a)$ and the continuous Duhamel–Volterra integral equation of the second kind.
   - Formalize the exact Schr\"odinger residual error bound $\|\psi(T)-\widetilde{\psi}(T)\|_2 \le \|\psi(0)-\widetilde{\psi}(0)\|_2 + \int_0^T \|(i\partial_t - H)\widetilde{\psi}(t)\|_2\,dt$ and the $T=32$ norm-preserving phase-error falsifier.
3. **Theorem 3 (Adaptive chart-safe $\mathrm{Spin}(2k)$ propagation):**
   - Formalize the two-mode $U(\pi/2)=0$ Thouless singularity counterexample.
   - Formalize Robledo's Pfaffian overlap law (2009), double-cover sign invariance under chart shifts $G \leftarrow R G$, and conditioning invariants guaranteeing nonsingular Thouless inversions throughout intermediate steps.
4. **Theorem 4 (Conformal, Schur, nonflat-block, and cubic-slice barriers):**
   - Formalize the common-disk bound $|S_\alpha(z)| \le |1 - \frac{2}{3}\alpha| + \frac{2}{3}|\alpha|$ on $D=\{|z-1/3|\le 2/3\}$ and pin the two-constants harmonic-measure import (Ransford 1995).
   - Formalize path-Laplacian Schur-complement conductance $1/d$, the $6$-qubit $B_6$ compatible-pair count ($M_2 = 3263/8$), and the alternating-bilinear rank inequality $\operatorname{rank} A + \operatorname{rank}(A+B) \ge \operatorname{rank} B + 2\operatorname{rank}(A|_{\ker B})$ underwriting `Alg CubeZero-3a`'s expected $\mathrm{poly}(d)2^{3a}$ runtime and exactness (Lampert 2024).
5. **Theorem 5 (Gaussian parity-cycle replacement and Pfaffian elimination):**
   - Formalize the matchgate split $G_\pm = D \pm C$ ($\det = i$), the cycle-space variance identity $\operatorname{Var}(X) = \sum_{F \in \ker\partial \setminus \{\emptyset\}}|A_F|^2$, the $3^b$ falsifier, the $\mathrm{SL}(4,\mathbb{C})$ rank-$\le 3$ four-leg-to-pair elimination identity $\operatorname{Pf}(K_{I \cup Q}) = \lambda \operatorname{Pf}(K'_{I \cup \{3,4\}})$, the single-Pfaffian optional-pair contraction $\operatorname{Pf}(E + D_w K D_w^\top)$, and the $4$-mode $3$-$\mathrm{CZ}$ rank-$4/4$ falsifier ($\det = 6144 + 1792i$).

## 2. First Falsifier & Stop Conditions

- First falsifier: any global-phase or branch-cut sign flip in `CH`-form or $\mathrm{Spin}(2k)$ chart transitions, any invalid continuous-time defect estimate, any unaccounted conditioning cost in Gram inversion, any error in the alternating-form rank inequality of `Alg CubeZero-3a`, or any Pfaffian sign error in Theorem 5.
- Allowed axioms: standard Lean 4 / Mathlib axioms (`propext`, `Classical.choice`, `Quot.sound`) only; zero `sorry`/`admit`.
- Execution status: QUEUED (C1 first, unranked in PaperMill); no compiler job is dispatched from manuscript preparation.
