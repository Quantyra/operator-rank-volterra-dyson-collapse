# Prospective Full-Manuscript Lean 4 Certification Plan (`P027` / `S039`)

This document defines the prospective formalization target for *Exact-Phase Volterra–Dyson Collapse Across Clifford, Passive $U(k)$, and Singularity-Free $\mathrm{Spin}(2k)$ Fermionic Systems, with Common-Disk Conformal Barriers and Gaussian Parity-Cycle Pfaffian Elimination*. **Formal coverage is currently zero.** Nothing in this repository is Lean-verified; this plan is a C1-first scope specification for PaperMill story `S039`.

## 1. Theorem-to-Target Map

1. **Theorem 1 (Exact-phase `CH`-form Volterra–Dyson and Gram compression):**
   - Formalize the discrete Duhamel telescoping identity for arbitrary interleaved Clifford + bounded-rank phase gates $G_r=I+(e^{i\theta_r}-1)P_r$, exact-phase `CH`-form gate updates (Bravyi et al. 2019), coefficient-field arithmetic over $\mathbb{K}=\mathbb{Q}(\zeta_8,\{e^{i\theta_r}\})$, and the corrected operation bound $O((M+1)(c_C k + h_C k^2 + (M+1)k^2))$.
   - Formalize Sylvester's spectral inclusion $\operatorname{spec}(M_H)\subseteq \operatorname{spec}(H)\cup\{0\}$, the intertwining functional-calculus identity $f(H)\ket{\psi_{\mathrm{in}}}=f(0)\ket{\psi_{\mathrm{in}}}+S g(M_H)Du_{\mathrm{in}}$ (for possibly singular $G$ and nonnormal $M_H$), the entire block-exponential identity for $\phi_1(A)$, and the Sherman–Morrison–Woodbury shifted linear inverse identity.
2. **Theorem 2 (Passive $U(k)$ Slater-determinant Volterra–Dyson and Schr\"odinger residual):**
   - Formalize Cauchy–Binet Slater overlaps $\langle\phi(F_b)|\Gamma(U)|\phi(F_a)\rangle = \det(F_b^\dagger U F_a)$ and the continuous Duhamel–Volterra integral equation of the second kind.
   - Formalize the exact Schr\"odinger residual inequality for continuous piecewise-$C^1$ trajectories, separate the exact $4$-point Gauss–Legendre degree-$6$ Cauchy–Schwarz identity from floating-point rounding certification, parameterize nodal evaluation cost by the actual nodal Slater count $R_m$, and formalize the $T=32$ aliasing witness ($n_R=1$ vs. $|v_R|^2\approx 2.4803$).
3. **Theorem 3 (Singularity-free Majorana–Schur single-Pfaffian $\mathrm{Spin}(2k)$ propagation):**
   - Formalize the two-mode $U(\pi/2)=0$ Thouless singularity counterexample and the $k$-dependent operator-norm phase bound $|\Delta t|\|H_{\mathrm{BdG}}\|_{\mathrm{op}} \le \frac{\sqrt{2k}}{4}\|\mathcal{H}\|_F|\Delta t| < \pi/2$ ($k=64$, $A=I_k$ witness).
   - Formalize the real skew-symmetric Schur factorization $O K_{\mathrm{Maj}} O^\top = \bigoplus \bigl(\begin{smallmatrix}0&\lambda_j\\-\lambda_j&0\end{smallmatrix}\bigr)$, the finite Majorana product expansion $\hat{W}=\prod_j(\cos\frac{\theta_j}{2}+\sin\frac{\theta_j}{2}\tilde{\gamma}_{2j}\tilde{\gamma}_{2j+1})$, Wick's theorem on the Fock vacuum, and the single $2mk\times 2mk$ optional-pair Pfaffian identity~\eqref{eq:spin2k-single-pf}.
4. **Theorem 4 (Conformal, Schur, exact $B_6$, and cubic-slice barriers):**
   - Formalize the common-disk bound $|S_\alpha(z)| \le |1-\frac{2}{3}\alpha|+\frac{2}{3}|\alpha|$, the corrected harmonic-measure complement $\omega_{\mathrm{outer}}=\frac{4}{\pi}\arctan\sqrt{s_0}$, $\omega_{\mathrm{slit}}=1-\omega_{\mathrm{outer}}$ via the conformal map chain $v\mapsto w\mapsto\sqrt{w}$ (pinning Ransford 1995), and the strict inequality $\frac{2\lambda}{1+\lambda} < \frac{5\lambda}{2+3\lambda} < \frac{5}{2}\lambda$.
   - Formalize Dirichlet-energy path elimination ($1/d$) and $\kappa_2(L_D)=4D+O(1)$, the self-contained $\mathbb{Z}[\zeta_8]$ construction of $B_6$ ($r_T=12$, zero cubic radical, $M_2=3263/8$) and tensor-product multiplicativity $M_2(B_6^{\otimes t})=(3263/8)^t$, and the alternating-bilinear rank inequality and expected $\mathrm{poly}(d)2^{3a}$ runtime of `Alg CubeZero-3a` (Lampert 2024).
5. **Theorem 5 (Gaussian parity-cycle replacement and Pfaffian elimination):**
   - Formalize the nonunitary matchgate split $G_\pm=D\pm C$ ($\det(G_\pm|_e)=\det(G_\pm|_o)=i$, $\det G_\pm=-1$) under Gaussian boundary-state and Gaussian single-wire hypotheses, the cycle-space variance identity and $3^b$ second-moment falsifier, the dual cycle-space independence theorem showing inter-contact prefix functionals span $(\ker\partial)^*$, the $\mathrm{SL}(4,\mathbb{C})$ rank-$\le 3$ four-leg-to-pair Pfaffian elimination theorem separating the zero-pivot ($\lambda=0$) and nonzero-pivot branches, the single-Pfaffian optional-pair contraction, and the exact $\mathbb{Z}[i]$ $4$-mode $3$-$\mathrm{CZ}$ rank-$4/4$ falsifier ($4A_0=8-6i$, $\det=6144+1792i$).

## 2. First Falsifier & Stop Conditions

- First falsifier: any global-phase error in `CH`-form or Majorana–Schur Pfaffian sign conventions, any breakdown in the dual cycle-space basis construction or zero-pivot Pfaffian branch, any error in the conformal map chain, or any discrepancy in the exact $\mathbb{Z}[\zeta_8]$ $B_6$ or $\mathbb{Z}[i]$ rank-$4/4$ certificates.
- Allowed axioms: standard Lean 4 / Mathlib axioms (`propext`, `Classical.choice`, `Quot.sound`) only; zero `sorry`/`admit`.
- Execution status: QUEUED (C1 first, unranked in PaperMill); no compiler job is dispatched from manuscript preparation.
