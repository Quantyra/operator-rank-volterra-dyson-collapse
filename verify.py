r"""
Self-contained verification script for:
  "Exact-Phase Volterra-Dyson Collapse Across Clifford, Passive U(k), and
   Singularity-Free Spin(2k) Fermionic Systems, with Common-Disk Conformal
   Barriers and Gaussian Parity-Cycle Pfaffian Elimination"

Pure Python 3 standard library only (zero external packages).
Run with:
    python -B -W error verify.py

Checks performed (categorized by arithmetic exactness):

1. Exact integer, rational (Fraction), and Gaussian-integer (Z[i]) checks:
   - Theorem 4(3): Exact integer Walsh-Hadamard (Z[zeta_8]) construction of the 6-qubit
     4-layer nonflat block B_6 verifying causal rank r_T = 12, zero cubic radicals on all
     4 layers, exact compatible-pair distribution C = {1:1, 16:56, 64:4936, 256:83520},
     and exact rational second moment M_2 = 3263/8.
   - Theorem 4(4): Exact integer Las Vegas cubic-sum solver `Alg CubeZero-3a` (using XOR
     GF(2) vector arithmetic and mandatory subspace/basis-triple invariants) verified
     against exhaustive enumeration on xyz (exact 6), regression seed 259 (exact 36),
     and 25 dense random cubics.
   - Theorem 5(1,3): Exact Z[i] verification of the full-rank matchgate CZ split
     G_+- = D +- C (each 2x2 parity block has exact det = i, full 4x4 det = -1), exact
     Fraction second moments E[|X|^2] = 3^b (b=1,2,3) and Var(X) = 3^b - 1, and exact Z[i]
     24-term Leibniz determinant verification of the 4-mode 3-CZ rank-4/4 falsifier across
     all 4/4 wire choices: exact 4*A_ref = 8 - 6i and det(4*A_ref*K_{Q1,Q2}) = 6144 + 1792i.

2. Double-precision IEEE-754 numerical audits and regression tests:
   - Theorem 1: Non-trivial 6-qubit (64D) dense statevector cross-checks for `Alg Dyson-CkZ`
     (asserting nonzero perturbed amplitude strictly differing from the unperturbed Clifford
     amplitude), frustrated s=8 stabilizer-projector evolution e^{-iHt} (t=5.0) on a rank-6/8
     singular Gram matrix containing BOTH a literal duplicate stabilizer AND a non-duplicate
     linear-combination triple (V|0^6>, V X_0|0^6>, V H_0|0^6>), and shifted linear solve
     (H + 2.5 I)^{-1}; live 60-qubit (2^{60}) active-perturbation 20-layer echo (verifying
     nonzero forward support amplitudes and non-trivial phase dependence) and distinct-Clifford
     s=12 Gram evolution (t=100.0) & shifted-inverse residual.
   - Theorem 2: 6-mode (20D wedge-3 sector) discrete `Alg Dyson-FLO` and full 64D Jordan-Wigner
     continuous `Alg Volterra-FLO` audits; T=32 scalar example distinguishing separately
     extrapolated squared norm (1.0) from extrapolated-amplitude norm squared (2.4803) and
     amplitude error (2.4858); exact degree-6 4-point Gauss-Legendre Cauchy-Schwarz Hermite
     Schrodinger residual upper bound (and analytic scalar residual) at N=32 and N=1024;
     live 40-mode half-filling (C(40,20) = 1.38e11) active-perturbation 8-layer `Alg Dyson-FLO`
     echo (verifying every forward projector overlap >= 0.25 and |a_yes - a_broken| > 0.25).
   - Theorem 3: Reproduction of the 2-mode U(pi/2)=0 Thouless binary-squaring crash;
     exact-phase singularity-free Majorana-Schur single-Pfaffian propagator verified on:
       * k=2 pairing singularity (t=pi/2 -> 0, t=pi -> -1),
       * k=6 random full BdG evolution (t=2.3) AND 4-layer discrete `Alg Dyson-Spin(2k)`
         against full 64D literal Jordan-Wigner statevectors,
       * k=12 cross-half pairing regression B_{j,j+6}=1 (t=1.1, pi/2, pi),
       * k=64 A=I_k negative-real-part regression (t=1/16, alpha = exp(2i), Re < 0),
       * k=1 tiny-generator scale-invariance regression H = 1e-13 * I_1, t = 2e13 (alpha = exp(i)).
   - Theorem 4(1,2): Common-disk D={|z-1/3|<=2/3} affine bound across 50 complex shifts and
     closed-form harmonic-measure exponent comparisons; T=128 path-Laplacian condition-number
     table (closed-form original 26,764.98; Jacobi eigenvalues for 4-block Schur 455.3421,
     2-post-defect 6.78496, and reweighted (1,1) 6.85410).
   - Theorem 5(2): Rank-<=3 4-leg-to-pair Pfaffian elimination (128/128 even external subsets,
     plus zero-pivot and empty-external regression tests) and single-Pfaffian optional-pair
     contraction (m=5, 32 subsets, plus m=0 empty-set convention).
"""

import cmath
import math
import time
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations, product
from operator import xor
from random import Random


# =============================================================================
# LINEAR ALGEBRA & MATRIX FUNCTIONS (PURE PYTHON STDLIB)
# =============================================================================

def cmat_mul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def cmat_dagger(A):
    m, n = len(A), len(A[0])
    return [[A[i][j].conjugate() for i in range(m)] for j in range(n)]


def mat_vec(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]


def vec_dot(u, v):
    return sum(a.conjugate() * b for a, b in zip(u, v))


def vec_norm(v):
    return math.sqrt(sum(abs(x) ** 2 for x in v))


def mat_eye(n):
    return [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]


def mat_add(A, B, alpha=1.0, beta=1.0):
    n = len(A)
    return [[alpha * A[i][j] + beta * B[i][j] for j in range(n)] for i in range(n)]


def mat_frob(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def solve_linear_system(A, b):
    n = len(b)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        assert abs(M[piv][col]) > 1e-14
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        inv_pv = 1.0 / M[col][col]
        rc = M[col]
        for j in range(col, n + 1):
            rc[j] *= inv_pv
        for r in range(n):
            if r != col:
                f = M[r][col]
                if f != 0j:
                    rr = M[r]
                    for j in range(col, n + 1):
                        rr[j] -= f * rc[j]
    return [M[i][n] for i in range(n)]


def det_complex(A):
    n = len(A)
    if n == 0:
        return 1.0 + 0.0j
    M = [row[:] for row in A]
    sign = 1.0 + 0.0j
    det = 1.0 + 0.0j
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-15:
            return 0.0 + 0.0j
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            sign = -sign
        pv = M[col][col]
        det *= pv
        inv_pv = 1.0 / pv
        rc = M[col]
        for r in range(col + 1, n):
            f = M[r][col] * inv_pv
            if f != 0j:
                rr = M[r]
                for c in range(col + 1, n):
                    rr[c] -= f * rc[c]
    return sign * det


def mat_inv_complex(A):
    n = len(A)
    M = [A[i][:] + [1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        assert abs(M[piv][col]) > 1e-13, f"Singular matrix in Thouless inverse (piv={abs(M[piv][col])})"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        inv_pv = 1.0 / M[col][col]
        rc = M[col]
        for j in range(col, 2 * n):
            rc[j] *= inv_pv
        for r in range(n):
            if r != col:
                f = M[r][col]
                if f != 0j:
                    rr = M[r]
                    for j in range(col, 2 * n):
                        rr[j] -= f * rc[j]
    return [row[n:] for row in M]


def pfaffian_complex(A):
    n = len(A)
    assert n % 2 == 0
    if n == 0:
        return 1.0 + 0.0j
    M = [row[:] for row in A]
    pf = 1.0 + 0.0j
    for i in range(0, n, 2):
        piv = max(range(i + 1, n), key=lambda j: abs(M[i][j]))
        if abs(M[i][piv]) < 1e-15:
            return 0.0 + 0.0j
        if piv != i + 1:
            M[i + 1], M[piv] = M[piv], M[i + 1]
            for r in range(n):
                M[r][i + 1], M[r][piv] = M[r][piv], M[r][i + 1]
            pf = -pf
        pv = M[i][i + 1]
        pf *= pv
        if i + 2 < n:
            inv_pv = 1.0 / pv
            ri, ri1 = M[i], M[i + 1]
            for r in range(i + 2, n):
                mir, mi1r = ri[r] * inv_pv, ri1[r] * inv_pv
                rr = M[r]
                for c in range(r + 1, n):
                    val = rr[c] + (ri[c] * mi1r - ri1[c] * mir)
                    rr[c] = val
                    M[c][r] = -val
    return pf


def mat_exp(A):
    n = len(A)
    fn = mat_frob(A)
    s = max(0, int(math.ceil(math.log2(max(1.0, fn * 4.0)))))
    scale = 2.0 ** (-s)
    B = [[x * scale for x in row] for row in A]
    res = mat_eye(n)
    term = mat_eye(n)
    for k in range(1, 22):
        term = cmat_mul(term, B)
        inv_k = 1.0 / k
        term = [[x * inv_k for x in row] for row in term]
        res = mat_add(res, term)
        if mat_frob(term) < 1e-16:
            break
    for _ in range(s):
        res = cmat_mul(res, res)
    return res


def mat_phi1(A):
    n = len(A)
    big = [[0j] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            big[i][j] = A[i][j]
        big[i][n + i] = 1.0 + 0j
    eb = mat_exp(big)
    return [[eb[i][n + j] for j in range(n)] for i in range(n)]


# =============================================================================
# PART 1: EXACT-PHASE CH-FORM VOLTERRA-DYSON & GRAM COMPRESSION (THEOREM 1)
# =============================================================================

class CHState:
    def __init__(self, n, basis_x=0):
        self.n = n
        self.F = [1 << i for i in range(n)]
        self.G = [1 << i for i in range(n)]
        self.M = [0] * n
        self.gamma = [0] * n
        self.v = 0
        self.s = basis_x
        self.omega = 1.0 + 0.0j

    def apply_S(self, q):
        self.M[q] ^= self.G[q]
        self.gamma[q] = (self.gamma[q] - 1) & 3

    def apply_Sdg(self, q):
        self.M[q] ^= self.G[q]
        self.gamma[q] = (self.gamma[q] + 1) & 3

    def apply_Z(self, q):
        self.gamma[q] = (self.gamma[q] + 2) & 3

    def apply_CZ(self, q, r):
        self.M[q] ^= self.G[r]
        self.M[r] ^= self.G[q]

    def apply_CX(self, q, r):
        self.gamma[q] = (self.gamma[q] + self.gamma[r] + 2 * ((self.M[q] & self.F[r]).bit_count() & 1)) & 3
        self.F[q] ^= self.F[r]
        self.M[q] ^= self.M[r]
        self.G[r] ^= self.G[q]

    def _right_S(self, q):
        bit = 1 << q
        for p in range(self.n):
            if self.F[p] & bit:
                self.M[p] ^= bit
                self.gamma[p] = (self.gamma[p] - 1) & 3

    def _right_CZ(self, q, r):
        bq, br = 1 << q, 1 << r
        for p in range(self.n):
            fq = bool(self.F[p] & bq)
            fr = bool(self.F[p] & br)
            if fq: self.M[p] ^= br
            if fr: self.M[p] ^= bq
            if fq and fr: self.gamma[p] = (self.gamma[p] + 2) & 3

    def _right_CX(self, q, r):
        bq, br = 1 << q, 1 << r
        for p in range(self.n):
            if self.G[p] & br: self.G[p] ^= bq
            if self.F[p] & bq: self.F[p] ^= br
            if self.M[p] & br: self.M[p] ^= bq

    def _update_superposition(self, t, u, delta):
        full = (1 << self.n) - 1
        diff = t ^ u
        v0 = diff & (~self.v & full)
        v1 = diff & self.v
        if v0:
            q0 = (v0 & -v0).bit_length() - 1
            if (t >> q0) & 1:
                t, u = u, t
                self.omega *= (1j ** (delta & 3))
                delta = (-delta) & 3
            rem = v0 & ~(1 << q0)
            while rem:
                lsb = rem & -rem
                j = lsb.bit_length() - 1
                self._right_CX(q0, j)
                if (t >> q0) & 1: t ^= lsb
                if (u >> q0) & 1: u ^= lsb
                rem ^= lsb
        if v1:
            q1 = (v1 & -v1).bit_length() - 1
            if not v0 and ((t >> q1) & 1):
                t, u = u, t
                self.omega *= (1j ** (delta & 3))
                delta = (-delta) & 3
            rem = v1 & ~(1 << q1)
            while rem:
                lsb = rem & -rem
                j = lsb.bit_length() - 1
                self._right_CX(j, q1)
                if (t >> q1) & 1: t ^= lsb
                if (u >> q1) & 1: u ^= lsb
                rem ^= lsb
        if v0 and v1:
            self._right_CZ(q0, q1)
            u ^= (1 << q1)
        diff = t ^ u
        q = diff.bit_length() - 1
        if (t >> q) & 1:
            t, u = u, t
            self.omega *= (1j ** (delta & 3))
            delta = (-delta) & 3
        delta &= 3
        self.s = t
        if not ((self.v >> q) & 1):
            self.v |= (1 << q)
            if delta == 1:
                self._right_S(q)
            elif delta == 2:
                self.s |= (1 << q)
            elif delta == 3:
                self._right_S(q); self.s |= (1 << q)
        else:
            if delta == 0:
                self.v &= ~(1 << q)
            elif delta == 2:
                self.v &= ~(1 << q); self.s |= (1 << q)
            elif delta == 1:
                self.omega *= cmath.exp(1j * math.pi / 4.0)
                self._right_S(q); self.s |= (1 << q)
            elif delta == 3:
                self.omega *= cmath.exp(-1j * math.pi / 4.0)
                self._right_S(q)

    def apply_H(self, q):
        full = (1 << self.n) - 1
        nv = (~self.v) & full

        def apply_pauli(a, b):
            A = (a & nv) | (b & self.v)
            B = (b & nv) | (a & self.v)
            sb = ((a & b & self.v).bit_count() ^ (B & self.s).bit_count()) & 1
            return (2 if sb else 0), (self.s ^ A)

        ph_x, t = apply_pauli(self.F[q], self.M[q])
        ph_x = (ph_x + self.gamma[q]) & 3
        ph_z, u = apply_pauli(0, self.G[q])
        if t == u:
            self.omega *= (1j ** ph_x + 1j ** ph_z) / math.sqrt(2.0)
            self.s = t
        else:
            self.omega *= (1j ** ph_x)
            self._update_superposition(t, u, (ph_z - ph_x) & 3)

    def apply_X(self, q):
        self.apply_H(q); self.apply_Z(q); self.apply_H(q)

    def apply_clifford_block(self, gates):
        for g in gates:
            k = g[0]
            if k == "H": self.apply_H(g[1])
            elif k == "S": self.apply_S(g[1])
            elif k == "Sdg": self.apply_Sdg(g[1])
            elif k == "Z": self.apply_Z(g[1])
            elif k == "X": self.apply_X(g[1])
            elif k == "CZ": self.apply_CZ(g[1], g[2])
            elif k == "CX": self.apply_CX(g[1], g[2])
            else: raise ValueError(k)

    def amplitude(self, x_mask):
        ph = a = b = 0
        tmp = x_mask
        while tmp:
            lsb = tmp & -tmp
            p = lsb.bit_length() - 1
            ph = (ph + self.gamma[p] + 2 * ((b & self.F[p]).bit_count() & 1)) & 3
            a ^= self.F[p]; b ^= self.M[p]
            tmp ^= lsb
        full = (1 << self.n) - 1
        nv = (~self.v) & full
        if (a & nv) != (self.s & nv):
            return 0.0 + 0.0j
        sign = ((a & b).bit_count() ^ (a & self.s & self.v).bit_count()) & 1
        return self.omega * (1j ** ph) * (-1.0 if sign else 1.0) * (2.0 ** (-0.5 * self.v.bit_count()))


def invert_clifford_block(gates):
    inv = []
    for g in reversed(gates):
        if g[0] == "S": inv.append(("Sdg", g[1]))
        elif g[0] == "Sdg": inv.append(("S", g[1]))
        else: inv.append(g)
    return inv


def random_clif_block(n, ng, rng):
    out = []
    for _ in range(ng):
        r = rng.randrange(5)
        q = rng.randrange(n)
        if r == 0: out.append(("H", q))
        elif r == 1: out.append(("S", q))
        elif r == 2: out.append(("X", q))
        elif r == 3: out.append(("CZ", q, (q + 1 + rng.randrange(n - 1)) % n))
        else: out.append(("CX", q, (q + 1 + rng.randrange(n - 1)) % n))
    return out


def stab_inner_product(n, clif_a, clif_b):
    st = CHState(n, 0)
    st.apply_clifford_block(clif_b)
    st.apply_clifford_block(invert_clifford_block(clif_a))
    return st.amplitude(0)


def dense_apply_clif(n, sv, gates):
    dim = 1 << n
    inv_s2 = 1.0 / math.sqrt(2.0)
    for g in gates:
        k = g[0]
        if k == "H":
            bit = 1 << g[1]
            for x in range(dim):
                if not (x & bit):
                    a, b = sv[x], sv[x | bit]
                    sv[x] = (a + b) * inv_s2; sv[x | bit] = (a - b) * inv_s2
        elif k == "S":
            bit = 1 << g[1]
            for x in range(dim):
                if x & bit: sv[x] *= 1j
        elif k == "Sdg":
            bit = 1 << g[1]
            for x in range(dim):
                if x & bit: sv[x] *= -1j
        elif k == "Z":
            bit = 1 << g[1]
            for x in range(dim):
                if x & bit: sv[x] = -sv[x]
        elif k == "X":
            bit = 1 << g[1]
            for x in range(dim):
                if not (x & bit): sv[x], sv[x | bit] = sv[x | bit], sv[x]
        elif k == "CZ":
            mask = (1 << g[1]) | (1 << g[2])
            for x in range(dim):
                if (x & mask) == mask: sv[x] = -sv[x]
        elif k == "CX":
            bq, br = 1 << g[1], 1 << g[2]
            for x in range(dim):
                if (x & bq) and not (x & br): sv[x], sv[x | br] = sv[x | br], sv[x]


def alg_dyson_ckz_exact_p(n, clif_blocks, proj_gates, x_in, x_out):
    """Double-precision CH-form implementation of Theorem 1(1) (no small-amplitude pruning cutoff)."""
    R = len(proj_gates)
    st0 = CHState(n, x_in)
    base_v = []
    for r in range(R):
        st0.apply_clifford_block(clif_blocks[r])
        S_r, _ = proj_gates[r]
        base_v.append([st0.amplitude(w) for w in S_r])
    st0.apply_clifford_block(clif_blocks[R])
    amp_out = st0.amplitude(x_out)
    v_sol = [row[:] for row in base_v]
    for j in range(R):
        S_j, theta_j = proj_gates[j]
        delta_j = cmath.exp(1j * theta_j) - 1.0
        for idx_u, u in enumerate(S_j):
            coeff = delta_j * v_sol[j][idx_u]
            if coeff == 0j:
                continue
            stu = CHState(n, u)
            for r in range(j + 1, R):
                stu.apply_clifford_block(clif_blocks[r])
                S_r, _ = proj_gates[r]
                for idx_w, w in enumerate(S_r):
                    v_sol[r][idx_w] += coeff * stu.amplitude(w)
            stu.apply_clifford_block(clif_blocks[R])
            amp_out += coeff * stu.amplitude(x_out)
    return amp_out, base_v


# =============================================================================
# PART 2: PASSIVE U(k) FLO VOLTERRA-DYSON & HERMITE RESIDUAL (THEOREM 2)
# =============================================================================

def random_unitary_givens(k, num_rot, rng):
    U = [[0j] * k for _ in range(k)]
    for i in range(k):
        U[i][i] = cmath.exp(1j * rng.uniform(0.0, 2.0 * math.pi))
    for _ in range(num_rot):
        i = rng.randrange(k)
        j = (i + 1 + rng.randrange(k - 1)) % k
        th = rng.uniform(0.1, math.pi / 2.0 - 0.1)
        ph = rng.uniform(0.0, 2.0 * math.pi)
        c, s = math.cos(th), math.sin(th)
        ep = cmath.exp(1j * ph); em = ep.conjugate()
        ri, rj = U[i], U[j]
        for col in range(k):
            a, b = ri[col], rj[col]
            ri[col] = c * a + s * ep * b
            rj[col] = -s * em * a + c * b
    return U


def basis_frame(k, occ):
    p = len(occ)
    F = [[0j] * p for _ in range(k)]
    for col, m in enumerate(occ):
        F[m][col] = 1.0 + 0j
    return F


def slater_overlap(F_bra, V, F_ket):
    VF = cmat_mul(V, F_ket) if V is not None else F_ket
    return det_complex(cmat_mul(cmat_dagger(F_bra), VF))


def jw_c_dag_c(k, a, b):
    dim = 1 << k
    M = [[0j] * dim for _ in range(dim)]
    ba, bb = 1 << a, 1 << b
    ma, mb = ba - 1, bb - 1
    for w in range(dim):
        if not (w & bb):
            continue
        pb = (w & mb).bit_count()
        w1 = w ^ bb
        if w1 & ba:
            continue
        pa = (w1 & ma).bit_count()
        M[w1 ^ ba][w] = -1.0 + 0j if ((pb + pa) & 1) else 1.0 + 0j
    return M


def jw_dense_slater(k, F):
    p = len(F[0])
    dim = 1 << k
    sv = [0j] * dim
    for w in range(dim):
        if w.bit_count() == p:
            rows = [i for i in range(k) if (w >> i) & 1]
            sv[w] = det_complex([F[r] for r in rows])
    return sv


def alg_dyson_flo(V_blocks, refl_layers, F_in, F_out):
    R = len(refl_layers)
    k = len(V_blocks[0])
    U_cum = [mat_eye(k)]
    for V in V_blocks:
        U_cum.append(cmat_mul(V, U_cum[-1]))
    U_dag = [cmat_dagger(U) for U in U_cum]
    rot = [[cmat_mul(U_dag[r], F) for F in refl_layers[r - 1][1]] for r in range(1, R + 1)]
    F_out_rot = cmat_mul(U_dag[R + 1], F_out)
    v_vals = []
    for r in range(1, R + 1):
        vr = []
        for Fw in rot[r - 1]:
            acc = slater_overlap(Fw, None, F_in)
            for j in range(1, r):
                fac = cmath.exp(1j * refl_layers[j - 1][0]) - 1.0
                for u_i, Fu in enumerate(rot[j - 1]):
                    acc += fac * slater_overlap(Fw, None, Fu) * v_vals[j - 1][u_i]
            vr.append(acc)
        v_vals.append(vr)
    amp = slater_overlap(F_out_rot, None, F_in)
    for j in range(1, R + 1):
        fac = cmath.exp(1j * refl_layers[j - 1][0]) - 1.0
        for u_i, Fu in enumerate(rot[j - 1]):
            amp += fac * slater_overlap(F_out_rot, None, Fu) * v_vals[j - 1][u_i]
    return amp


def solve_volterra_trap(dt, N_t, lambdas, f_grid, K_grid):
    s = len(lambdas)
    K0 = K_grid[0]
    A_lhs = [[(1.0 + 0j if a == b else 0j) + 0.5j * dt * K0[a][b] * lambdas[b] for b in range(s)] for a in range(s)]
    v = [None] * (N_t + 1)
    v[0] = f_grid[0][:]
    for m in range(1, N_t + 1):
        rhs = f_grid[m][:]
        Km = K_grid[m]
        for a in range(s):
            rhs[a] -= 0.5j * dt * sum(Km[a][b] * lambdas[b] * v[0][b] for b in range(s))
        for j in range(1, m):
            Kl = K_grid[m - j]
            for a in range(s):
                rhs[a] -= 1.0j * dt * sum(Kl[a][b] * lambdas[b] * v[j][b] for b in range(s))
        v[m] = solve_linear_system(A_lhs, rhs)
    return v


# =============================================================================
# PART 3: SINGULARITY-FREE SPIN(2k) MAJORANA-SCHUR PFAFFIAN ENGINE (THEOREM 3)
# =============================================================================

def build_bdg_matrix(A, B):
    k = len(A)
    H = [[0j] * (2 * k) for _ in range(2 * k)]
    for i in range(k):
        for j in range(k):
            H[i][j] = A[i][j]
            H[i][k + j] = B[i][j]
            H[k + i][j] = B[j][i].conjugate()
            H[k + i][k + j] = -A[j][i]
    return H


def bdg_to_thouless(W, alpha):
    k = len(W) // 2
    U_dag = [[W[j][i].conjugate() for j in range(k)] for i in range(k)]
    V_dag = [[W[k + j][i].conjugate() for j in range(k)] for i in range(k)]
    Z = cmat_mul(mat_inv_complex(U_dag), V_dag)
    return alpha, [[-x for x in row] for row in Z]


def robledo_overlap(alpha_a, Z_a, alpha_b, Z_b):
    k = len(Z_a)
    M = [[0j] * (2 * k) for _ in range(2 * k)]
    for i in range(k):
        M[i][k + i] = -1.0 + 0j
        M[k + i][i] = 1.0 + 0j
        for j in range(k):
            M[i][j] = Z_b[i][j]
            M[k + i][k + j] = Z_a[j][i].conjugate()
    sgn = -1.0 if ((k * (k + 1) // 2) & 1) else 1.0
    return alpha_a.conjugate() * alpha_b * sgn * pfaffian_complex(M)


def bdg_compose_spin2k_naive(W2, a2, W1, a1):
    W12 = cmat_mul(W2, W1)
    ab, Zb = bdg_to_thouless(cmat_dagger(W2), a2.conjugate())
    ak, Zk = bdg_to_thouless(W1, a1)
    return W12, robledo_overlap(ab, Zb, ak, Zk)


def spin2k_naive_squaring(H_cal, t):
    """Fixed-vacuum Thouless binary squaring (reproduces Theorem 3(1) U(pi/2)=0 crash)."""
    k = len(H_cal) // 2
    fn = mat_frob(H_cal)
    m_sq = max(2, int(math.ceil(math.log2(max(1.0, 4.0 * fn * abs(t))))))
    dt = t / float(1 << m_sq)
    W_cur = mat_exp([[-1j * dt * x for x in row] for row in H_cal])
    a_cur = cmath.sqrt(det_complex([W_cur[i][:k] for i in range(k)]).conjugate())
    if a_cur.real < 0.0:
        a_cur = -a_cur
    for _ in range(m_sq):
        W_cur, a_cur = bdg_compose_spin2k_naive(W_cur, a_cur, W_cur, a_cur)
    return W_cur, a_cur


def nambu_to_majorana_skew(H_cal):
    """
    Converts Hermitian Nambu matrix H_cal into real skew-symmetric Majorana generator K_real
    such that H_BdG = (i/4) gamma^T K_real gamma with gamma_{2j}=c_j+c_j^dag, gamma_{2j+1}=-i(c_j-c_j^dag).
    """
    k = len(H_cal) // 2
    n = 2 * k
    Um = [[0j] * n for _ in range(n)]
    for j in range(k):
        Um[j][2 * j] = 0.5; Um[j][2 * j + 1] = 0.5j
        Um[k + j][2 * j] = 0.5; Um[k + j][2 * j + 1] = -0.5j
    Um_dag = cmat_dagger(Um)
    M = cmat_mul(cmat_mul(Um_dag, H_cal), Um)
    scale_m = max((abs(M[r][c]) for r in range(n) for c in range(n)), default=0.0)
    tol_m = 1e-11 * max(1.0, scale_m)
    K_real = [[(-2j * M[r][c]).real for c in range(n)] for r in range(n)]
    for r in range(n):
        for c in range(n):
            assert abs((-2j * M[r][c]).imag) <= tol_m
            assert abs(K_real[r][c] + K_real[c][r]) <= tol_m
    return K_real


def real_skew_schur(K):
    """
    Scale-normalized real orthogonal block-diagonalization of a 2k x 2k real skew-symmetric matrix K:
    returns (O, lams) with O orthogonal and O K O^T = block_diag([[0, lam_j], [-lam_j, 0]]), lam_j >= 0.
    Normalizing K by max|K_ij| prevents premature zero-frequency truncation for tiny or huge generators
    (e.g., H = 1e-13 * I evolved to t = 2e13).
    """
    n = len(K)
    scale = max((abs(K[i][j]) for i in range(n) for j in range(n)), default=0.0)
    if scale == 0.0:
        return [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)], [0.0] * (n // 2)
    Kn = [[x / scale for x in row] for row in K]
    S = [[sum(Kn[r][i] * Kn[r][j] for r in range(n)) for j in range(n)] for i in range(n)]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    A = [row[:] for row in S]
    for _ in range(30 * n * n):
        p, q, mx = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx, p, q = abs(A[i][j]), i, j
        if mx < 1e-14:
            break
        th = 0.5 * math.atan2(2.0 * A[p][q], A[q][q] - A[p][p])
        c, s = math.cos(th), math.sin(th)
        for i in range(n):
            if i != p and i != q:
                ap, aq = A[i][p], A[i][q]
                A[i][p] = A[p][i] = c * ap - s * aq
                A[i][q] = A[q][i] = s * ap + c * aq
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = c * c * app - 2 * s * c * apq + s * s * aqq
        A[q][q] = s * s * app + 2 * s * c * apq + c * c * aqq
        A[p][q] = A[q][p] = 0.0
        for i in range(n):
            vp, vq = V[i][p], V[i][q]
            V[i][p] = c * vp - s * vq
            V[i][q] = s * vp + c * vq

    order = sorted(range(n), key=lambda i: A[i][i], reverse=True)
    basis = []
    lams = []

    def orth(u):
        r = u[:]
        for b in basis:
            dot = sum(x * y for x, y in zip(b, r))
            r = [x - dot * y for x, y in zip(r, b)]
        return r

    for idx in order:
        if len(basis) == n:
            break
        v = orth([V[r][idx] for r in range(n)])
        nv = math.sqrt(sum(x * x for x in v))
        if nv < 1e-7:
            continue
        v = [x / nv for x in v]
        Kv = [sum(Kn[r][c] * v[c] for c in range(n)) for r in range(n)]
        lam = math.sqrt(sum(x * x for x in Kv))
        if lam > 1e-14:
            w = orth([-x / lam for x in Kv])
            nw = math.sqrt(sum(x * x for x in w))
            if nw > 1e-12:
                w = [x / nw for x in w]
                basis.append(v); basis.append(w)
                lams.append(lam * scale)
            else:
                basis.append(v)
        else:
            basis.append(v)
    while len(lams) < n // 2:
        lams.append(0.0)
    assert len(basis) == n and len(lams) == n // 2
    return basis, lams


def spin2k_factor_from_bdg(H_cal, t):
    """Canonical Majorana-Schur factor (O, thetas) representing exp(-i H_BdG t) with theta_j = lam_j * t."""
    K_real = nambu_to_majorana_skew(H_cal)
    O, lams = real_skew_schur(K_real)
    return O, [lam * t for lam in lams]


def spin2k_product_vacuum_amp(factors):
    """
    Singularity-free exact-phase evaluation of <0^k| W^(1) ... W^(m) |0^k> for ANY sequence of
    Spin(2k) factors W^(r) = exp(-i H_r t_r) given as (O_r, thetas_r) (ordered left-to-right:
    factors[0] is leftmost W^(1), factors[-1] is rightmost W^(m)).
    Uses a single (2mk) x (2mk) optional-pair Pfaffian with ZERO Thouless inversions and ZERO
    branch-cut ambiguity (works identically through all zeros of det U(t) and for all k >= 1).
    """
    m = len(factors)
    if m == 0:
        return 1.0 + 0.0j
    n = len(factors[0][0])
    k = n // 2
    N = m * n
    # Build 2mk x 2mk upper-triangular vacuum Wick matrix K_wick:
    #   Diagonal block r: <0| tilde_g^(r)_a tilde_g^(r)_b |0> = i (O_r J_0 O_r^T)_{a,b} (a != b)
    #   Upper off-diagonal block r < q: <0| tilde_g^(r)_a tilde_g^(q)_b |0> = (O_r (I + i J_0) O_q^T)_{a,b}
    Kw = [[0j] * N for _ in range(N)]
    for r in range(m):
        Or = factors[r][0]
        off_r = r * n
        for a in range(n):
            for b in range(a + 1, n):
                val = 1j * sum(Or[a][2 * p] * Or[b][2 * p + 1] - Or[a][2 * p + 1] * Or[b][2 * p] for p in range(k))
                Kw[off_r + a][off_r + b] = val
                Kw[off_r + b][off_r + a] = -val
        for q in range(r + 1, m):
            Oq = factors[q][0]
            off_q = q * n
            for a in range(n):
                for b in range(n):
                    re_part = sum(Or[a][c] * Oq[b][c] for c in range(n))
                    im_part = sum(Or[a][2 * p] * Oq[b][2 * p + 1] - Or[a][2 * p + 1] * Oq[b][2 * p] for p in range(k))
                    val = complex(re_part, im_part)
                    Kw[off_r + a][off_q + b] = val
                    Kw[off_q + b][off_r + a] = -val

    # Assemble M = block_diag([[0, c_j],[-c_j, 0]]) + D_s Kw D_s^T
    cs = []
    ss = []
    for _, thetas in factors:
        for th in thetas:
            cs.append(math.cos(0.5 * th))
            ss.append(math.sin(0.5 * th))
    M = [[0j] * N for _ in range(N)]
    for i in range(N):
        wi = ss[i // 2] if (i % 2 == 0) else 1.0
        for j in range(N):
            wj = ss[j // 2] if (j % 2 == 0) else 1.0
            M[i][j] = wi * wj * Kw[i][j]
    for idx in range(m * k):
        M[2 * idx][2 * idx + 1] += cs[idx]
        M[2 * idx + 1][2 * idx] -= cs[idx]
    return pfaffian_complex(M)


def spin2k_exact_vacuum_amp(H_cal, t):
    """Exact-phase singularity-free <0^k|exp(-i H_BdG t)|0^k> via one 2k x 2k Majorana-Schur Pfaffian."""
    return spin2k_product_vacuum_amp([spin2k_factor_from_bdg(H_cal, t)])


def alg_dyson_spin2k_vacuum_proj(bdg_layers, proj_thetas):
    """
    Exact-phase discrete `Alg Dyson-Spin(2k)` interleaving R+1 BdG propagators W_0..W_R
    with R rank-1 vacuum phase gates G_r = I + (e^{i theta_r} - 1)|0^k><0^k|.
    Every transition amplitude <0^k| W_{b} ... W_{a} |0^k> is computed via the singularity-free
    Majorana-Schur multi-factor Pfaffian (zero Thouless inversions).
    """
    R = len(proj_thetas)
    factors = [spin2k_factor_from_bdg(H_cal, t) for H_cal, t in bdg_layers]
    # Segment product factors[b] ... factors[a] (note factors[r] is applied at step r, so left-to-right is reversed!)
    def seg_amp(a, b):
        # <0^k| W_b ... W_a |0^k>
        seq = [factors[idx] for idx in range(b, a - 1, -1)]
        return spin2k_product_vacuum_amp(seq)

    v = [0j] * R
    for r in range(R):
        acc = seg_amp(0, r)
        for j in range(r):
            acc += (cmath.exp(1j * proj_thetas[j]) - 1.0) * seg_amp(j + 1, r) * v[j]
        v[r] = acc
    out = seg_amp(0, R)
    for j in range(R):
        out += (cmath.exp(1j * proj_thetas[j]) - 1.0) * seg_amp(j + 1, R) * v[j]
    return out


def jw_bdg_H(k, A, B):
    dim = 1 << k
    H = [[0j] * dim for _ in range(dim)]
    trA = sum(A[i][i] for i in range(k))
    for i in range(dim):
        H[i][i] -= 0.5 * trA
    for a in range(k):
        for b in range(k):
            if abs(A[a][b]) > 1e-15:
                C = jw_c_dag_c(k, a, b)
                hab = A[a][b]
                for i in range(dim):
                    for j in range(dim):
                        if C[i][j] != 0j: H[i][j] += hab * C[i][j]
            if a != b and abs(B[a][b]) > 1e-15:
                ba, bb = 1 << a, 1 << b
                ma, mb = ba - 1, bb - 1
                hb = 0.5 * B[a][b]; hbc = hb.conjugate()
                for w in range(dim):
                    if (w & bb) or (w & ba): continue
                    pb = (w & mb).bit_count(); w1 = w | bb
                    pa = (w1 & ma).bit_count(); w2 = w1 | ba
                    s = -1.0 if ((pb + pa) & 1) else 1.0
                    H[w2][w] += hb * s; H[w][w2] += hbc * s
    return H


# =============================================================================
# PART 4: EXACT-INTEGER B_6, CONFORMAL DISK, SCHUR, & `Alg CubeZero-3a` (THM 4)
# =============================================================================

def gf2_rank(vecs):
    piv = {}
    for v in vecs:
        m = v
        while m:
            b = m.bit_length() - 1
            if b not in piv:
                piv[b] = m; break
            m ^= piv[b]
    return len(piv)


def f2_nullspace(rows, d):
    A = rows[:]
    piv_cols = []
    r = 0
    for c in range(d):
        piv = -1
        for i in range(r, len(A)):
            if (A[i] >> c) & 1:
                piv = i; break
        if piv == -1: continue
        A[r], A[piv] = A[piv], A[r]
        for i in range(len(A)):
            if i != r and ((A[i] >> c) & 1):
                A[i] ^= A[r]
        piv_cols.append((r, c))
        r += 1
    p_set = {c for _, c in piv_cols}
    basis = []
    for fc in range(d):
        if fc in p_set: continue
        v = 1 << fc
        for rr, pc in piv_cols:
            if (A[rr] >> fc) & 1:
                v |= 1 << pc
        basis.append(v)
    return basis


def eval_quad_real_f2(k, B_rows, l_mask):
    """Exact O(k^3) integer sum_{y in F_2^k} (-1)^{l.y + sum_{a<b} B[a][b] y_a y_b}."""
    d = [(l_mask >> j) & 1 for j in range(k)]
    adj = [B_rows[j] & ~(1 << j) for j in range(k)]
    active = (1 << k) - 1
    scale = 1
    c = 0
    while active:
        iso = -1
        tmp = active
        while tmp:
            lb = tmp & -tmp; j = lb.bit_length() - 1
            if (adj[j] & active) == 0:
                iso = j; break
            tmp ^= lb
        if iso != -1:
            active &= ~(1 << iso)
            if d[iso]:
                return 0
            scale *= 2
            continue
        u = (active & -active).bit_length() - 1
        nb_u = adj[u] & active
        v = (nb_u & -nb_u).bit_length() - 1
        nb_v = adj[v] & active
        pbit = d[u]
        rhs = nb_u & ~(1 << v)
        active &= ~((1 << u) | (1 << v))
        for node, nb in ((u, nb_u), (v, nb_v)):
            tmp = nb
            while tmp:
                lb = tmp & -tmp; j = lb.bit_length() - 1
                adj[j] &= ~(1 << node); tmp ^= lb
            adj[node] = 0
        scale *= 2
        alpha = nb_v & active
        if d[v]:
            c ^= pbit
            tmp = rhs
            while tmp:
                lb = tmp & -tmp; j = lb.bit_length() - 1
                d[j] ^= 1; tmp ^= lb
        if pbit:
            tmp = alpha
            while tmp:
                lb = tmp & -tmp; j = lb.bit_length() - 1
                d[j] ^= 1; tmp ^= lb
        tr = rhs
        while tr:
            lbr = tr & -tr; ri = lbr.bit_length() - 1
            ta = alpha
            while ta:
                lba = ta & -ta; ai = lba.bit_length() - 1
                if ri == ai: d[ai] ^= 1
                else: adj[ri] ^= lba; adj[ai] ^= lbr
                ta ^= lba
            tr ^= lbr
    return -scale if c else scale


def alg_cubezero_3a(d, triples, quad_pairs, lin_mask, rng, const_bit=0, n_candidates=4):
    """
    Self-contained exact integer Las Vegas cubic-sum solver (compare Adiprasito-Kazhdan-Ziegler
    2021; Lampert 2025): computes (-1)^const_bit * sum_{x in F_2^d} (-1)^{lin.x + quad(x) + cubic(x)}
    using GF(2) XOR arithmetic and mandatory subspace/basis-triple invariants.
    """
    def hessian(v):
        rows = [0] * d
        for i, j, l in triples:
            if (v >> l) & 1: rows[i] ^= 1 << j; rows[j] ^= 1 << i
            if (v >> j) & 1: rows[i] ^= 1 << l; rows[l] ^= 1 << i
            if (v >> i) & 1: rows[j] ^= 1 << l; rows[l] ^= 1 << j
        return rows

    def restrict_ker(x_vec, U):
        k = len(U)
        if k == 0: return []
        Mx = hessian(x_vec)
        A_rows = []
        for a in range(k):
            ua = U[a]
            mu = 0
            for ri in range(d):
                if (Mx[ri] & ua).bit_count() & 1: mu |= 1 << ri
            rm = 0
            for b in range(k):
                if (mu & U[b]).bit_count() & 1: rm |= 1 << b
            A_rows.append(rm)
        if all(r == 0 for r in A_rows): return U
        # CRITICAL: GF(2) linear combination uses XOR (not integer sum)!
        return [
            reduce(xor, (U[b] for b in range(k) if (co >> b) & 1), 0)
            for co in f2_nullspace(A_rows, k)
        ]

    def verify_zero_cubic(U):
        k = len(U)
        for a in range(k):
            for b in range(a + 1, k):
                for c in range(b + 1, k):
                    ba, bb, bc = U[a], U[b], U[c]
                    acc = 0
                    for i, j, l in triples:
                        acc ^= (((ba >> i) & (bb >> j) & (bc >> l)) ^ ((ba >> i) & (bc >> j) & (bb >> l)) ^
                                ((bb >> i) & (ba >> j) & (bc >> l)) ^ ((bb >> i) & (bc >> j) & (ba >> l)) ^
                                ((bc >> i) & (ba >> j) & (bb >> l)) ^ ((bc >> i) & (bb >> j) & (ba >> l))) & 1
                    if acc: return False
        return True

    best_U = None
    for _ in range(n_candidates):
        while True:
            v, u = rng.randrange(1 << d), rng.randrange(1 << d)
            Mv = hessian(v)
            if all((((Mv[r] & u).bit_count() & 1) == 0) for r in range(d)):
                break
        W = f2_nullspace(Mv, d)
        U = list(W)
        for x in W:
            U = restrict_ker(x, U)
            if len(U) <= 2: break
        # Mandatory subspace and cubic-vanishing invariants:
        assert all(0 <= vec < (1 << d) for vec in U)
        assert gf2_rank(U) == len(U)
        assert gf2_rank(W + U) == len(W)
        assert verify_zero_cubic(U)
        if best_U is None or len(U) > len(best_U):
            best_U = U

    piv_cols = set(); rref = []
    for v in best_U:
        cur = v
        for pc, rv in rref:
            if (cur >> pc) & 1: cur ^= rv
        if cur:
            pc = cur.bit_length() - 1; piv_cols.add(pc)
            rref = [(p, r ^ cur if (r >> pc) & 1 else r) for p, r in rref]
            rref.append((pc, cur))
    comp = [1 << c for c in range(d) if c not in piv_cols]
    k = len(best_U); codim = len(comp)

    def eval_P(x):
        s = (const_bit & 1) ^ ((x & lin_mask).bit_count() & 1)
        for i, j in quad_pairs: s ^= ((x >> i) & 1) & ((x >> j) & 1)
        for i, j, l in triples: s ^= ((x >> i) & 1) & ((x >> j) & 1) & ((x >> l) & 1)
        return s

    total = 0
    for zi in range(1 << codim):
        z = 0
        for bi in range(codim):
            if (zi >> bi) & 1: z ^= comp[bi]
        p0 = eval_P(z)
        Lz = [eval_P(z ^ best_U[a]) ^ p0 for a in range(k)]
        lm = sum((1 << a) for a in range(k) if Lz[a])
        Br = [0] * k
        for a in range(k):
            for b in range(a + 1, k):
                if eval_P(z ^ best_U[a] ^ best_U[b]) ^ Lz[a] ^ Lz[b] ^ p0:
                    Br[a] |= 1 << b; Br[b] |= 1 << a
        sc = eval_quad_real_f2(k, Br, lm)
        total += -sc if p0 else sc
    assert abs(total) <= (1 << d)
    return total, k


# =============================================================================
# PART 5: GAUSSIAN PARITY-CYCLE & PFAFFIAN ELIMINATION (THEOREM 5)
# =============================================================================

def rank_complex(A, tol=1e-10):
    m, n = len(A), len(A[0])
    if m == 0 or n == 0:
        return 0
    M = [row[:] for row in A]
    r = 0
    for c in range(n):
        if r >= m: break
        piv = max(range(r, m), key=lambda i: abs(M[i][c]))
        if abs(M[piv][c]) <= tol: continue
        M[r], M[piv] = M[piv], M[r]
        inv_pv = 1.0 / M[r][c]
        for i in range(r + 1, m):
            f = M[i][c] * inv_pv
            if abs(f) > 0:
                for j in range(c, n): M[i][j] -= f * M[r][j]
        r += 1
    return r


def reduce_rank3_4leg_packet(K, Q_idx, tol=1e-13):
    """
    Exact SL(4, C) elimination of a 4-leg packet Q with rank(K_{Q, Q_bar}) <= 3.
    Explicitly handles both the zero-pivot degenerate branch (v0 K_{Q,Q} == 0 => Pf(K_{I u Q}) == 0
    identically, returning lam = 0) and empty Q_bar.
    """
    n = len(K)
    Q_set = set(Q_idx)
    Q_bar = [i for i in range(n) if i not in Q_set]
    m = len(Q_bar)
    B = [[K[q][j] for j in Q_bar] for q in Q_idx]
    if m == 0:
        v0 = [1.0 + 0j, 0j, 0j, 0j]
    else:
        assert rank_complex(B) <= 3
        M = [[B[c][r] for c in range(4)] for r in range(m)]
        piv_cols = []; r = 0
        for c in range(4):
            if r >= m: break
            piv = max(range(r, m), key=lambda i: abs(M[i][c]))
            if abs(M[piv][c]) < 1e-10: continue
            M[r], M[piv] = M[piv], M[r]
            inv_pv = 1.0 / M[r][c]
            for j in range(c, 4): M[r][j] *= inv_pv
            for i in range(m):
                if i != r and abs(M[i][c]) > 0:
                    f = M[i][c]
                    for j in range(c, 4): M[i][j] -= f * M[r][j]
            piv_cols.append((r, c)); r += 1
        free = [c for c in range(4) if c not in [pc for _, pc in piv_cols]]
        fc = free[0]
        v0 = [0j] * 4; v0[fc] = 1.0 + 0j
        for rr, pc in piv_cols: v0[pc] = -M[rr][fc]

    piv = max(range(4), key=lambda i: abs(v0[i]))
    rem = [i for i in range(4) if i != piv]
    S1 = [v0[:]] + [[1.0 + 0j if c == rr else 0j for c in range(4)] for rr in rem]
    d1 = det_complex(S1)
    S1[0] = [x / d1 for x in S1[0]]
    K_QQ = [[K[a][b] for b in Q_idx] for a in Q_idx]
    K1 = cmat_mul(cmat_mul(S1, K_QQ), [[S1[c][rr] for c in range(4)] for rr in range(4)])
    piv2 = max((1, 2, 3), key=lambda i: abs(K1[0][i]))
    if abs(K1[0][piv2]) <= tol:
        # Degenerate zero-pivot branch: first transformed leg is decoupled both externally and internally!
        # Every Pf(K_{I u Q}) vanishes identically -> return lam = 0.
        return 0.0 + 0.0j, [[0j, 0j], [0j, 0j]], [[0j] * m, [0j] * m]

    S2 = mat_eye(4)
    if piv2 != 1:
        S2[1], S2[piv2] = S2[piv2], S2[1]
        S2[1] = [-x for x in S2[1]]
    K1p = cmat_mul(cmat_mul(S2, K1), [[S2[c][rr] for c in range(4)] for rr in range(4)])
    lam = K1p[0][1]
    S3 = mat_eye(4)
    S3[2][1] = -K1p[0][2] / lam; S3[3][1] = -K1p[0][3] / lam
    S = cmat_mul(S3, cmat_mul(S2, S1))
    assert abs(det_complex(S) - 1.0) < 1e-12
    K2_QQ = cmat_mul(cmat_mul(S, K_QQ), [[S[c][rr] for c in range(4)] for rr in range(4)])
    K2_Qbar = cmat_mul(S, B) if m > 0 else [[], [], [], []]
    return lam, [K2_QQ[2][2:], K2_QQ[3][2:]], [K2_Qbar[2], K2_Qbar[3]]


def single_pfaffian_optional_pair_sum(K_pairs, pair_weights):
    m = len(pair_weights)
    if m == 0:
        return 1.0 + 0.0j
    N = 2 * m
    M = [[0j] * N for _ in range(N)]
    for i in range(N):
        wi = pair_weights[i // 2] if (i % 2 == 0) else 1.0 + 0j
        for j in range(N):
            wj = pair_weights[j // 2] if (j % 2 == 0) else 1.0 + 0j
            M[i][j] = wi * wj * K_pairs[i][j]
    for p in range(m):
        M[2 * p][2 * p + 1] += 1.0 + 0j
        M[2 * p + 1][2 * p] -= 1.0 + 0j
    return pfaffian_complex(M)


# Exact Gaussian-integer helpers for Theorem 5(1,3):
def gi_add(a, b): return (a[0] + b[0], a[1] + b[1])
def gi_sub(a, b): return (a[0] - b[0], a[1] - b[1])
def gi_mul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def gi_conj(a): return (a[0], -a[1])


def gi_det_4x4(M):
    """Exact 24-term Leibniz determinant of a 4x4 Gaussian-integer matrix (re, im)."""
    tot = (0, 0)
    for perm in permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        prod = (1, 0) if (inv % 2 == 0) else (-1, 0)
        for r in range(4):
            prod = gi_mul(prod, M[r][perm[r]])
        tot = gi_add(tot, prod)
    return tot


def main():
    t0 = time.perf_counter()
    rng = Random(20261215)
    print("=" * 100)
    print("VERIFICATION SUITE: Exact-Phase Volterra-Dyson Collapse Across Clifford, Passive U(k),")
    print("                    and Singularity-Free Spin(2k), with Conformal & Pfaffian Barriers")
    print("=" * 100)

    # -------------------------------------------------------------------------
    # CHECK 1: Theorem 1 — Exact-Phase CH-Form Volterra-Dyson & Gram Compression
    # -------------------------------------------------------------------------
    print("\n[CHECK 1] Theorem 1: Exact-Phase CH-Form Volterra-Dyson & Stabilizer-Projector Gram Compression")
    # 1a. Non-trivial 6q (64D) 8-layer mixed rank-1/2/4 irrational-phase circuit:
    # Start with H^{otimes 6} so every intermediate projector has nonzero amplitude & perturbation genuinely changes output!
    n6 = 6
    clifs_6 = [[("H", q) for q in range(n6)] + random_clif_block(n6, 10, rng)] + [random_clif_block(n6, 10, rng) for _ in range(8)]
    projs_6 = [
        ([63], 1.2345), ([62, 63], -0.7891), ([60, 61, 62, 63], 2.1111), ([0], -1.6180),
        ([31, 63], 0.9123), ([15], -2.4444), ([4, 5, 6, 7], 1.7320), ([42], 0.3141),
    ]
    sv_pert = [0j] * 64; sv_pert[0] = 1.0 + 0j
    sv_free = [0j] * 64; sv_free[0] = 1.0 + 0j
    for r in range(8):
        dense_apply_clif(n6, sv_pert, clifs_6[r])
        dense_apply_clif(n6, sv_free, clifs_6[r])
        S_r, th = projs_6[r]; fac = cmath.exp(1j * th)
        for w in S_r: sv_pert[w] *= fac
    dense_apply_clif(n6, sv_pert, clifs_6[8])
    dense_apply_clif(n6, sv_free, clifs_6[8])
    # Pick a detector x_out where perturbed and unperturbed amplitudes differ significantly:
    x_out6 = max(range(64), key=lambda x: abs(sv_pert[x] - sv_free[x]))
    shift_ckz6 = abs(sv_pert[x_out6] - sv_free[x_out6])
    assert abs(sv_pert[x_out6]) > 1e-2 and shift_ckz6 > 1e-2
    amp_ch, _ = alg_dyson_ckz_exact_p(n6, clifs_6, projs_6, 0, x_out6)
    err_ckz6 = abs(amp_ch - sv_pert[x_out6])
    assert err_ckz6 < 1e-13

    # 1b. 6q (64D) frustrated non-commuting s=8 stabilizer-projector H with rank-6/8 singular Gram matrix
    # containing BOTH a literal duplicate stabilizer AND a non-duplicate linear-combination triple
    # (V|0^6>, V X_0|0^6>, V H_0|0^6>, where X_0 = H_0 S_0^2 H_0 and V H_0|0^6> = (V|0^6> + V X_0|0^6>)/sqrt(2)):
    s6 = 8
    base_v6 = random_clif_block(n6, 20, rng)
    stab_c6 = [
        base_v6[:],
        base_v6[:],  # literal duplicate (rank drop #1)
        [("H", 0), ("S", 0), ("S", 0), ("H", 0)] + base_v6[:],  # V X_0 |0^6>
        [("H", 0)] + base_v6[:],                                 # V H_0 |0^6> = (V|0^6> + V X_0|0^6>)/sqrt(2) (rank drop #2)
    ] + [random_clif_block(n6, 20, rng) for _ in range(s6 - 4)]
    lams6 = [rng.uniform(-1.5, 1.5) for _ in range(s6)]
    psi_c6 = random_clif_block(n6, 15, rng)
    G6 = [[1.0 + 0j if a == b else stab_inner_product(n6, stab_c6[a], stab_c6[b]) for b in range(s6)] for a in range(s6)]
    assert abs(det_complex(G6)) < 1e-12  # confirm singular Gram matrix!
    # Verify exact rank == s6 - 2 = 6 via Gaussian elimination with complete pivoting on G6:
    G6_tmp = [row[:] for row in G6]
    rank_g6 = 0
    for col in range(s6):
        pr, pc, best = col, col, 0.0
        for r_i in range(col, s6):
            for c_i in range(col, s6):
                if abs(G6_tmp[r_i][c_i]) > best:
                    best, pr, pc = abs(G6_tmp[r_i][c_i]), r_i, c_i
        if best < 1e-10:
            break
        rank_g6 += 1
        G6_tmp[col], G6_tmp[pr] = G6_tmp[pr], G6_tmp[col]
        for r_i in range(s6):
            G6_tmp[r_i][col], G6_tmp[r_i][pc] = G6_tmp[r_i][pc], G6_tmp[r_i][col]
        piv = G6_tmp[col][col]
        for r_i in range(col + 1, s6):
            fac = G6_tmp[r_i][col] / piv
            for c_i in range(col, s6):
                G6_tmp[r_i][c_i] -= fac * G6_tmp[col][c_i]
    assert rank_g6 == s6 - 2, f"Expected rank {s6 - 2}, got {rank_g6}"
    # Verify the non-duplicate linear-combination triple has distinct states (all pairwise |overlap| < 1):
    assert abs(G6[0][2]) < 1e-12 and abs(abs(G6[0][3]) - 2.0 ** -0.5) < 1e-12 and abs(abs(G6[2][3]) - 2.0 ** -0.5) < 1e-12
    M6 = [[lams6[a] * G6[a][b] for b in range(s6)] for a in range(s6)]
    u_in6 = [stab_inner_product(n6, stab_c6[a], psi_c6) for a in range(s6)]
    vecs6 = []
    for c in stab_c6:
        v = [0j] * 64; v[0] = 1.0 + 0j; dense_apply_clif(n6, v, c); vecs6.append(v)
    psi6 = [0j] * 64; psi6[0] = 1.0 + 0j; dense_apply_clif(n6, psi6, psi_c6)
    H64 = [[sum(lams6[a] * vecs6[a][i] * vecs6[a][j].conjugate() for a in range(s6)) for j in range(64)] for i in range(64)]
    c_ev = mat_vec(mat_phi1([[-5j * x for x in row] for row in M6]), [-5j * lams6[a] * u_in6[a] for a in range(s6)])
    phi_ch = [psi6[i] + sum(c_ev[a] * vecs6[a][i] for a in range(s6)) for i in range(64)]
    phi_dn = mat_vec(mat_exp([[-5j * x for x in row] for row in H64]), psi6)
    err_ev6 = vec_norm([a - b for a, b in zip(phi_ch, phi_dn)])
    c_hhl = solve_linear_system(mat_add(M6, mat_eye(s6), 1.0, 2.5), [-(lams6[a] / 2.5) * u_in6[a] for a in range(s6)])
    x_ch = [psi6[i] / 2.5 + sum(c_hhl[a] * vecs6[a][i] for a in range(s6)) for i in range(64)]
    x_dn = solve_linear_system(mat_add(H64, mat_eye(64), 1.0, 2.5), psi6)
    err_hhl6 = vec_norm([a - b for a, b in zip(x_ch, x_dn)])
    assert err_ev6 < 1e-12 and err_hhl6 < 1e-13

    # 1c. Live 60-qubit (2^{60}) ACTIVE-perturbation 20-layer echo & distinct-Clifford s=12 Gram test:
    # Construct 60-qubit forward Cliffords whose support hits marked strings with NONZERO amplitude (2^{-3/2} = 0.3535)
    # while entangling all 60 qubits via full CX/CZ fanout!
    n60 = 60
    def active_clif60(layer_idx):
        g = []
        for q in range(3):
            g.append(("H", q))
            if (layer_idx + q) % 2 == 0:
                g.append(("S", q))
        for q in range(2):
            g.append(("CZ", q, q + 1))
        for q in range(3, n60):
            g.append(("CX", (q + layer_idx) % 3, q))
        return g

    fwd_c = [active_clif60(r) for r in range(10)]
    # Pick marked strings that actually have nonzero free amplitude under the cumulative forward circuit!
    st_probe = CHState(n60, 0)
    fwd_p = []
    for r in range(10):
        st_probe.apply_clifford_block(fwd_c[r])
        # Extract an exact computational-basis string in the support of st_probe (x = s G^T mod 2 since F G^T = I):
        w_active = sum((1 << p) for p in range(n60) if ((st_probe.G[p] & st_probe.s).bit_count() & 1))
        assert abs(st_probe.amplitude(w_active)) >= 0.1
        fwd_p.append(([w_active], rng.uniform(0.8, 2.4)))
    echo_c = fwd_c + [[]] + [invert_clifford_block(c) for c in reversed(fwd_c)]
    echo_p = fwd_p + [(S, -th) for S, th in reversed(fwd_p)]
    a_yes, base_v60 = alg_dyson_ckz_exact_p(n60, echo_c, echo_p, 0, 0)
    # Verify forward perturbations are genuinely active AND removing backward cancellation phases destroys the echo!
    assert all(abs(base_v60[r][0]) >= 0.1 for r in range(10))
    echo_p_broken = fwd_p + [(S, 0.0) for S, _ in reversed(fwd_p)]
    a_broken, _ = alg_dyson_ckz_exact_p(n60, echo_c, echo_p_broken, 0, 0)
    assert abs(a_yes - (1.0 + 0j)) < 1e-12 and abs(a_yes - a_broken) > 0.25

    # 60-qubit Gram test with DISTINCT global 60-qubit Cliffords (each projector has its own 60-qubit CNOT/CZ fanout!):
    def distinct_stab60(idx):
        g = []
        for q in range(6):
            g.append(("H", q))
            if ((idx >> (q % 4)) & 1):
                g.append(("S", q))
        for q in range(5):
            g.append(("CZ", q, q + 1))
        # Distinct 60-qubit CX/CZ patterns per stabilizer (different global Cliffords, still overlapping on 2^60!)
        for q in range(6, n60):
            g.append(("CX", (q + idx) % 6, q))
            if (q + idx) % 7 == 0:
                g.append(("CZ", q, (q + 1) % n60))
        return g

    s60 = 12
    sc60 = [distinct_stab60(a) for a in range(s60)]
    lams60 = [rng.uniform(-1.5, 1.5) for _ in range(s60)]
    psi60_c = distinct_stab60(99)
    G60 = [[1.0 + 0j if a == b else stab_inner_product(n60, sc60[a], sc60[b]) for b in range(s60)] for a in range(s60)]
    M60 = [[lams60[a] * G60[a][b] for b in range(s60)] for a in range(s60)]
    u60 = [stab_inner_product(n60, sc60[a], psi60_c) for a in range(s60)]
    c_fwd60 = mat_vec(mat_phi1([[-100j * x for x in row] for row in M60]), [-100j * lams60[a] * u60[a] for a in range(s60)])
    norm60_sq = 1.0 + 2.0 * sum(c_fwd60[a] * u60[a].conjugate() for a in range(s60)).real + vec_dot(c_fwd60, mat_vec(G60, c_fwd60)).real
    c_hhl60 = solve_linear_system(mat_add(M60, mat_eye(s60), 1.0, 0.5), [-(lams60[a] / 0.5) * u60[a] for a in range(s60)])
    res_c60 = [2.0 * lams60[a] * u60[a] + mat_vec(M60, c_hhl60)[a] + 0.5 * c_hhl60[a] for a in range(s60)]
    res60 = math.sqrt(max(0.0, vec_dot(res_c60, mat_vec(G60, res_c60)).real))
    assert abs(norm60_sq - 1.0) < 1e-11 and res60 < 1e-13
    print(f"  * 6q (64D) active audits (rank-{rank_g6}/{s6} singular Gram): Dyson-CkZ err={err_ckz6:.2e} (shift={shift_ckz6:.6f}) | exp(-iH*5) err={err_ev6:.2e} | shifted-inv err={err_hhl6:.2e}")
    print(f"  * Live 60q active echo: |a_yes-1|={abs(a_yes-1):.2e} (|a_yes-a_unphased|={abs(a_yes-a_broken):.3f}) | t=100 |norm^2-1|={abs(norm60_sq-1):.2e}, res={res60:.2e}")

    # -------------------------------------------------------------------------
    # CHECK 2: Theorem 2 — Passive U(k) FLO & Certified Hermite Residual
    # -------------------------------------------------------------------------
    print("\n[CHECK 2] Theorem 2: Passive U(k) `Alg Dyson-FLO`/`Volterra-FLO` & Certified Hermite Residual")
    k6, p6 = 6, 3
    V6 = [random_unitary_givens(k6, 15, rng) for _ in range(5)]
    F_in6 = basis_frame(k6, (0, 1, 2)); F_out6 = basis_frame(k6, (0, 2, 4))
    ref6 = [(0.91, [basis_frame(k6, (0, 1, 2))]), (-1.37, [basis_frame(k6, (1, 2, 3)), basis_frame(k6, (0, 4, 5))]),
            (2.05, [basis_frame(k6, (0, 3, 5))]), (-0.62, [basis_frame(k6, (2, 3, 4))])]
    amp_flo6 = alg_dyson_flo(V6, ref6, F_in6, F_out6)
    bas20 = list(combinations(range(6), 3))
    idx20 = {b: i for i, b in enumerate(bas20)}
    def apply_wedge3(sv20, U):
        out = [0j] * 20
        for i, bi in enumerate(bas20):
            for j, bj in enumerate(bas20):
                if abs(sv20[j]) > 0:
                    sub = [[U[r][c] for c in bj] for r in bi]
                    out[i] += det_complex(sub) * sv20[j]
        return out
    sv20 = [0j] * 20; sv20[idx20[(0, 1, 2)]] = 1.0 + 0j
    for r in range(4):
        sv20 = apply_wedge3(sv20, V6[r])
        th, frms = ref6[r]; fac = cmath.exp(1j * th)
        for F in frms:
            occ = tuple(i for i in range(6) if any(abs(F[i][c]) > 0.5 for c in range(3)))
            sv20[idx20[occ]] *= fac
    sv20 = apply_wedge3(sv20, V6[4])
    err_flo6 = abs(amp_flo6 - sv20[idx20[(0, 2, 4)]])
    assert err_flo6 < 1e-13

    h6 = [[0j] * 6 for _ in range(6)]
    for i in range(6):
        h6[i][i] = rng.uniform(-0.8, 0.8) + 0j
        for j in range(i + 1, 6):
            z = complex(rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5))
            h6[i][j] = z; h6[j][i] = z.conjugate()
    H0_64 = [[0j] * 64 for _ in range(64)]
    for a in range(6):
        for b in range(6):
            if abs(h6[a][b]) > 1e-15:
                C = jw_c_dag_c(6, a, b)
                for i in range(64):
                    for j in range(64):
                        if C[i][j] != 0j: H0_64[i][j] += h6[a][b] * C[i][j]
    F_proj6 = [cmat_mul(random_unitary_givens(6, 10, rng), basis_frame(6, (0, 1, 2))),
               cmat_mul(random_unitary_givens(6, 10, rng), basis_frame(6, (2, 3, 4)))]
    lams_v6 = [1.1, -0.8]
    v_proj6 = [jw_dense_slater(6, F) for F in F_proj6]
    Htot64 = [[H0_64[i][j] + sum(lams_v6[a] * v_proj6[a][i] * v_proj6[a][j].conjugate() for a in range(2))
               for j in range(64)] for i in range(64)]
    psi_in64 = jw_dense_slater(6, F_in6); psi_out64 = jw_dense_slater(6, F_out6)
    T_v6 = 2.0
    amp_jw64 = vec_dot(psi_out64, mat_vec(mat_exp([[-1j * T_v6 * x for x in row] for row in Htot64]), psi_in64))
    def run_volt6(N_t):
        dt = T_v6 / N_t
        Udt = mat_exp([[-1j * dt * x for x in row] for row in h6])
        U_p = [mat_eye(6)]
        for _ in range(N_t): U_p.append(cmat_mul(Udt, U_p[-1]))
        fg = [[slater_overlap(F_proj6[a], U_p[m], F_in6) for a in range(2)] for m in range(N_t + 1)]
        Kg = [[[slater_overlap(F_proj6[a], U_p[m], F_proj6[b]) for b in range(2)] for a in range(2)] for m in range(N_t + 1)]
        vg = solve_volterra_trap(dt, N_t, lams_v6, fg, Kg)
        w = [0.5] + [1.0] * (N_t - 1) + [0.5]
        amp = slater_overlap(F_out6, U_p[N_t], F_in6)
        for m in range(N_t + 1):
            for a in range(2):
                amp += -1j * w[m] * dt * lams_v6[a] * slater_overlap(F_out6, U_p[N_t - m], F_proj6[a]) * vg[m][a]
        return amp
    a16, a32, a64 = run_volt6(16), run_volt6(32), run_volt6(64)
    amp_romb6 = (a16 - 20.0 * a32 + 64.0 * a64) / 45.0
    err_v6 = abs(amp_romb6 - amp_jw64)
    assert err_v6 < 1e-8

    # 2c. T=32 scalar false-pass distinction & exact degree-6 4-pt GL Cauchy-Schwarz Hermite residual:
    T_fp = 32.0
    v_trap = lambda N: ((1.0 - 0.5j * T_fp / N) / (1.0 + 0.5j * T_fp / N)) ** N
    vR = (v_trap(8) - 20.0 * v_trap(16) + 64.0 * v_trap(32)) / 45.0
    nR_sep = (abs(v_trap(8)) ** 2 - 20.0 * abs(v_trap(16)) ** 2 + 64.0 * abs(v_trap(32)) ** 2) / 45.0
    vR_norm2 = abs(vR) ** 2
    amp_err_romb = abs(vR - cmath.exp(-1j * T_fp))
    assert abs(nR_sep - 1.0) < 1e-12 and abs(vR_norm2 - 2.4802896679634) < 1e-6 and abs(amp_err_romb - 2.4858052578) < 1e-6

    # 4-point Gauss-Legendre on [0, 1] integrates polynomials of degree <= 7 (hence ||r(t)||^2 of degree <= 6) EXACTLY!
    t1 = math.sqrt(3.0 / 7.0 - (2.0 / 7.0) * math.sqrt(6.0 / 5.0))
    t2 = math.sqrt(3.0 / 7.0 + (2.0 / 7.0) * math.sqrt(6.0 / 5.0))
    w1 = (18.0 + math.sqrt(30.0)) / 72.0
    w2 = (18.0 - math.sqrt(30.0)) / 72.0
    gl4 = ((0.5 - 0.5 * t2, w2), (0.5 - 0.5 * t1, w1), (0.5 + 0.5 * t1, w1), (0.5 + 0.5 * t2, w2))

    def hermite_residual_cs_exact(T_val, N_grid):
        dt = T_val / N_grid
        step = (1.0 - 0.5j * dt) / (1.0 + 0.5j * dt)
        vals = [1.0 + 0j]
        for _ in range(N_grid): vals.append(vals[-1] * step)
        cs_bound = 0.0
        for m in range(N_grid):
            y0, y1 = vals[m], vals[m + 1]; m0, m1 = -1j * dt * y0, -1j * dt * y1
            int_r2 = 0.0
            for s, w in gl4:
                psi_s = (1 + 2 * s) * (1 - s) ** 2 * y0 + s * (1 - s) ** 2 * m0 + s * s * (3 - 2 * s) * y1 + s * s * (s - 1) * m1
                dpsi_s = (6 * s * (s - 1) * y0 + (1 - 4 * s + 3 * s * s) * m0 + 6 * s * (1 - s) * y1 + s * (3 * s - 2) * m1) / dt
                r_s = 1j * dpsi_s - psi_s
                int_r2 += w * dt * (r_s.real * r_s.real + r_s.imag * r_s.imag)
            cs_bound += math.sqrt(dt * int_r2)
        analytic_l1 = T_val * dt * dt / (12.0 * math.sqrt(1.0 + 0.25 * dt * dt))
        return cs_bound, analytic_l1, abs(vals[-1] - cmath.exp(-1j * T_val))

    cs_bad, l1_bad, err_bad = hermite_residual_cs_exact(T_fp, 32)
    cs_good, l1_good, err_good = hermite_residual_cs_exact(T_fp, 1024)
    assert err_bad <= l1_bad <= cs_bad and cs_bad > 2.6
    assert err_good <= l1_good <= cs_good and cs_good < 0.003

    k40 = 40
    V40 = [random_unitary_givens(k40, 60, rng) for _ in range(4)]
    F40 = basis_frame(k40, tuple(range(20)))
    # Engineer genuinely active 40-mode half-filling Slater frames along the cumulative forward trajectory:
    # applying a non-trivial 2-mode Givens tilt (angle ~ 0.9 rad) to U_cum |F40> guarantees every forward
    # projector overlap has magnitude >= 0.25 (non-vacuous superposition) while all 40 modes are fully mixed!
    U40_cum = mat_eye(k40)
    ref40 = []
    ov40_fwd = []
    for r in range(4):
        U40_cum = cmat_mul(V40[r], U40_cum)
        tilt = mat_eye(k40)
        a_m, b_m = (5 * r) % 20, 20 + (7 * r) % 20
        th_t = 0.85 + 0.12 * r
        c_t, s_t = math.cos(th_t), math.sin(th_t)
        tilt[a_m][a_m] = c_t + 0j; tilt[a_m][b_m] = -s_t + 0j
        tilt[b_m][a_m] = s_t + 0j; tilt[b_m][b_m] = c_t + 0j
        F_act = cmat_mul(U40_cum, cmat_mul(tilt, F40))
        ov = abs(slater_overlap(F_act, U40_cum, F40))
        assert 0.25 <= ov <= 0.85, f"Expected active overlap in [0.25, 0.85], got {ov}"
        ov40_fwd.append(ov)
        ref40.append((rng.uniform(1.1, 2.3), [F_act]))
    V40_echo = V40 + [mat_eye(k40)] + [cmat_dagger(V) for V in reversed(V40)]
    ref40_echo = ref40 + [(-th, frms) for th, frms in reversed(ref40)]
    ref40_broken = ref40 + [(0.0, frms) for _, frms in reversed(ref40)]
    a40_yes = alg_dyson_flo(V40_echo, ref40_echo, F40, F40)
    a40_broken = alg_dyson_flo(V40_echo, ref40_broken, F40, F40)
    shift40 = abs(a40_yes - a40_broken)
    assert abs(a40_yes - (1.0 + 0j)) < 1e-12 and shift40 > 0.25, f"40q echo shift too small: {shift40}"
    print(f"  * 6q audits: Dyson-FLO (20D wedge-3) err={err_flo6:.2e} | Volterra-FLO (64D JW) err={err_v6:.2e}")
    print(f"  * T=32 scalar: sep norm_R={nR_sep:.12f}, |v_R|^2={vR_norm2:.4f}, Romberg err={amp_err_romb:.4f}; N=32 err={err_bad:.4f} <= L1={l1_bad:.4f} <= CS={cs_bad:.4f}; N=1024 err={err_good:.5f} <= CS={cs_good:.5f}")
    print(f"  * Live 40q half-filling (C(40,20)=1.38e11) active 8-layer Dyson-FLO echo: |a_yes-1|={abs(a40_yes-1):.2e} (|a_yes-a_unphased|={shift40:.4f}, min_fwd_ov={min(ov40_fwd):.3f})")

    # -------------------------------------------------------------------------
    # CHECK 3: Theorem 3 — Singularity-Free Majorana-Schur Spin(2k) Pfaffian
    # -------------------------------------------------------------------------
    print("\n[CHECK 3] Theorem 3: Singularity-Free Spin(2k) Majorana-Schur Pfaffian & Regressions")
    # 3a. 2-mode pairing singularity U(pi/2)=0 crash vs exact single-Pfaffian recovery:
    A2 = [[0j, 0j], [0j, 0j]]; B2 = [[0j, 1.0 + 0j], [-1.0 + 0j, 0j]]
    Hcal2 = build_bdg_matrix(A2, B2)
    caught = False
    try:
        spin2k_naive_squaring(Hcal2, math.pi)
    except AssertionError as e:
        caught = "Singular matrix" in str(e)
    assert caught
    a_pi = spin2k_exact_vacuum_amp(Hcal2, math.pi)
    a_half = spin2k_exact_vacuum_amp(Hcal2, 0.5 * math.pi)
    a_zero = spin2k_exact_vacuum_amp(Hcal2, 0.0)
    assert abs(a_pi - (-1.0 + 0j)) < 1e-14 and abs(a_half) < 1e-14 and abs(a_zero - 1.0) < 1e-14

    # 3b. 6-mode random full BdG evolution + 4-layer `Alg Dyson-Spin(2k)` vs full 64D JW:
    def rand_bdg(k_m):
        A = [[0j] * k_m for _ in range(k_m)]; B = [[0j] * k_m for _ in range(k_m)]
        for i in range(k_m):
            A[i][i] = rng.uniform(-0.55, 0.55) + 0j
            for j in range(i + 1, k_m):
                a = complex(rng.uniform(-0.55, 0.55), rng.uniform(-0.55, 0.55))
                b = complex(rng.uniform(-0.55, 0.55), rng.uniform(-0.55, 0.55))
                A[i][j] = a; A[j][i] = a.conjugate(); B[i][j] = b; B[j][i] = -b
        return A, B

    A6, B6 = rand_bdg(6)
    H64_bdg = jw_bdg_H(6, A6, B6)
    psi64_bdg = mat_vec(mat_exp([[-2.3j * x for x in row] for row in H64_bdg]), [1.0 + 0j] + [0j] * 63)
    a6_pf = spin2k_exact_vacuum_amp(build_bdg_matrix(A6, B6), 2.3)
    err_bdg6 = abs(a6_pf - psi64_bdg[0])
    assert err_bdg6 < 1e-13

    # 4-layer discrete `Alg Dyson-Spin(2k)` with vacuum phase gates vs full 64D JW:
    bdg_layers_4 = []
    jw_mats_4 = []
    for _ in range(4):
        Al, Bl = rand_bdg(6)
        tl = rng.uniform(0.4, 1.3)
        bdg_layers_4.append((build_bdg_matrix(Al, Bl), tl))
        jw_mats_4.append(mat_exp([[-1j * tl * x for x in row] for row in jw_bdg_H(6, Al, Bl)]))
    thetas_spin = [0.87, -1.42, 2.09]
    amp_dyson_spin = alg_dyson_spin2k_vacuum_proj(bdg_layers_4, thetas_spin)
    sv_spin = [1.0 + 0j] + [0j] * 63
    for r in range(3):
        sv_spin = mat_vec(jw_mats_4[r], sv_spin)
        sv_spin[0] *= cmath.exp(1j * thetas_spin[r])
    sv_spin = mat_vec(jw_mats_4[3], sv_spin)
    err_dyson_spin = abs(amp_dyson_spin - sv_spin[0])
    assert err_dyson_spin < 1e-13

    # 3c. Regression test 1 (12-mode cross-half pairing B_{j,j+6}=1 at t=1.1, pi/2, pi):
    A12 = [[0j] * 12 for _ in range(12)]; B12 = [[0j] * 12 for _ in range(12)]
    for j in range(6):
        B12[j][j + 6] = 1.0 + 0j; B12[j + 6][j] = -1.0 + 0j
    H12 = build_bdg_matrix(A12, B12)
    err_12 = 0.0
    for tv in (1.1, 0.5 * math.pi, math.pi):
        err_12 = max(err_12, abs(spin2k_exact_vacuum_amp(H12, tv) - (math.cos(tv) ** 6)))
    assert err_12 < 1e-13

    # 3d. Regression test 2 (64-mode A=I_k, B=0, t=1/16 -> exact exp(2i) with Re < 0!):
    k64 = 64
    A64 = [[1.0 + 0j if i == j else 0j for j in range(k64)] for i in range(k64)]
    B64 = [[0j] * k64 for _ in range(k64)]
    got64 = spin2k_exact_vacuum_amp(build_bdg_matrix(A64, B64), 1.0 / 16.0)
    exp64 = cmath.exp(2.0j)
    err_64 = abs(got64 - exp64)
    assert got64.real < 0.0 and err_64 < 1e-13

    # 3e. Regression test 3 (tiny-generator scale-invariance: H = 1e-13 * I, t = 2e13 -> exact exp(i)):
    H_tiny = build_bdg_matrix([[1e-13 + 0j]], [[0j]])
    got_tiny = spin2k_exact_vacuum_amp(H_tiny, 2e13)
    err_tiny = abs(got_tiny - cmath.exp(1.0j))
    assert err_tiny < 1e-13
    print(f"  * 2-mode pairing singularity crash reproduced; Majorana-Schur Pfaffian alpha(pi)={a_pi.real:.14f}, alpha(pi/2)={abs(a_half):.1e}")
    print(f"  * 6q (64D JW) BdG err={err_bdg6:.2e} | 4-layer Dyson-Spin(2k) err={err_dyson_spin:.2e} | k=12 cross-half err={err_12:.2e} | k=64 Re<0 err={err_64:.2e} | 1e-13 scale err={err_tiny:.2e}")

    # -------------------------------------------------------------------------
    # CHECK 4: Theorem 4 — Conformal Disk, Schur, Exact-Integer B_6, & `CubeZero-3a`
    # -------------------------------------------------------------------------
    print("\n[CHECK 4] Theorem 4: Common-Disk Conformal LB, Schur Audit, Exact-Integer B_6, & `CubeZero-3a`")
    for lam in (0.1, 0.01, 0.001):
        s0 = 2.0 * lam / (1.0 + lam)
        assert s0 < 5.0 * lam / (2.0 + 3.0 * lam) < 2.5 * lam
        assert math.pi / (4.0 * math.atan(math.sqrt(s0))) > math.pi / (4.0 * math.atan(math.sqrt(2.5 * lam)))
    for _ in range(50):
        al = complex(rng.uniform(-3.0, 3.0), rng.uniform(-3.0, 3.0))
        R_al = abs(1.0 - (2.0 / 3.0) * al) + (2.0 / 3.0) * abs(al)
        for th_i in range(36):
            z = (1.0 / 3.0) + (2.0 / 3.0) * cmath.exp(2j * math.pi * th_i / 36.0)
            assert abs(1.0 - al + al * z) <= R_al + 1e-12

    def path_lap_cond(weights):
        m = len(weights)
        A = [[0.0] * m for _ in range(m)]
        for i in range(m):
            A[i][i] = weights[i] + (weights[i + 1] if i + 1 < m else 0.0)
            if i + 1 < m:
                A[i][i + 1] = A[i + 1][i] = -weights[i + 1]
        for _ in range(80):
            p, q, mx = 0, 1, 0.0
            for i in range(m):
                for j in range(i + 1, m):
                    if abs(A[i][j]) > mx: mx, p, q = abs(A[i][j]), i, j
            if mx < 1e-14: break
            th = 0.5 * math.atan2(2.0 * A[p][q], A[q][q] - A[p][p])
            c, s = math.cos(th), math.sin(th)
            for i in range(m):
                if i != p and i != q:
                    ap, aq = A[i][p], A[i][q]
                    A[i][p] = A[p][i] = c * ap - s * aq
                    A[i][q] = A[q][i] = s * ap + c * aq
            app, aqq, apq = A[p][p], A[q][q], A[p][q]
            A[p][p] = c * c * app - 2 * s * c * apq + s * s * aqq
            A[q][q] = s * s * app + 2 * s * c * apq + c * c * aqq
            A[p][q] = A[q][p] = 0.0
        eigs = sorted(A[i][i] for i in range(m))
        return eigs[-1] / eigs[0]
    k_orig = (math.cos(math.pi / 257.0) / math.sin(math.pi / 514.0)) ** 2
    k_4blk = path_lap_cond([1.0 / 42.0, 1.0, 1.0 / 43.0, 1.0])
    k_2post = path_lap_cond([1.0 / 43.0, 1.0 / 44.0])
    k_rew = path_lap_cond([1.0, 1.0])
    assert abs(k_orig - 26764.98) < 0.01 and abs(k_4blk - 455.3421) < 1e-3 and abs(k_2post - 6.78496) < 1e-3 and abs(k_rew - 6.85410) < 1e-3

    # Exact INTEGER Z[zeta_8] Walsh-Hadamard construction of 6q B_6 (zero floating-point arithmetic!):
    # Represent c0 + c1*w + c2*w^2 + c3*w^3 in Z[zeta_8] (w = e^{i pi/4}, w^4 = -1) as 4-tuples of ints!
    Z8_POW = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
              (-1, 0, 0, 0), (0, -1, 0, 0), (0, 0, -1, 0), (0, 0, 0, -1)]
    def cz_f(a, b): return [(1 << a, 2), (1 << b, 2), ((1 << a) | (1 << b), 6)]
    def ccz_f(a, b, c):
        ma, mb, mc = 1 << a, 1 << b, 1 << c
        return [(ma | mb | mc, 1), (ma | mb, 7), (ma | mc, 7), (mb | mc, 7), (ma, 1), (mb, 1), (mc, 1)]
    def merge_f(fl):
        mp = {}
        for m, d in fl: mp[m] = (mp.get(m, 0) + d) & 7
        return [(m, d) for m, d in sorted(mp.items()) if d]
    def neg_f(fl): return [(m, (-d) & 7) for m, d in fl]
    def fwht_z8(vec):
        n = len(vec); a = list(vec); step = 1
        while step < n:
            for i in range(0, n, 2 * step):
                for j in range(i, i + step):
                    u, v = a[j], a[j + step]
                    a[j] = (u[0] + v[0], u[1] + v[1], u[2] + v[2], u[3] + v[3])
                    a[j + step] = (u[0] - v[0], u[1] - v[1], u[2] - v[2], u[3] - v[3])
            step <<= 1
        return a

    base_tri = [(0, 1, 2), (1, 3, 4), (2, 3, 5)]
    base_q = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 3), (2, 4)]
    def perm_c4_exact_int(perm):
        fl = merge_f([x for a, b, c in base_tri for x in ccz_f(perm[a], perm[b], perm[c])]
                     + [x for a, b in base_q for x in cz_f(perm[a], perm[b])])
        wh = fwht_z8([Z8_POW[sum(d for m, d in fl if (m & x).bit_count() & 1) & 7] for x in range(64)])
        # Every entry of wh MUST be exact +-8 (i.e. (+-8, 0, 0, 0)) — exact integer flat bent spectrum!
        assert all(v in ((8, 0, 0, 0), (-8, 0, 0, 0)) for v in wh)
        a = [1 if v[0] < 0 else 0 for v in wh]
        for i in range(6):
            st = 1 << i
            for mm in range(64):
                if mm & st: a[mm] ^= a[mm ^ st]
        dfl = []
        for mm, val in enumerate(a):
            if not val or mm == 0: continue
            bits = [i for i in range(6) if (mm >> i) & 1]
            if len(bits) == 1: dfl.append((mm, 4))
            elif len(bits) == 2: dfl.extend(cz_f(bits[0], bits[1]))
            elif len(bits) == 3: dfl.extend(ccz_f(bits[0], bits[1], bits[2]))
            else: raise AssertionError(f"Unexpected degree {len(bits)}")
        return fl, merge_f(dfl)

    g1, g1s = perm_c4_exact_int([0, 1, 2, 3, 4, 5])
    g3, g3s = perm_c4_exact_int([1, 2, 3, 4, 5, 0])
    g2, g2s = perm_c4_exact_int([2, 3, 4, 5, 0, 1])
    layers_b6 = [g1, merge_f(g3s + neg_f(g1s)), merge_f(g2s + neg_f(g3)), neg_f(g2)]
    # Verify exact zero cubic radical on ALL FOUR layers of B_6!
    for lay in layers_b6:
        # Reconstruct cubic triples (odd-weight coefficients of size 3 in mobius expansion of lay):
        f_vals = [((sum(d for m, d in lay if (m & x).bit_count() & 1) & 7) >> 2) for x in range(64)]
        anf = f_vals[:]
        for i in range(6):
            st = 1 << i
            for mm in range(64):
                if mm & st: anf[mm] ^= anf[mm ^ st]
        # Cubic radical: vectors v != 0 whose directional Hessian M(v) == 0 on F_2^6
        tris = [tuple(i for i in range(6) if (mm >> i) & 1) for mm in range(64) if mm.bit_count() == 3 and anf[mm]]
        rad_cnt = 0
        for v in range(1, 64):
            rows = [0] * 6
            for i, j, l in tris:
                if (v >> l) & 1: rows[i] ^= 1 << j; rows[j] ^= 1 << i
                if (v >> j) & 1: rows[i] ^= 1 << l; rows[l] ^= 1 << i
                if (v >> i) & 1: rows[j] ^= 1 << l; rows[l] ^= 1 << j
            if all(r == 0 for r in rows):
                rad_cnt += 1
        assert rad_cnt == 0

    ch6 = ([("Z", m, d) for m, d in layers_b6[0]] + [("X", m, d) for m, d in layers_b6[1]]
           + [("Z", m, d) for m, d in layers_b6[2]] + [("X", m, d) for m, d in layers_b6[3]])
    zm, za, xr = [], [], []
    for ax, m, d in ch6:
        if ax == "Z": zm.append(m); za.append(d & 7)
        else: xr.append((sum(((m & b).bit_count() & 1) << j for j, b in enumerate(zm)), d & 7))
    r_T6 = gf2_rank([m for m, d in xr if d & 1])
    pivs = {}; bas = []; coords = []
    for mask, d in xr:
        c = 0
        while mask:
            j = mask.bit_length() - 1
            if j not in pivs: pivs[j] = (mask, len(bas)); bas.append(mask)
            v, idx = pivs[j]; mask ^= v; c ^= 1 << idx
        coords.append((c, d))
    r6 = len(bas)
    xmp = {}
    for c, d in coords:
        if c: xmp[c] = (xmp.get(c, 0) + d) & 7
    xf6 = [(c, d) for c, d in xmp.items() if d]
    zmp = {}
    for v, e in enumerate(za):
        w = sum((1 << a) for a in range(r6) if (bas[a] >> v) & 1)
        if w: zmp[w] = (zmp.get(w, 0) + e) & 7
    zf6 = [(w, e) for w, e in zmp.items() if e]

    def aff_supp(forms, b, r):
        ell = [0] * r; Q = [0] * r
        for m, d in forms:
            if ((m & b).bit_count() & 1) == 0: continue
            nd = (-d) & 3; odd = d & 1; tmp = m
            while tmp:
                lb = tmp & -tmp; i = lb.bit_length() - 1
                ell[i] = (ell[i] + nd) & 3
                if odd: Q[i] ^= (m ^ lb)
                tmp ^= lb
        M = [Q[i] ^ ((ell[i] & 1) << i) for i in range(r)]
        A = list(M); pc = []; pr = []; ri = 0
        for col in range(r):
            fd = next((i for i in range(ri, r) if (A[i] >> col) & 1), -1)
            if fd == -1: continue
            A[ri], A[fd] = A[fd], A[ri]
            for i in range(r):
                if i != ri and ((A[i] >> col) & 1): A[i] ^= A[ri]
            pc.append(col); pr.append(A[ri]); ri += 1
        pset = set(pc); fc = [c for c in range(r) if c not in pset]; a0 = 0
        for f in fc:
            v = 1 << f
            for i, p in enumerate(pc):
                if (A[i] >> f) & 1: v |= 1 << p
            se = qv = 0; tmp = v
            while tmp:
                lb = tmp & -tmp; j = lb.bit_length() - 1
                se += ell[j]; qv ^= ((Q[j] & v & ~((1 << (j + 1)) - 1)).bit_count() & 1); tmp ^= lb
            if ((se >> 1) ^ qv) & 1: a0 |= 1 << f
        return len(pc), a0, pr

    N6 = 1 << r6
    zinfo = []
    for w in range(N6):
        rz, a0z, pvz = aff_supp(zf6, w, r6)
        ech = {}
        for pv in pvz:
            cur = pv
            while cur:
                msb = cur.bit_length() - 1
                if msb in ech: cur ^= ech[msb]
                else: ech[msb] = cur; break
        zinfo.append((1 << rz, a0z, ech))
    C6 = {}
    for b in range(N6):
        rb, a0x, pvx = aff_supp(xf6, b, r6)
        for mask in range(1 << rb):
            w = a0x
            for idx, pr in enumerate(pvx):
                if (mask >> idx) & 1: w ^= pr
            szw, a0z, ech = zinfo[w]; diff = b ^ a0z
            while diff:
                msb = diff.bit_length() - 1
                if msb in ech: diff ^= ech[msb]
                else: break
            if diff == 0: C6[szw] = C6.get(szw, 0) + 1
    m2_6 = Fraction(1 << r6, 1 << 12) * sum(Fraction(cnt, s) for s, cnt in C6.items())
    assert r_T6 == 12 and C6 == {1: 1, 16: 56, 64: 4936, 256: 83520} and m2_6 == Fraction(3263, 8)

    # `Alg CubeZero-3a`: xyz (6) + regression seed 259 (36) + const_bit=1 (-36) + 25 random dense cubics:
    s_xyz, _ = alg_cubezero_3a(3, [(0, 1, 2)], [], 0, Random(0))
    assert s_xyz == 6
    rng259 = Random(259)
    tr259 = rng259.sample(list(combinations(range(6), 3)), 6)
    bf259 = sum(-1 if (sum(((x >> i) & (x >> j) & (x >> l) & 1) for i, j, l in tr259) & 1) else 1 for x in range(64))
    cz259, _ = alg_cubezero_3a(6, tr259, [], 0, rng259)
    cz259_neg, _ = alg_cubezero_3a(6, tr259, [], 0, Random(259), const_bit=1)
    assert bf259 == 36 and cz259 == 36 and cz259_neg == -36
    for idx in range(25):
        dt = 6 + (idx % 3)
        tr = rng.sample(list(combinations(range(dt), 3)), 5 + (idx % 8))
        qp = rng.sample(list(combinations(range(dt), 2)), 4)
        lm = rng.randrange(1 << dt)
        cb = idx & 1
        bf = sum(-1 if ((cb ^ (x & lm).bit_count() ^ sum(((x >> i) & (x >> j) & 1) for i, j in qp) ^
                         sum(((x >> i) & (x >> j) & (x >> l) & 1) for i, j, l in tr)) & 1) else 1 for x in range(1 << dt))
        cz, _ = alg_cubezero_3a(dt, tr, qp, lm, rng, const_bit=cb)
        assert cz == bf
    print(f"  * Common-disk D={{|z-1/3|<=2/3}} verified across 50 shifts; Schur table orig={k_orig:.2f}, 4blk={k_4blk:.4f}, 2post={k_2post:.5f}, rew={k_rew:.5f}")
    print(f"  * Exact-integer Z[zeta_8] B_6: r_T={r_T6}, rad_3=0 (4/4 layers), C={C6}, M_2={m2_6}; `CubeZero-3a` PASSES xyz(6), seed259(36), + 25/25")

    # -------------------------------------------------------------------------
    # CHECK 5: Theorem 5 — Exact Z[i] CZ Split, 3^b Second Moment, Elim & Rank-4 Wall
    # -------------------------------------------------------------------------
    print("\n[CHECK 5] Theorem 5: Exact Z[i] CZ Split, 3^b Second Moment, Pfaffian Elim, & Exact Z[i] Rank-4 Wall")
    # Exact Z[i] check of G_+- = D +- C parity blocks (each det === i) and full 4x4 det === -1:
    Gp_e_gi = [((1, 0), (-1, -1)), ((1, 0), (-1, 0))]
    Gp_o_gi = [((1, 0), (1, -1)), ((1, 0), (1, 0))]
    Gm_e_gi = [((1, 0), (1, 1)), ((-1, 0), (-1, 0))]
    Gm_o_gi = [((1, 0), (-1, 1)), ((-1, 0), (1, 0))]
    for blk in (Gp_e_gi, Gp_o_gi, Gm_e_gi, Gm_o_gi):
        d2 = gi_sub(gi_mul(blk[0][0], blk[1][1]), gi_mul(blk[0][1], blk[1][0]))
        assert d2 == (0, 1)  # exact i!
    # Exact Fraction check of E[|X|^2] = 3^b and E[(Re X)^2] = (3^b + Re((1+2i)^b))/2 for b = 1, 2, 3:
    for b in (1, 2, 3):
        sum_abs2 = 0
        sum_re2 = 0
        for sgs in product((1, -1), repeat=2 * b):
            amp = (1, 0)
            for p in range(b):
                # (G_{s2} G_{s1})_{00,00} = 1 + s1*s2*(-1 - i)
                pr = sgs[2 * p] * sgs[2 * p + 1]
                fac = (1 - pr, -pr)
                amp = gi_mul(amp, fac)
            sum_abs2 += amp[0] * amp[0] + amp[1] * amp[1]
            sum_re2 += amp[0] * amp[0]
        n_cfg = 1 << (2 * b)
        assert Fraction(sum_abs2, n_cfg) == Fraction(3 ** b)
        z_1p2i_b = (1, 0)
        for _ in range(b): z_1p2i_b = gi_mul(z_1p2i_b, (1, 2))
        assert Fraction(sum_re2, n_cfg) == Fraction(3 ** b + z_1p2i_b[0], 2)

    # Zero-pivot & empty-external regression tests for reduce_rank3_4leg_packet:
    K_zero6 = [[0j] * 6 for _ in range(6)]
    lam_z, _, _ = reduce_rank3_4leg_packet(K_zero6, [0, 1, 2, 3])
    assert lam_z == 0j
    K_noext = [[0j, 2.0 + 1j, 0j, 0j], [-2.0 - 1j, 0j, 0j, 0j], [0j, 0j, 0j, 3.0], [0j, 0j, -3.0, 0j]]
    lam_ne, Kpi_ne, _ = reduce_rank3_4leg_packet(K_noext, [0, 1, 2, 3])
    assert abs(lam_ne * Kpi_ne[0][1] - pfaffian_complex(K_noext)) < 1e-13

    U43 = [[complex(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(3)] for _ in range(4)]
    V38 = [[complex(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(8)] for _ in range(3)]
    B48 = cmat_mul(U43, V38)
    K12 = [[0j] * 12 for _ in range(12)]
    for i in range(4):
        for j in range(i + 1, 4): v = complex(rng.randint(-3, 3), rng.randint(-3, 3)); K12[i][j] = v; K12[j][i] = -v
        for j in range(8): K12[i][4 + j] = B48[i][j]; K12[4 + j][i] = -B48[i][j]
    for i in range(8):
        for j in range(i + 1, 8): v = complex(rng.randint(-3, 3), rng.randint(-3, 3)); K12[4 + i][4 + j] = v; K12[4 + j][4 + i] = -v
    lam_el, K_pi, K_pe = reduce_rank3_4leg_packet(K12, [0, 1, 2, 3])
    max_el = 0.0
    for mask in range(256):
        if mask.bit_count() & 1: continue
        Ie = [j for j in range(8) if (mask >> j) & 1]
        idxf = [0, 1, 2, 3] + [4 + j for j in Ie]
        pff = pfaffian_complex([[K12[a][b] for b in idxf] for a in idxf])
        ms = 2 + len(Ie); sr = [[0j] * ms for _ in range(ms)]
        sr[0][1] = K_pi[0][1]; sr[1][0] = -K_pi[0][1]
        for jj, ej in enumerate(Ie):
            sr[0][2 + jj] = K_pe[0][ej]; sr[2 + jj][0] = -K_pe[0][ej]
            sr[1][2 + jj] = K_pe[1][ej]; sr[2 + jj][1] = -K_pe[1][ej]
        for ai, ea in enumerate(Ie):
            for bi, eb in enumerate(Ie): sr[2 + ai][2 + bi] = K12[4 + ea][4 + eb]
        max_el = max(max_el, abs(pff - lam_el * pfaffian_complex(sr)) / max(1.0, abs(pff)))
    assert max_el < 1e-11

    assert single_pfaffian_optional_pair_sum([], []) == 1.0 + 0.0j  # empty-set Pf(empty)=1 convention
    K10 = [[0j] * 10 for _ in range(10)]
    for i in range(10):
        for j in range(i + 1, 10): v = complex(rng.uniform(-1, 1), rng.uniform(-1, 1)); K10[i][j] = v; K10[j][i] = -v
    wts = [complex(rng.uniform(-1.5, 1.5), rng.uniform(-1.5, 1.5)) for _ in range(5)]
    bf_p = sum(math.prod((wts[p] for p in range(5) if (sm >> p) & 1), start=1.0 + 0j) *
               pfaffian_complex([[K10[a][b] for b in [x for p in range(5) if (sm >> p) & 1 for x in (2 * p, 2 * p + 1)]]
                                 for a in [x for p in range(5) if (sm >> p) & 1 for x in (2 * p, 2 * p + 1)]])
               for sm in range(32))
    sp_err = abs(single_pfaffian_optional_pair_sum(K10, wts) - bf_p)
    assert sp_err < 1e-12

    # Exact Gaussian-integer (Z[i]) verification of 4-mode 3-CZ rank-4/4 wall:
    # Work with unnormalized 2|++> (entries in {0, 1}) so 4*A_ref = (8, -6) and 4*A_ref*K_{Q1,Q2} is in Z[i]!
    Gp4_gi = [[(0, 0)] * 4 for _ in range(4)]
    Gp4_gi[0][0], Gp4_gi[0][3], Gp4_gi[3][0], Gp4_gi[3][3] = Gp_e_gi[0][0], Gp_e_gi[0][1], Gp_e_gi[1][0], Gp_e_gi[1][1]
    Gp4_gi[1][1], Gp4_gi[1][2], Gp4_gi[2][1], Gp4_gi[2][2] = Gp_o_gi[0][0], Gp_o_gi[0][1], Gp_o_gi[1][0], Gp_o_gi[1][1]
    Gp16_gi = [[(0, 0)] * 16 for _ in range(16)]
    for x in range(16):
        idx_in = (((x >> 1) & 1) << 1) | ((x >> 2) & 1)
        base = x & ~0b0110
        for idx_out in range(4):
            val = Gp4_gi[idx_out][idx_in]
            if val != (0, 0):
                row_out = base | (((idx_out >> 1) & 1) << 1) | ((idx_out & 1) << 2)
                Gp16_gi[row_out][x] = gi_add(Gp16_gi[row_out][x], val)

    def gi_mat_vec(M, v):
        out = []
        for row in M:
            acc = (0, 0)
            for a, b in zip(row, v):
                if a != (0, 0) and b != (0, 0):
                    acc = gi_add(acc, gi_mul(a, b))
            out.append(acc)
        return out

    def gi_dot(u, v):
        acc = (0, 0)
        for a, b in zip(u, v):
            if a != (0, 0) and b != (0, 0):
                acc = gi_add(acc, gi_mul(a, b))
        return acc

    pp2 = [(1, 0) if i in (0, 3, 12, 15) else (0, 0) for i in range(16)]  # 2|++> (real!)
    gammas_gi = []
    for mi in range(4):
        bit = 1 << mi; mask = bit - 1
        ge = [[(0, 0)] * 16 for _ in range(16)]; go = [[(0, 0)] * 16 for _ in range(16)]
        for x in range(16):
            sg = -1 if ((x & mask).bit_count() & 1) else 1; y = x ^ bit
            ge[y][x] = (sg, 0)
            go[y][x] = (0, -sg if (x & bit) else sg)
        gammas_gi.extend([ge, go])

    A0_x4 = gi_dot(pp2, gi_mat_vec(Gp16_gi, gi_mat_vec(Gp16_gi, gi_mat_vec(Gp16_gi, pp2))))
    assert A0_x4 == (8, -6)  # Exact 4*A_ref = 8 - 6i!
    A0_c = complex(A0_x4[0], A0_x4[1]) / 4.0
    # Left-multiplied real row vector braL_x2 = pp2^T Gp16_gi
    def gi_vec_mat(v, M):
        out = [(0, 0)] * 16
        for i, vi in enumerate(v):
            if vi != (0, 0):
                for j in range(16):
                    if M[i][j] != (0, 0):
                        out[j] = gi_add(out[j], gi_mul(vi, M[i][j]))
        return out

    braL_x2 = gi_vec_mat(pp2, Gp16_gi)
    braL2_x2 = gi_vec_mat(braL_x2, Gp16_gi)
    ketR_x2 = gi_mat_vec(Gp16_gi, pp2)
    ketR2_x2 = gi_mat_vec(Gp16_gi, ketR_x2)
    for v1, v2 in product((0, 1), repeat=2):
        gs2, gs1 = gammas_gi[4 * v2 : 4 * v2 + 4], gammas_gi[4 * v1 : 4 * v1 + 4]
        cross_gi = [[gi_dot(braL_x2, gi_mat_vec(gs2[a], gi_mat_vec(Gp16_gi, gi_mat_vec(gs1[b], ketR_x2))))
                     for b in range(4)] for a in range(4)]
        # Exact Z[i] 24-term Leibniz determinant == 6144 + 1792i!
        assert gi_det_4x4(cross_gi) == (6144, 1792)
        # Also verify Pfaffian sum == 0.5 identically in complex arithmetic:
        K8 = [[0j] * 8 for _ in range(8)]
        for a in range(8):
            for b in range(a + 1, 8):
                if a < 4 and b < 4:
                    gval = gi_dot(braL_x2, gi_mat_vec(gs2[a], gi_mat_vec(gs2[b], ketR2_x2)))
                elif a >= 4 and b >= 4:
                    gval = gi_dot(braL2_x2, gi_mat_vec(gs1[a - 4], gi_mat_vec(gs1[b - 4], ketR_x2)))
                else:
                    gval = cross_gi[a][b - 4]
                val = complex(gval[0], gval[1]) / (4.0 * A0_c)
                K8[a][b] = val; K8[b][a] = -val
        amp_pf = (A0_c / 4.0) * (1.0 - pfaffian_complex([[K8[i][j] for j in range(4)] for i in range(4)])
                                 - pfaffian_complex([[K8[i][j] for j in range(4, 8)] for i in range(4, 8)]) + pfaffian_complex(K8))
        assert abs(amp_pf - 0.5) < 1e-13
    print(f"  * Exact Z[i] matchgate split (det=i) & Fraction 3^b second moments (3,9,27) PASS; rank-<=3 elim err={max_el:.2e} (+ zero-pivot PASS); single-Pf err={sp_err:.2e}")
    print("  * Exact Z[i] 4-mode 3-CZ falsifier (4/4 wire choices): 4*A_ref=8-6i, Pfaffian sum=0.5, exact Leibniz det=6144+1792i")

    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 100)
    print(f"[ALL CHECKS PASSED] operator-rank-volterra-dyson-collapse verified cleanly in {elapsed:.3f} s.")
    print("=" * 100)


if __name__ == "__main__":
    main()
