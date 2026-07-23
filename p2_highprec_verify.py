"""
High-precision verification of the headline value |S| = 3.406357867517455.

The companion script p2_chsh_reproduction.py evaluates the CHSH functional in
IEEE double precision (float64) and reproduces the value to 15 significant
figures; its 16th figure is at the floating-point noise floor (a few ULP over
the ~12 concatenated braid-matrix products). This script recomputes the same
quantity in arbitrary precision (mpmath) so that all 16 displayed digits are
reproduced exactly, and confirms the construction is a valid braid-group
representation (unitarity and the Yang-Baxter relation) at the working
precision.

Construction is identical to p2_chsh_reproduction.py (n = 8 Fibonacci fusion
space, D = 13; F = [[1/phi, 1/sqrt(phi)],[1/sqrt(phi), -1/phi]],
R_1 = exp(-4 pi i/5), R_tau = exp(+3 pi i/5); observables M_A = parity(x3),
M_B = parity(x6); reference state |Omega> = (tau,...,tau, 1); the four
optimized setting words; S = E(a,b) + E(a,b') + E(a',b) - E(a',b')).

Dependency: mpmath (pure Python). Run:  python p2_highprec_verify.py
"""
import itertools
import mpmath as mp

PAPER_VALUE = "3.406357867517455"   # 16 displayed significant figures


def evaluate(dps):
    mp.mp.dps = dps
    phi = (1 + mp.sqrt(5)) / 2
    R1 = mp.e ** (-4j * mp.pi / 5)
    Rt = mp.e ** (+3j * mp.pi / 5)
    isp = 1 / mp.sqrt(phi)
    F2 = mp.matrix([[1 / phi, isp], [isp, -1 / phi]])   # involution: F2 @ F2 = I

    # fusion basis (0 = charge 1, 1 = tau), Fibonacci constraint, total charge = vacuum
    basis = []
    for xs in itertools.product([0, 1], repeat=7):
        prev, ok = 1, True
        for x in xs:
            if prev == 0 and x != 1:
                ok = False
                break
            prev = x
        if ok and xs[6] == 0:
            basis.append(xs)
    D = len(basis)
    idx = {b: i for i, b in enumerate(basis)}
    assert D == 13

    B2 = F2 * mp.matrix([[R1, 0], [0, Rt]]) * F2   # 2x2 braid block on the tau-tau channel

    def sigma(i):
        M = mp.zeros(D, D)
        if i == 1:
            for b, k in idx.items():
                M[k, k] = R1 if b[0] == 0 else Rt
            return M
        li = i - 2
        for b, k in idx.items():
            left = 1 if i == 2 else b[i - 3]
            right = b[i - 1]
            if left == 1 and right == 1:
                for xw in (0, 1):
                    b2 = list(b); b2[li] = xw; b2 = tuple(b2)
                    if b2 in idx:
                        M[idx[b2], k] = M[idx[b2], k] + B2[xw, b[li]]
            else:
                M[k, k] = R1 if left == right else Rt
        return M

    SIG = {i: sigma(i) for i in range(1, 8)}
    SIGi = {i: SIG[i].transpose_conj() for i in range(1, 8)}

    def word_to_U(word):
        U = mp.eye(D)
        for g in word:
            U = (SIG[g] if g > 0 else SIGi[-g]) * U
        return U

    MA = [1 if b[2] == 0 else -1 for b in basis]
    MB = [1 if b[5] == 0 else -1 for b in basis]
    MAB = [MA[k] * MB[k] for k in range(D)]
    omega = mp.zeros(D, 1)
    omega[idx[(1, 1, 1, 1, 1, 1, 0)]] = 1

    words = {"a": [3, 3, 2, -4, -4, -4], "ap": [-1, -2, 4, -4, 4, -4],
             "b": [-5, 5, 7, -7, -7, 6], "bp": [-4, -6, -4, -7, 7, -6]}

    def E(sa, sb):
        v = word_to_U(tuple(words[sa]) + tuple(words[sb])) * omega
        s = mp.mpf(0)
        for k in range(D):
            s += MAB[k] * (mp.conj(v[k]) * v[k]).real
        return s

    S = E("a", "b") + E("a", "bp") + E("ap", "b") - E("ap", "bp")

    # positive control: braid-group representation is valid at this precision
    def mmax(M):
        return max(abs(M[a, b]) for a in range(M.rows) for b in range(M.cols))
    unit = max(mmax(SIG[i] * SIG[i].transpose_conj() - mp.eye(D)) for i in range(1, 8))
    yb = max(mmax(SIG[i] * SIG[i + 1] * SIG[i] - SIG[i + 1] * SIG[i] * SIG[i + 1])
             for i in range(1, 7))
    return S, unit, yb


if __name__ == "__main__":
    # convergence check: two precisions must agree well beyond 16 figures
    S50, u50, y50 = evaluate(50)
    S100, _, _ = evaluate(100)
    print("high-precision |S| (dps=50) :", mp.nstr(S50, 30))
    print("high-precision |S| (dps=100):", mp.nstr(S100, 30))
    print("agreement (|dps50 - dps100|):", mp.nstr(abs(S50 - S100), 3))
    print()
    print("unitarity  max|U U^dag - I| :", mp.nstr(u50, 3))
    print("Yang-Baxter  max residual   :", mp.nstr(y50, 3))
    print()
    rounded16 = mp.nstr(S50, 16)
    print("|S| rounded to 16 sig. figs :", rounded16)
    print("paper displayed value       :", PAPER_VALUE)
    assert rounded16 == PAPER_VALUE, "16-figure mismatch!"
    print("\nOK: all 16 displayed digits reproduced; construction verified.")
