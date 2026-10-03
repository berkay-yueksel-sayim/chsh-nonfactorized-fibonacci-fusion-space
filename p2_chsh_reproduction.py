"""
Deterministic reproduction script for the paper's headline values:
|S| = 3.406357867517455 (Eq. main result) and ||B|| = 3.670 (Bell-operator
norm), on the n = 8 Fibonacci fusion space (D = 13).

Everything needed to evaluate the CHSH functional is made explicit here:

  * Fusion basis: chain labels (x1..x7) in {1,tau}^7 with the Fibonacci
    fusion constraints and x7 = 1 (total charge = vacuum); D = 13.
  * Braid generators sigma_1..sigma_7 built from the standard F/R data
    F = [[1/phi, 1/sqrt(phi)],[1/sqrt(phi), -1/phi]],
    R_1 = exp(-4 pi i/5), R_tau = exp(+3 pi i/5).
  * Observables: M_A = parity(x3), M_B = parity(x6) (= -I on the vacuum
    sector, as derived in the paper).
  * Reference state |Omega> = the fusion-tree basis state with ALL internal
    labels tau: (x1,...,x6) = (tau,...,tau), x7 = 1.
  * Setting words (signed indices, sign = inverse; the FIRST list element
    acts FIRST on |Omega>):
      U_A(a)  = [ 3,  3, 2, -4, -4, -4]
      U_A(a') = [-1, -2, 4, -4,  4, -4]
      U_B(b)  = [-5,  5, 7, -7, -7,  6]
      U_B(b') = [-4, -6, -4, -7,  7, -6]
  * Correlator: E(s_a, s_b) = <Omega| U^dag (M_A M_B) U |Omega> with
    U = U(s_a, s_b) the concatenated word (Alice's word applied first,
    then Bob's) -- i.e. U = U_B(s_b) U_A(s_a) as matrices, Eq. (B1).
  * CHSH: S = E(a,b) + E(a,b') + E(a',b) - E(a',b')  (Eq. 10).

A nine-part consistency suite runs first (unitarity, Yang-Baxter, distant
commutators, D = 13, M_B = -I, the sigma_4 commutator anchor, the bipartite
sigma_4-free control ||B|| = 2, kinematic-vs-operator S equivalence, and the
Xu/Ye/You three-copy positive control 2.633).
"""
import itertools, json, os
import numpy as np

phi = (1 + np.sqrt(5)) / 2
R1 = np.exp(-4j * np.pi / 5)
Rt = np.exp(+3j * np.pi / 5)
F2 = np.array([[1/phi, 1/np.sqrt(phi)], [1/np.sqrt(phi), -1/phi]])

# ---------------- basis (0 = charge 1, 1 = tau) ----------------
BASIS = []
for xs in itertools.product([0, 1], repeat=7):
    prev, ok = 1, True
    for x in xs:
        if prev == 0 and x != 1:
            ok = False
            break
        prev = x
    if ok and xs[6] == 0:
        BASIS.append(xs)
D = len(BASIS)
IDX = {b: i for i, b in enumerate(BASIS)}

# ---------------- braid generators ----------------
def build_sigma(i):
    M = np.zeros((D, D), dtype=complex)
    if i == 1:
        for b, k in IDX.items():
            M[k, k] = R1 if b[0] == 0 else Rt
        return M
    li = i - 2
    B2 = F2 @ np.diag([R1, Rt]) @ np.linalg.inv(F2)
    for b, k in IDX.items():
        left = 1 if i == 2 else b[i - 3]
        right = b[i - 1]
        if left == 1 and right == 1:
            for xw in (0, 1):
                b2 = list(b); b2[li] = xw; b2 = tuple(b2)
                if b2 in IDX:
                    M[IDX[b2], k] += B2[xw, b[li]]
        else:
            M[k, k] = R1 if left == right else Rt
    return M

SIG = {i: build_sigma(i) for i in range(1, 8)}
SIG_INV = {i: SIG[i].conj().T for i in range(1, 8)}

def word_to_U(word):
    U = np.eye(D, dtype=complex)
    for g in word:
        U = (SIG[g] if g > 0 else SIG_INV[-g]) @ U
    return U

def parity_op(idx0):
    return np.diag([1.0 if b[idx0] == 0 else -1.0 for b in BASIS]).astype(complex)

M_A, M_B = parity_op(2), parity_op(5)
MAB = M_A @ M_B
OMEGA = np.zeros(D, dtype=complex)
OMEGA[IDX[(1, 1, 1, 1, 1, 1, 0)]] = 1.0

WORDS = {
    "a":  [3, 3, 2, -4, -4, -4],
    "ap": [-1, -2, 4, -4, 4, -4],
    "b":  [-5, 5, 7, -7, -7, 6],
    "bp": [-4, -6, -4, -7, 7, -6],
}

def E(sa, sb):
    U = word_to_U(tuple(WORDS[sa]) + tuple(WORDS[sb]))
    v = U @ OMEGA
    return float(np.real(v.conj() @ MAB @ v))

def O(sa, sb):
    U = word_to_U(tuple(WORDS[sa]) + tuple(WORDS[sb]))
    return U.conj().T @ MAB @ U

# ---------------- consistency suite ----------------
def suite():
    out = {}
    for i in range(1, 8):
        assert np.allclose(SIG[i] @ SIG[i].conj().T, np.eye(D), atol=1e-12)
    out["1_unitarity"] = "pass"
    out["1_unitarity_max_dev"] = float(max(
        np.max(np.abs(SIG[i] @ SIG[i].conj().T - np.eye(D)))
        for i in range(1, 8)))
    out["2_yang_baxter_max"] = float(max(
        np.max(np.abs(SIG[i] @ SIG[i+1] @ SIG[i] - SIG[i+1] @ SIG[i] @ SIG[i+1]))
        for i in range(1, 7)))
    out["3_distant_commutator_max"] = float(max(
        np.max(np.abs(SIG[i] @ SIG[j] - SIG[j] @ SIG[i]))
        for i in range(1, 8) for j in range(i + 2, 8)))
    out["4_dimension_D"] = D
    out["5_MB_is_minus_I"] = bool(np.allclose(M_B, -np.eye(D)))
    out["6_sigma4_MA_commutator_opnorm"] = float(
        np.linalg.svd(SIG[4] @ M_A - M_A @ SIG[4], compute_uv=False)[0])
    strip = {k: [g for g in w if abs(g) != 4] for k, w in WORDS.items()}
    def Ostrip(sa, sb):
        U = word_to_U(tuple(strip[sa]) + tuple(strip[sb]))
        return U.conj().T @ MAB @ U
    Bc = Ostrip("a", "b") + Ostrip("a", "bp") + Ostrip("ap", "b") - Ostrip("ap", "bp")
    out["7_bipartite_control_norm"] = float(np.max(np.abs(np.linalg.eigvalsh(Bc))))
    # 8: kinematic vs operator route (filled below), 9: Xu control
    lam = np.array([phi ** -1.5, 1 / phi, 1 / phi])
    psi = np.diag(lam).reshape(-1)
    def A3(al):
        c, s = np.cos(al), np.sin(al)
        return np.array([[1, 0, 0], [0, c, s], [0, s, -c]])
    grid = np.linspace(0, np.pi, 121)
    best = -9
    for a1 in grid:
        for a2 in grid:
            def col(bb):
                Mb = np.kron(A3(a1), A3(bb)), np.kron(A3(a2), A3(bb))
                return float(psi @ Mb[0] @ psi), float(psi @ Mb[1] @ psi)
            vals = [col(bb) for bb in grid]
            s1 = max(v[0] + v[1] for v in vals)
            s2 = max(v[0] - v[1] for v in vals)
            best = max(best, s1 + s2)
    out["9_xu_three_copy_control"] = float(best)
    return out

if __name__ == "__main__":
    res = suite()
    Eab, Eabp, Eapb, Eapbp = E("a", "b"), E("a", "bp"), E("ap", "b"), E("ap", "bp")
    S = Eab + Eabp + Eapb - Eapbp
    B = O("a", "b") + O("a", "bp") + O("ap", "b") - O("ap", "bp")
    normB = float(np.max(np.abs(np.linalg.eigvalsh(B))))
    S_op = float(np.real(OMEGA.conj() @ B @ OMEGA))
    res["8_kinematic_vs_operator_S"] = abs(S - S_op)
    print("consistency suite:")
    for k, v in sorted(res.items()):
        print("  ", k, "=", v)
    print("\ncorrelators:")
    print(f"  E(a ,b ) = {Eab:.16f}")
    print(f"  E(a ,b') = {Eabp:.16f}")
    print(f"  E(a',b ) = {Eapb:.16f}")
    print(f"  E(a',b') = {Eapbp:.16f}")
    print(f"\n  S    = {S:.15f}   (paper: 3.406357867517455)")
    print(f"  ||B|| = {normB:.15f}   (paper: 3.670)")
    out = dict(D=D, words=WORDS,
               reference_state="(x1..x6)=(tau,...,tau), x7=1",
               correlators=dict(E_ab=Eab, E_abp=Eabp, E_apb=Eapb, E_apbp=Eapbp),
               S=S, bell_operator_norm=normB, consistency=res)
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "p2_chsh_reproduction_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("\n-> p2_chsh_reproduction_results.json written")
