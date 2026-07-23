#!/usr/bin/env python3
"""
Sampling validator for the controlled bipartite test (Sec. IV, Eq. eq:Bcontrol).

The paper reports: drawing N = 8,000 random setting quadruples with Alice's
settings restricted to braid words built from {sigma_1, sigma_3} and Bob's
from {sigma_5, sigma_7} (no setting touches the cross-bipartition generator
sigma_4), the Bell-operator norm ||B|| = 2.000 exactly in every sample.

No script in this deposit previously implemented this specific random draw:
the existing "7_bipartite_control_norm" field in p2_chsh_reproduction_results.json
is a single deterministic scalar computed by stripping sigma_4 out of the
paper's four FIXED headline setting words (which still contain sigma_2), not
a random sample from the {sigma_1,sigma_3}/{sigma_5,sigma_7} alphabet the
text specifies for this section.

This script is an independent construction of the protocol as described in
Sec. IV: it does not reproduce unknown original sampling parameters (exact
word-length distribution, RNG stream), which are not recoverable from the
paper text. Word length is fixed at 6 (matching the length of the paper's
own headline setting words, e.g. WORDS["a"] in p2_chsh_reproduction.py), and
signed generators (inverses) are permitted, consistent with that same
convention.

Physics content: with settings drawn only from Alice's local generators
{sigma_1, sigma_3} subset (excluding sigma_2) and Bob's local generators
{sigma_5, sigma_7} subset (excluding sigma_6), and sigma_4 entirely absent,
[U_A(s_a), U_B(s_b)] = 0 for the resulting words (no generator acts across
the bipartition), so M_A M_B reduces exactly to the algebraic ceiling
||B|| = 2 independent of which words are drawn -- this is an algebraic
identity, not a statistical result, and the sampling below is an empirical
confirmation across many random instances rather than a test of chance.

Reproducible: fixed seed.
"""
from __future__ import annotations
import itertools
import json
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import p2_chsh_reproduction as ref

OUT = Path(__file__).parent

ALICE_GENS = [1, 3]
BOB_GENS = [5, 7]
WORD_LEN = 6
N_SAMPLES = 8000
SEED = 20260722


def random_word(alphabet, rng):
    gens = rng.choice(alphabet, size=WORD_LEN)
    signs = rng.choice([1, -1], size=WORD_LEN)
    return tuple(int(g * s) for g, s in zip(gens, signs))


def bell_operator_norm(sa, sb):
    U = ref.word_to_U(tuple(sa) + tuple(sb))
    O = U.conj().T @ ref.MAB @ U
    return float(np.max(np.abs(np.linalg.eigvalsh(O))))


def main():
    rng = np.random.default_rng(SEED)
    norms = np.zeros(N_SAMPLES)
    max_dev = 0.0
    sample_words = []
    for i in range(N_SAMPLES):
        a_word = random_word(ALICE_GENS, rng)
        ap_word = random_word(ALICE_GENS, rng)
        b_word = random_word(BOB_GENS, rng)
        bp_word = random_word(BOB_GENS, rng)
        Oab, Oabp = bell_operator_norm(a_word, b_word), bell_operator_norm(a_word, bp_word)
        Oapb, Oapbp = bell_operator_norm(ap_word, b_word), bell_operator_norm(ap_word, bp_word)
        # Bell operator B = O(a,b) + O(a,b') + O(a',b) - O(a',b'); norm via
        # eigenvalues of the combined operator, matching ref.py's convention.
        Ua, Uap = ref.word_to_U(a_word), ref.word_to_U(ap_word)
        Ub, Ubp = ref.word_to_U(b_word), ref.word_to_U(bp_word)
        B = (Ua.conj().T @ Ub.conj().T @ ref.MAB @ Ub @ Ua
             + Ua.conj().T @ Ubp.conj().T @ ref.MAB @ Ubp @ Ua
             + Uap.conj().T @ Ub.conj().T @ ref.MAB @ Ub @ Uap
             - Uap.conj().T @ Ubp.conj().T @ ref.MAB @ Ubp @ Uap)
        norm = float(np.max(np.abs(np.linalg.eigvalsh(B))))
        norms[i] = norm
        max_dev = max(max_dev, abs(norm - 2.0))
        if i < 5:
            sample_words.append(dict(a=a_word, ap=ap_word, b=b_word, bp=bp_word, norm=norm))

    all_exact = bool(np.all(np.abs(norms - 2.0) < 1e-10))
    n_exact_1e10 = int(np.sum(np.abs(norms - 2.0) < 1e-10))
    n_exact_1e13 = int(np.sum(np.abs(norms - 2.0) < 1e-13))
    out = dict(
        meta=dict(script="p2_bipartite_control_sampling_validator.py",
                  alice_generators=ALICE_GENS, bob_generators=BOB_GENS,
                  word_length=WORD_LEN, n_samples=N_SAMPLES, seed=SEED,
                  note="independent construction of Sec. IV's protocol; "
                       "original sampling parameters not recoverable from the paper text"),
        n_samples=N_SAMPLES,
        n_exact_to_1em10=n_exact_1e10,
        n_exact_to_1em13=n_exact_1e13,
        max_abs_deviation_from_2=max_dev,
        all_exact_to_1e10=all_exact,
        norm_min=float(norms.min()), norm_max=float(norms.max()),
        sample_words_first5=sample_words,
    )
    (OUT / "p2_bipartite_control_sampling_results.json").write_text(json.dumps(out, indent=2))

    print("=" * 72)
    print("  Bipartite control -- sampling validator (Sec. IV)")
    print("=" * 72)
    print(f"  N = {N_SAMPLES} samples, Alice from {{sigma_{ALICE_GENS[0]},sigma_{ALICE_GENS[1]}}}, "
          f"Bob from {{sigma_{BOB_GENS[0]},sigma_{BOB_GENS[1]}}}, word length {WORD_LEN}")
    print(f"  max |{{||B||-2}}| over all samples = {max_dev:.3e}")
    print(f"  exact to 1e-10: {out['n_exact_to_1em10']}/{N_SAMPLES}")
    print(f"  exact to 1e-13: {out['n_exact_to_1em13']}/{N_SAMPLES}")
    print(f"  ALL_PASS (all samples ||B||=2 to 1e-10) = {all_exact}")
    print(f"\n  WROTE {OUT / 'p2_bipartite_control_sampling_results.json'}")


if __name__ == "__main__":
    main()
