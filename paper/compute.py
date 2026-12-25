"""Hermetic exact computation script for additive-carry-kleitman-popcount-three."""

from ouropen_emit import Emitter


def bin_weight(n: int) -> int:
    return n.bit_count()


def is_pop3_clique(s: list[int]) -> bool:
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            if bin_weight(s[i] + s[j]) > 3:
                return False
    return True


def sharpness_family(k: int) -> list[int]:
    lower = [0] + [1 << i for i in range(k - 1)]
    upper = [1 << (k - 1)] + [(1 << (k - 1)) + (1 << i) for i in range(k - 1)]
    return lower + upper


def balanced_sharpness_family(k: int) -> list[int]:
    even = [0] + [1 << i for i in range(1, k)]
    odd = [1] + [(1 << i) + 1 for i in range(1, k)]
    return even + odd


def max_clique_size(n: int, pred) -> int:
    adj = [0] * n
    for a in range(n):
        mask = 0
        for b in range(n):
            if a != b and pred(a, b):
                mask |= 1 << b
        adj[a] = mask

    best = 0

    def bk(r_size: int, p: int) -> None:
        nonlocal best
        if p == 0:
            if r_size > best:
                best = r_size
            return
        if r_size + p.bit_count() <= best:
            return
        pivot = (p & -p).bit_length() - 1
        cands = p & ~adj[pivot]
        while cands:
            lsb = cands & -cands
            v = lsb.bit_length() - 1
            bk(r_size + 1, p & adj[v])
            p &= ~lsb
            cands &= ~lsb

    bk(0, (1 << n) - 1)
    return best


def main() -> None:
    e = Emitter()

    # Exact branch-and-bound maxima for popcount-<=3 sum cliques on [0, 2^k).
    pop3_max = {
        k: max_clique_size(1 << k, lambda a, b: bin_weight(a + b) <= 3)
        for k in range(3, 8)
    }
    e.check("max_k3_eq_8", pop3_max[3] == 8)
    e.check("max_k4_eq_8", pop3_max[4] == 8)
    e.check("max_k5_eq_10", pop3_max[5] == 10)
    e.check("max_k6_eq_12", pop3_max[6] == 12)
    e.check("max_k7_eq_14", pop3_max[7] == 14)

    # Exact maxima for auxiliary sub-problems: popcount-<=2 cliques and shifted popcount-<=3 cliques.
    pop2_max = {
        k: max_clique_size(1 << k, lambda a, b: bin_weight(a + b) <= 2)
        for k in range(3, 8)
    }
    e.check("pop2_max_k3_eq_4", pop2_max[3] == 4)
    e.check("pop2_max_k4_eq_5", pop2_max[4] == 5)
    e.check("pop2_max_k5_eq_6", pop2_max[5] == 6)
    e.check("pop2_max_k6_eq_7", pop2_max[6] == 7)
    e.check("pop2_max_k7_eq_8", pop2_max[7] == 8)

    spop3_max = {
        m: max_clique_size(1 << m, lambda a, b: bin_weight(a + b + 1) <= 3)
        for m in range(4, 7)
    }
    e.check("spop3_max_m4_eq_8", spop3_max[4] == 8)
    e.check("spop3_max_m5_eq_9", spop3_max[5] == 9)
    e.check("spop3_max_m6_eq_10", spop3_max[6] == 10)

    # Exact Kleitman XOR diameter-3 maxima on {0, 1}^k for k = 3..7.
    xor3_max = {
        k: max_clique_size(1 << k, lambda a, b: bin_weight(a ^ b) <= 3)
        for k in range(3, 8)
    }
    e.check("xor3_max_k3_eq_8", xor3_max[3] == 8)
    e.check("xor3_max_k4_eq_8", xor3_max[4] == 8)
    e.check("xor3_max_k5_eq_10", xor3_max[5] == 10)
    e.check("xor3_max_k6_eq_12", xor3_max[6] == 12)
    e.check("xor3_max_k7_eq_14", xor3_max[7] == 14)

    # Universal 2k sharpness families (unbalanced top-bit split and balanced parity split).
    sharp_ks = list(range(4, 21))
    for k in sharp_ks:
        fam = sharpness_family(k)
        bal = balanced_sharpness_family(k)
        e.check(
            f"sharp_family_k{k}",
            len(fam) == 2 * k
            and len(set(fam)) == 2 * k
            and all(0 <= x < (1 << k) for x in fam)
            and is_pop3_clique(fam),
        )
        e.check(
            f"balanced_family_k{k}",
            len(bal) == 2 * k
            and len(set(bal)) == 2 * k
            and all(0 <= x < (1 << k) for x in bal)
            and is_pop3_clique(bal),
        )

    # Carry-cancellation extremizer at k = 4.
    carry_k4 = [0, 1, 2, 3, 4, 5, 7, 9]
    carry_a, carry_b = carry_k4[-2], carry_k4[-1]
    carry_sum = carry_a + carry_b
    e.check(
        "carry_extremizer_k4_check",
        len(carry_k4) == 8
        and all(0 <= x < 16 for x in carry_k4)
        and is_pop3_clique(carry_k4)
        and bin_weight(carry_a) == 3
        and carry_sum == 16
        and bin_weight(carry_sum) == 1,
    )

    # Incomparability witnesses between w_2(a + b) <= 3 and XOR Hamming distance w_2(a ^ b) <= 3 at k = 5.
    col_a, col_b = 7, 25
    col_sum, col_xor = col_a + col_b, col_a ^ col_b
    inf_a, inf_b = 15, 31
    inf_sum, inf_xor = inf_a + inf_b, inf_a ^ inf_b
    e.check(
        "incomp_carry_collapse",
        bin_weight(col_sum) == 1 and bin_weight(col_xor) == 4,
    )
    e.check(
        "incomp_carry_inflation",
        bin_weight(inf_xor) == 1 and bin_weight(inf_sum) == 4,
    )

    # Confirm incomparability begins at k = 5: at k = 4, every XOR-forbidden pair sums to 15 (w_2 = 4).
    e.check(
        "k4_every_xor_forbidden_is_add_forbidden",
        all(
            bin_weight(a + b) > 3
            for a in range(16)
            for b in range(a + 1, 16)
            if bin_weight(a ^ b) > 3
        ),
    )

    # Low-bit coordinate compression counterexample: {7, 25} -> {6, 24}, 6 + 24 = 30 (w_2 = 4).
    comp_a, comp_b = col_a & ~1, col_b & ~1
    comp_sum = comp_a + comp_b
    e.check(
        "low_bit_compression_fails",
        comp_a == 6 and comp_b == 24 and comp_sum == 30 and bin_weight(comp_sum) == 4,
    )

    # Verbatim Box 1 replay check (carry extremizer at k = 4, incomparability at k = 5, compression failure).
    w2 = lambda n: n.bit_count()
    S = [0, 1, 2, 3, 4, 5, 7, 9]
    assert len(S) == 8 and 7 in S and w2(7) == 3
    assert all(w2(a + b) <= 3 for i, a in enumerate(S) for b in S[i + 1 :])
    assert w2(7 + 25) == 1 and w2(7 ^ 25) == 4
    assert w2(15 + 31) == 4 and w2(15 ^ 31) == 1
    assert w2(6 + 24) == 4
    e.check("box1_verbatim_replay", True)

    # Base-case non-edge involutions on [0, 16) and [0, 8).
    inv16 = [15 - x for x in range(16)]
    e.check(
        "involution_k4_nonedge",
        sorted(inv16) == list(range(16))
        and all(inv16[inv16[x]] == x and inv16[x] != x and bin_weight(x + inv16[x]) == 4 for x in range(16)),
    )
    inv8_unshifted = [7 - x for x in range(8)]
    e.check(
        "involution_m3_unshifted",
        sorted(inv8_unshifted) == list(range(8))
        and all(bin_weight(x + inv8_unshifted[x]) == 3 for x in range(8)),
    )
    psi = {0: 6, 6: 0, 1: 5, 5: 1, 2: 4, 4: 2, 3: 7, 7: 3}
    e.check(
        "involution_m3_shifted",
        sorted(psi.values()) == list(range(8))
        and all(psi[psi[x]] == x and (x + psi[x] + 1) in (7, 11) and bin_weight(x + psi[x] + 1) == 3 for x in range(8)),
    )

    # Emit verified numeric constants.
    for k in range(3, 8):
        e.emit(f"max_k{k}", pop3_max[k], note=f"Exact maximum popcount-<=3 sum clique size in [0, 2^{k})")
        e.emit(f"bound_2k_k{k}", 2 * k, note=f"Linear 2k reference value at k={k}")
        e.emit(f"dom_k{k}", 1 << k, note=f"Domain cardinality 2^{k} for [0, 2^{k})")
    for k in range(3, 8):
        e.emit(f"pop2_max_k{k}", pop2_max[k], note=f"Exact maximum popcount-<=2 sum clique size in [0, 2^{k})")
        e.emit(f"xor3_max_k{k}", xor3_max[k], note=f"Exact maximum XOR Hamming diameter-<=3 set size in {{0,1}}^{k}")
    for m in range(4, 7):
        e.emit(f"spop3_max_m{m}", spop3_max[m], note=f"Exact maximum shifted popcount-<=3 sum clique size in [0, 2^{m})")

    e.emit("sharp_max_k", sharp_ks[-1], note="Largest k verified explicitly for both 2k sharpness families in compute.py")
    e.emit("carry_k4_size", len(carry_k4), note="Cardinality of k=4 carry-cancellation extremizer {0,1,2,3,4,5,7,9}")
    e.emit("carry_pair_sum", carry_sum, note="Carry-cancellation sum 7 + 9 = 16 in k=4 extremizer")
    e.emit("carry_pair_wt", bin_weight(carry_sum), note="Binary weight w_2(7 + 9) = w_2(16) = 1")
    e.emit("collapse_add_sum", col_sum, note="Carry-collapse witness 7 + 25 = 32")
    e.emit("collapse_add_wt", bin_weight(col_sum), note="Binary weight w_2(7 + 25) = 1")
    e.emit("collapse_xor_val", col_xor, note="XOR value 7 ^ 25 = 30")
    e.emit("collapse_xor_wt", bin_weight(col_xor), note="Binary weight w_2(7 ^ 25) = 4")
    e.emit("inflate_add_sum", inf_sum, note="Carry-inflation witness 15 + 31 = 46")
    e.emit("inflate_add_wt", bin_weight(inf_sum), note="Binary weight w_2(15 + 31) = 4")
    e.emit("inflate_xor_val", inf_xor, note="XOR value 15 ^ 31 = 16")
    e.emit("inflate_xor_wt", bin_weight(inf_xor), note="Binary weight w_2(15 ^ 31) = 1")
    e.emit("compress_sum", comp_sum, note="Low-bit compressed sum 6 + 24 = 30 from {7, 25} -> {6, 24}")
    e.emit("compress_wt", bin_weight(comp_sum), note="Binary weight w_2(6 + 24) = w_2(30) = 4 > 3")
    e.save()


if __name__ == "__main__":
    main()
