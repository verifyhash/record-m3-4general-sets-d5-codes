#!/usr/bin/env python3
"""Independent zero-dependency verifier for Release 156:
Explicit 4-General Sets in PG(6, 5), PG(4, 9), and PG(4, 7) and Distance-5 Linear Codes.

Verifies from scratch:
  1. Exact finite field axioms for F_5, F_7, and F_9 = F_3[w]/(w^2 + w + 2).
  2. Canonical normalization & distinctness of all projective points.
  3. Full spanning rank rank(H) = N + 1.
  4. Exhaustive rank-4 independence across all C(n, 4) quadruples (proving no 4 coplanar
     and minimum Hamming distance d(C) >= 5, hence dual linear OA(q^(N+1), n, q, 4)).
  5. Exact explicit weight-5 codeword H * c^T = 0 (proving d(C) = 5 exactly).
  6. Exact completeness check over all (q^(N+1) - 1)/(q - 1) points of PG(N, q).
  7. Systematic generator matrix G orthogonality G * H^T = 0 and shortened d = 5 codes.
  8. Dual fail-closed mutation controls (coplanar injection & duplicate-point injection).
"""
import json
import pathlib
import sys
from itertools import combinations

ROOT = pathlib.Path(__file__).resolve().parent


def build_and_verify_gf(q):
    if q in (5, 7):
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        sub = [[(a - b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
    elif q == 9:
        add = [[0] * 9 for _ in range(9)]
        sub = [[0] * 9 for _ in range(9)]
        mul = [[0] * 9 for _ in range(9)]
        for a in range(9):
            a0, a1 = a % 3, a // 3
            for b in range(9):
                b0, b1 = b % 3, b // 3
                add[a][b] = ((a0 + b0) % 3) + 3 * ((a1 + b1) % 3)
                sub[a][b] = ((a0 - b0) % 3) + 3 * ((a1 - b1) % 3)
                c0 = (a0 * b0) % 3
                c1 = (a0 * b1 + a1 * b0) % 3
                c2 = (a1 * b1) % 3
                mul[a][b] = ((c0 + c2) % 3) + 3 * ((c1 + 2 * c2) % 3)
    else:
        raise ValueError(f"Unsupported field order q={q}")

    inv = [0] * q
    for a in range(1, q):
        invs = [b for b in range(1, q) if mul[a][b] == 1]
        assert len(invs) == 1, f"Missing/non-unique inverse for {a} in F_{q}"
        inv[a] = invs[0]

    # Check field axioms exhaustively
    for a in range(q):
        for b in range(q):
            assert add[a][b] == add[b][a]
            assert mul[a][b] == mul[b][a]
            assert add[sub[a][b]][b] == a
            for c in range(q):
                assert add[add[a][b]][c] == add[a][add[b][c]]
                assert mul[mul[a][b]][c] == mul[a][mul[b][c]]
                assert mul[a][add[b][c]] == add[mul[a][b]][mul[a][c]]
    return add, sub, mul, inv


def rank_gf(rows, sub, mul, inv):
    M = [list(r) for r in rows]
    nr, nc = len(M), len(M[0])
    rk = 0
    for col in range(nc):
        piv = -1
        for r in range(rk, nr):
            if M[r][col] != 0:
                piv = r
                break
        if piv < 0:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = inv[M[rk][col]]
        M[rk] = [mul[x][iv] for x in M[rk]]
        for r in range(rk + 1, nr):
            f = M[r][col]
            if f:
                M[r] = [sub[M[r][c]][mul[f][M[rk][c]]] for c in range(nc)]
        rk += 1
    return rk


def compute_nullspace_basis(H, q, sub, mul, inv):
    """Compute a (n - r) x n generator matrix G with G * H^T = 0 and full rank n - r."""
    r = len(H)
    n = len(H[0])
    M = [list(row) for row in H]
    piv_cols = []
    rk = 0
    for col in range(n):
        piv = -1
        for row in range(rk, r):
            if M[row][col] != 0:
                piv = row
                break
        if piv < 0:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = inv[M[rk][col]]
        M[rk] = [mul[x][iv] for x in M[rk]]
        for row in range(r):
            if row != rk and M[row][col] != 0:
                f = M[row][col]
                M[row] = [sub[M[row][c]][mul[f][M[rk][c]]] for c in range(n)]
        piv_cols.append(col)
        rk += 1
    free_cols = [c for c in range(n) if c not in piv_cols]
    G = []
    for fc in free_cols:
        cw = [0] * n
        cw[fc] = 1
        for i, pc in enumerate(piv_cols):
            cw[pc] = sub[0][M[i][fc]]
        G.append(cw)
    return G


def check_4general(pts, q, sub, mul, inv):
    """Return (ok, count_checked, first_bad_quad)."""
    seen = set()
    for p in pts:
        t = tuple(p)
        if t in seen:
            return False, 0, ("DUPLICATE", t)
        seen.add(t)
        # Canonical projective normalization: first nonzero entry must be 1
        nz = [x for x in p if x != 0]
        if not nz or nz[0] != 1:
            return False, 0, ("NON_CANONICAL", t)
    cnt = 0
    for c in combinations(range(len(pts)), 4):
        cnt += 1
        if rank_gf([pts[i] for i in c], sub, mul, inv) < 4:
            return False, cnt, c
    return True, cnt, None


def check_completeness(N, q, pts, add, mul, inv):
    r = N + 1
    qpow = [1]
    for _ in range(r):
        qpow.append(qpow[-1] * q)
    offset = []
    P = 0
    for lead in range(r):
        offset.append(P)
        P += qpow[r - 1 - lead]

    def norm_id(v):
        lead = 0
        while lead < r and v[lead] == 0:
            lead += 1
        if lead == r:
            return -1
        iv = inv[v[lead]]
        idx = 0
        if iv == 1:
            for k in range(lead + 1, r):
                idx = idx * q + v[k]
        else:
            mrow = mul[iv]
            for k in range(lead + 1, r):
                idx = idx * q + mrow[v[k]]
        return offset[lead] + idx

    covered = bytearray(P)
    for p in pts:
        covered[norm_id(p)] = 1
    n = len(pts)
    for i in range(n):
        va = pts[i]
        for j in range(i + 1, n):
            vb = pts[j]
            for b in range(1, q):
                mb = mul[b]
                tmp = [add[va[k]][mb[vb[k]]] for k in range(r)]
                covered[norm_id(tmp)] = 1
                for l in range(j + 1, n):
                    vc = pts[l]
                    for g in range(1, q):
                        mg = mul[g]
                        z = [add[tmp[k]][mg[vc[k]]] for k in range(r)]
                        covered[norm_id(z)] = 1
    return P, P - sum(covered)


def main():
    index_path = ROOT / "codes" / "index.json"
    idx = json.loads(index_path.read_text())
    gf_cache = {}

    print("=== Independent Verification of Release 156: 4-General Sets & Distance-5 Linear Codes ===")
    for entry in idx["constructions"]:
        data = json.loads((ROOT / entry["file"]).read_text())
        N, q, n, k, r = data["N"], data["q"], data["n"], data["k"], data["r"]
        assert r == N + 1 and k == n - r and data["d"] == 5
        assert entry["n"] == n and entry["k"] == k and entry["r"] == r

        if q not in gf_cache:
            gf_cache[q] = build_and_verify_gf(q)
        add, sub, mul, inv = gf_cache[q]

        pts = data["points"]
        H = data["parity_check_matrix_H"]
        assert len(pts) == n
        assert len(H) == r and all(len(row) == n for row in H)
        for j in range(n):
            assert [H[row][j] for row in range(r)] == pts[j], "H columns must equal points"

        # 1. Full spanning rank
        rk = rank_gf(pts, sub, mul, inv)
        assert rk == r == data["full_rank"], f"Rank mismatch: {rk} vs {r}"

        # 2. Exhaustive 4-column linear independence (no 4 coplanar => d >= 5)
        ok4, cnt4, bad4 = check_4general(pts, q, sub, mul, inv)
        assert ok4, f"4-general check FAILED on {entry['key']}: {bad4}"
        assert cnt4 == data["quadruples_verified"] == entry["quadruples_verified"]

        # 3. Verify explicit weight-5 codeword in ker(H) (proving d == 5)
        w5 = data["explicit_weight5_codeword"]
        supp = w5["support_0based"]
        coeffs = w5["coefficients"]
        assert len(supp) == 5 and len(set(supp)) == 5 and all(c != 0 for c in coeffs)
        for row in range(r):
            acc = 0
            for idx_col, coeff in zip(supp, coeffs):
                acc = add[acc][mul[coeff][H[row][idx_col]]]
            assert acc == 0, f"Weight-5 codeword syndrome nonzero at row {row}"

        # 4. Verify generator matrix G satisfies G * H^T = 0 and rank(G) = k
        G = compute_nullspace_basis(H, q, sub, mul, inv)
        assert len(G) == k and rank_gf(G, sub, mul, inv) == k
        for cw in G:
            for row in range(r):
                acc = 0
                for j in range(n):
                    acc = add[acc][mul[cw[j]][H[row][j]]]
                assert acc == 0, "G * H^T != 0"

        # 5. Verify exact completeness in PG(N, q)
        P, uncov = check_completeness(N, q, pts, add, mul, inv)
        assert P == data["projective_space_size"] == entry["projective_space_size"]
        assert uncov == data["uncovered_external_points"] == entry["uncovered_external_points"]
        assert (uncov == 0) == data["is_complete_4general"] == entry["is_complete_4general"]

        # 6. Verify listed shortened codes retain full rank r and d >= 5
        for sh in data["shortened_codes"]:
            sn = sh["n"]
            sub_pts = pts[:sn]
            assert rank_gf(sub_pts, sub, mul, inv) == r
            ok_sh, _, _ = check_4general(sub_pts, q, sub, mul, inv)
            assert ok_sh, f"Shortened [{sn},{sn-r},5]_{q} failed"

        # 7. Dual fail-closed mutation controls (MUST FAIL)
        # Mutation A: replace last point with canonical(pts[0] + pts[1] + pts[2]) -> forced coplanar 4-tuple
        mut_coplanar = [list(p) for p in pts]
        comb = [add[add[pts[0][c]][pts[1][c]]][pts[2][c]] for c in range(r)]
        lead = next(i for i, v in enumerate(comb) if v != 0)
        iv = inv[comb[lead]]
        comb = [mul[x][iv] for x in comb]
        mut_coplanar[-1] = comb
        ok_mut_a, _, _ = check_4general(mut_coplanar, q, sub, mul, inv)
        assert not ok_mut_a, "Mutation control A (coplanar injection) failed to reject!"

        # Mutation B: duplicate first point onto last slot -> forced collinear/duplicate failure
        mut_dup = [list(p) for p in pts]
        mut_dup[-1] = list(pts[0])
        ok_mut_b, _, _ = check_4general(mut_dup, q, sub, mul, inv)
        assert not ok_mut_b, "Mutation control B (duplicate point) failed to reject!"

        print(
            f"[PASS] {entry['space']} -> {entry['code_parameters']} ({entry['oa_parameters']}): "
            f"rank={rk}, C({n},4)={cnt4} ALL rank-4, explicit w=5 verified, "
            f"complete={uncov==0} (uncovered={uncov}/{P}), 2/2 mutation controls rejected"
        )

    print("ALL VERIFICATIONS AND MUTATION CONTROLS PASSED.")


if __name__ == "__main__":
    main()
