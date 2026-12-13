# Explicit 4-General Sets in PG(6, 5), PG(4, 9), and PG(4, 7): New Distance-5 Linear Codes and Strength-4 Orthogonal Arrays

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25150070.svg)](https://doi.org/10.5281/zenodo.25150070)

## Overview

A **$4$-general set** (or $m_3$-cap) in the finite projective space $\mathrm{PG}(N, q)$ is a set $S$ of $n$ points spanning $\mathrm{PG}(N, q)$ such that **no four points of $S$ are coplanar**. By standard coding-theoretic duality, an $n$-point $4$-general set in $\mathrm{PG}(N, q)$ is equivalent to:

1. The columns of an $(N + 1) \times n$ parity-check matrix $H$ over $\mathbb{F}_q$ of a projective **$[n, n - (N + 1), \ge 5]_q$ linear code** $C = \ker(H)$, and
2. A linear **strength-$4$ orthogonal array** $\mathrm{OA}(q^{N+1}, n, q, 4)$ of index $q^{N-3}$ formed by the codewords of the dual code $C^\perp = \mathrm{rowspan}(H)$.

This release provides three explicit, independently verified projective parity-check matrices improving five live entries in Markus Grassl's *Bounds on the Minimum Distance of Linear Codes* (`codetables.de`, snapshot 2026-12-13):

- **$\mathrm{PG}(6, 5)$ ($n = 46$):** An explicit $46$-point complete $4$-general set yielding a **$[46, 39, 5]_5$** linear code (and shortened **$[45, 38, 5]_5$**) and **$\mathrm{OA}(5^7, 46, 5, 4)$**, establishing **$m_3(6, 5) \ge 46$** and improving the live `codetables.de` lower bound of $44$ (Edel & Bierbrauer `EB3`) by **$+2$**.
- **$\mathrm{PG}(4, 9)$ ($n = 21$):** An explicit $21$-point complete $4$-general set yielding an Almost-MDS **$[21, 16, 5]_9$** linear code and **$\mathrm{OA}(9^5, 21, 9, 4)$**, establishing **$m_3(4, 9) \ge 21$** and improving the live `codetables.de` lower bound of $20$ (Yves Edel `Ed`) by **$+1$**.
- **$\mathrm{PG}(4, 7)$ ($n = 20$):** An explicit $20$-point complete $4$-general set yielding an Almost-MDS **$[20, 15, 5]_7$** linear code (and shortened **$[19, 14, 5]_7$**) and **$\mathrm{OA}(7^5, 20, 7, 4)$**, improving the live `codetables.de` lower bound of $18$ (Yves Edel `Ed2`) by **$+2$** and matching the Almost-MDS length $20$ previously constructed by De Boer (1996, *Designs, Codes and Cryptography* 9:143–155, which is not currently listed on `codetables.de`).

No claim of global optimality is made; upper bounds on $m_3(N, q)$ remain open for all three spaces.

## Verified Metrics and Live Prior-Art Comparison

All values below are generated programmatically from [`codes/index.json`](codes/index.json) and independently checked against live `codetables.de` bounds (accessed 2026-12-13):

| Space | Linear Code | Strength-4 OA | This Release ($n$) | Live `codetables.de` LB ($d=5$) | Live `codetables.de` UB ($d=5$) | $\Delta$ vs `codetables.de` | $\binom{n}{4}$ Checked | Completeness in $\mathrm{PG}(N,q)$ |
|---|---|---|---:|---:|---:|---:|---:|---|
| `PG(6, 5)` | `[46, 39, 5]_5` | `OA(5^7, 46, 5, 4)` | **46** | 44 | 98 | **+2** | 163,185 | Complete |
| `PG(4, 9)` | `[21, 16, 5]_9` | `OA(9^5, 21, 9, 4)` | **21** | 20 | 43 | **+1** | 5,985 | Complete |
| `PG(4, 7)` | `[20, 15, 5]_7` | `OA(7^5, 20, 7, 4)` | **20** | 18 | 30 | **+2** | 4,845 | Complete |

### Induced Shortened Code Improvements on `codetables.de`

Deleting the final coordinate of the $[46, 39, 5]_5$ and $[20, 15, 5]_7$ codes yields two additional distance-$5$ codes closing live `codetables.de` $4\text{--}5$ gaps:

| Shortened Code | Derivation | Live `codetables.de` Bounds ($d$) | Verified $d$ |
|---|---|---|---|
| `[45, 38, 5]_5` | Shortening of `[46, 39, 5]_5` | `4–5` | **5** (closes gap to upper bound) |
| `[19, 14, 5]_7` | Shortening of `[20, 15, 5]_7` | `4–5` | **5** (closes gap to upper bound) |

*(Note: For $\mathrm{PG}(4, 7)$, De Boer (1996) previously constructed an explicit Almost-MDS $[20, 15, 5]_7$ code; our $[20, 15, 5]_7$ witness improves live `codetables.de` from $18$ to $20$ and matches De Boer's length $20$. For $\mathrm{PG}(6, 5)$ and $\mathrm{PG}(4, 9)$, the $[46, 39, 5]_5$, $[45, 38, 5]_5$, and $[21, 16, 5]_9$ codes improve the best listed lower bounds.)*

## Field Conventions

- **$\mathbb{F}_5$ and $\mathbb{F}_7$:** Prime fields $\mathbb{Z}/5\mathbb{Z}$ and $\mathbb{Z}/7\mathbb{Z}$ with elements $\{0, \dots, q-1\}$.
- **$\mathbb{F}_9$:** Constructed as $\mathbb{F}_3[\omega]/(\omega^2 + \omega + 2)$ (so $\omega^2 = 2\omega + 1$). Integers $a \in \{0, \dots, 8\}$ encode $a = a_0 + 3 a_1 \leftrightarrow a_0 + a_1 \omega$ with $a_0, a_1 \in \mathbb{F}_3$.

## Independent Verification

### 1. Zero-Dependency Python Verifier

Run the standalone Python verifier (requires only Python 3 standard library):

```bash
python3 verify_4general_codes.py
```

The verifier independently checks:
1. All finite-field axioms for $\mathbb{F}_5$, $\mathbb{F}_7$, and $\mathbb{F}_9 = \mathbb{F}_3[\omega]/(\omega^2 + \omega + 2)$.
2. Canonical projective normalization and distinctness of all $n$ columns of $H$.
3. Full spanning rank $\mathrm{rank}_{\mathbb{F}_q}(H) = N + 1$.
4. **Exhaustive $\binom{n}{4}$ rank-$4$ verification** of every quadruple of columns ($163{,}185$ quadruples for $\mathrm{PG}(6,5)$, $5{,}985$ for $\mathrm{PG}(4,9)$, and $4{,}845$ for $\mathrm{PG}(4,7)$), proving no four points are coplanar and $d(C) \ge 5$.
5. Explicit weight-$5$ codewords in $\ker(H)$, proving $d(C) = 5$ tightly.
6. Exact completeness across all $(q^{N+1} - 1)/(q - 1)$ points of $\mathrm{PG}(N, q)$ ($19{,}531$, $7{,}381$, and $2{,}801$ points respectively).
7. Generator matrix orthogonality $G H^T = 0$ and shortened $[45, 38, 5]_5$ and $[19, 14, 5]_7$ codes.
8. Two fail-closed mutation controls (coplanar $4$-tuple injection and duplicate-point injection), verifying both are rejected.

### 2. Independent Magma Script

```bash
magma verify_magma.m
```

Constructs each linear code directly over `GF(5)`, `ext<GF(3) | x^2 + x + 2>`, and `GF(7)` from the explicit parity-check matrices and asserts `Length(C)`, `Dimension(C)`, and `MinimumDistance(C) eq 5` (including the shortened codes).

## Repository Contents

- [`codes/index.json`](codes/index.json) — Master index of parameters, exact verified counts, and live `codetables.de` baselines.
- [`codes/pg6_5_n46.json`](codes/pg6_5_n46.json) — Explicit $7 \times 46$ parity-check matrix and $46$-point complete $4$-general set in $\mathrm{PG}(6, 5)$.
- [`codes/pg4_9_n21.json`](codes/pg4_9_n21.json) — Explicit $5 \times 21$ parity-check matrix and $21$-point complete $4$-general set in $\mathrm{PG}(4, 9)$.
- [`codes/pg4_7_n20.json`](codes/pg4_7_n20.json) — Explicit $5 \times 20$ parity-check matrix and $20$-point complete $4$-general set in $\mathrm{PG}(4, 7)$.
- [`verify_4general_codes.py`](verify_4general_codes.py) — Standalone zero-dependency Python verifier.
- [`verify_magma.m`](verify_magma.m) — Standalone Magma verification script.
- [`SHA256SUMS`](SHA256SUMS) — Cryptographic checksums for all bundle files.

## References

1. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, online database at `https://www.codetables.de` (accessed 2026-12-13).
2. Y. Edel and J. Bierbrauer, *Recursive constructions for large caps*, Bulletin of the Belgian Mathematical Society 6 (1999), 249–258, and stored `EB3` / `Ed` / `Ed2` distance-$5$ constructions listed in `codetables.de`.
3. M. A. de Boer, *Almost MDS codes*, Designs, Codes and Cryptography 9 (1996), 143–155.
4. F. Pavese, *On 4-general sets in finite projective spaces*, Journal of Algebraic Combinatorics (2025), arXiv:2305.13838.
5. L. Lu, R. Yang, Q. Fu, and H. Song, *The climb problem for 4-general sets in $\mathrm{PG}(n, 4)$*, arXiv:2610.03272 (2026).

## License

Released under the MIT License; see [`LICENSE`](LICENSE).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T09:40:04Z`
- **Strongest Prior Published Record Checked:** codetables.de (Grassl, accessed 2026-12-13): [44,37,5]_5 (Edel–Bierbrauer EB3) so m_3(6,5)>=44, with [46,39]_5 and [45,38]_5 at d=4 (upper bound 5); [20,15,5]_9 (Edel) so m_3(4,9)>=20, with [21,16]_9 at d=4; [20,15]_7 and [19,14]_7 at d=4 on codetables, though De Boer (DCC 9, 1996) reportedly already gave an AMDS [20,15,5]_7. The README discloses this and claims only to match it for q=7.
- **Live External Sources Checked:**
  - https://www.codetables.de/BKLC/BKLC.php?q=5&n=46&k=39 (live: d 4-5, Ed2)
  - https://www.codetables.de/BKLC/BKLC.php?q=5&n=45&k=38 (live: d 4-5)
  - https://www.codetables.de/BKLC/BKLC.php?q=5&n=44&k=37 (live: d=5, EB3)
  - https://www.codetables.de/BKLC/BKLC.php?q=9&n=21&k=16 (live: d 4-5)
  - https://www.codetables.de/BKLC/BKLC.php?q=7&n=20&k=15 (live: d 4-5)
  - https://www.codetables.de/BKLC/BKLC.php?q=7&n=19&k=14 (live: d 4-5)
  - https://arxiv.org/abs/2305.13838 (Pavese, On 4-general sets in finite projective spaces)
  - https://arxiv.org/abs/2610.03272 (Climb problem for 4-general sets in PG(n,4))
<!-- VERIFYHASH_PRIOR_ART_END -->
