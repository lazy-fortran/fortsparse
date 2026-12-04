---
title: ILUTP
---

`sparse_ilutp_t` computes a real incomplete LU factorization with dual
threshold dropping and column pivoting (ILUTP, Saad 1994) for use as a
preconditioner in a Krylov method.

```fortran
use fortsparse, only: sparse_ilutp_t, sparse_ilutp_stats_t
type(sparse_ilutp_t) :: factor
type(sparse_ilutp_stats_t) :: info

call factor%setup(n, row_ptr, columns, values, lower_fill, upper_fill, &
    drop_tolerance, pivot_tolerance, status, host_memory_limit_bytes)
call factor%apply(b, x, status)    ! x = Q U^{-1} L^{-1} b
info = factor%stats()
call factor%free()
```

The input is square one-based CSR with double-precision values. Columns within
a row may be in any order, duplicates are summed, and the input is not
modified. With column permutation \(Q\), the factors satisfy \(A Q \approx L U\).

## Parameters

| Argument | Meaning |
| --- | --- |
| `lower_fill`, `upper_fill` | maximum off-diagonal entries per row of \(L\) and \(U\), largest magnitudes kept |
| `drop_tolerance` \(\tau \in [0, 1]\) | drop multipliers with \(\lvert l_{ij} \rvert \le \tau\) and upper entries with \(\lvert u_{ij} \rvert \le \tau \bar{a}_i\) |
| `pivot_tolerance` \(\pi \in [0, 1]\) | swap in column \(j\) when \(\pi \lvert u_{ij} \rvert > \lvert u_{ii} \rvert\), 0 disables swaps |
| `host_memory_limit_bytes` | cap on the setup payload, 0 unlimited |

\(\bar{a}_i\) is the mean magnitude of the stored entries of row \(i\) of the
input, stored zeros and duplicates included. An exactly zero pivot is replaced
by \((10^{-4} + \tau)\, \bar{a}_i\) and counted in `regularized_pivots`. A
successful setup gives an applicable preconditioner. It says nothing about the
nonsingularity of \(A\).

## Memory

With \(k_L = \min(\mathrm{lower\_fill}, n - 1)\), \(k_U = \min(\mathrm{upper\_fill}, n - 1)\),
\(C(k) = k n - k (k + 1)/2\), index width \(I\) and value width \(R\) bytes, setup
allocates exactly

\[
I \bigl(C(k_L) + C(k_U) + 7n + 2\bigr) + R \bigl(C(k_L) + C(k_U) + 2n\bigr)
\]

bytes and keeps all but \(3 I n\) of them. A positive cap rejects a larger
payload before allocating. Setup frees the previous factors first, so a failure
leaves the object empty and a new setup recovers it. `apply` allocates nothing.
One object must not be applied from two threads at once.

## Provenance

The implementation follows the description in Y. Saad, *Iterative Methods for
Sparse Linear Systems*, 2nd ed., SIAM 2003, sections 10.4.1 and 10.4.4, and
Saad, *ILUT: A dual threshold incomplete LU factorization*, Numer. Linear
Algebra Appl. 1 (1994), [doi:10.1002/nla.1680010405](https://doi.org/10.1002/nla.1680010405).
No SPARSKIT code is used. The record is
[licenses/ilutp-provenance.json](|url|/page/licenses/ilutp-provenance.json).
