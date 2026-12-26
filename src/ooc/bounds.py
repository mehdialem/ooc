"""Upper bounds on the size of optical orthogonal codes.

Alem-Karladani & Salehi (2010), Eq. (1), after Chung, Salehi & Wei (1989)
and Chung & Kumar (1990).

Let Phi(n, w, lambda_a, lambda_c) be the largest number of codewords of an
(n, w, lambda_a, lambda_c)-OOC. Relaxing a constraint can only enlarge the
code, so with lambda = max(lambda_a, lambda_c)

    Phi(n, w, lambda_a, lambda_c) <= Phi(n, w, lambda) <= J(n, w, lambda),

where J is the Johnson bound

    J(n, w, lambda) = floor( 1/w * floor( (n-1)/(w-1) * floor( (n-2)/(w-2) *
                      ... * floor( (n-lambda)/(w-lambda) ) ... ) ) ).
"""

from __future__ import annotations


def johnson_bound(n: int, w: int, lambda_a: int, lambda_c: int | None = None) -> int:
    """Johnson bound on the number of codewords of an (n, w, lambda_a, lambda_c)-OOC.

    When lambda_a and lambda_c differ the bound for lambda = max(lambda_a,
    lambda_c) is returned. Omit lambda_c for lambda_a = lambda_c.

    Needs 1 <= lambda < w <= n: with lambda >= w the correlation constraints
    hold for every sequence and the formula does not apply.

    >>> johnson_bound(13, 3, 1)       # the (13, 3, 1)-OOC of Section I has 2 codewords
    2
    >>> johnson_bound(19, 5, 2)       # Eq. (13) reaches it with 4 codewords
    4
    >>> johnson_bound(16, 4, 1, 2)    # uses lambda = 2
    8
    """
    lam = lambda_a if lambda_c is None else max(lambda_a, lambda_c)
    if not 1 <= w <= n:
        raise ValueError(f"need 1 <= w <= n, got n={n}, w={w}")
    if not 1 <= lam < w:
        raise ValueError(
            f"need 1 <= max(lambda_a, lambda_c) < w, got lambda={lam}, w={w}"
        )
    # Evaluate the nested floors from the inside out:
    # x = floor((n-lambda)/(w-lambda)), then x = floor((n-i)/(w-i) * x) for
    # i = lambda-1, ..., 1, and finally floor(x / w).
    x = 1
    for i in range(lam, 0, -1):
        x = (n - i) * x // (w - i)
    return x // w
