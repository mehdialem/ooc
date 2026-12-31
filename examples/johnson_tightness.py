"""Compare the size of optimal OOCs with the Johnson bound.

The Johnson bound is an upper limit on the number of codewords. It is tight
when some code reaches it, but for some parameters no such code exists. Then
only an exhaustive search can show that a smaller code is optimal.

For each set of parameters this script constructs an optimal code and prints
its size, the bound and the codewords. The searches have no time limit, so
every code is proven optimal. The whole script takes a few seconds.

Usage:
    python examples/johnson_tightness.py
"""

from ooc import construct_ooc

# (n, w, lambda), with lambda_a = lambda_c = lambda. Similar parameters are
# listed together: a small change of n can decide whether the bound is tight.
CASES = [
    (13, 3, 1),
    (14, 3, 1),
    (19, 3, 1),
    (20, 3, 1),
    (25, 4, 1),
    (26, 4, 1),
    (41, 5, 1),
    (42, 5, 1),
    (17, 5, 2),
    (18, 5, 2),
    (24, 5, 2),
]


def main() -> None:
    print(f"{'(n, w, lambda)':<16}{'size':>4}{'bound':>7}  {'tight':<7}codewords")
    for n, w, lam in CASES:
        ooc = construct_ooc(n, w, lam)
        assert ooc.is_valid() and ooc.proven_optimal
        tight = "yes" if ooc.size == ooc.johnson_bound else "no"
        codewords = " ".join("{" + ",".join(map(str, c)) + "}" for c in ooc)
        print(f"{f'({n}, {w}, {lam})':<16}{ooc.size:>4}{ooc.johnson_bound:>7}  {tight:<7}{codewords}")


if __name__ == "__main__":
    main()
