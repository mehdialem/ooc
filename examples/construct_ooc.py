"""Construct an (n, w, lambda_a, lambda_c) optical orthogonal code in one call.

Runs the whole pipeline (partition, autocorrelation filter, removal of cyclic
shifts, cross-correlation table, maximum clique search) and prints the resulting code.

Usage:
    python examples/construct_ooc.py N W LAMBDA_A LAMBDA_C [--time-limit SECONDS] [--binary]

Examples:
    python examples/construct_ooc.py 19 5 2 2
    python examples/construct_ooc.py 16 4 1 2 --binary
    python examples/construct_ooc.py 31 5 2 2 --time-limit 60
"""

import argparse
import time

from ooc import construct_ooc


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Construct an (n, w, lambda_a, lambda_c) optical orthogonal code."
    )
    parser.add_argument("n", type=int, help="code length")
    parser.add_argument("w", type=int, help="code weight")
    parser.add_argument("lambda_a", type=int, help="autocorrelation constraint")
    parser.add_argument("lambda_c", type=int, help="cross-correlation constraint")
    parser.add_argument(
        "-t", "--time-limit", type=float, default=None, metavar="SECONDS",
        help="stop the clique search after this many seconds and return the best code so far "
             "(default: no limit)",
    )
    parser.add_argument(
        "-b", "--binary", action="store_true", help="also print the codewords as 0-1 strings"
    )
    args = parser.parse_args()
    if not 1 <= args.w <= args.n:
        parser.error("need 1 <= w <= n")
    if not (1 <= args.lambda_a < args.w and 1 <= args.lambda_c < args.w):
        parser.error("need 1 <= lambda_a, lambda_c < w (with lambda >= w there is no constraint)")
    if args.time_limit is not None and args.time_limit < 0:
        parser.error("time limit must be non-negative")

    start = time.perf_counter()
    try:
        ooc = construct_ooc(args.n, args.w, args.lambda_a, args.lambda_c, time_limit=args.time_limit)
    except ValueError as e:
        parser.error(str(e))
    elapsed = time.perf_counter() - start

    print(ooc)
    print(f"Size:                      {ooc.size}")
    print(f"Johnson bound:             {ooc.johnson_bound}")
    if ooc.proven_optimal:
        status = "optimal (exhaustive search)"
    else:
        status = "not proven optimal (time limit reached)"
    print(f"Status:                    {status}")
    print(f"Valid:                     {ooc.is_valid()}")
    print(f"Max autocorrelation:       {ooc.max_autocorrelation}")
    print(f"Max cross-correlation:     {ooc.max_cross_correlation}")
    print(f"Time:                      {elapsed:.2f} s")
    if args.binary:
        print()
        for bits in ooc.binary():
            print(bits)


if __name__ == "__main__":
    main()
