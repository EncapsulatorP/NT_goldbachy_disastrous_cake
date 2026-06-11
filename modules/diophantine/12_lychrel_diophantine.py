"""
12) Lychrel numbers from primitive root anticomplements in base-p Diophantine expansions.

A 'primitive antiprimitive' triple (g, p-g, g^{-1} mod p) is formed from a primitive root g
mod prime p.  The three components are encoded as base-p multi-digit integers (seeds):

  root||anticomp           = g * p + (p - g)              [2-digit base-p]
  root||inverse            = g * p + g^{-1} mod p          [2-digit base-p]
  anticomp||inverse        = (p-g) * p + g^{-1} mod p      [2-digit base-p]
  root||anticomp||inverse  = g*p^2 + (p-g)*p + g^{-1}     [3-digit base-p]

The Lychrel iteration runs in base p (the Diophantine expansion base):

    n  ->  n + reverse_base_p(n)

Stops when a palindrome is reached in base p or max_steps exceeded.  Each step is
annotated with: p-adic valuation, primality, and discrete log mod p (for p <= 10000).

Usage:
  python modules/diophantine/12_lychrel_diophantine.py --p 7 --g 3
  python modules/diophantine/12_lychrel_diophantine.py --p 13 --find-root --steps 200 --verbose
  python modules/diophantine/12_lychrel_diophantine.py --p 7 --g 3 --extra 196
  python modules/diophantine/12_lychrel_diophantine.py --p 31 --find-root --steps 1000 --verbose
  python modules/diophantine/12_lychrel_diophantine.py --p 97 --find-root --steps 2000
"""

from __future__ import annotations

import argparse


# ---------------------------------------------------------------------------
# Number-theory helpers
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def distinct_prime_factors(n: int) -> list[int]:
    factors: list[int] = []
    x = n
    d = 2
    while d * d <= x:
        if x % d == 0:
            factors.append(d)
            while x % d == 0:
                x //= d
        d += 1 if d == 2 else 2
    if x > 1:
        factors.append(x)
    return factors


def is_primitive_root(g: int, p: int) -> bool:
    if not (1 <= g < p):
        return False
    phi = p - 1
    for q in distinct_prime_factors(phi):
        if pow(g, phi // q, p) == 1:
            return False
    return True


def find_primitive_root(p: int) -> int:
    for g in range(2, p):
        if is_primitive_root(g, p):
            return g
    raise ValueError(f"No primitive root found mod {p}")


def discrete_log(target: int, g: int, p: int) -> int | None:
    """Brute-force discrete log of target base g mod p. Returns None when p > 10_000."""
    if p > 10_000:
        return None
    t = target % p
    if t == 0:
        return None
    cur = 1
    for k in range(p - 1):
        if cur == t:
            return k
        cur = cur * g % p
    return None


def v_p(n: int, p: int) -> int:
    """p-adic valuation; returns -1 as sentinel for n=0."""
    if n == 0:
        return -1
    x = abs(n)
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


# ---------------------------------------------------------------------------
# Base-b Diophantine expansion helpers
# ---------------------------------------------------------------------------

def digits_base(n: int, b: int) -> list[int]:
    """Digits of n in base b, most-significant first."""
    if n == 0:
        return [0]
    d: list[int] = []
    while n > 0:
        d.append(n % b)
        n //= b
    d.reverse()
    return d


def reverse_base(n: int, b: int) -> int:
    """Integer whose base-b digits are the reversal of n's."""
    d = digits_base(n, b)
    d.reverse()
    v = 0
    for digit in d:
        v = v * b + digit
    return v


def is_palindrome_base(n: int, b: int) -> bool:
    d = digits_base(n, b)
    return d == d[::-1]


def lychrel_trajectory(n: int, b: int, max_steps: int) -> list[tuple[int, bool]]:
    """
    Base-b Lychrel iteration from n.  Returns list of (value, is_palindrome_in_base_b),
    including the initial value.  Stops early on first palindrome.
    """
    path: list[tuple[int, bool]] = [(n, is_palindrome_base(n, b))]
    for _ in range(max_steps):
        current, is_pal = path[-1]
        if is_pal:
            break
        nxt = current + reverse_base(current, b)
        path.append((nxt, is_palindrome_base(nxt, b)))
    return path


# ---------------------------------------------------------------------------
# Primitive antiprimitive seed construction
# ---------------------------------------------------------------------------

def build_seeds(g: int, p: int) -> dict[str, int]:
    """
    Encode the primitive antiprimitive triple as base-p multi-digit integers.

    Single-digit values (< p) are trivially palindromes so we always form
    at least 2-digit concatenations.  All digit values lie in [1, p-1] so
    there are no leading-zero ambiguities.
    """
    g_anti = p - g              # additive anticomplement, in (0, p)
    g_inv = pow(g, p - 2, p)   # multiplicative inverse via Fermat's little theorem
    return {
        "root||anticomp":          g * p + g_anti,
        "root||inverse":           g * p + g_inv,
        "anticomp||inverse":       g_anti * p + g_inv,
        "root||anticomp||inverse": g * p * p + g_anti * p + g_inv,
    }


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def _base_repr(n: int, b: int) -> str:
    return "".join(str(d) for d in digits_base(n, b))


def _step_annotation(n: int, b: int, g: int, p: int) -> str:
    parts: list[str] = []
    vp = v_p(n, p)
    parts.append(f"v_{p}={vp}" if vp >= 0 else f"v_{p}=inf")
    if is_prime(n):
        parts.append("prime")
    dlog = discrete_log(n, g, p)
    if dlog is not None:
        parts.append(f"dlog_g={dlog}")
    return "[" + ", ".join(parts) + "]"


def report_seed(
    label: str, n: int, b: int, g: int, p: int, max_steps: int, verbose: bool
) -> None:
    path = lychrel_trajectory(n, b, max_steps)
    steps_taken = len(path) - 1
    _, final_pal = path[-1]

    if final_pal and steps_taken == 0:
        outcome = "already a palindrome (step 0)"
    elif final_pal:
        outcome = f"palindrome at step {steps_taken}"
    else:
        outcome = f"Lychrel candidate — no palindrome in {max_steps} steps"

    print(f"\n  [{label}]")
    print(f"    seed:    {n}  (base-{b}: {_base_repr(n, b)})")
    print(f"    outcome: {outcome}")

    if verbose:
        for i, (val, is_pal) in enumerate(path):
            ann = _step_annotation(val, b, g, p)
            pal_mark = "  <-- palindrome" if is_pal else ""
            print(f"      step {i:4d}: {val:>25d}  [{_base_repr(val, b)}]  {ann}{pal_mark}")
    elif steps_taken > 0:
        print(f"    {path[0][0]}  ->  (step {steps_taken})  {path[-1][0]}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Lychrel numbers from primitive root anticomplements in base-p Diophantine expansions"
    )
    parser.add_argument(
        "--p", type=int, required=True,
        help="Prime modulus (also the Diophantine expansion base)"
    )
    parser.add_argument(
        "--g", type=int, default=None,
        help="Primitive root mod p"
    )
    parser.add_argument(
        "--find-root", action="store_true",
        help="Auto-find the smallest primitive root mod p"
    )
    parser.add_argument(
        "--extra", type=int, default=None,
        help="Additional seed value to test (e.g. the classic Lychrel candidate 196)"
    )
    parser.add_argument(
        "--steps", type=int, default=500,
        help="Maximum Lychrel iteration steps per seed (default 500)"
    )
    parser.add_argument(
        "--verbose", action="store_true",
        help="Print full step-by-step trajectory with NT annotations"
    )
    args = parser.parse_args()

    if not is_prime(args.p):
        parser.error(f"{args.p} is not prime")
    p = args.p

    if args.find_root:
        g = find_primitive_root(p)
        print(f"Smallest primitive root mod {p}: g = {g}")
    elif args.g is not None:
        g = args.g
        if not is_primitive_root(g, p):
            parser.error(f"{g} is not a primitive root mod {p}")
    else:
        parser.error("Provide --g <root> or --find-root")

    g_anti = p - g
    g_inv = pow(g, p - 2, p)

    print(f"\nPrimitive antiprimitive triple  (p={p}, g={g}):")
    print(f"  root      g         = {g}")
    print(f"  anticomp  p - g     = {g_anti}")
    print(f"  inverse   g^(-1) %p = {g_inv}  (check: {g} * {g_inv} mod {p} = {g * g_inv % p})")
    print(f"\nDiophantine expansion base: {p}")
    print(f"Lychrel max steps per seed: {args.steps}")
    print(f"\nSeeds (base-{p} encodings of the triple):")

    seeds = build_seeds(g, p)
    for label, n in seeds.items():
        report_seed(label, n, b=p, g=g, p=p, max_steps=args.steps, verbose=args.verbose)

    if args.extra is not None:
        print(f"\nExtra seed:")
        report_seed("user_extra", args.extra, b=p, g=g, p=p, max_steps=args.steps, verbose=args.verbose)


if __name__ == "__main__":
    main()
