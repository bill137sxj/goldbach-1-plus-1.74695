"""Directed bounds for the factor-restricted Goldbach estimate.

Run with Python 3.10 or later using only the standard library. All bounds
use integers or fractions. The sieve estimates of Runbo Li and Slava Chan
are inputs. The four-weight calculation also assumes a bound on the full
four-mark region discussed in the note.
"""
import argparse
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from math import ceil, factorial, floor, prod

SCALE = 10**15
HALF = F(1, 2)
A = F(100, 1149)
H = F(50, 309)
C = F(25, 128)
G = HALF - 3 * A
E = F(57, 224)
T = F(59, 200)
K = F(8452171, 1250000)
EDGES = (A, H, C, G, T, F(1))


def ceildiv(top, bottom):
    return -(-top // bottom)


def log_upper(x):
    """Upper endpoint for 2*atanh((x-1)/(x+1)), with a geometric tail."""
    assert 1 <= x <= 3
    z = (x - 1) / (x + 1)
    partial = sum(z**(2*j + 1) / (2*j + 1) for j in range(28))
    return 2 * (partial + z**57 / (57 * (1 - z*z)))


def fixed_log_bounds(x):
    """Return integer lower and upper endpoints for SCALE * log(x)."""
    assert 1 <= x <= 3
    z = (x - 1) / (x + 1)
    lower_power, upper_power = floor(z * SCALE), ceil(z * SCALE)
    square_lower = lower_power**2 // SCALE
    square_upper = ceildiv(upper_power**2, SCALE)
    lower = upper = 0
    for j in range(26):
        lower += 2 * lower_power // (2*j + 1)
        upper += ceildiv(2 * upper_power, 2*j + 1)
        lower_power = lower_power * square_lower // SCALE
        upper_power = ceildiv(upper_power * square_upper, SCALE)
    return lower, upper + ceildiv(4 * upper_power, 53)


def factor_weight(counts, variant):
    i, j, k, m, _ = counts
    if variant == "seven":
        return (6 + int(i == 0) - 4*(i + j) - 3*k - 2*m
                + i*(i - 1) + 2*i*j + i*k)
    if variant == "four":
        extra = max(i - 2, 0)
        return (3 + int(i == 0) - 2*(i + j + k) - m
                + i*(i - 1)//2 + i*(j + k) - extra*(j + k))
    raise ValueError(variant)


def feasible_patterns():
    """Band multiplicities of rank at least three with positive simplex volume."""
    def visit(counts, lower_sum, upper_sum):
        band = len(counts)
        if band == len(EDGES) - 1:
            if sum(counts) >= 3 and lower_sum < 1 < upper_sum:
                yield counts
            return
        for n in range(1 + floor((1 - lower_sum) / EDGES[band])):
            yield from visit(counts + (n,), lower_sum + n*EDGES[band],
                             upper_sum + n*EDGES[band + 1])
    return visit((), F(0), F(0))


def polynomial_product(left, right):
    """Convolve nonnegative arrays using integer packing, rounding upward."""
    start_left, lhs = left
    start_right, rhs = right
    # Every coefficient of the product is at most this product of sums.
    byte_width = max(1, ((sum(lhs) * sum(rhs)).bit_length() + 7) // 8)

    def pack(coefficients):
        digits = b"".join(x.to_bytes(byte_width, "little") for x in coefficients)
        return int.from_bytes(digits, "little")

    size = len(lhs) + len(rhs) - 1
    data = memoryview((pack(lhs) * pack(rhs)).to_bytes(byte_width * size, "little"))
    rounded = [
        ceildiv(int.from_bytes(data[i:i + byte_width], "little"), SCALE)
        for i in range(0, len(data), byte_width)
    ]
    return start_left + start_right, rounded


def mass_bounds(grid, variants):
    """Upper endpoints for the excess integrals, grouped by weight and rank."""
    bins = []
    for low, high in zip(EDGES, EDGES[1:]):
        first, stop = floor(grid * low), ceil(grid * high)
        coefficients = []
        for j in range(first, stop):
            left = max(F(j, grid), low)
            right = min(F(j + 1, grid), high)
            coefficients.append(ceil(SCALE * (right - left) / left))
        bins.append((first, coefficients))

    @cache
    def prefix(slots):
        if len(slots) == 1:
            return bins[slots[0]]
        return polynomial_product(prefix(slots[:-1]), bins[slots[-1]])

    totals = {v: F(0) for v in variants}
    ranks = {v: {} for v in variants}
    for counts in feasible_patterns():
        charges = {v: max(0, factor_weight(counts, v)) for v in variants}
        if not any(charges.values()):
            continue
        slots = tuple(i for i, n in enumerate(counts) for _ in range(n))
        last = slots[-1]
        low, high = EDGES[last:last + 2]
        start, values = prefix(slots[:-1])
        n = len(slots) - 1
        # The missing exponent is in [1-(j+n)/grid, 1-j/grid].
        first = max(start, ceil(grid*(1 - high) - n))
        final = min(start + len(values) - 1, floor(grid*(1 - low)))
        cutoff = ceil(grid * low)
        value = 0
        for j in range(first, final + 1):
            lower_index = grid - j - n
            if lower_index >= cutoff:
                value += ceildiv(values[j - start] * grid, lower_index)
            else:
                value += ceildiv(values[j - start] * low.denominator, low.numerator)
        mass = F(value, SCALE * prod(factorial(c) for c in counts))
        for variant, charge in charges.items():
            if charge:
                term = charge * mass
                totals[variant] += term
                by_rank = ranks[variant]
                by_rank[n + 1] = by_rank.get(n + 1, F(0)) + term
    return totals, ranks


def midpoint_error(length, second_derivative_bound, steps):
    """Ceiling of SCALE times the composite midpoint remainder."""
    return ceil(SCALE * second_derivative_bound * length**3 / (24 * steps**2))


def one_step(s, S, steps):
    """Directed midpoint sums for the one-step upper-sieve improvement."""
    left, right = 1 / S, 1 / s
    assert 2 < s < 3 < S < 4 and F(1, 4) < left < right < HALF
    assert 2 <= S*(1 - right) <= S*(1 - left) <= 4
    assert S / s < 2
    u_width = (right - left) / steps
    v_width = (S - 3) / steps
    base_upper = single_lower = triple_upper = 0
    for j in range(steps):
        mid_index = F(2*j + 1, 2)
        u = left + mid_index * u_width
        v = 3 + mid_index * v_width
        base_upper += ceil(v_width * fixed_log_bounds(v - 2)[1] / (v - 1))
        single_log = fixed_log_bounds(S*(1 - u) - 1)[0]
        single_lower += floor(u_width * single_log / (u*(1 - u)))
        first_log = fixed_log_bounds(S * u)[1]
        second_log = fixed_log_bounds(1 / (s * u))[1]
        triple_upper += ceil(u_width * first_log * second_log / (SCALE * u*u))

    base_upper += midpoint_error(S - 3, 2, steps)
    single_lower -= midpoint_error(right - left, 600, steps)
    triple_upper += midpoint_error(right - left, 4700, steps)
    return (-base_upper + F(single_lower, 2) - K*F(71, 1000)*triple_upper) / SCALE


def marked_gain(cells=96, steps=256):
    """Sum proved savings across fixed subintervals of the marked prime."""
    total = F(0)
    for j in range(cells):
        right = T - (T - E)*j/cells
        left = T - (T - E)*(j + 1)/cells
        s = (HALF - left) / A
        offset = s - F("2.6")
        S = F(round(1000*(F("3.63") - F("1.2")*offset - offset**2)), 1000)
        # Both cutoffs work over the whole subinterval. The Buchstab argument
        # is at least 3*s-3 for every t in [left, right].
        assert (1 - E)/(HALF - E) > 3 and 3*s - 3 > 2
        local_gain = max(F(0), one_step(s, S, steps))
        ratio = right*(HALF - left) / (left*(HALF - right))
        local_mass = F(8 * fixed_log_bounds(ratio)[0], SCALE)
        total += local_mass * local_gain
    return total


def signed_coefficient(variant, gain):
    upper_mark = 8 * log_upper(T*(HALF - E) / (E*(HALF - T))) - gain
    if variant == "seven":
        return (6*F("12.902021") + F("6.533916") - 4*F("10.436523")
                - 2*F("3.311305") - 2*F(".272301") - 2*upper_mark
                - F("2.659313") + 2*F("2.421452") + 2*F("1.382532")
                + F(".960457"))
    if variant == "four":
        return (3*F("12.902021") + F("6.533916") - 2*F("10.436523")
                - F("3.311305") - F(".272301") - upper_mark - F("2.659313")
                + F("2.421452") + F("1.382532") + F(".960457") - F(".183611"))
    raise ValueError(variant)


def directed(x, up=False):
    scale = 10**8
    signed = ceil(x * scale) if up else floor(x * scale)
    whole, frac = divmod(abs(signed), scale)
    return f"{'-' if signed < 0 else ''}{whole}.{frac:08d}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, default=262144,
                        help="number of exponent cells, default 262144")
    args = parser.parse_args()
    if args.grid < 256:
        parser.error("choose a grid of at least 256 cells")

    targets = {"seven": (7, F(".74184"), F(".00007")),
               "four": (4, F(".7353"), F(".00003"))}
    masses, ranks = mass_bounds(args.grid, targets)
    gain = marked_gain()
    print("Saving in marked upper estimate >=", directed(gain))
    for variant, (divisor, b, required_margin) in targets.items():
        for rank in (1, 2):
            for slots in combinations_with_replacement(range(len(EDGES) - 1), rank):
                counts = tuple(slots.count(i) for i in range(len(EDGES) - 1))
                if factor_weight(counts, variant) > divisor:
                    raise ArithmeticError("weight exceeds the bound on rank one or two")
        raw = signed_coefficient(variant, gain)
        lower = (raw - K*masses[variant]) / divisor
        excluded = K * log_upper(1 / b)
        print("Seven-weight result" if variant == "seven"
              else "Four-weight result conditional on the full four-mark upper bound")
        print("  Signed sum coefficient >=", directed(raw))
        print("  Positive excess mass <=", directed(masses[variant], up=True))
        print("  Mass upper bounds by rank",
              {k: directed(x, up=True) for k, x in sorted(ranks[variant].items())})
        print("  Chen coefficient >=", directed(lower))
        print("  b =", b, "excluded <=", directed(excluded, up=True),
              "margin >=", directed(lower - excluded))
        print("  b = 7/10, signed lower coefficient >=",
              directed(lower - K*log_upper(F(10, 7))))
        if variant == "seven":
            higher_mass = sum(x for rank, x in ranks[variant].items() if rank >= 4)
            conditional = (raw - F("18.03") - K*higher_mass)/7 - K*log_upper(F(10, 7))
            print("  Excess mass for ranks four and higher <=", directed(higher_mass, up=True))
            print("  If the weighted triple coefficient is at most 18.03,",
                  "the b = 7/10 margin is >=", directed(conditional))
            if conditional <= F(".00066"):
                raise ArithmeticError("the mesh does not certify the triple criterion")
        if lower - excluded <= required_margin:
            raise ArithmeticError("the mesh does not certify the stated margin")

    x1, x2, x3, y = F(".10"), F(".12"), F(".15"), F(".21")
    assert A < x1 < x2 < x3 < H < y < G and x3 + y > HALF - 2*A


if __name__ == "__main__":
    main()
