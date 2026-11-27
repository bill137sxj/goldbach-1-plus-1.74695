"""Directed fixed-target sieve calculation for Xingjian Su and ChatGPT.

Python 3.10+ with the standard library. The analytic sieve bounds are
inputs. This script certifies the new integrations and arithmetic.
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


def mass_bounds(grid):
    """Upper endpoints for the positive excess and its rank components."""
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

    total = F(0)
    ranks = {}
    for counts in feasible_patterns():
        charge = new_weight(counts)
        if charge <= 0:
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
        term = charge * mass
        total += term
        ranks[n + 1] = ranks.get(n + 1, F(0)) + term
    return total, ranks


def directed(x, up=False):
    scale = 10**8
    signed = ceil(x * scale) if up else floor(x * scale)
    whole, frac = divmod(abs(signed), scale)
    return f"{'-' if signed < 0 else ''}{whole}.{frac:08d}"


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


D1 = F(101, 500)
D2 = F(43, 200)
EDGES = (A, H, C, D1, D2, G, T, F(1))


def choose_two(n):
    return n * (n - 1) // 2


def new_weight(counts):
    small, middle, first, second, third, tail, _ = counts
    marked = first + second + third
    early = small + middle
    return (18 - 11*early - 6*(marked + tail) - marked
            + 6*choose_two(small) + 5*small*middle + small*marked
            - small + 4*choose_two(middle)
            - 3*first + 3*early*first + 2*choose_two(first)
            - 2*second + 2*early*second)


def log_bounds(x):
    if x <= 3:
        return fixed_log_bounds(x)
    assert x <= 6
    left, right = fixed_log_bounds(x / 2), fixed_log_bounds(F(2))
    return left[0] + right[0], left[1] + right[1]


def residual(t):
    """One selected largest slot. Physical level v(t), minus that slot."""
    return (1 - t)/2 if t <= C else F(57, 64) - 5*t/2


def grid_points(left, right, count):
    return [left + (right - left)*i/count for i in range(count + 1)]


def upper_sieve_table(resolution):
    """Upper enclosures of A_+(s) on 3 <= s <= 11/2.

    Integrate log(w-2)/(w-1), enclosing each numerator and denominator.
    Above five the remaining integral is at most (s-5)^4/576.
    """
    running = SCALE
    table = {3*resolution: running}
    for j in range(3*resolution + 1, 11*resolution//2 + 1):
        left, right = F(j - 1, resolution), F(j, resolution)
        log_hi = log_bounds(right - 2)[1]
        running += ceil(log_hi / (resolution*(left - 1)))
        correction = ceil(SCALE * max(0, right - 5)**4 / 576)
        table[j] = running + correction
    return table


def single_upper(left, right, count, resolution, table):
    grid = grid_points(left, right, count)
    answer = 0
    for l, r in zip(grid, grid[1:]):
        large_s = residual(l)/A
        assert F(3) < residual(r)/A <= large_s <= F(11, 2)
        af = table[ceil(resolution*large_s)]
        measure = log_bounds(r/l)[1]
        answer += ceil(F(4*af*measure, SCALE) / residual(r))
    return F(answer, SCALE)


def pair_lower(t_band, u_band, count, resolution, log_table):
    """A positive lower Darboux sum. A triangle cell uses half its log-square."""
    from math import lcm
    ts = grid_points(*t_band, count)
    us = ts if t_band == u_band else grid_points(*u_band, count)
    # All single-slot residuals have an integral representation at this scale.
    den = lcm(A.denominator, *(x.denominator for x in ts + us
                              + [residual(x) for x in ts]))
    a = int(den*A)
    t_steps = [(int(l*den), int(r*den), int(residual(l)*den),
                int(residual(r)*den), log_bounds(r/l)[0])
               for l, r in zip(ts, ts[1:])]
    u_steps = [(int(l*den), int(r*den), log_bounds(r/l)[0])
               for l, r in zip(us, us[1:])]
    same = t_band == u_band
    assert same or u_band[1] <= t_band[0]
    total = 0
    for row, (tl, tr, lt_max, lt_min, log_t) in enumerate(t_steps):
        # The minimum of t+residual(t) is reached at one of the endpoints.
        level_low = min(tl + lt_max, tr + lt_min)
        if 2*tr >= level_low:
            continue
        for col in range(row + 1 if same else count):
            ul, ur, log_u = u_steps[col]
            if tr + 2*ur >= level_low:
                continue
            l_min, l_max = lt_min - ur, lt_max - ul
            if l_min <= 2*a:
                continue
            assert l_max <= 4*a
            s_index = resolution*l_min//a
            numerator = 4*den*log_table[s_index]*log_t*log_u
            divisor = SCALE*SCALE*l_max
            if same and row == col:
                divisor *= 2
            total += numerator // divisor
    return F(total, SCALE)


def marked_bounds(count, resolution):
    upper_table = upper_sieve_table(resolution)
    lower_table = {j: log_bounds(F(j - resolution, resolution))[0]
                   for j in range(2*resolution, 4*resolution + 1)}
    one = {(l, r): single_upper(l, r, count, resolution, upper_table)
           for l, r in [(A, H), (C, D1), (D1, D2)]}
    central = (H, C)
    first, second = (C, D1), (D1, D2)
    small = (A, C)
    pairs = [(central, central), (first, small), (first, first), (second, small)]
    two = {(t, u): pair_lower(t, u, count, resolution, lower_table)
           for t, u in pairs}
    return one, two


def new_signed(one, two):
    short = 8*log_upper(T*(HALF-E)/(E*(HALF-T))) - F('.02844270')
    return (18*F('12.902021') - 11*F('10.436523')
            - 6*(F('3.311305') + F('.272301') + short) - F('2.659313')
            + 6*F('2.421452') + 5*F('1.382532') + F('.960457')
            - one[A, H] + 4*two[(H, C), (H, C)]
            - 3*one[C, D1] + 3*two[(C, D1), (A, C)]
            + 2*two[(C, D1), (C, D1)] - 2*one[D1, D2]
            + 2*two[(D1, D2), (A, C)])


def omitted_integral(cells=2048):
    """Outward endpoints for the elementary integral on the missing region."""
    line = HALF - 2*A
    def primitive(x):
        # Integral from A to x of log(s/A)/s^2 ds.
        lo, hi = log_bounds(x/A)
        return (max(F(0), 1/A - (1 + F(hi, SCALE))/x),
                1/A - (1 + F(lo, SCALE))/x)
    bounds = [F(0), F(0)]
    grid = grid_points(A, H, cells)
    for left, right in zip(grid, grid[1:]):
        measure = log_bounds(right/left)
        low_log = log_bounds(G/(line-left))[0]
        high_log = log_bounds(G/(line-right))[1]
        bounds[0] += F(measure[0]*low_log, SCALE**2)*primitive(left)[0]
        bounds[1] += F(measure[1]*high_log, SCALE**2)*primitive(right)[1]
    return bounds


def triple_mass_177(cells=8192):
    """One factor in [A,H), two in [T,1]. The integral is unordered."""
    grid = grid_points(A, H, cells)
    lower = upper = F(0)
    for left, right in zip(grid, grid[1:]):
        lm, um = log_bounds(right/left)
        low = log_bounds((1 - right - T)/T)[0]
        high = log_bounds((1 - left - T)/T)[1]
        lower += F(low*lm, SCALE**2)/(1 - left)
        upper += F(high*um, SCALE**2)/(1 - right)
    return lower, upper


def verify_weight():
    for rank in (1, 2):
        for slots in combinations_with_replacement(range(len(EDGES) - 1), rank):
            counts = tuple(slots.count(i) for i in range(len(EDGES) - 1))
            assert new_weight(counts) <= 18


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--grid', type=int, default=262144)
    parser.add_argument('--cells', type=int, default=4096)
    parser.add_argument('--resolution', type=int, default=16384)
    args = parser.parse_args()
    assert args.grid >= 256 and args.cells >= 8 and args.resolution >= 32
    verify_weight()
    one, two = marked_bounds(args.cells, args.resolution)
    for name, results, upper in [('one mark', one, True), ('two marks', two, False)]:
        print(name, [directed(x, upper) for x in results.values()])
    gain = marked_gain()
    assert gain >= F('.02844270')
    print('Short-interval saving >=', directed(gain), flush=True)
    raw = new_signed(one, two)
    print('Signed coefficient >=', directed(raw), flush=True)
    total, ranks = mass_bounds(args.grid)
    lower = (raw - K*total)/18
    print('Excess mass upper bounds by rank',
          {i: directed(x, True) for i,x in sorted(ranks.items())})
    print('Total excess mass <=', directed(total, True))
    print('Chen coefficient >=', directed(lower))
    for b in [F('.7395'), F('.7353')]:
        excluded = K*log_upper(1/b)
        print('b =', float(b), 'excluded <=', directed(excluded, True),
              'margin >=', directed(lower - excluded))
    higher = sum(x for i, x in ranks.items() if i >= 4)
    target_cost = K * log_upper(F(10000, 7353))
    print('Weighted triple coefficient <=', directed(K*ranks[3], True))
    print('Mass in ranks 4 through 11 <=', directed(higher, True))
    print('With triple coefficient <= 51.69, target margin >=',
          directed((raw - F('51.69') - K*higher)/18 - target_cost))
    triple_lo, triple_hi = triple_mass_177()
    assert new_weight((1,0,0,0,0,0,2)) == 6 and triple_lo > F('.48125')
    print('Unweighted 177 mass in', (directed(triple_lo), directed(triple_hi, True)))
    print('Current upper coefficient for 177 <=', directed(K*triple_hi, True))
    one_box = (raw - K*(total - 6*triple_lo) - 6*F('3.138'))/18 - target_cost
    print('With 177 coefficient <= 3.138, target margin >=', directed(one_box))
    missed = omitted_integral()
    print('Missing-domain integral in',
          (directed(missed[0]), directed(missed[1], True)))
    print('Upper-bound method charges at least', directed(K*missed[0]/2),
          'on that domain')
    if lower - K*log_upper(F(10000, 7395)) <= 0:
        raise ArithmeticError('grid insufficient to certify the intermediate result')
    return lower


if __name__ == '__main__':
    main()
