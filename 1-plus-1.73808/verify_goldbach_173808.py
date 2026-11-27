"""Outward rational enclosures for the factor-restricted Goldbach exponent 4613/6250.

Run with Python 3.10+ and, optionally, --table PATH to the pinned Chan JSON.
The written proof uses analytic results of Runbo Li and Slava Chan.
"""
import argparse
import hashlib
import json
from fractions import Fraction as F
from math import ceil, floor, lcm
from pathlib import Path

A, H, C = F(100, 1149), F(50, 309), F(25, 128)
G = F(1, 2) - 3 * A
K = F(8452171, 1250000)
SCALE = 10**14
RESOLUTION = 32768
TABLE_HASH = "a91c371b8c69398619ebee8b17598c163fbf8b6267fa0470ed6930e2097a98ed"

# Lower endpoints on 200 successive closed cells of width 1/50, in units of 1e-7.
LOWER_DEFECT = (
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    308830, 302878, 297040, 291312, 285688, 280166, 274741, 269411, 264172, 259021,
    253955, 248971, 244068, 239241, 234489, 229810, 225201, 220661, 216187, 211777,
    207429, 203143, 198916, 194746, 190632, 186572, 182566, 178612, 174707, 170852,
    167045, 163284, 159569, 155899, 152272, 148687, 145144, 141641, 138178, 134754,
    131367, 128018, 124705, 121427, 118184, 114974, 111798, 108655, 105543, 102463,
    99414, 96394, 93404, 90448, 87520, 84637, 81789, 78987, 76255, 73547,
    70921, 68318, 65808, 63320, 60890, 58517, 56245, 53992, 51848, 49722,
    47714, 45721, 43856, 42005, 40197, 38491, 36902, 35326, 33820, 32326,
    31082, 29848, 28647, 27454, 26271, 25350, 24435, 23527, 22626, 21731,
    21016, 20306, 19602, 18902, 18207, 17541, 16880, 16224, 15572, 14924,
    14301, 13702, 13125, 12571, 12038, 11526, 11033, 10559, 10104, 9666,
    9246, 8842, 8454, 8080, 7722, 7378, 7048, 6730, 6426, 6134,
    5853, 5584, 5326, 5078, 4841, 4613, 4395, 4186, 3986, 3795,
    3611, 3435, 3267, 3106, 2953, 2805, 2665, 2531, 2402, 2280,
    2163, 2051, 1944, 1843, 1746, 1653, 1565, 1482, 1402, 1326,
)


def ceildiv(n, d):
    return -(-n // d)


def log_interval(x):
    """Return integer endpoints enclosing SCALE*log(x), for 1 <= x <= 3."""
    assert 1 <= x <= 3
    z = (x - 1) / (x + 1)
    term_lo, term_hi = floor(z * SCALE), ceil(z * SCALE)
    square_lo = term_lo**2 // SCALE
    square_hi = ceildiv(term_hi**2, SCALE)
    lo = hi = 0
    for j in range(24):
        lo += 2 * term_lo // (2*j + 1)
        hi += ceildiv(2 * term_hi, 2*j + 1)
        term_lo = term_lo * square_lo // SCALE
        term_hi = ceildiv(term_hi * square_hi, SCALE)
    # z <= 1/2, so 2 sum_{k>=24} z^(2k+1)/(2k+1) <= 4 z^49/49.
    return lo, hi + ceildiv(4 * term_hi, 49)


def grid(left, right, n):
    return [left + (right-left)*i/n for i in range(n+1)]


def compare_table(path):
    data = Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest() == TABLE_HASH
    table = json.loads(data)
    assert table['total_finite_generations'] == 248
    assert list(map(F, table['grid'])) == grid(F(1), F(5), 200)
    denom = int(table['fixed_point_denominator'])
    rounded = tuple(int(v)*10**7 // denom for v in table['h_cell_lower_numerators'])
    assert rounded == LOWER_DEFECT
    print('Pinned lower endpoints checked:', len(rounded))


def pair_lower(n=6144):
    """Lower bounds for the two single choices and their union on S_10."""
    tt, uu = grid(C, G, n), grid(A, H, n)
    # Even multiples make both piecewise-affine residuals exact integers.
    denom = 2*lcm(64, A.denominator, *(v.denominator for v in tt+uu))
    a = int(A*denom)
    assert C >= H and C <= G and G < F(24, 100)
    assert F(17, 8)*F(24, 100) + F(39, 16)*F(153, 256) < 2
    assert all(l >= r for l, r in zip(LOWER_DEFECT[50:], LOWER_DEFECT[51:]))
    def cells(points):
        return [(int(l*denom), int(r*denom), log_interval(r/l)[0])
                for l, r in zip(points, points[1:])]
    t_cells, u_cells = cells(tt), cells(uu)
    lookup = [log_interval(F(i, RESOLUTION) - 1)[0]
              for i in range(2*RESOLUTION, 4*RESOLUTION + 1)]
    def kernel(low, high):
        assert 2*a < low <= high < 4*a
        i = RESOLUTION*low // a - 2*RESOLUTION
        j = 50*high // a - 50
        ordinary = denom*lookup[i] // low
        defect = denom*(SCALE//10**7)*LOWER_DEFECT[j] // high
        return ordinary + defect
    total_t = total_u = total_best = prefer_u = 0
    for tl, tr, dt in t_cells:
        vmin = 57*denom//64 - 3*tr//2
        residual_lo = vmin - tr
        residual_hi = 57*denom//64 - 5*tl//2
        for ul, ur, du in u_cells:
            big = small = 0
            low = residual_lo - ur
            if 2*tr < vmin and tr+2*ur < vmin and low > 2*a:
                big = kernel(low, residual_hi-ul)
            low = (denom-ur)//2 - tr
            if 2*tr+ur < (denom+ul)//2 and low > 2*a:
                small = kernel(low, (denom-ul)//2 - tl)
            # The three numerators have the same positive denominator SCALE^3.
            area = 4*dt*du
            total_t += big*area
            total_u += small*area
            total_best += max(big, small)*area
            prefer_u += small > big
    return [F(total, SCALE**3) for total in (total_t, total_u, total_best)], prefer_u



# The signs are the coefficients in the pointwise weight. Values are
# rounded towards a lower bound for their signed sum.
SIGNED_ROWS = (
    ("S1", 18, "12.902021"), ("S3", -11, "10.436523"),
    ("S4", -6, "3.311305"), ("S5", -6, ".26972827"),
    ("tail", -6, "2.57499995"), ("S7", -1, "2.659313"),
    ("S8", 6, "2.421452"), ("S9", 5, "1.382532"),
    ("S10", 1, ".97581960"), ("U_A", -1, "8.01424075"),
    ("P_BB", 4, ".16403000"), ("U_X", -3, ".43689403"),
    ("P_XL", 3, ".27966379"), ("P_XX", 2, ".00116262"),
    ("U_Y", -2, ".81423569"), ("P_YL", 2, ".42579321"),
)


def check_all(table=None):
    if table is not None:
        compare_table(table)
    lower, preferred = pair_lower()
    for label, value in zip(("large", "small", "cellwise"), lower):
        print("S10", label, "lower bound on the 10^-8 scale", floor(value*10**8))
    assert lower[2] >= F(".97581960") and preferred == 653298
    assert F(log_interval(F(3))[1], SCALE) < F(4, 3)
    low_rank = (F(153, 256) + F(57, 224))/2
    assert low_rank == F(1527, 3584) < F(1, 2)
    assert F(17, 8)*F(24, 100) + F(39, 16)*F(153, 256) < 2
    assert F(17, 8)*F(57, 224) + F(39, 16)*F(33, 64) < 2
    raw = sum(multiplier * F(endpoint) for _, multiplier, endpoint in SIGNED_ROWS)
    assert raw == F("91.65193309")
    mass = F("7.74776750") + F(".34006073")
    bound = (raw - K * mass) / 18
    b = F(4613, 6250)
    upper = K * F(log_interval(1 / b)[1], SCALE)
    excluded = F("2.05356016")
    assert upper < excluded
    margin = bound - excluded
    assert margin == F(10554391267, 2250000000000000) > F(".00000469")
    print("Cells favoring the smaller mark", preferred)
    print("Signed lower bound", raw, "mass upper bound", mass)
    print("Chen lower bound", bound, "excluded upper bound", excluded)
    print("Final normalized lower bound", margin)
    print("All endpoint checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable all certificate assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, help="Pinned depth-248 source JSON")
    check_all(parser.parse_args().table)
