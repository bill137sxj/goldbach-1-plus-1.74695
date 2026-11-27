"""Verify the factor-restricted Goldbach deduction at b=0.738173.

All arithmetic giving an endpoint is rational. Constants RAW, MASS and HIGH are from
the project note at commit 110dacf798b7d4b7701cef5693d2054960522769.
The finite sieve defects are data from Slava Chan, file
verification/data/expanded-w2-midpoint-table248-v1.json in
https://github.com/UyNewNas/chen-imbalanced-semiprimes/tree/3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e
Use --table FILE to verify the embedded lower endpoints against those original bytes.
Run with Python 3.10 or later and its standard library. The analytic sieve results
are external inputs. The separate b=0.73 calculation includes a conditional bound.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil, factorial, floor, lcm, prod

A, H, C = (F(100, 1149), F(50, 309), F(25, 128))
D, F2 = (F(101, 500), F(43, 200))
G, E, T = (F(1, 2) - 3 * A, F(57, 224), F(59, 200))
K = F(8452171, 1250000)
RAW, MASS, HIGH = (F('91.42096050'), F('8.08815866'), F('.34006073'))
SCALE = 10 ** 14
EDGES = (A, H, C, D, F2, G, T, F(1))


# Each entry rounds a certified closed-cell lower bound down to 1e-7.
# The 200 source cells have width 1/50 and range from s=1 to s=5.
UPPER_DEFECT = (
    306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479,
    306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479,
    306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479,
    306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479,
    306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479, 306479,
    306479, 306479, 306479, 305945, 305945, 304129, 303406, 301166, 296466, 296466,
    290226, 290226, 282351, 282351, 278237, 274040, 264716, 264716, 254053, 254053,
    242063, 242063, 228547, 228547, 225075, 214091, 200982, 200982, 193499, 193499,
    162310, 162310, 159164, 159164, 159164, 124843, 124843, 124843, 124843, 124843,
    100417, 100417, 100417, 100417, 100417, 96842, 96842, 96842, 96842, 96842,
    93769, 90785, 87887, 85072, 82338, 79683, 77103, 74597, 72162, 69797,
    67498, 65265, 63096, 60988, 58940, 56950, 55017, 53139, 51315, 49543,
    47821, 46149, 44525, 42949, 41417, 39931, 38488, 37087, 35727, 34408,
    33128, 31886, 30682, 29514, 28382, 27284, 26221, 25191, 24193, 23227,
    22292, 21387, 20512, 19666, 18848, 18058, 17295, 16558, 15848, 15162,
    14502, 13865, 13253, 12664, 12097, 11553, 11030, 10529, 10048, 9587,
    9145, 8722, 8317, 7929, 7559, 7206, 6868, 6545, 6238, 5944,
    5665, 5398, 5144, 4902, 4671, 4452, 4243, 4044, 3854, 3674,
    3502, 3338, 3181, 3031, 2889, 2752, 2621, 2495, 2375, 2261,
    2150, 2044, 1943, 1845, 1751, 1661, 1576, 1493, 1415, 1340,
)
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


def log_int(x):
    """Scaled lower and upper endpoints for log(x)."""
    assert 1 <= x <= 3
    z = (x - 1) / (x + 1)
    lower, upper = (floor(z * SCALE), ceil(z * SCALE))
    ls, us = (lower ** 2 // SCALE, ceildiv(upper ** 2, SCALE))
    lo=hi=0
    for j in range(24):
        lo += 2 * lower // (2 * j + 1)
        hi += ceildiv(2 * upper, 2 * j + 1)
        lower, upper = (lower * ls // SCALE, ceildiv(upper * us, SCALE))
    return (lo, hi + ceildiv(4 * upper, 49))


def logs(x):
    if x > 3:
        l, h = logs(x / 2)
        a, b = logs(F(2))
        return (l + a, h + b)
    lo, hi = log_int(x)
    return (F(lo, SCALE), F(hi, SCALE))


def residual(t):
    return min((1 - t) / 2, F(57, 64) - 5 * t / 2)


def grid(l, r, n):
    return [l + (r - l) * i / n for i in range(n + 1)]


def pair_gain(tband, uband, n=768):
    """Gain over the old ordinary largest-slot kernel, on whole admitted cells."""
    assert all(lo >= A and not lo < C < hi for lo, hi in (tband, uband))
    assert tband == uband or uband[1] <= tband[0]
    tt = grid(*tband, n)
    uu = tt if tband == uband else grid(*uband, n)
    points = tt + uu
    endpoints = points + [residual(x) for x in points]
    denom = lcm(A.denominator, *(v.denominator for v in endpoints))
    a = int(A * denom)
    assert all((x >= y for x, y in zip(LOWER_DEFECT[50:], LOWER_DEFECT[51:])))

    def steps(points):
        return [
            (int(l * denom), int(r * denom), int(residual(l) * denom),
             int(residual(r) * denom), log_int(r / l)[0])
            for l, r in zip(points, points[1:])
        ]

    tgrid, ugrid = (steps(tt), steps(uu))
    # A_-(s)/L is increasing up to s=4; both choices here are below 4.
    precision = 4096
    logs_table = [log_int(F(q, precision) - 1) for q in range(2 * precision, 4 * precision + 1)]

    def lower_defect_at_maximum(maximum):
        idx = 50 * maximum // a - 50
        return LOWER_DEFECT[min(199, idx)] * (SCALE // 10 ** 7)
    total = 0
    for row, (tl, tr, rtl, rtr, lt) in enumerate(tgrid):
        vtmin, vtmax = sorted((tl + rtl, tr + rtr))
        for col in range(row + 1 if tband == uband else n):
            ul, ur, rul, rur, lu = ugrid[col]
            oldmin, oldmax = (rtr - ur, rtl - ul)
            altmin, altmax = (rur - tr, rul - tl)
            assert max(oldmax, altmax) < 4 * a
            extra = 0
            if 2 * tr < vtmin and tr + 2 * ur < vtmin and (oldmin > 2 * a):
                extra = denom * lower_defect_at_maximum(oldmax) // oldmax
            vumin = min(ul + rul, ur + rur)
            if 2 * tr + ur < vumin and altmin > 2 * a:
                k = precision * altmin // a - 2 * precision
                candidate = denom * logs_table[k][0] // altmin + denom * lower_defect_at_maximum(altmax) // altmax
                if oldmax > 2 * a and 2 * tl < vtmax and (tl + 2 * ul < vtmax):
                    k = ceildiv(precision * oldmax, a) - 2 * precision
                    candidate -= ceildiv(denom * logs_table[k][1], oldmax)
                extra = max(extra, candidate)
            diag = 2 if tband == uband and col == row else 1
            total += 4 * extra * lt * lu // (diag * SCALE ** 2)
    return F(total, SCALE)


def weight(ns):
    i, j, x, y, z, m, _ = ns
    k, s = (x + y + z, i + j)
    return (18-11*s-6*(k+m)-k+3*i*(i-1)+5*i*j+i*k-i
            +2*j*(j-1)-3*x+3*s*x+x*(x-1)-2*y+2*s*y)


def triple_mass(n=320):
    """Integrate the middle exponent exactly; enclose the x midpoint rule."""
    total = F(0)
    used = 0
    for i, j, k in combinations_with_replacement(range(7), 3):
        shape = [(i, j, k).count(b) for b in range(7)]
        w = weight(shape)
        if w <= 0:
            continue
        xl, xr = EDGES[i:i + 2]
        bl, br = EDGES[j:j + 2]
        cl, cr = EDGES[k:k + 2]
        xl, xr = (max(xl, 1 - br - cr), min(xr, 1 - bl - cl))
        if xl >= xr:
            continue
        used+=1
        cuts = sorted({xl, xr, *[t for t in (1 - bl - cr, 1 - br - cl) if xl < t < xr]})
        answer = F(0)
        for l, r in zip(cuts, cuts[1:]):
            dx = (r - l) / n
            # y and 1-x-y endpoints are positive affine functions with
            # slopes 0 or -1 throughout this smooth piece.
            v = min(bl, cl)
            h0 = 1 / l + 1 / (1 - r)
            h1 = 1 / l ** 2 + 1 / (1 - r) ** 2
            h2 = 2 / l ** 3 + 2 / (1 - r) ** 3
            second = 12 * h2 + 8 * h1 / v + 4 * h0 / v ** 2
            upper = 0
            for m in range(n):
                x = l + (F(1, 2) + m) * dx
                yl, yr = (max(bl, 1 - x - cr), min(br, 1 - x - cl))
                assert yl < yr
                val = logs(yr / yl)[1] + logs((1 - x - yl) / (1 - x - yr))[1]
                upper += ceil(SCALE * val / (x * (1 - x)))
            answer += dx * upper / SCALE + (r - l) * dx ** 2 * second / 24
        total += w * answer / prod((factorial(v) for v in shape))
    assert used == 15
    return total


def upper_defect(s):
    if s > 5:
        return F(0)
    assert 1 <= s
    return F(UPPER_DEFECT[min(199, floor(50 * s) - 50)], 10 ** 7)


def singleton_gain(l, r, n=1024):
    pts = grid(l, r, n)
    result = 0
    for l, r in zip(pts, pts[1:]):
        L = residual(l)
        result += floor(SCALE * 4 * upper_defect(L / A) * logs(r / l)[0] / L)
    return F(result, SCALE)


def tail_gain(n=96, steps=256):
    """Choose between the tabulated upper bound and a local one-step inequality."""
    pts = grid(E, T, n)
    out = 0

    def err(length, deriv):
        return ceil(SCALE * deriv * length ** 3 / (24 * steps ** 2))

    for left, right in zip(pts, pts[1:]):
        level = F(1, 2) - left
        s = level / A
        area = 8 * logs(right * level / (left * (F(1, 2) - right)))[0]
        d = s - F('2.6')
        center = F(round(1000 * (F('3.63') - F('1.2') * d - d * d)), 1000)
        best = upper_defect(s)
        for shift in (F('-.04'), F(0), F('.04')):
            S = center + shift
            if not 3 < S < 4 or S * (1 - 1 / s) < 2:
                continue
            l, r = (1 / S, 1 / s)
            assert F(1, 4) < l < r < F(1, 2) and S / s < 2
            assert 3 * s - 3 > 2 and (1 - left) / level > 3
            # For actual level L, the comparison cutoff exponent L/s is at
            # most A throughout this cell. Its sifted count bounds the original
            # one from above, and A_+ equals one in this argument range.
            du, dv = ((r - l) / steps, (S - 3) / steps)
            upper, lower, cost, feedback = (0, 0, 0, 0)
            for j in range(steps):
                u = l + (j + F(1, 2)) * du
                v = 3 + (j + F(1, 2)) * dv
                upper += ceil(dv * log_int(v - 2)[1] / (v - 1))
                lower += floor(du * log_int(S * (1 - u) - 1)[0] / (u * (1 - u)))
                cost += ceil(du * log_int(S * u)[1] * log_int(1 / (s * u))[1] / (SCALE * u * u))
                umax = l + (j + 1) * du
                wmax = S * (1 - (umax - du))
                assert 2 <= wmax < 5
                defect = F(LOWER_DEFECT[floor(50 * wmax) - 50], 10 ** 7)
                # 1/[u(1-u)] decreases up to 1/2.
                feedback += floor(SCALE * du * defect / (umax * (1 - umax)))
            upper += err(S - 3, 2)
            lower -= err(r - l, 600)
            cost += err(r - l, 4700)
            action = upper_defect(S) + (F(lower + feedback, 2) - upper - K * F(71, 1000) * cost) / SCALE
            best = max(best, action)
        out += floor(SCALE * area * best)
    return F(out, SCALE)


def li_fifth_saving(n=1024):
    l, r = (F(1, 4), E)
    pts = grid(l, r, n)
    flat = 4 / F(57, 64) * logs(r * residual(l) / (l * residual(r)))[1]
    corr=sum(ceil(SCALE*max(0,residual(x)/A-3)**2*logs(y/x)[1]/residual(y))
             for x,y in zip(pts,pts[1:]))
    return F('.272301') - (flat + F(corr, SCALE) - singleton_gain(l, r, n))


def marked_upper(theta, n=1536):
    """Ordinary upper sieve on E <= t < T with a hypothetical total level theta."""
    pts = grid(E, T, n)
    plain = F(4, theta) * logs(T * (theta - E) / (E * (theta - T)))[1]
    corr = 0
    for l, r in zip(pts, pts[1:]):
        s = (theta - l) / A
        assert 2 < (theta - r) / A <= s < 4
        # A_+(s)-1 <= (s-3)_+^2/4, by the delay identity.
        corr += ceil(SCALE * max(0, s - 3) ** 2 * logs(r / l)[1] / (theta - r))
    return plain + F(corr, SCALE)


def fmt(x, up=False):
    z = ceil(x * 10 ** 8) if up else floor(x * 10 ** 8)
    v, decimal = divmod(abs(z), 10 ** 8)
    return f"{('-' if z < 0 else '')}{v}.{decimal:08}"


def main():
    assert all((x >= y for x, y in zip(UPPER_DEFECT, UPPER_DEFECT[1:])))
    family = [((H, C), (H, C), 4), ((C, D), (A, C), 3), ((C, D), (C, D), 2), ((D, F2), (A, C), 2)]
    gains = [pair_gain(t, u) for t, u, _ in family]
    pair_correction = sum((v * case[2] for v, case in zip(gains, family)))
    one = [singleton_gain(l, r) for l, r in ((A, H), (C, D), (D, F2))]
    fifth = li_fifth_saving()
    correction = pair_correction + one[0] + 3 * one[1] + 2 * one[2] + 6 * fifth
    tail = tail_gain()
    rank3 = triple_mass()
    mass = min(MASS, rank3 + HIGH)
    other = RAW + correction
    raw = other + 6 * (tail - F('.02844270'))
    chen = (raw - K * mass) / 18
    print('Pair lower-bound increments:', *[fmt(v) for v in gains])
    print('Singleton savings:', *[fmt(x) for x in one])
    print('Saving in Li fifth term >=', fmt(fifth), 'full tail saving >=', fmt(tail))
    print('Non-tail gain >=', fmt(correction), 'signed coefficient >=', fmt(raw))
    print('Rank-three mass <=', fmt(rank3, True), 'total excess mass <=', fmt(mass, True))
    print('Refined Chen coefficient >=', fmt(chen))
    assert fmt(raw) == '91.63657072' and fmt(mass, True) == '8.08782823'
    for label in ('.7395', '.73818', '.738173', '.73817', '.73'):
        excluded = K * logs(1 / F(label))[1]
        margin = chen - excluded
        print('b', label, 'excluded <=', fmt(excluded, True), 'signed margin >=', fmt(margin))
        if label == '.738173':
            excluded_upper = F('2.05270821')
            published_chen = (F('91.63657072') - K * F('8.08782823')) / 18
            published_margin = published_chen - excluded_upper
            assert excluded <= excluded_upper and chen >= published_chen
            assert published_margin == F(7145641267, 2250000000000000)
            assert margin >= published_margin > F('.00000317')
            print('Exact margin from published endpoints:', published_margin)
    old_short = 8 * logs(T * (F(1, 2) - E) / (E * (F(1, 2) - T)))[0] - F('.02844270')
    excluded = K * logs(F(100, 73))[1]
    # The archived signed estimate subtracts exactly six times its *upper*
    # endpoint for U, which is at least old_short. Removing that charged
    # endpoint before inserting the replacement yields this intercept.
    pre_tail = other + 6 * old_short
    cap = (pre_tail - K * mass - 18 * excluded) / 6
    old_flat = 8 * logs(T * (F(1, 2) - E) / (E * (F(1, 2) - T)))[1]
    print('Signed coefficient before the tail >=', fmt(pre_tail))
    print('Current tail upper bound <=', fmt(old_flat - tail, True))
    print('Critical tail coefficient >=', fmt(cap))
    assert pre_tail >= F('107.08657035') and cap > F('2.34916040')
    for theta in map(F, ['.527', '.528']):
        upper = marked_upper(theta)
        conditional = (pre_tail - 6 * upper - K * mass) / 18 - excluded
        print('Conditional level',theta,'marked term <=',fmt(upper,True),
              'signed margin >=',fmt(conditional))
        if theta == F('.527'):
            assert upper <= F('2.34514358') and conditional > F('.0013389')
    return chen


def verify_source_table(path):
    from hashlib import sha256
    from json import loads
    from pathlib import Path

    raw = Path(path).read_bytes()
    digest='a91c371b8c69398619ebee8b17598c163fbf8b6267fa0470ed6930e2097a98ed'
    assert sha256(raw).hexdigest() == digest, 'Source file differs from the pinned edition.'
    data = loads(raw)
    assert data['total_finite_generations'] == 248
    assert [F(x) for x in data['grid']] == [1 + F(k, 50) for k in range(201)]
    denom = int(data['fixed_point_denominator'])
    for key,expected in [('H_cell_lower_numerators',UPPER_DEFECT),
                         ('h_cell_lower_numerators',LOWER_DEFECT)]:
        out = tuple((int(v) * 10 ** 7 // denom for v in data[key]))
        assert out == expected
    print('All 400 defect cells verified against the pinned source.')


if __name__ == '__main__':
    import argparse
    if not __debug__:
        raise SystemExit('Run without Python optimization to enable the verification assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--table', help='Optional original depth-248 JSON from Chan')
    options = parser.parse_args()
    if options.table:
        verify_source_table(options.table)
    main()
