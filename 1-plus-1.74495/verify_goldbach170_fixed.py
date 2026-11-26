"""Certify the numerical inequalities in Goldbach_1_7_Fixed_Target_Estimate.pdf.

Run with Python 3. No third-party packages are used. Fractions and integers
carry the proof. Decimal formatting is only used to display the results.
The distribution hypotheses in the note are mathematical inputs to this check.
"""

from fractions import Fraction as F
from math import ceil


SCALE = 10**18
TERMS = 26
A = F(100, 1149)
H = F(50, 309)
G = F(1, 2) - 3 * A
E = F(57, 224)
K = F(8452171, 1250000)
LI_MARKED = F("5.259433")
TARGET = F(7, 10)
INTERMEDIATE = F("0.74495")
CHEN_LOWER = F("1.9911")


def ceil_ratio(numerator, denominator):
    """Round a nonnegative fraction upward, using integers."""
    return -(-numerator // denominator)


def log_upper(argument):
    """Upper bound for SCALE * log(argument), for 1 <= argument <= 3."""
    assert 1 <= argument <= 3
    z = (argument - 1) / (argument + 1)
    power = ceil(SCALE * z)
    assert 2 * power <= SCALE
    square = ceil_ratio(power * power, SCALE)
    total = 0
    for k in range(TERMS):
        total += ceil_ratio(power, 2 * k + 1)
        power = ceil_ratio(power * square, SCALE)
    # The omitted odd powers sum to at most
    # 2 * z^(2*TERMS+1) / ((2*TERMS+1) * (1-z*z)).
    return 2 * total + ceil_ratio(4 * power, 2 * TERMS + 1)


def triple_mass(left, right, cutoff=None, cells=131072):
    """Upper Riemann sum for L(x,y), with y=x or a fixed cutoff."""
    step = (right - left) / cells
    total = 0
    for i in range(cells):
        x = left + i * step
        y = x if cutoff is None else cutoff
        # Both the nonnegative logarithm and 1 / (x*(1-x)) decrease.
        top = log_upper((1 - x - y) / y)
        total += ceil(top / (x * (1 - x)))
    return step * total / SCALE


def marked_linear_sieve(level=F(16, 25), grid=16384):
    """Upper Darboux bound on the optional single-mark linear-sieve integral."""
    # On the range of s used here, A_+(s)=1+integral_3^s log(u-2)/(u-1) du.
    last = ceil(((level - E) / A - 3) * grid)
    assert 3 <= (level - F(1, 3)) / A and last <= 2 * grid
    cumulative = [SCALE]
    for j in range(last):
        u = 3 + F(j, grid)
        upper = log_upper(u + F(1, grid) - 2)
        cumulative.append(cumulative[-1] + ceil(upper / ((u - 1) * grid)))
    left, right = E, F(1, 3)
    step = (right - left) / grid
    total = 0
    for j in range(grid):
        lo = left + j * step
        hi = lo + step
        last_cell = ceil(((level - lo) / A - 3) * grid)
        # The quadratic denominator is concave and has its minimum at an end.
        denominator = min(lo * (level - lo), hi * (level - hi))
        total += ceil(4 * cumulative[last_cell] / denominator)
    return step * total / SCALE


def display(label, quantity, direction):
    """Round outwards to eight decimals for display."""
    scale = 10**8
    value = ceil(quantity * scale) if direction == "<=" else quantity * scale // 1
    sign = "-" if value < 0 else ""
    whole, decimals = divmod(abs(value), scale)
    print(f"{label} {direction} {sign}{whole}.{decimals:08d}")


def main():
    triple11 = triple_mass(G, F(1, 3))
    quartet11 = (1 - 4 * G) ** 3 / (36 * G**3)
    upper11 = K * (triple11 + quartet11)
    upper12 = K * triple_mass(A, F(1, 3), F(1, 3))
    upper13 = K * triple_mass(H, G, G)
    aggregate = (3 * F("12.902021") + F("6.533916") - 2 * F("10.436523")
                 - F("3.311305") - F(".272301") - LI_MARKED - F("2.659313")
                 + F("2.421452") + F("1.382532") + F(".960457")
                 - F(".193502") - F(".183611"))
    assert aggregate == F("17.251909")
    chen = (aggregate - 2 * upper11 - upper12 - upper13) / 4
    assert chen > CHEN_LOWER
    for label, value in [("S11 coefficient", upper11), ("S12 coefficient", upper12),
                         ("S13 coefficient", upper13)]:
        display(label, value, "<=")
    display("Chen coefficient", chen, ">=")
    intermediate = CHEN_LOWER - K * F(log_upper(1 / INTERMEDIATE), SCALE)
    assert intermediate > F("0.00018")
    display("Coefficient at b=0.74495", intermediate, ">=")
    deficit = K * F(log_upper(1 / TARGET), SCALE) - CHEN_LOWER
    z = (1 - TARGET) / (1 + TARGET)
    log_lower = 2 * sum(z ** (2 * k + 1) / (2 * k + 1) for k in range(5))
    assert F(".4206420") < K * log_lower - CHEN_LOWER <= deficit < F(".4206422")
    display("Size of shortfall with stated constants at b=0.7", deficit, "<=")
    threshold = LI_MARKED - 4 * deficit
    display("Sufficient strict upper threshold on S6/H_N", threshold, ">=")
    margin = (threshold - F("3.575")) / 4
    assert margin > F("0.00046")
    display("Coefficient at b=0.7 if limsup S6/H_N <= 3.575", margin, ">=")
    marked = marked_linear_sieve()
    assert marked < F("3.574")
    display("S6 coefficient under the restricted level-0.64 hypothesis", marked, "<=")


if __name__ == "__main__":
    main()
