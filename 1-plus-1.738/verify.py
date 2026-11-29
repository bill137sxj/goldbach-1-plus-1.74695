"""Directed rational arithmetic for the corrected factor-restricted Goldbach bound."""
from collections import Counter
from fractions import Fraction as F
import importlib.util
from itertools import combinations_with_replacement
from math import ceil, comb, factorial, floor, lcm, prod
import os
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
A, H, C = F(100, 1149), F(50, 309), F(25, 128)
ROOT = (A, H, C, F('.202'), F('.215'), F(1, 2)-3*A, F('.295'), F(1))
MARK = (A, F('.100'), F('.112'), F('.123'), F('.140'))
EDGES = MARK + ROOT[1:]
PACKING = F('.5975')
LEVEL = F('.5976')
RESERVE = F('.00005')
K, OLD_MASS = F('6.7617368'), F('8.08782823')
GRID, SCALE = 131072, 10**15

# Each multiset of band labels carries penalty 3/2 per unordered triple.
BOXES = (
    (0,0,0), (0,0,1), (0,0,2), (0,0,3), (0,1,1), (0,1,2), (0,1,3),
    (0,2,2), (0,2,3), (1,1,1), (1,1,2), (1,1,3), (1,2,2),
)


def logarithm(x, terms=40):
    """Outward interval for log(x), using the series for 2 atanh((x-1)/(x+1))."""
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    low = 2*sum(z**(2*j+1)/(2*j+1) for j in range(terms))
    error = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return low, low+error


def cost_upper(box, degree=40):
    """Upper bound for one unweighted marked-triple count divided by H_N."""
    ranges = [(MARK[b], MARK[b+1]) for b in box]
    ends = sorted((hi for _, hi in ranges), reverse=True)
    assert all(sum(ends[:j])+3*t < PACKING for j, t in enumerate(ends))
    assert 2 < 3*(PACKING-sum(ends))/(4*A)
    assert 3*(PACKING-sum(lo for lo, _ in ranges))/(4*A) < 3
    coefficients = [F(1)]+[F(0)]*degree
    log_mass = F(1)
    for lo, hi in ranges:
        _, upper = logarithm(hi/lo)
        log_mass *= upper
        moments = [upper]+[(hi**k-lo**k)/k for k in range(1, degree+1)]
        series = [v/(PACKING**k*factorial(k)) for k,v in enumerate(moments)]
        coefficients = [sum(coefficients[k]*series[j-k] for k in range(j+1))
                        for j in range(degree+1)]
    ratio = sum(ends)/PACKING
    tail = log_mass*ratio**(degree+1)/(1-ratio)
    integrated = sum(factorial(j)*v for j,v in enumerate(coefficients))+tail
    multiplicity = prod(factorial(v) for v in Counter(box).values())
    return F(16,3)*integrated/(PACKING*multiplicity)


def root_weight(counts):
    i = sum(counts[:len(MARK)])
    j,x,y,z,m,_ = counts[len(MARK):]
    s,k = i+j,x+y+z
    return (18-11*s-6*(k+m)-k+3*i*(i-1)+5*i*j+i*k-i
            +2*j*(j-1)-3*x+3*s*x+x*(x-1)-2*y+2*s*y)


def twice_penalty(counts):
    return 3*sum(prod(comb(counts[b],v) for b,v in Counter(box).items()) for box in BOXES)


def affected_patterns():
    denominator = lcm(*(x.denominator for x in EDGES))
    edge = [int(denominator*x) for x in EDGES]
    rows = []

    def visit(counts, low, high):
        b = len(counts)
        if b == len(edge)-1:
            if sum(counts) >= 3 and low < denominator < high:
                saving2 = min(2*max(0,root_weight(counts)), twice_penalty(counts))
                if saving2:
                    slots = tuple(i for i,n in enumerate(counts) for _ in range(n))
                    rows.append((slots, saving2, prod(factorial(n) for n in counts)))
            return
        for n in range((denominator-low)//edge[b]+1):
            visit(counts+[n], low+n*edge[b], high+n*edge[b+1])
    visit([],0,0)
    return sorted(rows)


def mass_saving(rows):
    """Lower sums on complete cells of the exponent simplex; arithmetic by GMP."""
    parts = [f'{GRID} {len(EDGES)-1} {len(rows)}']
    for lo,hi in zip(EDGES,EDGES[1:]):
        start, stop = floor(GRID*lo), ceil(GRID*hi)
        # On any full cell the integral dt/t is at least 1/(j+1).
        mass = [SCALE//(j+1) for j in range(start,stop)]
        for j in {start,stop-1}:
            x,y = max(lo,F(j,GRID)), min(hi,F(j+1,GRID))
            mass[j-start] = floor(SCALE*(y-x)/y)
        parts.append(f'{lo.numerator} {lo.denominator} {hi.numerator} {hi.denominator} {start} {stop-start}')
        parts.append(' '.join(map(str,mass)))
    parts.extend(f'{len(s)} '+' '.join(map(str,s)) for s,_,_ in rows)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'mass-lower'
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',str(HERE/'mass_lower.cpp'),
                        '-o',str(exe),'-lgmpxx','-lgmp'],check=True)
        checked = subprocess.run([str(exe)],input='\n'.join(parts)+'\n',text=True,
                                 capture_output=True,check=True)
    values = list(map(int,checked.stdout.split()))
    assert len(values)==len(rows) and all(v >= 0 for v in values)
    return sum(F(v*saving2,2*SCALE*mult) for (_,saving2,mult),v in zip(rows,values))


def signed_endpoint():
    previous = HERE.parent/'1-plus-1.73808'/'verify_goldbach_173808.py'
    spec = importlib.util.spec_from_file_location('signed_bound', previous)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    signed = sum(coefficient*F(value) for _,coefficient,value in module.SIGNED_ROWS)
    assert signed == F('91.65193309')
    return signed


def decimal_bound(x, upper=False, digits=12):
    scale = 10**digits
    n = (ceil if upper else floor)(x*scale)
    sign = '-' if n < 0 else ''
    return f'{sign}{abs(n)//scale}.{abs(n)%scale:0{digits}d}'


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    assert PACKING+RESERVE < LEVEL < F(153,256)
    for k in (1,2):
        for sig in combinations_with_replacement(range(len(EDGES)-1),k):
            counts = [sig.count(i) for i in range(len(EDGES)-1)]
            assert root_weight(counts)<=18 and twice_penalty(counts)==0
    signed = signed_endpoint()
    cost = F(3,2)*sum(cost_upper(box) for box in BOXES)
    rows = affected_patterns()
    saving = mass_saving(rows)
    print('Affected patterns:',len(rows))
    print('Triple cost upper:',decimal_bound(cost,True),'mass saving lower:',decimal_bound(saving))
    cost_ceiling, saving_floor = F('.3654052649'), F('.0588318682')
    assert len(rows)==4449 and cost<=cost_ceiling and saving>=saving_floor
    chen = (signed-cost_ceiling-K*(OLD_MASS-saving_floor))/18
    for b, bad_upper, floor_claim in (
            (F('.738'), F('2.0542930914'), F('.00107177')),
            (F('.73789'), F('2.0553010135'), F('.00006385'))):
        assert K*logarithm(1/b)[1] <= bad_upper
        bound = chen-bad_upper
        print('b =', b, 'published lower bound:', decimal_bound(bound))
        assert bound > floor_claim
    # This brackets the value of this particular analytic lower estimate at .73.
    lo, hi = logarithm(F(100,73))
    assert F('-.07262636') < chen-K*hi <= chen-K*lo < F('-.07262635')


if __name__ == '__main__':
    main()
