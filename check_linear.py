"""Reproduce rational bounds for the linear weight note. Python 3.10+.
No files, network, floating-point tests, or external packages are used.
"""
from fractions import Fraction as Q
from itertools import combinations
import json

UNIT = 10**24


def down(x):
    return Q((UNIT * x).__floor__(), UNIT)


def up(x):
    return -down(-x)


def log_bounds(x):
    """Log for 1 <= x <= 12 by a positive series and a geometric tail."""
    x = Q(x)
    assert 1 <= x <= 12
    z = (x - 1) / (x + 1)
    zn = z
    a = Q()
    for j in range(120):
        a += down(2 * zn / (2 * j + 1))
        zn *= z * z
    tail = 2 * zn / (241 * (1 - z * z))
    return a, up(a + Q(120, UNIT) + tail)


def atan_bounds(b):
    x = Q(1, b)
    a = sum((-1)**i * x**(2*i+1) / (2*i+1) for i in range(40))
    return a, a + x**81 / 81


def eta_bounds(k):
    a = sum((-1)**(j+1) * Q(1, j**k) for j in range(1, 1001))
    return down(a), up(a + Q(1, 1001**k))


def enclosure(a, b):
    assert a <= b
    scale = 10**12

    def decimal(n):
        return f"{n // scale}.{n % scale:012d}"

    return [decimal((a*scale).__floor__()), decimal((b*scale).__ceil__())]


def ordered(n, k, lo=1):
    if k == 1:
        if n >= lo:
            yield (n,)
        return
    for a in range(lo, n // k + 1):
        for tail in ordered(n-a, k-1, a):
            yield (a,) + tail


def kernel_tests():
    # Each integer coordinate represents its value divided by scale.
    counts = {"odd": 0, "four": 0, "six_wedge": 0}
    for scale in (24, 31, 40):
        for k in (3, 4, 5, 6, 7):
            for row in ordered(scale, k):
                y = sum((-1)**j * max(0, scale - 2*sum(A))
                        for j in range(k+1) for A in combinations(row, j))
                if k % 2:
                    assert y == 0
                    counts["odd"] += 1
                elif k == 4:
                    assert y <= 0
                    counts["four"] += 1
                else:
                    t2 = scale - 2*row[-1]
                    if 0 <= t2 <= 2*row[1]:
                        assert y == -2 * min(t2, 2*row[0])
                        counts["six_wedge"] += 1
    return counts


def verify():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pl, ph = down(16*a - 4*d), up(16*b - 4*c)
    el, eh = eta_bounds(3)
    fl, fh = eta_bounds(5)
    l2, h2 = log_bounds(2)
    l3, h3 = log_bounds(3)
    il = 2*fl - ph**2*eh/3 + pl**4*l2/60
    ih = 2*fh - pl**2*el/3 + ph**4*h2/60
    cl, ch = (l3 - Q(2, 3))/8, (h3 - Q(2, 3))/8
    cost = Q(144, 37)
    target = (2 - 2*h2, 2 - 2*l2)
    pos = (il + Q(28, 25)*cl, ih + Q(28, 25)*ch)
    assert cost * (ih + ch) < target[0]
    assert pos[0] > Q(164, 1000)
    assert cost * pos[0] > Q(638, 1000) > target[1]

    # Enclose v in the separated three-factor integral with monotone boxes.
    step = Q(11, 12500)
    vl = vh = Q()
    for j in range(500):
        x = Q(1, 25) + j*step
        y = x + step
        ll = log_bounds(Q(12, 25) / (Q(13, 25) - x))[0]
        hh = log_bounds(Q(12, 25) / (Q(13, 25) - y))[1]
        vl += down(step*ll / (3*y*(1-y)))
        vh += up(step*hh / (3*x*(1-x)))
    assert y == Q(12, 25)
    assert Q(539, 1000) < vl < vh < Q(545, 1000)
    jl, jh = log_bounds(Q(999, 510))
    log12hi = log_bounds(12)[1]
    cap = 1 + log12hi / (2*Q(539, 1000))
    assert cap < Q(331, 100) < cost
    floor = Q(1, 4*236) / jh
    assert floor > Q(157, 100000)
    assert Q(400, 101) > Q(392, 100) > cost + Q(1, 100)

    return {
        "intervals_outward": {
            "I6": enclosure(il, ih), "C0": enclosure(cl, ch),
            "cost_coefficient_times_I6_plus_C0": enclosure(cost*(il+cl), cost*(ih+ch)),
            "required_margin": enclosure(*target),
            "I6_plus_28_over_25_C0": enclosure(*pos),
            "coefficient_times_improved_lower_bound": enclosure(cost*pos[0], cost*pos[1]),
            "three_factor_v": enclosure(vl, vh),
            "J": enclosure(jl, jh),
            "amplitude_cap_using_0.539": enclosure(cap, cap),
            "reciprocal_4_times_236_times_J": enclosure(floor, Q(1, 4*236)/jl),
        },
        "finite_kernel_tests": kernel_tests(),
        "scope": "Exact numerical enclosures and finite sign examples only. No prime-density assertion."
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
