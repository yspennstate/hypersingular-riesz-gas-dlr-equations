"""Finite quadrature checks of unordered-pair insertion and the chamber affinity."""
from itertools import combinations
from math import cos, exp, pi, sin, sqrt


def insertion(m, bins, t):
    length = float(m)
    cell = length/bins
    potential = [float("inf")] + [(pi/length/sin(pi*k/bins))**2 for k in range(1,bins)]
    def kernel(i,j):
        return potential[(i-j) % bins]
    def weight(points):
        return exp(-t*sum(kernel(i,j) for i,j in combinations(points,2)))
    def test(i, rest):
        return (1+cos(2*pi*i/bins)/3)*(1+sum(cos(2*pi*(i-j)/bins) for j in rest)/(2*m))
    full_z = lhs = 0.
    for points in combinations(range(bins),m):
        prob = weight(points)*cell**m
        full_z += prob
        lhs += prob*sum(test(i, tuple(j for j in points if j!=i)) for i in points)
    prev_z = inserted = bare = 0.
    for rest in combinations(range(bins),m-1):
        prob = weight(rest)*cell**(m-1)
        prev_z += prob
        for i in range(bins):
            field = sum(kernel(i,j) for j in rest)
            new = prob*exp(-t*field)*cell
            inserted += new*test(i,rest)
            bare += new
    mean_ins = bare/(length*prev_z)
    activity = prev_z/full_z
    relative = abs(inserted/lhs-1)
    assert relative < 2e-11 and abs(activity*mean_ins-1) < 2e-11
    print(f"size={m} bins={bins} t={t:g} insertion relative error={relative:.3g}, "
          f"activity times mean insertion={activity*mean_ins:.12g}")


def affinity_two(bins, t, u):
    # Length-two circle, one relative coordinate survives translation.
    def z(v):
        return sum(exp(-v*(pi/(2*sin(pi*(j+.5)/bins)))**2) for j in range(bins))/bins
    return z((t+u)/2)/sqrt(z(t)*z(u))


if __name__ == "__main__":
    for n, bins in [(2,64),(3,40),(4,28)]:
        for t in (.03,.4):
            insertion(n, bins, t)
    for u in (.25,.6,1.2,2.5):
        t = 1.
        a = affinity_two(2048,t,u)
        a2 = affinity_two(4096,t,u)
        bound = (2*sqrt(t*u)/(t+u))**2
        assert a >= bound and abs(a-a2)<1e-12
        print(f"two-body affinity t=1, u={u}: {a:.9f}, analytic lower bound={bound:.9f}")
