"""Bounded-degree existence test for q with Jac_(y,s)(p, s/y + q0) = s/y^2
(equation (2) of the paper, Section "Checks").

p = s + r(y, s), r in y^2 K[y,s];  q0 = sum c_ij y^i s^j, 0 <= i <= NY, 0 <= j <= NS.
A solution exists for the family p = s + c(y*h(s)); Theorem 1.1 says that none exists
(in any degree) when deg_y p is prime and p is not in the family.  This script only tests
the stated degree box.  Usage: python k3_class_linear.py 9 9
"""
import sys
import sympy as sp
y, s = sp.symbols('y s')

def test(p, NY, NS):
    cs = [[sp.Symbol('c_%d_%d' % (i, j)) for j in range(NS + 1)] for i in range(NY + 1)]
    q0 = sum(cs[i][j]*y**i*s**j for i in range(NY + 1) for j in range(NS + 1))
    q = s/y + q0
    expr = sp.expand((sp.diff(p, y)*sp.diff(q, s) - sp.diff(p, s)*sp.diff(q, y) - s/y**2)*y**2)
    eqs = sp.Poly(expr, y, s).coeffs()
    unknowns = [c for row in cs for c in row]
    A, b = sp.linear_eq_to_matrix(eqs, unknowns)
    M = sp.polys.matrices.DomainMatrix.from_Matrix(A.row_join(b)).convert_to(sp.QQ)
    rk_aug = M.rank()
    rk = sp.polys.matrices.DomainMatrix.from_Matrix(A).convert_to(sp.QQ).rank()
    return rk == rk_aug

cases = [
    ('family  k=3: s + 2w^2 + w^3, w = y(1+s)', s + 2*(y*(1+s))**2 + (y*(1+s))**3),
    ('family  k=2: s + w^2, w = y(1+3s)', s + (y*(1+3*s))**2),
    ('k=2, phi = 1+s (not a square)', s + y**2*(1+s)),
    ('k=3, phi3 = s-2 (not a cube)', s + y**2 + y**3*(s-2)),
    ('k=3, e = s (polynomial, deg 1)', s + s*y**2 + y**3),
    ('k=3, e = s^2 (even degree)', s + s**2*y**2 + y**3),
    ('k=3, e = 1/(1+s)^2 (even pole)', s + y**2 + y**3*(1+s)**3),
    ('k=3, e = 1/(1+s)', s + (1+s)*y**2 + y**3*(1+s)**3),
]
cases4 = [
    ('family  k=4: w^2(1+w)^2, w = y(1+s)', s + (y*(1+s))**2*(1 + y*(1+s))**2),
    ('k=4: s + y^2(y+s)^2      (H=1, m=s)', s + y**2*(y+s)**2),
    ('k=4: s + y^2(1+s*y)^2    (H=s, m=1)', s + y**2*(1+s*y)**2),
    ('k=4: s + y^2(1+s^2*y)^2  (H=s^2)', s + y**2*(1+s**2*y)**2),
    ('k=4: s(1+y^2)^2          (phi4 = s)', s*(1+y**2)**2),
    ('k=4: s + y^2 + s*y^4', s + y**2 + s*y**4),
    ('k=4: s + s*y^2 + y^4', s + s*y**2 + y**4),
]
if len(sys.argv) > 3 and sys.argv[3] == '4':
    cases = cases4
NY, NS = int(sys.argv[1]), int(sys.argv[2])
for name, p in cases:
    print('%-45s solvable in box (%d,%d): %s' % (name, NY, NS, test(sp.expand(p), NY, NS)), flush=True)
