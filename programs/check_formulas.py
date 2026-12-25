"""Exact rational tests of the formulas of the limit r_h -> r_c and of the reduced equation.  Fractions only, no packages.
"check_formulas.py control": one coefficient is changed in each test, and every test must fail."""
import sys, random, itertools
from fractions import Fraction as Fr
W = Fr(1, 7) if 'control' in sys.argv else Fr(0)                   # the change
random.seed(5); res = []
def test(name, cases):
    good = sum(bool(c) for c in cases); ok = good == len(cases) if W == 0 else good == 0
    res.append(ok); print(f'{name}: {good} of {len(cases)} correct', 'ok' if ok else 'NOT AS EXPECTED')
rq = lambda n: Fr(random.randint(1, 99), 100*n)
# 1. V(w) = 2 F0 e^{nw} - 2 Lam e^{2w} + 2 c^2 e^{2Nw}: first derivative zero, second and third derivative at w = 0
c1, c2, c3, c4 = [], [], [], []
for n in range(5, 14):
    N = n-1; qh = Fr(2, N*(n-2))
    for _ in range(20):
        q = rq(n); d = [2*N*(1-n*q)*n**j-n*N*(1-q)*2**j+n*N*q*(2*N)**j for j in (1, 2, 3)]
        c1.append(d[0] == W and d[1] == 2*n*N*(n-2)*(1+(n-2)*q) and d[2] == 2*n*N*(n-2)*(n+2+3*n*(n-2)*q))
    c2.append(2*(n+1)+W == 2*N*(1+(n-2)*qh))                       # threshold of l = 2
    # 2. next charge: sigma_- = -2 F0
    q1 = Fr(2*n, N*(3*n-2)); F0 = N*(1-n*q1); k2 = 2*(n+1)
    c3.append((k2+F0)**2+W == F0**2+4*N*N*q1*k2 and qh < q1 < Fr(1, n) and all(l*(l+N) > 2*F0+4*N*N*q1 for l in range(4, 40)))
    # constraint of the limit for G = x, alpha = -(n-2)x/2, phi = -x/(2Nq)
    m = k2-n; c4.append(-n*F0+k2*Fr(n-2, 2)-N*m+W == n*N*q1*(n-k2/(2*N*q1)))
test('derivatives of V', c1); test('threshold of l = 2', c2); test('second charge', c3); test('constraint for the second charge', c4)
# 3. moments of x^T M x on the unit sphere of R^d, and tr M_p^3 / tr M_p^2 = d - 2p
def mom(M, k):
    d = len(M); tot = Fr(0)
    for ix in itertools.product(range(d), repeat=k):
        num = 1
        for i in range(d):
            for j in range(ix.count(i)): num *= 2*j+1
        den = 1
        for j in range(k): den *= d+2*j
        t = Fr(num, den)
        for i in ix: t *= M[i]
        tot += t
    return tot
c = []
for d in (3, 4, 5, 6):
    M = [random.randint(-4, 4) or 1 for _ in range(d-1)]; M.append(-sum(M))
    c.append(mom(M, 2) == Fr(2*sum(a*a for a in M), d*(d+2)) and mom(M, 3)+W == Fr(8*sum(a**3 for a in M), d*(d+2)*(d+4)))
test('moments', c); c, s1 = [], []
for n in range(5, 14):
    N = n-1; qh = Fr(2, N*(n-2))
    for p in range(1, (n+1)//2+1):
        a, b, r = n+1-p, -p, n+1-p; t2 = p*a*a+r*b*b; t3 = p*a**3+r*b**3; c.append(p*a+r*b == 0 and t3+W == t2*(n+1-2*p))
        s1.append(-(n+2+3*n*(n-2)*qh)/(2*(n-2))*Fr(4*(n+1-2*p), n+5)+W == -Fr(2*(n*n+7*n-2)*(n+1-2*p), (n-1)*(n-2)*(n+5)))
test('type p: tr M^3 / tr M^2', c); test('closed form of the slope', s1); c = []
# 4. reduced equation th M + c (M^2)_0 = 0 with two eigenvalues, and its linearisation
for n in range(5, 14):
    for p in range(1, (n+1)//2+1):
        r = n+1-p; a, b = Fr(r), Fr(-p); cc = Fr(random.randint(1, 9), 3); th = -cc*(a+b)+W; mean = (p*a*a+r*b*b)/(n+1)
        zero = th*a+cc*(a*a-mean) == 0 == th*b+cc*(b*b-mean); off = th+cc*(a+b) == 0
        c.append(zero and off and (th+2*cc*a)*(th+2*cc*b) < 0 and (p > 1 or (th+2*cc*b)*(-th) < 0))
test('reduced equation, both signs of the second variation', c)
# 5. n A - 2 H_- = -2 m at s = 1, H = H_+ H_-
c = []
for _ in range(50):
    n = random.randint(4, 12); m = random.randint(2, 40); A = Fr(random.randint(21, 90), 10); x = Fr(random.randint(5, 60), 10)
    q = (A*A-(n+1)*x*A)/(4*m); s = Fr(random.randint(1, 20), 20); Hm = m+n*A*s/2; Hp = 1-2*n*q*s/A
    c.append(n*A-2*(m+n*A/2)+W == -2*m and Hp*Hm == m+Fr(n*(n+1), 2)*x*s-n*n*q*s*s)
test('horizon formula', c)
print('RESULT check_formulas', 'control' if W else 'check', 'PASSED' if all(res) else 'FAILED'); sys.exit(not all(res))
