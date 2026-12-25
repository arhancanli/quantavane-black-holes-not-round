"""Numerical test (floating point, no proof) of the branch in the limit r_h -> r_c, where the region between the horizons is a warped product.
Metric e^{2 phi(s)} (unit dS_2) + ds^2 + B(s)^2 dOmega_{n-1}, field strength c vol(dS_2), fixed Lambda.  The non-linear ordinary differential equations are
solved by shooting from a pole to the equator; nothing from the perturbation theory is used, except to start the search.
Printed for amplitudes e of both signs:  slope = (q - qhat)/e  against  -2(n^2+7n-2)/((n-2)(n+5)),
and the area minus the area of the round solution with the same Lambda and the same charge, against n^2(n-2)^2 (q-qhat) e^2/(3(n+3)(1-n qhat)).
Controls: the constraint (an equation that is not used) stays zero; the round solution has zero amplitude; a wrong exponent in the field strength breaks the constraint."""
import sys, math

def shoot(n, L2, c, p0, steps=1500, wrong=0):
    """L2 = 2 Lambda. Returns phi'(equator), phi(equator), int B^{n-1}, int B^{n-1}e^{-2 phi}, largest constraint residual"""
    N = n-1; e4 = 4+wrong
    K1 = lambda p: L2/n+2/n*c*c*math.exp(-e4*p); K2 = lambda p: L2/n-2*N/n*c*c*math.exp(-e4*p)
    def rhs(y):
        B, b, p, u = y[:4]; X = b/B
        return (b, (n-2)*(1-b*b)/B-2*u*b-K1(p)*B, u, math.exp(-2*p)-N*u*X-2*u*u-K2(p), B**N, B**N*math.exp(-2*p))
    def step(y, h):
        a = rhs(y); b = rhs([y[i]+h/2*a[i] for i in range(6)]); d = rhs([y[i]+h/2*b[i] for i in range(6)]); g = rhs([y[i]+h*d[i] for i in range(6)])
        return [y[i]+h/6*(a[i]+2*b[i]+2*d[i]+g[i]) for i in range(6)]
    p2 = (math.exp(-2*p0)-K2(p0))/n; b3 = -(K1(p0)+2*p2)/(6*N); s = 2e-3
    y = [s+b3*s**3, 1+3*b3*s*s, p0+p2*s*s/2, p2*s, s**n/n, s**n/n*math.exp(-2*p0)]; H = 1.6*math.sqrt(N/K1(p0))/steps; worst = 0
    def cons(y):                                                   # ss equation with B'', phi'' inserted, times B^2
        B, b, p, u = y[:4]; r = rhs(y); return (-N*r[1]/B-2*(r[3]+u*u)-K1(p))*B*B
    while True:                                                    # small steps near the pole, where the equations are singular
        h = min(H, s/40); z = step(y, h)
        if z[1] <= 0: break
        y = z; s += h; worst = max(worst, abs(cons(y)))
    lo, hi = 0.0, h
    for _ in range(60):
        t = (lo+hi)/2
        if step(y, t)[1] > 0: lo = t
        else: hi = t
    y = step(y, (lo+hi)/2); return y[3], y[2], y[4], y[5], worst

def round_(n, L2, c):
    """phi, radius squared, area/omega_{n-1}, charge of the round solution"""
    N = n-1; k = 2*N/n*c*c; y = (-1+math.sqrt(1+4*k*L2/n))/(2*k); K1 = L2/n+2/n*c*c*y*y; a2 = N/K1
    I = math.sqrt(math.pi)*math.gamma(n/2)/math.gamma((n+1)/2); A = a2**(n/2)*I; return -math.log(y)/2, a2, A, c*y*A

def secant(F, a, b, tol):
    fa, fb = F(a), F(b)
    for _ in range(40):
        if fb == fa: break
        a, b, fa = b, b-fb*(b-a)/(fb-fa), fb
        if abs(b-a) < tol: break
        fb = F(b)
    return b

def run(n, amps):
    N = n-1; qh = 2/(N*(n-2)); F0 = N*(1-n*qh); L2 = n*N*(1-qh); ch = math.sqrt(n*N*qh/2)/F0; bad = 0
    lim = -2*(n*n+7*n-2)/((n-2)*(n+5)); r0 = round_(n, L2, ch); s0 = shoot(n, L2, ch, r0[0]); w = shoot(n, L2, ch, r0[0]+.01, wrong=.5)[4]
    ok = abs(r0[1]-1) < 1e-12 and abs(s0[0]) < 1e-9 and abs(s0[1]-r0[0]) < 1e-9 and w > 1e-4; bad += not ok
    print(f'D={n+2}: round solution: radius^2-1 = {r0[1]-1:.1e}, amplitude {s0[1]-r0[0]:.1e}; control with wrong exponent, constraint = {w:.1e}', 'ok' if ok else 'FAIL')
    def q_of(c):                                                   # parameter q of the round solution with field constant c
        k = L2*math.exp(2*round_(n, L2, c)[0]); return (n-k)/(n*(1-k))
    ext = []
    for e in amps:
        d = -(n-2)/2*e*n                                           # first guess of phi(pole) - phi_round
        def G(c, p0): return shoot(n, L2, c, p0)[0]/(p0-round_(n, L2, c)[0])
        p0 = r0[0]+d; c = secant(lambda c: G(c, p0), ch*(1-.2*e), ch*(1-.5*e), 1e-13); s = shoot(n, L2, c, p0)
        e1 = -2*(p0-s[1])/((n-2)*(n+1)); Q = c*2*s[3]
        cr = secant(lambda c: round_(n, L2, c)[3]-Q, c, c*(1+1e-4), 1e-15); q = q_of(cr); A = 2*s[2]; dA = A/round_(n, L2, cr)[2]-1
        pred = n*n*(n-2)**2*(q-qh)*e1*e1/(3*(n+3)*(1-n*qh)); ext.append((e1, (q-qh)/e1, dA/pred))
        ok = s[4] < w/100 and abs(s[0]) < 1e-9 and (q-qh)*e1 < 0 and dA*(q-qh) > 0; bad += not ok
        print(f'  e={e1:+.5f} q-qhat={q-qh:+.6f} slope={(q-qh)/e1:.5f} (predicted at e=0: {lim:.5f})  area difference={dA:+.4e}  /predicted={dA/pred:.4f}  constraint={s[4]:.0e}', 'ok' if ok else 'FAIL')
    def at0(k):                                                    # polynomial of degree 3 through the four points, value at e = 0
        return sum(a[k]*math.prod(b[0]/(b[0]-a[0]) for b in ext if b is not a) for a in ext)
    m1, m2 = at0(1), at0(2); ok = abs(m1/lim-1) < 5e-3 and abs(m2-1) < 1e-2; bad += not ok
    print(f'  interpolated to e=0: slope {m1:.5f} / {lim:.5f}, area ratio {m2:.4f} / 1', 'ok' if ok else 'FAIL', flush=True); return bad

if __name__ == '__main__':
    bad = sum(run(n, [a*(5/n)**2 for a in (.01, -.01, .002, -.002)]) for n in ((5, 6) if 'quick' in sys.argv else (5, 6, 7, 8, 10, 13)))
    print('RESULT limit_branch', 'PASSED' if bad == 0 else f'{bad} FAILED'); sys.exit(bad > 0)
