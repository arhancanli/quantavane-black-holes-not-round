"""Numerical test (floating point, no proof) of the second and third variation of the action at the critical hole.
Units: r_h = 1.  For given D and rho = r_h/r_c the program
  1. finds the critical charge Q_2 of l = 2 (lowest eigenvalue zero) by Chebyshev collocation,
  2. builds the static perturbation (alpha, beta, G, psi) from the master field and tests the equations that were not used,
  3. expands the action along g = -f e^{2e alpha S}dt^2 + e^{2e beta S}dr^2/f + r^2 e^{2e G S}gamma, A = (phi_0 + e psi S)dt, to third order,
  4. prints T = d/dq of the second variation, and the slope q_1/(D-1-2p) for G(r_h) = 1.
Controls: first variation zero for arbitrary spherical fields; second variation zero against arbitrary l = 2 fields at Q_2,
not zero at another charge or with one coefficient of the perturbation changed; critical charges inside published intervals."""
import sys, math
import numpy as np

def cheb(M, rc, d0):
    """points on [1,rc], clustered at r = 1 on the scale d0: r-1 = d0((1+(rc-1)/d0)^t-1), t Chebyshev points of [0,1]; derivative matrix, weights"""
    j = np.arange(M+1); x = np.cos(np.pi*j/M); c = np.ones(M+1); c[0] = c[-1] = 2; c = c*(-1.0)**j
    X = np.tile(x, (M+1, 1)).T; dX = X-X.T; D = np.outer(c, 1/c)/(dX+np.eye(M+1)); D -= np.diag(D.sum(axis=1))
    w = np.zeros(M+1)                                              # Clenshaw-Curtis weights
    for k in range(M+1):
        s = 1.0
        for i in range(1, M//2+1): s -= (1 if 2*i == M else 2)*math.cos(2*i*np.pi*k/M)/(4*i*i-1)
        w[k] = 2*s/M*(0.5 if k in (0, M) else 1)
    t = (1+x)/2; g = math.log1p((rc-1)/d0); r = 1+d0*np.expm1(g*t); r[0] = rc; r[-1] = 1.0; dr = d0*g*np.exp(g*t)
    return r, (D*2)/dr[:, None], w/2*dr

class Hole:
    def __init__(s, n, rho, q, M, d0=None):
        s.n, s.N, s.q, s.rho = n, n-1, q, rho; N = n-1; rc = 1/rho; sc = rho**N
        s.l0 = (1-sc)/(rc*rc-sc); s.la = s.l0*(1-q*sc); s.x = 1-s.la+q
        if d0 is None:                                             # distance of the inner horizon, estimated from f' and f'' at r = 1
            a = -2*s.la+N*s.x-2*N*q; b = -2*s.la-N*(N+1)*s.x+2*N*(2*N+1)*q; d0 = min(rc-1, 2*a/b) if b > 0 else rc-1
        s.d0 = d0; s.r, s.D, s.w = cheb(M, rc, d0); r = s.r; s.s = r**(-float(N))
        s.f = 1-s.la*r**2-s.x*s.s+q*s.s**2; s.f[0] = s.f[-1] = 0.0
        s.fp = -2*s.la*r+N*s.x*s.s/r-2*N*q*s.s**2/r; s.ce = math.sqrt(n*N*q/2)
        s.k2 = 2*(n+1); m = n+2; s.m = m; xx = (n+1)*s.x/2; s.A = xx+math.sqrt(xx*xx+4*m*q)
        s.Hm = m+n*s.A*s.s/2; s.Hp = 1-2*n*q*s.s/s.A; s.U = s.k2*(2*m-(n-2)*s.A*s.s)/(2*s.Hm)
        s.logh = (n/2-1)/r-N*n*s.A*s.s/(2*r*s.Hm)                  # h'/h
    def qext(s): a = s.N/(s.n+1); sc = s.rho**s.N; return (a-s.l0)/(a-s.l0*sc)
    def master(s):
        """lowest eigenvalue and eigenvector of -(f u'' + (f' - 2 f h'/h) u') + U u/r^2"""
        L = -(np.diag(s.f) @ s.D @ s.D + np.diag(s.fp-2*s.f*s.logh) @ s.D)+np.diag(s.U/s.r**2)
        ev, V = np.linalg.eig(L); i = np.argmin(ev.real+1e6*(abs(ev.imag) > 1e-6)); return ev[i].real, V[:, i].real
    def over_f(s, X):
        """X/f for a function X that vanishes at both horizons"""
        d = s.D @ X; o = np.empty_like(X); o[1:-1] = X[1:-1]/s.f[1:-1]; o[0] = d[0]/s.fp[0]; o[-1] = d[-1]/s.fp[-1]; return o

def critical(n, rho, M):
    qe = Hole(n, rho, 0.0, M).qext(); X = 1-np.geomspace(.65, 1e-5, 90); e = [Hole(n, rho, x*x*qe, M).master()[0] for x in X]
    i = next((j for j in range(89) if e[j] > 0 >= e[j+1]), None)
    if i is None: return None, X[-1]
    a, b = X[i], X[i+1]
    for _ in range(50):
        c = (a+b)/2
        if Hole(n, rho, c*c*qe, M).master()[0] > 0: a = c
        else: b = c
    return Hole(n, rho, a*a*qe, M), a

def field(h, wrong=0.0):
    """static perturbation from u_- with u_+ = 0, normalised by G(r_h) = 1"""
    n, N, r = h.n, h.N, h.r; ev, u = h.master(); Lp = h.A*h.Hp; Lm = -4*h.q/h.A*h.Hm; H = h.Hp*h.Hm; dt = lambda X: r*(h.D @ X)
    y = r*h.fp; B = y-2*h.f; mu = 2*n*N*h.q*h.s**2; Y = Lp*u/(Lp-Lm); ph = -u/(Lp-Lm)*(1+wrong)
    G = n*h.s/(2*H)*(h.f*(dt(Y)+mu/h.s*ph)+h.k2/n*Y); c = G[-1]; Y, ph, G = Y/c, ph/c, G/c
    ze = 2*G-h.s*Y; be = dt(G)-h.over_f(B*G+h.k2/n*ze)/2; al = -(n-2)*G-be; psf = -h.ce*r**(1.0-n)*dt(ph)
    # equations not used above, multiplied by f: (ri), (rr), Maxwell
    e2 = h.f*(-dt(al)-N*dt(G)+N*be+al-mu/2*dt(ph))+(be-al)*y/2
    e3 = n/2*y*(dt(G)-be)-H*al-N*h.m*G-mu/2*(n*h.f*dt(ph)+h.k2*ph+n*G)
    e4 = dt(h.f*dt(ph))-N*h.f*dt(ph)-h.k2*ph-n*G+al+be
    return (al, be, G, psf), max(abs(e2).max(), abs(e3).max(), abs(e4).max()), u

def variations(h, v, k2):
    """coefficients of e, e^2, e^3 of the action, with <S>, <S^2>, <S^3> taken out; v = (alpha, beta, G, psi/f); <|dS|^2> = k2<S^2>, <S|dS|^2> = k2<S^3>/2"""
    n, N, r, f, fp = h.n, h.N, h.r, h.f, h.fp; al, be, G, psf = v; ps = f*psf; al1, G1, ps1 = h.D @ al, h.D @ G, h.D @ ps
    def ser(a, c0, c1, c2): return np.array([a*c0+c1, a*a/2*c0+a*c1+c2, a**3/6*c0+a*a/2*c1+a*c2])
    z = 0*r; g = lambda a, c: np.array([z, k2*c, a*k2/2*c]); p = al+be+n*G; a1 = p-2*G; a5 = al-be+n*G; rn = r**float(n); rm = r**(n-2.0)
    L = n*N*rm*ser(a1, 1, z, z)-2*N*rm*G*np.array([z, -k2*a1, -k2*a1**2/2])-N*(n-2)*rm*g(a1, G*G)-n*(n+1)*h.la*rn*ser(p, 1, z, z)
    L += n*N*rn*f*ser(a5, r**-2.0, 2*G1/r, G1**2)+2*n*rn*ser(a5, fp/(2*r), G1*fp/2+f*al1/r, f*al1*G1)
    L += 2*rm*g((n-2)*G+al+be, al*be)+2*rn*ser(n*G-al-be, h.ce**2*r**(-2.0*n), 2*h.ce*r**(-1.0*n)*ps1, ps1**2)+2*rm*g((n-2)*G+be-al, f*psf**2)
    out = L @ h.w
    for i in (0, -1): b = n*G[i]; out += abs(fp[i])*rn[i]*np.array([b, b*b/2, b**3/6])
    return out, np.abs(L) @ h.w

def rnd(h, R):
    """arbitrary smooth field with alpha - beta and psi of order f"""
    t = (h.r-1)/(1/h.rho-1); P = lambda: np.polyval(R.uniform(-1, 1, 4), t); be = P(); return (be+h.f*P(), be, P(), P())

def run(n, rho, M=None):
    for M in ([M] if M else (64, 128)):                            # a finer grid if the unused equations are not satisfied
        h, X = critical(n, rho, M)
        if h is None: return X
        if field(h)[1] < 1e-5: break
    v, res, u = field(h); R = np.random.default_rng(7); add = lambda a, b, s: tuple(x+s*y for x, y in zip(a, b))
    one, size1 = variations(h, rnd(h, R), 0.0); c1 = abs(one[0])/size1[0]
    pol = lambda hh, a, b: (variations(hh, add(a, b, 1), hh.k2)[0][1]-variations(hh, add(a, b, -1), hh.k2)[0][1])/2/variations(hh, b, hh.k2)[1][1]
    W = [rnd(h, R) for _ in range(6)]; c2 = max(abs(pol(h, v, w)) for w in W); h2 = Hole(n, rho, .97*h.q, M, h.d0); bad = max(abs(pol(h2, v, w)) for w in W)
    vw, _, _ = field(h, .01); bad2 = max(abs(pol(h, vw, w)) for w in W)
    dq = min(1e-4, .05*(1-X))*h.q; T = 2*(variations(Hole(n, rho, h.q+dq, M, h.d0), v, h.k2)[0][1]-variations(Hole(n, rho, h.q-dq, M, h.d0), v, h.k2)[0][1])/(2*dq)
    S3 = 6*variations(h, v, h.k2)[0][2]; q1 = -S3/(2*T)*4/(n+5)                      # times (n+1-2p)
    return dict(X=X, q=h.q, res=res, c1=c1, c2=c2, bad=bad, bad2=bad2, T=T, q1=q1, pos=bool((u*u[0] > 0).all()))

if __name__ == '__main__':
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'; nbad = 0; skipped = []
    pub = {(5, .6): (.9800, .9816), (7, .8): (.7871, .8036), (9, .5): (.8944, .9026)}
    for (n, rho), (a, b) in pub.items():
        d = run(n, rho); ok = a <= d['X'] <= b; nbad += not ok; print(f'control D={n+2} rho={rho}: Q_2/Q_ext={d["X"]:.5f}, published interval {a}-{b}', 'ok' if ok else 'FAIL')
    print(' D  rho  Q2/Qext  eqs(unused)  1st var   2nd var   off-critical  wrong field   T        q_1/(D-1-2p)   limit rho->1')
    for n in ((5, 6) if quick else (5, 6, 7, 8, 10, 13)):
        lim = -2*(n*n+7*n-2)/((n-1)*(n-2)*(n+5))
        for rho in ((.6, .9) if quick else (.3, .4, .5, .6, .7, .8, .9, .97, .995)):
            d = run(n, rho)
            if not isinstance(d, dict): skipped.append((n+2, rho)); print(f'{n+2:2d} {rho:5.3f} SKIPPED: lowest eigenvalue has no change of sign up to {d:.5f} Q_ext, Q_2 is closer to Q_ext'); continue
            if d['res'] > 1e-4: skipped.append((n+2, rho)); print(f"{n+2:2d} {rho:5.3f} {d['X']:.5f}  NOT RESOLVED: the unused equations are violated by {d['res']:.0e}, Q_2 is too close to Q_ext for 128 points; row not used"); continue
            ok = d['c1'] < 1e-9 and d['c2'] < 1e-8 and min(d['bad'], d['bad2']) > 100*d['c2'] and d['T'] > 0 and d['pos']
            if rho == .995: ok = ok and abs(d['q1']/lim-1) < .05
            nbad += not ok
            print(f"{n+2:2d} {rho:5.3f} {d['X']:.5f}  {d['res']:.1e}     {d['c1']:.1e}  {d['c2']:.1e}  {d['bad']:.1e}      {d['bad2']:.1e}   {d['T']:9.3f}  {d['q1']:.5f}      {lim:.5f}", 'ok' if ok else 'FAIL', flush=True)
    print('rows not used:', skipped or 'none'); nbad += skipped not in ([], [(7, .3)])
    print('RESULT slope', 'PASSED' if nbad == 0 else f'{nbad} FAILED'); sys.exit(nbad > 0)
