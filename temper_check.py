"""temper_check.py — check Chapter Four's q against Python, through PyKX.

Run from the repo root (any time; it loads the q files itself):

    python3 temper_check.py

Five checks, each printed and appended to temperData.txt:
  1. Exact: the slice sampler, transcribed into NumPy (stepping out, shrinking, the level), fed the
     uniforms q drew, must give the same chain to rounding.
  2. Exact: the swap step, the same way: the same permutation and the same rejection probabilities.
  3. Slice sampling against known distributions: a normal and a Student-t with 3 degrees of freedom.
  4. Tempering against posteriors integrated on a grid by SciPy: the two hills' weights, the dealers'
     two prices, and the three evidences of Lab B3.
  5. Lab C1's period posterior against brute force: phase, share and jitter summed out on a grid.
Needs: pykx numpy scipy."""
import numpy as np, pykx as kx
from scipy import stats
from scipy.special import gammaln, logsumexp

kx.q('system"l models.q"; system"S 42"')
out = []
def say(s=""):
    print(s); out.append(s)
def ok(b): return "PASS" if b else "FAIL"
def val(x): return float(kx.q(x).py())

say("── temper_check.py: q against Python ──")

# ---------- 1 · the slice sampler, as loops -----------------------------------
def slice_numpy(f, w, m, x0, f0, u):
    ly = f0 + np.log(u[0])                          # the level
    l = x0 - w * u[1]; r = l + w                    # an interval of width w around x0
    j = int(np.floor(m * u[2])); k = (m - 1) - j
    while j > 0 and ly < f(l): l -= w; j -= 1       # step out
    while k > 0 and ly < f(r): r += w; k -= 1
    for ui in u[3:]:                                # shrink until a point is on the slice
        x1 = l + (r - l) * ui; f1 = f(x1)
        if f1 >= ly: return x1, f1
        if x1 < x0: l = x1
        else: r = x1
    return x0, f0
def sweep_numpy(lp, D, m, th, U):
    s = lp(th); o = []
    for Ui in U:
        for d, u in zip(D, Ui):
            t, s = slice_numpy(lambda t: lp(th + t * d), 1.0, m, 0.0, s, u); th = th + t * d
        o.append(th)
    return np.array(o)
def cor_lp(r): return lambda x: -.5 * (x[0]**2 + x[1]**2 - 2 * r * x[0] * x[1]) / (1 - r * r)
kx.q('U:(500;2;.sl.NU)#1-(1000*.sl.NU)?1f; D:(2 0.5;-0.3 1f); c:.sl.runz[.a.cor 0.9;D;10;0 0f;U]')
U = kx.q('raze raze U').np().reshape(500, 2, -1); cq = kx.q('raze c').np().reshape(-1, 2)[-500:]
cn = sweep_numpy(cor_lp(.9), np.array([[2, .5], [-.3, 1]]), 10, np.zeros(2), U)
d = np.abs(cq - cn).max()
say(f"1 · exact, slice sweeps along two directions (ρ 0.9), 500 sweeps: max |q − NumPy| = {d:.1e}  {ok(d < 1e-9)}")

# ---------- 2 · the swap step ----------------------------------------------------
kx.q('be:.pt.lad0[8;3f]; s:.pt.init[.hill.lg;(8;2)#4*.mc.nrm 16]; us:(1-4?1f;1-3?1f); a:.pt.swapz[be;0;us 0;s]; b:.pt.swapz[be;1;us 1;a]')
be = kx.q('be').np(); ll = kx.q('s`ll').np().copy(); ID = np.arange(8); rej = np.zeros(7)
for par, u in ((0, kx.q('us 0').np()), (1, kx.q('us 1').np())):
    for i, ui in zip(range(par, 7, 2), u):
        dl = (be[i] - be[i+1]) * (ll[i+1] - ll[i]); rej[i] += 1 - min(1, np.exp(dl))
        if np.log(ui) < dl: ll[[i, i+1]] = ll[[i+1, i]]; ID[[i, i+1]] = ID[[i+1, i]]
d = max(np.abs(ll - kx.q('b`ll').np()).max(), np.abs(rej - kx.q('b`rej').np()).max())
say(f"2 · exact, even then odd swaps on eight rungs: same walkers {bool((ID == kx.q('b`id').np()).all())}, max difference {d:.1e}  {ok(d < 1e-12 and (ID == kx.q('b`id').np()).all())}")

# ---------- 3 · known distributions -------------------------------------------------
for nm, q, dist in [("N(0,1), w 2", '.a.vec', stats.norm()), ("Student-t(3), w 2", '{neg 2*log 1+(x wsum x)%3}', stats.t(3))]:
    x = kx.q(f'(.sl.run[{q};.sl.axes enlist 2f;50;enlist 0f;20000]`draws)[;0]').np()[::5]
    p = stats.kstest(x, dist.cdf).pvalue
    say(f"3 · slice, {nm}: every 5th of 20,000 draws, KS p = {p:.3f}  {ok(p > .001)}")

# ---------- 4 · tempering against integrals -------------------------------------------
kx.q('''go:{[lg;w;TH;n] k:.pt.kSl[lg;.sl.axes w;20]; t:.pt.tune[k;.pt.lad0[count TH;3f];.pt.init[lg;TH];5;200]; .pt.run[k;t`be;1b;t`s;n]}''')
ln = lambda x, m, s: -.5 * ((np.log(x) - m) / s)**2 - np.log(s * x) - .5 * np.log(2 * np.pi)
kx.q('h:go[.hill.lg;5 5f;8#enlist 4 4f;10000]')
p, z = val('avg .hill.left h`cold'), val('.pt.stone h')
say(f"4 · two hills, every walker started on the right: left share {p:.3f} (truth 0.300), log evidence {z:+.3f} (truth 0)  {ok(abs(p - .3) < .05 and abs(z) < .1)}")
y = kx.q('.dl.q').np(); M = np.linspace(97, 100.2, 1281); S = np.exp(np.linspace(np.log(.04) - 1.8, np.log(.04) + 1.8, 301))
L = -np.log(np.pi * S[None]) * len(y) - np.log1p(((y[:, None, None] - M[None, :, None]) / S[None, None])**2).sum(0) \
    + stats.norm(98.6, .5).logpdf(M)[:, None] + ln(S, np.log(.04), .3)[None] + np.log(S)[None]
zt = logsumexp(L) + np.log((M[1] - M[0]) * np.log(S[1] / S[0])); pm = np.exp(L - logsumexp(L)).sum(1); pt = pm[M < 98.6].sum()
kx.q('d:go[.dl.lg .dl.q;0.5 0.05;8#enlist 98.2 0.04;10000]')
p, z = val('avg 98.6>(d`cold)[;0]'), val('.pt.stone d')
say(f"4 · eight dealers: P(lower price) {p:.3f} (grid {pt:.3f}), log evidence {z:.3f} (grid {zt:.3f})  {ok(abs(p - pt) < .05 and abs(z - zt) < .1)}")
r = kx.q('.rg.data[]').np(); n = len(r); ls = np.linspace(-4, 3, 561); s = np.exp(ls); dl = ls[1] - ls[0]
c0 = -.5 * np.log(2 * np.pi)
Z1 = logsumexp(n * c0 - n * ls - .5 * (r @ r) / s**2 + ln(s, 0, 1) + ls) + np.log(dl)
g = np.linspace(-1.6, 2.2, 153); G = np.exp(g); P = (np.arange(80) + .5) / 80
N = np.exp(c0 - g[:, None] - .5 * r[None]**2 / G[:, None]**2); pr = ln(G, 0, 1) + g
T = [logsumexp(np.array([[np.log(q * N[i] + (1 - q) * N[j]).sum() + pr[i] + pr[j] for j in range(0, 153)] for i in range(0, 153)])) for q in P[::2]]
Z2 = logsumexp(T) + np.log(2 / 80) + 2 * np.log(g[1] - g[0])
V = 2 + np.exp(np.linspace(-4, 5, 181)); g3 = np.linspace(-1.2, .8, 161); G3 = np.exp(g3)
K = np.array([[n * (gammaln((v + 1) / 2) - gammaln(v / 2) - .5 * np.log(v * np.pi)) - n * a - (v + 1) / 2 * np.log1p((r / b)**2 / v).sum()
               + ln(b, 0, 1) + a + np.log(.1) - .1 * (v - 2) + np.log(v - 2) for a, b in zip(g3, G3)] for v in V])
Z3 = logsumexp(K) + np.log((g3[1] - g3[0]) * 9 / 180)
kx.q('r:.rg.data[]; e1:.pt.stone go[.rg.one r;enlist 1f;10#enlist enlist 1f;4000]; e2:.pt.stone go[.rg.two r;0.3 1 1f;10#enlist 0.5 1 1f;4000]; e3:.pt.stone go[.rg.tee r;1 10f;10#enlist 1 5f;4000]')
for nm, q, t in (("one normal", 'e1', Z1), ("two regimes", 'e2', Z2), ("Student-t", 'e3', Z3)):
    z = val(q); say(f"4 · evidence, {nm}: {z:.2f} (grid {t:.2f})  {ok(abs(z - t) < .25)}")

# ---------- 5 · the clock ------------------------------------------------------------------
x = kx.q('.clk.x .clk.data[112;1b]').np(); C = np.linspace(20, 90, 3501)
W = (np.arange(40) + .5) / 40; J = 1.5 * np.exp(.5 * np.linspace(-2.5, 2.5, 11)); pj = stats.norm.pdf(np.linspace(-2.5, 2.5, 11)); pj /= pj.sum()
ph = np.arange(64) / 64; o = np.empty(len(C))
for i, c in enumerate(C):
    d = (c * x[None] - ph[:, None] + .5) % 1 - .5; t = []
    for s, q in zip(J, pj):
        b = s * c / 1800; g_ = np.exp(-.5 * (d / b)**2) / (b * np.sqrt(2 * np.pi))
        t.append(np.log(q) + np.log1p(W[:, None, None] * (g_[None] - 1)).sum(2))
    o[i] = logsumexp(np.array(t)) - np.log(40 * 64)
pc = np.exp(o - logsumexp(o)); per = 1800 / C; bf = logsumexp(o) - np.log(len(C))
kx.q('lg:.clk.lg .clk.x .clk.data[112;1b]; k:.pt.kSl[lg;.sl.axes .clk.w;8]; t:.pt.tune[k;.pt.lad0[12;2f];.pt.init[lg;.clk.start 12];5;100]; R:.pt.run[k;t`be;1b;t`s;40000]')
pq = kx.q('.clk.per R`cold').np(); z = val('.pt.stone R')
# the modes are visited in long spells, so the tolerance is three Monte Carlo standard errors from the ESS of each
# share, plus 0.02 for the grid; a fixed tolerance would fail a correct sampler on an unlucky seed
sh = []
for P_ in (37, 52, 26, 74):
    a = np.mean(abs(pq - P_) < .5); e = val(f'.gb.ess `float$0.5>abs (.clk.per R`cold)-{P_}')
    sh.append((P_, a, pc[abs(per - P_) < .5].sum(), .02 + 3 * np.sqrt(a * (1 - a) / max(e, 1)), e))
say("5 · the clock, 40,000 iterations: share of the posterior near " + ", ".join(f"{P_} s {a:.3f} ± {t:.3f} (grid {b:.3f}, ESS {e:.0f})" for P_, a, b, t, e in sh)
    + f"; log Bayes factor {z:.2f} (grid {bf:.2f})  " + ok(all(abs(a - b) < t for _, a, b, t, _ in sh) and abs(z - bf) < .4))

try: txt = open("temperData.txt").read()          # replace an earlier run's block rather than adding another
except FileNotFoundError: txt = ""
i = txt.find("\n── temper_check.py")
with open("temperData.txt", "w") as f:
    f.write((txt if i < 0 else txt[:i]).rstrip("\n") + "\n\n" + "\n".join(out) + "\n")
say("written to the end of temperData.txt")
