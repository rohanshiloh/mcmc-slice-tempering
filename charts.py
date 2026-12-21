"""charts.py — the Measured charts in Chapter Four's labs, drawn from the bench/*.csv files that
chainDump[] (dump.q) writes. Run from the repo root, after it:

    python3 charts.py            # writes measured/A1.svg … measured/C1.svg

Each SVG uses the page's CSS variables (--s0, --sig, --sh, --fg, --muted, --line, --sheet), so it
follows the document's light and dark themes. Needs numpy and pandas only."""
import numpy as np, pandas as pd, math, os
B = os.environ.get("BENCH", "bench")
F = 'font-family="Schibsted Grotesk,sans-serif"'
M = 'font-family="JetBrains Mono,monospace"'
C0, C1, C2, REF = "var(--s0)", "var(--sig)", "var(--sh)", "var(--muted)"   # blue / orange / teal
rd = lambda f: pd.read_csv(os.path.join(B, f))

def esc(s): return str(s).replace("&", "&amp;").replace("<", "&lt;")
def T(x, y, s, size=11, fill="var(--muted)", anchor="start", fam=F, extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" {fam} font-size="{size}" fill="{fill}" {extra}>{esc(s)}</text>'
HALO = 'stroke="var(--sheet)" stroke-width="3" paint-order="stroke"'

def fmt(v):
    a = abs(v)
    if a == 0: return "0"
    if a >= 1000: return f"{v:,.0f}"
    if a >= 10: return f"{v:.0f}"
    if a >= 1: return f"{v:.2f}".rstrip("0").rstrip(".")
    if a >= 0.01: return f"{v:.3f}".rstrip("0").rstrip(".")
    return f"{v:.1e}"

class Panel:
    """One plot area: scales, recessive grid, axes, title."""
    def __init__(s, x, y, w, h, xl, yl, title, xt=None, yt=None, xlab="", ylab="", logx=False, logy=False, xfmt=fmt, yfmt=fmt):
        s.x, s.y, s.w, s.h, s.xl, s.yl, s.logx, s.logy = x, y, w, h, xl, yl, logx, logy
        s.o = [T(x, y - 12, title, 12, "var(--fg)", extra='font-weight="600"')]
        for v in (yt if yt is not None else np.linspace(*yl, 5)):
            yy = s.sy(v)
            s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="var(--line)" stroke-width="1"/>')
            s.o.append(T(x - 6, yy + 3.5, yfmt(v), 10, anchor="end", fam=M))
        for v in (xt if xt is not None else np.linspace(*xl, 5)):
            s.o.append(T(s.sx(v), y + h + 15, xfmt(v), 10, anchor="middle", fam=M))
        s.o.append(f'<line x1="{x}" x2="{x+w}" y1="{y+h}" y2="{y+h}" stroke="var(--muted)" stroke-width="1"/>')
        if xlab: s.o.append(T(x + w / 2, y + h + 31, xlab, 10.5, anchor="middle"))
        if ylab: s.o.append(T(x - 46, y + h / 2, ylab, 10.5, anchor="middle", extra=f'transform="rotate(-90 {x-46} {y+h/2})"'))
    def sx(s, v):
        a, b = s.xl
        if s.logx: v, a, b = math.log10(v), math.log10(a), math.log10(b)
        return s.x + (min(max(v, a), b) - a) / (b - a) * s.w
    def sy(s, v):
        a, b = s.yl
        if s.logy: v, a, b = math.log10(max(v, 1e-12)), math.log10(a), math.log10(b)
        return s.y + s.h - (min(max(v, a), b) - a) / (b - a) * s.h
    def line(s, xs, ys, col, w=2, dash="", tip="", op=1):
        pts = " ".join(f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs, ys))
        d = f' stroke-dasharray="{dash}"' if dash else ""
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="{w}" stroke-linejoin="round" stroke-opacity="{op}"{d}>{t}</polyline>')
    def band(s, xs, lo, hi, col, op=.18, tip=""):
        pts = [f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs, hi)] + [f"{s.sx(a):.1f},{s.sy(b):.1f}" for a, b in zip(xs[::-1], lo[::-1])]
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<polygon points="{" ".join(pts)}" fill="{col}" fill-opacity="{op}" stroke="none">{t}</polygon>')
    def hline(s, v, col=REF, lab="", dash="4 3", right=True):
        yy = s.sy(v)
        s.o.append(f'<line x1="{s.x}" x2="{s.x+s.w}" y1="{yy:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(s.x + s.w - 4 if right else s.x + 4, yy - 5, lab, 10, "var(--fg)", "end" if right else "start", extra=HALO))
    def vline(s, v, col=REF, lab="", dash="4 3", top=0):
        xx = s.sx(v)
        s.o.append(f'<line x1="{xx:.1f}" x2="{xx:.1f}" y1="{s.y}" y2="{s.y+s.h}" stroke="{col}" stroke-width="1.2" stroke-dasharray="{dash}"/>')
        if lab: s.o.append(T(xx + 5, s.y + 10 + top, lab, 10, "var(--fg)", extra=HALO))
    def bars(s, x0s, x1s, ys, col, tips, op=1):
        for a, b, v, t in zip(x0s, x1s, ys, tips):
            X0, X1 = s.sx(a) + 1, s.sx(b) - 1
            Y = s.sy(v); H = s.y + s.h - Y
            if H <= 0: continue
            r = min(3, (X1 - X0) / 2, H)
            s.o.append(f'<path d="M{X0:.1f},{s.y+s.h:.1f} V{Y+r:.1f} Q{X0:.1f},{Y:.1f} {X0+r:.1f},{Y:.1f} H{X1-r:.1f} Q{X1:.1f},{Y:.1f} {X1:.1f},{Y+r:.1f} V{s.y+s.h:.1f}Z" fill="{col}" fill-opacity="{op}"><title>{esc(t)}</title></path>')
    def dot(s, x, y, col, tip="", r=4.5, op=1, ring=True):
        st = ' stroke="var(--sheet)" stroke-width="1.5"' if ring else ""
        t = f"<title>{esc(tip)}</title>" if tip else ""
        s.o.append(f'<circle cx="{s.sx(x):.1f}" cy="{s.sy(y):.1f}" r="{r}" fill="{col}" fill-opacity="{op}"{st}>{t}</circle>')
    def label(s, x, y, txt, col="var(--fg)", anchor="start", dx=6, dy=-6, size=10.5):
        s.o.append(T(s.sx(x) + dx, s.sy(y) + dy, txt, size, col, anchor, extra=HALO))
    def svg(s): return "".join(s.o)

def legend(x, y, items):
    o, cx = [], x
    for lab, col, dash in items:
        if dash == "dot":
            o.append(f'<circle cx="{cx+9}" cy="{y-4}" r="4" fill="{col}"/>')
        else:
            d = f' stroke-dasharray="{dash}"' if dash else ""
            o.append(f'<line x1="{cx}" x2="{cx+18}" y1="{y-4}" y2="{y-4}" stroke="{col}" stroke-width="2.5"{d}/>')
        o.append(T(cx + 24, y, lab, 10.5, "var(--fg)"))
        cx += 34 + 6.2 * len(lab)
    return "".join(o)

def svg(W, H, aria, parts):
    return f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{esc(aria)}">' + "".join(parts) + "</svg>"

C3 = "var(--s1)"   # purple, a fourth series
DIV = "var(--bad)"

def contours(p, rho, sds=(1, 2, 3), col=REF):
    """ellipses of N(0, [1 ρ; ρ 1]) at 1, 2, 3 sd, drawn in a panel's data coordinates"""
    w, V = np.linalg.eigh(np.array([[1, rho], [rho, 1]]))
    t = np.linspace(0, 2 * np.pi, 120)
    for k in sds:
        pts = (V @ (np.sqrt(w)[:, None] * np.vstack([np.cos(t), np.sin(t)]))) * k
        p.line(pts[0], pts[1], col, 1, op=.45)

g_ = lambda v: f"{v:g}"
def hist(p, x, lo, hi, n, col, tip, op=.75, scale=None):
    """a histogram drawn as bars, its height as a density (or as a share of draws when scale='share')"""
    c, e = np.histogram(x, np.linspace(lo, hi, n + 1))
    h = c / len(x) if scale == "share" else c / len(x) / (e[1] - e[0])
    p.bars(e[:-1], e[1:], h, col, [tip(a, b, v) for a, b, v in zip(e[:-1], e[1:], c / len(x))], op)

# ───────────────────────── A1 ─────────────────────────
def a1():
    d = rd("a1_width.csv")
    xt = [.01, .1, 1, 10, 100, 1000]
    p = Panel(70, 40, 400, 230, (.007, 1500), (.3, 400), "Effective draws per 1,000 evaluations, N(0, 1)", xt=xt, yt=[1, 10, 100], logx=True, logy=True,
              xlab="random-walk step, or the slice's first width w (log scale)", ylab="ESS per 1,000 evaluations", xfmt=g_, yfmt=g_)
    for col_, c, lab in [("rwEssPer1k", C1, "random walk"), ("sliceEssPer1k", C0, "slice")]:
        p.line(d.width, d[col_], c, 2.2, tip=lab)
        for w, v in zip(d.width, d[col_]): p.dot(w, v, c, f"{lab}, {w:g}: {v:.1f} per 1,000 evaluations", 4)
    q = Panel(580, 40, 360, 230, (.007, 1500), (0, max(40, d.sliceEvals.max() * 1.08)), "What an update costs: evaluations", xt=xt, logx=True, xlab="first width w (log scale)", ylab="evaluations per update", xfmt=g_)
    q.line(d.width, d.sliceEvals, C0, 2.2)
    for w, v in zip(d.width, d.sliceEvals): q.dot(w, v, C0, f"w = {w:g}: {v:.1f} evaluations", 4)
    q.label(d.width.iloc[0], d.sliceEvals.iloc[0], "many steps out", "var(--muted)", dx=10, dy=4)
    q.label(1000, d.sliceEvals.iloc[-1], "a few more shrinks", "var(--muted)", "end", 0, -12)
    return svg(980, 325, f"Lab A1 measured. Left: effective draws per thousand evaluations against the random walk's step or the slice's first width, both from 0.01 to 1000. The random walk peaks near 2.4 at {d.rwEssPer1k.max():.0f} and collapses on either side; the slice sampler stays between {d.sliceEssPer1k.iloc[1:].min():.0f} and {d.sliceEssPer1k.max():.0f} from 0.1 to 1000. Right: evaluations per slice update, highest for tiny widths.",
               [p.svg(), q.svg(), legend(70, 318, [("random walk", C1, ""), ("slice", C0, "")])])

# ───────────────────────── A2 ─────────────────────────
def a2():
    d = rd("a2_rho.csv"); pa = rd("a2_paths.csv"); o = []
    for k, (nm, ttl, c) in enumerate([("axes", "Along the axes", C1), ("learned", "Along learned directions", C0)]):
        p = Panel(60 + k * 290, 40, 230, 230, (-3, 3), (-3, 3), f"{ttl}: 40 sweeps, ρ 0.99", xt=[-2, 0, 2], yt=[-2, 0, 2], xlab="x₁", ylab="x₂" if k == 0 else "")
        contours(p, .99); s = pa[pa.run == nm]
        p.line(s.x, s.y, c, 1.2, op=.8)
        for a, b in zip(s.x, s.y): p.dot(a, b, c, "", 2.2, .9, False)
        o.append(p.svg())
    q = Panel(680, 40, 260, 230, (-.4, 4.4), (.05, 400), "ESS per 1,000 evaluations", xt=range(5), yt=[.1, 1, 10, 100], logy=True, xlab="correlation ρ", xfmt=lambda v: g_(d.rho.iloc[int(v)]), yfmt=g_)
    for col_, c, lab in [("axesEssPer1k", C1, "axes"), ("learnedEssPer1k", C0, "learned directions")]:
        q.line(range(5), d[col_], c, 2.2)
        for i, v in enumerate(d[col_]): q.dot(i, v, c, f"{lab}, ρ = {d.rho.iloc[i]:g}: {v:.2f}", 4)
    return svg(980, 325, f"Lab A2 measured. Left and centre: forty slice sweeps on two coordinates with correlation 0.99 from the same corner; along the axes the chain creeps up the ridge, along learned directions it crosses it at once. Right: effective draws per thousand evaluations against correlation; the axes fall from {d.axesEssPer1k.iloc[0]:.0f} to {d.axesEssPer1k.iloc[-1]:.2f}, the learned directions stay near {d.learnedEssPer1k.median():.0f}.",
               o + [q.svg(), legend(60, 318, [("axes", C1, ""), ("learned directions", C0, "")])])

# ───────────────────────── A3 ─────────────────────────
def a3():
    w = rd("a3_walkers.csv"); dr = rd("a3_draws.csv"); la = rd("a3_ladder.csv"); n = rd("a3_rungs.csv"); o = []
    for k, r in enumerate([0, 2, 4, 7]):
        p = Panel(50 + k * 160, 40, 125, 125, (-13, 13), (-13, 13), f"β = {la.tuned.iloc[r]:.3g}", xt=[-8, 0, 8], yt=[-8, 0, 8] , yfmt=g_ if k == 0 else (lambda v: ""))
        s = dr[dr.rung == r].iloc[::2]
        for a, b in zip(s.x, s.y): p.dot(a, b, [C0, C2, C3, C1][k], "", 1.3, .4, False)
        o.append(p.svg())
    for k, (nm, ttl, c) in enumerate([("alternating", "Alternating pairs", C0), ("random", "Pairs at random", C1)]):
        p = Panel(50 + k * 325, 225, 290, 120, (0, 400), (-.4, 7.4), f"{ttl}: one walker's rung, 400 iterations", xt=[0, 100, 200, 300, 400], yt=[0, 7], xfmt=g_, yfmt=lambda v: "β=1" if v == 7 else "β=0")
        s = w[w.run == nm]; p.line(s.i, 7 - s.rung, c, 1.2); o.append(p.svg())
    q = Panel(760, 40, 185, 305, (2.6, 23), (0, n.tripsPer1kEvals.max() * 1.15), "Round trips per 1,000 evals", xt=[3, 5, 8, 12, 20], logx=True, xlab="rungs K (log scale)", xfmt=g_, yfmt=lambda v: f"{v:.1f}")
    for col_, c, lab in [("tripsPer1kEvals", C0, "alternating"), ("randomPer1kEvals", C1, "at random")]:
        q.line(n.rungs, n[col_], c, 2.2)
        for a, b in zip(n.rungs, n[col_]): q.dot(a, b, c, f"{lab}, {a} rungs: {b:.2f} round trips per 1,000 evaluations", 4)
    b = n.loc[n.tripsPer1kEvals.idxmax()]
    return svg(980, 405, f"Lab A3 measured. Top: draws at four rungs of the tuned ladder, from two separate hills at beta 1 to one broad cloud at beta 0. Bottom: one walker's rung over 400 iterations, crossing the ladder steadily when even and odd pairs alternate and wandering when they are chosen at random. Right: round trips per thousand evaluations against the number of rungs, highest at {int(b.rungs)} rungs when alternating.",
               o + [q.svg(), legend(50, 396, [("alternating", C0, ""), ("at random", C1, "")])])

# ───────────────────────── B1 ─────────────────────────
def b1():
    d = rd("b1_names.csv"); lab = [("∞" if str(v) in ("0W", "0Wj") or float(str(v).replace("0W", "1e18")) > 1e6 else str(v)) for v in d.nuTrue]
    hi = np.nanmax(d[["mh05", "mh5", "mh50", "slice1", "slice10", "slice100"]].values); lo = np.nanmin(d[["mh05", "mh5", "mh50", "slice1", "slice10", "slice100"]].values)
    yl = (max(.1, lo / 1.5), hi * 1.5); yt = [v for v in (.1, .3, 1, 3, 10, 30, 100, 300) if yl[0] <= v <= yl[1]]; o = []
    for k, (cols, ttl) in enumerate([((("mh05", C1, "step 0.5"), ("mh5", C3, "step 5"), ("mh50", REF, "step 50")), "One random-walk step for every name"), ((("slice1", C2, "w = 1"), ("slice10", C0, "w = 10"), ("slice100", "var(--fg)", "w = 100")), "One slice width for every name")]):
        p = Panel(70 + k * 320, 40, 270, 230, (-.4, 11.4), yl, ttl, xt=range(12), yt=yt, logy=True, xlab="the name's true ν", ylab="ESS of ν per 1,000 evaluations" if k == 0 else "", xfmt=lambda v: lab[int(v)], yfmt=g_)
        for c_, c, l in cols:
            p.line(range(12), d[c_], c, 2)
            for i, v in enumerate(d[c_]): p.dot(i, v, c, f"ν {lab[i]}, {l}: {v:.1f}", 3.6)
        o += [p.svg(), legend(70 + k * 320, 318, [(l, c, "") for _, c, l in cols])]
    q = Panel(700, 40, 240, 230, (-.4, 11.4), (2, 100), "ν: posterior mean and 90% band", xt=range(12), yt=[2, 5, 10, 20, 50, 100], logy=True, xlab="the name's true ν", xfmt=lambda v: lab[int(v)], yfmt=g_)
    for i, r in d.iterrows():
        q.line([i, i], [r.q05, r.q95], C0, 2.5, op=.5); q.dot(i, r.nuMean, C0, f"true ν {lab[i]}: mean {r.nuMean:.1f}, 90% {r.q05:.1f} to {r.q95:.1f}", 4)
        if lab[i] != "∞": q.o.append(f'<path d="M{q.sx(i)-6:.1f} {q.sy(float(lab[i])):.1f}h12" stroke="var(--sig)" stroke-width="2"/>')
    return svg(980, 325, f"Lab B1 measured. Left: effective draws of nu per thousand evaluations for twelve names under three random-walk step sizes; each step suits some names and fails others, the worst {d[['mh05','mh5','mh50']].min().min():.1f}. Centre: the slice sampler at widths 1, 10 and 100, the worst {d[['slice1','slice10','slice100']].min().min():.1f}. Right: each name's posterior mean of nu with its 90 percent band, against the truth.",
               o + [q.svg(), legend(700, 318, [("posterior", C0, "dot"), ("true ν", C1, "")])])

# ───────────────────────── B2 ─────────────────────────
def b2():
    g = rd("b2_grid.csv"); d = rd("b2_draws.csv"); n = rd("b2_nuts.csv"); v = rd("b2_values.csv").set_index("k").v
    p = Panel(70, 40, 400, 230, (97.95, 99.3), (97.95, 99.3), "Four NUTS chains, two from each price", yt=[98, 98.25, 98.5, 98.75, 99, 99.25], xt=[], ylab="μ, the bond's price", yfmt=lambda x: f"{x:.2f}")
    for k, c in enumerate(["c1", "c2", "c3", "c4"]):
        xs = 97.95 + 1.35 * np.arange(0, 2000, 8) / 2000
        p.line(xs, n[c].iloc[::8], [C1, REF, C0, C2][k], 1, op=.85, tip=c)
    p.o.append(T(270, 287, "2,000 iterations", 10.5, anchor="middle"))
    p.label(98.6, 98.6, f"R̂ from one price {v.rhatSame:.2f} · from both {v.rhatBoth:.1f}", "var(--fg)", "middle", 0, 0)
    dm = g.mu.iloc[1] - g.mu.iloc[0]; den = g.p / dm
    q = Panel(570, 40, 370, 230, (97.95, 99.3), (0, den.max() * 1.15), "Tempered draws against the exact posterior", xt=[98, 98.25, 98.5, 98.75, 99, 99.25], xlab="μ", xfmt=lambda x: f"{x:.2f}", yfmt=lambda x: f"{x:.0f}")
    hist(q, d.mu, 97.95, 99.3, 90, C0, lambda a, b, s: f"{a:.3f} to {b:.3f}: {s:.1%} of draws", .55)
    s = g[(g.mu >= 97.95) & (g.mu <= 99.3)]; q.line(s.mu, s.p / dm, "var(--fg)", 1.4, tip="grid")
    q.vline(v.ptMean, C1, f"the mean, {v.ptMean:.2f}: nobody's price", top=4)
    for y in (98.14, 98.19, 98.26, 98.22, 98.97, 99.01, 99.04, 98.99): q.dot(y, 0, C1, f"a dealer's quote: {y:.2f}", 4)
    return svg(980, 325, f"Lab B2 measured. Left: four NUTS chains on the bond's price; two started at 98.2 stay there and two started at 99 stay there. Right: the tempered chain's histogram lies on the exact posterior from a grid, {v.ptLow:.0%} of it near 98.2 and the rest near 99.0; the posterior mean, {v.ptMean:.2f}, falls where there is almost none.",
               [p.svg(), q.svg(), legend(70, 318, [("started at 98.20", C1, ""), ("started at 98.20", REF, ""), ("started at 99.00", C0, ""), ("started at 99.00", C2, "")]), legend(570, 318, [("tempered", C0, "dot"), ("grid", "var(--fg)", ""), ("dealer's quote", C1, "dot")])])

# ───────────────────────── B3 ─────────────────────────
def b3():
    d = rd("b3_draws.csv"); c = rd("b3_curve.csv"); m = rd("b3_models.csv").set_index("model"); v = rd("b3_values.csv").set_index("k").v
    p = Panel(70, 40, 250, 230, (.4, 4), (.4, 4), "Two labels, one pair of regimes", xt=[.5, 1, 2, 4], yt=[.5, 1, 2, 4], logx=True, logy=True, xlab="σ₁, % a day", ylab="σ₂, % a day", xfmt=g_, yfmt=g_)
    p.line([.4, 4], [.4, 4], REF, 1, "4 3")
    for a, b in zip(d.s1.iloc[::2], d.s2.iloc[::2]): p.dot(a, b, C0 if a < b else C1, "", 1.5, .4, False)
    top = c.groupby("model").ll.max().max()
    q = Panel(420, 40, 250, 230, (0, 1), (top - 60, top + 5), "E[log likelihood] at each rung", xt=[0, .25, .5, .75, 1], xlab="β", xfmt=g_, yfmt=lambda x: f"{x:.0f}")
    for nm, col in (("one", REF), ("two", C0), ("tee", C2)):
        s = c[(c.model == nm)].sort_values("be"); ins = s[s.ll > top - 60]
        q.line(ins.be, ins.ll, col, 2)
        for a, b in zip(ins.be, ins.ll): q.dot(a, b, col, f"{nm}: β {a:.3f}, mean log likelihood {b:.1f}", 3.2)
    z = m.stone - m.stone["one"]
    r = Panel(760, 40, 180, 230, (-.6, 2.6), (0, max(z) * 1.2), "Log evidence, over one normal", xt=[0, 1, 2], xfmt=lambda i: ["normal", "two", "Student-t"][int(i)], yfmt=lambda x: f"{x:.0f}")
    for i, (nm, col) in enumerate((("one", REF), ("two", C0), ("tee", C2))):
        if z[nm] > 0: r.bars([i - .32], [i + .32], [z[nm]], col, [f"{nm}: log evidence {m.stone[nm]:.2f}"], .85)
        r.label(i, z[nm], f"{z[nm]:+.1f}" if i else "0", "var(--fg)", "middle", 0, -6)
    return svg(980, 325, f"Lab B3 measured. Left: tempered draws of the two regimes' volatilities form two mirror-image clouds, {v.tempered:.0%} with the calm regime labelled first. Centre: the mean log likelihood at each rung for three models; the area under each curve is its log evidence. Right: log evidence relative to a single normal, {z['two']:.1f} for two regimes and {z['tee']:.1f} for Student-t.",
               [p.svg(), q.svg(), r.svg(), legend(70, 318, [("calm is 1", C0, "dot"), ("calm is 2", C1, "dot")]), legend(420, 318, [("one normal", REF, ""), ("two regimes", C0, ""), ("Student-t", C2, "")])])

# ───────────────────────── C1 ─────────────────────────
def c1():
    t = rd("c1_prints.csv").t.values; pr = rd("c1_periods.csv").period.values; al = rd("c1_alone.csv"); m = rd("c1_modes.csv").set_index("period"); o = []
    for k, (P_, c) in enumerate([(37, C0), (52, C1), (43, REF)]):
        p = Panel(60 + k * 160, 40, 130, 110, (0, P_), (0, 34), f"folded at {P_} s", xt=[0, P_], yt=[0, 15, 30], xfmt=g_, yfmt=g_ if k == 0 else (lambda v: ""))
        n = int(round(P_ / 2)); h, e = np.histogram(t % P_, np.linspace(0, P_, n + 1))
        p.bars(e[:-1], e[1:], h, c, [f"{a:.0f} to {b:.0f} s into the beat: {x} prints" for a, b, x in zip(e[:-1], e[1:], h)], .8)
        p.hline(len(t) / n, "var(--fg)"); o.append(p.svg())
    q = Panel(60, 215, 450, 110, (20, 90), (0, 12.6), "Twelve slice chains alone: where each one ends", xt=[20, 26, 37, 52, 74, 90], yt=[], xlab="period, seconds", xfmt=g_)
    for P_ in (26, 37, 52, 74): q.vline(P_, REF)
    for i, r in al.sort_values("startPeriod").reset_index().iterrows():
        y = i + .8
        q.line([r.startPeriod, r.medianPeriod], [y, y], C1, 1.3, op=.7); q.dot(r.startPeriod, y, REF, f"start {r.startPeriod:.1f} s", 2.5, 1, False); q.dot(r.medianPeriod, y, C1, f"from {r.startPeriod:.1f} s to {r.medianPeriod:.1f} s", 3.8)
    c_, e = np.histogram(pr, np.arange(20, 90.5, .5)); sh = c_ / len(pr)
    z = Panel(600, 40, 345, 285, (20, 90), (0, sh.max() * 1.15), "Tempered: the posterior of the period", xt=[20, 26, 37, 52, 74, 90], xlab="period, seconds", ylab="share of draws, per ½ s", xfmt=g_, yfmt=lambda v: f"{v:.0%}")
    z.bars(e[:-1], e[1:], sh, C0, [f"{a:g} to {b:g} s: {v:.1%}" for a, b, v in zip(e[:-1], e[1:], sh)], .9)
    for P_ in (37, 52, 26, 74):
        hgt = sh[(e[:-1] > P_ - 1.2) & (e[:-1] < P_ + .8)].max(); z.label(P_, hgt, f"{P_} s: {m.share[P_]:.0%}", "var(--fg)", "start", 5, -5)
    o.append(q.svg())
    return svg(980, 375, f"Lab C1 measured. Top left: the prints folded at 37 and 52 seconds pile up at one moment of the beat; folded at 43 seconds they do not. Bottom left: twelve slice chains from different starts end at different periods. Right: the tempered posterior of the period, {m.share[37]:.0%} near 37 seconds and {m.share[52]:.0%} near 52.",
               o + [z.svg(), legend(60, 370, [("start", REF, "dot"), ("where the chain settled", C1, "dot")])])

if __name__ == "__main__":
    os.makedirs("measured", exist_ok=True)
    for nm, f in [("A1", a1), ("A2", a2), ("A3", a3), ("B1", b1), ("B2", b2), ("B3", b3), ("C1", c1)]:
        open(f"measured/{nm}.svg", "w").write(f())
        print("wrote measured/" + nm + ".svg")
