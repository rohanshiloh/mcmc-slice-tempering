if[not `hm in key `; system"l grad.q"];                                        / Chapter Three's engine, for NUTS (it loads .mc and .gb)
if[not `pt in key `; system"l temper.q"];                                      / this chapter's two (it loads .sl)
/ models.q — Chapter Four's labs: data (.sim, .dl, .clk), log posteriors lp: θ -> lp for slice sampling, and
/ lg: θ -> (log likelihood; log prior) for tempering. Data come first and θ last, so .tt.lp[y] is a projection.
/ The priors are normalised, so the evidence is too.

/ ======================= data that is the same on every machine =======================
/ The labs' data come from the Park–Miller generator in plain integer arithmetic, not from q's own ?, so every
/ version of q — and the Python check — sees the same prices, returns and prints. The samplers use ? as before.
/ Two streams must not have seeds in a small ratio: seed 2s gives exactly twice seed s's uniforms, modulo 1.
.sim.u:{[seed;n] (1_n {(16807*x) mod 2147483647}\seed)%2147483647}
.sim.nrm:{[seed;n] k:ceiling n%2; u:.sim.u[seed;2*k]; r:sqrt -2*log k#u; t:2*.mc.pi*k _ u; n#(r*cos t),r*sin t}
.sim.t:{[seed;n;v] z:(n;v+1)#.sim.nrm[seed;n*v+1]; z[;0]%sqrt (sum each {x*x} 1_'z)%v}   / Student-t, v df (integer)

/ ======================= priors, normalised =======================
.pr.n:{[m;s;x] d:(x-m)%s; neg (.5*d*d)+(log s)+.5*log 2*.mc.pi}
.pr.ln:{[m;s;x] .pr.n[m;s;log x]-log x}                                         / log-normal, on x itself
.pr.ex:{[r;x] (log r)-r*x}

/ ======================= A1, A2 · targets whose answer is known =======================
.a.nrm:{neg .5*x*x}                                                             / one variable, for .sl.one
.a.vec:{neg .5*x wsum x}
.a.cor:{[r;th] neg .5*((x*x)+(y*y)-2*r*(x:th 0)*y:th 1)%1-r*r}                   / two, with correlation r

/ ======================= A3 · two hills =======================
/ 0.3 N(−c, 0.5² I) + 0.7 N(c, I), c = (4, 4): weights known exactly. Reference ("prior") N(0, 5² I); the
/ "likelihood" is whatever is left, so β = 1 is the mixture itself and the log evidence is exactly 0.
.hill.c:4 4f; .hill.sd:0.5 1f; .hill.w:0.3 0.7
.hill.parts:{[th] a:th+.hill.c; b:th-.hill.c; d:count th;
  ((log .hill.w)-d*log .hill.sd)-(.5*d*log 2*.mc.pi)+.5*((a wsum a);(b wsum b))%.hill.sd*.hill.sd}
.hill.lp:{[th] p:.hill.parts th; m:max p; m+log sum exp p-m}
.hill.lg:{[th] l0:sum .pr.n[0f;5f;th]; (.hill.lp[th]-l0;l0)}
.hill.g:{[th] p:.hill.parts th; m:max p; e:exp p-m; q:e%sum e;                   / lp and its gradient, for Chapter Three's NUTS
  (m+log sum e;neg ((q[0]*th+.hill.c)%.hill.sd[0] xexp 2)+(q[1]*th-.hill.c)%.hill.sd[1] xexp 2)}
.hill.left:{0>sum each x}                                                       / which hill each draw is on: its share should be 0.3

/ ======================= B1 · twelve names, twelve tails =======================
/ r_i = μ + σ t_ν, 500 days each (% a day). θ = (μ; σ; ν). μ ~ N(0, 1), σ ~ log-normal(0, 1), ν − 2 ~ Exponential(0.1).
.tt.nu:3 3 4 4 5 6 8 10 15 20 30 0W                                             / the true ν; the last name is normal
.tt.data:{[] {[i;v] 0.03+1.2*$[v=0W;.sim.nrm[1000+i;500];.sim.t[1000+i;500;v]]}'[til 12;.tt.nu]}
.tt.ll:{[y;m;s;v] z:(y-m)%s; n:count y;
  (n*(.mc.lgam .5*v+1)-(.mc.lgam .5*v)+(.5*log v*.mc.pi)+log s)-(.5*v+1)*sum log 1+z*z%v}
.tt.l0:{[m;s;v] .pr.n[0f;1f;m]+.pr.ln[0f;1f;s]+.pr.ex[0.1;v-2]}
.tt.lp:{[y;th] $[(th[1]<=0)|th[2]<=2;-0w;.tt.ll[y;th 0;th 1;th 2]+.tt.l0[th 0;th 1;th 2]]}

/ ======================= B2 · eight dealers, two prices =======================
/ Eight dealers' quotes for one bond. Half have moved on the news and half have not, and nobody says which.
/ q_i = μ + s·Cauchy: one true price, dealers usually within s of it and sometimes nowhere near.
/ θ = (μ; s). μ ~ N(98.60, 0.50²), yesterday's mark; s ~ log-normal(log 0.04, 0.3).
.dl.q:98.14 98.19 98.26 98.22 98.97 99.01 99.04 98.99
.dl.lg:{[q;th] if[th[1]<=0;:(-0w;-0w)]; z:(q-th 0)%th 1;
  (neg sum (log .mc.pi*th 1)+log 1+z*z;.pr.n[98.6;0.5;th 0]+.pr.ln[log 0.04;0.3;th 1])}
.dl.lp:{[q;th] sum .dl.lg[q;th]}
/ the same on (μ; log s), with its gradient and the Jacobian, for NUTS
.dl.g:{[q;x] s:exp x 1; z:(q-x 0)%s; w:2*z%1+z*z; d:(x[0]-98.6)%0.25; e:(x[1]-log 0.04)%0.09;
  (x[1]+.dl.lp[q;(x 0;s)];((sum w)%s)-d;(sum (z*w)-1)-e)}
.dl.gr:{[q;x] r:.dl.g[q;x]; (r 0;1_r)}                                          / (lp; gradient), as .hm wants it
/ the answer by brute force: the posterior of μ on a grid, s summed out
.dl.grid:{[q] m:97.5+0.005*til 441; ls:(log 0.04)+0.3*-5+0.05*til 201;
  L:{[q;ls;m] {[q;m;l] l+.dl.lp[q;(m;exp l)]}[q;m] each ls}[q;ls] each m;
  p:sum each exp L-max max L; ([] mu:m; p:p%sum p)}

/ ======================= B3 · calm and stressed =======================
/ Two years of daily returns (%), demeaned: 85% calm days with sd 0.8, 15% stressed with sd 2.2. Three models:
/   one   N(0, σ²)                                  σ ~ log-normal(0, 1)
/   two   p N(0, σ1²) + (1−p) N(0, σ2²)            p ~ U(0, 1), σ1, σ2 ~ log-normal(0, 1), exchangeable
/   tee   Student-t(ν) with scale σ                  σ ~ log-normal(0, 1), ν − 2 ~ Exponential(0.1)
/ In two, swapping (p, σ1, σ2) for (1−p, σ2, σ1) changes nothing: the posterior has two hills, exact mirror images.
.rg.data:{[] z:.sim.nrm[2024;500]; u:.sim.u[7919;500]; z*?[u<0.85;0.8;2.2]}
.rg.k:.5*log 2*.mc.pi
.rg.one:{[r;th] s:th 0; if[s<=0;:(-0w;-0w)];
  (neg sum .rg.k+(log s)+.5*(r*r)%s*s;.pr.ln[0f;1f;s])}
.rg.two:{[r;th] p:th 0; a:th 1; b:th 2; if[(p<=0)|(p>=1)|(a<=0)|b<=0;:(-0w;-0w)]; h:.5*r*r;
  (sum (neg .rg.k)+log ((p%a)*exp neg h%a*a)+((1-p)%b)*exp neg h%b*b;.pr.ln[0f;1f;a]+.pr.ln[0f;1f;b])}
.rg.tee:{[r;th] s:th 0; v:th 1; if[(s<=0)|v<=2;:(-0w;-0w)];
  (.tt.ll[r;0f;s;v];.pr.ln[0f;1f;s]+.pr.ex[0.1;v-2])}
/ sorted so the calm regime comes first: the labels are the sampler's, the regimes are ours
.rg.sort:{[th] $[th[1]<=th 2;th;(1-th 0),th 2 1]}

/ ======================= C1 · a TWAP's clock =======================
/ Half an hour of prints in one stock. Most arrive at random; two algos also slice on clocks of their own —
/ one every 37 s, one every 52 s — each skipping some slices and missing the others by a second or two.
/ The model knows of one clock: a print is background with probability 1−w, or lands within s seconds of a tick
/ of a clock that beats c times a session with phase ψ (in cycles, at mid-session).
/ θ = (c; ψ; w; s). c ~ U(20, 90), so periods from 20 s to 90 s; ψ ~ U(0, 1), wrapped; w ~ U(0, 1); s ~ log-normal(log 1.5, 0.5).
/ ψ is left unbounded: the likelihood repeats every cycle, so ψ and ψ+1 are the same clock, and a wall at 0 and 1
/ would only stop the slice crossing it. Read ψ mod 1: .clk.wrap.
/ The likelihood is relative to a constant rate, so the log evidence is the log Bayes factor for a clock against none.
.clk.T:1800f
.clk.algo:{[seed;P;p0;i] n:1+floor (.clk.T-p0)%P; k:p0+P*til n;                 / one algo's prints: 70% of slices, sd 1.5 s
  (k+1.5*.sim.nrm[seed+17+i;n]) where 0.7>.sim.u[seed+7+i;n]}
.clk.data:{[seed;algos] t:.clk.T*.sim.u[seed;260];
  if[algos; t,:.clk.algo[seed;37f;11f;0],.clk.algo[seed;52f;5f;1]];
  asc t where (t>0)&t<.clk.T}
.clk.lg:{[x;th] c:th 0; w:th 2; s:th 3;                                         / x: print times as a fraction of the session, −½ to ½
  if[(c<20)|(c>90)|(w<=0)|(w>=1)|s<=0;:(-0w;-0w)];
  b:s*c%.clk.T; d:(c*x)-th 1; d:(d-floor .5+d)%b;                              / cycles from the nearest tick, in units of the jitter
  (sum log (1-w)+(w%b*sqrt 2*.mc.pi)*exp neg .5*d*d;(neg log 70f)+.pr.ln[log 1.5;0.5;s])}
.clk.x:{-.5+x%.clk.T}
.clk.wrap:{{@[x;1;{x-floor x}]} each x}                                       / draws with ψ taken mod 1
.clk.w:2 .25 .2 .5                                                             / the slice's first widths: cycles, phase, share, seconds
/ starting points drawn from the prior, one per rung
.clk.start:{[K] flip (20+70*K?1f;K?1f;K?1f;1.5*exp .5*.mc.nrm K)}
/ each draw's period in seconds, and the share of draws within h seconds of P
.clk.per:{.clk.T%x[;0]}
.clk.near:{[P;h;p] avg h>abs p-P}
