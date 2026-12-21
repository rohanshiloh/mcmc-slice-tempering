/ temper.q — Markov chain Monte Carlo in q. Chapter Four: parallel tempering.
/ Adds .pt beside slice.q's .sl. A model here is one function, lg: θ -> (log p(y|θ); log p(θ)), the two kept
/ apart because only the likelihood is tempered: rung k samples p(θ) p(y|θ)^β_k. β = 1 is the posterior,
/ β = 0 the prior, which must therefore be proper — and normalised, if the evidence is wanted.
/ Load: q temper.q       Then: \l models.q   for the labs.

if[not `sl in key `; system"l slice.q"];

\d .pt

/ ---------- the state: one walker on each rung of the ladder ----------------------
/ th: K positions. ll, l0: their log likelihoods and log priors. id: which walker is on each rung.
/ rej, nt: summed rejection probabilities and attempts, per neighbouring pair. n: evaluations spent.
init:{[lg;TH] r:lg each TH; K:count TH;
  `th`ll`l0`id`rej`nt`n!(TH;r[;0];r[;1];til K;(K-1)#0f;(K-1)#0;0)}

/ ---------- exploring: one kernel per rung -------------------------------------------
/ A kernel maps (rung; β; (θ; ll; l0)) to (θ; ll; l0; evaluations).
tlp:{[lg;b;th] r:lg th; (b*r 0)+r 1}                            / the tempered log density
kSl:{[lg;D;m;k;b;x] s:.sl.sweep[tlp[lg;b];D;m;`th`lp`n!(x 0;(b*x 1)+x 2;0)];
  r:lg s`th; (s`th;r 0;r 1;1+s`n)}                              / a slice sweep: the same D on every rung
kRw:{[lg;sc;k;b;x] th:x[0]+sc[k]*.mc.nrm count x 0; r:lg th;    / a random walk: it needs a step size for every rung
  $[(log 1-first 1?1f)<(b*r[0]-x 1)+r[1]-x 2;(th;r 0;r 1;1);x,1]}

/ ---------- swapping neighbours ---------------------------------------------------------
/ Pairs (i, i+1) for i = par, par+2, …: exchange the two positions with probability min(1, exp((β_i−β_i+1)(ll_i+1−ll_i))).
/ The priors cancel, and nothing is evaluated: both log likelihoods are already known.
swapz:{[be;par;u;s] K:count be; i:par+2*til (K-par) div 2;
  d:(be[i]-be i+1)*s[`ll;i+1]-s[`ll;i]; a:1f&exp d; a:0f^a;
  k:i where (log u)<d;
  p:@[@[til K;k;:;k+1];k+1;:;k];                                / the permutation those swaps make
  s[`th]:s[`th] p; s[`ll]:s[`ll] p; s[`l0]:s[`l0] p; s[`id]:s[`id] p;
  s[`rej]:@[s`rej;i;+;1-a]; s[`nt]:@[s`nt;i;+;1]; s}
/ one iteration: every rung explores, then the even pairs or the odd pairs try to swap. Alternating the two
/ (de:1b) carries a walker on up the ladder after each success; choosing at random (0b) sends it on a random walk.
step:{[kern;be;de;s;i] K:count be;
  y:kern'[til K;be;flip s`th`ll`l0];
  s[`th]:y[;0]; s[`ll]:y[;1]; s[`l0]:y[;2]; s[`n]:s[`n]+sum y[;3];
  par:$[de;i mod 2;first 1?2];
  swapz[be;par;1-((K-par) div 2)?1f;s]}

/ ---------- the driver --------------------------------------------------------------------
/ n iterations from state s. cold: the draws at β = 1. ths, ll, id: every rung's, by iteration. rej: each pair's rejection rate.
run:{[kern;be;de;s;n] K:count be; s[`rej]:(K-1)#0f; s[`nt]:(K-1)#0; s[`n]:0;
  S:step[kern;be;de]\[s;til n]; z:last S; th:S@\:`th;
  `cold`ths`ll`id`rej`evals`be`s!(th[;0];th;S@\:`ll;S@\:`id;z[`rej]%1|z`nt;z`n;be;z)}

/ ---------- the ladder ----------------------------------------------------------------------
/ a first ladder of K rungs from 1 down to 0, crowded towards 0 when c > 1
lad0:{[K;c] desc ((til K)%K-1) xexp c}
/ Λ, the communication barrier: the sum of the neighbours' rejection rates. It belongs to the problem, not the ladder.
barrier:{sum x`rej}
/ a new ladder of K rungs, spaced so each pair should reject equally: invert the running sum of rejections
retune:{[be;rej;K] c:0f,sums 1e-3|rej; v:(last c)*(til K)%K-1; i:(-2+count c)&c bin v;
  @[be[i]+(be[i+1]-be i)*(v-c i)%c[i+1]-c i;0,K-1;:;1 0f]}
/ nr rounds, each twice as long as the one before, starting with n0 iterations; the ladder is retuned after each, then frozen
tune:{[kern;be;s;nr;n0]
  rnd:{[kern;n0;x;r] R:run[kern;x`be;1b;x`s;n0*`long$2 xexp r];
    `be`s`hist`lam`evals!(retune[x`be;R`rej;count x`be];R`s;x[`hist],enlist x`be;x[`lam],barrier R;x[`evals]+R`evals)}[kern;n0];
  rnd/[`be`s`hist`lam`evals!(be;s;();`float$();0);til nr]}

/ ---------- diagnostics ------------------------------------------------------------------------
/ round trips: how many times a walker went from one end of the ladder to the other and back, all walkers together
trips:{[id] K:count first id;
  sum {[id;K;w] p:id?\:w; e:p where p in 0,K-1; (sum 1_differ e) div 2}[id;K] each til K}
/ the round trips an iteration that the rejection rates promise (Syed et al., 2022), alternating and at random
rateDE:{[rej] 1%2*1+sum rej%1-rej}
rateSE:{[rej] 1%2*(count rej)+sum rej%1-rej}

/ ---------- the evidence, from the same run --------------------------------------------------------
/ log p(y) = ∫₀¹ E_β[log p(y|θ)] dβ: the trapezium rule over the ladder (thermodynamic integration)
ti:{[R] m:avg R`ll; sum (neg 1_deltas R`be)*.5*(1_m)+-1_m}
/ or rung by rung: p(y) = Π E_β_k+1[ p(y|θ)^(β_k−β_k+1) ], each step an average over the hotter rung (stepping stones)
stone:{[R] g:neg 1_deltas R`be;
  sum {[g;l] m:max g*l; m+log avg exp (g*l)-m}'[g;1_flip R`ll]}

\d .
