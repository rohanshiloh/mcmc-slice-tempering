/ slice.q — Markov chain Monte Carlo in q. Chapter Four: slice sampling.
/ Adds .sl beside Chapters One to Three (.mc .gb .hm), all unchanged. A model here is one function,
/ lp: θ -> log p(y|θ) + log p(θ), as in Chapter One: no gradient, and −0w outside the prior's support,
/ so hard edges need no transform and no Jacobian.
/ Load: q slice.q        Then: \l temper.q   for tempering, \l models.q   for the labs.

if[not `mc in key `; system"l mcmc.q"];
if[not `gb in key `; system"l gibbs.q"];

\d .sl

NU:100                                                          / uniforms set aside for one update: far more than it uses

/ ---------- one variable: Neal (2003), stepping out, then shrinking ------------
/ f: a log density in one real number. w: the first interval's width. m: the most intervals of w to step out over.
/ x0: where the chain is, f0 its log density. u: uniforms in (0,1], used in order. Returns (x1; f x1; evaluations).
onez:{[f;w;m;x0;f0;u]
  ly:f0+log u 0;                                                / the level: a height drawn uniformly under the curve at x0, in logs
  l:x0-w*u 1; r:l+w;                                            / an interval of width w, placed at random around x0
  j:floor m*u 2; k:(m-1)-j;                                     / the stepping-out budget, split at random between the two ends
  fl:f l; fr:f r; n:2;
  while[(j>0)&ly<fl; l-:w; fl:f l; j-:1; n+:1];                 / step out to the left until the end is off the slice
  while[(k>0)&ly<fr; r+:w; fr:f r; k-:1; n+:1];                 / and to the right
  i:3; x1:l+(r-l)*u i; f1:f x1; n+:1;                           / a point in the interval
  while[(f1<ly)&i<NU-1; $[x1<x0;l:x1;r:x1];                     / off the slice: shrink the interval to it, towards x0
    i+:1; x1:l+(r-l)*u i; f1:f x1; n+:1];                       / and draw again. A null f1 counts as off the slice
  $[f1<ly;(x0;f0;n);(x1;f1;n)]}                                 / out of uniforms (f broken at x0): stay put rather than loop
one:{[f;w;m;x0;f0] onez[f;w;m;x0;f0;1-NU?1f]}

/ ---------- many variables: one update along each direction ----------------------
/ D is a list of directions, one per row, each as long as its first interval is wide. A direction d turns θ into
/ the one-variable problem t -> lp θ + t·d, starting at t = 0 with w = 1.
line:{[lp;m;s;d;u] r:onez[{[lp;th;d;t] lp th+t*d}[lp;s`th;d];1f;m;0f;s`lp;u];
  `th`lp`n!(s[`th]+r[0]*d;r 1;s[`n]+r 2)}
sweepz:{[lp;D;m;s;U] line[lp;m]/[s;D;U]}
sweep:{[lp;D;m;s] sweepz[lp;D;m;s;(count D;NU)#1-(NU*count D)?1f]}
axes:{[w] w*.mc.eye count w}                                    / the coordinate axes, with widths w: slice-within-Gibbs
init:{[lp;th] `th`lp`n!(th;lp th;0)}
/ n sweeps from θ0: the draws, and what they cost
run:{[lp;D;m;th0;n] S:sweep[lp;D;m]\[n;init[lp;th0]];
  `draws`lp`evals!((1_S)@\:`th;(1_S)@\:`lp;(last S)`n)}
/ the same chain from uniforms you supply: U is n matrices, one row of NU uniforms per direction
runz:{[lp;D;m;th0;U] S:sweepz[lp;D;m]\[init[lp;th0];U]; S@\:`th}

/ ---------- directions learned in warm-up ----------------------------------------
/ The columns of L, where L Lᵀ is the draws' covariance, each 2 sd long. Slicing along them is slicing the axes
/ of the whitened posterior, where nothing is correlated.
dirs:{[T] 2*flip .mc.chol (1e-12*.mc.eye count first T)+.mc.covm T}
/ nr rounds of nw sweeps; after each, new directions from the later half of its draws. Then freeze them.
learn:{[lp;w;m;th0;nw;nr]
  rnd:{[lp;m;nw;s] r:run[lp;s`D;m;s`th;nw]; T:r`draws;
    `D`th`evals!(dirs (nw div 2)_T;last T;s[`evals]+r`evals)}[lp;m;nw];
  rnd/[nr;`D`th`evals!(axes w;th0;0)]}

\d .
