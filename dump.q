/ mcmc-slice-tempering : write every lab's output to temperData.txt
/ usage, in a q session started in the repo root:   \l dump.q      then   temperDump[]
/ It loads mcmc.q, gibbs.q, grad.q, slice.q, temper.q and models.q itself, and writes into the directory q was
/ started in, wherever the repo lives. Each query is trapped, so one failure prints its error and the rest still run.
/ Every lab runs on seed 42, so two runs write the same file. A few minutes: most of it Lab C1, whose likelihood
/ is evaluated a few million times. Names made here start with dmp, so nothing of the labs' own is overwritten.
/ chainDump[] then writes the tables behind the charts to bench/*.csv; python3 temper_check.py adds its checks.

system"l models.q";

DMPDIR:raze system"cd";                          / write beside the files: start q in the repo root
if[not `temper.q in key hsym `$DMPDIR; -1"dump: ",DMPDIR," has no temper.q: start q in the repo root"];

/ seconds a niladic function takes, with its result: (result; seconds)
dmpTime:{[f] t0:.z.p; r:f[]; (r;1e-9*`long$.z.p-t0)}

temperQueries:(
  ".z.P";
  "(.z.K;.z.k;.z.o)";
  "system\"S 42\"";
  / the labs' data are the same on every machine: these three numbers should match the page
  "`u1`dealers`prints`returns!(first .sim.u[1;1];sum .dl.q;count .clk.data[112;1b];sum .rg.data[])";
  / ── Lab A1: one variable, N(0,1). A random walk's step against a slice's first width
  "dmpW:0.01 0.1 0.5 1 2.4 5 10 100 1000f";
  "dmpA1:{[w] r:.mc.brw[.a.vec;enlist 0f;enlist enlist w;20000]; s:.sl.run[.a.vec;.sl.axes enlist w;100;enlist 0f;5000]; x:(r`th)[;0]; y:(s`draws)[;0]; `width`rwAccept`rwEssPer1k`sliceEvals`sliceEssPer1k`sliceSd!(w;(last r`acc)%20000;1000*(.gb.ess x)%20000;(s`evals)%5000;1000*(.gb.ess y)%s`evals;dev y)} each dmpW; dmpA1";
  / ── Lab A2: two variables with correlation r: the axes, then the directions learned in warm-up
  "dmpR:0 0.5 0.9 0.99 0.999";
  "dmpA2:{[r] lp:.a.cor r; a:.sl.run[lp;.sl.axes 2 2f;50;0 0f;5000]; l:.sl.learn[lp;2 2f;50;0 0f;500;3]; b:.sl.run[lp;l`D;50;l`th;5000]; e:{1000*(min .gb.ess each flip x`draws)%x`evals}; `rho`axesEvals`axesEssPer1k`learnedEvals`learnedEssPer1k!(r;(a`evals)%5000;e a;(b`evals)%5000;e b)} each dmpR; dmpA2";
  "dmpP99:.sl.run[.a.cor 0.99;.sl.axes 2 2f;50;-2 -2f;40]; dmpL99:.sl.learn[.a.cor 0.99;2 2f;50;0 0f;500;3]; dmpQ99:.sl.run[.a.cor 0.99;dmpL99`D;50;-2 -2f;40]; dmpL99`D";
  / ── Lab A3: two hills, 30% and 70%. Every sampler so far, started on each hill: the share of draws on the left
  ".hm.gcheck[.hill.g;0.3 -0.5]";
  "dmpH:{[x0] r:.mc.brw[.hill.lp;x0;1.2*.mc.eye 2;20000]; s:.sl.run[.hill.lp;.sl.axes 2 2f;50;x0;5000]; n:.hm.sample[.hm.kNuts[.hill.g;10];.hill.g;0.8;x0;500;2000]; `start`randomWalk`slice`nuts`nutsDivergent!(first x0;avg .hill.left r`th;avg .hill.left s`draws;avg .hill.left n`draws;sum n`div)} each (-4 -4f;4 4f); dmpH";
  / tempering: eight rungs, every walker started on the right-hand hill
  "dmpK:.pt.kSl[.hill.lg;.sl.axes 5 5f;10]; dmpS0:.pt.init[.hill.lg;8#enlist 4 4f]; dmpB0:.pt.lad0[8;3f]";
  "dmpT:.pt.tune[dmpK;dmpB0;dmpS0;5;200]; `firstLadder`tunedLadder`barrierByRound!(dmpB0;dmpT`be;dmpT`lam)";
  "dmpU:.pt.run[dmpK;dmpB0;1b;dmpT`s;10000]; dmpV:.pt.run[dmpK;dmpT`be;1b;dmpT`s;10000]; dmpX:.pt.run[dmpK;dmpT`be;0b;dmpT`s;10000]";
  "dmpA3:{[nm;R;th] `run`left`essLeft`minRej`maxRej`barrier`trips`tripsPromised`evals!(nm;avg .hill.left R`cold;.gb.ess `float$.hill.left R`cold;min R`rej;max R`rej;.pt.barrier R;.pt.trips R`id;10000*th R`rej;R`evals)}'[`firstAlternating`tunedAlternating`tunedRandom;(dmpU;dmpV;dmpX);(.pt.rateDE;.pt.rateDE;.pt.rateSE)]; dmpA3";
  "`tiUntuned`tiTuned`stoneTuned`truth!(.pt.ti dmpU;.pt.ti dmpV;.pt.stone dmpV;0f)";
  / how many rungs? the same problem on ladders of 3 to 20
  "dmpN:{[K] s:.pt.init[.hill.lg;K#enlist 4 4f]; t:.pt.tune[dmpK;.pt.lad0[K;3f];s;4;200]; R:.pt.run[dmpK;t`be;1b;t`s;3000]; q:.pt.run[dmpK;t`be;0b;t`s;3000]; `rungs`barrier`trips`tripsRandom`evalsPerIter`tripsPer1kEvals`randomPer1kEvals!(K;.pt.barrier R;.pt.trips R`id;.pt.trips q`id;(R`evals)%3000;1000*(.pt.trips R`id)%R`evals;1000*(.pt.trips q`id)%q`evals)} each 3 4 5 6 8 12 20; dmpN";
  / ── Lab B1: twelve names, one ν each. One random-walk step for all of them, at three sizes; then one slice width
  "dmpY:.tt.data[]; dmpTh:0 1 8f";
  "dmpMh:{[sz;y] c:.mc.mwg[.mc.rwm[.tt.lp y;0.1 0.1,sz];dmpTh;6000]; v:1000_(c`th)[;2]; (1000*(.gb.ess v)%15000;(last[c`acc] 2)%6000;avg v)}";
  "dmpSv:{[w;y] c:.sl.run[.tt.lp y;.sl.axes 0.2 0.2,w;50;dmpTh;1700]; v:200_(c`draws)[;2]; (1000*(.gb.ess v)%(c`evals)*1500%1700;(c`evals)%1700;avg v;.mc.qt[.05] v;.mc.qt[.95] v)}";
  "\\t dmpBm:{[sz] dmpMh[sz] each dmpY} each 0.5 5 50f";
  "\\t dmpBs:{[w] dmpSv[w] each dmpY} each 1 10 100f";
  "dmpB1:([] name:til 12; nuTrue:.tt.nu; mh05:dmpBm[0][;0]; mh5:dmpBm[1][;0]; mh50:dmpBm[2][;0]; acc5:dmpBm[1][;1]; slice1:dmpBs[0][;0]; slice10:dmpBs[1][;0]; slice100:dmpBs[2][;0]; evals10:dmpBs[1][;1]; nuMean:dmpBs[1][;2]; q05:dmpBs[1][;3]; q95:dmpBs[1][;4]); dmpB1";
  "([] setting:`mh05`mh5`mh50`slice1`slice10`slice100; worst:min each dmpB1`mh05`mh5`mh50`slice1`slice10`slice100; median:med each dmpB1`mh05`mh5`mh50`slice1`slice10`slice100; best:max each dmpB1`mh05`mh5`mh50`slice1`slice10`slice100)";
  / ── Lab B2: eight dealers, two prices. The answer on a grid, NUTS from each price, then tempering
  ".hm.gcheck[.dl.gr .dl.q;98.5 -2.5]";
  "dmpG:.dl.grid .dl.q; dmpGt:{[g] m:g`mu; p:g`p; `pLow`mean!(sum p where m<98.6;m wsum p)} dmpG; dmpGt";
  "dmpDn:{[x0] .hm.sample[.hm.kNuts[.dl.gr .dl.q;10];.dl.gr .dl.q;0.8;x0;500;2000]} each (98.2,log 0.04;98.2,log 0.04;99,log 0.04;99,log 0.04); dmpDm:{(x`draws)[;0]} each dmpDn";
  "`meansOfFour`pLowOfFour`divergent`rhatSameStart`rhatBothStarts!(avg each dmpDm;{avg x<98.6} each dmpDm;sum {sum x`div} each dmpDn;.mc.rhatSplit dmpDm 0 1;.mc.rhatSplit dmpDm)";
  "dmpDk:.pt.kSl[.dl.lg .dl.q;.sl.axes 0.5 0.05;20]; dmpDt:.pt.tune[dmpDk;.pt.lad0[8;3f];.pt.init[.dl.lg .dl.q;8#enlist 98.2 0.04];5;200]; dmpDr:.pt.run[dmpDk;dmpDt`be;1b;dmpDt`s;10000]; dmpDc:(dmpDr`cold)[;0]";
  "`ladder`rej`barrier`trips!(dmpDt`be;dmpDr`rej;.pt.barrier dmpDr;.pt.trips dmpDr`id)";
  "`pLow`pLowEss`mean`q05`q50`q95`meanS`logZ!(avg dmpDc<98.6;.gb.ess `float$dmpDc<98.6;avg dmpDc;.mc.qt[.05] dmpDc;.mc.qt[.5] dmpDc;.mc.qt[.95] dmpDc;avg (dmpDr`cold)[;1];.pt.stone dmpDr)";
  "`pWithin10cOfMean`meanLow`meanHigh!(avg 0.1>abs dmpDc-avg dmpDc;avg dmpDc where dmpDc<98.6;avg dmpDc where dmpDc>98.6)";
  / ── Lab B3: calm and stressed. One normal, two regimes, Student-t: their posteriors and their evidence
  "dmpRr:.rg.data[]; `n`sd`kurtosis!(count dmpRr;dev dmpRr;(avg dmpRr xexp 4)%(var dmpRr) xexp 2)";
  "dmpRf:{[lg;w;x0;K] k:.pt.kSl[lg;.sl.axes w;20]; t:.pt.tune[k;.pt.lad0[K;4f];.pt.init[lg;K#enlist x0];5;100]; .pt.run[k;t`be;1b;t`s;4000]}";
  "dmpR1:dmpRf[.rg.one dmpRr;enlist 1f;enlist 1f;10]; dmpR2:dmpRf[.rg.two dmpRr;0.3 1 1f;0.5 1 1f;10]; dmpR3:dmpRf[.rg.tee dmpRr;1 10f;1 5f;10]";
  "dmpB3:([] model:`one`two`tee; stone:.pt.stone each (dmpR1;dmpR2;dmpR3); ti:.pt.ti each (dmpR1;dmpR2;dmpR3); barrier:.pt.barrier each (dmpR1;dmpR2;dmpR3); trips:{.pt.trips x`id} each (dmpR1;dmpR2;dmpR3); evals:(dmpR1;dmpR2;dmpR3)@\\:`evals); dmpB3";
  / the one-normal evidence has one parameter, so a plain sum over a fine grid of log σ checks it
  "dmpOs:exp -1+0.0005*til 6001; dmpOl:{[r;s] (sum .rg.one[r;enlist s])+log s}[dmpRr] each dmpOs; (enlist`logZoneGrid)!enlist (max dmpOl)+log 0.0005*sum exp dmpOl-max dmpOl";
  "dmpLs:.sl.run[{[r;th] sum .rg.two[r;th]}[dmpRr];.sl.axes 0.3 1 1f;20;0.8 0.8 2f;4000]; dmpLc:dmpR2`cold; `calmFirstSliceAlone`calmFirstTempered`essOfLabel!(avg {x[1]<x 2} each dmpLs`draws;avg {x[1]<x 2} each dmpLc;.gb.ess `float$dmpLc[;1]<dmpLc[;2])";
  "`rawMeanS1`rawMeanS2!avg each flip dmpLc[;1 2]";
  ".gb.summ[`pCalm`sdCalm`sdStressed;.rg.sort each dmpLc]";
  ".gb.summ[`scale`nu;dmpR3`cold]";
  / ── Lab C1: a TWAP's clock. Two clocks in the prints, one in the model
  "dmpCt:.clk.data[112;1b]; dmpCx:.clk.x dmpCt; `prints`background`algos!(count dmpCt;260;(count dmpCt)-260)";
  / slice sampling alone, from twelve starts drawn from the prior: where each chain's period ends up
  "dmpCl:.clk.lg dmpCx; dmpCa:{[x0] r:.sl.run[{[lg;th] sum lg th}[dmpCl];.sl.axes .clk.w;8;x0;1500]; p:500_.clk.per r`draws; `startPeriod`medianPeriod`sdPeriod`meanLp!(.clk.T%x0 0;med p;dev p;avg 500_r`lp)} each .clk.start 12; dmpCa";
  "dmpCk:.pt.kSl[dmpCl;.sl.axes .clk.w;8]";
  "\\t dmpCu:.pt.tune[dmpCk;.pt.lad0[12;2f];.pt.init[dmpCl;.clk.start 12];5;100]";
  "\\t dmpCr:.pt.run[dmpCk;dmpCu`be;1b;dmpCu`s;40000]";
  "`ladder`rej`barrier`trips`evals!(dmpCu`be;dmpCr`rej;.pt.barrier dmpCr;.pt.trips dmpCr`id;dmpCr`evals)";
  "dmpCp:.clk.per dmpCr`cold; dmpCm:([] period:37 52 26 74f; share:.clk.near[;0.5;dmpCp] each 37 52 26 74f; ess:{.gb.ess `float$0.5>abs dmpCp-x} each 37 52 26 74f); dmpCm";
  / which clock the cold chain is on, by blocks of 4,000: round trips are not the same as switches of mode
  "([] block:4000*til 10; near37:{avg 0.5>abs x-37} each 4000 cut dmpCp; near52:{avg 0.5>abs x-52} each 4000 cut dmpCp)";
  "dmpC3:.clk.wrap (dmpCr`cold) where 0.5>abs dmpCp-37; .gb.summ[`cycles`phase`share`jitter;dmpC3]";
  "`logBayesFactor`byTi!(.pt.stone dmpCr;.pt.ti dmpCr)";
  / the same on a session with no algo in it, and on one algo's prints alone
  "dmpNull:{[x] lg:.clk.lg x; k:.pt.kSl[lg;.sl.axes .clk.w;8]; t:.pt.tune[k;.pt.lad0[12;2f];.pt.init[lg;.clk.start 12];5;100]; R:.pt.run[k;t`be;1b;t`s;3000]; `prints`logBayesFactor`meanShare`trips!(count x;.pt.stone R;avg (R`cold)[;2];.pt.trips R`id)}";
  "dmpOne:.clk.x asc t where 1800>t:(1800*.sim.u[112;260]),.clk.algo[112;37f;11f;0]";
  "\\t dmpCn:dmpNull each (.clk.x .clk.data[112;0b];dmpOne)";
  "update session:`noAlgo`oneAlgo from dmpCn");

temperDump:{[]
  file:hsym `$DMPDIR,"/temperData.txt";
  c:system"c"; system"c 2000 2000";                 / wide console so tables are not truncated
  run:{[q] "q)",q,"\n",@[{.Q.s value x};q;{"'",x,"\n"}],"\n"};
  out:raze run each temperQueries;
  system"c ",(" " sv string c);                     / restore the console size
  file 0: "\n" vs out;
  -1"wrote ",(1_string file);
  file };

/ the tables behind the charts: one CSV each in bench/. Run temperDump[] first.
chainDump:{[]
  if[not `dmpA1 in key `.; :"run temperDump[] first"];
  system"mkdir -p ",DMPDIR,"/bench";
  w:{[nm;t] d:flip 0!t; d:@[d;where 0h=type each d;{`float$x}]; t:flip d;     / mixed-number columns (1 and 7f) to float, for csv
     p:hsym `$DMPDIR,"/bench/",nm,".csv"; p 0: csv 0: t;
     -1"wrote ",(1_string p)," · ",string[count t]," rows"; p};
  kv:{([] k:key x; v:`float$value x)};
  w["a1_width"; dmpA1];
  w["a2_rho"; dmpA2];
  w["a2_paths"; raze {[nm;D] ([] run:nm; i:til count D; x:D[;0]; y:D[;1])}'[`axes`learned;(dmpP99`draws;dmpQ99`draws)]];
  w["a3_stuck"; dmpH];
  w["a3_runs"; dmpA3];
  w["a3_rungs"; dmpN];
  w["a3_ladder"; ([] rung:til 8; first0:dmpB0; tuned:dmpT`be; rejFirst:(dmpU`rej),0n; rejTuned:(dmpV`rej),0n)];
  w["a3_walkers"; raze {[nm;R] p:(R`id)?\:0; ([] run:nm; i:til 400; rung:400#p)}'[`alternating`random;(dmpV;dmpX)]];
  w["a3_draws"; raze {[k] T:1500#(dmpV`ths)[;k]; ([] rung:k; x:T[;0]; y:T[;1])} each 0 2 4 7];
  w["a3_values"; kv `tiUntuned`tiTuned`stoneTuned`lamFirst`lamLast!(.pt.ti dmpU;.pt.ti dmpV;.pt.stone dmpV;first dmpT`lam;last dmpT`lam)];
  w["b1_names"; dmpB1];
  w["b2_grid"; dmpG];
  w["b2_draws"; ([] mu:dmpDc; s:(dmpDr`cold)[;1])];
  w["b2_nuts"; ([] i:til 2000; c1:dmpDm 0; c2:dmpDm 1; c3:dmpDm 2; c4:dmpDm 3)];
  w["b2_values"; kv `gridLow`gridMean`ptLow`ptLowEss`ptMean`q05`q50`q95`meanS`logZ`rhatSame`rhatBoth`div`trips`barrier`near`meanLow`meanHigh!(dmpGt`pLow;dmpGt`mean;avg dmpDc<98.6;.gb.ess `float$dmpDc<98.6;avg dmpDc;.mc.qt[.05] dmpDc;.mc.qt[.5] dmpDc;.mc.qt[.95] dmpDc;avg (dmpDr`cold)[;1];.pt.stone dmpDr;.mc.rhatSplit dmpDm 0 1;.mc.rhatSplit dmpDm;sum {sum x`div} each dmpDn;.pt.trips dmpDr`id;.pt.barrier dmpDr;avg 0.1>abs dmpDc-avg dmpDc;avg dmpDc where dmpDc<98.6;avg dmpDc where dmpDc>98.6)];
  w["b3_models"; dmpB3];
  w["b3_curve"; raze {[nm;R] ([] model:nm; be:R`be; ll:avg R`ll)}'[`one`two`tee;(dmpR1;dmpR2;dmpR3)]];
  w["b3_draws"; ([] p:dmpLc[;0]; s1:dmpLc[;1]; s2:dmpLc[;2])];
  w["b3_summ"; .gb.summ[`pCalm`sdCalm`sdStressed;.rg.sort each dmpLc],.gb.summ[`scale`nu;dmpR3`cold]];
  w["b3_values"; kv `sliceAlone`tempered`labelEss`logZoneGrid`rawS1`rawS2`sd`kurt!(avg {x[1]<x 2} each dmpLs`draws;avg {x[1]<x 2} each dmpLc;.gb.ess `float$dmpLc[;1]<dmpLc[;2];(max dmpOl)+log 0.0005*sum exp dmpOl-max dmpOl;avg dmpLc[;1];avg dmpLc[;2];dev dmpRr;(avg dmpRr xexp 4)%(var dmpRr) xexp 2)];
  w["c1_alone"; dmpCa];
  w["c1_modes"; dmpCm];
  w["c1_periods"; ([] period:dmpCp; share:(dmpCr`cold)[;2])];
  w["c1_summ37"; .gb.summ[`cycles`phase`share`jitter;dmpC3]];
  w["c1_ladder"; ([] rung:til 12; be:dmpCu`be; rej:(dmpCr`rej),0n; meanLl:avg dmpCr`ll)];
  w["c1_null"; update session:`noAlgo`oneAlgo from dmpCn];
  w["c1_prints"; ([] t:dmpCt)];
  w["c1_values"; kv `logBF`ti`barrier`trips`evals!(.pt.stone dmpCr;.pt.ti dmpCr;.pt.barrier dmpCr;.pt.trips dmpCr`id;dmpCr`evals)] };

-1"dump → temperDump[]  writes ",DMPDIR,"/temperData.txt; then chainDump[] writes bench/*.csv";
