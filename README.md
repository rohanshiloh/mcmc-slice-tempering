# MCMC Sampling with q/KDB+ · Chapter Four: Slice Sampling, then Parallel Tempering

Two samplers for awkward posteriors, in q, written to be read beside their pseudo-code. Slice sampling
needs no step size: it draws a height under the density, finds the interval at least that high, and draws
a point from it. Parallel tempering is for posteriors with more than one mode: a ladder of chains from the
posterior down to the prior, whose neighbours swap places, so the cold chain crosses between modes. The
same ladder gives the model's evidence. Every answer is checked against brute force.

**Read it:** <https://rohanshiloh.github.io/mcmc-slice-tempering/>

## Files

| File | What it is |
|---|---|
| `index.html` | The document: the slow introduction, the mathematics, pseudo-code ↔ q, the labs, the charts |
| `mcmc.q` `gibbs.q` `grad.q` | Chapters One to Three's engines, `.mc` `.gb` `.hm`, unchanged |
| `slice.q` | `.sl`: the one-variable update (`onez`), sweeps along any directions (`sweep`, `run`), learned directions (`learn`) |
| `temper.q` | `.pt`: kernels (`kSl`, `kRw`), the swap (`swapz`), the driver (`run`), the ladder (`tune`), round trips (`trips`), evidence (`stone`, `ti`) |
| `models.q` | The labs' data and log posteriors: `.a .hill .tt .dl .rg .clk` |
| `dump.q` | Runs every lab on seed 42: `temperDump[]` writes `temperData.txt`, `chainDump[]` writes `bench/*.csv` |
| `temper_check.py` | The PyKX check: the slice update and the swap replayed exactly by NumPy; tempering against grids |
| `charts.py` | Draws the labs' *Measured* charts from `bench/*.csv` into `measured/*.svg` |
| `temperData.txt` | The reference log of one full run |

## Run it

```
cd ~/Code/mcmc-slice-tempering && printf 'temperDump[]\nchainDump[]\n\\\\\n' | q dump.q
cd ~/Code/mcmc-slice-tempering && python3 temper_check.py    # ends: every line PASS
cd ~/Code/mcmc-slice-tempering && python3 charts.py          # optional: redraw measured/
```

`temper_check.py` needs `pykx numpy scipy`; `charts.py` needs `numpy pandas`.

## The labs

| Lab | Question | Sampler |
|---|---|---|
| A1 | How much does the first width matter? | slice against a random walk, 0.01 to 1,000 |
| A2 | Where does slicing fail? | a ridge, along the axes and along learned directions |
| A3 | Two hills whose weights are known | every local sampler, then tempering; ladders, swaps, round trips |
| B1 | One setting for twelve stocks' tail indices | component-wise MH at three steps, slice at three widths |
| B2 | Eight dealers, two prices | NUTS from each price, then tempering, against a grid |
| B3 | Is there a second volatility regime? | tempering; evidence for one normal, two regimes, Student-t |
| C1 | Two TWAPs' clocks in half an hour of prints | slice alone, then tempering; Bayes factor for a clock |

## Companions

- [Chapter One: Metropolis–Hastings](https://rohanshiloh.github.io/mcmc-metropolis-hastings/)
- [Chapter Two: Gibbs Sampling](https://rohanshiloh.github.io/mcmc-gibbs-sampling/)
- [Chapter Three: Gradients](https://rohanshiloh.github.io/mcmc-gradients/)
- [Anatomy of a Fill](https://rohanshiloh.github.io/exec-tca-stack/): the prints behind Lab C1

rohanshiloh@outlook.com
