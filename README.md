# Magnetic DNA: could electrons evolve?

A stack of thin magnetic layers can hold one tiny whirl of electron spins (a skyrmion) in each layer. Each whirl turns counterclockwise (`+`) or clockwise (`-`), so the stack spells a word such as `+--+-++-`. This project asks whether that word is inherited when the stack is stretched and cut in two.

In a simplified simulation, it is.

![A whirl is stretched, cut, and becomes two daughters with the parent's handedness](figures/copying.png)

*Colour shows the direction of the spins around the wall. The same colour order means the same handedness. Both rows use identical pulses.*

| Test | Letters copied correctly |
|---|---|
| Single whirls, smooth pulses | 62 of 64 |
| Eight-letter words, nearly independent layers | 94 of 96 |
| Single whirls, abrupt pulses (control) | 17 of 32 |

**Read the full report:** [REPORT.md](REPORT.md) or [REPORT.pdf](REPORT.pdf)

This is a proposal with a first numerical test. It is not evidence from a real magnet, and it does not show that electrons are alive.

## Run it

Needs Linux, `g++`, and Python 3 with `numpy`, `matplotlib` and `pillow`.

```bash
g++ -O3 -march=native -ffast-math -fopenmp -DPOCKETFFT_NO_MULTITHREADING src/spin_copy.cpp -o src/spin_copy
python3 run_experiments.py all   # about 30 minutes on two cores; writes results/*.csv
python3 analyse.py               # prints the tables used in the report
python3 make_figure.py           # redraws the picture above
```

| File | What it is |
|---|---|
| `src/spin_copy.cpp` | The spin simulation |
| `run_experiments.py` | Every experiment in the report, with its settings and random seeds |
| `results/` | One row for every letter in every daughter |
| `src/pocketfft_hdronly.h` | Fourier transform library by M. Reinecke and others (BSD licence, included) |

Shah Mahmud Hasan Rhythm, Westlake University, December 2026.
