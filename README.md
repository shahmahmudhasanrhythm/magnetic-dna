# Magnetic DNA: evolution written in electron spins

A tiny magnetic bubble that runs through a stack of layers can turn counterclockwise (`+`) or clockwise (`-`) in each one, so it spells a word such as `+-+`. In simulation, these words are inherited, they mutate, and they are selected. Put together, they evolve.

![Four populations of bubbles over eighteen generations](figures/evolution.png)

*Each block of three squares is one bubble and its word: blue `+`, orange `-`, white damaged. The shading shows which letter the climate favours. Every birth, mutation and death is a separate simulation of the spins.*

- **Inheritance:** a bubble cut over a small hole passes its word to both halves. In the evolution runs all 331 daughters of undamaged parents were correct.
- **Mutation:** a heat pulse changes letters at random, about equally often in both directions.
- **Selection:** a current through the stack helps bubbles whose letters turn with it. In the harshest season 63 of 63 bubbles with three matching letters lived, and 0 of 25 with two.
- **Reversible:** when the current is reversed, the population evolves back. Without mutation it dies out.

**Read the report:** [REPORT.md](REPORT.md) or [REPORT.pdf](REPORT.pdf)

This is a simulation of ideal layers, run through an experimenter's cycle of copying, heating and seasons. It is not evidence from a real magnet. [Limits are listed in the report](REPORT.md#limits).

> **Correction.** The first version of this repository reported 62 of 64 and 94 of 96 correct copies. Those runs used too coarse a mesh, and the numbers are withdrawn.

## Run it

Needs Linux, `g++`, and Python 3 with `numpy`, `matplotlib` and `pillow`.

```bash
cd code
g++ -O3 -march=native -ffast-math -DPOCKETFFT_NO_MULTITHREADING stack.cpp -o stack
python3 camp.py words            # copy all eight words, about 6 minutes on two cores
python3 evolution.py climate 1   # the evolution experiment, about 45 minutes
python3 evolution_stats.py       # who lived, who died, how letters changed
python3 figures_evolution.py     # redraw the evolution and theory figures
```

| File in `code/` | What it does |
|---|---|
| `stack.cpp` | The simulation: layered spins, stray fields between layers, current, heat |
| `job.py`, `proto.py` | Run one job; the slow pull-and-cut steps |
| `evolution.py`, `evolution_stats.py` | The evolution experiment and its controls; the counts |
| `selection.py` | How strong a field each word survives, with and without a current |
| `theory.py`, `wall_speeds.py` | Speed limit of each letter: theory, and direct measurement |
| `camp.py` | Copying: all words, speeds, hole sizes, damping, noise, fine mesh |
| `mut.py`, `cut.py`, `ferr.py`, `chain.py` | Damage from fast pulling and cutting, and what happens to it |
| `pairs.py` | The reverse-complement test |
| `one.py`, `one2.py` | A single layer |
| `mag.py`, `magread.py`, `mag_season.py` | Checks in magnum.np (needs `magnumnp` and `torch`) |

In the results, `+` is counterclockwise, `-` is clockwise and `?` is damaged. In the scripts, the first and last characters of a five-character word are the end layers. `pocketfft_hdronly.h` is by M. Reinecke and others (BSD licence, included).

Shah Mahmud Hasan Rhythm, Westlake University, December 2026.
