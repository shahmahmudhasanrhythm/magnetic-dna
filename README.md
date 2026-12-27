# Magnetic DNA: copying words written in electron spins

A tiny magnetic bubble that runs through a stack of layers can turn counterclockwise (`+`) or clockwise (`-`) in each one, so it spells a word such as `+-+`. This project asks whether the word survives when the bubble is divided in two. In simulation it does, if the cut is made over a small hole.

![A bubble divides over a hole and both halves keep the word](figures/copying.png)

*Colour shows the direction of the spins around the wall. The same colour order means the same handedness. The bottom row has no hole, and the bubble springs back.*

- **Copying:** all eight three-letter words, 144 of 144 letters right, and 24 of 24 on a mesh twice as fine
- **Symmetry:** a word and its reverse complement behave identically, like the two strands of DNA
- **Errors:** copying too fast damages predictable letters, and some become new letters that are inherited

**Read the report:** [REPORT.md](REPORT.md) or [REPORT.pdf](REPORT.pdf)

> **Correction, December 2026.** The first version reported 62 of 64 and 94 of 96 correct copies. Those runs used too coarse a mesh, and the single-whirl result failed on a finer one. Please do not use the old numbers.

This is a simulation of ideal layers. It is not evidence from a real magnet, and it does not show evolution.

## Run it

Needs Linux, `g++`, and Python 3 with `numpy`, `matplotlib` and `pillow`.

```bash
cd code
g++ -O3 -march=native -ffast-math -DPOCKETFFT_NO_MULTITHREADING stack.cpp -o stack
python3 camp.py words      # all eight words, about 6 minutes on two cores
python3 summary.py         # prints the tables in the report
python3 figures.py         # redraws the figures
```

| File in `code/` | What it does |
|---|---|
| `stack.cpp` | The simulation: layered spins with stray fields between layers |
| `job.py`, `proto.py` | Run one job; the slow pull-and-cut steps |
| `camp.py` | All words, speeds, hole sizes, damping, noise and the fine mesh |
| `mut.py`, `cut.py`, `ferr.py` | Damage from fast pulling, fast cutting, and both on the fine mesh |
| `chain.py` | Copies of copies, and how a new letter appears |
| `pairs.py` | The reverse-complement test |
| `one.py`, `one2.py` | A single layer, on two meshes and at lower damping |
| `mag.py`, `magread.py` | The check in magnum.np (needs `magnumnp` and `torch`) |

Letters in the results: `+` counterclockwise, `-` clockwise, `?` damaged. In the scripts, the first and last characters of a five-character word are the end layers. `pocketfft_hdronly.h` is by M. Reinecke and others (BSD licence, included).

Shah Mahmud Hasan Rhythm, Westlake University, December 2026.
