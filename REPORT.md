# Copying handedness words in stacked magnetic bubbles

Shah Mahmud Hasan Rhythm, Westlake University, December 2026

> **Correction.** The first version of this repository reported 62 of 64 correct copies for single whirls and 94 of 96 letters for eight-letter words. Those runs used a mesh that was too coarse. When the single-whirl test was repeated on a finer mesh, the copying failed. The old numbers are withdrawn. This version uses a different method, tested on two meshes and, for one word, in a second program.

## The question

In a thin magnetic layer, a small round domain (a bubble) is surrounded by a wall. The electron spins in that wall can run counterclockwise (`+`) or clockwise (`-`). If the material has no built-in preference, both cost the same energy. Stack several layers and the bubble spells a word, such as `+-+`.

Can that word be copied by dividing the bubble in two?

There is an old reason to doubt it. Every bubble has a winding number, and when a bubble splits, the winding numbers of the two halves add up to that of the parent [1]. A parent with winding 1 should give one good half and one damaged half.

## Method

I solve the Landau-Lifshitz-Gilbert equation for a stack of layers with exchange, easy-axis anisotropy, an applied field, thermal noise and the full stray field between layers. There is no Dzyaloshinskii-Moriya interaction. The standard stack has five layers. The top and bottom layers always lose their handedness, because the stray field turns their walls inward or outward, so the three inner layers carry the word.

A copy has three steps. A window of lowered field widens and pulls the bubble long. A raised field across the middle cuts it while both halves are held. The local fields are then removed. A letter counts as correct if its wall is at least 80% in the right sense and that half has winding number 1.

Read with garnet-like values (130 kA/m, 3.7 pJ/m), one mesh cell is about 10 nm, a layer is about 61 nm thick, the hole is about 61 nm wide and one slow copy takes about 32 ns.

## Result 1: a small hole makes copying possible

![Copying with and without a hole](figures/copying.png)

*The word `+-+`. Colour shows the direction of the wall spins, black is the bubble, grey is the hole.*

In a plain film the bubble stretches, narrows and springs back. If the cut is made over a small hole, the wall can end on the edge of the hole, where winding is not conserved. Each half then closes on its own and keeps its direction.

| Test | Runs | Divided | Letters right |
|---|---|---|---|
| All 8 words, 3 noise seeds each | 24 | 24 | 144 of 144 |
| `+-+` at other speeds in the working range, hole radius 2, triple noise | 17 | 17 | 102 of 102 |
| Mesh twice as fine, 4 words | 4 | 4 | 24 of 24 |
| Ten times room-temperature noise | 3 | 3 | 16 of 18 |
| Hole radius 0 or 1 cell | 4 | 0 | none |
| Hole radius 4 to 6 cells | 6 | 0 | end layers fail to divide or vanish |

Copies can be copied again: all four second-generation bubbles of `+-+` read `+-+`.

One copy of `+-+` was repeated in magnum.np [2], a separate published program, in full 3D with three cells through each layer. The bubble divided over the hole and both halves kept the word. That run had no thermal noise, and the no-hole case was not repeated there.

## Result 2: a word equals its reverse complement

Reflect the stack in the plane of the film. Every `+` becomes `-`, and the order of the layers is reversed. Nothing in the equations changes. So whatever happens to `++-` also happens to `+--`, the same relation that links the two strands of DNA. This is exact for a symmetric stack without Dzyaloshinskii-Moriya interaction.

The program does not have the rule built in. I measured the longest field pulse each word survives, and all four pairs gave identical values.

| Pair | Longest pulse survived (time units) |
|---|---|
| `+++` and `---` | 30.5 and 30.5 |
| `++-` and `+--` | 44.5 and 44.5 |
| `+-+` and `-+-` | 41.4 and 41.4 |
| `-++` and `--+` | 39.8 and 39.8 |

These numbers are only for comparing pairs. They change with how the bubble is prepared.

## Result 3: copying errors follow a rule

A moving wall tilts its spins, and the direction of the tilt depends on whether it moves out or in. The stray field of the end layers tilts them too, in opposite directions at the bottom and the top. Where both push the same way, the letter breaks first. So fast pulling should damage `+` at the bottom and `-` at the top, and fast cutting should damage the opposite letters. That is what happens, for all eight words when pulling and for 15 of 16 halves when cutting. Six cases repeated on the finer mesh agree.

![Which letters are damaged](figures/letter_rule.png)

*Letters run from the bottom coding layer to the top one. × marks a damaged letter.*

A letter damaged by fast pulling can become a new letter. At the next slow copy, one half gets a clean but opposite letter and the other stays damaged:

| Parent | After a fast pull | After the next slow copy |
|---|---|---|
| `+++` | `×++` | `-++` and `×++` |
| `+-+` | `×-+` | `--+` and `×-+` |
| `++-` | `++×` | `+++` and `++×` |

## What is new here, and what is not

Known before: making two skyrmions from one [3, 4], the change of winding at an edge [3], bits stored in walls and read by cutting a stripe domain [5], handedness that differs from layer to layer and its use as data [6], layers whose walls break down separately [7, 8], and magnetic objects that replicate with heredity [9].

I found no earlier report of the following:

- a handedness word, different in each layer, passed to both halves of a dividing bubble
- a small hole under the cut as the thing that makes this work without built-in handedness
- the letter rule for copying errors, and its reversal between fast pulling and fast cutting
- a damaged letter turning into an opposite letter that is then inherited

The reverse-complement rule follows from a standard mirror symmetry. The search cannot rule out overlap in the bubble-memory literature of the 1970s and 1980s, much of which I could not read.

## Limits

- **This is not evolution.** There is inheritance and mutation. I did not find a form of selection that held up: who survives a field pulse changed when the bubble's area changed by about 1%.
- **Damping.** Stacks copy well at damping 0.5 and fail with the standard protocol at 0.2 and below. A single layer copies both letters correctly at 0.1.
- **Length.** Three letters is the safe claim. Five letters worked at only one of the settings tried.
- **Ideal material.** No defects, identical layers and a perfectly placed hole.
- **Simulation only.** Nothing here has been measured in a real film.

## How to test it

One layer is enough for a first experiment. Pattern small holes in a bubble film, divide one bubble over a hole and another over plain film, and read the wall direction of both halves with Lorentz electron microscopy. The prediction is two halves with the same direction over the hole, and one bubble springing back without it.

## References

1. O. Voegeli, US Patent 4001794 (1977). <https://patents.google.com/patent/US4001794A>
2. magnum.np 2.3.0. <https://gitlab.com/magnum.np/magnum.np>
3. X. Zhang, M. Ezawa, Y. Zhou, *Magnetic skyrmion logic gates: conversion, duplication and merging of skyrmions* (2015). <https://arxiv.org/abs/1410.3086>
4. *Skyrmion elongation, duplication and rotation by spin-transfer torque under spatially varying spin current* (2021). <https://arxiv.org/abs/2103.15094>
5. *Vertical Bloch line memory*, US Patent 5436861. <https://patents.google.com/patent/US5436861A/en>
6. A. S. Savchenko, V. M. Kuchkin, F. N. Rybakov, N. S. Kiselev, *Magnetic bubbles with alternating chirality in domain walls*, Front. Phys. 11 (2023). <https://doi.org/10.3389/fphy.2023.1223609>
7. *Multiple Walker breakdowns in magnetic multilayers*, Sci. Rep. (2022). <https://www.nature.com/articles/s41598-022-06275-8>
8. *Walker breakdown with a twist: dynamics of multilayer domain walls and skyrmions driven by spin-orbit torque* (2019). <https://arxiv.org/abs/1910.07168>
9. N. Virgo and co-workers, *Evolvable physical self-replicators*, Artificial Life 18 (2012). <https://direct.mit.edu/artl/article/18/2/129/2705/Evolvable-Physical-Self-Replicators>
