# Evolution written in electron spins

**Words of wall handedness that are copied, mutate and are selected, in a spin simulation of stacked magnetic bubbles**

Shah Mahmud Hasan Rhythm, Westlake University, December 2026

## Summary

A magnetic bubble that runs through a stack of thin layers can turn counterclockwise (`+`) or clockwise (`-`) in each layer, so it spells a word. I show in simulation that these words have everything Darwinian evolution needs.

- **Inheritance.** A bubble cut over a small hole passes its whole word to both halves.
- **Mutation.** A heat pulse changes letters at random, about equally often in both directions.
- **Selection.** An electric current through the stack makes bubbles with matching letters hold out in a stronger field.

Put together, a population that starts as all `---` evolves to `+++` and `+×+` (× is a damaged letter) when the current favours `+`, and back to `---` when the current is reversed. Without mutation the same population dies out. Every birth, mutation and death was computed from the equations of motion of the spins.

![Evolution of the population](figures/evolution.png)

*Each block of three squares is one bubble and its word: blue `+`, orange `-`, white damaged. The background shows which letter the climate favours.*

## Model

Each layer is a film of spins with exchange, easy-axis anisotropy, an applied field, thermal noise and the full stray field between layers. The spins follow the Landau-Lifshitz-Gilbert equation with damping 0.5. There is no Dzyaloshinskii-Moriya interaction, so `+` and `-` cost the same. The standard stack has five layers. The top and bottom layers always lose their handedness to the stray field, so the three inner layers carry the word.

The simulation has no fixed scale. Two readings:

| Quantity | Simulation | Garnet-like (130 kA/m, 3.7 pJ/m) | Metal multilayer (400 kA/m, 5 pJ/m) |
|---|---|---|---|
| Mesh cell | 1 | 10 nm | 3.9 nm |
| Layer, spacer | 6, 2 cells | 61, 20 nm | 23, 8 nm |
| Hole radius | 3 cells | 31 nm | 12 nm |
| One slow copy | 3,050 units | 32 ns | 10 ns |
| Season field | 0.110 to 0.115 | 60 to 63 mT | 184 to 193 mT |
| Current that sets the climate | 0.001 per cell | an insulator, not possible | about 7 × 10¹¹ A/m² |
| Noise 0.01 | 0.01 | about 330 K | about 170 K |

The climate needs a current, so a metal is required for the full cycle.

## 1. Inheritance: copying over a hole

![Copying with and without a hole](figures/copying.png)

*The word `+-+`. Colour shows the direction of the wall spins.*

When a bubble splits, the winding numbers of the halves add up to that of the parent [1]. So a bubble pulled long in a plain film narrows and springs back. Over a small hole the wall can end on the edge, where winding is not conserved. Each half closes on its own and keeps its direction.

| Test | Runs | Divided | Letters right |
|---|---|---|---|
| All 8 words, 3 noise seeds each | 24 | 24 | 144 of 144 |
| `+-+` at other speeds in the working range, hole radius 2, triple noise | 17 | 17 | 102 of 102 |
| Mesh twice as fine, 4 words | 4 | 4 | 24 of 24 |
| Hole radius 0 or 1 cell | 4 | 0 | none |
| Hole radius 4 to 6 cells | 6 | 0 | end layers fail |

In the evolution runs below, 325 of 326 bubbles divided, and all 331 daughters of undamaged parents carried the parent's word. One copy of `+-+` was also repeated in magnum.np [2], a separate published program, in full 3D, with the same result.

## 2. A word equals its reverse complement

Reflect the stack in the plane of the film. Every `+` becomes `-` and the order of the layers is reversed, while the equations stay the same. So `++-` and `+--` must behave identically, like the two strands of DNA. The program does not have this built in. In a test of the longest field pulse each word survives, all four pairs gave identical values (`results/reverse_complement.json`).

## 3. A speed limit for each letter

A moving wall tilts its spins, one way when it moves out and the other way when it moves in. The stray field of the neighbouring layers also tilts them, in opposite directions at the bottom and the top. Where both push the same way, the letter breaks first.

![Which letters are damaged](figures/letter_rule.png)

*Letters run from the bottom coding layer to the top one. × marks a damaged letter.*

So fast pulling spares only `-·+` words and fast cutting spares only `+·-` words. All eight words follow this when pulled, and 15 of 16 daughters when cut.

I turned this into a theory with no fitted numbers. Each layer has one angle for its wall spin, the layers are coupled by the stray field, and a wall moving at speed v feels a gyrotropic push. Raising v until an angle runs away gives the critical speed of each letter. I compared it with a direct simulation of a long wall moved at constant speed.

| Letter | Theory | Simulation |
|---|---|---|
| Weak (bottom `+` pulled, or top `+` cut) | 0.036 | 0.02 to 0.03 |
| Middle | 0.105 | 0.07 to 0.08 |
| Strong (top `+` pulled, or bottom `+` cut) | 0.21 | 0.12 to 0.14 |

The order and the spread come out right. The absolute speeds are 40 to 60% too high, probably because the theory keeps the wall width fixed.

![Theory and selection](figures/speeds_and_selection.png)

## 4. Mutation: a heat pulse

A short heat pulse with the current switched off changes letters at random. In the evolution runs at heat 0.34, 12% of `+` letters and 10% of `-` letters changed, out of 1,281. Most changes first give a damaged letter, with two defects in the wall and no net winding. Under the next pulse, damaged letters turned into `+` 32 times and into `-` 28 times. Because the current is off, mutation does not know which letter is useful.

## 5. Selection: a current through the stack

A current along the stack makes a circular field that grows with distance from the axis. It lowers the energy of walls that turn with it and raises the energy of walls that turn against it, in proportion to the bubble's area. That acts like a change in the applied field, so each matching letter lets the bubble survive a stronger field. Without a current all eight words collapse at the same field.

The right-hand figure above counts every undamaged bubble in the two climate runs. The outcome depends almost only on the number of matching letters. Over all runs, in the harshest season, 63 of 63 bubbles with three matching letters lived and 0 of 25 with two. The same ladder appears on a mesh twice as fine: at 0.113 words with two or three matching letters live and the others die, and at 0.115 only the word with three lives. In magnum.np, a separate program, at the same current and field 0.1145, `+++` settled at a steady size while `---` shrank and collapsed. This needs no exact timing. The order of the words was the same for three different starting sizes, and it reversed when the current was reversed.

A thin wire in the hole does not work. Its field falls as 1/r, the wall length grows as r, and the push on the size of the bubble cancels.

## 6. The evolution experiment

The schedule was fixed before the run. One generation is:

1. every bubble is copied slowly over a hole
2. a heat pulse with the current off
3. a season: current on, the field is raised to a set value, held, and lowered. Bubbles that collapse are dead
4. at most six survivors are kept, drawn at random

The season gets harsher over nine generations. Then the current is reversed and the same schedule starts again.

| Run | Start | Climate | Outcome |
|---|---|---|---|
| Climate, run 1 | six `---` | `+`, then `-` | `+++` and `+×+` by generation 9, all `---` in generation 17 |
| Climate, run 2 | six `---` | `+`, then `-` | `+++` and `+×+` by generation 9, all six `---` in generation 18 |
| No mutation | six `---` | `+` | extinct in generation 5 |
| No current | six `---` | none | words change at random, and no word is favoured. No `+++` after nine generations |
| Constant climate | six `+++` | `+`, harshest season | `+++` stays the most common word for six generations (20 of 36 survivors) |
| Too much heat (0.42) | six `+++` | `+`, harshest season | the word blurs: `+++` is 8 of 34 survivors, and 44% of letters are damaged against 17% |

Two things I did not expect:

- **Damaged letters act as jokers.** Under a current the two defects slide together and most of the wall turns the favoured way. A damaged letter therefore survives in both climates, and some stay in the population.
- **Stress causes mutations.** Seventeen survivors came out of a season with a changed letter, although no heat was applied then.

## What is new, and what is not

Known before: making two skyrmions from one and the change of winding at an edge [3], bits stored in walls and read by cutting a stripe domain [4], handedness that differs from layer to layer and its use as data [5], layers whose walls break down separately [6, 7], a current's circular field choosing the turning direction of a wall in a nanowire [8], and Darwinian evolution of non-living replicators made of magnets on an air table [9], of synthetic molecules [10] and of patterns in a computer automaton.

I found no earlier report of:

- a layered handedness word passed to both halves of a dividing bubble, with a hole as the thing that makes it work
- the letter-by-letter speed limits, with a theory for them
- selection of such words by a current
- a complete cycle of inheritance, blind mutation and selection in a spin texture

The search cannot rule out overlap in the bubble-memory papers of the 1970s and 1980s, many of which I could not read.

## Limits

- **An experimenter runs the cycle.** Copying, heat and seasons are applied from outside, as in a laboratory evolution experiment. The bubbles do not reproduce on their own.
- **Bubbles are moved by hand.** Between steps a bubble is cut out of one simulation and placed in the next. A device would have to carry it.
- **Small world.** Three letters give eight words, and the population is six. This shows that the mechanism works. It cannot show open-ended evolution. Five-letter words copied at only one of the settings tried.
- **Heat is only noise.** The pulse raises the random field and keeps the material constants fixed. In a real film it would mean heating close to the Curie point.
- **Damping.** Stacks need high damping. They fail with the standard protocol at 0.2 and below.
- **Ideal material.** No defects, identical layers, a perfectly placed hole.
- **Simulation only.** Nothing here has been measured.

## First experiment

One layer is enough to test the key step. Pattern small holes in a bubble film, divide one bubble over a hole and another over plain film, and read the wall direction of both halves with Lorentz electron microscopy. The prediction is two halves with the same direction over the hole, and one bubble springing back without it.

## An earlier version

The first version of this repository reported 62 of 64 and 94 of 96 correct copies. Those runs used a mesh that was too coarse, and the single-bubble result failed on a finer one. Those numbers are withdrawn.

## References

1. O. Voegeli, US Patent 4001794 (1977). <https://patents.google.com/patent/US4001794A>
2. magnum.np 2.3.0. <https://gitlab.com/magnum.np/magnum.np>
3. X. Zhang, M. Ezawa, Y. Zhou, *Magnetic skyrmion logic gates: conversion, duplication and merging of skyrmions* (2015). <https://arxiv.org/abs/1410.3086>
4. *Vertical Bloch line memory*, US Patent 5436861. <https://patents.google.com/patent/US5436861A/en>
5. A. S. Savchenko, V. M. Kuchkin, F. N. Rybakov, N. S. Kiselev, *Magnetic bubbles with alternating chirality in domain walls*, Front. Phys. 11 (2023). <https://doi.org/10.3389/fphy.2023.1223609>
6. *Multiple Walker breakdowns in magnetic multilayers*, Sci. Rep. (2022). <https://www.nature.com/articles/s41598-022-06275-8>
7. *Walker breakdown with a twist: dynamics of multilayer domain walls and skyrmions driven by spin-orbit torque* (2019). <https://arxiv.org/abs/1910.07168>
8. *Mechanism of current-assisted Bloch-point wall stabilization for ultra fast dynamics* (2020). <https://arxiv.org/abs/2011.14869>
9. N. Virgo and co-workers, *Evolvable physical self-replicators*, Artificial Life 18 (2012). <https://direct.mit.edu/artl/article/18/2/129/2705/Evolvable-Physical-Self-Replicators>
10. *Departure from randomness: evolution of self-replicators that can self-sort through steric zipper formation* (2025). <https://pmc.ncbi.nlm.nih.gov/articles/PMC12062194/>
