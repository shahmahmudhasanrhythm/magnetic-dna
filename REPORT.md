# Magnetic DNA: Could Electrons Evolve?

Shah Mahmud Hasan Rhythm, Westlake University, 27 December 2026

## Summary

Evolution needs something that can be copied, with its details inherited. On Earth that job is done by molecules. This report asks whether patterns of electron spins could do it too.

The proposal is a stack of thin magnetic layers with one magnetic whirl in each layer. Every whirl turns counterclockwise (`+`) or clockwise (`-`), so the stack spells a word. When the stack is stretched and cut in two, each half keeps part of the parent's wall and should therefore inherit the whole word.

A simplified simulation supports this copying step. Single whirls passed on their turning direction to 62 of 64 daughters. In stacks of eight layers, 94 of 96 letters were copied correctly. When the same whirls were split with abrupt pulses, inheritance was lost. Whether such words can evolve is still an open question, and the report ends with an experiment that could answer it.

## 1. The idea

A skyrmion is a small whirl of electron spins inside a magnet. The spins in its centre point down, the spins outside point up, and in between lies a wall where they lie flat and circle the centre. In magnets without built-in handedness, the two circling directions have the same energy [1]. A whirl can therefore store one letter.

Stack *n* layers and there are $2^n$ possible words. DNA is copied by an enzyme that reads one base at a time. Here nothing has to read the word. The wall that carries each letter is stretched and divided, and all layers divide together.

## 2. The model

The simulation follows classical spins **n** of unit length on a square grid, using the Landau-Lifshitz-Gilbert equation with thermal noise. In units of the exchange energy *J*, the energy contains:

- exchange between neighbouring spins in a layer, with strength 1
- an easy axis perpendicular to the layer, *K* = 0.25
- the magnetic field of the layer itself, calculated for a film 20 cells thick, with strength *D* = 0.3
- an applied field, 0.09 at rest
- a weak exchange coupling $J_z$ between neighbouring layers

There is no term that favours either turning direction. Each layer has 144 × 64 cells with periodic edges. The damping is 0.5, the temperature is 0.1 unless stated otherwise, and the time step is 0.1.

**Copying.** A whirl is prepared and relaxed. A field of −0.03 over a long rectangle stretches it, then a field of 0.3 over a narrow strip in the middle cuts it. Both are switched on and off smoothly over 200 time units. The daughters rest, cool, and are read.

**Reading.** The turning direction is measured on a scale from −1 (perfectly clockwise) to +1 (perfectly counterclockwise). Values beyond ±0.6 count as a letter. Anything in between is recorded as unclear and counted as a failed copy.

## 3. Results

![Copying a counterclockwise and a clockwise whirl with identical pulses. Colour shows the direction of the spins around the wall.](figures/copying.png)

### 3.1 Single whirls

| Test | Correct | Wrong | Unclear |
|---|---|---|---|
| Smooth pulses, temperature 0.1 | 62 of 64 | 1 | 1 |
| Smooth pulses, temperature 0.3 | 31 of 32 | 0 | 1 |
| Smooth pulses, time step halved | 16 of 16 | 0 | 0 |
| Abrupt pulses (control) | 17 of 32 | 6 | 9 |

Half the parents turned each way, and both kinds received the same pulses. The daughters followed the parent, so the result does not come from the pulses alone.

The control matters. It uses stronger pulses and switches them on and off almost instantly. The whirls still split, but the turning direction is no longer inherited reliably. The errors were also uneven: clockwise parents often gave counterclockwise daughters, and the reverse did not happen in 16 daughters. I do not have a tested explanation for that.

### 3.2 Eight-letter words

| Layer coupling $J_z$ | Letters correct | Perfect daughters | Letters unlike every neighbour | All other letters |
|---|---|---|---|---|
| 0.001 | 94 of 96 | 10 of 12 | 62 of 64 | 32 of 32 |
| 0.005 | 43 of 48 | 2 of 6 | 27 of 32 | 16 of 16 |
| 0.02 | 29 of 48 | 0 of 6 | 15 of 32 | 14 of 16 |

With nearly independent layers, whole words are copied. As the coupling grows, a letter that disagrees with its neighbours tends to be overwritten by them. A real stack would need non-magnetic spacers thick enough to keep the layers almost independent.

This failure is also useful. It shows that the content of a word can change how well it is copied, which is one ingredient natural selection needs.

### 3.3 How long, and how fast?

Eigen showed that copying errors limit the length of a message that selection can maintain [2]. A common estimate is *n* < ln(*s*) / *u*, where *u* is the error per letter and *s* is how much faster the best word copies than the rest. With *u* = 3% and *s* = 2, words of about 20 letters could survive, which is roughly a million different words.

One copy takes 1,800 time units. For a film with a saturation magnetisation of 0.5 T, that is about 6 nanoseconds. If the exchange length is 5 to 10 nm, the parent whirl is about 80 to 160 nm across.

## 4. What this does not show

- **It is not an experiment.** The model is classical and simplified. It ignores the magnetic forces between layers, defects in the material, and the shape of real pulses.
- **It does not show evolution.** Copying, inheritance and errors appear in the simulation. Selection has not been tested.
- **The copying is driven from outside.** Shaped field pulses do the work here. In real films, a uniform field can already break one stripe into several whirls [3], but whether the turning direction survives that process is not known to me.
- **The samples are small.** The word tests use six different words at the weakest coupling and three at each of the others.
- **It has not been peer reviewed.** No physicist has checked the model or the results yet.

## 5. The experiment that would decide it

1. Prepare the same mixture of words in two films.
2. Give each film its own rhythm of field pulses, with a background field that destroys the weaker whirls.
3. Repeat for many rounds, then swap the rhythms.
4. In a third film, scramble the turning directions after every round. Abrupt pulses may be able to do this.

If each population does better under the rhythm it came from, and the scrambled film shows no such advantage, the words have adapted. If the scrambled film does just as well, the idea is wrong.

The words could be read with circularly polarised X-rays, which have already been used to detect turning directions in magnetic multilayers [4].

## 6. What is already known, and what may be new

- The turning direction of a whirl has been proposed as a one-bit memory [1].
- Whirls whose turning direction differs between layers have been observed [4].
- A quantum computing proposal uses the turning direction in each layer of a stack as one quantum bit [5].
- Whirls have been seen to split [6], and the division of larger composite whirls has been simulated for data storage [7].
- Self-replicating life without ordinary chemistry has been proposed inside stars, built from cosmic strings [8].

A search of papers and patents in English and Chinese in December 2026 found no earlier proposal that copies a word of turning directions by splitting a stack, or that treats such a word as something that could evolve. A search cannot prove that none exists, and corrections are welcome.

## 7. Reproducing the results

The README lists the commands. Each run has a fixed random seed, and every row in `results/` records its settings. Results may differ slightly on other processors, because rounding affects simulations with noise.

## References

1. X. Zhang, J. Xia, Y. Zhou, X. Liu, H. Zhang, M. Ezawa. Skyrmion dynamics in a frustrated ferromagnetic film and current-induced helicity locking-unlocking transition. *Nature Communications* 8, 1717 (2017).
2. M. Eigen. Selforganization of matter and the evolution of biological macromolecules. *Naturwissenschaften* 58, 465–523 (1971).
3. A. K. C. Tan, J. Lourembam, X. Chen, P. Ho, H. K. Tan, A. Soumyanarayanan. Skyrmion generation from irreversible fission of stripes in chiral multilayer films. *Physical Review Materials* 4, 114419 (2020). arXiv:2101.12696.
4. W. Legrand et al. Hybrid chiral domain walls and skyrmions in magnetic multilayers. *Science Advances* 4, eaat0415 (2018).
5. J. Xia, X. Zhang, X. Liu, Y. Zhou, M. Ezawa. Universal quantum computation based on nanoscale skyrmion helicity qubits in frustrated magnets. *Physical Review Letters* 130, 106701 (2023). arXiv:2204.04589.
6. T. Kim et al. Mechanisms of skyrmion and skyrmion crystal formation from the conical phase. *Nano Letters* (2020). doi:10.1021/acs.nanolett.0c00080.
7. C. Kind, D. Foster. Skyrmionic division. arXiv:2207.07337 (2022).
8. L. A. Anchordoqui, E. M. Chudnovsky. Can self-replicating species flourish in the interior of a star? *Letters in High Energy Physics* 2020, 166 (2020).
