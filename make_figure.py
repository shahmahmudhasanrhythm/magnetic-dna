"""Draws figures/copying.png: one counterclockwise and one clockwise parent, copied with identical pulses."""
import os, subprocess, tempfile
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from run_experiments import EXE, ENV, HERE, GENTLE
fig, ax = plt.subplots(2, 4, figsize=(12, 3.7), dpi=200)
for r, (word, name) in enumerate((("+", "counterclockwise (+)"), ("-", "clockwise (\u2212)"))):
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([EXE, *map(str, [144, 64, 1, 0, 0.25, 0, 0, 0.5, 0.1, 0.1, 0.09, word, 1, 3, 8, *GENTLE])], env=ENV, cwd=d, stdout=subprocess.DEVNULL)
        for c, f in enumerate("abcd"):
            ax[r, c].imshow(np.asarray(Image.open(os.path.join(d, f + ".ppm"))), interpolation="bicubic")
            ax[r, c].set_xticks([]); ax[r, c].set_yticks([])
            for s in ax[r, c].spines.values(): s.set_color("#999999")
    ax[r, 0].set_ylabel(name, fontsize=11)
for c, t in enumerate(("Parent", "Stretched", "Cut", "Two daughters")): ax[0, c].set_title(t, fontsize=13)
plt.tight_layout(); os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
plt.savefig(os.path.join(HERE, "figures", "copying.png"))
