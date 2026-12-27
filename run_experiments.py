"""Runs every experiment quoted in REPORT.md and writes one CSV row per daughter layer to results/.
Usage: python3 run_experiments.py [single|words|coupling|timestep|abrupt|all]"""
import csv, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "src", "spin_copy")
ENV = dict(os.environ, D="0.3", DTH="20", OMP_NUM_THREADS="1")
WORDS = ["+-++-+--", "-+-+-+-+", "+--+-++-", "++-+--+-", "-++-+-+-", "+-+--+-+"]

GENTLE = [-0.03, 42, 13, 600, 0.3, 6, 100, 500, 200, 200]   # stretch field, half-length, half-height, hold, cut field, half-width, hold, rest, ramp times
ABRUPT = [-0.10, 42, 13, 400, 0.8, 6, 150, 900, 1, 1]        # stronger pulses switched on and off almost instantly

def simulate(word, seed, Jz=0.0, T=0.1, dt=0.1, pulses=GENTLE):
    args = [144, 64, len(word), 0, 0.25, 0, Jz, 0.5, T, dt, 0.09, word, 1, seed, 8, *pulses]
    out = subprocess.run([EXE, *map(str, args)], env=ENV, capture_output=True, text=True).stdout
    rows = []
    for layer, line in enumerate(l for l in out.split("daughters")[1].splitlines() if "layer" in l):
        whirls = sorted((float(x), int(s), float(h)) for x, s, h in
                        re.findall(r"\[(-?\d+),-?\d+ sz(\d+) hand ([+-][\d.]+)", line) if int(s) > 100)
        Q = float(re.search(r"Q=([-\d.]+)", line)[1])
        for side in range(2):
            h = whirls[side][2] if len(whirls) == 2 else None
            read = "?" if h is None or abs(h) < 0.6 else ("+" if h > 0 else "-")
            rows.append(dict(word=word, seed=seed, Jz=Jz, T=T, dt=dt, layer=layer + 1,
                             daughter="left" if side == 0 else "right", parent=word[layer], copy=read,
                             handedness=h, whirls_in_layer=len(whirls), topological_charge=Q,
                             correct=int(read == word[layer])))
    return rows

def experiment(name, jobs):
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        rows = [r for rs in pool.map(lambda j: simulate(**j), jobs) for r in rs]
    path = os.path.join(HERE, "results", name + ".csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
    for key in sorted({(r["Jz"], r["T"], r["dt"]) for r in rows}):
        g = [r for r in rows if (r["Jz"], r["T"], r["dt"]) == key]
        print(f"{name}: Jz={key[0]} T={key[1]} dt={key[2]}  correct {sum(r['correct'] for r in g)}/{len(g)}"
              f"  wrong {sum(r['copy'] not in '?' and not r['correct'] for r in g)}"
              f"  unclear {sum(r['copy'] == '?' for r in g)}", flush=True)

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    if what in ("single", "all"):
        experiment("single_letter", [dict(word=w, seed=s, T=T) for T in (0.1, 0.3) for w in "+-" for s in range(1, 17 if T == 0.1 else 9)])
    if what in ("timestep", "all"):
        experiment("timestep_check", [dict(word=w, seed=s, dt=0.05) for w in "+-" for s in range(1, 5)])
    if what in ("abrupt", "all"):
        experiment("abrupt_pulses", [dict(word=w, seed=s, pulses=ABRUPT) for w in "+-" for s in range(1, 9)])
    if what in ("words", "all"):
        experiment("eight_letter_words", [dict(word=w, seed=21 + i, Jz=0.001) for i, w in enumerate(WORDS)])
    if what in ("coupling", "all"):
        experiment("layer_coupling", [dict(word=w, seed=21 + i, Jz=J) for J in (0.005, 0.02) for i, w in enumerate(WORDS[:3])])
