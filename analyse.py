"""Prints the tables in REPORT.md from the CSV files in results/."""
import csv, glob, os
HERE = os.path.dirname(os.path.abspath(__file__))
def load(name): return list(csv.DictReader(open(os.path.join(HERE, "results", name + ".csv"))))
def lonely(r):
    w, i = r["word"], int(r["layer"]) - 1
    return all(w[j] != w[i] for j in (i - 1, i + 1) if 0 <= j < len(w))
def tally(rows): return f"{sum(int(r['correct']) for r in rows)}/{len(rows)}"
for path in sorted(glob.glob(os.path.join(HERE, "results", "*.csv"))):
    name = os.path.basename(path)[:-4]; rows = load(name)
    for J, T, dt in sorted({(r["Jz"], r["T"], r["dt"]) for r in rows}):
        g = [r for r in rows if (r["Jz"], r["T"], r["dt"]) == (J, T, dt)]
        wrong = sum(r["copy"] != "?" and r["copy"] != r["parent"] for r in g)
        line = f"{name:20s} Jz={J:6s} T={T:4s} dt={dt:5s} correct {tally(g):7s} wrong {wrong:2d} unclear {sum(r['copy'] == '?' for r in g):2d}"
        if len(g[0]["word"]) > 1:
            line += f" | letters unlike every neighbour {tally([r for r in g if lonely(r)])}, others {tally([r for r in g if not lonely(r)])}"
            d = {}
            for r in g: d.setdefault((r["word"], r["seed"], r["daughter"]), []).append(int(r["correct"]))
            line += f" | perfect daughters {sum(all(v) for v in d.values())}/{len(d)}"
        print(line)
