# Prints the tables used in the report from the raw results.
import json,collections
for f,k in (('words','w'),('speed','rs'),('cut','rc'),('hole','hole'),('temp','T'),('alpha','alpha'),('fine','w')):
    D=collections.defaultdict(list)
    for l in open(f'../results/{f}.jsonl'): r=json.loads(l);D[r[k]].append(r)
    for a,rs in D.items():
        x=[v for r in rs if r['two'] for d in r['letters'] for v in d]
        print(f'{f:6s} {k}={a!s:7s} runs {len(rs)}  divided {sum(r["two"] for r in rs)}  right {x.count(1)} of {len(x)}')
