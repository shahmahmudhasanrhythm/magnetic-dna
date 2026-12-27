import json,sys,glob
sc=lambda w:sum({'+':1,'-':-1}.get(c,0) for c in w)
def load_(n): return json.load(open(f'../results/evolution_{n}.json'))
def line(n):
    h=load_(n);print('==',n,'mean net letters by generation:',[round(sum(map(sc,x['pop']))/len(x['pop']),2) if x['pop'] else 'extinct' for x in h])
def pooled(names):
    S={};mut={'+':[0,0,0,0],'-':[0,0,0,0],'?':[0,0,0,0]};cp=[0,0];n=0;dh=0;tot=0
    for nm in names:
        for x in load_(nm)[1:]:
            for b in x['births']:
                tot+=1
                if b['mutated'] is None: dh+=1;continue
                if x['heat']:
                    for a,c in zip(b['born'],b['mutated']): mut[a][0]+=1;mut[a][1+'+-?'.index(c)]+=1
                if x['current']: k=(x['field'],sc(b['mutated'])*(1 if x['current']>0 else -1),'?' in b['mutated']);S.setdefault(k,[0,0]);S[k][1]+=1;S[k][0]+=b['after'] is not None
                if '?' not in b['parent']: cp[1]+=1;cp[0]+=b['born']==b['parent']
    return S,mut,cp,dh,tot
if __name__=='__main__':
    N=[f.split('evolution_')[1][:-5] for f in sorted(glob.glob('../results/evolution_*.json'))]
    for n in N: line(n)
    S,mut,cp,dh,tot=pooled([n for n in N])
    print('clean parents copied correctly',cp,'heat deaths',dh,'of',tot)
    print('heat: letter -> [n, to +, to -, to ?]',mut)
    print('season survival (field, letters matching the climate minus opposing, has damaged):')
    for k in sorted(S): print('  ',k,S[k])
