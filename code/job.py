import subprocess,os,re,sys,time
from concurrent.futures import ThreadPoolExecutor
HERE=os.path.dirname(os.path.abspath(__file__))
def run(word='+',phases=(),holes=(),parents=(),out='',wires=(),cur=(),lcur=(),**p):
    p={k:v for k,v in p.items() if v is not None};s=f'word {word}\n'+''.join(f'{k} {v}\n' for k,v in p.items())+(f'out {out}\n' if out else '')
    s+=''.join('hole %g %g %g\n'%tuple(h) for h in holes)+''.join('parent %g %g\n'%tuple(h) for h in parents)
    s+=''.join('wire %g %g %g\n'%tuple(h) for h in wires)+(f'cur {len(cur)} '+' '.join(map(str,cur))+'\n' if cur else '')+(f'lcur {len(lcur)} '+' '.join(map(str,lcur))+'\n' if lcur else '')
    for ramp,hold,T,g in phases: s+=f'phase {ramp} {hold} {T} {len(g)} '+' '.join('%g %g %g %g %g'%tuple(x) for x in g)+'\n'
    o=subprocess.run([HERE+'/'+'stack'],input=s,capture_output=True,text=True).stdout; return parse(o)
def parse(o):
    R={};tag=None
    for l in o.splitlines():
        if l[0]=='@': tag=l[1:];R[tag]=[]
        elif l[0]=='L':
            b=l.split('|'); R[tag].append(dict(Q=float(b[0].split()[2]),b=[dict((k,float(v)) for k,v in re.findall(r'(\w+) (-?[\d.]+|nan)',x)) for x in b[1:]]))
        elif l[0]=='E': R['E_'+tag]=float(l.split()[1])
    return R
def pmap(f,jobs,n=2):
    with ThreadPoolExecutor(n) as ex: yield from ex.map(f,jobs)
def show(r,tag='final'):
    return ' / '.join(f"Q{y['Q']:+.2f} "+' '.join(f"[{b['x']:.0f},{b['y']:.0f} A{b['size']:.0f} h{b['hand']:+.2f} q{b['q']:+.2f}]" for b in y['b']) for y in r[tag])
