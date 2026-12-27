import json,os,numpy as np,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from evolution_stats import load_,sc
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'text.color':'#191919','axes.labelcolor':'#191919','xtick.color':'#555','ytick.color':'#555','axes.edgecolor':'#bbb','axes.spines.top':False,'axes.spines.right':False})
C={'+':'#257de0','-':'#f47230','?':'#ffffff'}
OUT='../figures'
def panel(ax,n,title,K=6):
    h=load_(n);G=len(h)
    for x in h[1:]:
        c=x['current'];
        if c: ax.axvspan(x['gen']-.5,x['gen']+.5,color='#257de0' if c>0 else '#f47230',alpha=.10,lw=0)
    for x in h:
        for i,w in enumerate(sorted(x['pop'],key=lambda w:-sc(w))):
            for j,ch in enumerate(w):
                ax.add_patch(plt.Rectangle((x['gen']-.36+j*.25,i+.12),.22,.76,fc=C[ch],ec='#777' if ch=='?' else C[ch],lw=.7,ls='-'))
        if not x['pop']: ax.text(x['gen'],K/2,'extinct',ha='center',va='center',fontsize=8.5,color='#191919')
    ax.set_xlim(-.6,18.6);ax.set_ylim(K+.05,-.05);ax.set_yticks([]);ax.spines['left'].set_visible(False);ax.set_title(title,loc='left',fontsize=10,fontweight='bold');ax.set_xticks(range(0,19,3));ax.tick_params(length=0,labelbottom=True)
def evolution(names,fn):
    f,ax=plt.subplots(len(names),1,figsize=(9.6,1.95*len(names)+.4),sharex=True,gridspec_kw=dict(hspace=.3,left=.015,right=.99,top=.965,bottom=.055))
    for a,(n,t) in zip(np.atleast_1d(ax),names): panel(a,n,t)
    np.atleast_1d(ax)[-1].set_xlabel('generation');f.savefig(f'{OUT}/{fn}',dpi=170,facecolor='white');plt.close(f)
def speeds():
    from theory import coeff,sweep
    H,N=coeff(2.2,40);th=sweep(H,N,2.2,'+++++',1)[0];d=json.load(open('../results/wall_speeds.json'));names=['weak letter\n(bottom +, pulled)','middle letter','strong letter\n(top +, pulled)'];m=[]
    for i in range(3):
        ok=max([v for v,o,r in d if o and r[0][i] is None]);bad=min([v for v,o,r in d if o and r[0][i] is not None]);m.append((ok,bad))
    f,(a,b)=plt.subplots(1,2,figsize=(9.6,3.3),gridspec_kw=dict(wspace=.28,left=.075,right=.985,top=.88,bottom=.2))
    for i in range(3):
        a.plot([i,i],m[i],color='#257de0',lw=9,solid_capstyle='butt');a.plot([i-.22,i+.22],[th[i+1]]*2,color='#f47230',lw=2.5)
    a.set_xticks(range(3),names,fontsize=8.5);a.set_xlim(-.5,2.5);a.set_ylim(0,.24);a.set_ylabel('wall speed (cells per time unit)');a.set_title('Speed at which a letter breaks',loc='left',fontsize=10,fontweight='bold')
    a.text(.05,m[0][1]+.012 if th[1]<m[0][1] else th[1]+.008,'theory',fontsize=8.5,ha='center');a.text(1.13,sum(m[1])/2,'simulation: safe below,\nbroken above',fontsize=8.5,va='center')
    # survival ladder from the pooled seasons
    import glob;from evolution_stats import pooled
    S=pooled([q.split('evolution_')[1][:-5] for q in sorted(glob.glob('../results/evolution_climate*.json'))])[0];Fs=sorted({k[0] for k in S});lv=[(3,'3 of 3 match'),(1,'2 of 3 match'),(-1,'1 of 3 match'),(-3,'0 of 3 match')]
    for i,(net,t) in enumerate(lv):
        for j,F in enumerate(Fs):
            s=S.get((F,net,False));
            if not s: b.text(j,i,'·',ha='center',va='center',color='#aaa');continue
            q=s[0]/s[1];b.add_patch(plt.Rectangle((j-.47,i-.44),.94,.88,fc=plt.cm.Blues(.08+.72*q),ec='white'));b.text(j,i,f'{s[0]}/{s[1]}',ha='center',va='center',fontsize=9,color='white' if q>.6 else '#191919')
    b.set_xlim(-.5,len(Fs)-.5);b.set_ylim(3.5,-.5);b.set_xticks(range(len(Fs)),[f'{F:.3f}' for F in Fs]);b.set_yticks(range(4),[t for _,t in lv]);b.set_xlabel('season field');b.tick_params(length=0);[b.spines[s].set_visible(False) for s in ('left','bottom')];b.set_title('Bubbles that survive a season',loc='left',fontsize=10,fontweight='bold')
    f.savefig(f'{OUT}/speeds_and_selection.png',dpi=170,facecolor='white');plt.close(f)
if __name__=='__main__':
    speeds();evolution([('climate1','Run 1: the climate favours + (blue), then − (orange)'),('climate2','Run 2: same schedule, new random numbers'),('neutral1','No current: words change, but none is favoured'),('nomutation1','No heat pulses: almost nothing new appears, and the population dies')],'evolution.png')
