"""Exact two-observation Gaffke coverage over fixed Bernoulli marginals."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib,json,time
ROOT=Path(__file__).resolve().parent

def cdf(x,y,z):
    a,b=sorted([x,y])
    if b==0:return F(int(z>=0))
    if z<=0:return F(0)
    if z>=b:return F(1)
    if a and z<a:return z*z/(a*b)
    return 1-(b-z)**2/(b*(b-a))

def census():
    spec=json.loads((ROOT/'inputs.json').read_text());cases=[]
    summary=dict(cells=0,product_max_violations=0,dependence_max_violations=0,product_average_violations=0,dependence_average_violations=0,dependence_changes_max_risk=0)
    for ident,(p1s,p2s,s1s,s2s,als)in enumerate(product(spec['probabilities'],spec['probabilities'],spec['scales'],spec['scales'],spec['alphas']),1):
        p1,p2,s1,s2,alpha=map(F,[p1s,p2s,s1s,s2s,als]);lo=max(F(0),p1+p2-1);hi=min(p1,p2);t=p1*p2
        targets={'maximum_marginal_mean':max(p1*s1,p2*s2),'average_marginal_mean':(p1*s1+p2*s2)/2}
        states=[]
        for i,j in product([0,1],repeat=2):
            x,y=s1*i,s2*j
            bytarget={name:dict(target=str(v),cdf_at_target=str(cdf(x,y,v)),exceeds_target=bool(max(x,y)>0 and cdf(x,y,v)<alpha))for name,v in targets.items()}
            states.append(dict(bits=str(i)+str(j),observations=list(map(str,[x,y])),targets=bytarget))
        couplings=[]
        for mode,q in [('lower',lo),('independent',t),('upper',hi)]:
            mass=[1-p1-p2+q,p2-q,p1-q,q]
            risk={name:sum(m for m,row in zip(mass,states)if row['targets'][name]['exceeds_target'])for name in targets}
            couplings.append(dict(mode=mode,p11=str(q),masses=list(map(str,mass)),risk={k:str(v)for k,v in risk.items()}))
        envelope={name:dict(minimum=str(min(F(couplings[0]['risk'][name]),F(couplings[2]['risk'][name]))),maximum=str(max(F(couplings[0]['risk'][name]),F(couplings[2]['risk'][name]))))for name in targets}
        summary['cells']+=1
        for short,name in [('max','maximum_marginal_mean'),('average','average_marginal_mean')]:
            summary['product_'+short+'_violations']+=int(F(couplings[1]['risk'][name])>alpha)
            summary['dependence_'+short+'_violations']+=int(F(envelope[name]['maximum'])>alpha)
        summary['dependence_changes_max_risk']+=int(envelope['maximum_marginal_mean']['minimum']!=envelope['maximum_marginal_mean']['maximum'])
        cases.append(dict(id=ident,p1=p1s,p2=p2s,s1=s1s,s2=s2s,alpha=als,marginal_means=list(map(str,[p1*s1,p2*s2])),targets={k:str(v)for k,v in targets.items()},states=states,couplings=couplings,envelope=envelope,zero_bound_risk='0'))
    return dict(schema=1,spec=spec,input_sha256=hashlib.sha256((ROOT/'inputs.json').read_bytes()).hexdigest(),summary=summary,cases=cases)

if __name__=='__main__':
    started=time.time();(ROOT/'results').mkdir(exist_ok=True);d=census();f=ROOT/'results/study.json';f.write_text(json.dumps(d,separators=(',',':'))+'\n');(ROOT/'analysis/run.json').write_text(json.dumps(dict(command='python3 run.py',seconds=time.time()-started,sha256=hashlib.sha256(f.read_bytes()).hexdigest()),indent=2)+'\n');print(json.dumps(d['summary'],indent=2))
