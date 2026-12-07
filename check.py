"""Verify coverage using exact clipped-simplex areas and marginal constraints."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from copy import deepcopy
import hashlib,json
ROOT=Path(__file__).resolve().parent

def triangle_cdf(x,y,z):
    polygon=[(Q(0),Q(0)),(Q(1),Q(0)),(Q(0),Q(1))];out=[]
    for a,b in zip(polygon,polygon[1:]+polygon[:1]):
        va=x*a[0]+y*a[1]-z;vb=x*b[0]+y*b[1]-z
        if va<=0:out.append(a)
        if (va<0<vb)or(vb<0<va):
            t=va/(va-vb);out.append(tuple(a[k]+t*(b[k]-a[k])for k in range(2)))
        elif va>0 and vb==0:out.append(b)
    if len(out)<3:return Q(0)
    return abs(sum(a[0]*b[1]-a[1]*b[0]for a,b in zip(out,out[1:]+out[:1])))

def validate(d):
    spec=json.loads((ROOT/'inputs.json').read_text());assert d['spec']==spec and len(d['cases'])==675
    assert d['input_sha256']==hashlib.sha256((ROOT/'inputs.json').read_bytes()).hexdigest()
    summary=dict(cells=0,product_max_violations=0,dependence_max_violations=0,product_average_violations=0,dependence_average_violations=0,dependence_changes_max_risk=0);area_checks=0;coupling_checks=0
    params=product(spec['probabilities'],spec['probabilities'],spec['scales'],spec['scales'],spec['alphas'])
    for ident,(case,params)in enumerate(zip(d['cases'],params),1):
        assert case['id']==ident and tuple(case[k]for k in ['p1','p2','s1','s2','alpha'])==params
        p1,p2,s1,s2,alpha=map(Q,params);means=[p1*s1,p2*s2];assert list(map(Q,case['marginal_means']))==means
        targets={'maximum_marginal_mean':max(means),'average_marginal_mean':sum(means)/2};assert {k:Q(v)for k,v in case['targets'].items()}==targets
        indicators={k:[]for k in targets};assert len(case['states'])==4
        for row,(i,j)in zip(case['states'],product([0,1],repeat=2)):
            obs=[i*s1,j*s2];assert row['bits']==str(i)+str(j)and list(map(Q,row['observations']))==obs
            for name,target in targets.items():
                k=triangle_cdf(*obs,target);stored=row['targets'][name];assert Q(stored['target'])==target and Q(stored['cdf_at_target'])==k
                # A nonzero triangle projection has a continuous strictly increasing CDF on its support.
                exceeds=k<alpha;assert stored['exceeds_target']==exceeds;indicators[name].append(int(exceeds));area_checks+=1
        lo=max(Q(0),p1+p2-1);hi=min(p1,p2);expected=[('lower',lo),('independent',p1*p2),('upper',hi)];assert len(case['couplings'])==3
        risksets={k:[]for k in targets}
        for row,(mode,t)in zip(case['couplings'],expected):
            masses=list(map(Q,row['masses']));assert row['mode']==mode and Q(row['p11'])==t and len(masses)==4
            assert all(m>=0 for m in masses)and sum(masses)==1
            assert masses[2]+masses[3]==p1 and masses[1]+masses[3]==p2 and masses[3]==t
            for name in targets:
                risk=sum(m*b for m,b in zip(masses,indicators[name]));assert Q(row['risk'][name])==risk;risksets[name].append(risk)
        for name,bits in indicators.items():
            minimum=min(risksets[name][0],risksets[name][2]);maximum=max(risksets[name][0],risksets[name][2]);assert Q(case['envelope'][name]['minimum'])==minimum and Q(case['envelope'][name]['maximum'])==maximum
            intercept=(1-p1-p2)*bits[0]+p2*bits[1]+p1*bits[2];slope=bits[0]-bits[1]-bits[2]+bits[3]
            for j in range(11):
                t=lo+(hi-lo)*Q(j,10);risk=intercept+slope*t;assert minimum<=risk<=maximum;coupling_checks+=1
        assert case['zero_bound_risk']=='0';summary['cells']+=1
        for short,name in [('max','maximum_marginal_mean'),('average','average_marginal_mean')]:
            summary['product_'+short+'_violations']+=int(risksets[name][1]>alpha)
            summary['dependence_'+short+'_violations']+=int(max(risksets[name][0],risksets[name][2])>alpha)
        summary['dependence_changes_max_risk']+=int(risksets['maximum_marginal_mean'][0]!=risksets['maximum_marginal_mean'][2])
    assert d['summary']==summary
    # Exact boundary controls: strict miscoverage excludes K=alpha; clipping agrees at degenerate samples.
    assert triangle_cdf(Q(1),Q(1),Q(1,2))==Q(1,4)
    assert triangle_cdf(Q(0),Q(0),Q(0))==1
    return dict(summary=summary,exact_triangle_area_checks=area_checks,interior_coupling_checks=coupling_checks)

if __name__=='__main__':
    d=json.loads((ROOT/'results/study.json').read_text());out=validate(d);rejected=[]
    for name in ['invalid_marginals','altered_risk','missing_cell']:
        bad=deepcopy(d)
        if name=='invalid_marginals':bad['cases'][0]['couplings'][0]['masses'][0]='1/2'
        elif name=='altered_risk':bad['cases'][0]['couplings'][0]['risk']['maximum_marginal_mean']='1'
        else:bad['cases'].pop()
        try:validate(bad)
        except(AssertionError,KeyError):rejected.append(name)
        else:raise AssertionError('Accepted corruption '+name)
    out.update(corruptions_rejected=rejected,study_sha256=hashlib.sha256((ROOT/'results/study.json').read_bytes()).hexdigest(),scope='Independent same-author checker, not external review');(ROOT/'results/independent-check.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
