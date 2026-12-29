"""Build the report's numeric tables from the pinned runs. No interpolation."""
import csv
from pathlib import Path
import math
from statistics import median


def load(name):
    with open(name+'.csv',encoding='utf-8') as f:
        return list(csv.DictReader(f))


def check(b,msg):
    if not b:
        raise ValueError(msg)


def fmt(x):
    return f'{float(x):.3g}'


def table(header,rows):
    print('\n| '+' | '.join(header)+' |')
    print('|---'+'|---:'*(len(header)-1)+'|')
    for row in rows:
        print('| '+' | '.join(map(str,row))+' |')
    print()


def cost(r):
    if 'work' in r:
        return int(r['work'])
    if 'steps_per_orbit' in r:
        return int(r['steps_per_orbit'])*int(r['force'])
    return int(r['steps'])*int(r['force'])+int(r['extra_force'])


def valid(r):
    return ('done' not in r or (r['done']==r['nominal'] and float(r['max_rel_H'])<1
            and float(r['final_rel_H'])<1)) and math.isfinite(float(r['max_rel_H']))


def score(r):
    return [float(r['ms']),float(r['max_rel_H']),abs(float(r.get('apsis',r.get('phase'))))]


def frontier(rows):
    def dominates(a,b):
        return all(i<=j for i,j in zip(a,b)) and a!=b
    return sorted([a for a in rows if valid(a) and not any(
        valid(b) and dominates(score(b),score(a)) for b in rows)],key=score)


def tests():
    print("### Verification receipts\n")
    vr=[]
    for mode in ('isolated','optimize','warnings'):
        doc=Path('receipts/'+mode+'.txt').read_text().splitlines()
        check(doc[-1]=='PASS '+mode and sum(x.startswith('PASS') for x in doc)==3,mode)
        vr.append(['`'+doc[0]+'`', 'PASS','[Log](receipts/'+mode+'.txt)'])
    table(['Command in the mpmath environment','Result','Receipt'],vr)
    obs=[x.split() for x in doc if x.split(' ')[0] in ('Kepler','N-body','Spin','NLS','Magnetic')]
    check(len(obs)==15,'missing slopes')
    print("The high-precision state differences use 8, 16 and 32 steps. The final two columns are maxima over orders 4, 6 and 8. The invariant column applies to spin and NLS.\n")
    rows=[]
    for i in range(0,len(obs),3):
        b=obs[i:i+3]
        rows.append([b[0][0]]+[x[2] for x in b]+[fmt(max(float(x[4]) for x in b)),
             fmt(max(float(x[5]) for x in b)) if b[0][0] in ('Spin','NLS') else 'NA'])
    table(['Case','p4','p6','p8','Echo','Invariant'],rows)
    print("Binary64 C ratios are shown for all refinements. Each column gives the finer step count of a three-grid estimate. A tiny last difference signals loss of slope resolution.\n")
    rows=[]
    data=load('convergence')
    for model in ['Kepler','Solar','Spin','NLS']:
        for p in '468':
            items=[r for r in data if r['model']==model and r['method'].endswith(p) and r['log2_ratio']]
            check(len(items)==4,model+p)
            rows.append([model+' '+items[0]['method']]+[fmt(r['log2_ratio']) for r in items]+[fmt(items[-1]['max_difference'])])
    table(['C model','16','32','64','128','Last difference'],rows)


def work_tables():
    ka=load('kepler')+load('eccentric')+load('lift')+load('refine')
    sets=[('Kepler '+e,[r for r in ka if r['e']==e and r['series']!='calibrate'],budget)
          for e,budget in zip(['0.50','0.90','0.99'],[256,3072,98304])]
    sets.extend([('Solar',[r for r in load('solar') if r['series']!='ref'],2400000),
                 ('Spin',load('spin'),480000), ('NLS',load('nls'),3072)])
    pareto=[]
    for system,items,work in sets:
        kep=system.startswith('Kepler')
        inv='max_rel_L' if 'max_rel_L' in items[0] else 'max_invariant'
        for r in items:
            check(cost(r)>0 and float(r['ms'])>0,system+' nonpositive work')
            if 't1_ms' in r:
                check(float(r['ms'])==median(float(r['t%d_ms'%j]) for j in (1,2,3)),system+' timing')
        w=[r for r in items if r['series']=='wall']
        a={r['method']:r for r in items if r['series']=='work' and int(r['budget'])==work}
        check(len(w)==len(a)==(11 if system=='Solar' else 12),system+' rows')
        print('### '+system+'\n')
        print(f"The left pair of errors uses the {work:,} work target. The right block uses the {w[0]['budget']} ms target. A dagger marks a completed wall run outside ±15% of the target.\n")
        name={'Spin':'ΔS','Solar':'Jupiter','NLS':'Phase'}.get(system,'Apsis')
        fields=['Method','Work','ms','H',name,'Wall steps','ms','H',name,'Invariant','Echo']
        if kep:
            fields+=['µs/orbit','ΔM']
        rows=[]
        for r in w:
            t=a[r['method']]
            y=score(t)
            z=score(r)
            q=[r['method'],cost(t)]+([fmt(x) for x in y] if valid(t) else ['NA','fail','NA'])
            if valid(r) and abs(z[0]/float(r['budget'])-1)>.15:
                q[0]+=' †'
            q.append(r.get('steps_per_orbit',r.get('steps')))
            q+=([fmt(x) for x in z]+[fmt(r[inv]),fmt(r['reverse'])] if valid(r) else ['NA','fail','NA','NA','NA'])
            if kep:
                q+=[fmt(r['us_per_orbit']),fmt(r['mean_anomaly'])] if valid(r) else ['NA','NA']
            rows.append(q)
        table(fields,rows)
        bad=[r['method']+' '+r['series']+' '+r['budget']+' ('+r.get('done','?')+' periods, H '+fmt(r['max_rel_H'])+')' for r in items if not valid(r)]
        if bad:
            print('Excluded runs include '+', '.join(bad)+'.\n')
        if system=='Kepler 0.99':
            print('Additional 10,000-period refinements are outside the common budget.')
            table(['Method','Steps/orbit','ms','H','Apsis','ΔM'],
                  [[r['method'],r['steps_per_orbit']]+[fmt(r[x]) for x in ['ms','max_rel_H','apsis','mean_anomaly']]
                   for r in items if r['series']=='refine'])
        front=frontier(items)
        for r in front:
            pareto.append([system,r['method'],r['series'],cost(r),r.get('steps_per_orbit',r.get('steps'))]+[fmt(x) for x in score(r)]+[fmt(r[inv])])
    print('### Observed Pareto frontier\n')
    print('A row remains when no other eligible point in the same system weakly improves all three of elapsed time, energy error and the secondary error with one strict gain. Secondary error is absolute apsidal precession, wrapped Jupiter angle, total-spin drift or NLS phase. Invariant errors are shown alongside. The spin frontier includes the fixed-step long run. Small differences near a numerical floor or within timing noise are unresolved.\n')
    table(['System','Method','Series','Work','Steps','ms','H','Secondary','Invariant'],pareto)
    print('### Repeat timings at fixed Kepler step counts')
    print('The CPU-15 repeat uses three independent trajectories in alternating method order, each with 10,000 periods. It keeps the original step counts and does not replace the main elapsed times. The errors were reproducible. Scheduling variation makes the timing spread material.\n')
    rep=load('repeats')
    rows=[]
    for e in ['0.50','0.90']:
        for m in ['Y4','BM6','BM11','FG4','Lift4']:
            group=[r for r in rep if r['method']==m and r['e']==e]
            check(len(group)==3 and len(set(tuple(x[k] for k in ('steps_per_orbit','max_rel_H','apsis')) for x in group))==1,'repeat')
            times=[float(r['ms']) for r in group]
            rows.append([e,m,group[0]['steps_per_orbit']]+[round(x,2) for x in times+[median(times)]])
    table(['e','Method','Steps/orbit','ms 1','ms 2','ms 3','Median'],rows)
    print('### Exact FFT pairs\n')
    data=load('nls')
    def get(method,label,b):
        return next(r for r in data if r['method']==method and r['series']==label and r['budget']==str(b))
    comparisons=[]
    for b in [3072,6144,12288]:
        for m in ['P4','P6','P8']:
            x,y=get(m,'work',b),get('LF','pair_'+m,b)
            check(cost(x)==cost(y),'FFT pair')
            comparisons.append([m,cost(x),fmt(x['ms']),fmt(y['ms']),fmt(x['max_rel_H']),fmt(y['max_rel_H']),
              fmt(x['phase']),fmt(y['phase']),fmt(float(y['phase'])/float(x['phase']))])
    table(['Method','FFTs','ms','LF ms','H','LF H','Phase','LF phase','Phase gain'],comparisons)
    print('### Spin at 100,000 steps\n')
    table(['Method','ms','H','Signed final H','Casimir','ΔS','Echo'],
          [[r['method']]+[fmt(r[x]) for x in ['ms','max_rel_H','final_rel_H','max_invariant','phase','reverse']]
           for r in load('spin') if r['series']=='long'])


if __name__=='__main__':
    tests()
    print('## Work and precision by system\n')
    work_tables()
