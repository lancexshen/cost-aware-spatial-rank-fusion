"""Reconcile integer changes in the LCC and all Figure 8 summaries.
Read the archived CSV tables without performing model selection.
"""
import csv
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
from statistics import mean

folder = Path(__file__).resolve().parents[1] / 'data' / 'transfer'
def read(name):
    with (folder/name).open(encoding='utf-8-sig') as h:
        return list(csv.DictReader(h))
def get_mean(rows):
    a,b=(mean(Fraction(int(r[k+'_count'])*100,int(r['n'])) for r in rows) for k in ['single','borda'])
    return [float(a),float(b),float(b-a),float(100*(b-a)/a) if a else None]
def fmt(z):
    return ' '.join(f'{a:.2f}' for a in z)
def matches(df,arr):
    for field,actual in zip(['single_pct','borda_pct','gain_pp','relative_pct'],arr):
        assert abs(float(df[field])-actual)<1e-6,(field,actual,df[field])

all_rows=read('paired.csv')
assert len(all_rows)==6600
d=[r for r in all_rows if r['plan']=='Radius_P']
assert len(d)==1320
matched=defaultdict(list)
pools=defaultdict(list)
exps=defaultdict(list)
for row in d:
    k=tuple(float(row[c]) for c in ['R','p','alpha'])
    matched[k].append(row)
    pools[k[:2]].append(row)
    exps[k[1]].append(row)
assert len(matched)==440 and len(pools)==44 and len(exps)==11
for row in read('all_440.csv'):
    k=tuple(float(row[c]) for c in ['R','p','alpha'])
    assert len(matched[k])==3
    matches(row,get_mean(matched[k]))
for row in read('radius_cost.csv'):
    k=float(row['R']),float(row['p'])
    assert len(pools[k])==30
    matches(row,get_mean(pools[k]))
    assert int(row['budgets_with_positive_mean'])==sum(get_mean(matched[k+(i/10,)])[2]>0 for i in range(1,11))
for row in read('cost_exponent.csv'):
    matches(row,get_mean(exps[float(row['p'])]))
assert fmt(get_mean(d))=='80.60 81.36 0.76 0.95'
assert fmt(get_mean(exps[.4]))=='63.16 68.97 5.80 9.19'
assert sum(get_mean(gr)[2]>0 for key,gr in matched.items() if key[1]==.4)==37
assert max(exps,key=lambda p:get_mean(exps[p])[2])==.4
wins=[key for key in pools if min(get_mean(matched[key+(a/10,)])[2] for a in range(1,11))>0]
assert sorted(wins)==[(.01,.4),(.015,.4)]
print('Single (%) | Borda (%) | difference (pp) | ratio-of-means increase (%)')
for r,expected,avg in [(0.01,'10.99 25.22 14.23 129.50','7.16'),(0.015,'6.00 17.90 11.90 198.33','6.86')]:
    row=matched[r,.4,.1]
    assert fmt(get_mean(row))==expected
    assert all(int(z['borda_count'])>int(z['single_count']) for z in row)
    assert f'{get_mean(pools[r,.4])[2]:.2f}'==avg
    print('p=0.4 alpha=0.1 R=',r,expected)
paris=[z for z in d if z['network']=='Paris' and float(z['p'])==.4 and float(z['R']) in (.010,.015) and float(z['alpha']) in (.5,.6,.7)]
assert len(paris)==6 and all(int(z['borda_count'])>2*int(z['single_count']) for z in paris)
assert fmt(get_mean(paris))=='25.97 59.95 33.98 130.84'
assert read('paris_budget.csv') == paris
print('Paris, all six pairs:',fmt(get_mean(paris)))
print('All 440 triples, 44 pairs, 11 exponents and manuscript results verified from integer LCC losses.')
