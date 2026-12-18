"""Run with Python 3. Rebuild the manuscript table and figure from frozen means."""
from pathlib import Path
import csv
from html import escape

root = Path(__file__).resolve().parents[1] / 'manuscript'
with (root / 'geographic_reference_evidence_v0.1.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == len({(r['frame'],r['grain_km']) for r in rows}) == 16
svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 810" width="980" height="810" role="img"><title>Geographic contrasts and centered random subdivision intervals</title><rect width="980" height="810" fill="white"/>']
def label(x,y,s,size=16,bold=400,color='#16374a',align='start'):
    svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-family="Arial,sans-serif" font-weight="{bold}" text-anchor="{align}" font-size="{size}">{escape(s)}</text>')
def x(v):
    return round(605+v*1450,3)
label(22,37,'Geographic grouping and expected reproductive category richness',24,700)
label(22,68,'Geographic expectation minus mean random expectation (types per cell)',17)
label(22,103,'Frame / grain',15,700)
label(855,103,'Difference',15,700,align='end')
label(950,103,'Lower tail',15,700,align='end')
for i in range(-4,3):
    v=i/20
    color='#395263' if i==0 else '#e4ebef'
    svg.append(f'<path d="M{x(v)} 121V694" stroke="{color}"/>')
    label(x(v),112,f'{v:.2f}',14,align='middle')
def key(r):
    return (r['frame'].split()[0],-int(r['grain_km']),rows.index(r))
names={'original':'Original','withhold 29':'Exclude 29','withhold 31':'Exclude 31','expanded':'Expanded','primary':'Primary','100km':'Finer grid','known_uncertainty':'Known uncertainty','100_counts':'≥100 records'}
with (root/'gap_breakdown_v0.2.csv').open('w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['frame','grain_km','parent_minus_observed','parent_minus_random','random_minus_geo','geo_minus_observed'])
    y=121
    for i,r in enumerate(sorted(rows,key=key)):
        frame,s=r['frame'].split(' ',1)
        if i in (0,8,12):
            y+=27
            label(22,y,{'historical':'Historical ranges','points':'Voucher records','range':'Paired ranges'}[frame],17,700)
        y+=30
        p,m,g,o,d,l,h=[float(r[k]) for k in ('parent_expected','random_partition_mean','geo_expected','observed','geo_minus_random','reference_q025_centered','reference_q975_centered')]
        assert abs(g-m-d)<2e-9 and l<h and abs((p-m)-d+(g-o)-(p-o))<2e-9
        out.writerow([r['frame'],r['grain_km'],*[f'{a:.9f}' for a in (p-o,p-m,m-g,g-o)]])
        label(22,y,names[s]+' · '+r['grain_km']+' km')
        svg.append(f'<path d="M{x(l)} {y-5}H{x(h)}" stroke="#a8bdc9" stroke-width="7"/><circle cx="{x(d)}" cy="{y-5}" r="6" fill="#b23e20" stroke="white"/>')
        label(855,y,f'{d:.4f}',16,align='end')
        label(950,y,r['lower_reference_tail'][:5],16,align='end')
label(22,735,'Orange dots show geographic contrasts. Bars show the central 95% of 499 random expectations',16)
label(22,760,'centered on their mean. These are reference distributions, not confidence intervals.',16)
label(22,785,'The lower tail is directional. Frames overlap and use equal block weights.',15,400,'#476478')
(root/'spatial_contrasts_v0.2.svg').write_text('\n'.join(svg+['</svg>'])+'\n')
