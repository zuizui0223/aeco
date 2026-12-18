"""python scripts/audit_exchangeability_v0_3.py ARTIFACT.zip > manuscript/exchangeability_v0.3.csv"""
import csv, hashlib, io, json, statistics, sys, zipfile
from pathlib import Path

raw = Path(sys.argv[1]).read_bytes()
if hashlib.sha256(raw).hexdigest() != '734f25698c69985220d925a00ed00dd391b6c382077ca70165f2b11a6398f8ea':
    raise ValueError('Expected GitHub artifact 15575242519')
z = zipfile.ZipFile(io.BytesIO(raw))
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow('frame incidence actual_variable min_random max_random mean_random subset draws min_subset max_subset actual_minus_mean draws_at_or_below_actual'.split())
for frame, res in json.loads(z.read('summary.json'))['results'].items():
    rows = list(csv.DictReader(io.StringIO(z.read(frame+'_geo_draws.csv').decode())))
    counts = [int(r['variable_species']) for r in rows]
    target = res['geo_variable_species']
    assert len(rows)==499 and abs(statistics.mean(counts)-res['geo_random_variable_species_mean'])<1e-10
    cutoff = sorted(counts)[49]
    for inc in ('points','range'):
        ref = res['geo_reference'][inc]
        actual = ref['refined_exact']
        for name, keep in [('all',lambda n: True),('lowest_50_with_ties',lambda n:n<=cutoff),('exact',lambda n:n==target)]:
            subset = [(n,float(r[inc])) for n,r in zip(counts,rows) if keep(n)]
            stats = ['']*4
            if subset:
                ns,vals = zip(*subset)
                gap = actual-statistics.mean(vals)
                hits = sum(v<=actual for v in vals)
                if name=='all':
                    assert abs(gap-ref['actual_minus_random'])<1e-10
                    assert abs((1+hits)/500-ref['lower_reference_tail'])<1e-10
                stats = [min(ns),max(ns),round(gap,7),hits]
            out.writerow([frame,inc,target,min(counts),max(counts),round(statistics.mean(counts),4),name,len(subset),*stats])
