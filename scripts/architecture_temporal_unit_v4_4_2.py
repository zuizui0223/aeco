#!/usr/bin/env python3
"""V4.4.2: one documented plot-token recovery attempt, no outcome-driven parsing."""
import hashlib,json,re
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import architecture_temporal_replay_v4_4_1 as replay
import architecture_temporal_v4_4 as v44

OUT=Path("results/v4.4.2")
# Match explicit A_1 ... G_42 tokens inside sample/event labels. A bounded
# token, not a fuzzy label or inferred geographic grouping. No alternative
# patterns are selected according to ecological outputs.
TOKEN=re.compile(r"(?<![A-Za-z0-9])([A-G])_([1-9][0-9]?)(?![A-Za-z0-9])")
def tokens(label):
    return [f"{a}_{int(n)}" for a,n in TOKEN.findall(label) if 1<=int(n)<=42]

def selftest():
    assert tokens("A_1")==["A_1"]
    assert tokens("event_A_1_2014_12_01")==["A_1"]
    assert tokens("event_G_42-visit3")==["G_42"]
    assert tokens("AA_1")==[]
    assert tokens("A_100")==[]
    assert tokens("A_1_B_7")==["A_1","B_7"]

def shape(s):
    # Only anonymized character-class skeletons; no raw IDs, dates or positions.
    return re.sub(r"[A-Za-z]+","L",re.sub(r"[0-9]+","D",s))

def audit(d):
    labels=sorted(d["plot"].unique())
    matches={k:tokens(k) for k in labels}
    nmatch=Counter(len(v) for v in matches.values())
    report={"record_rows":len(d),"distinct_sample_labels":len(labels),
            "token_multiplicity_by_label":{str(k):v for k,v in sorted(nmatch.items())},
            "sample_label_shapes":dict(Counter(shape(k) for k in labels)),
            "coordinate_pair_count":len(d[["LATITUDE_n","LONGITUDE_n"]].drop_duplicates()),
            "label_date_combinations":len(d[["plot","date"]].drop_duplicates())}
    if any(len(v)!=1 for v in matches.values()):
        return None,dict(report,status="documented_plot_token_unresolved")
    p=d.copy();p["plot"]=p["plot"].map({k:v[0] for k,v in matches.items()})
    names=sorted(p["plot"].unique())
    num=[int(x.split("_")[1]) for x in names]
    area=Counter(x[0] for x in names)
    report.update(recovered_plot_count=len(names),plot_counts_by_area=dict(area),
                  all_plot_numbers_reconciled=sorted(num)==list(range(1,43)))
    if len(names)!=42 or sorted(num)!=list(range(1,43)) or any(area.get(a,0)!=6 for a in "ABCDEFG"):
        return None,dict(report,status="documented_plot_set_unresolved")
    # Assess coordinate precision without exporting actual locations. A recorded
    # coordinate can be shared by plots; the explicit plot token defines units.
    by=p.groupby("plot")[["LATITUDE_n","LONGITUDE_n"]]
    counts=by.apply(lambda q:len(q.drop_duplicates()))
    report["coordinate_pairs_per_plot_histogram"]={str(k):int(v) for k,v in counts.value_counts().sort_index().items()}
    report["recorded_sample_labels_per_plot_histogram"]={str(k):int(v) for k,v in d.assign(
        recovered=d["plot"].map({k:v[0] for k,v in matches.items()})).groupby("recovered")["plot"].nunique().value_counts().sort_index().items()}
    if p.date.isna().any() or not p.valid_abundance.all() or not p.MONTH_n.isin([12,1,2]).all():
        return None,dict(report,status="date_or_abundance_gate_failed")
    season=p.YEAR_n.astype(int)-(p.MONTH_n!=12).astype(int)
    report["plots_with_both_seasons"]=int(p.assign(season=season).groupby("plot").season.nunique().eq(2).sum())
    if set(season)!={2014,2015}:
        return None,dict(report,status="season_gate_failed")
    return p,dict(report,status="documented_plot_tokens_reconciled")

def main():
    OUT.mkdir(parents=True,exist_ok=True);selftest()
    v44.OUT=OUT
    result={"status":"plot_unit_audit",
      "primary":"Study 341 explicit documented plot token recovery; if all identity gates pass, unchanged V4.4.1 matched recorded-day temporal test",
      "limits":["No inference of permanent plots from event label count or geographic clustering.",
        "Same source, traits and previous test; not an independent new temporal replication.",
        "One fixed token rule, no data-driven alternate parsing or support relaxation.",
        "Recorded date matching does not establish detection-corrected occupancy, complete survey effort or actual nest persistence."]}
    try:
        replay.read_meta()
        d,src=replay.load_study(341)
        result["source"]=src
        p,receipt=audit(d);result["unit_audit"]=receipt
        if p is not None:
            t,cats=v44.base.load_traits();t=t.set_index("species")
            result["pilot"]=replay.pilot341(p,t,cats)
            result["status"]="pilot_attempted"
        else:result["status"]="plot_identity_unresolved_no_test"
    except Exception as e:result["error"]=repr(e)
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("TEMPORAL_UNIT_RESULT",json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
