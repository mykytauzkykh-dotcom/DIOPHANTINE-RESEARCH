"""Follow-up for mutants that survived the reduced suite: re-run them on the larger exhaustive campaign
(0<|a|,|b|<=10, |c|<=50).  Output: data/raw/v4_mutation_followup.json"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_v4 as R, formulas as Fm
res = {}
for name, flag in (("M10 E(r) replaced by 1 + r/3", "tight_E"),):
    Fm.CFG.clear(); Fm.CFG[flag] = True
    T = R.campaign_exhaustive(10, 50)
    det = {k: f for k, (n, f) in T.checks.items() if f and "expected" not in k}
    res[name] = {"suite": "exhaustive 0<|a|,|b|<=10, |c|<=50", "killed": sum(det.values()) > 0, "failing_checks": sum(det.values()),
                 "by_statement": det, "examples": {k: v for k, v in T.examples.items() if k in det}}
    print(name, res[name]["failing_checks"], det)
Fm.CFG.clear()
json.dump(res, open(os.path.join(os.path.dirname(os.path.dirname(HERE)), "data", "raw", "v4_mutation_followup.json"), "w"), indent=1, default=str)
