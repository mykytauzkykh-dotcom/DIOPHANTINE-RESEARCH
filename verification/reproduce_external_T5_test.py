"""Phase 5: independent reproduction of the external (ChatGPT) Theorem 5 test:
all coprime positive a, b in 1..20 and c in -40..40.  Formula-free oracle (Phase 4) vs Theorem 5 / Cor 6 / Remark 7.
Also computes the overlap with the earlier datasets.  Output: data/raw/external_T5_reproduction.json"""
import json, os, sys, time
from math import gcd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "v4"))
import oracle as O, formulas as Fm
t0 = time.time(); n = fail5 = fail6 = fail7 = 0; inst = []
for a in range(1, 21):
    for b in range(1, 21):
        if gcd(a, b) != 1: continue
        for c in range(-40, 41):
            n += 1; inst.append((a, b, c))
            d = Fm.setup(a, b, c); P = O.pareto(a, b, c)
            fail5 += P != Fm.pareto_set(d); fail6 += len(P) != Fm.count_P(d); fail7 += O.weak_pareto(a, b, c) != Fm.weak_pareto_set(d)
S = set(inst)
in_ph3_js = sum(1 for a, b, c in S if abs(a) <= 20 and abs(b) <= 20 and abs(c) <= 200)        # Phase 3 JS exhaustive domain
in_ph4_py = sum(1 for a, b, c in S if abs(a) <= 10 and abs(b) <= 10 and abs(c) <= 50)          # Phase 4 exhaustive domain
res = {"instances": n, "expected_external_count": 20655, "T5_failures": fail5, "C6_failures": fail6, "R7_failures": fail7,
       "overlap_with_phase3_js_exhaustive": in_ph3_js, "overlap_with_phase4_python_exhaustive": in_ph4_py,
       "new_unique_instances_vs_phase3": n - in_ph3_js, "seconds": round(time.time() - t0, 1)}
json.dump(res, open(os.path.join(HERE, "..", "data", "raw", "external_T5_reproduction.json"), "w"), indent=1); print(res)
