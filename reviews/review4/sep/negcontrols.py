"""Item 7: negative controls for check_dcert.check."""
import copy
import json
from fractions import Fraction as F

from common import load
from check_dcert import check, bil

SCR = "/tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/sep/"

dc0 = load("dcert14.json")
G = [[F(x) for x in r] for r in dc0["gram"]]
vs = json.load(open(SCR + "enum_a.json"))["vectors"]


def run(name, dc, expect_ok):
    ok, rep = check(dc, vs, G, verbose=False)
    res = "as expected" if ok == expect_ok else "UNEXPECTED"
    print("%-70s -> accepted=%s (%s); errors: %s" % (name, ok, res, rep["errors"][:3]))
    return ok == expect_ok


allgood = True
allgood &= run("baseline (unmodified dcert14.json)", dc0, True)

# (a) perturb one mu in a multi-h entry
multi = [i for i, e in enumerate(dc0["certs"]) if len(e["mu"]) >= 2]
i = multi[0]
for fac in (F(0), F(50), F(1, 50)):
    dc = copy.deepcopy(dc0)
    dc["certs"][i]["mu"][0][1] = str(F(dc["certs"][i]["mu"][0][1]) * fac)
    # find if this breaks the inequality; report either way
    ok, rep = check(dc, vs, G, verbose=False)
    print("(a) entry %d (%d h's): mu_1 *= %s -> accepted=%s; errors: %s" % (i, len(dc0["certs"][i]["mu"]), fac, ok, rep["errors"][:2]))
# systematic: for each multi-h entry, mu_1 *= 50 must be rejected?  count how many are rejected
rej = 0
for i in multi:
    dc = copy.deepcopy(dc0)
    dc["certs"][i]["mu"][0][1] = str(F(dc["certs"][i]["mu"][0][1]) * 50)
    ok, rep = check(dc, vs, G, verbose=False)
    rej += (not ok)
print("(a) mu_1 *= 50 on each of the %d multi-h entries separately: rejected %d" % (len(multi), rej))
dc = copy.deepcopy(dc0)
dc["certs"][0]["mu"][0][1] = "-1"
allgood &= run("(a') entry 0: mu -> -1 (negative mu)", dc, False)
# single-h entry: replace h by -h (makes t < 0)
dc = copy.deepcopy(dc0)
dc["certs"][0]["mu"][0][0] = [-x for x in dc["certs"][0]["mu"][0][0]]
allgood &= run("(a'') entry 0: h -> -h (t < 0)", dc, False)
# (a) the specific requested control: pick the first multi-h entry where mu_1*=50 breaks it
for i in multi:
    dc = copy.deepcopy(dc0)
    dc["certs"][i]["mu"][0][1] = str(F(dc["certs"][i]["mu"][0][1]) * 50)
    ok, _ = check(dc, vs, G, verbose=False)
    if not ok:
        allgood &= run("(a) entry %d: mu_1 *= 50" % i, dc, False)
        break

# (b) delete one entry
for j in (0, 409, len(dc0["certs"]) - 1):
    dc = copy.deepcopy(dc0)
    del dc["certs"][j]
    allgood &= run("(b) delete entry %d" % j, dc, False)

# (c) Lw raised above the certified minimum
_, rep = check(dc0, vs, G, verbose=False)
mn = rep["min_ratio"]
dc = copy.deepcopy(dc0)
dc["Lw"] = str(mn)
ok, rep2 = check(dc, vs, G, verbose=False)
print("(c0) Lw := exact min ratio (%.12f): accepted=%s; errors: %s" % (float(mn), ok, rep2["errors"][:3]))
dc = copy.deepcopy(dc0)
dc["Lw"] = str(mn + F(1, 10 ** 15))
ok, rep2 = check(dc, vs, G, verbose=False)
ent = [e for e in rep2["errors"] if e.startswith("entry")]
print("(c) Lw := min + 1e-15: accepted=%s; entry errors: %s ; other errors: %s" % (
    ok, ent, [e for e in rep2["errors"] if not e.startswith("entry")]))
allgood &= (not ok) and any(e.startswith("entry 409:") for e in ent)
print("    entries failing per-entry test at Lw = min + 1e-15:", [e.split(":")[0] for e in ent])
dc = copy.deepcopy(dc0)
dc["Lw"] = "79/5"
ok, rep2 = check(dc, vs, G, verbose=False)
ent = [e for e in rep2["errors"] if e.startswith("entry")]
print("(c') Lw := 79/5 = 15.8: accepted=%s; #entry errors %d; other errors %s" % (ok, len(ent), [e for e in rep2["errors"] if not e.startswith("entry")]))
allgood &= ok is False

# extras: v not in Gamma14, duplicate, zero
dc = copy.deepcopy(dc0)
dc["certs"].append({"v": [1] + [0] * 13, "mu": dc0["certs"][0]["mu"]})
allgood &= run("(d) extra entry with v not in Gamma14", dc, False)
dc = copy.deepcopy(dc0)
e = copy.deepcopy(dc0["certs"][5])
dc["certs"].append(e)
allgood &= run("(e) duplicate entry (exact copy of entry 5)", dc, False)
dc = copy.deepcopy(dc0)
dc["U"] = "77/5"
allgood &= run("(f) U := Lw", dc, False)
print("NEGATIVE CONTROLS ALL BEHAVED AS EXPECTED:", allgood)
