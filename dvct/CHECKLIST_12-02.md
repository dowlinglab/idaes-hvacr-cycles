# Per-fluid data verification checklist

Work top to bottom. Each item says what to check, the command, and what a
pass looks like. Stop anywhere — the parts are independent.

**Before you start, read Part D.** The screen has already run to
completion, so there may be nothing to kick off tonight unless something
changes first.

---

# Part A — where each fluid's numbers come from

Every fluid carries two kinds of number: **measured** constants that
identify the fluid, and **fitted** ones that are ours.

## A1. The reference equation — one per fluid

Every tier is scored against this, so if it is wrong everything downstream
is wrong.

```
python -c "
import json
t=json.load(open('data/fluids_1120.json'))
for r in sorted(t, key=lambda x: x['refrigerant']):
    print('%-11s %-14s %s' % (r['refrigerant'], r['coolprop_name'], r['eos_reference'][:60]))
"
```

**Pass:** 32 rows, each naming a published equation of state with an
author and year. Four are pseudo-pure blends — R404A, R407C, R410A, R507A.

**Check:** does any fluid name an equation you do not recognise, or a
`coolprop_name` that is not the fluid you meant?

## A2. Critical constants — NIST tier

21 fluids come from the NIST WebBook, the rest from CoolProp.

```
python -c "
import json
w=json.load(open('data/webbook_constants.json'))
print([k for k in w if not k.startswith('_')])
print(w['_discrepancies'])
"
```

**Pass:** 21 named fluids plus a recorded discrepancy note.

**Known issue, already flagged:** R13 and R114 differ from CoolProp by
2.4–2.8 % in Pc because the two sources use different equations of state.
These are also the two fluids where derived and looked-up ω disagree most.

**Check:** are you happy taking WebBook over CoolProp for those two, or
should both be CoolProp for consistency?

## A3. Critical constants — SPGP tier

Used exactly as delivered. Verified on 11/29: 56 values across 7 fluids,
zero mismatches against the delivery spreadsheet.

```
python -c "
import methods as M
m=M.load()
print('fluids with an SPGP_recon row:', sum(1 for f in m if 'SPGP_recon' in m[f]))
for f in sorted(m)[:5]:
    p=m[f].get('SPGP_recon')
    if p: print('%-11s Tc %8.2f  Pc %10.0f  om %7.4f' % (f,p.Tc_K,p.Pc_Pa,p.omega))
"
```

**Check:** spot-check two or three fluids against
`data/deliveries/refrigerant_predictions.xlsx` yourself. The only
transformation applied is the t = T/1000 Shomate rescaling, which is a unit
change.

## A4. Shomate coefficients — ours, not a citation

A–E for the NIST tier are **fitted by us** to the fluid's own reference
Cp⁰. No published Shomate was usable — the WebBook has one for nine of
these fluids and every one is Chase (1998), valid from 298 K up, which is
above most of the evaporator range.

```
python -c "
import csv
r=list(csv.DictReader(open('data/cp0_checks.csv')))
bad=[x for x in r if x['passes']!='True']
print('%d fluids, %d fail the 0.05 %% gate' % (len(r), len(bad)))
for x in sorted(r, key=lambda y: -float(y['c2_max_err_pct']))[:5]:
    print('  %-11s max %7.4f %%  h-int %7.4f %%  s-int %7.4f %%' % (
        x['fluid'], float(x['c2_max_err_pct']), float(x['c6_h_int_err_pct']), float(x['c7_s_int_err_pct'])))
"
```

**Pass:** 32 of 32, nothing failing.

**The two that matter are the integrals**, checks 6 and 7, not the Cp fit
itself — the cycle uses the enthalpy and entropy integrals, never Cp
directly.

## A5. Antoine — initialisation only

Never evaluated during a solve. Every block constraint is deactivated and
the pressures come from PR's own fugacity equality. A 0.5 % fit is enough.

```
python -c "
import json
t=json.load(open('data/fluids_1120.json'))
w=[r for r in t if (r.get('antoine_err_pct') or 0) > 1.0]
print('fluids with Antoine error above 1 %%:', [(r['refrigerant'], round(r['antoine_err_pct'],3)) for r in w])
"
```

**Check:** if any fluid has a large error here, confirm it does not matter
— it should not, but confirm rather than assume.

---

# Part B — how the numbers reach the model

Four files, in order. A number that changes in the first must flow through
all four.

```
data/fluids_1120.json     the fluid: reference EoS, MW, Tc, Pc, omega,
                          our Shomate, Antoine, validity range
        |
        v
fluids.py                 loads it into Fluid objects, and holds DUTY,
                          the eight applications with their citations
        |
        v
methods.py                the method rows -- per fluid, per method:
                          Tc, Pc, omega, Shomate A-E. THE ONLY EIGHT
                          NUMBERS THAT DIFFER BETWEEN METHODS.
        |
        v
props.make_config()       builds ONE IDAES property block, substituting
                          the method's crit= and shomate= over the table's
```

**B1. Confirm only eight numbers change between methods.**

```
python -c "
import methods as M, inspect, props
src=inspect.getsource(props.make_config)
print('make_config accepts overrides for:', [w for w in ('shomate','crit') if w in src])
p=M.load()['R32']
a,b=p['NIST'],p['SPGP_recon']
print('NIST vs SPGP_recon, R32:')
print('  Tc  %10.3f  vs %10.3f' % (a.Tc_K,b.Tc_K))
print('  Pc  %10.0f  vs %10.0f' % (a.Pc_Pa,b.Pc_Pa))
print('  om  %10.4f  vs %10.4f' % (a.omega,b.omega))
print('  A-E %s' % str([round(x,3) for x in a.shomate()]))
print('      %s' % str([round(x,3) for x in b.shomate()]))
"
```

**Pass:** Tc, Pc, ω and A–E differ; everything else in the block is
identical. That is what makes a COP difference attributable.

**B2. Confirm which duties each fluid runs.**

```
python criteria.py
```

**Pass:** 66 candidate fluid × duty pairs out of 256. Helmholtz decides
this and nothing else does — a method does not get a vote on whether a
fluid suits an application.

**B3. Confirm the method and duty loops are both live.**

```
python -c "
import run_screen as R, collections
j=R.jobs()
print('jobs:', len(j))
print('duties:', dict(collections.Counter(x[2] for x in j)))
print('fluid x duty pairs:', len({(x[0],x[2]) for x in j}))
"
```

**Pass:** 179 jobs, 66 pairs, all 8 duties present.

---

# Part C — per-fluid confidence in the results already computed

```
python -c "
import csv, collections, statistics as st
BLEND={'R404A','R407C','R410A','R507A'}
r=list(csv.DictReader(open('data/pr_screen32.csv')))
by=collections.defaultdict(lambda: collections.defaultdict(list))
for x in r:
    by[x['fluid']][x['term']].append(x)
print('%-11s %5s %6s %8s %8s %9s %9s' % ('fluid','rows','clean','no_cyc','infeas','NIST med%','SPGP med%'))
for f in sorted(by):
    rows=[y for v in by[f].values() for y in v]
    clean=sum(1 for x in rows if x['ok']=='True' and x['checks_ok']=='True')
    def med(m):
        v=[abs(float(x['vs_helm_pct'])) for x in rows
           if x['method']==m and x['mode']=='optimize' and x['ok']=='True' and x['vs_helm_pct']]
        return st.median(v) if v else float('nan')
    print('%-11s %5d %6d %8d %8d %9.3f %9.3f %s' % (f, len(rows), clean,
        len(by[f].get('no_cycle',[])), len(by[f].get('infeasible',[])),
        med('NIST'), med('SPGP_recon'), 'BLEND' if f in BLEND else ''))
"
```

**What to look for, in order of how much it should worry you:**

1. **NIST median above about 2 %.** The cubic given correct constants
   should be well under 1 % for a pure fluid. Anything higher is either a
   blend or a problem.
2. **A fluid with many `infeasible` rows.** Those are square-mode
   specifications that do not exist, not solver trouble — see Part D2.
3. **A fluid with few clean rows.** Check whether it qualified for few
   duties, which is legitimate, or whether it failed.
4. **The four blends.** Expect roughly twice the error of a pure fluid, and
   R-407C to be visibly worse than the other three — that is defect 1.

---

# Part D — before kicking anything off

## D1. The screen has already finished

```
python -c "
import csv
r=list(csv.DictReader(open('data/pr_screen32.csv')))
print(len(r),'rows |',len({(x['fluid'],x['method'],x['duty_group']) for x in r}),'of 179 jobs')
"
```

**1786 rows, 179 of 179 jobs.** Re-running changes nothing unless an input
changes first. `run_screen.py` will say "nothing left to run".

**So there is nothing to kick off tonight unless one of the two defects is
fixed first.** If you want fresh data for tomorrow, decide D2 and D3 now;
if you do not, the data you need is already on disk.

## D2. Defect — the `infeasible` label

154 of the 156 are square mode. Every one has an optimize twin at the same
fluid, method, duty and temperature, and **152 of those solved**. The
specification is "sit at the minimum superheat that keeps the discharge
dry, plus 0.5 K, and do not move" — a knife edge.

Lever: `SH_MARGIN_K`, currently 0.5 K.

**Cost of changing it:** every square-mode COP already computed moves,
including R-134a's regression targets in `validate.py`. A full re-run,
about six hours.

## D3. Defect — R-407C, and any future glide fluid

`helm_point` takes the condenser pressure as the dew pressure at T_cond,
then measures subcooling down from T_cond. At that pressure the bubble
point is 5.64 K lower, so for a glide fluid it measures from a temperature
that is not the saturation temperature there.

Recomputing one point consistently moves the Helmholtz COP by **+4.78 %**,
against an observed bias of 5.47 %.

**This needs a decision, not a fix:** what should "the condenser runs at
T_cond" mean for a zeotropic blend — bubble, dew, or mean? Whatever you
choose has to be applied on the PR side too, or the comparison breaks the
other way.

**Affects:** R-407C certainly. R-404A has 0.75 K glide, so marginally.
R-410A and R-507A are azeotropic and unaffected. No pure fluid is
affected, and none of the three regression fluids.

## D4. If you decide to re-run

```
rm data/pr_screen32.csv        # inputs changed, old rows are invalid
bash run_all.sh
```

**The deletion is not optional.** Resume keys on (fluid, method, duty). If
an input changes but those keys do not, the old rows are silently kept —
this already cost one run when the ULT sweep moved.

---

## Summary of decisions needed

| # | decision | blocks |
|---|---|---|
| 1 | WebBook or CoolProp for R13 and R114 constants | A2 |
| 2 | `SH_MARGIN_K` — raise it, or relabel the counts? | D2, a re-run |
| 3 | What T_cond means for a zeotropic blend | D3, blend results |
| 4 | Re-run tonight, or use the data on disk? | tomorrow |
