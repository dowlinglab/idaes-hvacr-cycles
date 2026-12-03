# Two defects found in the 11/30 full run

Both are mine, both are in the harness rather than in the model, and
neither is fixed — awaiting your pseudocode.

---

# 1. R-407C's +5.5 % bias is in the REFERENCE, not in Peng-Robinson

## What was observed

Every PR/NIST point for R-407C is high against Helmholtz by the same
amount. The six worst NIST points in the entire 1786-row run are all
R-407C.

| fluid | n | min % | median % | max % | spread |
|---|---|---|---|---|---|
| R404A | 10 | −0.52 | +0.34 | +0.86 | 1.38 |
| **R407C** | 20 | **+5.33** | **+5.47** | **+5.95** | **0.63** |
| R410A | 10 | −1.71 | −0.80 | −0.23 | 1.48 |
| R507A | 10 | −1.29 | −0.45 | +0.00 | 1.29 |
| pure fluids | 242 | −4.89 | **+0.01** | +0.40 | — |

The *spread* is the tell. R-407C has the tightest spread of all four and
the largest offset. Imprecision scatters; this does not.

## It tracks glide, and only glide

Measured from CoolProp, dew minus bubble temperature:

| fluid | glide at 1 atm | glide at 10 bar | NIST bias |
|---|---|---|---|
| R507A | 0.001 K | 0.03 K | −0.45 % |
| R410A | 0.08 K | 0.11 K | −0.80 % |
| R404A | 0.75 K | 0.44 K | +0.34 % |
| **R407C** | **7.00 K** | **5.63 K** | **+5.47 %** |

Three near-azeotropic blends behave like pure fluids. The one zeotropic
blend is biased. Nothing else distinguishes them — same code path, same
pseudo-pure treatment, same PR constants source.

## The mechanism, and it is a bug in `helm_point`

`run_screen.helm_point()` builds the Helmholtz reference COP like this:

```python
Pe = CP("P", "T", Te, "Q", 1, cpn)       # DEW pressure at T_evap
Pc = CP("P", "T", Tc, "Q", 1, cpn)       # DEW pressure at T_cond
...
h3 = CP("H", "T", Tc - SC, "P", Pc, cpn) # subcooling measured from T_cond
```

For a pure fluid this is correct: bubble and dew coincide, so the
saturation temperature at `Pc` *is* `Tc`, and `Tc - SC` is genuinely
subcooled by SC.

For a glide fluid it is not. At the LTR point, T_evap −29 °C,
T_cond 24 °C:

```
evap   bubble  1.9515 bar    dew  1.4517 bar    34.4 % apart
cond   bubble 11.5845 bar    dew  9.9076 bar    16.9 % apart

the cycle condenses at           9.9076 bar  (dew at T_cond)
the bubble point AT that pressure is 291.51 K = 18.36 C
```

So at the condenser pressure the fluid starts condensing fully at
**18.36 °C, not 24 °C**. Measuring subcooling down from 24 °C is measuring
from a temperature that is not the saturation temperature at that
pressure. The state is 5.64 K further down the liquid line than intended.

**The reference mixes two different pressures for the same fluid.**

## Quantified

Same point, same everything, with subcooling measured from the bubble
temperature at the condenser pressure instead of from T_cond:

```
COP, SC measured from T_cond                 2.89530
COP, SC measured from bubble T at Pc         3.03365
difference                                  +4.778 %
```

**4.78 % of the observed 5.47 % bias**, from that one inconsistency.

## What this means

PR was not wrong about R-407C. The Helmholtz number it was being compared
against was computed inconsistently, and only for the fluid with enough
glide for the inconsistency to matter.

It does not affect any pure fluid, any near-azeotropic blend, or any of
the three regression fluids. It affects R-407C, and in principle any
future fluid with multi-kelvin glide.

**Not fixed.** The decision is yours and it is not purely mechanical:
there is a real question about what "the condenser runs at T_cond" should
mean for a zeotropic blend — bubble, dew, or mean — and the answer has to
be the same on both the PR side and the Helmholtz side.

---

# 2. "Solver failed" is the wrong label — it is an infeasible SPEC

## What was observed

```
no_cycle          106   method predicted no cycle
solver failed     156   OUR problem, not the method's
solved           1504
```

All 156 reported `infeasible`. **154 of them are in square mode, 2 in
optimize.**

## It is not conditioning

Of the 156 infeasible points, every one has a twin at the same fluid,
method, duty and condenser temperature in optimize mode.

**152 of those 152 twins solved.**

Same model, same constants, same point. The only difference is whether
superheat and subcooling are pinned.

## The spec that is infeasible

Square mode fixes both and runs at zero degrees of freedom:

```python
("square", SHw[0], SCw[1])      # SH at the bottom of its window,
                                # SC at the top
```

and `SHw[0]` is not the duty's nominal superheat — it is the **raised**
floor from `min_dry_SH`, plus `SH_MARGIN_K = 0.5`.

**149 of the 156 infeasible rows have `SH_raised = True`.**

So the specification is: *sit at the minimum superheat that keeps the
compressor discharge out of the dome, plus half a kelvin, and do not
move.* That is a knife edge. Optimize mode can step off it; square mode
cannot.

## What this means

The label is misleading in a way that matters for the paper. These are not
numerical failures and they are not the method's fault either — they are
points where the square-mode specification we asked for does not exist.
Calling them "OUR problem, not the method's" is half right: it is our
problem, but it is a specification problem, not a solver problem.

**Not fixed.** The obvious lever is `SH_MARGIN_K`, currently 0.5 K. A
larger margin would move square mode off the knife edge, but it also
changes every square-mode COP already computed, including R-134a's
regression numbers. That is your call, not mine.

---

## Sources

| claim | verified by |
|---|---|
| glide figures | CoolProp, dew minus bubble at 1 atm and 10 bar |
| per-blend bias | `data/pr_screen32.csv`, optimize mode, clean rows only |
| bubble/dew pressures at the LTR point | CoolProp, direct query |
| the 4.78 % figure | recomputing `helm_point` both ways on the same point |
| square vs optimize | twin lookup on (fluid, method, duty, T_cond) |
| `SH_raised` counts | the CSV column |

Nothing here is quoted from memory.
