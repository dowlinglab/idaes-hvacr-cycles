# Review pack — 11/30

Pseudocode for every algorithm written on 11/29, with the equation and the
reference beside it, and the file and function it lives in.

How to use this: read one section, look up its reference, then open the
function named at the top of that section and check the code says the same
thing. Each section ends with **CHECK THIS** — the specific thing I would
most like a second pair of eyes on.

Sections are independent. Stop anywhere.

---

## Map

| # | stage | file | what it decides |
|---|---|---|---|
| 1 | 1 | `methods.py` | which numbers each method supplies |
| 2 | 2 | `cp0.py` | the Shomate fit and its seven checks |
| 3 | 3 | `pr_standalone.py` | saturation pressure, h, s — no IDAES |
| 4 | 3 | `pr_standalone.py` | the reference-state chain |
| 5 | 3b | `checks_pr.py` | invariants and the Gibbs residual |
| 6 | 4 | `pr_error.py` | AAD against Helmholtz |
| 7 | 4b | `idaes_check.py` | IDAES PR vs standalone PR |
| 8 | 5 | `props.py`, `cycle.py` | the EO cycle |
| 9 | 5 | `run_screen.py` | the screen: fluid × duty × method |
| 10 | 6 | `plots.py` | figures, spreadsheet only |

The three tiers every stage reports against:

```
CoolProp Helmholtz        reference, each fluid's own published EoS
      |  GAP 1   cost of using a cubic AT ALL
PR / NIST constants       best case, cubic given the right numbers
      |  GAP 2   cost of PREDICTING those numbers
PR / SPGP constants       the method under test
```

---

## 1. `methods.py` — the parameter table

**Function:** `load()`, `_omega_for()`

Each method supplies Tc, Pc, ω and Shomate A–E. Nothing else differs.

```
for each delivery file:
    for each fluid sheet:
        Tc, Pc  <- read directly
        A..E    <- read a,b,c,d,e then rescale to t = T/1000:
                   A = a
                   B = b * 1e3
                   C = c * 1e6
                   D = d * 1e9
                   E = e * 1e-6
        if the delivery supplies omega:
            omega <- use it, unchanged
        else:
            omega <- Pitzer, from the delivery's OWN psat and Pc
```

**Shomate rescaling.** Raw polynomial is in T [K]:

    cp = a + b·T + c·T² + d·T³ + e/T²

Shomate is in t = T/1000, so b·T = (b·10³)·t, c·T² = (c·10⁶)·t², and
e/T² = (e·10⁻⁶)/t².

**Pitzer acentric factor** — Poling et al. (2001), Eq. (2-3):

    ω = −1 − log₁₀( P_sat(Tr = 0.7) / Pc )

**CHECK THIS.** The rule is *use the delivery's ω when it supplies one*.
I originally derived ω instead, using CoolProp's **real** Psat at SPGP's
**predicted** Tc — mixing two different fluids. R-32 came out 0.463 against
a committed 0.145. The fix matters because ω turned out to dominate: for
R-1234ze(Z), ω 0.288 vs 0.274 swings the pressure error 3.11 % → 0.21 %.

---

## 2. `cp0.py` — Shomate fit and the seven checks

**Function:** `fit()`, `check()`, `duty_window()`

    cp⁰(T) = A + B·t + C·t² + D·t³ + E/t²,     t = T/1000

```
fit(fluid, T_lo, T_hi):
    T    <- 240 points on [T_lo, T_hi]
    y    <- CoolProp Cp0molar at each T
    M    <- columns [1, t, t², t³, 1/t²]
    A..E <- least squares solve M·x = y
```

The window is the **duty span**, not a fixed fraction of Tc:

```
duty_window(fluid):
    lo <- lowest evaporator temperature over qualifying duties, minus 10 K
    hi <- hottest condenser, plus 90 K discharge headroom
    clip to the fluid's own validity range
    if NO duty qualifies:
        fall back to the fluid's OWN 0.55-1.25 Tc window
```

### The seven checks

| # | check | threshold |
|---|---|---|
| 1 | round-trip Shomate vs source polynomial | < 1e-10 |
| 2 | fit vs reference cp⁰ | max < 0.05 % |
| 3 | cp⁰ > 4R = 33.258 J/mol/K | all T |
| 4 | low-T limit cp⁰/R → 4 | structural |
| 5 | dcp⁰/dT > 0 | monotone |
| 6 | **enthalpy integral**, analytic vs numerical | ≤ 0.05 % |
| 7 | **entropy integral**, analytic vs numerical | ≤ 0.05 % |

Checks 6 and 7 are the ones that matter — the cycle never uses cp⁰
directly, it uses the integrals:

    ∫cp dT   = 1000·(A·t + B·t²/2 + C·t³/3 + D·t⁴/4 − E/t)
    ∫cp/T dT = A·ln t + B·t + C·t²/2 + D·t³/3 − E/(2t²)

**4R floor.** A non-linear polyatomic molecule has 3 translational + 3
rotational half-R, plus vibrational modes that vanish at low T, giving
cp⁰ → 4R from above.

**CHECK THIS.** "No duty" is **not** "all duties". My first fallback for
the three orphan fluids (R13, R23, R116) spanned all nine duties, 170–498 K
— *wider* than the original — and the error went 0.004 % → 0.068 %. The
fallback must narrow, not widen.

---

## 3. `pr_standalone.py` — the cubic, without IDAES

**Function:** `PRMethod.saturation_pressure`, `a_param`, `dadT`, `z_roots`,
`_departure`

This is a port of the committed `compare_cp_methods_1001.py` from one
fluid to 33. Same equations, same references.

### 3a. Saturation pressure — Ambrose–Walton

Poling et al. (2001), **Section 7-4**:

    Tr = T/Tc,   τ = 1 − Tr

    f⁽⁰⁾ = (−5.97616τ + 1.29874τ^1.5 − 0.60394τ^2.5 − 1.06841τ⁵)/Tr
    f⁽¹⁾ = (−5.03365τ + 1.11505τ^1.5 − 5.41217τ^2.5 − 7.46628τ⁵)/Tr
    f⁽²⁾ = (−0.64771τ + 2.41539τ^1.5 − 4.26979τ^2.5 + 3.25259τ⁵)/Tr

    Psat = Pc · exp( f⁽⁰⁾ + ω·f⁽¹⁾ + ω²·f⁽²⁾ )

**Why this and not PR's own saturation line:** the published comparison
used Ambrose–Walton, so this does too. The cycle (section 8) uses PR's own
fugacity equality instead, because there the pressure has to come from the
same equation that supplies the enthalpies. **They are different lines.**
Section 5 measures how far apart.

### 3b. Peng–Robinson

    u = 2,  w = −1,  Ωa = 0.45724,  Ωb = 0.07780

    κ   = 0.37464 + 1.54226ω − 0.26992ω²
    α   = [1 + κ(1 − √Tr)]²
    a(T) = Ωa R²Tc² α / Pc
    b    = Ωb R Tc / Pc

    da/dT = Ωa R²Tc²/Pc · [ −κ(1 + κ(1−√Tr)) / (Tc√Tr) ]

Cubic in Z, with A = aP/(RT)², B = bP/(RT):

    Z³ − (1 + B − uB)Z² + (A − uB − (u−w)B²)Z − (AB + wB² + wB³) = 0

    liquid = smallest root above B,  vapour = largest

### 3c. Departure functions

Poling et al. (2001), **Table 6-3**. With s = √(u² − 4w) = √8:

    Δh = RT(Z−1) + (T·da/dT − a)/(b·s) · ln[ (2Z + B(u+s)) / (2Z + B(u−s)) ]

    Δs = R·ln(Z − B) + (da/dT)/(b·s) · ln[ same argument ]

Then

    h(T,P) = [ h_ideal(T) + Δh ] / MW   + h_offset
    s(T,P) = [ s_ideal(T,P) + Δs ] / MW + s_offset

    h_ideal(T)   = ∫cp dT from T₀
    s_ideal(T,P) = ∫cp/T dT from T₀ − R·ln(P/1e5)

**CHECK THIS — units.** MW is in **g/mol**, not kg/mol. J/mol ÷ g/mol =
kJ/kg, which is the unit the reference state is quoted in. I had kg/mol
first and the errors came out 40 000× too large.

**CHECK THIS — T₀.** `T_INT0` is the lower limit of the ideal-gas integral.
It is **not** the reference state. It cancels exactly against the offset.
The original used 273.15 for both and they got confused; here they have
different names.

---

## 4. `pr_standalone.py` — the reference-state chain

**Function:** `_anchor()`, `set_anchor()`, `T_nbp()`, `reference_state()`

REFPROP 10.0 lists exactly three, each fixing h and s for the **saturated
liquid** at one temperature:

| state | T | h | s |
|---|---|---|---|
| IIR | 0 °C | 200 kJ/kg | 1.0 kJ/kg·K |
| ASHRAE | −40 °C | 0 | 0 |
| NBP | normal boiling point | 0 | 0 |

```
anchor(method):
    for state in (IIR, ASHRAE, NBP):
        T0 <- state temperature, or the METHOD'S OWN boiling point for NBP
        if T0 >= Tc:            continue     # no saturated liquid exists
        P0 <- Psat(T0)
        h_off <- h_ref - h_mass(T0, P0, liquid)
        s_off <- s_ref - s_mass(T0, P0, liquid)
        if finite: return
    raise
```

R-14's Tc is 227.4 K = −45.8 °C, below **both** 0 °C and −40 °C, so it
lands on NBP. CoolProp refuses IIR and ASHRAE for R-14 and accepts NBP —
the reference implementation falling through the same chain.

Two rules:

- **One anchor per fluid**, chosen from the real fluid and then imposed on
  CoolProp and every method. Two curves on different anchors sit on
  different vertical axes and the gap between them is not an error.
- **NBP uses the method's own boiling point**, found by inverting its own
  Ambrose–Walton at 1 atm. Using the real one would import information the
  method never predicted.

**CHECK THIS.** The REFPROP page is **silent** on what to do when no state
is attainable. The *order* comes from CoolProp's behaviour, not a citation.
If the paper needs a cited source for the order, we do not have one.

**Also:** R-114 falls back to NBP for a different reason — CoolProp's R-114
equation starts exactly at 273.15 K, so IIR sits on the validity boundary.
That is a reference-implementation limit, not physics. The CSV cannot tell
the two cases apart.

---

## 5. `checks_pr.py` — invariants, and the Gibbs residual

**Function:** `invariants()`, `injection()`

```
A1  hf(T_anchor) == h_ref exactly              by construction
A2  Psat strictly increasing in T
A3  hfg > 0, sfg > 0, hfg shrinks toward Tc
A4  Z_liquid < Z_vapour, both > B
A5  departure -> 0 as P -> 0
B1  hfg within 20-700 kJ/kg      B2  sfg within 0.02-3.5 kJ/kg/K
```

All evaluated at Tr ≤ 0.95 of the **method's own** Tc.

### The Gibbs residual — a measurement, not a test

At a true saturation point the phases have equal Gibbs energy:

    g_liq = g_vap   ⟹   h_g − h_f = T·(s_g − s_f)

Our h and s come from PR; our pressure comes from Ambrose–Walton. Two
different lines, so this does **not** close, and the residual is the
distance between them.

**Result: median 0.148 %, worst 0.581 %** over 85 curves.

### Fault injection — two cases are expected to pass

| injected fault | caught? | why |
|---|---|---|
| MW in kg/mol | yes | magnitude |
| ω × 10 | yes | magnitude |
| Pc × 10 | **no** | see below |
| Shomate B sign flipped | **no** | cancels in hfg |

**CHECK THIS — the Pc proof.** Since b ∝ 1/Pc, a ∝ 1/Pc, and Ambrose–Walton
gives P = Pc·f(Tr):

    B = b·P/(RT)   = Ωb(Tc/T)·(P/Pc)
    A = a·P/(RT)²  = Ωa(Tc/T)²·α·(P/Pc)

Both depend on P/Pc only, which is a function of reduced temperature alone.
**Pc cancels.** Z does not move; a/b and (da/dT)/b carry no Pc either.
Verified to twelve decimals at Pc, 10Pc, Pc/10 — and on the full cycle,
COP identical to 3×10⁻¹⁴ %.

Shomate cancels because hf and hg share one ideal-gas term at the same T.
It is gated in `cp0.py` instead, which is the only place it *can* be.

**Both must stay uncaught.** A wrong-but-consistent parameter set is exactly
what a predicted method delivers. A check that rejected it would be throwing
out SPGP's data instead of scoring it.

---

## 6. `pr_error.py` — AAD against Helmholtz

**Function:** `errors()`, `grid()`

    AAD% = mean | 100·(X_method − X_Helmholtz) / X_Helmholtz |

over 20 points, for Psat, hf, hg, sf, sg.

```
for each fluid, each method, each range:
    T <- 20 points
    drop any point above the METHOD'S own Tc      # no saturation state
    accumulate |relative deviation| per quantity
    report the mean, AND n
```

Two ranges:

- **oper** — the fluid's own duty span, evaporator to condenser
- **full** — 0.55 to 0.95 Tc

The committed R-32 script learned this the hard way: its table started at
−130 °C where Psat is 0.0013 bar, so a 0.05 bar miss scored 4000 % on a
pressure nothing operates at.

**Result, operating range, median AAD on Psat:**

    PR / NIST      0.13 %      <- GAP 1
    PR / SPGP      45 %        <- GAP 2

**CHECK THIS.** n must be reported with every row. A method whose predicted
Tc falls inside the range loses its hot points, and a row scored on 52
points is not comparable to one scored on 60 — the dropped points are the
hot end, where it is worst.

---

## 7. `idaes_check.py` — do the two PR implementations agree?

**Function:** `compare()`

Stages 3–4 use the standalone PR. Stage 5 uses IDAES's. If they disagree,
property errors and COP errors are not comparable.

```
for each of the 20 points:
    P <- Ambrose-Walton Psat            # SAME pressure for both sides
    standalone: hf, hg, sf, sg
    IDAES:      enth_mol_phase, entr_mol_phase / MW
    compare (hg - hf) and (sg - sf)     # DIFFERENCES, not absolutes
```

Differences, because the two carry different reference states and the
offset cancels out of everything the cycle computes. Same pressure, to
isolate the implementation from the choice of saturation line.

**Result: 23 of 23 rows, worst 0.00003 %.**

Separately, the two saturation lines: median 0.299 %, worst 1.586 % —
consistent with the Gibbs residual seen from the energy side.

---

## 8. `props.py`, `cycle.py` — the equation-oriented cycle

**Function:** `make_config()`, `PRProbe.psat`, `cycle.build`, `solve_point`

### The property block

One IDAES `GenericParameterBlock` per (fluid, method). PR for both phases,
FTPx state, Shomate for the ideal-gas part, binary κ = 0 (pure fluid).

**Exactly eight numbers change between methods: Tc, Pc, ω, A–E.** Everything
else is identical, so any COP difference is attributable to those eight.

F, G, H are zeroed — per-method constants added uniformly to every h and s,
so they cancel out of every difference COP is built from.

Antoine is declared only because `GenericParameterBlock` refuses to build
without a `pressure_sat_comp`. The cycle deactivates every block
constraint, so it is never evaluated in the solve.

### Saturation pressure, in the cycle — fugacity equality

```
psat(T):
    scan P on a log grid
    find where ln φ_liquid − ln φ_vapour changes sign
    bisect 60 times
```

Not Ambrose–Walton. Here the pressure must come from the same equation
that supplies the enthalpies.

### The cycle — eight equations, ten unknowns

States: s1 suction, s2s isentropic discharge, s2 actual discharge, s3
condenser outlet.

```
h_def[k]:    h[k] = enth_mol_phase[k]        k in {s1, s2s, s2, s3}   (4)
s_def[k]:    s[k] = entr_mol_phase[k]        k in {s1, s2s}           (2)
isentropic:  s[s2s] = s[s1]                                           (1)
efficiency:  (h[s2] − h[s1])·η = h[s2s] − h[s1]                       (1)
```

10 − 8 = **DOF 2**, which is superheat and subcooling.

    Q_evap = h[s1] − h[s3]
    W      = h[s2] − h[s1]
    Q_cond = h[s2] − h[s3]
    COP    = Q_evap / W            (cooling)

**No unit models, no arcs.** The arc-based model leaked 12–43 % of
evaporator duty, because FTPx ports carry T and P but **not enthalpy**, and
for a pure fluid at saturation (T,P) does not fix the state — quality is
free. Here one `h` variable per state is shared, which makes

    (h2 − h3) = (h1 − h3) + (h2 − h1)

an algebraic identity. Measured loop closure: **5.8×10⁻¹¹ J/kg**.

**No pressure drops**, in either model. Both pressures are pinned by
constraint to saturation at the duty temperatures, so the pressure ratio is
an **output**: Psat(T_cond)/Psat(T_evap).

### Checks on every point

```
checks_ok = phases_ok
            and 0 < x4 < 1
            and second_law_ok
            and cop < carnot
            and |Q_evap + W + Q_cond| < 1e-6      <- loop_W
```

**CHECK THIS.** `loop_W` was computed and then dropped from the output
columns for a while — the one check that mattered never reached the CSV.

---

## 9. `run_screen.py` — the screen

**Function:** `jobs()`, `one_fluid()`

```
jobs:
    for each fluid:
        for each duty:
            if not criteria.evaluate(fluid, duty).candidate:  skip
            for each method:
                yield (fluid, duty, method)
```

**179 jobs, 66 fluid × duty combinations, all 8 duties.**

### The six screening criteria

Colon thesis, pp. 151–152. A fluid is a candidate for a duty when all six
hold:

| # | criterion |
|---|---|
| 1 | Tb < T_evap |
| 2 | Tc > T_cond + 20 K |
| 3 | Hvap > 0.5 · Hvap(benchmark) |
| 4 | Cp,liq < 2 · Cp,liq(benchmark) |
| 5 | Pvap(T_evap) > 1.4 bar |
| 6 | Pvap(T_cond) < 2 · Pvap(benchmark) |

`None` never counts as a pass.

```
per point:
    SH_floor <- min_dry_SH(probe, T_evap, T_cond) + 0.5 K
    SC window <- capped by the sink rise:  SC_max = rise/2
    run square mode (SH, SC fixed) and optimize mode (COP maximised)
```

**CHECK THIS — two scope bugs, both found late.**

1. The method loop was missing. Without it the screen measures GAP 1 only.
2. The duty loop was missing — each fluid ran only its single assigned
   `duty_group`. That covered 3 duties of 8; **DAC (21 fluids) and ICAC
   (13) had zero cycles.** You caught this one.

Both ran perfectly clean and produced the wrong scope.

---

## 10. `plots.py` — figures

**Reads CSV only.** CoolProp, IDAES and Pyomo are not imported. A figure
cannot disagree with the table it is showing, and redrawing is seconds.

Six figures: p-T, p-h dome, T-s dome, AAD bars, COP vs T_cond, and the
IPOPT cost split.

---

## Open questions for you

1. **R-134a has no property-level comparison in the repository.** The third
   Stage 4 gate cannot be built from committed numbers. `idaes_check.py`
   covers R-134a at the implementation level instead. Is that enough?
2. Did *"NIST values for cubic EoS"* mean our standalone PR/NIST row (what
   I built) or NIST WebBook values?
3. The reference-state *order* has no citation (section 4).
4. `dvct/_to_delete/criteria_v2.py` still needs deleting.

## For the Colon group

1. Two committed files disagree on the sign of R-134a's Shomate E.
2. R-1234ze(Z): the deliveries disagree on ω — 0.288 (10/26, `spgp_1.xlsx`)
   vs 0.274 (`refrigerant_predictions.xlsx`). The newer one is **15× better**
   on saturation pressure, 0.21 % against 3.11 %.
3. `SPGP_recon` puts Tc 20–30 K low on many fluids, truncating those domes
   and dropping points from the error averages.

## References

| | |
|---|---|
| Poling, Prausnitz & O'Connell | *The Properties of Gases and Liquids*, 5th ed., 2001. §7-4 Ambrose–Walton; Table 6-3 departures; Eq. (2-3) Pitzer ω |
| REFPROP 10.0 | Options → Reference State. IIR / ASHRAE / NBP definitions |
| Colon thesis | pp. 151–152, the six screening criteria |
| Akasaka & Lemmon (2019) | R-1234ze(Z) EoS — the one fluid with a full chain-of-custody check |
| `~/Desktop/DVCT_Papers/REFERENCES.md` | the nine sources, with page and slide numbers |
