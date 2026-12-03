"""
run_screen.py -- run the PR cycle across every screened fluid and duty point.

Author: Shilpa Narasimhan
Support: Claude AI
Date Created: 11/20/2026

What this does
    Loops the fluid table, solves every duty point in both modes, attaches
    the Helmholtz COP for the same point, and writes one row per attempt.

    Each fluid runs in its own process. Not only for speed: an IPOPT failure
    or a fault inside the cubic-root library takes down the process it runs
    in, and one bad fluid must not take the screen with it.

Basis
    Every point is attempted twice -- square (SH and SC fixed, DOF 0) and
    optimize (both free inside the window, DOF 2). A fluid is believable
    only where the solve succeeds and the checks pass.

    The duty's own SH window was set for R-32 and R-1234ze(Z). Nine heavier
    fluids are wet enough to need more, so the floor is raised per point from
    cycle.min_dry_SH with a 0.5 K margin, and SH_raised records where that
    happened.
    LIMIT: this reports what the pipeline produced, not whether it is right.
    Run validate.py first.
Outputs
    data/pr_screen32.csv
Run
    python run_screen.py              all fluids
    python run_screen.py R32 R134a    named fluids only
"""
from __future__ import annotations

import csv
import json
import logging
import os
import sys
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

logging.getLogger("idaes").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
# WRITES GO TO $DVCT_OUT WHEN IT IS SET; READS ALWAYS COME FROM data/.
# A verification run can therefore see the real inputs and cannot touch
# them. Unset, everything behaves exactly as before. (Shilpa, 12/02.)
#     DVCT_OUT=verify_out python <this file>
OUTDIR = os.environ.get("DVCT_OUT") or DATA
if OUTDIR != DATA:
    os.makedirs(OUTDIR, exist_ok=True)
OUT = os.path.join(OUTDIR, "pr_screen32.csv")
IPOPT_LOGS = os.path.join(OUTDIR if OUTDIR != DATA else HERE, "logs", "ipopt")

COLS = ["fluid", "method", "duty_group", "mode", "T_evap", "T_cond", "T_amb", "eta",
        "ok", "term", "cop", "cop_helm", "vs_helm_pct", "carnot",
        "closed_form", "diff_pct", "SH", "SC", "SH_win_lo", "SH_win_hi",
        "SC_win_lo", "SC_win_hi", "SH_floor_K", "SH_raised",
        "x4", "T1_C", "T2_C", "T3_C",
        "Pe_kPa", "Pc_kPa", "ratio", "phases_ok", "x4_ok", "second_law_ok",
        "below_carnot", "wet_discharge", "seed_was_wet", "loop_W", "checks_ok",
        "dof",
        # IPOPT cost, every call including the failures (Shilpa, 11/29).
        # One IPOPT call per point, so one row per call. See
        # cycle._solve_timed for what each column is.
        "ipopt_wall_s", "ipopt_solver_s", "ipopt_cpu_s", "ipopt_nlp_s",
        "ipopt_iters",
        # Was cp0 evaluated inside the range its source covers? Shilpa,
        # 12/02: "when we are computing the COPs, I would like to know what
        # the lowest and highest temperatures are and if these temperatures
        # are within NIST range recorded as part of our output".
        # INFORMATIONAL, NOT A GATE -- in_range False stops nothing. Blank
        # on runs that did not solve, because T_max only exists then.
        "cp0_source", "cp0_lo_K", "cp0_hi_K", "T_min_K", "T_max_K",
        "below_K", "above_K", "in_range",
        # WHERE EACH INPUT CAME FROM. Shilpa, 12/02: "We should note which
        # ones came directly from NIST, even for baseline, only cp0 is
        # non-NIST". The baseline cubic tier is NOT uniformly NIST -- 19
        # of 30 fluids take Tc and Pc from the WebBook and 11 from
        # CoolProp, while omega is derived by us for ALL of them. One
        # label per fluid cannot say that, so there are three.
        "src_crit", "src_omega", "src_cp0",
        "reason"]


# --------------------------------------------------------- cp0 range --
_CP0_WIN = None


_SRC = None


def provenance(name, mname):
    """(src_crit, src_omega, src_cp0) for one fluid on one method row.

    THREE AXES, BECAUSE THEY DISAGREE. For the baseline cubic tier Tc and
    Pc come from the NIST WebBook where a page exists and from CoolProp
    where none does; omega is never looked up, it is derived by Pitzer at
    Tr = 0.7 from the reference equation; and cp0 has its own source
    again. A single "NIST" label would be wrong on two of the three.
    For a predicted method row the constants are the prediction itself,
    so src_crit and src_omega carry the method name.
    """
    global _SRC
    if _SRC is None:
        _SRC = {}
        try:
            meth = json.load(open(os.path.join(DATA, "methods_1202.json")))
        except OSError:
            meth = {}
        for fl, rows in meth.items():
            for mn, r in rows.items():
                _SRC[(fl, mn)] = (r.get("source") or "",
                                  r.get("omega_source") or "")
    crit, om = _SRC.get((name, mname), ("", ""))
    w = cp0_window(name)
    return crit, om, (w[0] if w else "")


def cp0_window(name):
    """(source, lo, hi) for the cp0 this fluid's properties are built on.

    Read once and cached. A fluid with a NIST WebBook Shomate set is
    reported against NIST's stated range; everything else against the
    window cp0.py fitted over.
    LIMIT: this reports the range of the SOURCE, not of the coefficients
    actually stored. Five fluids now carry a cp0_source of their own --
    R-134a from DuPont, and the four blends built from components -- and
    those are reported here as whatever their own row says.
    """
    global _CP0_WIN
    if _CP0_WIN is None:
        _CP0_WIN = {}
        nist = json.load(open(os.path.join(DATA, "webbook_shomate.json")))
        for r in json.load(open(os.path.join(DATA, "fluids_1120.json"))):
            n = r["refrigerant"]
            if n in nist:
                c = nist[n]
                _CP0_WIN[n] = ("NIST", float(c["T_lo"]), float(c["T_hi"]))
            else:
                _CP0_WIN[n] = (r.get("cp0_source") or "CoolProp fit",
                               float(r["fit_lo_K"]), float(r["fit_hi_K"]))
    return _CP0_WIN.get(name)


def tag_cp0_range(r):
    """Fill the cp0-range and provenance columns on one row, in place."""
    sc, so, sp = provenance(r.get("fluid"), r.get("method"))
    r["src_crit"], r["src_omega"], r["src_cp0"] = sc, so, sp
    w = cp0_window(r.get("fluid"))
    if w is None:
        return r
    src, lo, hi = w
    r["cp0_source"], r["cp0_lo_K"], r["cp0_hi_K"] = src, lo, hi
    tmin, tmax = r.get("T_min_K"), r.get("T_max_K")
    if tmin is None or tmax is None:
        return r                      # run did not solve; leave blank
    below = max(0.0, lo - float(tmin))
    above = max(0.0, float(tmax) - hi)
    r["below_K"] = round(below, 3)
    r["above_K"] = round(above, 3)
    r["in_range"] = bool(below == 0.0 and above == 0.0)
    return r


SH_MARGIN_K = 0.5          # above the computed floor, so the optimiser is
                           # not sitting exactly on the dome


def helm_point(cpn, T_evap_C, T_cond_C, SH, SC, eta):
    """Helmholtz COP at exactly the SH and SC the PR solve ended on."""
    from CoolProp.CoolProp import PropsSI as CP
    Te, Tc = T_evap_C + 273.15, T_cond_C + 273.15
    try:
        Pe = CP("P", "T", Te, "Q", 1, cpn)
        Pc = CP("P", "T", Tc, "Q", 1, cpn)
        h1 = CP("H", "T", Te + SH, "P", Pe, cpn)
        s1 = CP("S", "T", Te + SH, "P", Pe, cpn)
        h2 = h1 + (CP("H", "P", Pc, "S", s1, cpn) - h1) / eta
        # SC = 0 sits on the saturation line, where a (T, P) lookup is
        # ambiguous and CoolProp raises; use quality there.
        h3 = (CP("H", "T", Tc, "Q", 0, cpn) if SC < 1e-9
              else CP("H", "T", Tc - SC, "P", Pc, cpn))
        w, q = h2 - h1, h1 - h3
        return q / w if w > 0 and q > 0 else None
    except Exception:
        return None


def one_fluid(job):
    """All points, both modes, for one fluid AND method AND DUTY.

    All three are part of the job because all three are things the project
    varies. `job` is a plain tuple of names because ProcessPoolExecutor has
    to pickle it.

    THE DUTY IS NOT THE FLUID'S OWN duty_group. A fluid carries one
    duty_group in the table, but the criteria matrix says 23 of these
    fluids qualify for more than one application, and running only the
    assigned one covered 3 duties out of 8 -- DAC and ICAC, the two largest,
    got no cycles at all. The duty is substituted here so that every
    qualifying fluid x duty combination is run. Caught by Shilpa, 11/29.
    """
    import dataclasses
    import fluids as F
    import cycle as C
    import methods as M

    name, mname, duty = job
    f = F.load()[name]
    if duty != f.duty_group:
        f = dataclasses.replace(f, duty_group=duty)
    crit = shomate = None
    if mname != "fluid_table":
        p = M.load().get(name, {}).get(mname)
        if p is None:
            return [], ["%s/%s: no such method row" % (name, mname)]
        crit, shomate = (p.Tc_K, p.Pc_Pa, p.omega), p.shomate()
    rows, notes = [], []
    if not f.usable:
        why = ("no Shomate (fit %.4f %% > 0.05 %% gate)" % f.fit_max_err_pct
               if not f.has_shomate else "no Antoine (Tc below duty)")
        return [], ["%s SKIPPED: %s" % (name, why)]

    pts, dropped = f.points()
    for _, reason in dropped:
        notes.append("%s dropped point: %s" % (name, reason))

    probe = C.PRProbe(f, shomate=shomate, crit=crit)

    # One IPOPT log per job, every solve appended with a header naming the
    # point. 179 files instead of 1800, and still one solve per section.
    os.makedirs(IPOPT_LOGS, exist_ok=True)
    log_path = os.path.join(IPOPT_LOGS, "%s__%s__%s.log" % (name, mname, duty))
    if os.path.exists(log_path):
        os.remove(log_path)          # this job is being re-run
    for Te, Tc, amb in pts:
        SHw = f.duty["SH_win"]
        SCw = f.sc_window(Tc)

        floor, raised = SHw[0], False
        try:
            need = C.min_dry_SH(probe, Te, Tc)
            if need + SH_MARGIN_K > SHw[0]:
                floor, raised = need + SH_MARGIN_K, True
                SHw = (floor, max(SHw[1], floor + (SHw[1] - SHw[0])))
        except Exception as e:
            # EMIT, DO NOT DROP. A point with no dry suction state is the
            # method predicting the fluid out of the application, and that
            # is a RESULT, not a thing to skip. Dropping it left the
            # summary reading "no_cycle 0" when it should have read 4, and
            # the note did not name the method, so the count could not be
            # rebuilt from the log afterwards. (Shilpa, 11/30.)
            notes.append("%s/%s T_cond %.1f: no dry superheat exists (%s)"
                         % (name, mname, Tc, str(e)[:90]))
            for mode in ("square", "optimize"):
                r = dict(fluid=name, method=mname, duty_group=duty,
                         mode=mode, T_evap=Te, T_cond=Tc, T_amb=amb,
                         eta=f.duty["eta"], ok=False, term="no_cycle",
                         SH_floor_K=floor, SH_raised=raised,
                         SH_win_lo=SHw[0], SH_win_hi=SHw[1],
                         SC_win_lo=SCw[0], SC_win_hi=SCw[1],
                         reason=str(e)[:200], **C._no_timing())
                rows.append({c: tag_cp0_range(r).get(c) for c in COLS})
            continue

        for mode, SH, SC in (("square", SHw[0], SCw[1]),
                             ("optimize", None, None)):
            try:
                r = C.solve_point(f, Te, Tc, mode=mode, eta=f.duty["eta"],
                                  SH=SH, SC=SC, SH_win=SHw, SC_win=SCw,
                                  probe=probe, shomate=shomate, crit=crit,
                                  log_path=log_path)
            except Exception as e:
                r = dict(fluid=name, duty_group=f.duty_group, mode=mode,
                         T_evap=Te, T_cond=Tc, ok=False, term="exception",
                         reason=("%s: %s" % (type(e).__name__, e))[:200])
            r["method"] = mname
            r["T_amb"] = amb
            r["SH_floor_K"] = floor
            r["SH_raised"] = raised
            if r.get("ok"):
                hc = helm_point(f.coolprop_name, Te, Tc, r["SH"], r["SC"],
                                f.duty["eta"])
                r["cop_helm"] = hc
                r["vs_helm_pct"] = (100 * (r["cop"] - hc) / hc) if hc else None
            rows.append({c: tag_cp0_range(r).get(c) for c in COLS})
    return rows, notes


def stale_header():
    """True when the file on disk was written by an older column set.

    THIS GUARD EXISTS BECAUSE THE BUG ALREADY HAPPENED. The 11/29 table
    predates the `method` column. Resuming on to it read no job keys, so
    nothing was skipped, and then appended NEW-schema rows underneath an
    OLD-schema header -- one file, two layouts, and every reader downstream
    silently wrong. The file is moved aside instead, never appended to.
    """
    if not os.path.exists(OUT):
        return False
    with open(OUT) as fh:
        head = fh.readline().strip().split(",")
    return head != COLS


def summarise(rows):
    """Three counts, kept apart on purpose.

        no_cycle      the method predicted the fluid out of the
                      application. PHYSICS, and a result.
        solver_*      the cycle exists and IPOPT did not find it. OURS.
        solved        a point that converged.

    Mixing the first two would charge a method for our solver's failures,
    which would be a fabricated result in the method's disfavour.
    """
    import collections
    term = collections.Counter(r.get("term") for r in rows)
    no_cycle = term.get("no_cycle", 0)
    build_err = term.get("build_error", 0)
    solved = sum(1 for r in rows if r.get("ok"))
    clean = sum(1 for r in rows if r.get("ok") and r.get("checks_ok"))
    solver = len(rows) - no_cycle - build_err - solved

    print("\n%-28s %6d" % ("points", len(rows)))
    print("%-28s %6d   method predicted no cycle" % ("  no_cycle", no_cycle))
    print("%-28s %6d   OUR problem, not the method's" % ("  solver failed", solver))
    print("%-28s %6d" % ("  build_error", build_err))
    print("%-28s %6d" % ("  solved", solved))
    print("%-28s %6d" % ("  solved AND checks clean", clean))
    if solver:
        print("\n  solver failures by termination:")
        for t, n in term.most_common():
            if t in ("no_cycle", "build_error", "optimal"):
                continue
            print("    %-26s %4d" % (t, n))
        print("  IPOPT logs for these are under logs/ipopt/")


def done_jobs():
    """(fluid, method, duty) triples already in the output.

    A restart skips them. The first 11/29 run was killed partway and lost
    EVERYTHING, because the whole table was written in one call at the end.
    Rows are appended and flushed as each job finishes, so a kill now costs
    at most the job in flight.
    """
    if not os.path.exists(OUT) or stale_header():
        return set()
    try:
        with open(OUT) as fh:
            return {(r["fluid"], r["method"], r["duty_group"])
                    for r in csv.DictReader(fh)}
    except (OSError, KeyError):
        return set()


def jobs(only=None):
    """Every (fluid, method, duty) to run. The screen is this product.

    THE METHOD LOOP IS THE POINT OF THE PROJECT. Running a fluid on its own
    table constants measures GAP 1 only -- what a cubic costs when handed
    the right numbers. GAP 2, what PREDICTING those numbers costs, is the
    method rows, and it is the result this work exists to produce.

    THE DUTY LOOP IS THE SCREEN. criteria.evaluate decides which
    applications a fluid is a candidate for, and that matrix is the whole
    reason the six screening criteria were implemented. A fluid that
    qualifies for no duty is not run -- "no duty" is not "the default
    duty", the same rule as the Stage 2 orphan window.
    """
    import criteria
    import fluids as F
    import methods as M
    fl, me = F.load(), M.load()
    out = []
    for n, f in fl.items():
        if only and n not in only:
            continue
        for d in F.DUTY:
            # HELMHOLTZ DECIDES, ALWAYS. criteria.evaluate defaults to the
            # reference equation, and it must stay that way: whether a
            # fluid really suits an application is ground truth, not
            # something a method gets a vote on. Every method then runs the
            # SAME cycles, so the COP differences are attributable to the
            # eight predicted numbers and nothing else.
            # Screening on a method's own numbers is a separate question --
            # would it have picked the same fluids -- and it is REPORTED by
            # screen_tiers.py, never used to gate a run. (Shilpa, 11/29.)
            if not criteria.evaluate(f, d)["candidate"]:
                continue
            for mname in sorted(me.get(n, {})):
                out.append((n, mname, d))
    return out


def main(only=None, resume=True):
    todo = jobs(only)
    if stale_header():
        import shutil
        bak = OUT + ".old_schema"
        shutil.move(OUT, bak)
        print("existing table has an older column set; moved to %s"
              % os.path.basename(bak), flush=True)
    have = done_jobs() if resume else set()
    fresh = not os.path.exists(OUT) or not resume
    if have:
        print("resuming: %d jobs already done, skipping them" % len(have),
              flush=True)
        todo = [j for j in todo if j not in have]
    if not todo:
        print("nothing left to run")
        return 0
    print("%d jobs to run" % len(todo), flush=True)

    all_rows, all_notes = [], []
    nproc = min(8, (os.cpu_count() or 4))
    fh = open(OUT, "w" if fresh else "a", newline="")
    w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
    if fresh:
        w.writeheader()
        fh.flush()
    try:
        with ProcessPoolExecutor(max_workers=nproc) as ex:
            futs = {ex.submit(one_fluid, j): j for j in todo}
            for fut in as_completed(futs):
                n = "%s / %s / %s" % futs[fut]
                try:
                    rows, notes = fut.result()
                except Exception:
                    rows, notes = [], ["%s CRASHED:\n%s"
                                       % (n, traceback.format_exc())]
                all_rows += rows
                all_notes += notes
                # Write and flush per fluid, not once at the end.
                w.writerows(rows)
                fh.flush()
                os.fsync(fh.fileno())
                ok = sum(1 for r in rows if r["ok"] and r["checks_ok"])
                print("%-44s %3d/%-3d points clean" % (n, ok, len(rows)),
                      flush=True)
    finally:
        fh.close()

    summarise(all_rows)
    print("written to %s" % OUT)
    if all_notes:
        print("\nnotes:")
        for n in all_notes:
            print("  " + n)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
