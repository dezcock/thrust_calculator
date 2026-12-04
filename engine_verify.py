"""
Single-spool turbojet thrust model: Week 2 verification script.

Reproduces every value in Week2_Thrust_Calculation_v2.docx and runs the
automated checks. Standard library only (math). Run with:

    python3 engine_verify.py

Units: temperature K, pressure kPa, velocity m/s, area m^2,
thrust kN, mass flow kg/s, TSFC kg/(N h).
"""
import math
import copy

# ---------------- Specification (Section 3 of the report) ----------------
SPEC = dict(
    r=10.0,          # overall pressure ratio (baseline)
    Tt3=1500.0,      # turbine entry total temperature, K
    mdot=20.0,       # air mass flow, kg/s (assumed)
    eta_c=0.87,      # compressor isentropic efficiency
    eta_t=0.90,      # turbine isentropic efficiency
    eta_b=0.99,      # combustion efficiency
    eta_m=0.99,      # mechanical efficiency (assumed)
    eta_n=0.97,      # nozzle velocity coefficient (assumed)
    dp=0.04,         # combustor fractional pressure loss
    inlet_rec=0.98,  # inlet total pressure recovery
    LHV=43100.0,     # fuel lower heating value, kJ/kg
    g=1.40, R=287.0, cp=1.005,      # air
    gg=1.33, cpg=1.15,              # hot gas
)

CONDITIONS = {
    "Sea-level static":    dict(M0=0.0, T0=288.15, p0=101.325),
    "Cruise (M0.8, 11 km)": dict(M0=0.8, T0=216.65, p0=22.63),
}


def cycle(r, M0, T0, p0, s=SPEC):
    """Return a dict of every intermediate and final quantity."""
    g, R, cp, gg, cpg = s["g"], s["R"], s["cp"], s["gg"], s["cpg"]

    # Step 1: freestream
    a0 = math.sqrt(g * R * T0)
    V0 = M0 * a0

    # Step 2: inlet total conditions and inlet loss
    Tt0 = T0 * (1 + (g - 1) / 2 * M0 ** 2)
    pt0 = p0 * (1 + (g - 1) / 2 * M0 ** 2) ** (g / (g - 1))
    pt2 = s["inlet_rec"] * pt0

    # Step 3: compressor exit temperature
    Tt2 = Tt0 + Tt0 * (r ** ((g - 1) / g) - 1) / s["eta_c"]

    # Step 4: compressor work (kJ/kg)
    Wc = cp * (Tt2 - Tt0)

    # Step 5: fuel-air ratio
    f = cpg * (s["Tt3"] - Tt2) / (s["eta_b"] * s["LHV"])

    # Step 6: turbine exit temperature from work balance
    Tt4 = s["Tt3"] - Wc / (s["eta_m"] * (1 + f) * cpg)

    # Step 7: combustor exit and turbine exit pressures
    pt3 = pt2 * r * (1 - s["dp"])
    pt4 = pt3 * (1 - (s["Tt3"] - Tt4) / (s["eta_t"] * s["Tt3"])) ** (gg / (gg - 1))

    # Step 8: choked nozzle (critical pressure test)
    Rg = cpg * 1000 * (gg - 1) / gg               # J/(kg K)
    crit = (2 / (gg + 1)) ** (gg / (gg - 1))      # 0.5404 for gamma_g = 1.33
    choked = p0 < pt4 * crit
    if choked:
        Te = Tt4 * 2 / (gg + 1)
        Ve = math.sqrt(s["eta_n"]) * math.sqrt(gg * Rg * Te)
        pe = pt4 * crit
        # exit area from choked mass flow of hot gas (pt4 in Pa)
        mgas = (1 + f) * s["mdot"]
        Ae = mgas * math.sqrt(Tt4) / (
            pt4 * 1000 * math.sqrt(gg / Rg)
            * (2 / (gg + 1)) ** ((gg + 1) / (2 * (gg - 1))))
    else:
        Ve = math.sqrt(2 * cpg * 1000 * Tt4
                       * (1 - (p0 / pt4) ** ((gg - 1) / gg)) * s["eta_n"])
        pe = p0
        Ae = 0.0   # unchoked: pe = p0, so the pressure-thrust term is zero

    # Step 9: thrust and TSFC
    Fmom = s["mdot"] * ((1 + f) * Ve - V0) / 1000.0           # kN
    Fpress = (pe - p0) * Ae                                   # kN (kPa * m^2)
    F = Fmom + Fpress                                         # kN
    TSFC = 3600.0 * f / (((1 + f) * Ve - V0) + (pe - p0) * Ae * 1000 / s["mdot"])

    return dict(a0=a0, V0=V0, Tt0=Tt0, pt0=pt0, pt2=pt2, Tt2=Tt2, Wc=Wc,
                f=f, Tt4=Tt4, pt3=pt3, pt4=pt4, crit=crit, choked=choked,
                pe=pe, Ve=Ve, Ae=Ae, Fmom=Fmom, Fpress=Fpress, F=F,
                TSFC=TSFC, Fsp=F * 1000 / s["mdot"])


def main():
    print("=" * 72)
    print("WEEK 2 VERIFICATION REPORT")
    print("=" * 72)

    res = {k: cycle(SPEC["r"], **v) for k, v in CONDITIONS.items()}
    keys = [("Tt2", "Compressor exit Tt2 (K)"), ("Wc", "Compressor work Wc (kJ/kg)"),
            ("f", "Fuel-air ratio f"), ("Tt4", "Turbine exit Tt4 (K)"),
            ("pt4", "Turbine exit pt4 (kPa)"), ("Ve", "Exit velocity Ve (m/s)"),
            ("Ae", "Exit area Ae (m^2)"), ("Fmom", "Momentum thrust (kN)"),
            ("Fpress", "Pressure thrust (kN)"), ("F", "Net thrust F (kN)"),
            ("TSFC", "TSFC (kg/(N h))")]
    print(f"{'Quantity':34s}" + "".join(f"{k:>22s}" for k in res))
    for key, label in keys:
        row = f"{label:34s}"
        for k in res:
            v = res[k][key]
            row += f"{v:22.5f}" if key in ("f", "TSFC", "Ae") else f"{v:22.3f}"
        print(row)

    # ---------- automated checks ----------
    print("\nAUTOMATED CHECKS")
    checks = []

    def chk(name, ok, detail):
        checks.append(ok)
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")

    s = SPEC
    for k, v in res.items():
        Wt = s["eta_m"] * (1 + v["f"]) * s["cpg"] * (s["Tt3"] - v["Tt4"])
        chk(f"Power balance, {k}", abs(v["Wc"] - Wt) < 0.5,
            f"Wc={v['Wc']:.2f}, turbine={Wt:.2f} kJ/kg")
        chk(f"Temperature order, {k}",
            CONDITIONS[k]["T0"] < v["Tt2"] < s["Tt3"] and v["Tt4"] < s["Tt3"],
            f"Tt2={v['Tt2']:.1f} K, Tt4={v['Tt4']:.1f} K")
        chk(f"Inlet pressure recovery, {k}",
            abs(v["pt2"] - s["inlet_rec"] * v["pt0"]) < 1e-9,
            f"pt2={v['pt2']:.2f} kPa = 0.98 x pt0")
        chk(f"Pressure order, {k}", v["pt2"] < v["pt3"] and v["pt4"] < v["pt3"],
            f"pt3={v['pt3']:.1f}, pt4={v['pt4']:.1f} kPa")
        chk(f"Nozzle choked, {k}", v["choked"],
            f"p0/pt4={CONDITIONS[k]['p0']/v['pt4']:.3f} < {v['crit']:.4f}")
        chk(f"Thrust decomposition, {k}",
            abs(v["F"] - (v["Fmom"] + v["Fpress"])) < 1e-9,
            f"{v['Fmom']:.3f} + {v['Fpress']:.3f} = {v['F']:.3f} kN")
        chk(f"TSFC in typical range, {k}", 0.05 < v["TSFC"] < 0.15,
            f"{v['TSFC']:.4f} kg/(N h)")

    st, cr = res["Sea-level static"], res["Cruise (M0.8, 11 km)"]
    chk("Cruise thrust below static", cr["F"] < st["F"],
        f"{cr['F']:.2f} < {st['F']:.2f} kN")

    ideal = 1 - 10 ** (-(0.4 / 1.4))
    chk("Ideal Brayton efficiency at r = 10", abs(ideal - 0.482) < 0.001,
        f"{ideal:.4f} (Week 1 benchmark 0.482)")

    chk("Hand re-check of Tt2, sea-level static", abs(st["Tt2"] - 596.4) < 0.1,
        f"recomputed by hand from Step 3: 596.4 K, model gives {st['Tt2']:.1f} K")

    # Parametric sweep
    rs = [8 + 0.5 * i for i in range(25)]
    for k in CONDITIONS:
        sw = [cycle(r, **CONDITIONS[k]) for r in rs]
        Fs = [x["F"] for x in sw]
        i = Fs.index(max(Fs))
        chk(f"Interior thrust peak, {k}", 0 < i < len(Fs) - 1,
            f"peak {Fs[i]:.3f} kN at r = {rs[i]}")
        Ts = [x["TSFC"] for x in sw]
        chk(f"TSFC falls with r, {k}",
            all(b < a for a, b in zip(Ts, Ts[1:])),
            f"{Ts[0]:.4f} at r=8 to {Ts[-1]:.4f} at r=20")
        chk(f"Nozzle choked over sweep, {k}", all(x["choked"] for x in sw),
            "all points choked")

    # ---------- sensitivity and uncertainty ----------
    print("\nSENSITIVITY (+/-0.02 on each efficiency)")
    per = {}
    for k, v in CONDITIONS.items():
        base = cycle(SPEC["r"], **v)["F"]
        terms = []
        for key in ("eta_c", "eta_t", "eta_n"):
            up = cycle(SPEC["r"], **v, s=dict(SPEC, **{key: SPEC[key] + 0.02}))["F"] - base
            dn = cycle(SPEC["r"], **v, s=dict(SPEC, **{key: SPEC[key] - 0.02}))["F"] - base
            terms.append(max(abs(up), abs(dn)))
        rss = math.sqrt(sum(t * t for t in terms))
        per[k] = rss
        print(f"  {k:24s} dF per input: "
              + ", ".join(f"{t:.3f}" for t in terms)
              + f"  RSS = {rss:.3f} kN ({100*rss/base:.2f} %)")

    passed = sum(checks)
    print("\n" + "=" * 72)
    print(f"SUMMARY: {passed} of {len(checks)} checks pass")
    print("=" * 72)
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
