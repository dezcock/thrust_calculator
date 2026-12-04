"""
Small turbojet thrust simulator.

Single-spool Brayton cycle with component losses and a choked/unchoked
nozzle model. Calculates net thrust and specific fuel consumption (SFC),
checks the result against a published engine, and runs sweeps and a
sensitivity study.

Source of the published design point:
    ABCM ENCIT 2002, paper CIT02-0599, Table 1 (static, sea level).

Requirements: Python 3.8 or later. Standard library only.

Run the full report:
    python3 thrust_simulator.py

Calculate any inputs directly:
    python3 thrust_simulator.py --r 3.0 --Tt3 1300
"""
import copy
import math

# ----------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------
# Values from the published engine (CIT02-0599, Table 1) are marked [pub].
# Other values are standard or assumed, as noted.
ENGINE = dict(
    r=2.7,            # overall pressure ratio                    [pub]
    Tt3=1100.0,       # turbine entry total temperature, K         [pub]
    mdot=0.155,       # air mass flow, kg/s                        [pub]
    eta_c=0.79,       # compressor isentropic efficiency           [pub]
    eta_t=0.80,       # turbine isentropic efficiency              [pub]
    dp=0.05,          # combustor fractional pressure loss         [pub]
    eta_b=0.99,       # combustion efficiency                      [assumed]
    eta_m=0.99,       # mechanical efficiency                      [assumed]
    eta_n=0.97,       # nozzle velocity coefficient                [assumed]
    inlet_rec=0.98,   # inlet total pressure recovery              [assumed]
    LHV=43100.0,      # fuel lower heating value, kJ/kg            [standard]
    g=1.40,           # air ratio of specific heats                [standard]
    R=287.0,          # air gas constant, J/(kg K)                 [standard]
    cp=1.005,         # air specific heat, kJ/(kg K)               [standard]
    gg=1.33,          # hot gas ratio of specific heats            [assumed]
    cpg=1.15,         # hot gas specific heat, kJ/(kg K)           [assumed]
)

# Published values used for the comparison
PUBLISHED = dict(thrust_N=74.0, sfc_kg_daN_h=1.45, egt_K=998.0)

# Sea-level static ambient
AMBIENT = dict(M0=0.0, T0=288.15, p0=101.325)   # K, kPa



# ----------------------------------------------------------------------------
# Input validation
# ----------------------------------------------------------------------------
class InputError(ValueError):
    """Raised when an input is physically impossible for this model."""


def check_inputs(r, M0, T0, p0, s):
    """Raise InputError with a clear message if the inputs cannot be modelled."""
    problems = []
    if not r > 1:
        problems.append("pressure ratio r must be greater than 1")
    if not T0 > 0:
        problems.append("ambient temperature must be above 0 K")
    if not p0 > 0:
        problems.append("ambient pressure must be above 0 kPa")
    if not 0 <= M0 < 1.5:
        problems.append("flight Mach number must be between 0 and 1.5")
    for key in ("eta_c", "eta_t", "eta_b", "eta_m", "eta_n"):
        if not 0 < s[key] <= 1:
            problems.append(f"{key} must be greater than 0 and at most 1")
    if not 0 <= s["dp"] < 1:
        problems.append("combustor pressure loss dp must be from 0 up to (not including) 1")
    if not 0 < s["inlet_rec"] <= 1:
        problems.append("inlet pressure recovery must be greater than 0 and at most 1")
    if not s["mdot"] > 0:
        problems.append("air mass flow must be above 0 kg/s")
    if not s["LHV"] > 0:
        problems.append("fuel heating value must be above 0 kJ/kg")
    if problems:
        raise InputError("; ".join(problems))
    # Turbine entry temperature must exceed the compressor exit temperature
    g = s["g"]
    Tt0 = T0 * (1 + (g - 1) / 2 * M0 ** 2)
    Tt2 = Tt0 + Tt0 * (r ** ((g - 1) / g) - 1) / s["eta_c"]
    if not s["Tt3"] > Tt2:
        raise InputError(
            f"turbine entry temperature ({s['Tt3']:.0f} K) must be above the compressor "
            f"exit temperature ({Tt2:.0f} K) at this pressure ratio")
    if not s["Tt3"] > 0:
        raise InputError("turbine entry temperature must be above 0 K")

# ----------------------------------------------------------------------------
# Cycle model
# ----------------------------------------------------------------------------
def cycle(r, M0, T0, p0, s=ENGINE):
    """Return the stations, fuel-air ratio, nozzle state, thrust and SFC.

    Temperatures in K, pressures in kPa, velocities in m/s, area in m^2,
    thrust in N, SFC in kg/(N h).
    """
    check_inputs(r, M0, T0, p0, s)
    g, R, cp, gg, cpg = s["g"], s["R"], s["cp"], s["gg"], s["cpg"]

    # Freestream
    a0 = math.sqrt(g * R * T0)
    V0 = M0 * a0

    # Inlet
    Tt0 = T0 * (1 + (g - 1) / 2 * M0 ** 2)
    pt0 = p0 * (1 + (g - 1) / 2 * M0 ** 2) ** (g / (g - 1))
    pt2 = s["inlet_rec"] * pt0

    # Compressor
    Tt2 = Tt0 + Tt0 * (r ** ((g - 1) / g) - 1) / s["eta_c"]
    Wc = cp * (Tt2 - Tt0)                                  # kJ/kg air

    # Combustor (fuel-air ratio from energy balance)
    f = cpg * (s["Tt3"] - Tt2) / (s["eta_b"] * s["LHV"])

    # Turbine (exit temperature from work balance)
    Tt4 = s["Tt3"] - Wc / (s["eta_m"] * (1 + f) * cpg)
    pt3 = pt2 * r * (1 - s["dp"])
    pt4 = pt3 * (1 - (s["Tt3"] - Tt4) / (s["eta_t"] * s["Tt3"])) ** (gg / (gg - 1))

    # Nozzle
    Rg = cpg * 1000 * (gg - 1) / gg                       # J/(kg K)
    crit = (2 / (gg + 1)) ** (gg / (gg - 1))              # critical ratio
    choked = p0 < pt4 * crit
    if choked:
        Te = Tt4 * 2 / (gg + 1)
        Ve = math.sqrt(s["eta_n"]) * math.sqrt(gg * Rg * Te)
        pe = pt4 * crit
        mgas = (1 + f) * s["mdot"]
        Ae = mgas * math.sqrt(Tt4) / (
            pt4 * 1000 * math.sqrt(gg / Rg)
            * (2 / (gg + 1)) ** ((gg + 1) / (2 * (gg - 1))))
    else:
        Ve = math.sqrt(2 * cpg * 1000 * Tt4
                       * (1 - (p0 / pt4) ** ((gg - 1) / gg)) * s["eta_n"])
        pe = p0
        Ae = 0.0

    # Thrust and SFC
    Fmom = s["mdot"] * ((1 + f) * Ve - V0) / 1000.0        # kN
    Fpress = (pe - p0) * Ae                                # kN
    F = Fmom + Fpress                                      # kN
    TSFC = 3600.0 * f / (((1 + f) * Ve - V0) + (pe - p0) * Ae * 1000 / s["mdot"])

    return dict(a0=a0, V0=V0, Tt0=Tt0, pt0=pt0, pt2=pt2, Tt2=Tt2, Wc=Wc,
                f=f, Tt4=Tt4, pt3=pt3, pt4=pt4, crit=crit, choked=choked,
                pe=pe, Ve=Ve, Ae=Ae, Fmom=Fmom, Fpress=Fpress,
                F_N=F * 1000, TSFC=TSFC)


# ----------------------------------------------------------------------------
# Analysis
# ----------------------------------------------------------------------------
def validate():
    """Compare the model with the published design point."""
    x = cycle(ENGINE["r"], **AMBIENT)
    thrust = x["F_N"]
    sfc_daN = x["TSFC"] * 10
    return dict(
        thrust_N=thrust,
        thrust_dev_pct=100 * (thrust - PUBLISHED["thrust_N"]) / PUBLISHED["thrust_N"],
        sfc_daN=sfc_daN,
        sfc_dev_pct=100 * (sfc_daN - PUBLISHED["sfc_kg_daN_h"]) / PUBLISHED["sfc_kg_daN_h"],
        egt_K=x["Tt4"],
        egt_dev_pct=100 * (x["Tt4"] - PUBLISHED["egt_K"]) / PUBLISHED["egt_K"],
    )


def sweep_pressure_ratio(values=None):
    values = values or [round(2.0 + 0.1 * i, 2) for i in range(21)]
    out = []
    for r in values:
        x = cycle(r, **AMBIENT)
        out.append(dict(r=r, thrust_N=x["F_N"], TSFC=x["TSFC"], choked=x["choked"]))
    return out


def sweep_turbine_temperature(values=None):
    values = values or [1000 + 25 * i for i in range(13)]
    out = []
    for T in values:
        x = cycle(ENGINE["r"], **AMBIENT, s=dict(ENGINE, Tt3=float(T)))
        out.append(dict(T=T, thrust_N=x["F_N"], TSFC=x["TSFC"], choked=x["choked"]))
    return out


def sensitivity():
    base = cycle(ENGINE["r"], **AMBIENT)["F_N"]
    rows = []
    for key, d, label in [("eta_c", 0.02, "Compressor efficiency"),
                          ("eta_t", 0.02, "Turbine efficiency"),
                          ("eta_n", 0.02, "Nozzle coefficient"),
                          ("dp", 0.01, "Combustor pressure loss"),
                          ("eta_b", 0.01, "Combustion efficiency")]:
        up = cycle(ENGINE["r"], **AMBIENT, s=dict(ENGINE, **{key: ENGINE[key] + d}))["F_N"] - base
        dn = cycle(ENGINE["r"], **AMBIENT, s=dict(ENGINE, **{key: ENGINE[key] - d}))["F_N"] - base
        rows.append(dict(label=label, change=d, up_N=up, down_N=dn,
                         mag_N=max(abs(up), abs(dn))))
    rss = math.sqrt(sum(r["mag_N"] ** 2 for r in rows))
    return rows, rss


def checks():
    """Automatic consistency and validation checks. Returns list of (name, ok, detail)."""
    out = []
    x = cycle(ENGINE["r"], **AMBIENT)
    s = ENGINE
    Wt = s["eta_m"] * (1 + x["f"]) * s["cpg"] * (s["Tt3"] - x["Tt4"])
    out.append(("Power balance", abs(x["Wc"] - Wt) < 0.5,
                f"compressor {x['Wc']:.2f}, turbine {Wt:.2f} kJ/kg"))
    out.append(("Temperature order",
                AMBIENT["T0"] < x["Tt2"] < s["Tt3"] and x["Tt4"] < s["Tt3"],
                f"Tt2 {x['Tt2']:.1f} K, Tt4 {x['Tt4']:.1f} K"))
    out.append(("Inlet pressure recovery",
                abs(x["pt2"] - s["inlet_rec"] * x["pt0"]) < 1e-9,
                f"pt2 {x['pt2']:.2f} kPa"))
    out.append(("Pressure order", x["pt2"] < x["pt3"] and x["pt4"] < x["pt3"],
                f"pt3 {x['pt3']:.1f}, pt4 {x['pt4']:.1f} kPa"))
    out.append(("Nozzle unchoked at ambient",
                (not x["choked"]) and x["pe"] == AMBIENT["p0"],
                f"p0/pt4 = {AMBIENT['p0'] / x['pt4']:.3f}, critical {x['crit']:.4f}"))
    out.append(("Thrust decomposition",
                abs(x["F_N"] - (x["Fmom"] + x["Fpress"]) * 1000) < 1e-6,
                f"momentum {x['Fmom'] * 1000:.2f} N"))
    v = validate()
    out.append(("Thrust within 1% of published", abs(v["thrust_dev_pct"]) < 1.0,
                f"{v['thrust_dev_pct']:+.2f} %"))
    out.append(("SFC within 5% of published", abs(v["sfc_dev_pct"]) < 5.0,
                f"{v['sfc_dev_pct']:+.2f} %"))
    out.append(("Exhaust temperature within 1% of published", abs(v["egt_dev_pct"]) < 1.0,
                f"{v['egt_dev_pct']:+.2f} %"))
    sr = sweep_pressure_ratio()
    F = [p["thrust_N"] for p in sr]
    out.append(("Thrust rises with pressure ratio (2.0 to 4.0)",
                all(b > a for a, b in zip(F, F[1:])), f"{F[0]:.1f} to {F[-1]:.1f} N"))
    T = [p["TSFC"] for p in sr]
    out.append(("SFC falls with pressure ratio (2.0 to 4.0)",
                all(b < a for a, b in zip(T, T[1:])), f"{T[0]:.4f} to {T[-1]:.4f}"))
    st = sweep_turbine_temperature()
    FT = [p["thrust_N"] for p in st]
    out.append(("Thrust rises with turbine temperature",
                all(b > a for a, b in zip(FT, FT[1:])), f"{FT[0]:.1f} to {FT[-1]:.1f} N"))
    out.append(("All sweep points unchoked",
                all(not p["choked"] for p in sr + st), "nozzle model valid over sweep"))
    return out


# ----------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------
def calculate(**overrides):
    """Calculate thrust for any valid inputs.

    Pass engine keys (r, Tt3, mdot, eta_c, eta_t, dp, eta_b, eta_m, eta_n,
    inlet_rec, LHV, ...) and/or ambient keys (M0, T0, p0). Anything not given
    keeps its default. Raises InputError for impossible inputs.
    """
    amb = dict(AMBIENT)
    eng = dict(ENGINE)
    for k, v in overrides.items():
        if k in amb:
            amb[k] = float(v)
        elif k in eng:
            eng[k] = float(v)
        else:
            raise InputError(f"unknown input '{k}'")
    x = cycle(eng["r"], amb["M0"], amb["T0"], amb["p0"], s=eng)
    x["SFC_daN"] = x["TSFC"] * 10
    return x


def command_line(argv):
    """Handle: python thrust_simulator.py --r 3.0 --Tt3 1300 ..."""
    import argparse
    p = argparse.ArgumentParser(description="Small turbojet thrust calculator.")
    p.add_argument("--r", type=float, help="overall pressure ratio")
    p.add_argument("--Tt3", type=float, help="turbine entry temperature, K")
    p.add_argument("--mdot", type=float, help="air mass flow, kg/s")
    p.add_argument("--eta_c", type=float, help="compressor efficiency")
    p.add_argument("--eta_t", type=float, help="turbine efficiency")
    p.add_argument("--dp", type=float, help="combustor pressure loss (fraction)")
    p.add_argument("--eta_b", type=float, help="combustion efficiency")
    p.add_argument("--eta_m", type=float, help="mechanical efficiency")
    p.add_argument("--eta_n", type=float, help="nozzle coefficient")
    p.add_argument("--inlet_rec", type=float, help="inlet pressure recovery")
    p.add_argument("--LHV", type=float, help="fuel heating value, kJ/kg")
    p.add_argument("--M0", type=float, help="flight Mach number")
    p.add_argument("--T0", type=float, help="ambient temperature, K")
    p.add_argument("--p0", type=float, help="ambient pressure, kPa")
    args = {k: v for k, v in vars(p.parse_args(argv)).items() if v is not None}
    if not args:
        return None
    try:
        x = calculate(**args)
    except InputError as e:
        print(f"Input error: {e}")
        return 2
    print(f"Net thrust : {x['F_N']:.2f} N")
    print(f"TSFC       : {x['TSFC']:.4f} kg/(N h)  = {x['SFC_daN']:.3f} kg/(daN h)")
    print(f"Tt4 (exit) : {x['Tt4']:.1f} K")
    print(f"Nozzle     : {'choked' if x['choked'] else 'unchoked'}")
    return 0


def main():
    x = cycle(ENGINE["r"], **AMBIENT)
    print("=" * 70)
    print("SMALL TURBOJET THRUST SIMULATOR")
    print("=" * 70)

    print("\nStations (sea-level static)")
    print(f"  Tt2 compressor exit      {x['Tt2']:10.2f} K")
    print(f"  Wc  compressor work      {x['Wc']:10.2f} kJ/kg")
    print(f"  f   fuel-air ratio       {x['f']:10.5f}")
    print(f"  Tt4 turbine exit         {x['Tt4']:10.2f} K")
    print(f"  pt4 turbine exit         {x['pt4']:10.2f} kPa")
    print(f"  Ve  exit velocity        {x['Ve']:10.2f} m/s")

    print("\nResults")
    print(f"  Net thrust               {x['F_N']:10.2f} N")
    print(f"  TSFC                     {x['TSFC']:10.4f} kg/(N h)"
          f"  = {x['TSFC'] * 10:.3f} kg/(daN h)")

    v = validate()
    print("\nValidation against published design point")
    print(f"  Thrust   {v['thrust_N']:7.2f} N   published {PUBLISHED['thrust_N']:.1f} N   {v['thrust_dev_pct']:+.2f} %")
    print(f"  SFC      {v['sfc_daN']:7.3f}     published {PUBLISHED['sfc_kg_daN_h']:.3f}     {v['sfc_dev_pct']:+.2f} %")
    print(f"  Exit T   {v['egt_K']:7.1f} K   published {PUBLISHED['egt_K']:.1f} K   {v['egt_dev_pct']:+.2f} %")

    rows, rss = sensitivity()
    print("\nSensitivity (thrust change, N)")
    for r in rows:
        print(f"  {r['label']:26s} ±{r['change']:.2f}:  {r['down_N']:+.2f} / {r['up_N']:+.2f}")
    print(f"  Combined uncertainty (root-sum-square): ±{rss:.2f} N "
          f"({100 * rss / x['F_N']:.1f} %)")

    print("\nChecks")
    results = checks()
    for name, ok, detail in results:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    passed = sum(ok for _, ok, _ in results)
    print("\n" + "=" * 70)
    print(f"{passed} of {len(results)} checks pass")
    print("=" * 70)
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    import sys
    code = command_line(sys.argv[1:]) if len(sys.argv) > 1 else None
    if code is None:
        code = main()
    raise SystemExit(code)
