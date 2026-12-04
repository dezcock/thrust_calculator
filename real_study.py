"""Real-engine study: results, sweeps, sensitivity, validation, checks."""
import copy, math, json, sys
sys.path.insert(0, '.')
import engine_verify as ev

# ----- Published engine (ENCIT 2002, paper CIT02-0599, Table 1; static, sea level) -----
PUB = dict(thrust_N=74.0, sfc_kg_daN_h=1.45, EGT_K=998.0, mdot=0.155)
S = copy.deepcopy(ev.SPEC)
S.update(r=2.7, Tt3=1100.0, mdot=0.155, eta_c=0.79, eta_t=0.80, dp=0.05)
AMB = dict(M0=0.0, T0=288.15, p0=101.325)

base = ev.cycle(S["r"], **AMB, s=S)
base_sfc_N = base["TSFC"]
pub_sfc = PUB["sfc_kg_daN_h"] / 10.0       # kg/(daN h) -> kg/(N h)

# ----- Validation -----
val = dict(
    thrust_model=base["F"] * 1000, thrust_pub=PUB["thrust_N"],
    thrust_dev=100 * (base["F"] * 1000 - PUB["thrust_N"]) / PUB["thrust_N"],
    sfc_model=base_sfc_N, sfc_pub=pub_sfc,
    sfc_dev=100 * (base_sfc_N - pub_sfc) / pub_sfc,
    egt_model=base["Tt4"], egt_pub=PUB["EGT_K"],
    egt_dev=100 * (base["Tt4"] - PUB["EGT_K"]) / PUB["EGT_K"],
)

# ----- Parametric sweeps -----
rs = [round(2.0 + 0.1 * i, 2) for i in range(21)]          # 2.0 .. 4.0
sweep_r = []
for r in rs:
    x = ev.cycle(r, **AMB, s=S)
    sweep_r.append(dict(r=r, F=x["F"] * 1000, TSFC=x["TSFC"], choked=x["choked"]))
tets = [1000 + 25 * i for i in range(13)]                  # 1000 .. 1300 K
sweep_T = []
for T in tets:
    s2 = dict(S, Tt3=float(T))
    x = ev.cycle(S["r"], **AMB, s=s2)
    sweep_T.append(dict(T=T, F=x["F"] * 1000, TSFC=x["TSFC"], choked=x["choked"]))

# ----- Sensitivity and uncertainty (thrust) -----
sens = []
for key, d, label in [("eta_c", 0.02, "Compressor efficiency, ±0.02"),
                      ("eta_t", 0.02, "Turbine efficiency, ±0.02"),
                      ("eta_n", 0.02, "Nozzle coefficient, ±0.02"),
                      ("dp", 0.01, "Combustor pressure loss, ±0.01"),
                      ("eta_b", 0.01, "Combustion efficiency, ±0.01")]:
    up = ev.cycle(S["r"], **AMB, s=dict(S, **{key: S[key] + d}))["F"] * 1000 - base["F"] * 1000
    dn = ev.cycle(S["r"], **AMB, s=dict(S, **{key: S[key] - d}))["F"] * 1000 - base["F"] * 1000
    sens.append(dict(label=label, up=up, dn=dn, mag=max(abs(up), abs(dn))))
rss = math.sqrt(sum(x["mag"] ** 2 for x in sens))

# ----- Checks -----
checks = []
def chk(name, ok, detail):
    checks.append(dict(name=name, ok=bool(ok), detail=detail))
Wt = S["eta_m"] * (1 + base["f"]) * S["cpg"] * (S["Tt3"] - base["Tt4"])
chk("Power balance (compressor = turbine)", abs(base["Wc"] - Wt) < 0.5,
    f"Wc = {base['Wc']:.2f}, turbine = {Wt:.2f} kJ/kg")
chk("Temperature order", AMB["T0"] < base["Tt2"] < S["Tt3"] and base["Tt4"] < S["Tt3"],
    f"T0 {AMB['T0']} < Tt2 {base['Tt2']:.1f} < Tt3 {S['Tt3']:.0f}; Tt4 {base['Tt4']:.1f}")
chk("Inlet pressure recovery", abs(base["pt2"] - S["inlet_rec"] * base["pt0"]) < 1e-9,
    f"pt2 = 0.98 x pt0 = {base['pt2']:.2f} kPa")
chk("Pressure order", base["pt2"] < base["pt3"] and base["pt4"] < base["pt3"],
    f"pt3 {base['pt3']:.1f}, pt4 {base['pt4']:.1f} kPa")
chk("Nozzle unchoked, exit at ambient", (not base["choked"]) and base["pe"] == AMB["p0"],
    f"p0/pt4 = {AMB['p0']/base['pt4']:.3f} > critical {base['crit']:.4f}")
chk("Thrust decomposition", abs(base["F"] - (base["Fmom"] + base["Fpress"])) < 1e-12,
    f"Fmom {base['Fmom']*1000:.2f} N + Fpress 0 N")
chk("Thrust within 1% of published", abs(val["thrust_dev"]) < 1.0,
    f"{val['thrust_dev']:+.2f}%")
chk("SFC within 5% of published", abs(val["sfc_dev"]) < 5.0, f"{val['sfc_dev']:+.2f}%")
chk("Exit temperature within 1% of published", abs(val["egt_dev"]) < 1.0, f"{val['egt_dev']:+.2f}%")
F = [x["F"] for x in sweep_r]; i = F.index(max(F))
chk("Thrust rises with pressure ratio over 2.0 to 4.0", all(b > a for a, b in zip(F, F[1:])),
    f"{F[0]:.1f} N at r = 2.0 to {F[-1]:.1f} N at r = 4.0")
T_ = [x["TSFC"] for x in sweep_r]
chk("SFC falls with pressure ratio over 2.0 to 4.0", all(b < a for a, b in zip(T_, T_[1:])),
    f"{T_[0]:.4f} at r = 2.0 to {T_[-1]:.4f} at r = 4.0")
FT = [x["F"] for x in sweep_T]
chk("Thrust rises with turbine entry temperature", all(b > a for a, b in zip(FT, FT[1:])),
    f"{FT[0]:.1f} N at 1000 K to {FT[-1]:.1f} N at 1300 K")
chk("Sweep points unchoked (nozzle model valid)", all(not x["choked"] for x in sweep_r + sweep_T),
    "all sweep points unchoked")

out = dict(S=S, PUB=PUB, base={k: v for k, v in base.items()}, val=val,
           sweep_r=sweep_r, sweep_T=sweep_T, sens=sens, rss=rss, checks=checks)
json.dump(out, open("real_results.json", "w"), indent=1, default=float)
print("Validation:", {k: round(v, 3) for k, v in val.items()})
print("Thrust uncertainty (RSS):", round(rss, 3), "N")
for c in checks: print(("PASS" if c["ok"] else "FAIL"), c["name"], "-", c["detail"])
print("checks passed:", sum(c["ok"] for c in checks), "of", len(checks))
