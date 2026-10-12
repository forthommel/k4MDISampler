"""FCC-ee operating parameters (Feasibility Study Report, arXiv:2505.00274, vol. 2, Table 2 / 1.2)
and the per-bunch-crossing quantities derived from them. Pure Python.

CAVEATS: values were read from a text extraction of the report; check them against the table.
The report's text and its table disagree on the crossing-angle wording: 30 mrad FULL angle
(15 mrad per beam) is the standard design value. A baseline lattice choice (GHC vs LCC) was
being finalised in 2026, so the parameters may still move.
"""
T_REV_S = 0.3e-3            # revolution time (~91 km ring, "Trev = 0.3 ms" in the FCC-ee parameter tables)
F_REV = 1.0 / T_REV_S

MODES = {
    #        E_beam  bunches  N_p/bunch  L per IP [cm^-2 s^-1]   bunch spacing in trains
    "Z":     dict(E=45.6,  nb=11200, Np=2.18e11, L=144e34, spacing_ns=25.0,  train_length=280, note="40 trains of 280 bunches, ~0.6 us gaps"),
    "W":     dict(E=80.0,  nb=1856,  Np=1.38e11, L=20e34,  spacing_ns=150.0, train_length=89,  note="~20 trains of ~89 bunches, ~2 us gaps"),
    "ZH":    dict(E=120.0, nb=300,   Np=1.69e11, L=7.5e34, spacing_ns=None,  train_length=None, note="roughly uniform"),
    "ttbar": dict(E=182.5, nb=60,    Np=1.58e11, L=1.45e34, spacing_ns=None, train_length=None, note="roughly uniform"),
}


def per_crossing(mode):
    m = MODES[mode]
    lumi_per_crossing = m["L"] / (m["nb"] * F_REV)          # cm^-2 per colliding bunch pair
    return dict(lumi_per_crossing_cm2=lumi_per_crossing,
                mean_spacing_ns=T_REV_S / m["nb"] * 1e9)


if __name__ == "__main__":
    for k in MODES:
        d = per_crossing(k)
        m = MODES[k]
        print(f"{k:6s} E={m['E']:6.1f} GeV nb={m['nb']:6d} Np={m['Np']:.2e}  L/IP={m['L']:.2e}  "
              f"L per crossing={d['lumi_per_crossing_cm2']:.2e} cm^-2 (= {d['lumi_per_crossing_cm2']*1e-33:.2e} /nb)  "
              f"mean spacing={d['mean_spacing_ns']:.1f} ns")
