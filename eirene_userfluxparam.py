"""
EIRENE userfluxparam for b2.neutrals.param from the Maxwellians in a case file.

Note: currently only supports one Maxwellian per gate, as EIRENE needs one stratum for each.
"""
import sys
import tomllib

import numpy as np

from radiosity.gatesource import inflow_per_length

K_PER_EV = 11604.518   # [K/eV]

# EIRENE gate surfaces: stratum, length [m], unit normal (R, Z) into the sub-divertor
GATES = {
    "gate1": (8, 0.158449, np.array([-0.725786, -0.687920])),   # surface 104
    "gate2": (9, 0.103586, np.array([0.511652, -0.859193])),    # surface 105
}

case_file = sys.argv[1] if len(sys.argv) > 1 else "case.toml"
with open(case_file, "rb") as f:
    case = tomllib.load(f)

print(f"{case_file}\n")
for gate, (stratum, length, normal) in GATES.items():
    components = case.get(gate, {}).get("maxwellians", [])
    if not components:
        print(f"{gate} (stratum {stratum}): no inflow, userfluxparm = 0\n")
    if len(components) > 1:
        print(f"{gate}: {len(components)} Maxwellians, EIRENE needs one stratum for each")
    for c in components:
        # D atoms per second per metre depth: 2 atoms per D2
        flux = 2 * length * inflow_per_length(c, normal)
        vx, vy, vz = (100 * v for v in c["V"])   # m/s -> cm/s
        print(f"{gate} (stratum {stratum}): n = {c['n']:.3g} m^-3, T = {c['T']} K, V = {c['V']} m/s")
        print(f"  b2.neutrals.parameters  userfluxparm(1,1), value {stratum}:  {flux:.4E}")
        print(f'  eirene.input.json       "SORENI": {c["T"] / K_PER_EV:.5f},')
        print(f'                          "SORVDX": {vx:.1f}, "SORVDY": {vy:.1f}, "SORVDZ": {vz:.1f},\n')