"""Writes cross_section.json: isotropic-equivalent cross section of D2-D2 [1e-20 m^2] against the energy of the moving molecule [eV]. 3/2 of the viscosity cross section in the
Silvera-Goldman H2-H2 potential (cross.py, constants confirmed by the reviewer in arXiv 1306.4332; its viscosity is 5-8 % above the measured one), and Phelps 1990 Table 10 from 1.3 eV on (as in collisions/hot.py)."""
import json, sys
import numpy as np
sys.path.insert(0, ".")
from collisions.hot import CROSS, ENERGY
exec(open("docs/research/reference_checks/hot_molecules/cross.py").read().split("P = {")[0])
E = np.geomspace(.004, .75, 24); sg = np.array([1.5e20 * Q(x / 2)[1] for x in E]); k = ENERGY > 1.3
json.dump(dict(energy=[*E, *ENERGY[k]], cross=[*sg, *(1e20 * CROSS[k])]), open("docs/research/reference_checks/hot_molecules/cross_section.json", "w"))
print(np.c_[E, sg].round(3)[::4])
