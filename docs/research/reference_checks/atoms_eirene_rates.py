"""Which rates EIRENE uses for D on D2 and D2 on D: read back from its own file with the virtual species (fort.13, WRPLAM_SHRT) of a finished run, against the formula in the source.
AMMONX R-H-H2 = R-H2-H: exp(-20.669) T^0.25 cm^3/s, T = max(ADDT x cross temperature, 0.1 eV); cross temperature (m_D2 T_D + m_D T_D2) / (m_D + m_D2) (modbgk.f).
ADDT = MASSP / mass of the virtual species (xstel.f) = 2 / 2 for D on D2 and 1 / 4 for D2 on D, with the masses of the reaction cards in the input.
  python3 atoms_eirene_rates.py <fort.13>"""
import struct, sys
import numpy as np
b = open(sys.argv[1], "rb").read(); i, rec = 0, []
while i < len(b):
    n, = struct.unpack_from("<i", b, i); rec.append(b[i + 4:i + 4 + n]); i += n + 8
N = len(rec[3]) // 4; T, n, *V = np.frombuffer(rec[0]).reshape(5, N, 4)          # species D(B), D from D2, D2 from D, D2(B): T [eV], n [1/cm^3], V
print("virtual species, reactions:", np.frombuffer(rec[2], np.int32)); rate = [np.frombuffer(r).reshape(18, N)[0] for r in rec[5:7]]          # rate per particle [1/s]
nD, nM = n[:, 0], n[:, 3]; TD, TM = T[:, 0], T[:, 3]; ok = (nD > 1e6) & (nM > 1e6) & (rate[0] > 0) & (rate[1] > 0) & (TD > 0) & (TM > 0); Tx = (2 * TD + TM) / 3
k12, k21 = rate[0][ok] / nM[ok], rate[1][ok] / nD[ok]; f = lambda t: np.exp(-20.669 + .25 * np.maximum(np.log(t), -2.3)); Tx = Tx[ok]
print("cells", ok.sum(), "| D on D2: rate / formula with T x 1: median %.4f (1-99 %%: %.4f %.4f)" % (np.median(k12 / f(Tx)), *np.percentile(k12 / f(Tx), [1, 99])))
print("            | D2 on D: rate / formula with T / 4: median %.4f (1-99 %%: %.4f %.4f)" % (np.median(k21 / f(Tx / 4)), *np.percentile(k21 / f(Tx / 4), [1, 99])))
print("            | ratio of the two rates per pair: median %.3f, largest %.3f (4^0.25 = 1.414); cross temperature median %.2f eV" % (np.median(k12 / k21), (k12 / k21).max(), np.median(Tx)))
V = np.stack(V); d2 = (((V[..., 0] - V[..., 3]) / 100)**2).sum(0) * 2 * 1.66054e-27 / 1.60218e-19           # m_D (u1 - u2)^2 [eV]
own = TD + 4 / 9 * (TM - TD) + 4 / 27 * d2                # Bobylev et al. with rate = rate of momentum exchange: gamma = m1 m2^2 / (3 (m1 + m2)^2)
print("temperature of the target of D: file / formula: median %.5f (1-99 %%: %.5f %.5f)" % (np.median((T[:, 1] / own)[ok]), *np.percentile((T[:, 1] / own)[ok], [1, 99])))
