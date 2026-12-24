"""Gas below the gates in the plasma runs: how dense, how many atoms, from fort.44 and fort.46 (read only). EIRENE reader modules."""
import os, sys
os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.argv = sys.argv[:1]
exec(open("noise.py").read().split('K=["30"')[0])
import glob
rate = 4.505e-16; w = np.array([*range(39, 74), *range(75, 82), *range(89, 103)]) - 1; pump = np.arange(57, 65); inside = None
names = [os.path.basename(os.path.dirname(f)) for f in glob.glob(R + "run*/fort.46")]; names.sort(key=lambda s: (len(s), s))
print("%-22s %9s %6s %6s %7s %9s %7s %11s %11s" % ("run", "n D2", "T K", "Kn", "p Pa", "n D", "E D eV", "D share hits", "D2 pumped/s"))
for r in names:
    d = R + r + "/"
    try:
        m = read_triangle_mesh_us(d + "fort.33", d + "fort.34", d + "fort.35"); tria = TriangleGrid(m.nodes, m.cells, m.plasma_cell); f46 = read_eirene_data_fields(d + "fort.46")
        if inside is None:
            c0 = "shielded_kn2p5_nocoll/"; p = subdivertor_fluxes(read_eirene_data_fields(R + c0 + "fort.44"), seg, st); outline = Path(p.p0)
        ins = subdivertor_triangles(tria, outline)[1]; c = tria.nodes[tria.cells[ins]]; a, b = c[:, 1] - c[:, 0], c[:, 2] - c[:, 0]; A = .5 * abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
        m2, at = neutrals(f46, tria, "m", 4), neutrals(f46, tria, "a", 2); n2, na = np.average(m2.n[ins], weights=A), np.average(at.n[ins], weights=A)
        T2 = np.average(m2.t[ins], weights=A * m2.n[ins]) * 11604.518; Ta = np.average(at.t[ins], weights=A * at.n[ins])
        e = {k.replace(" ", ""): np.asarray(v, float) for k, v in read_eirene_data_fields(d + "fort.44").items() if k.startswith("wld")}; hm, ha = e["wldnm(0)"], e["wldna(0)"]
        print("%-22s %9.3g %6.0f %6.2g %7.3g %9.3g %7.3g %11.2f %11.3g" % (r, n2, T2, 9e19 / n2 * max(T2, 1) / 300, n2 * 1.380649e-23 * T2, na, 1.5 * Ta, ha[w].sum() / (ha[w].sum() + hm[w].sum()), (.3 * hm[pump].sum() if r.startswith("shielded") else .05 * hm[102])))
    except Exception as x: print("%-22s %s: %s" % (r, type(x).__name__, str(x)[:90]))
    inside = True
