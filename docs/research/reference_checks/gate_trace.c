/* Reads EIRENE's printed trajectories (TRCHST, I1TRC, I2TRC; plot_dummy/eirmod_plt2d.f) from standard input, keeps every crossing of the surfaces 104 and 105 by D or D2 and drops the rest of the trajectories;
   all other output is passed on. Usage: ... | gate_trace <binary file> > run.log
   Record, 12 doubles: pass over the sources (EIRENE is called once more than there are iterations), source (stratum), history, species (1 D, 2 D2), gate, x, y [cm], direction x, y, z, energy [eV], weight */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int in_list(const char *s, const char **t) { for (; *t; t++) if (!strncmp(s, *t, strlen(*t))) return 1; return 0; }
int main(int n, char **a) {
    static char l[4096]; FILE *f = n > 1 ? fopen(a[1], "wb") : NULL; if (!f) return 1;
    int in = 0, surface = 0, sp = 0, numbers = 0, stratum = 0, pass = 0; double p[3] = {0}, v[5] = {0}, w = 0, hist = 0; long events = 0, kept = 0;
    const char *head[] = {"LOCATE(1)", "ELECTR. IMPACT(2)", "HEAVY PAR. IMPACT(3)", "PHOTON IMPACT(4)", "ELASTIC COLL.(5)", "CHARGE EXCHANGE(6)", "FOKKER-PLANCK(7)", "SPLITTING(9)", "RUSSIAN ROULETTE(10)", "PERIODICITY(11)", "RESTART:A. SPLT.(12)",
        "SAVE:COND. EXP.(13)", "RESTART:COND EXP(14)", "TIME LIMIT(15)", "GENERATION LIMIT(16)", "FLUID LIMIT(17)", "ERROR DETECTED", "INT.GRID SURFACE(19)", "DIFFUSION STEP(20)", "STATIC LOOP(21)", NULL};
    const char *skip[] = {"XGENER", "NRCELL,NACELL", "IPOLG", "IPERID", "NNTCLL", "NPCELL", "NTCELL", "INMTIT", "MRSURF", "MPSURF", "MTSURF", "SCOS", "AFTER SUBR. REFLEC", "TRAJECTORY ", NULL};
    const char *two[] = {"ITIME,IFPATH", "VLXPAR", NULL};
    while (fgets(l, sizeof l, stdin)) {
        char *s = l; while (*s == ' ') s++;
        if (!strncmp(s, "SURFACE(8)", 10) || in_list(s, head)) { in = 1; surface = !strncmp(s, "SURFACE(8)", 10); numbers = sp = 0; events++; continue; }
        if (!in) { char *q = strstr(l, "LAUNCH PARTICLES FOR STRATUM NUMBER ISTRA="); if (q) { int k = atoi(q + 42); pass += k <= stratum || !pass; stratum = k; } fputs(l, stdout); continue; }
        if (numbers) { if (numbers == 1) sscanf(s, "%lf %lf %lf %lf %lf", v, v + 1, v + 2, v + 3, v + 4); numbers = 0; continue; }
        if (*s == '\n') continue;
        if (!strncmp(s, "NPANU", 5)) { hist = atof(s + 5); continue; }
        if (!strncmp(s, "X0,Y0,Z0", 8)) { sscanf(s + 8, "%lf %lf %lf", p, p + 1, p + 2); continue; }
        if (!strncmp(s, "VELX,VELY", 9)) { numbers = strstr(s, "WEIGHT") ? 2 : 1; continue; }        /* with WEIGHT: after a reflection */
        if (in_list(s, two)) { numbers = 2; continue; }
        if (!strncmp(s, "WEIGHT,TIME", 11)) { w = atof(s + 11); continue; }
        if (!strncmp(s, "MASURF", 6)) {
            int m = atoi(s + 6); if (surface && sp && (m == 104 || m == 105)) { double q[] = {pass, stratum, hist, sp, m, p[0], p[1], v[0], v[1], v[2], v[4], w}; fwrite(q, 8, 12, f); kept++; } continue; }
        if (!strncmp(s, "D2 ", 3) || !strcmp(s, "D2\n")) { sp = 2; continue; }
        if (!strncmp(s, "D ", 2) || !strcmp(s, "D\n")) { sp = 1; continue; }
        if (!strncmp(s, "D2+", 3) || !strncmp(s, "D+", 2)) { sp = 0; continue; }
        if (in_list(s, skip)) continue;
        in = 0; fputs(l, stdout);
    }
    fclose(f); printf("gate_trace: %ld printed events, %ld gate crossings, %d passes\n", events, kept, pass); return 0;
}
