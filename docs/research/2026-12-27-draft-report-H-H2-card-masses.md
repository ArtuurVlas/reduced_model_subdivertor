**Title: Neutral-neutral BGK collisions between atoms and molecules (R-H-H2, R-H2-H): the default card masses give unequal rates for the two partners**

Hello,

I think the masses that Uinp writes on the two atom-molecule cards do not match how EIRENE uses them. The collision rate of atoms with molecules then comes out too high, that of molecules with atoms too low, and energy is not conserved between the two. Could you check whether this is intended?

**What happens**

`uinprprc.F` writes these cards by default (upstream `develop`, 45dfb92b, lines 100-104 and 142-146):

```
AMMONX H.2  R-H-H2   EL   2  1      (atom hits molecule)
AMMONX H.2  R-H2-H   EL   1  2      (molecule hits atom)
```

`xstel.f` (line 94) scales the temperature for the rate with `ADDT = PMASS/RMASSP(IPL)`: the first card mass divided by the mass of the background species. For BGK collisions that is the virtual species, and `modbgk.f` (line 530) requires it to have the mass of the *incident* test particle, not of its partner. The first card mass is that of the partner. So the two masses in the ratio belong to different particles:

| Collision | Rate now taken at | Expected |
|---|---|---|
| H on H2 | 2 T | T |
| H2 on H | T/2 | T |
| D on D2 | T | T/2 |
| D2 on D | T/4 | T/2 |

The hydrogen rows show it most clearly: the data are for hydrogen, so no scaling should be left. For deuterium, T/2 gives the same relative speed as hydrogen at T. The self-collision cards (1 1 and 2 2) already give T for hydrogen and T/2 for deuterium.

Both fits go as T^0.25, so per pair of particles the atom-molecule rate is 19 % too high and the molecule-atom rate 16 % too low: a factor 1.41 between two rates that should be equal. The comment with R-H2-H in `AMMONX_Arrh-elast.tex` also says that it is "presently the same as R-H-H2".

**Effect in a test**

I swapped the two masses on both cards (R-H-H2: `1 2`, R-H2-H: `2 1`) and changed nothing else. The case is a JT-60SA deuterium case with frozen plasma, with six EIRENE runs for each setting:

| | Default cards | Swapped | Change |
|---|---|---|---|
| Rate D on D2 / rate D2 on D (per pair, median over the cells) | 1.414 | 1.000 | |
| Energy lost by D / gained by D2 | 126 / 89 kW | 106 / 106 kW | |
| D2 pumped | 4.52e21 /s | 4.71e21 /s | +4.2 ± 1.0 % |

The energies are computed from the rates and the mean values per cell, not from an EIRENE energy tally.

**Possible fix**

Swap the masses in `uinprprc.F`, in both blocks:

```fortran
rctnmsp(nnrctn+2)=1
rctnmsp(nnrctn+3)=2
rctnmst(nnrctn+1)=1
rctnmst(nnrctn+2)=2
rctnmst(nnrctn+3)=1
rctnmst(nnrctn+4)=2
```

The alternative is to correct the scaling in EIRENE for virtual species. Existing input files keep the old cards in both cases, unless they are written again or EIRENE itself is changed.

**What I did not check**

- The effect with a plasma that is free to respond, or in other cases.
- Hydrogen runs: the hydrogen rows above follow from the source, I did not run them.
- Collisions between different isotopes (D with T). There the card masses are 1 1, so by the same reasoning the two rates are unequal as well (T/2 for D on T, T/3 for T on D), and swapping does not help.
- Whether the second mass (MASST) has an effect elsewhere for these cards.

I can share the input files and the evaluation if that helps.

Best regards,
[name]
