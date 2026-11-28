# Question 3: a more realistic membrane (DMPC + cholesterol)

> *"How could you make the simulations more realistic? What particles could be included?
> Try a case […] including such particles. To do this, prepare a setup with some lipids
> replaced by those additional particles."*

This guide builds a **DMPC + cholesterol** bilayer and compares it with the pure-DMPC
system you already have (`Step3`, `charmm-ORG`). The parts of the brief that had numbers
(the N and T of "Try a case …") could not be read from the PDF, so check them. Below,
N = 128 and T = 303.15 K are used, because that makes the comparison with `Step3` direct.

---

## 1. Why cholesterol

- A pure-DMPC bilayer is a model, not a real membrane. Animal plasma membranes contain
  **about 30–40 mol % cholesterol**, and it is the component that changes membrane
  physics the most.
- It has a clear, well-known effect that you can measure with tools you already have, the
  **condensing effect**. Cholesterol's flat, rigid ring system packs against the lipid
  tails and orders them. This gives:
  - **smaller area per molecule** than the ideal mix
  - **thicker bilayer** (the tails stretch out)
  - **more ordered tails** (liquid-ordered phase)
  - less water penetration into the headgroup region
- It is **neutral**, so the 0.15 M NaCl setup and the ion g(r) analysis stay comparable
  with `Step3`. Only the composition changes.

Other realistic additions you can mention in the report but don't have to simulate:
- charged lipids (PS, PG) with extra counterions
- unsaturated lipids (POPC)
- an asymmetric leaflet composition
- divalent ions (Ca²⁺)
- a membrane protein or peptide

---

## 2. The system to build

| | Step3 (have) | Q3 (new) |
|---|---|---|
| Molecules per leaflet | 64 DMPC | **45 DMPC + 19 CHL1** (≈ 30 % cholesterol) |
| Total membrane molecules | 128 | 128 (90 DMPC + 38 CHL1) |
| Water | 6400 (50 per lipid) | **50 per molecule** (≈ 6400) |
| Salt | 0.15 M NaCl | 0.15 M NaCl |
| Temperature | 303.15 K | 303.15 K |
| Force field | CHARMM36(m) | CHARMM36(m) |

Keeping the total number of molecules, the hydration and the temperature the same means
that any difference is due to cholesterol. If you prefer a milder case, use 51 DMPC + 13
CHL1 per leaflet (≈ 20 %).

In CHARMM36, cholesterol is the residue **`CHL1`**, and its hydroxyl oxygen is **`O3`**.

---

## 3. Build it in CHARMM-GUI

Go to <https://www.charmm-gui.org> → **Input Generator → Membrane Builder → Bilayer
Builder**. You need a free account.

1. **Protein/Membrane**: choose **"Membrane Only System"**.
2. **System size**:
   - Box type: **Rectangular**.
   - *Length of Z based on*: **Hydration number**, set to **50**. This keeps the same
     waters per molecule as `Step3`.
   - *Length of XY based on*: **Numbers of lipid components**.
   - In the lipid list:
     - **PC (phosphocholine) lipids → DMPC**: Upperleaflet **45**, Lowerleaflet **45**
     - **Sterols → CHL1**: Upperleaflet **19**, Lowerleaflet **19**
   - Click **Show the system info**. Check that it reports 64 + 64 molecules and an XY
     size close to that of `Step3`.
3. Continue with the default **replacement** packing method.
4. **Ions**:
   - Add **NaCl** at **0.15 M**.
   - Ion placing method: **Distance** (or Monte-Carlo, but use whichever was used for the
     other systems).
   - Neutralise: yes.
5. **Assemble**, using the defaults.
6. **Generate inputs**:
   - Force field: **CHARMM36m**.
   - Input files: **NAMD** only.
   - Ensemble: **NPT**.
   - Temperature: **303.15 K**.
7. Download **`charmm-gui.tgz`**. Keep it in `Zips/` as `charmm-CHOL.tgz`, as for the
   other systems.

Each step of the builder can take several minutes on the server.

---

## 4. Put it in the project

```bash
cd "/mnt/c/Users/Usuario/Documents/Arnau/Uni/4rt/SIMCOM/Github/Projecte Turri"
mkdir -p charmm-CHOL
tar -xzf Zips/charmm-CHOL.tgz -C charmm-CHOL        # -> charmm-CHOL/charmm-gui-XXXXXXXXXX/
```

The `namd` folder must stay inside its `charmm-gui-XXXXXXXXXX` folder, because
`step6.1_equilibration.inp` reads `../step5_assembly.str`.

**Match the production settings to the other systems.** CHARMM-GUI writes
`dcdfreq 50000` (only 10 frames per ns). Compare the file with the one you already use:

```bash
diff charmm-ORG/charmm-gui-9562151784/namd/step7_production.inp \
     charmm-CHOL/charmm-gui-*/namd/step7_production.inp
```

Make `dcdfreq`, `xstFreq`, `outputEnergies`, `restartfreq`, `numsteps` and `run` equal
to the ORG file. These are the values in the ORG file:

```
dcdfreq                 2500;
xstFreq                 2500;
outputEnergies          2500;
restartfreq             5000;
numsteps                500000;
run                     500000;             # 1ns
```

Only those lines should differ. The force-field and parameter lines must not.

---

## 5. Run it

All steps, 6.1 → 7, in WSL:

```bash
nohup bash run_namd.sh charmm-CHOL/charmm-gui-*/namd > run_chol.log 2>&1 &
tail -f run_chol.log
```

It takes about the same time as ORG (≈ 4 h for 6.1 → 7, 1 ns of production).

**Recommended: make it longer.** Cholesterol mixes slowly. It starts from CHARMM-GUI's
random placement, so 1 ns mostly shows that starting arrangement. To use
`extend_production.sh`, add the system once to the `SYSTEMS` table and to `ORDER` at the
top of the script:

```bash
    [CHOL]="charmm-CHOL/charmm-gui-XXXXXXXXXX/namd"
...
ORDER=(N64 ORG N192 T283 T323 CHOL)
```

Then:

```bash
nohup bash extend_production.sh -t 9 -s CHOL > extend_chol.log 2>&1 &
```

For a fair comparison, extend `ORG` (Step3) by the same amount.

---

## 6. Analyse it

1. **Register the run.** In `Plots/run_analysis.py`, add one line to `RUNS`:
   ```python
   "Q3_CHOL": "charmm-CHOL/charmm-gui-*/namd",       # 90 DMPC + 38 CHL1, 303.15 K
   ```
2. **Run the analysis** from PowerShell: `.\Plots\rerun_analysis.ps1 -Only Q3_CHOL`
   (add `Step3` to compare both with the same settings).

   Without extra work this gives:
   - **energy, temperature and pressure**, as for the other systems
   - **area per molecule**: `run_analysis.py` already counts cholesterol (`CHL1`/`O3`)
     as a membrane molecule, so this is box area ÷ (DMPC + CHL1 per leaflet), the usual
     definition for mixed bilayers. Pure-DMPC systems are unaffected.
   - **all 7 g(r)/N(r) pairs**: N and P exist only in DMPC, so these are DMPC headgroup–ion
     functions, directly comparable with `Step3`
   - **water hydrogen bonds per water**
3. **Optional extra g(r) pairs** for the cholesterol hydroxyl. Add them to `PAIRS` in
   `Plots/vmd_analysis.tcl`. Select by name rather than by atom type, so there's no need
   to look the type up:
   ```tcl
       O3_Ow  {resname CHL1 and name O3}  {type OT}
       O3_Na  {resname CHL1 and name O3}  {type SOD}
   ```
   (The first pair is the hydration of the cholesterol OH. Do not put `;#` comments inside
   the `PAIRS { … }` block: it is a list, and a comment there would become list entries.)
   Pairs whose selection is empty are skipped automatically, so this does not break the
   DMPC-only systems.
4. **Bilayer thickness** (recommended, because it shows the condensing effect best). It is
   the mean z of the upper-leaflet P minus the mean z of the lower-leaflet P. Paste this in
   the VMD Tk console with the trajectory loaded:
   ```tcl
   set up [atomselect top "name P and z > 0"]
   set lo [atomselect top "name P and z < 0"]
   set f [open thickness.dat w]
   for {set i 0} {$i < [molinfo top get numframes]} {incr i} {
       $up frame $i; $lo frame $i
       puts $f "$i [expr {[lindex [measure center $up] 2] - [lindex [measure center $lo] 2]}]"
   }
   close $f
   ```
   The leaflet selection uses the starting z, which is fine because the bilayer stays
   centred at z ≈ 0. Do the same for `Step3`.
5. **Tail order (optional)**: the order parameter S_CD can be computed with the
   **MEMBPLUGIN** VMD plugin. It shows the ordering effect most clearly, but it is extra
   work.

---

## 7. What to expect and compare

| Quantity | Pure DMPC (Step3) | DMPC + 30 % CHL1 | Why |
|---|---|---|---|
| Area per molecule | ≈ 60 Å² | **clearly smaller** (≈ 40–45 Å² per molecule) | cholesterol is small and packs into the gaps between tails (condensing) |
| P–P thickness | ≈ 35–36 Å | **larger** (several Å) | ordered tails are more extended |
| Tail order S_CD | low (fluid) | **higher** (liquid-ordered) | the rigid steroid rings restrict tail motion |
| Water H-bonds per water | your value | similar or slightly higher | less water inside the more compact headgroup region |
| Na⁺–P / Na⁺–N g(r), N(r) | your value | changed peak heights and coordination | headgroups are spaced further apart (cholesterol in between), which changes ion binding |
| Total energy | – | not comparable | different molecules; do not compare absolute energies |

The literature values above are approximate. Compare against the Jurkiewicz et al.
reference from the brief, or other DMPC/cholesterol MD papers, for exact numbers.

**Explaining the results.** The brief's central theme is atomic electric forces:
- Cholesterol only has a small polar OH group at the interface, so it dilutes the
  zwitterionic P⁻/N⁺ headgroups.
- The charge density of the headgroups changes, and so does where Na⁺ (attracted to
  phosphate oxygens) and Cl⁻ (attracted to choline N⁺) sit.
- Cholesterol's OH makes hydrogen bonds with water and with DMPC's carbonyl and phosphate
  oxygens, anchoring it at the interface.

---

## 8. Pitfalls to mention in the report

- **Timescale**: cholesterol flip-flop between leaflets and full lateral mixing take much
  longer than ns. The leaflet composition stays as built. Say that the run samples local
  structure, not long-time equilibrium of the mixture.
- **Area definition**: state that the area is per molecule (DMPC + CHL1). Area per DMPC
  would be larger.
- **Same settings**: use the same run length, frame spacing and analysis options for Q3
  and Step3, otherwise the g(r) noise levels differ.
- **Statistics**: with 17 or so ions, give the ion g(r) and N(r) values with their
  uncertainty. Extending both runs (section 5) is the best way to reduce it.
