# Project notes: Monte Carlo simulation of solid Ar

Running log of the project: plan, decisions, every code change and why it was made,
validations and pending work. Newest steps go at the end of section 4.

---

## 1. Assignment and scope

Assignment: [report/project_MC-solid-Ar.pdf](report/project_MC-solid-Ar.pdf)

- MC (N,V,T) code for Lennard-Jones (LJ) atoms, **N = 500**, U(r) = 4ε[(σ/r)¹² − (σ/r)⁶]
- Initial configuration: **fcc lattice** (4 superposed simple-cubic lattices)
- **ρ\* = 1.1**, T\* = 1.0, then T\* = 2, 3, 4. Compute U\*, P\*, g(r), S(k)
- Ar: m = 39.948 u, ε/k_B = 119.8 K, σ = 3.405 Å
- Questions:
  1. Metropolis algorithm and the hypotheses behind it
  2. Reduced units, and T\*, ρ\*, U\*, P\* converted to real units
  3. How Δ (trial-move size) was fixed
  4. Qualitative and quantitative changes in g(r) and S(k) when heating

**Extras chosen** (beyond the assignment):

- **Extra 1, translational order parameter** Φ = ⟨|ρ(G₁₁₁)|⟩/N. Equals 1 in a perfect crystal and
  about 0.04 in a liquid (see 5.3). Used to detect melting.
- **Extra 3, Debye–Waller check**: Bragg peaks S(G)/N ≈ exp(−G²⟨u²⟩/3). Fit ⟨u²⟩ from
  ln S(G)/N vs G².
- **Extra 5, fine temperature scan, heating and cooling**: T\* from about 0.5 to 4 in steps of about 0.25,
  heating from the fcc crystal and cooling from the melted liquid. U(T), P(T) and Φ(T) should show the
  jump at melting and a hysteresis loop (superheating vs supercooling in a small NVT box).

---

## 2. Reuse from P3 (`P3/report/code/mcnvt.f90`)

Kept unchanged because it was already validated in P3: `lj`, `eneri`, `energy`, `mcmove`
(Metropolis, single-atom moves, minimum image), `sample` (U, virial P, g(r) histogram,
energy-drift check), `stats` (block-averaged error of the mean), Δ tuning towards 50 %
acceptance during equilibration (frozen in production), tail corrections, `mc-summary.dat`.

Also reused: the workflow (one folder per run, notebook → figures → LaTeX), the report template
and logos, and text for Questions 1 and 2 from the P3 report.

---

## 3. Folder layout and workflow

```
PROJECT/
  NOTES.md                this file
  simulation/
    mcsolid.f90           MC code (started as an exact copy of P3 mcnvt.f90)
    mc-solid.data         input template
    mcsolid.exe           compiled with: gfortran -O2 -Wall -fcheck=all -o mcsolid.exe mcsolid.f90
    checks/               independent Python validation scripts (see section 5)
    run_all.py            overnight driver: all heating / melt / quench / chain runs (section 4, Step 5)
    runs/                 run_all.py output: heat/TX.XX, melt/T6.00, quench/TX.XX, chain/NN_TX.XX,
                          run_all.log (master log), run_config.json (all parameters, git commit, exe hash)
  report/
    project_MC-solid-Ar.pdf
    images/               UPC/EF logos (from P3)
    figures/              PDFs exported by the notebook
    code/                 final code copy for the appendix (filled at the end)
```

Workflow rule: plots go into the notebook (`report/plots_project.ipynb`) first, then into the LaTeX report.

### Input file `mc-solid.data`

```
ncycl nsamp nequil      MC moves in production, U/P/g(r) every nsamp moves, equilibration moves
natoms                  must be 4 n^3 (108, 256, 500, 864, ...)
tref                    T*
sigma, epsil            3.405 (A), 119.8 (K)  -- only used to write newconf.data in A
deltax                  initial Delta* (tuned during equilibration)
rho                     rho*
iseed                   random seed (reproducibility)
nsampk kmax             S(k)/Phi every nsampk moves, |k| <= kmax (1/sigma)   [new line in the project]
istart                  0 = perfect fcc lattice, 1 = read oldconf.data (A)    [new line in the project]
```

Checks at start-up (the program stops with ERROR): N ≠ 4n³, T\* ≤ 0, ρ\* ≤ 0, `ncycl` not a multiple
of `nsampk`, 100·N not a multiple of `nsampk`, `istart` not 0/1, `oldconf.data` box ≠ (N/ρ\*)^(1/3).
**gfortran `stop 'ERROR…'` exits with code 0**, so success is detected by the final `Phi , sigma` line in stdout.

Note: one "cycle" = one trial move of one random atom; 1 sweep = N = 500 moves.

### Output files (per run folder)

| file | content |
|---|---|
| `energy-mc_TX.XX.dat` | move index, U\*/N (with tail) |
| `pressure-mc_TX.XX.dat` | move index, P\* (with tail) |
| `rdf-mc_TX.XX.dat` | r\*, g(r) (200 bins up to L/2) |
| `sk-mc_TX.XX.dat` | k\*, S(k), number of k vectors in the shell |
| `sk-lattice.dat` | the same for the perfect lattice (T\* = 0 reference), only if `istart = 0` |
| `sk-initial.dat` | the same for the restart configuration, only if `istart = 1` |
| `equil-mc_TX.XX.dat` | equilibration log every `nsampk` moves: move, U\*/N, Φ, Δ\*, acceptance in the current 100-sweep window (first line = initial configuration, acc = −1) |
| `bragg-mc_TX.XX.dat` | h²+k²+l², G\*, S(G)/N, σ, error of the mean, number of vectors |
| `order-mc_TX.XX.dat` | move index, Φ |
| `mc-summary.dat` | one line per run: parameters, U, P, Φ with σ and errors |
| `newconf.data` | last configuration (Å) + box length |

---

## 4. Code log (what changed vs P3 and why)

### Step 0: setup

- Created the folder layout above and copied P3 `mcnvt.f90` to `simulation/mcsolid.f90` **unchanged first**,
  so every later change is a clean diff against validated code:
  `git diff --no-index P3/report/code/mcnvt.f90 PROJECT/simulation/mcsolid.f90`

### Step 1: perfect fcc lattice as the initial configuration

| Change | Why |
|---|---|
| New subroutine `fcc_lattice(natoms, rho, r, boxlength, ncell)`: 4 simple-cubic lattices of side a shifted by (0,0,0), (½,½,0), (½,0,½), (0,½,½)·a. 4 atoms per cube, so ρ\* = 4/a³ and a = (4/ρ\*)^(1/3); L = ncell·a | The project needs a solid starting from fcc sites (PDF hint). P3 read a liquid configuration from MD, which would never crystallise by itself. |
| Stops if N ≠ 4n³ | A crystal that does not fill the box is not periodic: it gives defects and silently wrong results. A crash is better. |
| Removed reading `leap-conf.data`, the `reduced` subroutine, the density rescaling and the "ρ ≤ 0 → use the file's density" fallback | The lattice is built directly in σ units at the requested ρ\*. No hidden default for ρ\*. |
| `r(3,1000)` → allocatable `r(3,natoms)`; subroutines use `r(3,natoms)` | The fixed size would silently overflow for N > 1000 (finite-size runs). |
| Output files labelled by T (`*_TX.XX.dat`); T\* first column in `mc-summary.dat` | The scan is in T at fixed ρ (P3 scanned ρ at fixed T). |
| Stops if T\* ≤ 0 or ρ\* ≤ 0 | Fail loudly on unphysical input. |
| Prints U\*/N of the perfect lattice before any move | Validation hook (see 5.1). |

Bug found while compiling: the program was renamed but not its `end program` line. This was fixed.

### Step 2: structure factor S(k), Bragg peaks S(G), order parameter Φ

Definitions: ρ(**k**) = Σⱼ exp(i**k**·**r**ⱼ),  S(k) = ⟨|ρ(k)|²⟩/N,
S(G) = S at fcc reciprocal-lattice vectors, Φ = ⟨|ρ(G₁₁₁)|⟩/N.

| Change | Why |
|---|---|
| New input line `nsampk kmax` | S(k) is expensive, so it is sampled less often than U and P. Both values are recorded in the input file. Stops if `ncycl` is not a multiple of `nsampk` (array sizing). |
| New subroutine `kvectors`: **k** = (2π/L)(nₓ,n_y,n_z), integer n, \|n\|² ≤ nmax², k = 0 excluded, **half space only** | Only these k are compatible with periodic boundaries. S(−k) = S(k) for real positions, so the half space halves the cost. |
| Shells labelled by the integer `kn2` = n² (no histogram bins) | All vectors with the same n² have exactly the same \|k\|, so the averaging is exact and needs no bin width. |
| Bragg vectors tagged with `km2` = h²+k²+l² when **n** = ncell·(h,k,l), h,k,l all odd or all even | Since L = 5a, the fcc reciprocal-lattice vectors G = (2π/a)(h,k,l) lie exactly on the box k grid. `fcc_lattice` now returns `ncell` for this. |
| New subroutine `sample_sk` returns the S(k) shell averages, S(G) per {hkl} family, and Φ (average over the 4 half-space (111) vectors) | One sum ρ(k) gives everything needed for Question 4 and extras 1 and 3. |
| exp(i**k**·**r**) = eₓ(nₓ)·e_y(n_y)·e_z(n_z), 1D factors computed once per atom | Only 2 complex multiplications per atom per k vector, no exponential inside the k loop. |
| Φ uses \|ρ(G)\|, not its phase | Single-atom MC moves let the whole crystal drift slowly. That changes only the phase of ρ(G), so \|ρ\| is unaffected. |
| New subroutine `write_sk` | Writes k\*, S(k), number of vectors. |
| Before the first move: S(k) of the perfect lattice → `sk-lattice.dat`, prints Φ, S(111)/N, S(200)/N | T\* = 0 reference for the plots, plus a built-in check (all must be 1). |
| Production: every `nsampk` moves accumulate S(k), store the S(G)/N series per family and Φ; Φ written to `order-mc_T*.dat` | Time series for equilibration checks and block errors. |
| End of run: `sk-mc_T*.dat`, `bragg-mc_T*.dat` (σ and block error from `stats`), Φ ± error to screen and to `mc-summary.dat` (3 new columns) | Same error analysis as U and P. |

Bugs found in testing:
- The Bragg output format had 5 reals for 4 values. Fixed.
- A runtime warning about an array temporary came from `sfam_series(family, sample)`: the slice for one family is not contiguous in memory (Fortran stores by column). Swapped to `sfam_series(sample, family)`.

**Choice k_max = 20 σ⁻¹** → nmax = 24, 28,888 half-space vectors. It covers the liquid S(k) peaks and
8 Bragg families, (111) to (420), for the Debye–Waller fit. Suggested `nsampk = 5000` (every 10 sweeps).

*(Session 2, 2026-11-30)*

### Step 3: equilibration log

| Change | Why |
|---|---|
| New file `equil-mc_TX.XX.dat`, written every `nsampk` moves during equilibration: move, U\*/N, Φ, Δ\*, acceptance of the current Δ window. Line 0 = initial configuration | Before this, nothing was recorded during equilibration (P3 only sampled in production), so we could not see the relaxation away from the crystal or how Δ converges, which is Question 3. |
| U from the running `epot` (kept up to date by `mcmove`) | No extra O(N²) energy calculation. |
| Φ from `sample_sk` (about 26 ms every 10 sweeps) | Detects melting during equilibration (superheated crystals can melt late). |
| Acceptance written **before** the Δ adjustment | At an adjustment step the line shows the acceptance of the whole 100-sweep window produced by the Δ shown on that line. |
| `nadjust = 100·N` now set right after reading the input; stops if it is not a multiple of `nsampk` | Each Δ window then contains a whole number of log lines. |

### Step 4: restart from a saved configuration (`istart`)

| Change | Why |
|---|---|
| New input line 9 `istart`: 0 = fcc (as before), 1 = new subroutine `read_conf` reads `oldconf.data` | The quench and chain runs (extra 5) must start from a liquid or from the previous temperature. |
| `read_conf` reads the `newconf.data` format (N lines x y z in Å, then L in Å), converts to σ units, applies `pbc` | A previous run's `newconf.data` can be copied as `oldconf.data` with no conversion step. |
| Stops if L ≠ (N/ρ\*)^(1/3) (relative tolerance 1e-8) or N ≠ 4n³ | Fixed-density restarts only. A wrong file would otherwise silently change ρ\*. `ncell` is still needed to find the Bragg vectors (the box is still 5 fcc cells wide). |
| Initial S(k) written to `sk-initial.dat` when restarting (`sk-lattice.dat` only for fcc); printed labels changed from "perfect fcc" to "initial configuration" | The initial configuration is no longer always the perfect lattice. |

**Caveat for the cooling branch:** if a liquid recrystallises, the new crystal might not be aligned with the box
axes, or might contain defects. Φ only looks at the (111) vectors of the *original* orientation, so a misaligned
crystal could show a low Φ. In a box only 5 cells wide the commensurate orientation is strongly favoured, but always
check U and P too, not only Φ.

### Step 5: overnight driver `run_all.py` (decisions taken with the user)

Protocol (user choice: "quenches + 14-T chain", "dense grid near melting"):

| Branch | Folder | Start | Temperatures | Length (moves) |
|---|---|---|---|---|
| heating | `heat/TX.XX` | perfect fcc (`istart = 0`) | 24-T grid | 5e6 equil + 2e7 prod (1e4 + 4e4 sweeps) |
| melt | `melt/T6.00` | perfect fcc | T\* = 6 | 4e6 + 1e6 |
| quench | `quench/TX.XX` | the T\* = 6 liquid (`melt/T6.00/newconf.data`) | 24-T grid | 5e6 + 2e7 |
| cooling chain | `chain/NN_TX.XX` | previous step's `newconf.data` (step 01 from the melt) | 4.0, 3.5, 3.0, 2.8, 2.6, 2.4, 2.2, 2.0, 1.8, 1.6, 1.4, 1.2, 1.0, 0.5 | 2e6 + 1e7 |

24-T grid = 0.5, 0.75, 1.0, 1.25, 1.5, 1.6…3.0 (step 0.1), 3.25, 3.5, 3.75, 4.0. `heat/` T\* = 1, 2, 3, 4 are the
assignment's runs. Seeds: heat 10000+i, quench 20000+i, chain 30000+i, melt 40000 (all different).

Why the chain has 14 points (not 24) and shorter runs: it is serial (each step needs the previous one), so it is the
critical path. Each step starts from an equilibrated neighbour only 0.2–0.5 away in T, so it needs less equilibration.

Design of the script:

| Feature | Why |
|---|---|
| All parameters in one block at the top, copied to `runs/run_config.json` with git commit, dirty flag and SHA-256 of `mcsolid.exe` | Reproducibility: tomorrow we know exactly what ran. |
| Dedicated thread: melt → check ⟨Φ⟩ < 0.1 → chain; pool of 17 workers: 24 heating runs, then 24 quench runs once the melt is confirmed | The chain is the longest dependency path, so it must not wait behind the pool queue. Quenching a crystal by mistake is prevented. |
| A run is "done" only if `run.log` has the final `Phi , sigma` line | gfortran `stop` exits with code 0. A failed run is reported, never silently accepted. A failed chain step stops the chain. |
| Resume: a run is skipped only if it is done **and** its `mc-solid.data` equals the input the script would write now; otherwise its folder is wiped and rerun | Safe relaunch after an interruption. Stale runs with old parameters are never reused, and `mc-summary.dat` is appended to, so it must not mix runs. |
| `SetThreadExecutionState` | Windows should not go to sleep while the script runs. |
| `--test`: same schedule, tiny runs (1e5 + 5e4), but the melt at full length → `runs_test/` | Full rehearsal including the liquid check. |

Rehearsal story (worth telling in the report: a check that caught a real problem):
1. First `--test` with a short melt (300 sweeps at T\* = 6): ⟨Φ⟩ = 0.44, **not melted**. The script refused to
   start the quench and chain runs. Φ was falling steadily (1 → 0.50 in 200 sweeps); Δ started at 0.1 and can only grow ×1.5
   per 100 sweeps.
2. Melt lengthened to 4e6 + 1e6 moves. Resume logic tightened (it had reused the old melt because only "finished"
   was checked, not the parameters).
3. Second `--test`: 24 heating runs skipped (resume works), melt ⟨Φ⟩ = 0.053, then 24 quench + 14 chain runs OK. Chain
   links verified with `cmp` (each `oldconf.data` = previous `newconf.data`), and all quench runs start from the melt.

---

## 5. Validations done

### 5.1 fcc lattice and energy (`checks/check_fcc.py`, independent direct lattice sum, no PBC code)

| Quantity | Fortran | Independent |
|---|---|---|
| a\* | 1.53776 | 1.53776 |
| r_nn\* = a/√2, number of nearest neighbours | 1.08736 | 1.08736, 12 |
| L\* = 5a, r_c\* = L/2 | 7.6888, 3.8444 | |
| U\*/N truncated at r_c | −8.436868 | −8.436868 |
| U\*/N + tail | −8.599041 | −8.599042 |
| U\*/N infinite lattice, 2[A₁₂ r_nn⁻¹² − A₆ r_nn⁻⁶], A₁₂ = 12.13188, A₆ = 14.45392 | | −8.6081 |

**Report point:** truncated + tail differs from the exact infinite-crystal energy by **+0.009 (0.1 %)**.
The tail correction assumes g(r) = 1 beyond r_c, which is true for a liquid but not for a crystal (still discrete
shells at r_c). It should matter less at T\* = 3–4 once the system has melted.
(Note: the script's own A₆ sum gives 14.448 because r⁻⁶ converges slowly within the summed cells.
Use the literature value.)

### 5.2 S(k), Bragg peaks, Φ (`checks/check_sk.py <run_dir>`, numpy, full k sphere)

Test run: 5000 moves, `nsampk = 5000`, so S(k) is sampled exactly once, on the final configuration,
and can be compared with `newconf.data`.

| Check | Expected | Result |
|---|---|---|
| Perfect lattice: Φ, S(111)/N, S(200)/N | 1 | 1.000000 |
| Perfect lattice: S(k) away from the Bragg peaks | 0 | about 1e-28 (rounding) |
| Thermal configuration: S(k) shells vs numpy | identical | max diff 5e-6 on S up to 87 (7 significant digits, limited by the output) |
| Bragg families, Φ vs numpy | identical | agree to 7–8 digits; vector counts × 2 = full sphere |

### 5.3 Early physics hints (10 sweeps only, NOT equilibrated, do not quote as results)

- Bragg peaks already follow Debye–Waller: −ln(S/N)/G² = 0.00210 for both (111) and (420),
  so ⟨u²⟩ ≈ 0.0063 σ². Extra 3 looks promising.
- Φ in a liquid does not go to 0. With random phases, |ρ|/N has a Rayleigh distribution with mean
  √π/(2√N) ≈ **0.040** for N = 500. That is the "melted" baseline.

### 5.4 Session 2 checks (equilibration log, restart, driver)

| Check | Result |
|---|---|
| Regression: same input and seed as session 1 (`istart = 0`, `nequil = 0`) | U = −7.83678, P = 6.06954, Φ = 0.94886, **identical** to before the changes |
| Restart continuity: run 2 starts from run 1's `newconf.data` | initial U\*/N = −7.511082 = last U sample of run 1; Φ = 0.948859 and S(111)/N = 0.900339 identical |
| Error paths | `istart = 2` and an `oldconf.data` with a box for ρ\* = 1.2 both stop with ERROR |
| Equilibration log, T\* = 1, 200 sweeps | works; Δ adjusted 0.1 → 0.117 (acceptance 58 % → 51 %) |
| Driver rehearsal | see Step 5 |

### 5.5 Early physics observations (short runs, not final results)

- **T\* = 1 relaxes fast:** U goes from −8.60 (lattice) to a plateau of about −7.2 in about 25 sweeps. Harmonic estimate:
  −8.60 + 1.5·1 = −7.10, so it is close (the difference may be anharmonicity; check with the long runs).
- **Superheating:** after only 300 sweeps, heating runs at T\* = 3 and 4 were still crystalline (Φ = 0.74, 0.64), even though
  the liquid is expected above about 2.6. The long equilibration (1e4 sweeps) is needed.
- **Melt at T\* = 6:** the crystal is gone within 1000 sweeps (U −8.6 → about −0.3, Φ about 0.03–0.07), then a flat plateau
  up to 8000 sweeps. Δ converges to **0.196** at 50 % acceptance (vs about 0.12 in the T\* = 1 crystal: more room to move in a liquid).

---

## 6. Performance (measured)

- About 4×10⁻⁵ s per MC move including U/P/g(r) every sweep (50,000 moves in 2.1 s), so **10⁷ moves ≈ 7 min**.
- One S(k) sample (k_max = 20) ≈ **26 ms**, about one sweep. Every 10 sweeps adds about 13 %.
- Pilot estimate (10⁶ equilibration + 10⁷ production + 2000 S(k) samples): **about 8–9 min**.
- The PC has **20 logical cores**. Runs are single-threaded and independent, so temperatures run in parallel
  (T\* = 1–4 in about 10 min, heating + cooling scan of about 30 runs in about 20–30 min).
- Session 2 measurement: the melt run alone took 235 s for 5e6 moves, so about 4.7e-5 s/move including the log.
  **Overnight estimate:** full run (2.5e7 moves) about 20 min alone, about 30–40 min with 18 processes at once, so heat + quench
  (48 runs on 17 workers) takes about 2 h. Chain: melt about 4 min + 14 × 1.2e7 moves, about 3–4 h. **Total about 3.5–4.5 h.**
- Disk: about 3 MB per full run (U and P traces every sweep), so about 200 MB for `runs/`. **Decide whether to commit
  the raw traces** (P3 committed its runs, but this is about 10× more) or only summaries and figures.

---

## 7. Key numbers for the analysis and report

**Lattice at ρ\* = 1.1:** a\* = 1.53776, 2π/a = 4.08593 σ⁻¹, box k spacing dk = 2π/L = 0.81719 σ⁻¹.

Ideal fcc neighbour shells, r = r_nn√m (mark them on g(r)):

| m | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| r\* | 1.0874 | 1.5378 | 1.8834 | 2.1747 | 2.4314 | 2.6635 |
| neighbours | 12 | 6 | 24 | 12 | 24 | 8 |

Bragg peaks, G = (2π/a)√(h²+k²+l²):

| hkl | 111 | 200 | 220 | 311 | 222 | 400 | 331 | 420 |
|---|---|---|---|---|---|---|---|---|
| G\* | 7.077 | 8.172 | 11.557 | 13.551 | 14.154 | 16.344 | 17.810 | 18.273 |

**Real units (Question 2):**
- ε = 1.654×10⁻²¹ J = 0.996 kJ/mol
- Temperature unit ε/k_B = 119.8 K, so T\* = 1, 2, 3, 4 → **119.8, 239.6, 359.4, 479.2 K**
- Pressure unit ε/σ³ = **41.90 MPa**
- ρ\* = 1.1 → n = 2.786×10²⁸ m⁻³ → **1848 kg/m³ (1.85 g/cm³)**. That is denser than solid Ar at ambient
  pressure (about 1.6–1.7 g/cm³), so this is a compressed solid.
- U\*: multiply by ε (per atom) or 0.996 kJ/mol.

**Expected phase behaviour at ρ\* = 1.1** (my interpolation of the Hansen–Verlet 1969 freezing/melting data;
**verify against the papers before writing it in the report**):
- solid up to about T\* ≈ 1.9
- solid–liquid coexistence about 1.9–2.6
- liquid above about 2.6

So T\* = 1 is crystal, T\* = 2 is near or inside coexistence (the interesting case), and T\* = 3 and 4 are fluid
(consistent with the reference g(r) in the PDF). An NVT box started from fcc may **superheat**, staying
crystalline above melting, which is what extra 5's hysteresis loop shows.

**Harmonic-solid check (for U(T)):** at low T, U/N ≈ U_lattice + (3/2)T\* with U_lattice ≈ −8.60
(equipartition of the potential energy). Deviations measure anharmonicity.

---

## 8. Roadmap

| Step | Type | Content | Status |
|---|---|---|---|
| 0 | setup | folder layout, copy of P3 code | ✅ |
| 1 | code | fcc lattice + energy check | ✅ |
| 2 | code | S(k), Bragg peaks, Φ + numpy check | ✅ |
| 3 | code | equilibration log (replaces the separate pilot: every run now records its own equilibration) | ✅ |
| 4 | code | restart from a saved configuration (`istart`) | ✅ |
| 5 | driver | `run_all.py` + full rehearsal | ✅ |
| 6 | production | **overnight `python run_all.py`**: heat (24 T), melt, quench (24 T), chain (14 T) | **next (tonight)** |
| 7 | checks | equilibration and run length from the real runs (traces, block-error plateau), Δ (Q3) | todo |
| 8 | analysis | `plots_project.ipynb`: T\* = 1–4 g(r), S(k), U, P; Φ(T) and hysteresis; Debye–Waller fit; real units (Q2); S(k) direct vs FT of g(r) | todo |
| 9 | report | LaTeX, Questions 1–4 | todo |

### Tonight: how to launch

1. (Recommended) commit the code first, so `run_config.json` records a clean git commit (`git_dirty = false`).
2. Plug in the laptop. The script prevents sleep, but closing the lid may still suspend depending on the Windows lid setting.
3. In a terminal (PowerShell or Git Bash), from `PROJECT/simulation`: `python run_all.py`
   and leave the window open. Progress goes to the screen and to `runs/run_all.log`.
4. If it is interrupted: run the same command again. Finished runs are skipped.

### Tomorrow: what to check first

1. End of `runs/run_all.log`: `=== all runs finished OK ===`, or the list of errors.
2. `melt OK: <Phi> = …`, which should be about 0.04–0.06.
3. Equilibration traces (`equil-mc_*.dat`) near melting (heat T\* 1.8–3.0): did Φ collapse **during** equilibration
   (fine) or during production (then the production average mixes crystal and liquid, and that run needs a longer equilibration)?
   Same check for `order-mc_*.dat` in production.
4. Block-error plateau for U and P at T\* = 1–4 (production length adequate?).
5. Then start `report/plots_project.ipynb` (notebook first, then the report).

### Ideas and discussion points for the report

- Tail-correction error in a crystal (+0.009, section 5.1)
- Φ baseline 0.04 in a liquid, not 0 (section 5.3)
- S(k) from the direct k sum vs Fourier transform of g(r): truncation artefacts because g(r) only reaches L/2
- First-peak height and width of g(r), first minimum, coordination number (12 for the first fcc shell)
- Bragg peak heights vs T, main S(k) peak vs the Hansen–Verlet freezing value S(k_max) ≈ 2.85
- Superheating and hysteresis in a small periodic NVT box
- Independent quench vs sequential cooling chain: where does the liquid recrystallise in each protocol?
- Δ depends on the phase (about 0.12 in the T\* = 1 crystal, about 0.20 in the T\* = 6 liquid), which is part of the Q3 answer
- The rehearsal's failed melt check (section 4, Step 5) as an example of validating a workflow

### References to look up

- Hansen & Verlet, Phys. Rev. 184, 151 (1969): LJ phase transitions, freezing criterion
- Agrawal & Kofke, Mol. Phys. 85, 43 (1995): LJ solid–fluid coexistence
- van der Hoef, J. Chem. Phys. 113, 8142 (2000): free energy and EOS of the LJ solid
- Johnson, Zollweg & Gubbins, Mol. Phys. 78, 591 (1993): LJ fluid EOS (already used in P3; for T\* = 3, 4)
