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

### 5.6 Overnight run (session 3, 2026-12-01): first look

**Run:** started 2026-11-30 19:13:11, `=== all runs finished OK ===` at 23:54:24 (4 h 41 min). 63 runs (24 heat +
1 melt + 24 quench + 14 chain), 189 MB in `runs/`. The heat + quench pool finished at 22:30; the serial chain set the
total time. **Melt OK: ⟨Φ⟩ = 0.0527.** Δ ended at 50 ± 1 % acceptance in every run except heat T2.80 (47 %, which
melted during production).

**Heating (from fcc):**
- Crystal (Φ 0.95 → 0.72) up to **T\* = 2.7**.
- **T\* = 2.8 melted during production** (Φ 0.73 → 0.03 after about 1/4 of the run, σ_Φ = 0.26). That run mixes
  crystal and liquid, so it **cannot be quoted as an equilibrium average**; use it as a time-series figure of melting.
- **T\* = 2.9 melted near the end of equilibration** (the log shows Φ 0.64 → 0.08), so its production is clean liquid.
- T\* ≥ 3.0 liquid (Φ ≈ 0.06, the finite-N liquid level).
- **Superheating:** the crystal survives up to 2.7, above the expected melting T\* ≈ 2.6 (to be verified in the literature).
- The jump in U at melting is 2.7 → 2.9: −4.98 → −3.50 (latent heat ≈ 1.5ε per atom). For P it is 23.6 → 31.8.

**Quench (T\* = 6 liquid dropped directly to T) and chain (cooled step by step):**
- They agree with each other and with heating above 2.9 (for example T\* = 4: U = −2.217, −2.233, −2.218), which is a
  good consistency check of the liquid branch.
- The liquid **supercools** down to T\* ≈ 1.2–1.4. Between 2.7 and about 1.4 the liquid and crystal branches coexist at the
  same T, and that is the **hysteresis loop (extra 5)**.
- **Chain crystallised at T\* = 1.0** (U drifted −6.15 → −6.6 during equilibration), and T\* = 0.5 is a crystal with
  U = −7.601 (vs −7.887 for heating, so it is a defective or strained crystal).
- **Quench T\* = 1.0 crystallised during production** (U error 0.08), so it is not an equilibrium average.
- **Quench T\* = 0.5 and 0.75** are stuck in a disordered, partially ordered state (U ≈ −7.15 and −6.71, between
  liquid and crystal). This is consistent with a glass or polycrystal: a deep quench freezes in disorder.

**Surprise: Φ misses crystals that are not aligned with the box.** Chain T\* = 0.5 has a crystal-like U but
Φ = 0.012, which is *below* the liquid level. Check with an independent, rotation-invariant measure on the final
configurations (numpy script in the session scratchpad: global Steinhardt Q6 over first-shell neighbours r < 1.47, and
the largest S(k)/N over all box vectors with |n_i| ≤ 12):

| run | Q6 | max S(k)/N | at n |
|---|---|---|---|
| heat T1.00 (fcc) | 0.444 | 0.828 | (−5, 5, −5) = box-aligned (111) |
| heat T2.70 | 0.297 | 0.549 | (−5, 5, −5) |
| heat T3.00 (liquid) | 0.028 | 0.029 | random |
| melt T6.00 | 0.025 | 0.032 | random |
| chain T1.00 | 0.359 | 0.716 | (−1, 5, 7) |
| chain T0.50 | 0.386 | **0.874** | **(−1, 5, 7)** |
| quench T1.00 | 0.371 | 0.683 | (−5, 1, 7) |
| quench T0.75 | 0.191 | 0.286 | (−6, −5, −4) |
| quench T0.50 | 0.288 | 0.268 | (−8, −2, −3) |

What this shows:
- n² = 1 + 25 + 49 = **75 = 3·5²**, exactly the |G₁₁₁| shell. The chain crystal is therefore a **good fcc crystal, rotated**:
  its (111) planes are not along the box diagonals. The periodic box only allows orientations whose reciprocal vectors
  lie on the box grid, and (1,5,7) is one of them.
- Φ, as defined (the 4 box-aligned G₁₁₁), is by construction blind to it. This is not a bug, but it is a limitation to
  explain in the report.
- Q6 of an ideal fcc crystal is 0.575, and thermal motion lowers it.
- The quench T\* = 0.5 and 0.75 runs have intermediate Q6 and no strong Bragg peak, which means a polycrystal or glass.

**Consequence for the analysis:** use an orientation-independent order measure for the cooling branch. The options are:
- (a) the largest S(k)/N on the n² = 75 shell (or over all k);
- (b) Q6.

Both can be computed from `newconf.data` (final configuration only). For a time series we would need either a new
output in the Fortran code, which means rerunning the cooling runs, or the S(k) shell n² = 75 from `sk-mc_*.dat`,
which is averaged over the 28 vectors of the shell. **Decision pending with the user.**

### 5.7 Step 7a: orientation-independent order (decision: analysis only, no Fortran change, no reruns)

**Decision (user, 2026-12-01): option 1.** Measure order from the final configuration of each run in Python. The
Fortran Φ stays as it is: it is still correct and has a time series for the heating branch. The cooling branch is
classified with the new measures.

**New files:**
- `simulation/analysis/order.py`: reader for `newconf.data`; `phi_box` (the Fortran Φ recomputed); `phi_max`; `q6`.
  Running `python analysis/order.py` writes `analysis/order_final.csv` (63 runs).
  - **φ_max** = max over the 28 vectors of the n² = 75 shell of |ρ(k)|/N. That shell has the length of |G₁₁₁|, and it
    contains the 4 aligned (5,5,5)-type vectors and the 24 (1,5,7)-type vectors. Same units as Φ.
  - **Q6** = global Steinhardt order, with neighbours at r\* < 1.40.
- `simulation/checks/check_order.py`: 23 checks, all pass.

**Why r_c = 1.40 for Q6:** the first minimum of g(r) in our runs goes from 1.317 (crystal at T\* = 0.5) to 1.43 (liquid).
I used one fixed value for every run, so Q6 values are comparable. It stays below the crystal's 2nd shell at 1.538.

**Key check, a perfect fcc crystal rotated inside the box.**
- It exists: B = rows (1,5,7), (1,−5,7), (7,−5,−1). All three have |n|² = 75 and pairwise dot ±25 (cos = 1/3, the
  angle between (111) directions), and |det B| = 500 sites.
- The real-space sites are x = L·B⁻¹·m.
- Result: Φ = 0.000 (blind), φ_max = 1.000, Q6 = 0.5745 (the same as the aligned crystal and the literature, 0.57452).
- So a perfect crystal really can sit rotated in a periodic box of this size, which is exactly what the chain produced.

**Other checks:**
- Perfect fcc gives Φ = φ_max = 1, Q6 = 0.57452, and 12 neighbours.
- Q6 is unchanged by random rotations.
- Random positions give φ_max = 0.087 (theory ≈ 0.08) and Q6 = 0.02.
- Python `phi_box(newconf)` = the Fortran last Φ to 1e-6 (4 runs), so the reader and the conventions are right.

**Results (final configurations):**

| state | Q6 | φ_max | examples |
|---|---|---|---|
| aligned crystal | 0.33–0.54 | 0.68–0.96 at (5,5,5)-type | heat T\* ≤ 2.7 |
| rotated crystal | 0.39–0.42 | 0.83–0.94 at (1,5,7)-type | chain T\* = 1.0 and 0.5, quench T\* = 1.0 |
| liquid | 0.02–0.07 | 0.10–0.19 | heat T\* ≥ 2.9, all quench ≥ 1.25, chain ≥ 1.4 |
| locally ordered, no single crystal | 0.20–0.32 | 0.14–0.30 | quench T\* = 0.5 and 0.75 (polycrystal or glass) |
| crystallising | 0.19 | 0.36 | chain T\* = 1.2 (a nucleus already growing) |

- The **liquid φ_max (≈ 0.13) is above the ideal-gas noise (0.087)**. That is expected: |k| = 7.08 is close to the main
  peak of the liquid S(k), and |ρ(k)|² ∝ S(k). **Checked:** liquid T\* = 3 has S(7.077) = 2.42 (`sk-mc_T3.00.dat`,
  n² = 75 shell), which predicts φ_max ≈ 0.087·√2.42 = 0.135, as measured. So the threshold for "crystal" should be φ_max > 0.3 or Q6 > 0.15, not the ideal-gas level.
- **Quench T\* = 0.5:** Q6 = 0.32 (atoms have crystal-like local environments) but φ_max = 0.14 (no box-wide Bragg peak).
  That is a polycrystal or glass: local order without long-range coherence. Good report material for "deep quench vs
  slow cooling": the slow chain gives a single crystal, the instant quench does not.
- **Heat T\* = 2.6** has lower Q6 and φ_max (0.29, 0.68) than 2.5 and 2.7, and its U error is 4× larger than its
  neighbours'. Possibly a partial melt that recrystallised. Look at its time series in the notebook.

### 5.8 Step 7b: stationarity, block errors, Δ, first notebook (`report/plots_project.ipynb`)

**New file `simulation/analysis/stats.py`** (self-test: `python analysis/stats.py`):
- `block_error`, `block_curve`.
- `drift_test`: splits the production U trace into 4 quarters. z = (spread of the quarter means) / (error of one quarter
  mean, from 20 blocks inside each quarter). A run is **not stationary if z > 6**.
- Checks:
  - an AR(1) process with a known exact error: block plateau 0.0153 vs exact 0.0158 (the naive estimate is 0.0036);
  - a step of 10 quarter-errors gives z = 12.5.
- **Lesson learned:** my first threshold (z > 5, 10 blocks, "P ≈ 3e-3 from normal theory") failed its own test. The
  quarter error from 10 blocks is itself noisy, which fattens the tail. The false-alarm rate was therefore **measured**
  on 4000 stationary series instead: P(z > 6) = 2.5e-4 with 20 blocks.

**Non-stationary runs (z > 6):** these averages are not equilibrium values. They are plotted as open markers.

| run | z | what happens |
|---|---|---|
| heat 2.80 | 89 | melts at about sweep 19,000, inside production |
| quench 1.00 | 110 | crystallises (rotated) |
| quench 0.50 | 41 | disordered solid, ageing |
| quench 0.75 | 22 | disordered solid, ageing |
| quench 1.25 | 13 | supercooled liquid, U slowly decreasing |
| chain 12_1.20 | 25 | crystallising |
| chain 13_1.00 | 31 | crystallising |
| chain 10_1.60 | 7.8 | U drops in the last quarter; still liquid at the end (Q6 = 0.05) |

- Several stationary liquid runs sit at z ≈ 4–5, more often than chance would give. That points to slow fluctuations
  (the same correlation tail as below), so their errors carry about 25 % uncertainty.
- **Heat 2.60 (z = 5.2):** its trace shows a bump in U at sweeps 17,000–22,000 with Φ dropping to about 0.62, then
  recovering. That is a partial melt that **recrystallised**, which explains its lower order and larger error. Good
  example of a metastable crystal near its stability limit.

**Melting traces (figure `melting_traces.pdf`):**
- T\* = 2.9 melts at about sweep 7,000 of equilibration, so its production is clean liquid.
- T\* = 2.8 melts at about sweep 19,000, inside production.
- In both cases melting takes about 1000–2000 sweeps once it starts: a waiting time for a liquid nucleus, then fast
  growth. **The superheating limit in this box and run length is T\* ≈ 2.75 ± 0.05.**

**Block errors (figure `block_errors.pdf`, question "is the production long enough?"):**
- T\* = 1 levels off at blocks of about 64 sweeps. For T\* = 2, 3, 4 the curve keeps rising up to about 10³ sweeps,
  because the U autocorrelation has a long, weak tail (ACF ≈ 0.04–0.14 at 100 sweeps).
- A Sokal-window τ_int (about 10–37 sweeps) therefore **underestimates** the error.
- The Fortran error (10 blocks × 4000 sweeps) is longer than the tail, so it is the correct value to quote. It is
  uncertain by about ±25 % because there are only 10 blocks.

| T\* | naive err U | block 512 | Fortran err U | τ_eff (sweeps) |
|---|---|---|---|---|
| 1 | 0.00026 | 0.00114 | 0.00106 | 8 |
| 2 | 0.00050 | 0.00325 | 0.00387 | 30 |
| 3 | 0.00074 | 0.00513 | 0.00657 | 39 |
| 4 | 0.00093 | 0.00636 | 0.00702 | 28 |

So 4×10⁴ sweeps / (2τ) ≈ 500–2500 independent samples: **the production length is adequate**.
- The relative error on U is below 0.3 %.
- The P errors follow the same τ.

**Δ (figure `delta.pdf`, Question 3):**
- Δ starts at 0.1 and reaches its final value within about 500 sweeps (the first adjustment is at sweep 100). It then
  only fluctuates by ±1 % until the end of equilibration, after which it is frozen.
- Final Δ\*: about 0.09 (T\* = 0.5) → 0.17 (T\* = 2.7) in the crystal, and about 0.16–0.17 in the liquid at T\* ≥ 2.9.
- **At the same T, the crystal needs a larger Δ than the liquid.** For example, at T\* = 2.0: crystal 0.155, liquid 0.139.
  Atoms in the crystal sit in regular cages with more free space around each site, whereas the dense liquid has
  irregular close contacts. This is the reverse of what I said in 5.5 (the T\* = 6 liquid has a large Δ because of its
  high T, not because it is a liquid).
- Production acceptance ranges from 0.472 to 0.514.

**Results for the assignment (heating runs; real units: ε = 1.654e-21 J = 0.9961 kJ/mol, P unit 41.898 MPa):**

| T\* | T (K) | U\*/N | U (kJ/mol) | P\* | P (MPa) | state |
|---|---|---|---|---|---|---|
| 1 | 119.8 | −7.2255(11) | −7.197 | 9.483(6) | 397.3(2) | crystal |
| 2 | 239.6 | −5.943(4) | −5.919 | 17.61(2) | 738(1) | crystal (superheated? see literature) |
| 3 | 359.4 | −3.364(7) | −3.351 | 32.64(4) | 1368(1.5) | liquid |
| 4 | 479.2 | −2.217(7) | −2.208 | 39.74(4) | 1665(1.6) | liquid |

**Notebook `report/plots_project.ipynb`** (run from `PROJECT/report`; figures go to `report/figures/*.pdf`):
- §1: hysteresis, 4 panels (U, P, φ_max, Q6 vs T for the three branches);
- §1b: melting traces;
- §2: block errors;
- §3: Δ;
- §4: the assignment table.

It was tested by executing all cells in order; there is no nbconvert on this PC.

**Open point (closed in 5.9):** the heat T\* = 0.5 energy, −7.887, lies *below* the harmonic estimate
−8.599 + 0.75 = −7.849. Answer: the slope at T → 0 is harmonic (1.487 ± 0.006 vs 1.497), and the deviation is
anharmonic, starting at order T² with a negative coefficient.

### 5.9 Step 8a: g(r), S(k), Debye–Waller and harmonic checks (session 3)

**Git:** `runs/` and `runs_test/` added to `.gitignore` (user decision: raw output is not committed; regenerate with
`run_all.py`).

**New file `simulation/analysis/crystal.py`** (checks in `checks/check_crystal.py`, all pass):
- `fcc_sites`: the same sites and order as the Fortran `fcc_lattice`.
- `msd_from_sites`, `site_occupancy`: ⟨u²⟩ from each atom's own site or from its nearest site, after removing the
  centre-of-mass drift (iterated until stable); counts hops and defects.
- `debye_waller_fit`: weighted fit of ln S(G)/N against G².
- `lj_hessian`, `harmonic_u2_over_T`: exact harmonic lattice dynamics of the 500-atom box with the same cutoff
  r_c = L/2.

**Checks:**
- The perfect lattice gives S(G)/N = 1 for all 8 families.
- A synthetic Gaussian crystal (⟨u²⟩ = 0.02, centre of mass shifted) is recovered by both the direct method (0.0196)
  and the Debye–Waller fit (0.0196, intercept 1e-5).
- A synthetic swap plus vacancy is counted correctly.
- The second-derivative matrix matches finite differences of the directly summed energy to about 1e-7 relative.
  It has exactly 3 zero modes (the box translations) and no negative modes, so the lattice is mechanically stable.

**Finding: atoms hop near the superheating limit.** Final configurations of the heating runs:
- T\* ≤ 2.5: no atom has left its site.
- **T\* = 2.6: 78 atoms are off their original sites, with 1 vacancy and 1 interstitial** left over. This matches the
  partial melt that recrystallised (5.8): the molten region shuffled its atoms and left a Frenkel pair.
- **T\* = 2.7: 4 atoms exchanged sites**, with no defect.
- So the direct ⟨u²⟩ must use the nearest site. The first check, which assumed atoms stay on their own sites, failed
  at 2.7, and that is how this was found.

**Debye–Waller (figure `debye_waller.pdf`):**
- ln S(G)/N is linear in G², with intercept ≈ 0 at low T (−0.0003 ± 0.0003 at T\* = 0.5).
- The intercept becomes increasingly negative at high T (−0.05 at T\* = 2.5) and the residuals grow. Vibrations become
  **non-Gaussian (anharmonic)** before melting.

| | ⟨u²⟩/T |
|---|---|
| **harmonic lattice dynamics, no free parameters** | **0.01207** |
| Debye–Waller, T\* = 0.5 | 0.01200 (−0.6 %) |
| Debye–Waller, T\* = 1.0 | 0.01181 |
| Debye–Waller, T\* = 2.0 | 0.01202 |
| Debye–Waller, T\* = 2.5 | 0.01260 (+4 %, anharmonic softening) |
| Einstein model | 0.00759 (37 % too low: long-wavelength phonons dominate ⟨u²⟩, ⟨1/ω²⟩ > 1/⟨ω²⟩) |

- The direct snapshot ⟨u²⟩ agrees with the Debye–Waller value within about ±5–15 %, as expected for a single
  configuration.
- **Lindemann ratio** √⟨u²⟩/r_nn: 0.10 at T\* = 1, 0.143 at 2.0, 0.163 at 2.5, **0.172 at the superheating limit 2.7**.
  The classical Lindemann criterion for melting is about 0.10–0.15; we exceed it because the crystal is superheated
  (no surface or defect to start melting from). This is a nice point for the report.

**Harmonic check of U(T) (figure `harmonic_U.pdf`):**
- U_lattice = −8.599041 (Fortran, equal to `check_fcc.py`). Harmonic slope (3N−3)/(2N) = 1.4970.
- The weighted fit for T\* ≤ 2, U − U_lat = aT + bT² + cT³, gives **a = 1.487 ± 0.003** (χ²/dof = 4.1, so the real
  error is about ±0.006). That is equipartition to within about 1 %.
- With a fixed at 1.497: b = −0.166, c = +0.042. **The anharmonic energy is negative**: −0.036 at T\* = 0.5,
  −0.12 at 1.0, −0.34 at 2.0, −0.42 at 2.7.
- The pure-LJ crystal sits below the harmonic line. ~~The atoms explore the softer, attractive side of the asymmetric
  LJ well.~~ **Corrected in 5.10: that explanation was backwards.** A stiffer-than-harmonic (quartic) term *lowers* ⟨V⟩,
  and an asymmetric (cubic) term *raises* it. So the negative sign means the stiff repulsive wall dominates.
- (The older "slope 1.32" in 5.6 was a chord between T\* = 0.5 and 1.0 and already included the anharmonic term.)

**g(r) (figure `gr.pdf`, Q4):**

| run | r_peak | g_peak | first min r | g_min |
|---|---|---|---|---|
| heat T\* = 1 (crystal) | 1.067 | 4.42 | 1.317 | 0.10 |
| heat T\* = 2 (crystal) | 1.048 | 3.34 | 1.355 | 0.35 |
| quench T\* = 2 (liquid) | 1.009 | 3.13 | 1.432 | 0.52 |
| heat T\* = 3 (liquid) | 0.990 | 2.81 | 1.432 | 0.59 |
| heat T\* = 4 (liquid) | 0.990 | 2.62 | 1.432 | 0.63 |

- **Crystal:** sharp peaks at the fcc shells r_nn√m. Shells 1, 3, 5 and 6 are clearly resolved. The m = 2 shell at
  1.538 is only a shoulder (6 neighbours only), and the deep first minimum means atoms almost never sit between shells.
  On heating, the peaks broaden and drop (Debye–Waller in real space), but stay at the lattice positions.
- **Melting:** the structure beyond the first shell is lost. The split second peak of the crystal (1.88 and 2.17)
  becomes one broad liquid peak at about 1.95, and the oscillations decay within about 3σ.
- The first peak moves inwards (1.067 → 0.99) and the first minimum moves outwards (1.32 → 1.43). Atoms in the liquid
  get closer to each other because they are no longer held at lattice sites, and the liquid's first shell is broader.
- **Same T\* = 2, crystal vs supercooled liquid:** the cleanest comparison, since T and ρ are equal. Only the state
  differs, and the long-range order is clearly the difference.

**S(k) (figure `sk.pdf`, Q4):**
- **Crystal:** Bragg peaks at the 8 fcc families (111, 200, 220, 311, 222, 400, 331, 420), about 10² in the shell
  average, on a diffuse background of about 0.1–1.
  - The diffuse background rises from T\* = 1 to 2: that is thermal diffuse scattering, the intensity moved out of the
    Bragg peaks by the Debye–Waller factor.
  - At small k, S(k) → small values: the crystal is nearly incompressible.
- **Liquid:** no Bragg peaks. There is a main peak at k ≈ 7.2 with height 2.8 (T\* = 3) and 2.5 (T\* = 4), then
  damped oscillations around 1. The peak sits near the former G₁₁₁ = 7.08, because the liquid keeps the same
  nearest-neighbour distance.
- ~~The liquid peak height of 2.8 is close to the Hansen–Verlet value, so T\* = 3 is close to freezing.~~ **Corrected in
  5.10:** freezing at ρ\* = 1.1 is at T\* = 2.47, and the liquid peak there is about 3.0. The Hansen–Verlet value of
  about 2.85 is a rule of thumb; later work reports 2.7–3.0 along the line.

### 5.10 Step 9: the report (session 3)

**File:** `report/project_report.tex` → `project_report.pdf`, built with `latexmk -pdf project_report.tex`. It has no
errors, undefined references or overfull lines. Every page of the body was checked visually.

**Audience** (user request): every student, including us. So everything is explained in detail, with "In plain words"
boxes, an "Answer to Question N" box per question, "Key result" boxes, a glossary, and a summary page with a map of
where each part of the assignment is answered.

**Structure:**
1. Introduction
2. Units (Q2)
3. Metropolis (Q1)
4. Code and simulations (fcc lattice, S(k), Δ for Q3, plan, errors, validation)
5. Results at T\* = 1–4 (U, P, g(r) and S(k) for Q4)
6. Extra 1: order parameters
7. Extra 5: hysteresis
8. Extra 3: Debye–Waller and harmonic checks
9. Discussion (limitations and improvements)
10. Conclusions

Appendices: A reproduction, B `mcsolid.f90`, C analysis modules. The listings are read directly from
`../simulation/`, so they never go stale.

**Notebook first:** every number in the report comes from `plots_project.ipynb`. Added this session:
- the literature coexistence band in the hysteresis figure;
- §9, "numbers quoted in the report": coordination numbers, the Bragg table, the liquid S(k) peak against T, the
  Lindemann ratio at the literature temperatures, the real-unit density, and the heat capacity from fluctuations.

**Literature verified this session** (sources read, not from memory):
- LJ coexistence at ρ\* = 1.1: see section 7.
- Hansen–Verlet: S(k_max) ≈ 2.85 at freezing, Phys. Rev. 184, 151 (1969), confirmed by secondary sources. Its spread
  along the LJ line is about 2.7–3.0 (arXiv:1504.07484).
- References I did not open but are standard: Metropolis 1953; Frenkel & Smit; Allen & Tildesley; Steinhardt 1983
  (Q6 of fcc = 0.57452, which our test reproduces); Flyvbjerg & Petersen 1989; Lindemann 1910; Ashcroft & Mermin;
  Johnson–Zollweg–Gubbins 1993.

**New results quoted in the report:**
- **Heat capacity, two routes** (canonical check): c = Nσ_U²/T² gives 1.32, 1.25, 1.22, 1.09 at T\* = 1–4. dU/dT
  gives 1.29 and 1.34 (crystal, from the fit) and 1.16 (liquid, 3–4). Agreement within about 7 %.
- Coordination number: 12.0 (crystal, T\* = 1), 12.3 (T\* = 2), about 13.1 (liquid; its first minimum is at a larger r).
- Liquid S(k_max) along the quench branch: 3.0 at T\* = 2.4–2.5, 2.83 at 2.9, 2.74 at 3.0, 2.50 at 4.0 (noisy, because
  it is the largest value over discrete box shells).
- Lindemann ratio: 0.135 at T_m = 1.79, 0.162 at T_f = 2.47, 0.172 at the superheating limit 2.7.
- Latent energy at T\* = 2.47 (crystal and liquid branches interpolated): 1.27ε per atom (1.26 kJ/mol).
- Real units: n = 2.786e28 m⁻³, 1848 kg/m³. The LJ solid at p ≈ 0 (ρ\* ≈ 0.957) is 1608 kg/m³, so ours is compressed
  by about 15 %. De Boer parameter Λ\* = h/(σ√(mε)) = 0.186 for Ar, so the classical treatment is fine.

**Correction of 5.9 (anharmonic sign).** Generalised equipartition says ⟨x ∂V/∂x⟩ = kT. A harmonic V gives
⟨V⟩ = kT/2, and V ∝ x⁴ gives kT/4. For V = ½kx² + cx³ + gx⁴, perturbation theory gives
⟨V⟩ = kT/2 + (15c²/(2k³) − 3g/k²)(kT)², which I derived and checked. So the negative b means the **quartic stiffening
of the repulsive wall dominates the cubic asymmetry** at this density. That is consistent with ⟨u²⟩/T *decreasing*
slightly from T\* = 0.5 to 1.25.

**Mistakes caught while writing** (each fixed before compiling):
- The infinite-lattice formula: it is ½A₁₂ρ⁴ − A₆ρ², not what I first typed.
- σ_U and σ_P were first written from memory, wrongly. Real values: 0.051, 0.100, 0.148, 0.187 and 0.29, 0.54, 0.78,
  0.97.
- The degrees of freedom of the U fit: ν = 7, not 8.
- "Naive error 4–7× too small" should be 4–9×.

**Still for the user to decide or check:**
- The date on the cover ("December 2026").
- Whether the full code listing should stay in the appendix (about 18 pages).
- Wording and length of the plain-words boxes.

### 5.11 Report shortened (2026-12-02)

**User decision:** the report must be **concise**. It focuses on the 4 questions, gives only the useful background,
and presents the extras as a short "Extras" section, not as a project of their own. The detailed version (44 pages)
is in git, commit `aa10333`, if any text is needed again. Keep this style for future revisions of the report.

**New version:** 21 pages in total, of which the body is 9 pages and the code listing 11. Sections:
1. Model and simulation method (LJ, cut-off and tail, U and P, code changes, fcc lattice, g(r) and S(k), runs and errors)
2. Results at T\* = 1–4 (table, states, g(r) and S(k) figures)
3. Questions Q1–Q4
4. Extras: order parameter, heating and cooling hysteresis, Debye–Waller (one short subsection each)
5. Conclusions

Appendix: `mcsolid.f90` and the input file only.

**Removed:** the summary page, table of contents, glossary, explanation and answer boxes, the discussion section,
the analysis-module listings, and three figures (block errors, melting traces, harmonic U). Their key numbers are
kept in one sentence where needed (for example the correlation times in section 1). Everything removed is still in
the notebook and in NOTES.md.

### 5.12 Code report (2026-12-02)

**File:** `report/code_report.tex` → `code_report.pdf`, a separate document (user request). It has the same
format as the project report, and its 16 pages are: 1 table of contents, then 15 of content. It breaks down
`mcsolid.f90` (commit `703e4dc`) with TikZ workflow diagrams plus the real code.

**How the code is included:** the excerpts are read directly from `../simulation/mcsolid.f90` with
`\fcode{first}{last}`, so the line numbers are those of the file.
- **If `mcsolid.f90` changes, update the line ranges.**

**Contents:**
1. Overview: data-flow diagram, and a table of the input file and output files.
2. Structure: main-program workflow with line ranges, call tree, tables of subroutines (P3 or new) and main variables.
3. Block by block, each with a diagram, an excerpt and an explanation:
   - input, seed and checks
   - `fcc_lattice` and `read_conf`
   - `kvectors` (classification diagram) and the shell/family counting
   - set-up
   - the MC loop (workflow and schedule table)
   - `mcmove` (Metropolis flowchart)
   - `lj`, `eneri`, `energy`
   - `sample` (with the running-energy check)
   - `sample_sk` (the factorisation of the exponentials)
   - `stats` and the output files
4. Around the program: the project pipeline, `run_all.py` scheduling (diagram and the `melt_then_chain` excerpt),
   and a table of the analysis modules and their tests.

Colour code in all diagrams: blue = from P3 (unchanged), orange = new, grey = files.

**Facts checked while writing:**
- There are 12 subroutines (not 13), and the file has 689 lines.
- `epsil` is read but never used (everything is in reduced units).
- `nmax = 24` for k_max = 20.
- The factorised S(k) needs 3 × 49 × 500 = 73 500 exponentials per sample, against 1.4e7 directly.

### 5.13 S(k) from g(r) by Fourier transform (2026-12-04)

**User request:** a new plot of S(k) computed from g(r), the route the course wants (g(r) → S(k)).

**Formula:** S(k) = 1 + **4πρ** ∫₀^∞ r² [g(r) − 1] sin(kr)/(kr) dr.
- The request was written without the 4πρ, but it is needed. ∫ r² dr has units of σ³, and the 4π comes from the
  angular average of e^{ik·r}, which is also what produces sin(kr)/(kr).
- **Careful in the defence:** experiments (X-ray or neutron diffraction) measure **S(k)**, and g(r) is obtained by
  inverting this same transform. That inversion has the same truncation problem, at k_max, and is usually damped
  with a Lorch window.

**Notebook §6b** (cells `p4-00` and `p4-01`, inserted after §6; every other cell and output is unchanged).
Figure: `figures/sk_from_gr.pdf`.
- Panels: crystal T\* = 1 and 2 on top, liquid T\* = 3 and 4 below. Each panel shows the direct S(k) and the
  transform (coloured line).
  - Crystal panels: the direct S(k) is a thin grey line, so the Bragg peaks show as spikes running off the top. The hkl
    labels have a white background so they stay readable over the spikes. (User request; it was dots before.)
  - Liquid panels: the direct S(k) is grey dots.
- The integral is cut at R = L/2 = 3.845, where the g(r) data end. It uses the midpoint rule on the 200 bins
  (dr = 0.0192) and `np.sinc`.
- **Check:** a Gaussian g − 1 transforms into a known Gaussian S − 1. The cell matches it exactly (prototype error
  5e-16) and asserts it.

| T\* | state | rms(transform − direct), shells with ≥ 12 vectors | S_max direct | S_max transform | min of the transform |
|---|---|---|---|---|---|
| 1 | crystal | 5.89 | 76.8 (Bragg) | 3.19 at k = 7.14 | −0.66 |
| 2 | crystal | 3.76 | 57.7 (Bragg) | 3.08 at k = 7.14 | −0.43 |
| 3 | liquid | **0.040** | 2.83 | 2.57 at k = 7.35 | −0.19 |
| 4 | liquid | **0.027** | 2.53 | 2.38 at k = 7.37 | −0.13 |

- **Liquid:** the agreement is good. The main peak comes out about 9 % low. That is caused by the cut, and it was
  checked: the peak grows steadily with R, as 2.31, 2.42, 2.50 and 2.57 for R = 2.5, 3.0, 3.4 and 3.84 (T\* = 3).
  At T\* = 3, g(r) is still 1.04 at r = 3.7.
- **Low k:** there are ripples with a period of about 2π/R ≈ 1.6, and S turns negative there, which is unphysical.
- **Crystal:** the transform cannot produce Bragg peaks, because g(r) never decays to 1. It gives broad bumps at the
  G positions instead (111 and 200 merge into one at 7.14), with negative dips in between. The direct method is the
  only correct one for the crystal.
- Subtracting (N−1)/N instead of 1 (the large-r limit of g(r) with the Fortran normalisation) does not help at low k.
  It shifts S(2π/L) by +0.16, because kR = π there. So the −1 of the formula is kept.

**Why the transform is smoother and less sharp** (user question, checked numerically with a scratch script that
changes nothing in the repo):
- **The cut-off blurs S(k).** Cutting h(r) = g − 1 at R multiplies it by a step function. In k space that is a
  convolution of S(k) − 1 with sin(qR)/(πq) in the radial direction: a peak of FWHM 3.79/R ≈ 0.99 with negative side
  lobes (−22 %). Rule: **a g(r) known up to R cannot resolve anything in S(k) narrower than about π/R.** The direct sum
  uses every pair in the periodic box, so it has no such cut.
- **Crystal:** the Bragg peaks are δ-functions, because the oscillations of g(r) never decay. Each one becomes a sinc
  bump of height (Bragg weight) × R/π, and the negative dips are the side lobes. The weight
  ∫ S dk = m·2π²ρ·[S(G)/N]/G² is spread out, not lost. Check on 220 at T\* = 1 (weight 1.149):
  - height above the background 1.30, 1.45 and 1.52 at R = 3.0, 3.4 and 3.84, against 1.10, 1.24 and 1.41 predicted
    (it grows with R, as expected);
  - FWHM at L/2 is 0.95, against 0.99 predicted.
  - 111 and 200 are 1.09 apart, about the resolution, so they merge into one bump.
  - The direct value 77 is a shell average, (n_Bragg/n_shell) × N × S(G)/N. It grows with N.
- **Liquid:** the main peak has its own width (FWHM ≈ 1.0–1.2), because the oscillations of g(r) decay over a length
  ξ ≈ 1.5–1.9σ (ξ ≈ 2/FWHM). By L/2, h has almost died out, so only the tail is lost. A fit of
  S_max(R) = S∞ − B e^{−R/ξ} for R = 2.3 to 3.84 gives **S∞ = 2.78 ± 0.06 (T\* = 3) and 2.53 ± 0.04 (T\* = 4)**, against
  direct values of 2.62–2.83 and 2.42–2.53. Extrapolating recovers the direct peak.
- **Scatter of the direct points in the crystal:** S(k) of a crystal depends on the direction of **k** (the thermal
  diffuse scattering is anisotropic), so shells with few vectors vary. The transform is a spherical average by
  construction, and therefore smooth.

**Open (S(k) from g(r)):** whether and where to add it to the report (the concise style of 5.11), and possibly a Lorch window
W(r) = sin(πr/R)/(πr/R) to show how the ripples are suppressed.

### 5.14 Teacher feedback on the U\*/N hysteresis plot (2026-12-04)

**Feedback (as relayed by the user):**
- U\*/N is "probably not correct": MC uses only a simple potential, while MD "takes into account the actual atom".
- MC may miss metastable states.
- Suggestion: run 10⁷ production steps to see whether the problem is too few steps.

**Facts:**
- Our production is already **2×10⁷ trial moves** (4×10⁴ sweeps) after 5×10⁶ moves of equilibration (chain runs:
  10⁷). If the teacher means 10⁷ *sweeps*, that is 5×10⁹ moves, about 65 h per run at 4.7e-5 s/move.
  **Ask her which one she means.**
- MC and MD on the same potential give the same equilibrium averages. The mass drops out of every configurational
  average. MD adds real-time dynamics only.

**References verified this session (read, not from memory):**
- **Luo, Ahrens, Çağın, Strachan, Goddard & Swift, PRB 68, 134206 (2003)**, MD:
  - "It has long been recognized that temperature hysteresis exists in MD simulations of bulk crystal with
    three-dimensional periodic boundaries."
  - In MD of an LJ fcc crystal, superheating θ ≈ 0.20 (that is, T = 1.2 T_m).
  - Superheating is rare in experiments because melting starts heterogeneously at surfaces and defects; undercooling
    is common.
- **Luo, Strachan & Swift, JCP 120, 11640 (2004)**: MD of LJ, maximum superheating and supercooling. Abstract only.
- **Gómez, Gazza, Dacharry, Peñaranda & Dobry, PRB 71, 134106 (2005)** (arXiv cond-mat/0503645): **constant-pressure
  MC**, 2048 LJ particles, a surface-free crystal (argon units). It overheats even at P = 0. It also notes that
  overheating has been achieved experimentally by coating a solid with a material of higher melting point.
- **Rossouw & Donnelly, PRL 55, 2960 (1985)**: small *solid argon* bubbles in Al melt at 730 K, superheated because the
  Al interface suppresses the Ar vibrations. Abstract only. It is the experimental analogue of our surface-free box.
- **Hansen & Verlet, PR 184, 151 (1969)**: MC of the LJ phase transitions, compared with argon.
  **McNeil-Watson & Wilding 2006** (our coexistence band) is also MC.
- **Morris & Song, JCP 116, 9352 (2002)**: MD two-phase coexistence method for melting lines. The "one-phase" heating
  method overestimates T_m because of superheating (statement from the MyTm toolkit paper, not from Morris & Song).
- **Real argon beyond LJ:** arXiv:2006.07089 (SAAP ab initio potential vs the experimental melting curve of
  Datchi et al. 2000). LJ is too steep at short range, and a many-body correction is needed.

**Test built (user decision: long runs overnight, only the runs needed):** `simulation/run_long.py` → `runs/long/`.
- Each run **continues** an existing run: it restarts (`istart = 1`) from `runs/<branch>/TX.XX/newconf.data`, with
  1e6 moves of equilibration (to retune Δ) and **3e8 moves of production (6e5 sweeps)**. That is 15× the original
  production, and 30× the teacher's 10⁷ if "steps" means moves.
- It reuses `run_one`, `input_text`, `log` and `prevent_sleep` from `run_all.py`, so it follows the same validated
  path. Seeds start at 50000+. `run_config_long.json` records the lengths, the exe SHA and the source configurations
  with their SHA-256.

| T\* | heat (crystal) | quench (liquid) | role |
|---|---|---|---|
| 1.5 | | ✓ | supercooling edge: the most likely to crystallise |
| 1.6 | ✓ (control, stable crystal) | ✓ | the crystal is stable here, so the liquid should crystallise if it is only a matter of length |
| 2.0 | ✓ | ✓ | inside coexistence, assignment temperature |
| 2.3 | ✓ | ✓ | inside coexistence, near the liquid side |
| 2.6 | ✓ | ✓ (control, stable liquid) | only the liquid is stable, so the crystal should melt if it is only a matter of length |
| 2.7 | ✓ | | superheating edge: the most likely to melt |

- **Benchmark (measured 2026-12-04):** 46.5 s per 1e6 moves for one run alone, **85.7 s per 1e6 moves with 10 in
  parallel**. So 3.01e8 moves take **about 7.2 h** (all 10 runs in parallel).
- **Disk:** about 40 bytes per sweep per trace, so about 50 MB per run and 0.5 GB in total.
- **Rehearsal** (`--test`, into `runs_test/long/`): all 10 runs OK; each `oldconf.data` is byte-identical (`cmp`) to
  its source `newconf.data`; a relaunch skipped all 10; every run stayed on its own branch, within 0.12 of the
  original U (noise of 200-sweep averages).
- **Launch:** from `PROJECT/simulation`, run `python run_long.py`. Progress goes to `runs/long/run_long.log`.
- **Reading the result:**
  - If it is metastability, the 1.3ε gap at T\* = 2 stays, and only the edge runs (quench 1.5, heat 2.7) may switch
    branch.
  - If it were too few steps, the heating points drift onto the cooling curve.
- **To analyse next session:** U(t) traces over the 6e5 sweeps (block means in time windows), the drift test, and
  φ_max/Q6 of the final configurations (`order.py` needs pointing at `runs/long/`).

### 5.15 Long runs: results (2026-12-05)

**Run:** started 00:19 and finished 08:57, all 10 OK (`runs/long/run_long.log`). The run was launched from a clean
commit (`9965666`, `git_dirty = false`).
- The three crystals that survived finished at about 07:05.
- All the others finished at about 08:50. The two crystals that melted took the longer liquid time, the first hint.

**Analysis:** notebook §10 (`plots_project.ipynb` cells 29–35). New figures: `figures/long_hysteresis.pdf` (loop
before and after, U\*/N and P\* panels; the φ_max panel was replaced by P at the user's request) and `figures/long_traces.pdf` (full U and Φ history of every run).
- **Melting sweep:** the first sweep where the 1000-sweep running mean of Φ falls below 0.4.
- **Averages after melting:** the production after melting + 10⁴ sweeps.
- **Errors:** block errors with 20 blocks.
- **Stationarity:** every averaged series passes the drift test (z ≤ 4.2 < 6).

| run | U original | U long | φ_max final | Q6 final | result |
|---|---|---|---|---|---|
| heat 1.6 | −6.446 | −6.452 | 0.861 | 0.431 | crystal, unchanged |
| heat 2.0 | −5.943 | −5.935 | 0.846 | 0.429 | crystal, unchanged |
| heat 2.3 | −5.531 | −5.539 | 0.814 | 0.391 | crystal, unchanged |
| heat 2.6 | −5.079 | **−3.868** | 0.133 | 0.025 | **melted** at production sweep 57,790 (about 1.1×10⁵ in total) |
| heat 2.7 | −4.978 | **−3.740** | 0.131 | 0.038 | **melted** at production sweep 23,420 (about 7.5×10⁴ in total) |
| quench 1.5 / 1.6 / 2.0 / 2.3 / 2.6 | −5.428 / −5.260 / −4.672 / −4.259 / −3.876 | −5.423 / −5.270 / −4.675 / −4.261 / −3.863 | 0.11–0.15 | 0.03–0.07 | liquid, none crystallised |

- After melting, U agrees with the original liquid runs within about one error bar: −3.876 ± 0.010 at 2.6 and
  −3.734 ± 0.006 at 2.7. P agrees too: 29.54 vs 29.50 ± 0.05, and 30.33 vs 30.36 ± 0.03.
- **Pitfall found while plotting:** the last sample (sweep 6.52e5) sat exactly on a bin edge, so it made a
  one-sample bin. That showed up as a fake "hook" at the end of every trace. Fix: keep only full bins.

**Conclusions (the answer to the teacher, 5.14):**
1. **More steps changed only the superheated crystals above the literature liquid boundary (2.47).** The superheated
   crystal is metastable with a finite lifetime. Melting starts at a random moment, by nucleation, so the original
   4×10⁴ sweeps were too short for T\* = 2.6 and 2.7. The hottest crystal that has not melted is now T\* = 2.5. It
   comes from the original runs only (2.5 was not continued), so the true superheating limit for long runs may be
   lower still.
   The hotter run melted sooner, but there is only one run per T: the waiting times are single samples, not rates.
2. **The liquid never crystallised**, not even at 1.5 and 1.6, where only the crystal is stable (T_m = 1.79), over
   6.5×10⁵ sweeps. Supercooling is much more persistent than superheating (as in Luo et al. 2003). Freezing needs a
   crystalline nucleus of critical size, and the nucleus must fit the periodic box.
3. **Inside coexistence (2.0, 2.3), both branches survive**, and the gap at T\* = 2 stays at 1.26 ε. It is
   metastability, not a lack of steps. The true NVT equilibrium there is a two-phase state (crystal + liquid with an
   interface), which a 500-atom box with single-particle moves does not reach from either side.
4. **For the report:** the loop is narrower on the heating side and does not close. Possible addition: the two new
   figures plus one paragraph (not done yet, waiting for the user's decision).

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

**Phase behaviour at ρ\* = 1.1, VERIFIED (session 3)** against McNeil-Watson & Wilding, J. Chem. Phys. 124, 064504
(2006), arXiv:cond-mat/0511167, Table II. Their system is N = 256, cut at L/2 with tail corrections, the same scheme
as ours. Linear interpolation in ε/kT of the coexistence densities:
- **solid stable below T\* ≈ 1.79** (the solid branch reaches ρ = 1.1 between ε/kT = 0.54, ρ_s = 1.1065, and
  0.60, ρ_s = 1.0854);
- **solid–liquid coexistence for 1.79 < T\* < 2.47**;
- **liquid stable above T\* ≈ 2.47** (the fluid branch reaches ρ = 1.1 between ε/kT = 0.39, ρ_f = 1.10965, and
  0.43, ρ_f = 1.08401).
- Their N = 108 data give 1.81 and 2.46.
- The densities were cross-checked between two independent text extractions of the paper (HTML and `pdftotext`).
  The pressure column was shifted in the PDF extraction, so pressures were not used.
- My earlier guesses (1.9 and 2.6) were close but not quoted anywhere.

So T\* = 1 is crystal, **T\* = 2 is inside coexistence** (the interesting case), and T\* = 3 and 4 are fluid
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
| 6 | production | overnight `python run_all.py`: heat (24 T), melt, quench (24 T), chain (14 T). Finished OK in 4 h 41 min (see 5.6) | ✅ |
| 7 | checks | first look (5.6), orientation-independent order (5.7), stationarity, block errors and Δ (5.8) | ✅ |
| 8 | analysis | `plots_project.ipynb` §1–4 (hysteresis, melting, block errors, Δ, T\* = 1–4 table) and §5–8 (g(r), S(k), Debye–Waller, harmonic U(T)); see 5.8 and 5.9. S(k) from g(r) by Fourier transform added in §6b (5.13). Remaining option: g(r) of the cooling branch | ✅ (core) |
| 9 | report | `report/project_report.tex` → `project_report.pdf`. Concise version: 9-page body plus code (5.11); the long version is commit `aa10333` (5.10). Separate code report `code_report.pdf` (5.12) | ✅ concise version + code report |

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

### 5.16 Submission files (2026-12-18)

Submission rules (deadline 30 December, 23:59): questions at most 4 pages; presentation of 10 min + 5 min of questions
(the user made it themselves); an appendix with the modified code and full names. New folder `submission/`:
- `questions.tex` → `questions.pdf`: **4 pages**. Title block (no cover page), results table, then Q1–Q4 condensed
  from `report/project_report.tex` (same numbers and figures: delta, gr, sk). Q4 ends with the coexistence band and
  the long-run hysteresis result (5.15).
- `appendix_code.tex` → `appendix_code.pdf`: 9 pages. Names, table of the changes vs P3, compile command, input file,
  full `mcsolid.f90` (read directly from `../simulation/`, so it never goes stale).
- Build: `latexmk -pdf <file>.tex` from `submission/`.
- Revision (user request): `questions.tex` rewritten as student-style running text, with no bold in the explanations.
  The Metropolis steps (numbered) and the hypotheses (bulleted, without bold labels) stay as lists. To stay within
  4 pages, the two results tables were merged into one table in Q2 (reduced and real units side by side) and the
  figures were made slightly smaller.
- Revision (user request): figures in `questions.tex` made bigger (Δ 0.9, g(r) full width, S(k) 0.88 of the text
  width). To stay within 4 pages: top/bottom margins 2.4/1.6 cm, parskip 0.4em, the S(k) figure floats to the top
  of a page `[!t]`, and a few phrases in Q4 were shortened.
