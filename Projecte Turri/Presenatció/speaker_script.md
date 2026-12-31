# Speaker script — Simulating a cell membrane (10 min)

## 1. Simulating a cell membrane  (0:20)

Hi, I’m Arnau. This project builds a realistic model of a cell membrane: a bilayer of DMPC phospholipids in salty water, simulated atom by atom with NAMD. In ten minutes I’ll show what we simulated, how we made it fast enough, and what we learned.

## 2. A realistic membrane, explained atom by atom  (0:45)

This is what we work with: DMPC, a phospholipid. Its head has a positive choline and a negative phosphate, linked through glycerol to two saturated 14-carbon tails that avoid water. 128 of them form our bilayer, in water with 0.15 molar salt. The plan: build the system with CHARMM-GUI, simulate it with NAMD, and analyse it: thermodynamics, structure through seven g(r), and hydrogen bonds. Then we compare: how it changes with temperature, with system size, which tests the statistics, and with more realism, by adding cholesterol.

## 3. Simulation setup  (0:30)

All six systems come from CHARMM-GUI with TIP3P water and 0.15 molar NaCl, at constant pressure and temperature with a 2 femtosecond time step. The baseline has 128 DMPC lipids at 303 K. Question 1 reruns it at 283 and 323 K, question 2 uses 64 and 192 lipids, and question 3 swaps 30 % of the lipids for cholesterol. Each run lasts 10 nanoseconds.

## 4. Simulation workflow  (0:45)

Each simulation follows the same pipeline. CHARMM-GUI builds the box. Then two stages on the GPU with NAMD: six equilibration steps minimise the energy and then release the restraints on heads and tails step by step, while the time step grows from 1 to 2 femtoseconds, and production runs 1 nanosecond and is extended nine times, up to 10 nanoseconds and 2000 frames. Post-processing follows: a VMD Tcl script computes g(r), N(r), hydrogen bonds, area and thickness, and Python compares all six systems. Everything is scripted and resumable, which leads to the real challenge: speed.

## 5. Step 1: from the CPU to the GPU  (0:50)

Speed was our biggest technical problem, and we solved it in three steps. Step one: from the CPU to the graphics card. On the CPU alone, the first equilibration stage, step 6.1, was estimated to take three hours, so six 10 nanosecond systems were out of reach in one term. NAMD 3 with CUDA moves the force calculation to the GPU, fed by ten CPU threads. We also moved to Linux, Ubuntu on WSL, and kept the run files on the Linux disk, because Windows folders crashed runs with permission errors. With the GPU, that first step dropped to twenty minutes.

## 6. Steps 2 and 3: tuning the machine  (0:50)

With the GPU running, we tuned the machine itself. Step two had two parts: we updated the GPU firmware to get the card’s full performance, and we cleaned the fans, because overnight runs had crashed the computer, most likely from heat. This is the photo of that cleaning. Together they took a nine-hour run down to two: four and a half times faster. Step three, a BIOS update, gave a smaller gain: nine hours down to six. The CPU remained the main bottleneck, and running the systems one after another proved faster and cooler than in parallel.

## 7. Result: three steps, three speed-ups  (0:35)

Here are the three steps side by side, in hours. Hatched bars are before, coloured bars after. The GPU took equilibration step 6.1 from three hours to twenty minutes, nine times faster. Firmware and clean fans took a nine-hour run down to two. The BIOS, nine to six. Multiplied together, that is about sixty times faster, though only as an estimate, because the gains were measured on different runs. This is what let us run 10 nanoseconds instead of one. Does that change the results? Let’s compare.

## 8. 1 ns is enough only for fast properties  (0:40)

Does 10 nanoseconds really matter? We analysed the first nanosecond alone. Fast properties are already right: temperature, water hydrogen bonds and the hydration shells. Slow ones are not. The area looks precise in 1 nanosecond but misses the slow swings, so the stiffness comes out seven times too high and diffusion three times too fast. So 10 nanoseconds were needed. Even 10 nanoseconds is only just enough for these slow ones: the area takes about two and a half nanoseconds to forget its past, so the run holds only a few independent samples, and the stiffness and diffusion are good to tens of percent.

## 9. Thermodynamics: the system is equilibrated  (0:40)

First, is the simulation physically sound? The total energy fluctuates around a constant mean, and the thermostat holds the temperature at 302 K, on the 303 K target. The pressure looks alarming: it swings by about 300 bar. But water is almost incompressible, so in a small box a tiny change in volume gives a huge change in pressure, as Jähnig explained in 1996. What matters is the average, which settles at 1.3 bar, essentially the 1 atmosphere we imposed. The system is equilibrated.

## 10. Validation: our numbers match experiment  (0:45)

Before answering the questions, we checked our numbers against experiment. Bulk water density matches the experimental value within 2 percent at all three temperatures, and the hydrogen-bond distance of 1.85 angstrom matches neutron diffraction. Integrating the O–H g(r) gives 1.8 hydrogens around each oxygen, so about 3.6 hydrogen bonds per water, as in real water; VMD’s lower count of 2.18 comes from how it counts, at the interface and with a strict angle. For the membrane, area per lipid and thickness are within about 2 percent of X-ray data. Only the stretching modulus is 19 percent high, but its error is about 50 percent, so that is within the noise.

## 11. Structure: electric forces sort the ions  (0:55)

Now the structure, with electric forces as the leitmotif. Around the negative phosphate, sodium shows a sharp peak at 3.65 angstrom, with g close to 4: the small, charge-dense cation binds directly to the phosphate oxygens, while chloride is pushed away. Around the positive choline the picture flips: chloride is attracted, with a weaker peak at 4.55 angstrom because the methyl groups screen the charge, and sodium is repelled. Both ions keep hydration shells, at 2.35 angstrom for sodium and 2.25 for chloride. Water shows its hydrogen-bond peak at 1.85 angstrom. VMD counts only 2.18 hydrogen bonds per water against about four in bulk; as we saw in the previous slide, that is a counting effect.

## 12. Heat makes the membrane thinner and more fluid  (0:35)

Question one: temperature. From 283 to 323 K, the area per lipid grows by 7.6 percent and the bilayer gets almost one angstrom thinner, because the tails become disordered: the order parameter drops by 18 percent. Water loses almost 3 percent of its hydrogen bonds, counted from the O–H g(r), and lipids diffuse four times faster. More thermal energy works against the same attractions, so heat makes the membrane thinner and more fluid, and cold packs it tighter.

## 13. Same averages, less noise with more lipids  (0:25)

Question two: size. With 64, 128 and 192 lipids, the averages agree within 4 percent, so even the small box captures the local structure. What changes is the noise: the area error drops from 0.80 to 0.43 to 0.30 square angstrom, at least as fast as one over the square root of N, the dashed curve. The smallest box, with only 8 sodium ions, gives the noisiest ion statistics.

## 14. Adding 30 % cholesterol orders the membrane  (0:50)

Question three: realism. We swap 30 percent of the DMPC for cholesterol, as in animal plasma membranes. Next to DMPC it is shorter: a tiny OH head, four flat, rigid rings and a short tail, and those rings slot between the lipid tails. Here is pure DMPC first. [click] With cholesterol, the order parameter rises along the whole chain, from 0.19 to 0.31 on average. The area per molecule shrinks by 27 percent, the bilayer thickens by almost 7 angstrom, and its stiffness more than doubles: the rigid rings straighten the tails into a liquid-ordered phase. Charged lipids, calcium or proteins would be the next steps.

## 15. Key takeaways  (0:35)

Six takeaways. One: the simulation is equilibrated and matches experiment within about 2 percent, which is why we always validate. Two: three speed-ups made each run about sixty times faster; the bottleneck was the machine, not the code. Three: electric forces sort the ions, sodium on the phosphate and chloride on the choline. Four: heat thins the membrane and makes it more fluid. Five: more lipids give the same averages with less noise. Six: cholesterol orders and stiffens the membrane. Thank you, I’m happy to take questions.
