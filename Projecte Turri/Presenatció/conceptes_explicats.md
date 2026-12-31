# Conceptes explicats — per entendre el projecte de dalt a baix

Aquest document explica, amb paraules senzilles i després amb una mica de detall, tots els conceptes que surten a la presentació. Cada apartat acaba amb **"Al nostre projecte"**, on hi ha els valors concrets que vam obtenir.

---

## 1. La membrana cel·lular

**Idea bàsica.** Una membrana és una doble capa (bicapa) de fosfolípids. Cada fosfolípid té un **cap polar** que vol estar en contacte amb l'aigua i dues **cues hidrofòbiques** (cadenes d'hidrocarburs) que en fugen. A l'aigua s'organitzen sols: caps a fora, cues a dins.

**DMPC** (dimiristoïlfosfatidilcolina): fosfolípid amb dues cues saturades de 14 carbonis. El cap és **zwitteriònic**: té un **fosfat** amb càrrega negativa (P⁻) i una **colina** amb càrrega positiva (N⁺(CH₃)₃). En total és neutre, però té un dipol P–N fort.

**Forma (diapositiva 2; el colesterol, a la 14).** Entre el cap i les cues hi ha el **glicerol** amb dos **èsters**, que fan de pont. Estès, un DMPC fa uns 2,3 nm, aproximadament la meitat del gruix de la bicapa. El colesterol (C₂₇H₄₆O, 74 àtoms) és més curt (~1,8 nm) i rígid: un –OH, quatre anells fusionats plans i una cua curta. La figura de la diapositiva surt de coordenades reals de la nostra caixa (CHARMM-GUI).

**Fase fluida i fase gel.** A temperatura alta, les cues estan desordenades i els lípids es mouen lliurement (fase fluida, Lα). Per sota de la temperatura de transició T_m les cues s'estiren i s'empaqueten (fase gel). Per al DMPC, T_m ≈ 297 K (24 °C).

**Al nostre projecte:** 128 DMPC (64 per capa), 50 aigües per lípid, 303 K, és a dir, fase fluida.

---

## 2. Dinàmica molecular (MD)

**Idea bàsica.** Tractem cada àtom com una bola amb massa i càrrega, calculem les forces entre totes i resolem les equacions de Newton (F = m·a) pas a pas. Repetint-ho milions de vegades obtenim una "pel·lícula" atòmica.

**Com funciona cada pas:**
1. Calcular la força sobre cada àtom a partir de l'energia potencial (el camp de forces).
2. Moure els àtoms un pas de temps Δt (integrador de Verlet).
3. Aplicar el termòstat i el baròstat.
4. Repetir.

**Pas de temps.** Ha de ser més curt que la vibració més ràpida. Els enllaços amb hidrogen vibren amb un període de ~10 fs. Si fixem la seva longitud (`rigidBonds all`, algorismes SHAKE/SETTLE), podem fer servir 2 fs.

**Mitjanes.** Una propietat macroscòpica (temperatura, àrea, densitat…) és la mitjana temporal sobre la trajectòria. Per això cal que el sistema estigui **equilibrat** abans de fer mitjanes.

**Al nostre projecte:** Δt = 2 fs; 10 ns = 5 milions de passos per sistema; 2000 fotogrames desats (un cada 5 ps).

---

## 3. El camp de forces (CHARMM36m)

**Idea bàsica.** És la "recepta" de l'energia potencial: un conjunt de funcions i paràmetres que diuen quina energia té cada configuració d'àtoms.

**Termes:**
- **Enllaços i angles:** molles harmòniques.
- **Diedres:** energia de torsió (aquí es decideix si una cua està en conformació *trans* o *gauche*).
- **Van der Waals (Lennard-Jones):** repulsió a curta distància i atracció feble més lluny.
- **Coulomb:** atracció/repulsió entre càrregues parcials. És el terme protagonista del nostre treball.

**CHARMM36m** està parametritzat per reproduir dades experimentals de lípids (àrea per lípid, ordre de les cues). **TIP3P** és el model d'aigua de 3 punts amb què es va parametritzar: oxigen −0,834e, cada hidrogen +0,417e.

**Al nostre projecte:** CHARMM36m + TIP3P + ions de CHARMM, tal com els genera CHARMM-GUI.

---

## 4. Condicions periòdiques, tall i PME

**Condicions periòdiques (PBC).** Simulem una caixa petita, però la repliquem infinitament en totes direccions: un àtom que surt per la dreta entra per l'esquerra. Així no hi ha vores ni superfícies artificials. La membrana es converteix en una làmina infinita.

**Tall (cutoff).** Les interaccions de Van der Waals decauen ràpid (1/r⁶) i es tallen a 12 Å, amb una commutació suau des de 10 Å per evitar salts d'energia.

**PME (Particle Mesh Ewald).** Les interaccions elèctriques decauen lentament (1/r) i no es poden tallar sense errors grans. PME separa el càlcul en una part de curt abast (a l'espai real) i una de llarg abast (a l'espai recíproc, amb transformades de Fourier sobre una malla). Així es té l'electrostàtica completa de tot el sistema periòdic.

**Al nostre projecte:** tall 12 Å (commutació des de 10 Å), PME a cada pas amb malla d'1 Å.

---

## 5. Col·lectivitats: NVT, NPT, termòstat i baròstat

**Idea bàsica.** Les equacions de Newton soles conserven l'energia (col·lectivitat NVE). Al laboratori, però, la temperatura i la pressió estan fixades. Per imitar-ho afegim un termòstat (T constant) i un baròstat (P constant): col·lectivitat **NPT**.

**Termòstat de Langevin.** Afegeix a cada àtom una petita fricció i una força aleatòria, equilibrades perquè la temperatura mitjana sigui la desitjada. La fricció és d'1 ps⁻¹ (suau, per no alterar gaire la dinàmica).

**Pistó de Langevin (Nosé–Hoover).** Fa que el volum de la caixa sigui una variable dinàmica que "oscil·la" per mantenir la pressió mitjana a 1 atm.

**Cel·la flexible.** En una membrana, el pla (x, y) i la normal (z) són diferents. Deixem que x i y canviïn junts i z per separat, perquè la membrana pugui ajustar l'àrea i el gruix independentment.

**Al nostre projecte:** 303,15 K, 1,01325 bar, període del pistó 50 fs, decaïment 25 fs.

---

## 6. Equilibratge i producció

**Equilibratge.** El sistema que construeix CHARMM-GUI té tensions i forats. Primer es **minimitza** l'energia (s'eliminen xocs entre àtoms). Després es fa dinàmica amb **restriccions** (molles que lliguen els caps a la seva posició i fixen la geometria de les cues) i s'afluixen a poc a poc. El pas de temps puja d'1 a 2 fs.

**Producció.** Simulació sense restriccions, que és la que s'analitza.

**Al nostre projecte:** passos 6.1–6.6 (minimització de 10 000 passos + 3 × 125 ps a 1 fs + 3 × 500 ps a 2 fs ≈ 1,9 ns) i després 10 × 1 ns de producció encadenats.

---

## 7. Pressió en una caixa petita

**Per què oscil·la tant?** La pressió instantània es calcula amb el **teorema del virial**: una part cinètica (velocitats) i una part de forces (Σ r·F). En un sòlid o líquid, les forces són enormes i es compensen gairebé del tot. Qualsevol petit desequilibri dona canvis de centenars de bar.

**Dos factors:**
- **Volum petit:** les fluctuacions relatives escalen com 1/√V. La nostra caixa és de només ~3,7 × 10⁵ Å³.
- **Aigua gairebé incompressible:** compressibilitat κ_T ≈ 4,5 × 10⁻⁵ bar⁻¹, de manera que δP ≈ δV / (V·κ_T). Un 0,1 % de volum ja són ~20 bar.

**En una membrana** a més se sumen la tensió lateral dins la bicapa i la pressió hidrostàtica de l'aigua (Jähnig, 1996).

**Al nostre projecte:** σ = 299 bar, però la mitjana és 1,3 bar, i cada nanosegon per separat (sense comptar el pas 0) ja dona entre 1,0 i 1,4 bar.

**Compte amb el pas 0.** A la primera línia del log, `PRESSAVG` fa la mitjana d'un sol pas, així que és un valor instantani (136 bar). En una mitjana acumulada aquest punt pesa 1/n i tarda molt a diluir-se: sembla que la pressió "baixa" durant 1–2 ns, però és un artefacte. A la figura l'hem deixat, com a l'informe: per això la corba comença alta i s'estabilitza al cap d'uns 2 ns, a 1,3 bar. Sense aquest punt la mitjana seria 1,2 bar.

---

## 8. Funció de distribució radial g(r)

**Idea bàsica.** Agafem un àtom A i comptem quants àtoms B hi ha en una closca esfèrica de radi r i gruix Δr. Ho dividim pel que hi hauria si B estigués repartit uniformement (gas ideal amb la mateixa densitat):

  g(r) = ⟨n_B(r, r+Δr)⟩ / (4π r² Δr · ρ_B)

- **g = 0:** cap B a aquella distància (massa a prop, repulsió).
- **g > 1 (pic):** B s'acumula a aquella distància (capa de coordinació).
- **g → 1 lluny:** ja no hi ha correlació.

**Per què normalitzem en una membrana?** ρ_B és la densitat mitjana de tota la caixa, però els ions només són a l'aigua (la membrana ocupa una part del volum). Al voltant d'un cap de lípid, la densitat local "lluny" no és la de la caixa. Per això dividim cada g(r) pel seu valor mitjà entre 8 i 10 Å: la cua queda a 1 i els pics es poden comparar.

**Al nostre projecte:**

| Parell | Pic | Què vol dir |
|---|---|---|
| O_w–H_w | 1,85 Å | enllaç d'hidrogen aigua–aigua |
| O_w–Na⁺ | 2,35 Å (g ≈ 10) | capa d'hidratació del sodi (oxígens cap al catió) |
| H_w–Cl⁻ | 2,25 Å (g ≈ 4) | capa d'hidratació del clorur (hidrògens cap a l'anió) |
| P–Na⁺ | 3,65 Å (g ≈ 4) | sodi enganxat al fosfat |
| P–Cl⁻ | g < 0,5 fins a 6 Å | clorur repel·lit pel fosfat |
| N–Cl⁻ | 4,55 Å (g ≈ 1,7–1,9) | clorur atret per la colina (apantallada pels metils) |
| N–Na⁺ | 5,45 Å | no és atracció: és el Na⁺ del fosfat veí |

---

## 9. Nombre de coordinació N(r)

**Idea bàsica.** Quants veïns B té de mitjana un àtom A dins d'un radi r. S'obté integrant la g(r):

  N(r) = 4π ρ_B ∫₀ʳ g(r′) r′² dr′

S'integra fins al **primer mínim** de la g(r) per comptar la primera capa.

**Compte:** si B és molt diluït (ions), ρ_B és petita i N surt minúscul. No vol dir que hi hagi poca estructura.

**Al nostre projecte:** O_w–H_w: N(2,45 Å) = 1,79. Reescalant per densitats: ~5,5 aigües al voltant de cada Na⁺ i ~7,3 hidrògens al voltant de cada Cl⁻. A 6 Å d'un fosfat: N(Na⁺) = 0,089 i N(Cl⁻) = 0,006, és a dir, 15 vegades més sodi.

---

## 10. Enllaços d'hidrogen

**Idea bàsica.** Atracció forta (sobretot electrostàtica) entre un H unit a un àtom electronegatiu (donador, O–H) i un altre àtom electronegatiu (acceptor, O). En aigua líquida, cada molècula fa ~3,5–4 enllaços (en dona 2 i n'accepta 2 de mitjana, alguns trencats per l'agitació tèrmica).

**Criteri geomètric:** distància donador–acceptor ≤ 3,6 Å i angle ≤ 30°.

**Per què VMD en compta pocs (2,18):** només compta aigua–aigua, no veu els enllaços que travessen la caixa periòdica i el criteri d'angle és estricte.

**Comprovació amb la g(r):** cada oxigen té 1,79 H veïns (acceptats). Si en dona tants com n'accepta: 2 × 1,79 ≈ 3,6 per molècula.

**Al nostre projecte:** amb la g(r), 3,62 (283 K) → 3,58 (303 K) → 3,53 (323 K): la calor trenca enllaços (−2,7 %). El recompte de VMD baixa més, 2,29 → 2,18 → 2,09 (−9 %), perquè només accepta enllaços gairebé rectes: la calor en doblega més dels que en trenca.

---

## 11. Propietats de la membrana

**Àrea per lípid (A_L).** Àrea de la caixa en el pla (x·y) dividida pel nombre de lípids d'una capa. Indica com d'empaquetats estan. Referència: 59,8 Å² (experimental 60,6 Å²).

**Gruix D_HH.** Distància entre els plans dels fòsfors de les dues capes. Referència: 36,1 Å (experimental 35,3 Å).

**Paràmetre d'ordre S_CD.** Mesura com d'alineades estan les cues amb la normal:

  S_CD = ⟨(3 cos²θ − 1) / 2⟩, θ = angle entre l'enllaç C–H i la normal

|S_CD| = 0,5 vol dir totalment ordenat i 0 vol dir orientació a l'atzar. Es mesura experimentalment per RMN de deuteri. Referència: 0,19.

**Mòdul de compressibilitat d'àrea K_A.** Com de difícil és estirar la membrana. Es calcula de les fluctuacions de l'àrea total A:

  K_A = k_B T ⟨A⟩ / ⟨δA²⟩

Poques fluctuacions vol dir membrana rígida. Referència: 290 mN/m (experimental ~243).

**Difusió lateral D_lat.** Com de ràpid es mouen els lípids en el pla. Del desplaçament quadràtic mitjà en 2D: MSD(t) ≈ 4·D·t. Referència: 1,07 × 10⁻⁷ cm²/s.

---

## 12. Estadística: errors i mida del sistema

**Correlació temporal.** Dos fotogrames separats 5 ps són gairebé iguals. Si féssim l'error com si fossin independents, l'infravaloraríem.

**Mitjanes per blocs.** Partim la trajectòria (els últims 9 ns) en blocs prou llargs perquè siguin independents. L'error és la desviació estàndard de les mitjanes dels blocs dividida per √(nombre de blocs) (SEM).

**Per què 1/√N.** Una mitjana sobre N lípids independents té un error que baixa com 1/√N. Amb el triple de lípids, l'error baixa ~1,7 vegades.

**Propietats locals i col·lectives.**
- **Locals** (àrea mitjana, gruix, ordre, g(r)): depenen de l'entorn immediat i no canvien amb la mida.
- **Col·lectives** (difusió): depenen dels fluxos de tota la membrana i sí que canvien amb la mida de la caixa (artefacte de les condicions periòdiques: un lípid que es mou arrossega les seves pròpies imatges).
- **K_A, un cas a part:** surt de la variància de l'àrea, que oscil·la lentament (temps de correlació ~1 ns). Amb 10 ns tenim només 4–9 mostres independents i un error del ±50 %, així que la seva variació amb la mida no és significativa. Les ondulacions, de fet, predirien l'efecte contrari: com més gran la caixa, més tova (K_A més baix).

**Al nostre projecte:** error de l'àrea 0,80 → 0,43 → 0,30 Å² (64 → 128 → 192 lípids). K_A 209 → 290 → 362 mN/m (dins de l'error de ±50 %). D_lat 0,48 → 1,07 → 1,46 × 10⁻⁷ cm²/s.

**Convergència: propietats ràpides i lentes.** Una mitjana només és fiable si la simulació és molt més llarga que el temps que triga la propietat a "oblidar" el seu valor (temps de correlació).
- **Ràpides (picosegons):** temperatura, energia, enllaços d'H de l'aigua, capes d'hidratació dels ions. Convergeixen en 1 ns.
- **Lentes (nanosegons o més):** oscil·lacions de l'àrea (i per tant K_A, que surt de la seva variància), difusió lateral, ions que s'han de desplaçar fins als caps polars.
- **Trampa:** amb una simulació massa curta l'error per blocs surt massa petit, perquè els blocs no són independents. La mitjana sembla precisa però és esbiaixada.

**Al nostre projecte (1 ns vs 10 ns, sistema base):** temperatura 302,2 vs 302,3 K; enllaços d'H (de la g(r)) 3,58 vs 3,58; àrea 60,4 ± 0,1 vs 59,8 ± 0,4 Å²; K_A 2004 vs 290 mN/m; D_lat 3,3 vs 1,07 × 10⁻⁷ cm²/s; contactes Na⁺–fosfat 0,6 el primer ns vs ~3 als últims. El contacte del sodi encara creix a 10 ns.

---

## 13. Efecte de la temperatura (pregunta 1)

**Idea bàsica.** Tot és una competició entre l'energia tèrmica (k_B·T) i les atraccions (Van der Waals entre cues, enllaços d'hidrogen, Coulomb). Més temperatura vol dir més desordre.

**Què passa amb la calor:**
- Les cues fan més **defectes gauche** (torsions de 120°), s'escurcen i ocupen més amplada: l'àrea creix i el gruix baixa.
- L'ordre de les cues baixa.
- L'aigua perd enllaços d'hidrogen.
- Els lípids es mouen més ràpid.

**Al nostre projecte (283 → 323 K):** àrea +7,6 %, gruix −0,9 Å, ordre −18 %, enllaços d'H −2,7 %, difusió ×4. A 283 K hauria de ser gel però queda en fluid sobrerefredat: formar gel requereix molt més de 10 ns.

---

## 14. Colesterol (pregunta 3)

**Idea bàsica.** El colesterol és una molècula petita i rígida (quatre anells plans) amb un grup –OH. Se situa entre els fosfolípids: l'–OH a l'altura dels carbonils (fa enllaços d'hidrogen amb l'aigua i els èsters) i els anells entre les cues.

**Efecte de condensació.** Els anells rígids eviten que les cues es dobleguin: les cues s'estiren, la membrana es fa més gruixuda, més ordenada, més rígida i ocupa menys àrea. És la **fase líquida ordenada (Lo)**: ordenada com un gel, però els lípids encara difonen.

**Al nostre projecte (30 % colesterol: 45 DMPC + 19 colesterol per capa):** àrea per molècula 59,8 → 43,8 Å² (−27 %), gruix +6,7 Å, ordre 0,19 → 0,31, K_A ×2,2, difusió del DMPC −40 %, l'aigua penetra ~5 Å menys i hi ha menys Na⁺ als fosfats.

---

## 15. Rendiment: per què la GPU i la CPU

**GPU.** Té milers de nuclis senzills que fan la mateixa operació sobre dades diferents. El càlcul de forces entre parells d'àtoms és exactament això. NAMD 3 amb CUDA fa a la GPU les forces i també la integració.

**CPU com a coll d'ampolla.** Quan la GPU fa la feina pesada, la CPU (que prepara dades, coordina i escriu fitxers) passa a ser la part lenta. Per això l'actualització de la BIOS (que millora la CPU) també va ajudar.

**Calor.** Un processador massa calent baixa la freqüència (thermal throttling) o s'apaga. Netejar els ventiladors va evitar caigudes i va mantenir la velocitat. Per la mateixa raó, una simulació darrere l'altra és més ràpid que totes alhora.

**Linux (WSL).** NAMD va millor a Linux, i escriure els fitxers al disc de Linux va evitar els errors de permisos de les carpetes de Windows.

---

## 16. Glossari ràpid

| Terme | Significat |
|---|---|
| Å (àngstrom) | 10⁻¹⁰ m, la mida d'un àtom |
| fs, ps, ns | femto-, pico-, nanosegon (10⁻¹⁵, 10⁻¹², 10⁻⁹ s) |
| Bicapa | doble capa de lípids, cues cap a dins |
| Zwitterió | molècula neutra amb una càrrega + i una − |
| Capa d'hidratació | aigües orientades al voltant d'un ió |
| Defecte gauche | torsió de 120° en una cadena, que l'escurça |
| PBC | condicions periòdiques de contorn |
| PME | mètode per calcular l'electrostàtica completa |
| NPT | nombre de partícules, pressió i temperatura constants |
| Virial | Σ r·F, la part de forces de la pressió |
| SEM | error estàndard de la mitjana |
| T_m | temperatura de transició gel–fluid (DMPC ≈ 297 K) |
| Lα, Lo, gel | fases fluida, líquida ordenada i gel |
