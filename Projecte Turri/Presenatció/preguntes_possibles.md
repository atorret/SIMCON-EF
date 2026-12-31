# Preguntes possibles — Simulació d'una membrana cel·lular (DMPC + NaCl)

Preguntes que et poden fer després de l'exposició, ordenades per dificultat. Cada resposta està pensada per dir-la en veu alta en 20–40 segons. Les marcades amb **→ B*n*** tenen una diapositiva de reserva al final del deck (B1–B7) que pots ensenyar.

Totes les xifres surten del nostre informe (`report/report.tex`) i dels fitxers de NAMD.

| Reserva | Diapositiva | Tema | Preguntes |
|---|---|---|---|
| B1 | 16 | Paràmetres de la simulació | 23, 24, 32, 33 |
| B2 | 17 | Com es calculen g(r) i N(r) | 5, 14, 15, 16 |
| B3 | 18 | Per què 2,18 enllaços d'H | 12, 13 |
| B4 | 19 | Per què la pressió oscil·la | 11 |
| B5 | 20 | Ordre de les cues i fase gel (Q1) | 19, 27 |
| B6 | 21 | Mida de la caixa i durada (Q2) | 28, 29, 30 |
| B7 | 22 | Què més canvia el colesterol (Q3) | 22, 35, 36 |

---

## Nivell 1 · Bàsiques (comprensió general)

**1. Què és exactament el que heu simulat?**
Una bicapa de 128 fosfolípids DMPC (64 per capa) envoltada de 6400 molècules d'aigua i 17 Na⁺ + 17 Cl⁻, que equival a NaCl 0,15 M, la concentració fisiològica. Tot en una caixa periòdica de 64 × 64 × 91 Å a 303 K. És un model mínim d'una membrana cel·lular.

**2. Per què DMPC i no un altre lípid?**
És el fosfolípid model per excel·lència: té cues saturades curtes (14 carbonis), està molt ben estudiat experimentalment (àrea per lípid, gruix, ordre) i a 303 K és fluid, com una membrana biològica. Això ens permet validar la simulació amb dades de raigs X.

**3. Què és la dinàmica molecular?**
Integrem les equacions de Newton per a cada àtom: calculem la força que fan tots els altres àtoms (enllaços, angles, Van der Waals i Coulomb), movem els àtoms un pas de temps de 2 fs i repetim. Fent-ho 5 milions de vegades obtenim 10 ns de trajectòria, i en fem mitjanes per obtenir propietats macroscòpiques.

**4. Per què 0,15 M de NaCl?**
És la força iònica del medi fisiològic (sèrum, citoplasma aproximadament). A més, els ions ens permeten estudiar com les forces elèctriques ordenen la interfície.

**5. Què és una g(r)?**
La funció de distribució radial: compara quants àtoms de tipus B hi ha a una distància r d'un àtom A amb els que hi hauria si estiguessin repartits a l'atzar. Un pic (g > 1) vol dir que B s'acumula a aquella distància; g < 1 vol dir que se n'aparta; g → 1 lluny, perquè ja no hi ha correlació. → B2

**6. Què vol dir que el sistema està equilibrat?**
Que les propietats ja no deriven amb el temps: l'energia total fluctua al voltant d'una mitjana constant (−45,3 × 10³ kcal/mol), la temperatura es manté a 302,3 ± 1,5 K i la pressió mitjana és 1,3 bar. Només a partir d'aquí té sentit fer mitjanes.

**7. Quant ha durat cada simulació?**
10 ns de producció per sistema, 2000 fotogrames (un cada 5 ps). Abans, unes 1,9 ns d'equilibratge. L'enunciat suggeria 0,25 ns: n'hem fet 40 vegades més. La diapositiva 8 compara què hauríem obtingut amb només 1 ns.

**8. Quantes simulacions heu fet?**
Sis: la de referència (128 DMPC, 303 K), dues de temperatura (283 i 323 K), dues de mida (64 i 192 lípids) i una amb un 30 % de colesterol.

**9. Quins programes heu fet servir?**
CHARMM-GUI per construir els sistemes, NAMD 3 amb CUDA (a la GPU) per simular, VMD amb scripts Tcl per analitzar g(r), N(r) i enllaços d'hidrogen, i Python per a l'àrea, el gruix, el paràmetre d'ordre, la difusió i els gràfics.

**10. Per què el sodi s'enganxa al fosfat i el clorur a la colina?**
Per les forces elèctriques. El fosfat té càrrega negativa i atrau el Na⁺; la colina (N⁺(CH₃)₃) és positiva i atrau el Cl⁻. El Na⁺ és petit i té molta densitat de càrrega, i per això el pic P–Na⁺ és molt marcat (3,65 Å, g ≈ 4). La colina té la càrrega amagada darrere de tres grups metil, i per això el pic N–Cl⁻ és més feble i més lluny (4,55 Å).

---

## Nivell 2 · Intermèdies (mètode i interpretació)

**11. Per què la pressió oscil·la ±300 bar si heu fixat 1 atm?**
La pressió instantània es calcula a partir del virial (les forces) a cada pas, en una caixa molt petita (~3,7 × 10⁵ Å³). Les fluctuacions escalen com 1/√V, i l'aigua és gairebé incompressible: un canvi de volum del 0,1 % ja canvia la pressió uns 20 bar. A més, en una membrana la tensió lateral de la bicapa i la pressió de l'aigua se sumen al mateix tensor (Jähnig, 1996). L'única cosa amb sentit és la mitjana: 1,3 bar, i cada nanosegon per separat (sense comptar el pas 0) ja dona entre 1,0 i 1,4 bar. És una propietat ràpida però sorollosa: més temps no canvia el valor, només fa més petita la barra d'error. → B4

**12. Per què VMD només compta 2,18 enllaços d'hidrogen per aigua si n'hi hauria d'haver uns 4?**
És un efecte de com compta, no de l'aigua. (1) Seleccionem només aigua–aigua (`resname TIP3`): els enllaços de l'aigua de la interfície amb els oxígens dels lípids no es compten. (2) L'eina d'enllaços d'hidrogen de VMD no té en compte les condicions periòdiques, així que es perd els enllaços que travessen una cara de la caixa. (3) El criteri d'angle de 30° és estricte i descarta enllaços doblegats per l'agitació tèrmica. Si integrem la g(r) O–H fins al primer mínim (2,45 Å), cada oxigen té 1,79 hidrògens veïns (enllaços acceptats); com que de mitjana se'n donen tants com se n'accepten, 2 × 1,79 ≈ 3,6 enllaços per molècula, com en l'aigua real. → B3

**13. Com definiu un enllaç d'hidrogen?**
Criteri geomètric de l'enunciat: distància donador–acceptor ≤ 3,6 Å i angle ≤ 30°. Comptem 2·N_HB / N_aigua, perquè cada enllaç el comparteixen dues molècules.

**14. Com es calcula el nombre de coordinació N(r)?**
Integrant la g(r): N(r) = 4πρ ∫₀ʳ g(r′) r′² dr′, on ρ és la densitat de l'espècie veïna. Normalment s'integra fins al primer mínim de la g(r) i surt el nombre de veïns de la primera capa. → B2

**15. Per què els N(r) dels ions són tan petits (0,015)?**
Perquè ρ és la densitat d'ions, i n'hi ha molt pocs: 17 ions entre 6400 aigües. Si es reescala amb les densitats, surten unes 5,5 molècules d'aigua a la primera capa d'hidratació del Na⁺ i 7,3 hidrògens al voltant del Cl⁻, que coincideixen amb els valors coneguts.

**16. Per què heu normalitzat les g(r) perquè acabin a 1?**
En una membrana, l'aigua i els ions només ocupen una part de la caixa, però la densitat que VMD fa servir és la de tota la caixa. Per això la g(r) d'un ió al voltant d'un cap de lípid no tendeix exactament a 1. Les dividim pel seu valor mitjà entre 8 i 10 Å perquè la cua quedi a 1 i es puguin comparar alçades de pics. Les posicions dels pics no canvien.

**17. Què és l'àrea per lípid i com la calculeu?**
L'àrea de la caixa en el pla de la membrana (x·y) dividida pel nombre de lípids d'una capa (64). Al sistema de referència dona 59,8 ± 0,4 Å², davant dels 60,6 ± 0,5 Å² experimentals (raigs X, Kučerka 2011).

**18. I el gruix?**
D_HH: la distància mitjana entre els plans dels fòsfors de les dues capes. 36,1 ± 0,2 Å davant de 35,3 Å experimentals (+2,2 %).

**19. Què és el paràmetre d'ordre S_CD?**
S_CD = ⟨(3 cos²θ − 1)/2⟩, on θ és l'angle entre cada enllaç C–H de la cua i la normal de la membrana. |S_CD| = 0,5 correspondria a una cua totalment estirada i paral·lela a la normal, i 0 a una orientació a l'atzar. És el que mesura la RMN de deuteri. → B5

**20. Per què heu triat 64, 128 i 192 lípids en lloc de 50, 100 i 150?**
Perquè 64 i 192 són múltiples simètrics de la referència (32 i 96 per capa). Així la referència és exactament el sistema del mig i totes les caixes es construeixen igual: mateixa hidratació (50 aigües per lípid) i mateixa sal.

**21. Per què heu triat el colesterol per a la pregunta 3?**
Perquè és el component que més canvia l'estructura (30–40 % de les membranes plasmàtiques animals) i és neutre: la interfície amb el NaCl continua sent comparable amb la referència. Altres opcions serien lípids insaturats (POPC), lípids carregats (PS, PIP₂), Ca²⁺ o proteïnes.

**22. Què és l'efecte de condensació del colesterol?**
Els anells rígids i plans del colesterol s'encaixen entre les cues saturades, eviten que es dobleguin (defectes gauche) i les estiren. Resultat: l'àrea per molècula baixa un 27 % (59,8 → 43,8 Å²), el gruix puja 6,7 Å, l'ordre passa de 0,19 a 0,31 (fase líquida ordenada) i la rigidesa K_A es multiplica per 2,2.

**23. Quins termòstat i baròstat feu servir?**
Termòstat de Langevin (fricció 1 ps⁻¹) a 303,15 K i pistó de Langevin (Nosé–Hoover) a 1 atm, amb cel·la flexible: x i y canvien junts (proporció constant) i z de manera independent, perquè la membrana pugui canviar d'àrea i de gruix per separat. → B1

**24. Com s'equilibra el sistema abans de la producció?**
Sis passos de CHARMM-GUI: minimització d'energia (10 000 passos), després 3 × 125 ps a 1 fs (els dos primers a volum constant, el tercer a pressió constant) i 3 × 500 ps a 2 fs, alliberant a poc a poc les restriccions sobre els caps (posició dels fòsfors) i les cues (diedres). En total unes 1,9 ns.

**25. Com calculeu els errors?**
Per mitjanes per blocs sobre els últims 9 ns (descartem el primer 10 %): partim la trajectòria en blocs prou llargs perquè siguin independents i l'error és la desviació estàndard de la mitjana dels blocs (SEM). Així es té en compte que fotogrames consecutius estan correlacionats.

**26. Per què la GPU va tant més ràpid?**
El càlcul de forces entre parells d'àtoms és el mateix càlcul repetit milions de vegades, i una GPU té milers de nuclis que el fan en paral·lel. NAMD 3 amb CUDA hi passa les forces i la integració; la CPU (10 fils) només coordina. Per això, un cop a la GPU, la CPU es converteix en el coll d'ampolla.

---

## Nivell 3 · Avançades (crítiques i límits)

**27. A 283 K el DMPC hauria de ser gel. Per què el vostre continua fluid?**
Bona observació. La transició principal del DMPC és a T_m ≈ 297 K (24 °C), i en gel l'àrea seria ~47 Å². La nostra simulació a 283 K dona 58,6 Å²: és un fluid sobrerefredat. Nuclear un domini de gel requereix molt més de 10 ns. Capturem la tendència tèrmica (més ordre, menys àrea) però no la transició de fase. → B5

**28. Per què K_A canvia amb la mida si les mitjanes no canvien?**
Bona pregunta, perquè la resposta és que probablement no canvia: la tendència (209 → 290 → 362 mN/m) està dins de l'error. K_A = k_B·T·⟨A⟩ / ⟨δA²⟩ surt de la **variància** de l'àrea, i l'àrea oscil·la lentament: el seu temps de correlació és d'~1 ns (0,5 ns a 192 lípids). En 9 ns útils només tenim 4–9 mostres independents, i una variància calculada amb tan poques mostres té un error del ±50–70 %. Prova: si calculem K_A per meitats de la trajectòria surten valors molt diferents (p. ex. 500 i 648 al sistema base, davant de 290 amb tota la trajectòria), perquè les derives lentes de l'àrea dominen la variància. És el mateix efecte que donava K_A = 2004 amb només 1 ns. Per la mateixa raó, el +19 % respecte a l'experimental (~243 mN/m) tampoc és significatiu.
*Compte:* les ondulacions de la membrana no expliquen la nostra tendència. Una caixa més gran admet ondulacions més llargues, que deixen canviar l'àrea projectada sense estirar els lípids: farien la membrana **més tova** (K_A més baix) com més gran és la caixa, just al revés del que veiem. La difusió sí que depèn realment de la mida (acoblament hidrodinàmic amb les imatges periòdiques). → B6

**29. I per què la difusió lateral és més lenta en caixes petites?**
És un artefacte de les condicions periòdiques: quan un lípid es mou, el flux que genera interacciona amb les seves pròpies imatges periòdiques i el frena. D_lat es triplica de 64 a 192 lípids (0,48 → 1,46 × 10⁻⁷ cm²/s). Per a valors quantitatius caldria una caixa més gran o una correcció de mida finita. → B6

**30. 10 ns són suficients? I 1 ns no n'hauria tingut prou?**
Ho vam comprovar analitzant només el primer nanosegon del sistema base (diapositiva 8). Les propietats ràpides ja surten bé en 1 ns: temperatura (302,2 vs 302,3 K), enllaços d'H per aigua (3,58 vs 3,58, de la g(r)) i les capes d'hidratació (pic Na⁺–O a 2,35 Å en tots dos). Les lentes no: l'àrea surt 60,4 ± 0,1 Å² en lloc de 59,8 ± 0,4 (l'error d'1 ns és massa petit perquè la simulació és més curta que el temps de correlació), K_A surt 2004 mN/m en lloc de 290 (×7) perquè en 1 ns l'àrea no ha tingut temps de fer les oscil·lacions lentes, la difusió surt ×3 massa alta (3,3 vs 1,07 × 10⁻⁷ cm²/s) i el sodi encara no ha arribat als fosfats (0,6 contactes Na⁺–P el primer ns, ~3 als últims). Per a l'àrea, el gruix, l'ordre i les g(r) de l'aigua, 10 ns són suficients. El contacte Na⁺–fosfat encara creix a 10 ns, així que el pic de 3,65 Å és una cota inferior. Tampoc són suficients per a processos lents: la formació d'una fase gel, la separació de fases amb colesterol o el flip-flop del colesterol entre capes (microsegons o més). → B6

**31. TIP3P és un bon model d'aigua?**
És el model amb què es va parametritzar CHARMM36, i per això és l'obligat amb aquest camp de forces. Té limitacions coneguides (difon massa ràpid, estructura una mica massa feble), però la densitat que obtenim coincideix amb l'experimental en menys d'un 2 % a les tres temperatures.

**32. Per què feu servir un tall de 12 Å? No perdeu interaccions elèctriques?**
El tall de 12 Å (amb commutació des de 10 Å) és només per a Van der Waals. L'electrostàtica es calcula sencera amb PME (Particle Mesh Ewald), que suma la part de llarg abast a l'espai recíproc a cada pas. És clau aquí perquè tot el treball parla de forces elèctriques. → B1

**33. Per què podeu fer servir un pas de 2 fs?**
Perquè fixem la longitud de tots els enllaços amb hidrogen (`rigidBonds all`, SHAKE/SETTLE). Les vibracions C–H i O–H són les més ràpides (~10 fs de període); sense fixar-les caldria 1 fs o menys.

**34. El pic N–Na⁺ a 5,45 Å no contradiu que el sodi és repel·lit per la colina?**
No. No és una atracció directa: és el rastre del Na⁺ enganxat al fosfat del mateix lípid. El fosfat i la colina estan separats uns 4,5 Å al llarg del dipol P–N, de manera que el Na⁺ lligat al fosfat apareix a ~5,5 Å del nitrogen. Per sota de ~4,5 Å no hi ha cap Na⁺.

**35. Com afecta el colesterol als ions?**
Hi ha menys Na⁺ coordinat amb els fosfats: N(P–Na⁺) baixa de 0,014 a 0,004. El colesterol separa els caps dels lípids i en dificulta l'accés. A més, l'aigua penetra uns 5 Å menys cap al centre de la bicapa, i la difusió del DMPC baixa un 40 %. → B7

**36. Per què l'àrea amb colesterol és "per molècula" i no "per lípid"?**
Perquè dividim l'àrea de la caixa entre totes les molècules d'una capa (45 DMPC + 19 colesterol). El colesterol ocupa menys àrea que un DMPC, i per això part de la baixada del 27 % és per composició i part és condensació real de les cues. L'augment de gruix i d'ordre sí que és una prova directa de la condensació.

**37. Per què executar les simulacions una darrere l'altra és més ràpid que en paral·lel?**
Perquè totes comparteixen la mateixa GPU i la mateixa CPU, que ja era el coll d'ampolla. En paral·lel competeixen pels recursos i l'ordinador s'escalfa i baixa freqüència (thermal throttling). Una per una, cada simulació té tota la màquina i la temperatura es manté.

**38. Les vostres conclusions depenen del camp de forces?**
En part, sí. CHARMM36m està validat per a bicapes (àrea, gruix, ordre) i ho comprovem: tot dins d'un ~2 % de l'experiment. Però els detalls dels ions (alçada del pic P–Na⁺) són sensibles als paràmetres: alguns estudis troben que els camps de forces clàssics sobreestimen la unió del Na⁺ als fosfats. Les tendències qualitatives (Na⁺ al fosfat, Cl⁻ a la colina) són robustes.

---

## Preguntes "trampa" i com respondre-les

- **"Si la pressió fa 1,3 bar i no 1,013, no està malament?"** La diferència (0,3 bar) és molt més petita que les fluctuacions (σ = 299 bar); l'error estadístic de la mitjana és de l'ordre de diversos bar. És compatible amb 1 atm.
- **"Les g(r) normalitzades no són trampa?"** No: només canvien l'escala vertical per compensar la geometria de capa. Les posicions dels pics i quin ió s'acumula on no canvien.
- **"Per què no 0,25 ns com deia l'enunciat?"** Perquè amb 17 ions, en 0,25 ns hi ha massa pocs contactes per tenir g(r) fiables. L'acceleració ens va permetre 40 vegades més mostreig.
- **"El 60× de millora és real?"** És el producte de les tres millores mesurades: GPU 3 h → 20 min (9×), firmware i ventiladors 9 h → 2 h (4,5×), BIOS 9 h → 6 h (1,5×); 9 × 4,5 × 1,5 ≈ 60. Cada pas es va mesurar per separat i en simulacions diferents, així que és una estimació: suposa que cada millora s'aplica sobre l'anterior (diapositiva 7).

## Si no saps la resposta

"Bona pregunta; no ho hem estudiat directament, però el que esperaria és… perquè…". Respon amb física (forces elèctriques, energia tèrmica contra cohesió, mida i temps finits) i, si cal, digues quina simulació ho comprovaria.
