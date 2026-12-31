# Guió de l'exposició — Simulació d'una membrana cel·lular (10 min)

## 1. Simulació d'una membrana cel·lular  (0:20)

Hola, soc l'Arnau. En aquest projecte construïm un model realista d'una membrana cel·lular: una bicapa de fosfolípids DMPC en aigua salada, simulada àtom a àtom amb NAMD. En deu minuts us explicaré què hem simulat, com ho hem fet prou ràpid i què n'hem après.

## 2. Una membrana realista, explicada àtom a àtom  (0:45)

Això és amb què treballem: el DMPC, un fosfolípid. El seu cap té una colina positiva i un fosfat negatiu, units a través del glicerol a dues cues saturades de 14 carbonis que eviten l'aigua. 128 d'aquests lípids formen la nostra bicapa, en aigua amb sal 0,15 molar. El pla: construir el sistema amb CHARMM-GUI, simular-lo amb NAMD i analitzar-lo: termodinàmica, estructura amb set g(r) i enllaços d'hidrogen. Després comparem: com canvia amb la temperatura, amb la mida del sistema, que posa a prova l'estadística, i amb més realisme, afegint-hi colesterol.

## 3. Configuració de la simulació  (0:30)

Els sis sistemes surten de CHARMM-GUI amb aigua TIP3P i NaCl 0,15 molar, a pressió i temperatura constants i amb un pas de temps de 2 femtosegons. El sistema de referència té 128 lípids DMPC a 303 K. La pregunta 1 el torna a simular a 283 i 323 K, la pregunta 2 fa servir 64 i 192 lípids, i la pregunta 3 canvia el 30 % dels lípids per colesterol. Cada simulació dura 10 nanosegons.

## 4. Flux de treball de la simulació  (0:45)

Totes les simulacions segueixen el mateix procés. CHARMM-GUI construeix la caixa. Després venen dues etapes a la GPU amb NAMD: sis passos d'equilibratge minimitzen l'energia i alliberen pas a pas les restriccions sobre els caps i les cues, mentre el pas de temps puja d'1 a 2 femtosegons; i la producció fa 1 nanosegon i s'allarga nou vegades, fins a 10 nanosegons i 2000 fotogrames. Després ve el postprocessament: un script Tcl de VMD calcula g(r), N(r), enllaços d'hidrogen, àrea i gruix, i Python compara els sis sistemes. Tot està automatitzat i es pot reprendre, i això ens porta al repte de debò: la velocitat.

## 5. Pas 1: de la CPU a la GPU  (0:50)

La velocitat va ser el nostre problema tècnic més gran, i el vam resoldre en tres passos. Pas u: de la CPU a la targeta gràfica. Només amb la CPU, la primera etapa d'equilibratge, el pas 6.1, trigaria unes tres hores segons l'estimació, així que sis sistemes de 10 nanosegons eren impossibles en un quadrimestre. NAMD 3 amb CUDA passa el càlcul de les forces a la GPU, alimentada per deu fils de la CPU. També vam passar a Linux, Ubuntu a WSL, i vam guardar els fitxers al disc de Linux, perquè les carpetes de Windows feien petar les simulacions amb errors de permisos. Amb la GPU, aquell primer pas va baixar a vint minuts.

## 6. Passos 2 i 3: posar a punt la màquina  (0:50)

Amb la GPU funcionant, vam posar a punt la mateixa màquina. El pas dos tenia dues parts: vam actualitzar el firmware de la GPU per treure tot el rendiment de la targeta, i vam netejar els ventiladors, perquè les simulacions de nit havien fet caure l'ordinador, molt probablement per la calor. Aquesta és la foto d'aquella neteja. Junts, van fer que una simulació de nou hores passés a dues: quatre vegades i mitja més ràpid. El pas tres, actualitzar la BIOS, va donar un guany més petit: de nou hores a sis. La CPU va continuar sent el principal coll d'ampolla, i executar els sistemes un darrere l'altre va ser més ràpid i més fresc que en paral·lel.

## 7. Resultat: tres passos, tres acceleracions  (0:35)

Aquí teniu els tres passos junts, en hores. Les barres ratllades són l'abans, les de colors el després. La GPU va fer passar el pas d'equilibratge 6.1 de tres hores a vint minuts, nou vegades més ràpid. El firmware i els ventiladors nets van baixar una simulació de nou hores a dues. La BIOS, de nou a sis. Multiplicant-ho, surt unes seixanta vegades més ràpid, tot i que és només una estimació, perquè les millores es van mesurar en simulacions diferents. Això és el que ens va permetre fer 10 nanosegons en lloc d'un. Canvien els resultats? Comparem-ho.

## 8. 1 ns només és suficient per a les propietats ràpides  (0:40)

De debò importen els 10 nanosegons? Vam analitzar només el primer nanosegon. Les propietats ràpides ja surten bé: la temperatura, els enllaços d'hidrogen de l'aigua i les capes d'hidratació. Les lentes no. L'àrea sembla precisa en 1 nanosegon però no veu les oscil·lacions lentes, així que la rigidesa surt set vegades massa alta i la difusió tres vegades massa ràpida. Per tant, calien els 10 nanosegons. I fins i tot 10 nanosegons són just els necessaris per a les lentes: l'àrea triga uns dos nanosegons i mig a oblidar el seu passat, així que la simulació només conté unes quantes mostres independents, i la rigidesa i la difusió tenen un error de desenes per cent.

## 9. Termodinàmica: el sistema està equilibrat  (0:40)

Primer: la simulació té sentit físic? L'energia total fluctua al voltant d'una mitjana constant, i el termòstat manté la temperatura a 302 K, sobre l'objectiu de 303 K. La pressió fa por: oscil·la uns 300 bar. Però l'aigua és gairebé incompressible, així que en una caixa petita un canvi minúscul de volum provoca un canvi enorme de pressió, com va explicar Jähnig el 1996. El que importa és la mitjana, que s'estabilitza a 1,3 bar, pràcticament l'atmosfera que vam imposar. El sistema està equilibrat.

## 10. Validació: els nostres valors coincideixen amb l'experiment  (0:45)

Abans de respondre les preguntes, vam comparar els nostres valors amb l'experiment. La densitat de l'aigua lluny de la membrana difereix menys d'un 2 % de l'experimental a les tres temperatures, i la distància de l'enllaç d'hidrogen, 1,85 àngstroms, coincideix amb la difracció de neutrons. Integrant la g(r) O–H surten 1,8 hidrògens per oxigen, és a dir, uns 3,6 enllaços d'hidrogen per molècula, com en l'aigua real; el 2,18 de VMD és més baix per com compta: a la interfície i amb un criteri d'angle estricte. Per a la membrana, l'àrea per lípid i el gruix queden a un 2 % de les dades de raigs X. Només el mòdul d'estirament surt un 19 % alt, però el seu error és d'un 50 %, així que entra dins del soroll.

## 11. Estructura: les forces elèctriques ordenen els ions  (0:55)

Ara l'estructura, amb les forces elèctriques com a fil conductor. Al voltant del fosfat, que és negatiu, el sodi mostra un pic molt marcat a 3,65 àngstroms, amb g propera a 4: el catió, petit i amb molta densitat de càrrega, s'uneix directament als oxígens del fosfat, mentre que el clorur queda apartat. Al voltant de la colina, que és positiva, passa al revés: el clorur hi és atret, amb un pic més feble a 4,55 àngstroms perquè els grups metil apantallen la càrrega, i el sodi hi és repel·lit. Tots dos ions mantenen la seva capa d'hidratació, a 2,35 àngstroms el sodi i a 2,25 el clorur. L'aigua mostra el pic de l'enllaç d'hidrogen a 1,85 àngstroms. VMD només compta 2,18 enllaços d'hidrogen per molècula d'aigua, quan en aigua pura n'hi ha uns quatre; com hem vist a la diapositiva anterior, és un efecte de com es compten.

## 12. La calor fa la membrana més prima i més fluida  (0:35)

Pregunta u: la temperatura. De 283 a 323 K, l'àrea per lípid creix un 7,6 % i la bicapa s'aprima gairebé un àngstrom, perquè les cues es desordenen: el paràmetre d'ordre baixa un 18 %. L'aigua perd gairebé un 3 % dels enllaços d'hidrogen, comptats a partir de la g(r) O–H, i els lípids es difonen quatre vegades més ràpid. Més energia tèrmica lluita contra les mateixes atraccions, així que la calor fa la membrana més prima i més fluida, i el fred la compacta.

## 13. Mateixes mitjanes, menys soroll amb més lípids  (0:25)

Pregunta dos: la mida. Amb 64, 128 i 192 lípids, les mitjanes coincideixen dins d'un 4 %: fins i tot la caixa petita captura l'estructura local. El que canvia és el soroll: l'error de l'àrea baixa de 0,80 a 0,43 i 0,30 àngstroms quadrats, almenys tan ràpid com u entre arrel de N, la corba discontínua. La caixa petita, amb només 8 ions de sodi, té l'estadística d'ions més sorollosa.

## 14. Afegir un 30 % de colesterol ordena la membrana  (0:50)

Pregunta tres: el realisme. Canviem el 30 % del DMPC per colesterol, com a les membranes plasmàtiques dels animals. Al costat del DMPC és més curt: un cap OH molt petit, quatre anells plans i rígids i una cua curta, i aquests anells s'encaixen entre les cues dels lípids. Primer, el DMPC pur. [clic] Amb colesterol, el paràmetre d'ordre augmenta al llarg de tota la cadena, de 0,19 a 0,31 de mitjana. L'àrea per molècula es redueix un 27 %, la bicapa s'engruixeix gairebé 7 àngstroms i la seva rigidesa es duplica de sobres: els anells rígids redrecen les cues i porten la membrana a una fase líquida ordenada. Els passos següents serien afegir lípids carregats, calci o proteïnes.

## 15. Idees clau  (0:35)

Sis idees clau. U: la simulació està equilibrada i coincideix amb l'experiment en un 2 %, i per això sempre validem. Dos: tres acceleracions van fer cada simulació unes seixanta vegades més ràpida; el coll d'ampolla era la màquina, no el codi. Tres: les forces elèctriques ordenen els ions, el sodi al fosfat i el clorur a la colina. Quatre: la calor aprima la membrana i la fa més fluida. Cinc: amb més lípids, les mateixes mitjanes i menys soroll. Sis: el colesterol ordena la membrana i la fa més rígida. Moltes gràcies; si teniu preguntes, endavant.
