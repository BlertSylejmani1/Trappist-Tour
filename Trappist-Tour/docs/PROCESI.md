# Procesi i punës: nga fillimi (64k) deri në 5.871M

Ky dokument përshkruan rrugëtimin e projektit me radhë: çfarë provuam, çfarë funksionoi, çfarë jo,
dhe pse. Kodi i fazave të hershme dhe i eksperimenteve nuk është në repo; këtu ruhen vetëm vlerat
dhe përfundimet. Në repo është vetëm versioni final.

## Përmbledhje

| Faza | Ideja kryesore | Hypervolume |
|---|---|---:|
| 0 | Algoritme evolucionare (NSGA-II, R-NSGA-II, CMA-ES) mbi gjithë vektorin 34-D | 2.33M |
| 1 | Analiza fizike + beam search këmbë pas këmbe | 5.792M |
| 2 | Heuristikë për të ardhmen (si A\*) + rioptimizimi i fundit të turës | 5.812M |
| 2b | Bashkimi i të gjitha run-eve, me verifikim zyrtar dhe zgjedhje optimale të 100 pikave | 5.815M |
| 3 | Eksperimente me idetë e fituesve (kryesisht negative, por me një gabim analize) | – |
| 4 | Hyrje e shkurtuar + frenim pas fly-by-it të parë → tura të shpejta | 5.853M → **5.871M** |
| 5 | Ide shtesë për të shkuar më lart (të gjitha negative) | – |

Rezultati final **5,871,197** është mbi rekordin e tabelës së garës (5,870,437).
Renditja e garës zyrtare: 5,870,437 (vendi i 1-rë), 5,731,152 (i 2-ti), 5,601,396 (i 3-ti).

## Faza 0 – Pikënisja: algoritme evolucionare mbi gjithë vektorin (2.33M)
Qasja e parë e trajtoi problemin si optimizim të përgjithshëm shumë-objektivësh me variabla të
përziera (7 numra të plotë për radhën e planetëve + 27 të vazhdueshëm), me vlerësuesin zyrtar të
ESA-s të pandryshuar. Algoritmet u shtuan njëri pas tjetrit, sa herë që i mëparshmi ngecte:

| Eksperimenti | Ndryshimi në metodë | Hypervolume | Interpretimi |
|---|---|---:|---|
| Shembulli i ESA-s | një zgjidhje e vlefshme e dhënë nga ESA | 64,155 | vetëm pikë referimi |
| 2 | NSGA-II me kryqëzim/mutacion që ruan permutacionin + kërkim lokal Nelder–Mead | 428,506 | përmirësimi i parë i dukshëm |
| 3 | + rafinim adaptiv Gaussian (i frymëzuar nga CMA-ES) | 440,572 | përmirësim i vogël |
| 4 | ndërtues i parë këmbë pas këmbe | 0 | i refuzuar: asnjë zgjidhje brenda kutisë së referimit |
| 5 | R-NSGA-II (NSGA-II me pika referimi) mbi radhë të fiksuar planetësh | 1,048,562 | hap i madh: kërkimi përqendrohet te zona që shpërblen score-i |
| 6 | R-NSGA-II më i madh + CMA-ES | 1,105,301 | +5.4% |
| 7 | "zbulim i permutacioneve": testohen të gjitha radhët që nisin me planetin b, pastaj R-NSGA-II për familjet më të mira | 1,449,988 | +31%; katër familje të vlefshme rrugësh |
| 8 | buxhet më i madh, shumë familje rrugësh + CMA-ES | 2,285,569 | +58% |
| 9 | kërkim lokal "triplet" (3 variabla njëkohësisht mbi dritare 3-planetëshe) | **2,331,795** | +2%; kërkimi u përqendrua te një familje e vetme |
| 10 | 8 radhë planetësh nga literatura, secila e zgjidhur veçmas | 2,098,938 | nuk e kaloi eksperimentin 9 |

Zgjidhja më e mirë e kësaj faze: **2,331,795**, me ~437 m/s karburant te turat më të lira (~1855 ditë).

Idetë kryesore të kësaj faze erdhën nga literatura: R-NSGA-II dhe ndarja sipas permutacioneve
(P. Heine, Bielefeld, 2022), optimizimi me radhë të fiksuar planetësh dhe kërkimi lokal "triplet"
(Shimane & Iiyama, AAS 23-431, 2023), dhe kombinimi algoritëm evolucionar → CMA-ES (Honda Research
Institute, SpOC 2022).

**Mësimi:** algoritmet evolucionare mbi gjithë vektorin 34-D përparojnë ngadalë. Problemi është shumë
"kaotik": një ndryshim i vogël në fillim të turës e ndryshon krejtësisht fundin, dhe shumica e
vlerësimeve shkojnë te trajektore me faza të gabuara (anija mbërrin kur planeti s'është aty).
Përmirësimet e mëdha erdhën vetëm kur kërkimi u bë më i strukturuar (radhë e fiksuar, pika
referimi), dhe kjo tregoi drejtimin për fazën tjetër: të shfrytëzohet struktura e problemit
**këmbë pas këmbe**.

## Faza 1 – Analiza fizike dhe beam search (5.792M)
**Vlerësues i shpejtë.** Rishkruam funksionin zyrtar me numba: rreth 4 herë më i shpejtë, me gabim
~1e-13 krahasuar me pykep. Pa këtë, miliona vlerësimet e kërkimit nuk do të ishin të mundshme.

**Analiza fizike** ndryshoi drejtimin e punës:
- Hyrja nga 10 AU me 10 km/s zgjat natyrshëm ~1500 ditë pa karburant; shkurtimi kushton ~6–9 m/s/ditë.
- Anija mbërrin me ~118 km/s. Fly-by-i i parë më i mirë (planeti b) e kap në orbitë me periudhë
  **≥ ~134 ditë**, pavarësisht drejtimit të hyrjes. Prandaj këmba e parë pas hyrjes zgjat ~130–150 ditë.
- Pra problemi ndahet natyrshëm **këmbë pas këmbe**: çdo fly-by e ul energjinë dhe e shkurton orbitën.

**Algoritmi:** beam search ku çdo këmbë optimizohet si problem 4-D (Nelder–Mead), në dritare kohore.

| Hapi | Hypervolume |
|---|---:|
| Beam i vogël (B = 40) | 5.630M |
| B = 300, të gjithë planetët hyrës | 5.733M |
| + fillime "fizike" (kohët e kalimit të orbitës) | 5.735M |
| + dritare kohore të imta, planeti b i pari | 5.783M |
| Bashkimi i 7 run-eve + polish lokal | 5.792M |

**Zbulim:** fronti nis pothuajse gjithmonë me b → c (në dorëzimin final: 99 nga 100 tura; njëra b → f).
Kjo ka shpjegim fizik (b jep kapjen më të fortë), nuk është rastësi.

**Kthime në rënie:** një run shtesë 2-orësh (4 kërkime, në kompjuter me 4 bërthama) dha vetëm **+749**
(5,791,586 → 5,792,335). Përfundim: më shumë kohë llogaritjeje nuk mjafton; duhet algoritëm më i mirë.

## Faza 2 – Heuristika si A\* (5.812M → 5.815M)
**Problemi i fazës 1:** beam-i i krahasonte gjendjet vetëm me atë që kishte ndodhur (ΔV dhe koha deri
tani), jo me atë që do të ndodhte. Një gjendje me orbitë të "kapur" mirë do të ketë këmbë të shkurtra
më pas, por beam-i nuk e dinte.

**Ideja:** pas çdo planeti llogaritet P_min, periudha më e shkurtër që mund të japë fly-by-i. Mbi
turat tona, koha e mbetur e turës parashikohet nga P_min me korrelacion **0.88–0.97** (pas planetit
të dytë e tutje; pas hyrjes P_min është pothuajse i njëjtë për të gjitha drejtimet, ~134 ditë). Beam-i
rendit sipas `ΔV + λ·(t + h)`, si funksioni `f = g + h` te A\*.

**Krahasim i drejtë** (të njëjtat cilësime, B = 150, ~5 min):

| | Hypervolume |
|---|---:|
| Pa heuristikë | 5.660M |
| Me heuristikë | **5.772M (+112k)** |

**Run i gjatë:** 20 orë në 4 bërthama, 54 run (beam + rioptimizimi i fundit të turës):
5,795,295 → 5,811,765. Rekordet e reja erdhën shpesh në 8 orët e para, pastaj rrallë: konvergjencë
(grafiku `konvergjenca.png`).

**Gabim i gjetur dhe i rregulluar:** disa tura në kufi me distancën minimale nga ylli kalonin
kontrollin e shpejtë, por jo atë zyrtar (dallime numerike ~1e-13). Kur pastrohej arkivi, ato
"fshihnin" tura të vlefshme. Pas rregullimit (verifikim zyrtar i frontit para pastrimit) dhe
bashkimit të të gjitha run-eve (1.27 milionë tura): **5,814,770**.

**Zgjedhja e 100 pikave:** krahas metodës grykëse, implementuam zgjedhjen **optimale** me programim
dinamik (Bringmann et al., GECCO 2014). Në rastin tonë dhanë të njëjtin rezultat.

## Faza 3 – Eksperimente me idetë e fituesve
Lexuam prezantimin e ekipit fitues (Space Coders, workshop i ESA-s, 2022) dhe provuam idetë e tyre,
si dhe disa ide tonat:

| Ideja | Rezultati | Shpjegimi |
|---|---|---|
| Optimizim lokal me data mbërritjeje (ILS) | 0 | zgjidhjet tona janë në minimume të mprehta: 40 s zhvendosje = +60 m/s |
| Shkurtimi i hyrjes me ΔV (T0 − 60 ditë) | +1k | **gabim analize** – shih më poshtë |
| Beam me sekuencë fikse (0-1-5-4-3-2-6) | +2.3k | sekuencat ishin tashmë të eksploruara mirë |
| Kërkim vetëm te "gjuri" (ΔV ≤ 20 m/s) | më keq (1810–1822 ditë kundrejt 1802) | kufizimi i fortë pret rrugët e mira |
| Data e lirë e mbërritjes te planeti i parë | P_min 133.9 → 133.3 ditë | kufiri i kapjes është fizik |
| Polish lokal i gjithë vektorit (SLSQP, CMA-ES) | +2k | ndryshimet e vogla "shpërthejnë" në fund të turës |

**Gabimi i analizës.** Shkurtimin e hyrjes e vlerësuam fillimisht vetëm në zonën 1700–1760 ditë, ku
fronti ynë ishte tashmë i mirë, dhe përfunduam se nuk ndihmon. Duke krahasuar frontin tonë me atë të
fituesve (të lexuar nga grafiku i prezantimit të tyre) pamë se dallimi ishte **vetëm te turat e
shpejta, 1500–1700 ditë**: aty ne kishim pak ose aspak pika. Pra ideja duhej provuar pikërisht aty.

## Faza 4 – Hyrje e shkurtuar dhe tura të shpejta (5.853M → 5.871M)
**Ideja.** Hyrja natyrale (pa karburant) zgjat ~1500 ditë. Nëse T0 shkurtohet me d ditë, anija
mbërrin më herët, me kosto ΔV ≈ 8.6–9 m/s për çdo ditë. Pas fly-by-it të parë, një manovër frenimi
(~8 m/s për ditë të fituar) e shkurton orbitën e parë. Këmbët 2–6 janë pothuajse falas. Kështu
fitohen tura 100–280 ditë më të shpejta, me ΔV deri në ~2400 m/s.

**Implementimi** (në kodin final): `entry.py` llogarit këmbën e hyrjes edhe për T0 të shkurtuar;
`beam_search.run(..., offset=d)` nis beam-in nga hyrje me shkurtim d ditë dhe përdor vlera më të
mëdha të λ (`LAMS_FAST` = 3–40 m/s/ditë), sepse turat e shpejta janë në pjesën e "shtrenjtë" të
frontit. Me `offset = 0` algoritmi jep saktësisht rezultatet e mëparshme.

| Hapi | Hypervolume |
|---|---:|
| Para fazës (faza 2b) | 5,814,770 |
| Dy run të shpejta me shkurtim 60 dhe 100 ditë | 5,853,242 |
| Run i gjatë: 16.8 orë, 60 run (shkurtime 0–240 ditë + rioptimizim i fundit) | 5,871,078 |
| Bashkimi i të gjitha run-eve dhe zgjedhja optimale e 100 pikave | **5,871,197** |

Rekordi i tabelës (5,870,437) u kalua pas ~11.5 orësh (run 41). Pas kësaj përmirësimet ishin të
vogla (+100 deri +500 për run), shenjë konvergjence (grafiku `konvergjenca.png`).

**Fronti final** (grafiku `fronti_pareto.png`): turat shtrihen nga 1522 ditë (ΔV ≈ 2489 m/s) deri në
1806 ditë (ΔV ≈ 0). Pjesa 1700–1806 ditë mbeti pothuajse e njëjtë; i gjithë përmirësimi erdhi nga
pjesa e shpejtë e frontit.

## Faza 5 – Ide shtesë (rezultate negative)
Pas rekordit provuam disa ide të reja tonat. Asnjë nuk dha përmirësim, por secila tregon diçka
për problemin:

| Ideja | Rezultati | Shpjegimi |
|---|---|---|
| ILS (zhvendosje e datave) mbi turat e shpejta | 0 | 2 minuta zhvendosje = +60,000 m/s; minimumet janë shumë të mprehta |
| Shkurtim i vogël (25 ditë) | 0 | këto tura i gjente tashmë beam-i normal |
| "Embrion" me sekuencë fikse dhe beam i vogël (B = 60) | më keq | beam-i i vogël humb rrugët e mira |
| Shkurtime të rastit 0–200 ditë në një run të vetëm | +0 | më mirë disa run me shkurtim të fiksuar |
| Dritare kohore më të dendura (2 ditë) për këmbën e parë | 0 (3,849,786 vs 3,848,244 në test) | këmba e parë nuk është pengesa |
| Heuristika për turat e shpejta | korrelacion ~0–0.3 | P_min nuk e parashikon kohën e mbetur kur turat janë të shpejta; pa heuristikë: +120 |
| Fushatë 1-orëshe me 7 run të shpejta (shkurtime 90–145, pa heuristikë) | +0 | fronti ka konverguar për këtë metodë |

**Kufiri praktik.** Nëse frontit tonë do t'i shtonim edhe të gjitha pikat e frontit të fituesve
(të lexuara nga grafiku), score-i do të rritej vetëm ~11k. Pra, me këtë model dhe këtë kufi fizik
të kapjes (~133–134 ditë), hapësira e mbetur për përmirësim është shumë e vogël.

## Përfundimi
- **Rezultati final: 5,871,197**, i verifikuar me kodin zyrtar; +760 mbi rekordin e tabelës
  (5,870,437) dhe +140k mbi vendin e 2-të.
- Hapat që sollën më shumë: (1) dekompozimi këmbë pas këmbe me beam search (2.33M → 5.79M),
  (2) heuristika si A\* (+20k), (3) hyrja e shkurtuar për turat e shpejta (+56k).
- Mësimi kryesor: përmirësimet e mëdha erdhën nga **kuptimi i strukturës së problemit** (fizika,
  dekompozimi, ku saktësisht humbiste fronti), jo nga më shumë kohë llogaritjeje.
- Turat pa karburant janë te ~1802–1806 ditë; kufiri fizik i kapjes (~133 ditë) e vendos minimumin
  rreth ~1800 ditë.
- Kufiri teorik global i problemit nuk dihet (problem jokonveks, pa vërtetim optimaliteti).

## Referenca
- ESA Advanced Concepts Team, *SpOC 2022: Trappist Tour* – problemi dhe kodi zyrtar i vlerësimit.
- S. Goulet, V. Debout (CS Group, "Space Coders"), prezantimi i metodës fituese, workshop SpOC, ESA, 2022.
- P. Heine, *Solving the SpOC GECCO Trappist Tour challenge*, Bielefeld, 2022.
- Y. Shimane, K. Iiyama, *Methods for Dual-Objective High-Energy Tour Design*, AAS 23-431, 2023.
- K. Bringmann, T. Friedrich, P. Klitzke, *Two-Dimensional Subset Selection for Hypervolume and
  Epsilon-Indicator*, GECCO 2014.
- D. Izzo, *Revisiting Lambert's problem*, Celestial Mechanics and Dynamical Astronomy, 2015.
- K. Deb et al., *A Fast and Elitist Multiobjective Genetic Algorithm: NSGA-II*, IEEE TEC, 2002.
