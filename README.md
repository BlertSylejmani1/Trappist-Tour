# Trappist Tour – ESA Space Optimisation Competition 2022

Projekt për lëndën **Design & Analysis of Algorithms** (Dizajni dhe Analiza e Algoritmeve).

**Problemi** ([ESA SpOC 2022 – Trappist Tour](https://optimize.esa.int/challenge/spoc-trappist-tour/p/trappist-tour)):
një anije kozmike hyn në sistemin TRAPPIST-1 nga 10 AU larg dhe duhet t'i vizitojë të 7 planetët,
duke përdorur gravitetin e tyre (fly-by) për t'u ngadalësuar dhe për të ndryshuar drejtim.
Minimizohen njëkohësisht dy objektiva: **karburanti (ΔV)** dhe **koha totale (T)**.
Dorëzohen deri në 100 zgjidhje; score-i është **hypervolume** i frontit të tyre Pareto.

## Rezultati

**Hypervolume = 5,871,197**, i verifikuar me kodin zyrtar të ESA-s: 100 tura, të gjitha të vlefshme.

| | Hypervolume |
|---|---:|
| **Ky projekt** | **5,871,197** |
| Vendi i 1-rë i garës (rekordi në tabelë) | 5,870,437 |
| Vendi i 2-të i garës | 5,731,152 |
| Vendi i 3-të i garës | 5,601,396 |
| Pikënisja (algoritme evolucionare mbi gjithë vektorin) | 2,331,795 |

Rezultati është **+760 mbi rekordin** në tabelën e garës. Diferenca është e vogël (0.013%), por
është e matur me kodin zyrtar të vlerësimit (`src/verify_submission.py`).

Dorëzimi: [`submission/best_submission.json`](submission/best_submission.json) (formati i ESA-s).

![Fronti Pareto](docs/fronti_pareto.png)

## Idetë kryesore
1. **Analiza fizike.** Anija mbërrin me ~118 km/s. Fly-by-i i parë e "kap" në orbitë me periudhë
   ≥ ~134 ditë; çdo fly-by tjetër e shkurton orbitën. Prandaj problemi 34-dimensional ndahet
   natyrshëm **këmbë pas këmbe** (planet pas planeti).
2. **Beam search këmbë pas këmbe.** Çdo këmbë është problem 4-D, i zgjidhur me Nelder–Mead nga
   fillime të rastit dhe fillime të llogaritura nga fizika e orbitës. Në çdo nivel ruhen B gjendjet
   më të mira.
3. **Heuristikë si te A\*.** Koha e mbetur e turës parashikohet nga periudha minimale e orbitës
   (P_min); beam-i rendit sipas `ΔV + λ·(t + h)`. Me të njëjtat cilësime: 5.660M → 5.772M.
4. **Hyrje e shkurtuar.** Hyrja natyrale zgjat ~1500 ditë pa karburant. Duke e shkurtuar me 40–240
   ditë (kosto ~9 m/s për ditë) dhe duke frenuar pas fly-by-it të parë, gjenden tura **të shpejta**
   (1520–1700 ditë) që më parë mungonin. Ky hap e çoi rezultatin nga 5.815M në 5.871M.
5. **Dorëzim i saktë.** Çdo turë e frontit kontrollohet me kodin zyrtar, dhe 100 pikat zgjidhen në
   mënyrë **optimale** me programim dinamik (O(n·m²)).

- Rrugëtimi i plotë, fazë pas faze, me vlerat dhe me eksperimentet që nuk funksionuan:
  [`docs/PROCESI.md`](docs/PROCESI.md)
- Algoritmi në detaje dhe kompleksiteti: [`docs/METODA.md`](docs/METODA.md)

## Struktura
```
submission/best_submission.json   dorëzimi final (formati i ESA-s)
src/evaluator.py          vlerësuesi i shpejtë (numba) i problemit
src/entry.py              këmba e hyrjes nga 10 AU (edhe e shkurtuar)
src/leg_optimizer.py      optimizimi i një këmbe (Nelder–Mead + fillime fizike)
src/heuristic.py          heuristika për kohën e mbetur (P_min -> h)
src/beam_search.py        beam search këmbë pas këmbe
src/suffix_reopt.py       rioptimizimi i fundit të turës
src/hypervolume.py        hypervolume, fronti i vlefshëm, zgjedhja optimale e 100 pikave
src/run_search.py         kërkimi i gjatë (cikël me shumë run-e)
src/merge_final.py        krijimi i dorëzimit nga të gjitha run-et
src/verify_submission.py  kontrolli i dorëzimit me kodin zyrtar
src/official.py           kodi zyrtar i vlerësimit i ESA-s (i pandryshuar)
src/seed_archive.npy      arkivi i turave më të mira (pikënisje për kërkime të reja)
tests/test_all.py         testet automatike
docs/                     procesi, metoda, grafikët
```

## Si ekzekutohet
Kodi zyrtar kërkon `pykep 2.6`, që instalohet vetëm nga conda-forge (p.sh. me Miniforge):
```
conda env create -f environment.yml
conda activate trappist
cd src
```
| Qëllimi | Komanda | Koha (4 bërthama) |
|---|---|---|
| Verifikimi i score-it | `python verify_submission.py` | < 1 min |
| Testet | `python ../tests/test_all.py` | < 1 min (herën e parë ~1 min për kompilimin numba) |
| Kërkim i ri | `python run_search.py --hours 16` | sa orë të caktohen |
| Dorëzimi nga run-et | `python merge_final.py` | ~2 min |

`run_search.py` ruan çdo run në `src/runs/` dhe rezultatin më të mirë në `src/best_found.json`;
mund të ndalet në çdo moment (Ctrl+C) pa humbur run-et e kryera. Opsioni `--procs N` cakton sa
procese përdoren (p.sh. `--procs 2` kur kompjuteri përdoret njëkohësisht për punë tjera).
Kërkimi ka elemente të rastit: një run i ri jep rezultat të ngjashëm, jo identik.
`merge_final.py` e zëvendëson dorëzimin vetëm nëse rezultati i ri është më i mirë.

**Testet** (`tests/test_all.py`):
- vlerësuesi i shpejtë jep të njëjtat vlera si kodi zyrtar (542 vektorë, gabim relativ < 1e-9);
- zgjedhja me programim dinamik është optimale (krahasuar me forcë brutale në 200 frontë të rastit);
- dorëzimi ka 100 tura, të gjitha të vlefshme sipas kodit zyrtar, me score-in e deklaruar.

## Autori dhe përdorimi i AI-së
**Blert Sylejmani.**

Projekti u zhvillua me ndihmën e asistentëve AI (për shkrimin e kodit, analizat dhe dokumentimin),
por nën drejtimin dhe me vendimet e mia: përcaktimi i qëllimeve, zgjedhja e drejtimeve që provohen,
ekzekutimi i eksperimenteve në kompjuterin tim, vlerësimi i rezultateve dhe vendimet se çfarë
mbahet e çfarë hidhet poshtë. I gjithë procesi, përfshirë provat që nuk funksionuan, është i
dokumentuar në [`docs/PROCESI.md`](docs/PROCESI.md).
