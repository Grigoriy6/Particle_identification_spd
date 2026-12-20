# Particle_identification_spd — идентификация частиц в электромагнитном калориметре SPD

Конвейер идентификации частиц по ECAL-кластерам: от RECO DST до многоклассовой
разметки (v3, классы 0…8), статистики MC-деревьев, инвариантно-массовых проверок,
HTML-вьюера и BDT-классификатора. Разделение π⁰/γ и массовое вето — частные
инструменты внутри общей задачи. Папка — самостоятельный git-репозиторий; данные и
результаты остаются в `spdroot` и здесь не хранятся.

```
RECO DST (spdsim: MCEvent., MCParticles, EcalMCHits, RCEcalClusters, ...)
   │  Reco2RawDatasetFullMCTree.C
   ▼
RawDataset.root      clusters / cells / mcparts (полная MC-цепочка, file_id)
   │  LabelFilterRawDataset.C          правила v3, метки 0…8
   ▼
MarkedDataset.root   clusters(+label) / cells / mcparts / metadata
   ├── InvariantMassFilter.C        ROC и спектры парных масс
   ├── ClusterTreeStatistics.C      канонические типы деревьев
   └── TreeStatisticsViewer.C       HTML-вьюер деревьев (стриминговый)
```

Дерево `metadata` (провенанс) вшивает отдельный шаг `AddMetadata.C` после
объединения (см. таблицу файлов); операционный слой Slurm — в `ops/`.

## Файлы

| файл | шаг | что делает | пишет |
|---|---|---|---|
| `Reco2RawDatasetFullMCTree.C` | 1 | RECO DST → плоские деревья `clusters`/`cells`/`mcparts`; `mcparts` — полная правда: вкладчики `fData` + поднятые по `MCParticles` предки | `*.root` |
| `LabelFilterRawDataset.C` | 2 | правила **v3**: классы 0…8 (добавлены `antineutron` и `merged_clusters_besides_primpi0`), порядок проверок = нумерация, опциональные E/pT-отсечки, `file_id` | `*Label*.root` |
| `AddMetadata.C` | 2b | вшивает провенанс в итоговый merged: дерево `metadata` (key/value, 32 ключа) | `*.root` |
| `InvariantMassFilter.C` | 3a | все пары кластеров в событии, `m=√(2E₁E₂(1−cosθ))`, скан окна `dM` вокруг m(π⁰)/m(η), 3 ROC | png/root/csv |
| `ClusterTreeStatistics.C` | 3b | изоморфно-инвариантные ключи деревьев (pdg / states / deposit), полные таблицы | root/csv + консоль |
| `TreeStatisticsViewer.C` | 3c | агрегированные деревья в self-contained HTML; merge-join по `(file_id,run,event,cluster)` — тянет 19 ГБ | html/csv |
| `bdt_prod/` | 4 | BDT-этап: `BDTPreprocess.C` → `BDTTrainBinary.C` → `BDTScanBinary.C`; данные и результаты не входят | `runs/`, `*.root` |
| `ops/` | — | Slurm-раннеры (raw → label → merge+metadata), генератор манифеста, финальный валидатор; см. `ops/README.md` | — |

Сигнатуры (по умолчанию):

```cpp
Reco2RawDatasetFullMCTree(inFile, outFile, maxEvents=-1, append=kFALSE, debug=kFALSE, fileId=0)
LabelFilterRawDataset(inFile, outFile, maxEvents=-1, debug=kTRUE,
                      useEnergyFilter=kFALSE, minEnergy=1.0,
                      usePtFilter=kFALSE, minPt=1.0, fileId=-1)
AddMetadata(finalFile, manifest, macroPath, stage="labeled", generator="...",
            spdroot="v4174-dev", pt_threshold=1.0, use_pt_filter=1,
            use_energy_filter=0, clusters_in=-1, events_processed=-1,
            energy_threshold=-1)
InvariantMassFilter(inFile, outDir, maxEvents=-1, nSteps=300, dMmax=0.30)
ClusterTreeStatistics(inFile, outDir, maxEvents=-1, dumpLimit=-1, topN=-1)
TreeStatisticsViewer(inFile, outHtml, ptMin=0, enMin=0, enMax=1e30,
                     maxClusters=-1, maxTreesPerClass=1000, enDatasetMin=0)
```

`Reco2Raw...` по умолчанию читает только старший цикл `spdsim`
(`f2r_useAllCycles=kFALSE`); `kTRUE` — только для настоящей конкатенации.

## Запуск (в контейнере SPDRoot)

```bash
cd ~/spdroot/docker && ./do.run bash
# внутри:
cd /var/src/macro
```

Примеры (cwd = `macro/`, папка скриптов — `spdroot_mephi/Particle_identification_spd/`):

```bash
# 1. сырой датасет из RECO DST (выходная папка должна существовать)
root -l -b -q 'spdroot_mephi/Particle_identification_spd/Reco2RawDatasetFullMCTree.C("rucio/<reco>.root","spdroot_mephi/dataset_raw_hits_data/minbias_raw_detailed/out.root")'

# 2. разметка (здесь — с pT > 1 ГэВ, как у labeled_dataset_full_pt1GeV.root)
root -l -b -q 'spdroot_mephi/Particle_identification_spd/LabelFilterRawDataset.C("inRaw.root","outMarked.root",-1,kFALSE,kFALSE,1.0,kTRUE,1.0)'

# 3a. массовое вето — только скомпилированным (38 с на 6,76 млн кластеров)
root -l -b -q -e '.L spdroot_mephi/Particle_identification_spd/InvariantMassFilter.C+' \
  -e 'InvariantMassFilter("marked.root","spdroot_mephi/GlobalFilterResults/InvMassFilterFullPt1",-1,100,0.30)'

# 3b/3c.
root -l -b -q 'spdroot_mephi/Particle_identification_spd/ClusterTreeStatistics.C("marked.root","spdroot_mephi/GlobalFilterResults/TreeStatistics")'
root -l -b -q 'spdroot_mephi/Particle_identification_spd/TreeStatisticsViewer.C("marked.root","spdroot_mephi/GlobalFilterResults/TreeViewer/tree_viewer.html")'
```

`fileId` — номер файла в merged-наборе (порядок строк манифеста); для
одиночного входного файла можно `-1`. Без `file_id` ключ события вырождается
в `(run_id,event_id)`, и в merged-датасете пары строятся между чужими событиями.

## Версии и происхождение

- `LabelFilterRawDataset.C` здесь — **v3**: 9 классов 0…8 (md5
  `2b98dba59e83c4684eb3cf02a4e78ada`, коммит `825a8d2`). Это текущая версия
  разметки; ею размечен
  `minbias_simufpt4GeV_pt4GeV_merged_separation_labeling.root`.
- `labeled_dataset_full_pt1GeV.root` размечен ещё **v2**
  (`4e455305e851c5b8950db5082e6cc00e`, совпадает с `producer.macro_md5` в его
  `metadata`); в v2 класс 5 — `gamma_primary` (782 кластера). Под v3 он не
  переразмечался.
- Историческая **v1** (`7263b35a…`, ею размечены `labeled_dataset_4m*.root`
  — там класса 5 нет) в рабочей копии не сохранилась.
- `Reco2RawDatasetFullMCTree.C` — версия с `file_id` и `f2r_useAllCycles`
  (ею сделан raw для 9899); дефолты путей приведены к стилю репозитория
  (относительные `rucio/...`). `AddMetadata.C` — отдельный шаг вшивания
  провенанса (в `spdroot` его не было).
- Остальные файлы — копии из `macro/spdroot_mephi/`; хеши, размеры, даты и
  происхождение — в `MANIFEST.tsv`.

## Состояние на 06.12.2026

Данные (в `spdroot/macro/spdroot_mephi/`, в этот репозиторий не входят):

| файл | кластеров | размер | правила | класс 5 |
|---|---|---|---|---|
| `labeled_dataset_full_pt1GeV.root` | 6 756 522 / 5 774 705 событий | 4 000 916 429 Б (~3,73 ГиБ) | v2 | 782 |
| `labeled_dataset_4m.root` | 89 995 234 | 18,3 ГБ | v1 | 0 |
| `labeled_dataset_4m_gt1GeV.root` | — | 3,4 ГБ | v1 | 0 |
| `testminbias_fullmc.root` | 90 380 | 19 МБ | v1 | 0 |

Таблица показывает, какими правилами размечены существующие датасеты; код
разметки в репозитории уже **v3**.

`labeled_dataset_full_pt1GeV.root`: sha256 `d1731384…`, `metadata` — 32 ключа,
`param.energy_threshold=NA` (энергофильтр выключен).

Последний прогон масс-фильтра — 01.12.2026 на pt1-датасете
(`GlobalFilterResults/InvMassFilterFullPt1`): при dM = 30 МэВ отклонение фона
0,20 % (все классы) / 0,04 % (π⁰) / 0,74 % (η) при ε(сигнал) = 1,000. Вывод —
на pT > 1 ГэВ (1,17 кластера на событие, 84,9 % событий с одним кластером)
двухкластерное массовое вето не работает. Отчёт: `spdroot_mephi/reports/full_pt1_classes/`.

Открытые места:

1. Текущий v3-макрос лежит здесь и в `spdroot/macro/spdroot_mephi/`; большие
   датасеты размечены старыми v2/v1, историческая копия v1 и папка `labelupd/`
   удалены, версия в git `spdroot` не зафиксирована.
2. `InvariantMassFilter.C` не пишет `metadata`/provenance, хотя у датасетов он есть.
3. AUC в фильтре определён как площадь rejection-vs-efficiency и при ε ≈ 1
   вырождается; в отчёте предложена таблица rejection@dM.
4. `labeled_dataset_4m*.root` нужно переразметить v3, иначе масс-фильтру там
   не с чем считать сигнал.
5. ~~Генератора `metadata` (AddMetadata) в репозитории нет — дерево готовилось
   отдельным шагом на AFS.~~ **Закрыто:** `AddMetadata.C` добавлен, операционный
   слой — в `ops/`.

## Проверка состояния

```bash
./check_state.sh            # хеши копий, расхождение с исходниками, данные, результаты
./check_state.sh --update   # перезаписать MANIFEST.tsv после правки скриптов
```

`spdroot` ищется так: `$SPDPROOT`, иначе вверх по дереву от папки репозитория.
Если папка скопирована на другую машину без `spdroot`, проверка макросов всё
равно работает, а блоки данных и результатов честно сообщают, что `spdroot`
не найден; путь к нему в этом случае задаётся переменной `SPDPROOT`.

## Операционный слой (Slurm)

Раннеры полного прогона (raw → label → merge+metadata → валидация), генератор
манифеста и заметки по окружению/EOS/Kerberos (ccache, `--array=1-1`, ARG_MAX,
AddMetadata на локальном диске) — см. `ops/README.md`.

## BDT-этап (`bdt_prod/`)

Три макроса для 9-классового ECAL-датасета:

- `BDTPreprocess.C` — сырые кластеры → `features` (30 float-признаков, метка,
  веса, folds);
- `BDTTrainBinary.C` — одна бинарная BDT-модель, ROC AUC;
- `BDTScanBinary.C` — скан гиперпараметров поверх обучения.

Подробности — в `bdt_prod/DOCUMENTATION.md`, быстрый старт — в
`bdt_prod/README.md`. Датасет с признаками опубликован на Hugging Face:
https://huggingface.co/datasets/Grigoriy6/MergedParticlesSeparationEcal

Код в репозитории лежит в `bdt_prod/`; при запуске из клона используйте пути
`bdt_prod/...` и явно задавайте `outdir`/`workdir`. В раскладке `spdroot`
работают пути `spdroot_mephi/bdt_prod/...`.

## Репозиторий

Это отдельный git-репозиторий, вложенный в `spdroot` (который его не отслеживает).
Данные, результаты, `*.root` и картинки в него не попадают — см. `.gitignore`.

```bash
git log --oneline
git status
```

Репозиторий: https://github.com/Grigoriy6/Particle_identification_spd
