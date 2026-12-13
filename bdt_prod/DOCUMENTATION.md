# bdt_prod — BDT-этап идентификации частиц по ECAL

Документация к трём макросам, которые строят бинарный BDT-классификатор по
признакам ECAL-кластеров. «Слитые/неслитые кластеры» — пример задачи; тот же
пайплайн применим к различению любых типов частиц (сигнал/фон задаются классами):

```
labeled dataset (clusters + cells + metadata)
        │  BDTPreprocess.C
        ▼
features.root  (tree "features": 30 float-признаков + ключи + метки + веса)
        │  BDTTrainBinary.C
        ▼
runs/<tag>/    (config.json, metrics.json, roc.csv, scores.root, модели)
        │  BDTScanBinary.C
        ▼
runs/scan/     (scan.csv, best.json, scan.md)
```

Макросы работают с плоскими `TTree` и не требуют `libSpd*`; для запуска нужен
ROOT с TMVA.

---

## 1. Входные данные

Ожидается размеченный датасет, сделанный `LabelFilterRawDataset.C` (правила
v3, 9 классов 0…8). В нём должны быть деревья:

| дерево | содержимое |
|---|---|
| `clusters` | параметры кластера: `file_id`, `run_id`, `event_id`, `cluster_id`, `energy`, `eta`, `phi`, `noise_edep`, `n_cells`, `part`, `n_parts` |
| `cells` | ячейки кластера в том же порядке, что `clusters` |
| `metadata` | provenance: версия разметки, параметры отбора, счётчики |

Ключ кластера — `(file_id, run_id, event_id, cluster_id)`. Без `file_id`
в merged-файле возможны коллизии между файлами.

Проверяемые инварианты:

- ячейки идут блоками по кластеру, в порядке `clusters`;
- `clusters.n_cells` совпадает с числом ячеек в блоке;
- `sum(cells.energy)` совпадает с `clusters.energy` (допуск 1e-4);
- `file_id` присутствует;
- значения признаков конечны (NaN/Inf отбрасываются).

---

## 2. `BDTPreprocess.C`

### 2.1 Сигнатуры

```cpp
// только признаки
int BDTPreprocess(const char* rawFile, const char* outFile,
                  long maxClusters = -1, int minCells = 2);

// признаки + бинарная разметка + веса + meta.json
int BDTPreprocess(const char* rawFile, const char* outFile,
                  const char* signal, const char* background,
                  const char* weights, const char* metaFile);

// то же + параметры split/folds
int BDTPreprocessLabeled(const char* rawFile, const char* outFile,
                         const char* signal, const char* background,
                         const char* weights, const char* metaFile,
                         const char* split = "holdout", int folds = 5,
                         double trainFrac = 0.7, int seed = 12345);
```

`signal` / `background` — списки классов через запятую (`"1,2,3,4,5,7,8"`,
`"other"` = все классы, не вошедшие в signal). `weights` — `класс:выражение`
через запятую, например `"0:1.0, 1:1.2506, 6:3.6474"`.

### 2.2 Отборы

По умолчанию:

- `minCells = 2` — кластеры с меньшим числом ячеек отбрасываются;
- `minEnergy = 0` — энергетический порог выключен;
- `maxAbsEta = -1` — η-кат выключен;
- `maxClusters = -1` — все кластеры.

Счётчики отбора и причины отбрасывания пишутся в `metadata`/консоль.

### 2.3 Выход: дерево `features`

42 ветки:

| группа | ветки |
|---|---|
| ключи | `file_id`, `run_id`, `event_id`, `cluster_id` (`Int_t`) |
| метка | `label` (`Int_t`, 0…8) |
| служебное | `n_cells`, `part`, `n_parts` (`Int_t`) |
| веса | `w` (`Float_t`, всегда 1.0), `bdtWeight` (`Float_t`, вес класса) |
| бинарная метка | `bdtLabel` (`Int_t`, 1 = signal, 0 = background) |
| фолды | `foldId` (`Int_t`, 0…4) |
| 18 shape-признаков | см. таблицу ниже |
| 12 вспомогательных | `clusterEnergy`, `clustersEnergy`, `clusterPt`, `eta`, `phi`, `noise_edep`, `centralHit_x`, `centralHit_y`, `centralHit_z`, `centralEta`, `centralPhi`, `centralZ` |

Итого 10 целых + 32 float. Ветки `bdtLabel`, `bdtWeight`, `foldId` появляются
только в режиме с разметкой.

Также в файл пишутся:

- `class_summary` — 9 строк: `label`, `name`, `n`, `meanE`, `minE`, `maxE`, `meanNc`;
- `metadata` — provenance (key/value).

### 2.4 18 shape-признаков

| признак | смысл |
|---|---|
| `eratio` | `(E1 − E2) / (E1 + E2)` — асимметрия двух максимумов |
| `lwidth` | латеральная ширина кластера в η–φ |
| `Reta` | второй момент распределения энергии по η |
| `Rphi` | второй момент распределения энергии по φ |
| `deltaE` | `E2 − Emin` между максимумами |
| `s1_divided_s9` | `E1 / E9` (1 ячейка / 3×3) |
| `s9_minus_s1_over_s25_minus_s1` | `(E9 − E1) / (E25 − E1)` |
| `m2_plus_s1_over_s4` | `(E2 + E1) / E4` |
| `s6_over_s9` | `E6 / E9` |
| `m2_plus_s1_over_s9` | `(E2 + E1) / E9` |
| `etaCog25` | `etaCog − etaMax` в окне 5×5 |
| `phiCog25` | `phiCog − phiMax` в окне 5×5 |
| `Sxx25` | второй момент по η в окне 5×5 |
| `Syy25` | второй момент по φ в окне 5×5 |
| `Sxy25` | смешанный момент в окне 5×5 |
| `r2` | `1 − <r²>² / <r⁴>` — концентрация |
| `tailsImportance` | вклад хвостов ливня |
| `kappa` | форм-фактор из моментов |

Формулы перенесены из legacy-кода `fillTreeAllClutstersData.C`; геометрия —
legacy (`CellSizeEta`/`CellSizePhi = 0.04`).

### 2.5 12 вспомогательных признаков

`clusterEnergy` (сумма ячеек), `clustersEnergy` (ветка `clusters.energy`),
`clusterPt` (из направления и энергии), `eta`, `phi`, `noise_edep`,
`centralHit_x/y/z`, `centralEta/Phi/Z` (координаты ближайшей к центру ячейки).

### 2.6 Meta JSON

При указании `metaFile` рядом с ROOT пишется JSON:

- `input`, `output`, `tree`, `rows`;
- `settings`: `geometry`, `minCells`, `minEnergy`, `maxAbsEta`, счётчики;
- `labelRulesVersion` — md5 правил разметки;
- `labeling`: `signal`, `background`, `split`, `folds`, `trainFrac`, `seed`;
- `nSignal`, `nBackground`, суммы весов;
- `classes[]`: `label`, `name`, `n`, `share`, `signal`, `weight`, `sumWeight`.

---

## 3. `BDTTrainBinary.C`

### 3.1 Запуск

```bash
root -n -l -b -q 'bdt_prod/BDTTrainBinary.C+("dataset=bdt_prod/data/features.root; signal=4; background=other")'
```

`-n` обязателен: иначе ROOT подхватит `macro/rootlogon.C` и начнёт искать
`libSpd*`.

### 3.2 Конфиг

Строка `key=value; key=value; ...`:

| ключ | по умолчанию | смысл |
|---|---|---|
| `dataset` | — | путь к `features.root` (обязателен) |
| `tree` | `features` | имя дерева |
| `labelbranch` | `label` | ветка с классом |
| `signal` | `4` | класс(ы) сигнала: коды или имена |
| `background` | `other` | фон: коды, имена или `other` |
| `weights` | — | `класс:выражение`, например `"4:2*w, *:w"` |
| `variables` | `default` | `default` (22), `all` (30), список, `default:phiCog25` |
| `split` | `holdout` | `holdout` или `kfold` |
| `folds` | `5` | число фолдов для `kfold` |
| `trainfrac` | `0.7` | доля train для `holdout` |
| `seed` | `12345` | seed сплита |
| `norm` | `numEvents` | `numEvents`, `equalNumEvents`, `perClassEqual` |
| `tmva` | `NTrees=800:...` | строка опций TMVA |
| `outdir` | `spdroot_mephi/bdt_prod/runs` | каталог результатов |
| `workdir` | `spdroot_mephi/bdt_prod/work` | временные файлы |
| `tag` | авто | имя прогона |
| `resume` | `0` | пропустить, если `metrics.json` уже есть |
| `keepwork` | `0` | сохранить work-файл |
| `verbose` | `1` | подробный вывод |

### 3.3 Сплиты

- `holdout` — стратифицированный по 9 классам, `trainfrac`/`1−trainfrac`,
  метрика `auc`;
- `kfold` — `folds` моделей, каждая тестируется на своём фолде;
  `auc_mean`, `auc_err = sqrt(Σ(auc_i − auc_mean)² / (n−1))`.

### 3.4 Выход

```
runs/<tag>/
├── config.json
├── metrics.json
├── roc.csv
├── scores.root
└── fold<i>/
    ├── model.root
    ├── scores.root
    └── dataset/weights/TMVAClassification_BDTG.weights.xml
```

`metrics.json`: `auc`, `auc_err`, рабочие точки (`rej@eff50/80/90`), состав
фона по классам, per-fold AUC, размеры тестовых выборок.

Тег по умолчанию собирается из параметров модели; его можно задать вручную
через `tag=`.

---

## 4. `BDTScanBinary.C`

Скан гиперпараметров поверх `BDTTrainBinary.C`:

```bash
root -n -l -b -q 'bdt_prod/BDTScanBinary.C+("dataset=bdt_prod/data/features.root; signal=4; background=other; ntrees=100,200; maxdepth=2,3")'
```

Сетка задаётся теми же ключами, но со списками через запятую:

- `ntrees`, `maxdepth`, `shrinkage`, `ncuts`, `boost`;
- `signal`, `background`, `weights`, `variables`, `folds`.

Выход:

```
runs/scan/
├── scan.csv
├── best.json
└── scan.md
```

`resume` включён всегда: уже посчитанные конфиги из `scan.csv` пропускаются.

---

## 5. Воспроизводимость

Опубликованный датасет:

```
https://huggingface.co/datasets/Grigoriy6/MergedParticlesSeparationEcal
```

Он сделан из `labeled_dataset_minbias_simufpt4GeV_pt4GeV.root`
(500 merged-файлов, pT > 4 ГэВ, 500 000 событий) правилами
`LabelFilterRawDataset.C` v3 (`md5 2b98dba59e83c4684eb3cf02a4e78ada`).

Параметры примера:

- 79 068 кластеров, 9 классов;
- signal — классы 1,2,3,4,5,7,8; background — 0 и 6;
- веса: 1.0, кроме класса 1 = 1.2506, класса 6 = 3.6474, класса 7 = 2.1267;
- `seed = 12345`, `folds = 5`, `trainFrac = 0.7`.

Ориентиры (22 переменные, `signal=4`, `background=other`):

| режим | AUC |
|---|---|
| holdout 70/30 | 0.9388 |
| kfold 5 | 0.94380 ± 0.00580 |

Числа зависят от версии TMVA и набора переменных; используй их как ориентир,
а не как точное воспроизведение.

---

## 6. Где запускать

### Из клона репозитория

Код лежит в `bdt_prod/`. Запуск из корня репозитория:

```bash
root -n -l -b -q 'bdt_prod/BDTPreprocess.C+("input.root","bdt_prod/data/features.root")'

root -n -l -b -q 'bdt_prod/BDTTrainBinary.C+("dataset=bdt_prod/data/features.root; signal=4; background=other; outdir=bdt_prod/runs; workdir=bdt_prod/work")'
```

### Из `spdroot`

Если репозиторий склонирован в `spdroot/macro/spdroot_mephi/Particle_identification_spd`,
путь к макросам — `spdroot_mephi/Particle_identification_spd/bdt_prod/...`.
Если `bdt_prod` лежит отдельно в `spdroot/macro/spdroot_mephi/bdt_prod`, работают
пути `spdroot_mephi/bdt_prod/...`, и дефолты `outdir`/`workdir` менять не нужно.

---

## 7. Требования и проблемы

- ROOT с TMVA (проверено на 6.30.08);
- запуск с `-n`, иначе `rootlogon.C` тянет `libSpd*`;
- `BDTScanBinary.C` включает `BDTTrainBinary.C`, поэтому оба файла должны
  лежать рядом;
- при нехватке памяти уменьшай `maxClusters` у препроцессинга или число
  переменных;
- все пути в конфиге можно задавать абсолютными.

---

## 8. Файлы

| файл | назначение |
|---|---|
| `BDTPreprocess.C` | сырые кластеры → `features` |
| `BDTTrainBinary.C` | одна бинарная BDT-модель |
| `BDTScanBinary.C` | скан гиперпараметров |
| `README.md` | быстрый старт |
| `DOCUMENTATION.md` | этот документ |
