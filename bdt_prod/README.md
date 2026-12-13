# bdt_prod — препроцессинг, обучение и скан BDT

Три макроса для бинарной классификации ECAL-кластеров на 9-классовом датасете:
сырые кластеры -> признаки -> одна бинарная BDT-модель с ROC AUC -> скан
гиперпараметров. Сигнал/фон задаются классами; пример — merged/unmerged.

Подробности — в [DOCUMENTATION.md](DOCUMENTATION.md). Примеры ниже — для
раскладки `spdroot`; при запуске из клона репозитория используйте пути
`bdt_prod/...` и явно задавайте `outdir`/`workdir`.

## 1. Препроцессинг

```bash
cd ~/spdroot/macro          # пути внутри макросов относительные
# -n обязателен: иначе ROOT подхватит macro/rootlogon.C, который тянет libSpd*
root -n -l -b -q 'spdroot_mephi/bdt_prod/BDTPreprocess.C+("spdroot_mephi/dataset_raw_hits_data/minbias_raw_detailed/most_recent/labeled_dataset_minbias_simufpt4GeV_pt4GeV.root","spdroot_mephi/bdt_prod/data/features_minbias_pt4GeV.root")'
```

Готовый файл для примера (в локальной рабочей копии) лежит в
`data/features_minbias_pt4GeV.root` (79 068 кластеров, 30 float-признаков:
18 shape + 12 вспомогательных, плюс ключи, `label` и `w`).

### 1.1 Препроцессинг сразу с разметкой и весами

Те же признаки плюс бинарная метка, веса по классам и номера фолдов в одном
файле (`bdtLabel/I`, `bdtWeight/F`, `foldId/I`):

```bash
root -n -l -b -q 'spdroot_mephi/bdt_prod/BDTPreprocess.C+("spdroot_mephi/dataset_raw_hits_data/minbias_raw_detailed/most_recent/labeled_dataset_minbias_simufpt4GeV_pt4GeV.root","spdroot_mephi/bdt_prod/data/minibias_simufpt4GeV_pt4GeV_merged_separation_labeling.root","1,2,3,4,5,7,8","other","0:1.0, 1:1.2506, 2:1.0, 3:1.0, 4:1.0, 5:1.0, 6:3.6474, 7:2.1267, 8:1.0","spdroot_mephi/bdt_prod/data/minibias_simufpt4GeV_pt4GeV_merged_separation_labeling_meta.json")'
```

Аргументы: вход, выход, `signal`, `background` (`other` = все остальные),
веса (множитель на класс, `*` не поддерживается — перечисляйте все классы),
путь к JSON с настройками. Отборы — по умолчанию (`minCells=2`, `minEnergy=0`,
без η-ката). Готовый результат уже лежит в
`data/minibias_simufpt4GeV_pt4GeV_merged_separation_labeling.root`
(79 068 строк, 42 ветки) + `..._meta.json`.

## 2. Одна модель

```bash
# holdout 70/30
root -n -l -b -q 'spdroot_mephi/bdt_prod/BDTTrainBinary.C+("dataset=spdroot_mephi/bdt_prod/data/features_minbias_pt4GeV.root; signal=4; background=other; split=holdout")'

# 5 фолдов
root -n -l -b -q 'spdroot_mephi/bdt_prod/BDTTrainBinary.C+("dataset=spdroot_mephi/bdt_prod/data/features_minbias_pt4GeV.root; signal=4; background=other; split=kfold; folds=5")'
```

Результат: `spdroot_mephi/bdt_prod/runs/<tag>/` — `config.json`,
`metrics.json` (auc, auc_err, рабочие точки, состав фона, per-fold AUC),
`roc.csv`, `fold<i>/model.root` + `dataset/weights/*.xml`, `scores.root`.

## 3. Скан

```bash
root -n -l -b -q 'spdroot_mephi/bdt_prod/BDTScanBinary.C+("dataset=spdroot_mephi/bdt_prod/data/features_minbias_pt4GeV.root; signal=4; background=other; folds=1; ntrees=100,200; maxdepth=2,3")'
```

Пишет `runs/scan/scan.csv`, `best.json`, `scan.md`; повторный запуск
пропускает уже посчитанные конфиги (`resume`).

## Опции конфига (кратко)

`dataset`, `tree`, `labelbranch`, `signal`, `background` (`other` = все
остальные), `weights` (`"4:2*w, *:w"`), `variables` (`default` | `all` |
список | `default:phiCog25`), `split` (`holdout` | `kfold`), `folds`,
`trainfrac`, `seed`, `norm` (`numEvents` | `equalNumEvents` | `perClassEqual`),
`tmva` (строка опций TMVA), `outdir`, `workdir`, `tag`, `resume`, `keepwork`.

## Проверенные числа (signal=4, background=other, 22 переменные)

| режим | AUC | примечание |
|---|---|---|
| holdout 70/30 | 0.9388 | тест: 262 сигн. / 23 460 фон. |
| kfold 5 | 0.94380 ± 0.00580 | ~9 мин при NTrees=800 |

`rej_bkg @ eps_sig=0.8` ≈ 0.91; сильнее всего протекают `pi0_primary` (54 %),
`eta_primary` (66 %), `pi0_secondary` (40 %), `other` (35 %).

## Требования

ROOT с TMVA (проверено на 6.30.08, `source /opt/fairsoft/install/bin/thisroot.sh`).
Контейнер не нужен: все три макроса работают с плоскими TTree и сами включают
нужные заголовки. Запускать с `-n` (без rootlogon) — иначе из `macro/`
подхватится `rootlogon.C` и будет искать `libSpd*`.

## Кластерный запуск сетки

План запуска 432 конфигов на кластере, параллелизация и формат результатов:
[`tmp/grid_search_plan/CLUSTER_PLAN.md`](tmp/grid_search_plan/CLUSTER_PLAN.md),
[`tmp/grid_search_plan/OUTPUT_FORMAT.md`](tmp/grid_search_plan/OUTPUT_FORMAT.md).
Тренер с версии 2 пишет в `scores.root` кинематику (`eta, phi, clusterPt, n_cells`)
и `wall_s` в `metrics.json` — это нужно для графиков эффективности по pT/η.
