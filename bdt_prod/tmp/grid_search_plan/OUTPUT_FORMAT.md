# Формат результатов грид-скана (для git и для графиков)

Цель: после 432 прогонов собрать **маленький текстовый репозиторий** (~2 МБ),
из которого можно построить все графики отчёта и полностью описать лучший
классификатор — без доступа к кластеру, без `runs/` и без ROOT-файлов на 11 МБ.

Собирается одной командой (см. `CLUSTER_PLAN.md`, раздел 8):

```bash
cd <bdt_prod>/tmp/grid_search_plan
python3 collect_results.py --runs <bdt_prod>/runs --out <results_dir> \
    [--best <tag>] [--git-remote git@github.com:you/bdt-grid-results.git] [--push]
```

## Структура каталога

```
README.md                 # что это, как получено, лучший конфиг + AUC
env.json                  # provenance: ROOT, host, датасет/код md5, seed, split
grid.csv                  # 432 строки: ранг, тег, 5 гиперпараметров, AUC, wall_s
results.csv               # 432 строки: те же + рабочие точки (rej@eff50/80/90, eff@rej90/95/99)
results.jsonl             # полный metrics.json каждого конфига (канонический источник)
per_class/bkg_pass.csv    # тег × класс фона: доля прошедших (weighted) при eff_sig = 0.8
per_class/sig_eff.csv     # тег × класс сигнала: эффективность при том же рабочем point
best/
  config.json             # конфиг победителя (как в metrics.json, полный)
  metrics.json            # его метрики: AUC, рабочие точки, per-class карты, fold_results
  roc.csv                 # tpr,fpr,threshold — downsampled до ~2000 точек, полная точность
  scores.csv.gz           # ВСЕ тестовые события: score,weight,label,classId,eta,phi,clusterPt,n_cells
  model/TMVAClassification_BDTG.weights.xml   # веса TMVA (текст, ~0.06–2 МБ)
  model/*.class.C?        # НЕ включаем (сотни КБ, не нужен для графиков)
plots/                    # появится позже: сюда я кладу готовые PNG/PDF
```

## Схемы (типы, единицы)

`grid.csv` / `results.csv` — по строке на конфиг, сортировка по убыванию AUC:

| колонка | тип | смысл |
|---|---|---|
| `rank` | int | 1 = лучший |
| `tag` | str | уникальный тег прогона (`runs/<tag>/`) |
| `ntrees`, `depth`, `ncuts` | int | NTrees, MaxDepth, nCuts |
| `beta` | float | Shrinkage для Grad / AdaBoostBeta для AdaBoost |
| `boost` | str | `Grad` / `AdaBoost` |
| `auc` | float | **взвешенная** ROC AUC на тесте (30 %), полная точность |
| `auc_err` | float | 0 для holdout; СКО по фолдам при `folds=5` |
| `auc_unweighted` | float | контроль без весов |
| `n_signal`, `n_background` | int | 13 401 / 65 667 |
| `wall_s` | float | время прогона, с |
| `rej_bkg_at_eff50/80/90` | float | 1 − ε_bkg при ε_sig = 0.5/0.8/0.9 |
| `eff_sig_at_rej90/95/99` | float | ε_sig при 1 − ε_bkg = 0.9/0.95/0.99 |
| `threshold_at_eff80` | float | порог BDT-скора при ε_sig = 0.8 |

`best/roc.csv`: `tpr,fpr,threshold` (tpr = ε_sig, fpr = ε_bkg), взвешенные.
`best/scores.csv.gz`: `score,weight,label,classId,eta,phi,clusterPt,n_cells`,
где `label` 1 = сигнал, `classId` 0..8 — исходный класс (для разложения фона).

`per_class/*.csv`: первая колонка `tag`, дальше `class0..class8`; пустая ячейка =
класс не входит в соответствующую группу (сигнал/фон) для этого конфига.

## Какие графики из чего строятся

| график отчёта | источник |
|---|---|
| AUC vs NTrees (по Depth, серии Beta/nCuts/Boost) | `results.csv` |
| теплокарта AUC(NTrees × Depth) | `results.csv` |
| AUC vs Beta, AUC vs nCuts (box/violin) | `results.csv` |
| Grad vs AdaBoost | `results.csv` |
| кривая ранжирования 432 конфигов + топ-20 | `results.csv` |
| parallel coordinates топ-20 | `grid.csv` |
| AUC vs время прогона (цена/качество) | `grid.csv` |
| распределение AUC по сетке | `results.csv` |
| ROC победителя + рабочая точка + AUC | `best/roc.csv` |
| распределения скора (сигнал/фон, по классам) | `best/scores.csv.gz` |
| ε_sig и 1 − ε_bkg vs pT, η, n_cells | `best/scores.csv.gz` |
| вклад классов фона при рабочей точке | `best/metrics.json`, `per_class/bkg_pass.csv` |
| таблица «конфиг победителя» для слайда | `best/config.json` + `env.json` |
| воспроизведение модели | `best/model/weights.xml` + `env.json` (seed, split) |

## Объём (замерено на одном конфиге, экстраполяция на 432)

| файл | 1 конфиг | 432 конфига |
|---|---|---|
| `results.jsonl` | 1.5 КБ | ~650 КБ |
| `results.csv` / `grid.csv` | 0.35 / 0.14 КБ | ~150 / ~60 КБ |
| `per_class/*.csv` | 0.35 КБ | ~60 КБ |
| `best/roc.csv` | 73 КБ | 73 КБ |
| `best/scores.csv.gz` | 474 КБ | 474 КБ |
| `best/model/weights.xml` | 62 КБ (50 деревьев) | до ~2 МБ (1600 деревьев) |
| **итого** | ~0.6 МБ | **~1.5–3 МБ** |

Ничего бинарного, кроме `scores.csv.gz`; диффы читаемые, история осмысленная.

## Протокол git

- репозиторий **отдельный** от spdroot: `bdt-grid-results` (данные ≠ код);
- ветка `main`, коммит: `BDT grid scan: 432 configs, best AUC 0.86xxx`;
- тег: `grid-YYYYMMDD`;
- `.gitignore` не нужен: в каталоге только перечисленные файлы;
- пуш: `--git-remote <url> --push` (в `collect_results.py` уже реализовано:
  `git init`, `add -A`, `commit`, `remote add`, `push -u`).

## Что НЕ пушить

- `runs/` целиком (432 × ~14 МБ = ~6 ГБ);
- `model.root` победителя (11 МБ) — для графиков не нужен, веса в XML достаточно;
- `roc.csv` всех 432 конфигов (0.8 МБ × 432 ≈ 350 МБ) — в отчёт идут только ROC победителя;
- `work/` (промежуточные деревья).

## Контракт

Я строю все графики **только** из этого каталога: `results.csv`/`grid.csv` —
процесс поиска, `best/roc.csv` + `best/scores.csv.gz` + `best/metrics.json` —
итоговый классификатор. Если чего-то не хватает для графика, это правится здесь,
а не досылается с кластера отдельно.
