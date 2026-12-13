# Кластерный запуск грид-скана BDT

Документ для агента, который будет запускать это на кластере.
Лежит в репозитории `Particle_identification_spd`, путь `bdt_prod/tmp/grid_search_plan/`;
макросы и датасет — в `bdt_prod/`.

## 0. TL;DR

Нужно обучить **432 независимых конфига** BDT и собрать ROC AUC по каждому.
**Задачу нужно распараллелить**: 432 полностью независимых задания, связей между
ними нет. Одно задание = один конфиг = один процесс `root` = **1 ядро, ~400 МБ RAM
(лимит 1 ГБ), ≤15 мин walltime**. Суммарно ~19.6 ч CPU. На выходе — маленький
git-репозиторий с результатами (~2 МБ), формат описан в `OUTPUT_FORMAT.md`.

## 1. Что за задача

Бинарный BDT: сигнал = классы 1,2,3,4,5,7,8 (фотонные/π⁰/η/антинейтрон/заряженные),
фон = классы 0 и 6 (слитые кластеры). Датасет уже размечен и перевзвешен
(`bdtLabel`, `bdtWeight`), признаки посчитаны. Перебираются только гиперпараметры
BDT: `NTrees × MaxDepth × Beta × nCuts × BoostType`.
Метрика — **взвешенная** ROC AUC на отложенных 30 % (важно для отчёта).

## 2. Файлы (макросы и датасет — в `bdt_prod/`, скрипты — в `tmp/grid_search_plan/`)

| путь (от `bdt_prod/`) | размер | зачем |
|---|---|---|
| `BDTTrainBinary.C` | 43 КБ | тренер; должен лежать в корне `bdt_prod/` |
| `BDTPreprocess.C` | 48 КБ | только чтобы пересобрать датасет |
| `data/minbias_simufpt4GeV_pt4GeV_merged_separation_labeling.root` | 7.8 МБ | датасет (79 068 строк, 42 ветки) |
| `tmp/grid_search_plan/make_grid.py` | 3 КБ | генератор 432 конфигов + `grid_costs.tsv` |
| `tmp/grid_search_plan/run_one.sh` | 0.6 КБ | «индекс → прогон одного конфига» |
| `tmp/grid_search_plan/dump_scores.C` | 2 КБ | `scores.root` → `scores.csv` (для упаковки) |
| `tmp/grid_search_plan/collect_results.py` | 11 КБ | упаковка результатов в git-репозиторий |
| `tmp/grid_search_plan/merge_scan.py` | 3.7 КБ | быстрый локальный свод (AUC-таблица) |
| `tmp/grid_search_plan/OUTPUT_FORMAT.md` | 7 КБ | формат результатов (что именно пушить) |

**Датасет в git не попадает** (`data/` в `.gitignore`): после `git pull` на сервере
скопируйте `bdt_prod/data/minbias_simufpt4GeV_pt4GeV_merged_separation_labeling.root`
через `scp` (7.8 МБ) или пересоберите его на сервере командой из раздела 2.
Без этого файла все 432 задания упадут на открытии датасета.

Проверять целостность
по md5 (таблица ниже, раздел 12).

## 3. Требования к окружению

- ROOT с TMVA (проверено на 6.30.08), `python3`, ACLiC/clang;
- `source <rootsys>/bin/thisroot.sh` (или `module load`), `root` в `PATH`;
- **всегда с `-n`**: иначе ROOT подхватит `rootlogon.C` из spdroot-репозитория и
  попытается загрузить `libSpd*`, которых на кластере нет;
- `libSpd`/FAIR/контейнер не нужны — макросы self-contained;
- запись в каталог с `BDTTrainBinary.C` (ACLiC кладёт туда `.so`) или копия в scratch;
- диск: ~14 МБ на конфиг → **~6 ГБ** в `runs/` (нужен scratch; в git едет ~2 МБ).

## 4. Единица работы

```bash
cd <bdt_prod>
root -n -l -b -q 'BDTTrainBinary.C+("<строка из grid.txt>")'
```

Строка конфига (одна, `;`-разделители; всё фиксировано, кроме `tmva=`):

```
dataset=<bdt_prod>/data/minbias_...labeling.root; signal=1,2,3,4,5,7,8; background=other;
weights=bdtWeight; norm=numEvents; split=holdout; folds=1; trainfrac=0.7; seed=12345;
outdir=<bdt_prod>/runs; tmva=NTrees=200:MaxDepth=3:BoostType=Grad:Shrinkage=0.5:nCuts=40:UseBaggedBoost:BaggedSampleFraction=0.5:SeparationType=GiniIndex
```

Результат конфига: `runs/<tag>/{config.json,metrics.json,fold0/{model.root,roc.csv,scores.root,
dataset/weights/*.weights.xml}}`.

## 5. Сетка

`NTrees {50,100,200,400,800,1000,1200,1400,1600} × MaxDepth {2,3,4,5} ×
Beta {0.3,0.5,0.8} × nCuts {20,40} × BoostType {Grad,AdaBoost} = 432`.

`Beta` подставляется в `Shrinkage` для Grad и в `AdaBoostBeta` для AdaBoost —
генератор уже это делает, вручную не переставлять.

```bash
cd <bdt_prod>/tmp/grid_search_plan
BDT_PROD=<абсолютный путь к bdt_prod> python3 make_grid.py
# → grid.txt (432 строки, длинные первыми) и grid_costs.tsv
```

**Важно:** в `grid.txt` попадают абсолютные пути, поэтому генерировать его надо
**на кластере** (или задать `BDT_PROD`/`BDT_DATASET`/`BDT_OUT`).

## 6. Как распараллелить

432 задания независимы, порядок не важен (сортировка по стоимости лишь уменьшает
хвост). Годится любой планировщик.

**A. SLURM array**

```bash
# один раз, до массива: собрать .so и проверить окружение.
# Берём самый дешёвый конфиг (индекс 431): ~15 с прогон + ~20 с сборка .so.
cd <bdt_prod> && mkdir -p tmp/grid_search_plan/logs && bash tmp/grid_search_plan/run_one.sh 431

#SBATCH --array=0-431
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:15:00
bash <bdt_prod>/tmp/grid_search_plan/run_one.sh "$SLURM_ARRAY_TASK_ID" \
     > <bdt_prod>/tmp/grid_search_plan/logs/"$SLURM_ARRAY_TASK_ID".log 2>&1
```

**B. Без планировщика**

```bash
seq 0 431 | xargs -P "$N" -I{} bash <bdt_prod>/tmp/grid_search_plan/run_one.sh {} >/dev/null 2>&1
```

Рекомендации:

- одновременных заданий — сколько позволяет квота (на 16 локальных ядрах упирались
  в RAM: 390 МБ × 16 > 6 ГБ; при `--mem=1G` ограничение — только квота);
- **resume бесплатный**: есть `runs/<tag>/metrics.json` → конфиг пропускается,
  перезапуск массива безопасен;
- логи по одному на задание (`tmp/grid_search_plan/logs/<i>.log`);
- `run_one.sh --print <i>` печатает команду без запуска — проверить кавычки/пути.

## 7. Ресурсы и время

| параметр | значение |
|---|---|
| RSS процесса | 390 МБ (замерено), лимит 1 ГБ |
| walltime на конфиг | среднее 163 с, максимум **653 с** → `00:15:00` |
| суммарно CPU | **19.6 ч** |
| 32 задания параллельно | ~40–60 мин |
| 64 задания параллельно | ~25–35 мин |
| диск | ~6 ГБ (`runs/`), лучше scratch |

## 8. Свод и упаковка результатов

Быстрый взгляд (необязательно):

```bash
cd <bdt_prod>/tmp/grid_search_plan
python3 merge_scan.py --runs <bdt_prod>/runs --out . --expected 432
# → scan.csv, scan.json, best.json, top20.md
```

Упаковка в git-репозиторий (обязательно, формат — `OUTPUT_FORMAT.md`):

```bash
cd <bdt_prod>/tmp/grid_search_plan
python3 collect_results.py --runs <bdt_prod>/runs --out <results_dir> \
    --git-remote git@github.com:<you>/bdt-grid-results.git --push
```

Получается ~2 МБ: `README.md`, `env.json`, `grid.csv`, `results.csv`,
`results.jsonl`, `per_class/*.csv`, `best/{config,metrics,roc.csv,scores.csv.gz,model/weights.xml}`.
`collect_results.py` сам коммитит и пушит (ветка `main`).

## 9. Валидация победителя (не пропускать)

Победитель выбран по одному 70/30-сплиту, поэтому его AUC завышен на ~0.002–0.005.
Возьмите топ-5 строк из `scan.csv`, в каждой замените `split=holdout; folds=1` на
`split=kfold; folds=5`, прогоните как обычные задания (5 заданий, ~9 мин, 1 ГБ).
Сравнивайте `auc_mean ± auc_err`, финал выбирайте по среднему по фолдам.

## 10. Приёмка

- [ ] 432 файла `metrics.json`, теги уникальны, падений нет;
- [ ] AUC в коридоре 0.80–0.88 (калибровочные прогоны, не точки сетки:
      `NTrees=800,D=3,Shrinkage=0.1` → 0.863; `NTrees=400,D=3` → 0.868;
      `NTrees=200,D=5` → 0.866; AdaBoost `NTrees=400,D=3` → 0.863);
- [ ] `scan.csv` — 432 строки, `best.json` есть;
- [ ] топ-5 переобучены с `folds=5`, есть `auc_mean ± std`;
- [ ] репозиторий результатов запушен, в `env.json` записаны md5 датасета и кода;
- [ ] в отчёте указано, что метрика взвешенная (`weights=bdtWeight`).

## 11. Чего делать нельзя

- не использовать `BDTScanBinary.C` (локальный перебор в одном процессе);
- не менять `signal/background/weights/seed/split/trainfrac` — результаты станут
  несравнимы;
- не заменять полную сетку на halving/отсечение;
- не запускать 432 процесса без предварительно собранного `.so`;
- не запускать без `-n`;
- не добавлять `norm=perClassEqual` (перезапишет веса из датасета);
- не пушить `runs/`, `model.root` и ROC всех 432 конфигов (см. `OUTPUT_FORMAT.md`).

## 12. Границы ответственности

Агент кластера сам решает: планировщик, число одновременных заданий, scratch-пути,
логи, ретраи, git-remote.
Не меняет: макросы, датасет, веса, сид, состав сетки и её 432 точки.

## 13. Контрольные суммы

| путь (от `bdt_prod/`) | md5 |
|---|---|
| `BDTTrainBinary.C` | `29e6a3e77c4a1f1c5a8470aa46214207` |
| `BDTPreprocess.C` | `4a3eb20330aafa186d35b3c0278bcb13` |
| `data/minbias_simufpt4GeV_pt4GeV_merged_separation_labeling.root` | `0a0bd1307f89e58b6a6988dd29b060d0` |
| `tmp/grid_search_plan/make_grid.py` | `4c476ff5f848f5d536a957ca3ebe9886` |
| `tmp/grid_search_plan/run_one.sh` | `e4bcd08727c5a4ad09c7294bd7de4e6f` |
| `tmp/grid_search_plan/dump_scores.C` | `858e212f680fa352d049609b88a24855` |
| `tmp/grid_search_plan/collect_results.py` | `d4e82e3742f2752ef906a11c4961b2c8` |
| `tmp/grid_search_plan/merge_scan.py` | `76ad5c90aa982f72ccd2679e3b6c4bdb` |
| `tmp/grid_search_plan/OUTPUT_FORMAT.md` | `4aafbed095f0d773ec51bf5e397f4529` |
