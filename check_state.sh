#!/usr/bin/env bash
# Состояние конвейера photon_iden_ecal_pipeline.
#
#   ./check_state.sh            — отчёт: копии макросов, расхождение с исходниками,
#                                 наличие и свежесть данных и результатов
#   ./check_state.sh --update   — перезаписать MANIFEST.tsv текущими хешами
#
# Расположение spdroot: $SPDPROOT, иначе поиск вверх каталога macro/spdroot_mephi,
# иначе /root/spdroot или ~/spdroot. Если spdroot не найден, блоки данных и
# результатов помечаются как недоступные, проверка самих макросов работает.
set -u

DIR=$(cd "$(dirname "$0")" && pwd)
MAN="$DIR/MANIFEST.tsv"

FILES="Reco2RawDatasetFullMCTree.C LabelFilterRawDataset.C InvariantMassFilter.C ClusterTreeStatistics.C TreeStatisticsViewer.C"

# откуда взят каждый файл, путь относительно корня spdroot
origin_of() {
    case "$1" in
        LabelFilterRawDataset.C) echo "macro/spdroot_mephi/labelupd/LabelFilterRawDataset.C" ;;
        *)                       echo "macro/spdroot_mephi/$1" ;;
    esac
}

find_spdroot() {
    if [ -n "${SPDPROOT:-}" ] && [ -d "$SPDPROOT/macro/spdroot_mephi" ]; then
        (cd "$SPDPROOT" && pwd); return 0
    fi
    d=$DIR
    while [ "$d" != "/" ]; do
        if [ -d "$d/macro/spdroot_mephi" ]; then (cd "$d" && pwd); return 0; fi
        d=$(dirname "$d")
    done
    for c in /root/spdroot "$HOME/spdroot"; do
        if [ -d "$c/macro/spdroot_mephi" ]; then (cd "$c" && pwd); return 0; fi
    done
    return 1
}

md5_of() { md5sum "$1" 2>/dev/null | cut -d' ' -f1; }

# ---------------------------------------------------------------- --update
if [ "${1:-}" = "--update" ]; then
    {
        printf '# file\tmd5\tbytes\tmtime\torigin\n'
        for f in $FILES; do
            [ -f "$DIR/$f" ] || { echo "check_state: нет $f" >&2; continue; }
            printf '%s\t%s\t%s\t%s\t%s\n' \
                "$f" "$(md5_of "$DIR/$f")" "$(stat -c%s "$DIR/$f")" \
                "$(stat -c%y "$DIR/$f" | cut -d. -f1)" "$(origin_of "$f")"
        done
    } > "$MAN"
    echo "обновлён $MAN"
    exit 0
fi

SPDPROOT=$(find_spdroot) || SPDPROOT=""
MACRO_DIR="${SPDPROOT:+$SPDPROOT/macro/spdroot_mephi}"

hr() { printf '%s\n' "------------------------------------------------------------"; }

echo "photon_iden_ecal_pipeline: $DIR"
if [ -n "$SPDPROOT" ]; then
    echo "spdroot:                   $SPDPROOT"
else
    echo "spdroot:                   не найден (задайте SPDPROOT=/путь/к/spdroot)"
fi
hr

# ---------------------------------------------------------------- макросы
echo "МАКРОСЫ (сверка с MANIFEST.tsv и с исходниками)"
if [ -f "$MAN" ]; then
    while IFS=$'\t' read -r f sum bytes mtime origin; do
        case "$f" in \#*|'') continue ;; esac
        if [ ! -f "$DIR/$f" ]; then
            printf '  %-32s НЕТ ФАЙЛА\n' "$f"; continue
        fi
        cur=$(md5_of "$DIR/$f")
        if [ "$cur" = "$sum" ]; then state="OK"; else state="ИЗМЕНЁН"; fi
        printf '  %-32s %-8s %s\n' "$f" "$state" "$(stat -c%y "$DIR/$f" | cut -d. -f1)"
        if [ -n "$SPDPROOT" ] && [ -f "$SPDPROOT/$origin" ]; then
            if [ "$(md5_of "$SPDPROOT/$origin")" = "$cur" ]; then
                printf '  %-32s   исходник совпадает (%s)\n' "" "$origin"
            else
                printf '  %-32s   ВНИМАНИЕ: расходится с %s\n' "" "$origin"
            fi
        else
            printf '  %-32s   исходник недоступен: %s\n' "" "$origin"
        fi
    done < "$MAN"
else
    echo "  MANIFEST.tsv отсутствует — запустите ./check_state.sh --update"
fi
hr

# ---------------------------------------------------------------- данные и результаты
if [ -z "$MACRO_DIR" ]; then
    echo "ДАННЫЕ и РЕЗУЛЬТАТЫ: пропущены, spdroot не найден"
    exit 0
fi

echo "ДАННЫЕ"
for f in \
    "dataset_raw_hits_data/minbias_raw_detailed/labeled_dataset_full_pt1GeV.root" \
    "dataset_raw_hits_data/minbias_raw_detailed/labeled_dataset_4m.root" \
    "dataset_raw_hits_data/minbias_raw_detailed/labeled_dataset_4m_gt1GeV.root" \
    "dataset_raw_hits_data/minbias_raw_detailed/testminbias_fullmc.root" \
    "dataset_labeled/minbias/StandardLabelDatasetFullMC.root"
do
    p="$MACRO_DIR/$f"
    if [ -f "$p" ]; then
        printf '  %-62s %8s МБ  %s\n' "$f" \
            "$(( $(stat -c%s "$p") / 1048576 ))" "$(stat -c%y "$p" | cut -d. -f1)"
    else
        printf '  %-62s нет\n' "$f"
    fi
done
hr

echo "РЕЗУЛЬТАТЫ"
for d in \
    "GlobalFilterResults/InvMassFilterFullPt1" \
    "GlobalFilterResults/InvMassFilterResults" \
    "GlobalFilterResults/TreeViewerFullPt1" \
    "reports/full_pt1_classes"
do
    p="$MACRO_DIR/$d"
    if [ -d "$p" ]; then
        n=$(find "$p" -maxdepth 2 -type f | wc -l)
        newest=$(find "$p" -maxdepth 2 -type f -printf '%T@ %TY-%Tm-%Td %TH:%TM\n' \
                 | sort -nr | head -1 | cut -d' ' -f2-3)
        printf '  %-40s %4s файл(ов), свежее: %s\n' "$d" "$n" "$newest"
    else
        printf '  %-40s нет\n' "$d"
    fi
done
hr
echo "Данные и результаты лежат в spdroot и в этот репозиторий не входят."
