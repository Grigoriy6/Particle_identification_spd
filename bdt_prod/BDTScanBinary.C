// BDTScanBinary.C
//
// Грид по гиперпараметрам поверх BDTTrainBinary.C: каждый конфиг обучается
// отдельной моделью (или k-fold ансамблем), результат дописывается в
// scan/scan.csv, в конце — таблица, best.json и scan.md.
//
// Использование:
//   root -l -b -q 'BDTScanBinary.C+("dataset=features.root; signal=4; background=other; folds=1")'
//
// Сетка задаётся теми же ключами, что и конфиг, но со списками через запятую:
//   ntrees=200,400,800 ; maxdepth=2,3 ; shrinkage=0.1,0.3 ; ncuts=20,40 ;
//   boost=Grad,AdaBoost ; signal=4,5 ; weights="",perclassequal
// Всё, что не перечислено в сетке, берётся из базового конфига.

#include "BDTTrainBinary.C"

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <sstream>
#include <fstream>
#include <iomanip>

struct BDTGrid {
    std::vector<std::string> ntrees;
    std::vector<std::string> maxdepth;
    std::vector<std::string> shrinkage;
    std::vector<std::string> ncuts;
    std::vector<std::string> boost;
    std::vector<std::string> signal;
    std::vector<std::string> background;
    std::vector<std::string> weights;
    std::vector<std::string> variables;
    std::vector<std::string> folds;
};

static std::vector<std::string> BdtList(const std::string& v)
{
    std::vector<std::string> out = BdtSplit(v, ',');
    std::vector<std::string> res;
    for (size_t i = 0; i < out.size(); ++i) if (!out[i].empty()) res.push_back(out[i]);
    if (res.empty()) res.push_back(v);
    return res;
}

static BDTGrid BdtParseGrid(const std::string& s)
{
    BDTGrid g;
    std::vector<std::string> toks = BdtSplit(s, ';');
    for (size_t i = 0; i < toks.size(); ++i) {
        const std::string& tok = toks[i];
        if (tok.empty()) continue;
        size_t p = tok.find('=');
        if (p == std::string::npos) continue;
        std::string key = BdtTrim(tok.substr(0, p));
        std::string val = BdtTrim(tok.substr(p + 1));
        for (size_t k = 0; k < key.size(); ++k) key[k] = (char)std::tolower(key[k]);

        if      (key == "ntrees")     g.ntrees     = BdtList(val);
        else if (key == "maxdepth")   g.maxdepth   = BdtList(val);
        else if (key == "shrinkage")  g.shrinkage  = BdtList(val);
        else if (key == "ncuts")      g.ncuts      = BdtList(val);
        else if (key == "boost")      g.boost      = BdtList(val);
        else if (key == "signal")     g.signal     = BdtList(val);
        else if (key == "background") g.background = BdtList(val);
        else if (key == "weights")    g.weights    = BdtList(val);
        else if (key == "variables")  g.variables  = BdtList(val);
        else if (key == "folds")      g.folds      = BdtList(val);
        else std::fprintf(stderr, "BDTScan: unknown grid key '%s' ignored\n", key.c_str());
    }
    return g;
}

static std::string BdtSetTmvaOption(const std::string& opts, const std::string& key,
                                    const std::string& val)
{
    std::string o = opts;
    const std::string k = key + "=";
    size_t p = o.find(k);
    if (p != std::string::npos) {
        size_t e = o.find(':', p);
        o = o.substr(0, p) + k + val + (e == std::string::npos ? "" : o.substr(e));
    } else {
        if (!o.empty() && o[o.size() - 1] != ':') o += ":";
        o += k + val;
    }
    return o;
}

struct BdtScanRow {
    BDTConfig cfg;
    BDTResult res;
    std::string ntrees, maxdepth, shrinkage, ncuts, boost;
};

static bool BdtCsvExists(const std::string& path)
{
    return !gSystem->AccessPathName(path.c_str());
}

static void BdtAppendScanCsv(const std::string& path, const BdtScanRow& r)
{
    const bool isNew = !BdtCsvExists(path);
    std::ofstream f(path.c_str(), std::ios::app);
    if (!f) return;
    if (isNew) {
        f << "tag,auc,auc_err,ntrees,maxdepth,shrinkage,ncuts,boost,"
             "signal,background,weights,variables,split,folds,n_signal,n_background,err\n";
    }
    f << r.cfg.tag << "," << std::setprecision(8) << r.res.auc << "," << r.res.aucErr << ","
      << r.ntrees << "," << r.maxdepth << "," << r.shrinkage << "," << r.ncuts << ","
      << r.boost << "," << "\"" << r.cfg.signal << "\",\"" << r.cfg.background << "\","
      << "\"" << r.cfg.weights << "\",\"" << r.cfg.variables << "\","
      << r.cfg.split << "," << r.cfg.folds << ","
      << r.res.nSignal << "," << r.res.nBackground << ","
      << "\"" << r.res.err << "\"\n";
}

static std::string BdtStripQuotes(std::string s)
{
    if (s.size() >= 2 && s[0] == '"' && s[s.size() - 1] == '"') s = s.substr(1, s.size() - 2);
    return s;
}

// читает scan.csv, чтобы при resume подхватить уже посчитанные AUC
static std::map<std::string, std::pair<double, double> > BdtReadScanCsv(const std::string& path)
{
    std::map<std::string, std::pair<double, double> > out;
    if (!BdtCsvExists(path)) return out;
    std::ifstream f(path.c_str());
    std::string line;
    std::getline(f, line);   // header
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string cell, tag;
        std::vector<std::string> cells;
        while (std::getline(ss, cell, ',')) cells.push_back(cell);
        if (cells.size() < 3) continue;
        tag = BdtStripQuotes(cells[0]);
        out[tag] = std::make_pair(std::atof(cells[1].c_str()), std::atof(cells[2].c_str()));
    }
    return out;
}

static void BdtWriteScanSummary(const std::string& dir,
                                const std::vector<BdtScanRow>& rows)
{
    gSystem->mkdir(dir.c_str(), kTRUE);

    std::vector<BdtScanRow> sorted = rows;
    std::sort(sorted.begin(), sorted.end(),
              [](const BdtScanRow& a, const BdtScanRow& b) { return a.res.auc > b.res.auc; });

    {
        std::ofstream js((dir + "/best.json").c_str());
        if (js && !sorted.empty()) {
            const BdtScanRow& b = sorted.front();
            js << "{\n  \"tag\": \"" << BdtJsonEsc(b.cfg.tag) << "\",\n"
               << "  \"auc\": " << b.res.auc << ",\n"
               << "  \"auc_err\": " << b.res.aucErr << ",\n"
               << "  \"ntrees\": " << b.ntrees << ",\n"
               << "  \"maxdepth\": " << b.maxdepth << ",\n"
               << "  \"shrinkage\": " << b.shrinkage << ",\n"
               << "  \"ncuts\": " << b.ncuts << ",\n"
               << "  \"boost\": \"" << BdtJsonEsc(b.boost) << "\",\n"
               << "  \"signal\": \"" << BdtJsonEsc(b.cfg.signal) << "\",\n"
               << "  \"background\": \"" << BdtJsonEsc(b.cfg.background) << "\",\n"
               << "  \"weights\": \"" << BdtJsonEsc(b.cfg.weights) << "\",\n"
               << "  \"variables\": \"" << BdtJsonEsc(b.cfg.variables) << "\",\n"
               << "  \"split\": \"" << BdtJsonEsc(b.cfg.split) << "\",\n"
               << "  \"folds\": " << b.cfg.folds << ",\n"
               << "  \"tmva\": \"" << BdtJsonEsc(b.cfg.tmva) << "\"\n}\n";
        }
    }

    std::ofstream md((dir + "/scan.md").c_str());
    if (md) {
        md << "# BDT scan\n\n| # | AUC | err | tag | NTrees | Depth | Shrink | nCuts | Boost | sig | bkg |\n";
        md << "|---|---|---|---|---|---|---|---|---|---|---|\n";
        for (size_t i = 0; i < sorted.size() && i < 50; ++i) {
            const BdtScanRow& r = sorted[i];
            md << "| " << (i + 1) << " | " << std::fixed << std::setprecision(5) << r.res.auc
               << " | " << r.res.aucErr << " | " << r.cfg.tag << " | " << r.ntrees
               << " | " << r.maxdepth << " | " << r.shrinkage << " | " << r.ncuts
               << " | " << r.boost << " | " << r.cfg.signal << " | " << r.cfg.background << " |\n";
        }
    }
}

void BDTScan(const BDTConfig& baseIn, const BDTGrid& gridIn)
{
    BDTConfig base = baseIn;
    BDTGrid grid = gridIn;

    if (grid.ntrees.empty())     grid.ntrees.push_back(BdtTmvaParam(base.tmva, "NTrees"));
    if (grid.maxdepth.empty())   grid.maxdepth.push_back(BdtTmvaParam(base.tmva, "MaxDepth"));
    if (grid.shrinkage.empty())  grid.shrinkage.push_back(BdtTmvaParam(base.tmva, "Shrinkage"));
    if (grid.ncuts.empty())      grid.ncuts.push_back(BdtTmvaParam(base.tmva, "nCuts"));
    if (grid.boost.empty())      grid.boost.push_back(BdtTmvaParam(base.tmva, "BoostType"));
    if (grid.signal.empty())     grid.signal.push_back(base.signal);
    if (grid.background.empty()) grid.background.push_back(base.background);
    if (grid.weights.empty())    grid.weights.push_back(base.weights);
    if (grid.variables.empty())  grid.variables.push_back(base.variables);
    if (grid.folds.empty())      grid.folds.push_back(std::to_string(base.folds));

    for (size_t i = 0; i < grid.ntrees.size(); ++i)     if (grid.ntrees[i] == "def" || grid.ntrees[i].empty()) grid.ntrees[i] = "800";
    for (size_t i = 0; i < grid.maxdepth.size(); ++i)   if (grid.maxdepth[i] == "def" || grid.maxdepth[i].empty()) grid.maxdepth[i] = "3";
    for (size_t i = 0; i < grid.shrinkage.size(); ++i)  if (grid.shrinkage[i] == "def" || grid.shrinkage[i].empty()) grid.shrinkage[i] = "0.1";
    for (size_t i = 0; i < grid.ncuts.size(); ++i)      if (grid.ncuts[i] == "def" || grid.ncuts[i].empty()) grid.ncuts[i] = "20";
    for (size_t i = 0; i < grid.boost.size(); ++i)      if (grid.boost[i] == "def" || grid.boost[i].empty()) grid.boost[i] = "Grad";

    const std::string scanDir = base.outDir + "/scan";
    gSystem->mkdir(scanDir.c_str(), kTRUE);
    const std::string csvPath = base.tag.empty() ? (scanDir + "/scan.csv")
                                                 : (scanDir + "/scan_" + base.tag + ".csv");
    std::map<std::string, std::pair<double, double> > done;
    if (base.resume) done = BdtReadScanCsv(csvPath);

    std::vector<BdtScanRow> rows;
    size_t nTotal = 0, nSkipped = 0, nFailed = 0;

    for (size_t ib = 0; ib < grid.boost.size(); ++ib)
    for (size_t it = 0; it < grid.ntrees.size(); ++it)
    for (size_t id = 0; id < grid.maxdepth.size(); ++id)
    for (size_t ish = 0; ish < grid.shrinkage.size(); ++ish)
    for (size_t ic = 0; ic < grid.ncuts.size(); ++ic)
    for (size_t isig = 0; isig < grid.signal.size(); ++isig)
    for (size_t ibkg = 0; ibkg < grid.background.size(); ++ibkg)
    for (size_t iw = 0; iw < grid.weights.size(); ++iw)
    for (size_t iv = 0; iv < grid.variables.size(); ++iv)
    for (size_t ifo = 0; ifo < grid.folds.size(); ++ifo)
    {
        nTotal++;
        BDTConfig cfg = base;
        cfg.tmva = BdtSetTmvaOption(cfg.tmva, "NTrees", grid.ntrees[it]);
        cfg.tmva = BdtSetTmvaOption(cfg.tmva, "MaxDepth", grid.maxdepth[id]);
        cfg.tmva = BdtSetTmvaOption(cfg.tmva, "nCuts", grid.ncuts[ic]);
        cfg.tmva = BdtSetTmvaOption(cfg.tmva, "BoostType", grid.boost[ib]);
        cfg.tmva = BdtSetTmvaOption(cfg.tmva, "Shrinkage", grid.shrinkage[ish]);
        cfg.signal     = grid.signal[isig];
        cfg.background = grid.background[ibkg];
        cfg.weights    = grid.weights[iw];
        cfg.variables  = grid.variables[iv];
        cfg.folds      = std::atoi(grid.folds[ifo].c_str());
        cfg.tag        = "";
        cfg.resume     = base.resume;

        BdtScanRow row;
        row.cfg = cfg;
        row.ntrees = grid.ntrees[it]; row.maxdepth = grid.maxdepth[id];
        row.shrinkage = grid.shrinkage[ish]; row.ncuts = grid.ncuts[ic];
        row.boost = grid.boost[ib];

        // предварительный тег (BDTTrain вычислит тот же)
        row.cfg.tag = BdtMakeTag(cfg);
        row.cfg.tag = base.tag.empty() ? row.cfg.tag : (base.tag + "_" + row.cfg.tag);

        if (base.resume && done.count(row.cfg.tag)) {
            row.res.auc = done[row.cfg.tag].first;
            row.res.aucErr = done[row.cfg.tag].second;
            row.res.ok = true;
            nSkipped++;
            rows.push_back(row);
            std::printf("[%zu/%zu] resume %s -> auc=%.5f\n", nTotal, nTotal, row.cfg.tag.c_str(), row.res.auc);
            continue;
        }

        std::printf("\n[%zu] tag=%s NTrees=%s Depth=%s Shrink=%s nCuts=%s Boost=%s sig=%s bkg=%s w='%s' folds=%s\n",
                    nTotal, row.cfg.tag.c_str(), row.ntrees.c_str(), row.maxdepth.c_str(),
                    row.shrinkage.c_str(), row.ncuts.c_str(), row.boost.c_str(),
                    cfg.signal.c_str(), cfg.background.c_str(), cfg.weights.c_str(),
                    grid.folds[ifo].c_str());
        std::fflush(stdout);

        BDTResult res;
        int rc = BDTTrain(row.cfg, &res);
        row.res = res;
        if (rc != 0 || !res.ok) {
            nFailed++;
            std::fprintf(stderr, "BDTScan: config failed: %s\n", res.err.c_str());
            BdtAppendScanCsv(csvPath, row);
            continue;
        }
        rows.push_back(row);
        BdtAppendScanCsv(csvPath, row);
    }

    BdtWriteScanSummary(scanDir, rows);
    std::sort(rows.begin(), rows.end(),
              [](const BdtScanRow& a, const BdtScanRow& b) { return a.res.auc > b.res.auc; });

    std::printf("\n=== BDTScan: %zu configs (%zu skipped, %zu failed) ===\n",
                nTotal, nSkipped, nFailed);
    std::printf("%-4s %-10s %-10s %-14s %-8s %-8s %-7s %-8s\n",
                "#", "AUC", "err", "NTrees", "Depth", "Shrink", "nCuts", "Boost");
    for (size_t i = 0; i < rows.size() && i < 20; ++i) {
        std::printf("%-4zu %-10.5f %-10.5f %-14s %-8s %-8s %-7s %-8s\n", i + 1,
                    rows[i].res.auc, rows[i].res.aucErr, rows[i].ntrees.c_str(),
                    rows[i].maxdepth.c_str(), rows[i].shrinkage.c_str(),
                    rows[i].ncuts.c_str(), rows[i].boost.c_str());
    }
    std::printf("\nCSV      : %s\n", csvPath.c_str());
    std::printf("best.json: %s/best.json\n", scanDir.c_str());
    std::printf("scan.md  : %s/scan.md\n", scanDir.c_str());
}

void BDTScan(const std::string& options)
{
    BDTConfig base = BdtParseConfig(options);
    BDTGrid grid = BdtParseGrid(options);
    base.resume = true;
    BDTScan(base, grid);
}

int BDTScanBinary(const char* options)
{
    BDTScan(std::string(options ? options : ""));
    return 0;
}
