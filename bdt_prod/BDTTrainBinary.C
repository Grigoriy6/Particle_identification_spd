// BDTTrainBinary.C
//
// Одна бинарная BDT-модель на (возможно) многоклассовом датасете:
//   * переразметка классов в signal/background (списки кодов или имён);
//   * веса событий по выражению, отдельно для каждого класса ("4:2*w; *:w");
//   * разбиение holdout (70/30) или k-fold (n моделей, среднее и СКО AUC);
//   * метрики: взвешенная ROC AUC, рабочие точки, состав фона по классам;
//   * артефакты в runs/<tag>/: config.json, metrics.json, roc.csv, scores.root,
//     model.root + dataset/weights/*.weights.xml.
//
// Использование:
//   root -l -b -q 'BDTTrainBinary.C+("dataset=features.root; signal=4; background=other; split=kfold")'
//
// Конфиг: строка "key=value; key=value; ..." (см. BDTConfig ниже).

#include "TFile.h"
#include "TTree.h"
#include "TBranch.h"
#include "TLeaf.h"
#include "TString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TTreeFormula.h"
#include "TMemFile.h"
#include "TRandom3.h"

#include "TMVA/Factory.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Tools.h"
#include "TMVA/Reader.h"

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <ctime>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <random>
#include <sstream>
#include <fstream>
#include <iomanip>
#include <limits>
#include <chrono>

// ------------------------------------------------------------------- helpers

static inline std::string BdtTrim(const std::string& s)
{
    size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

static std::vector<std::string> BdtSplit(const std::string& s, char sep)
{
    std::vector<std::string> out;
    std::string cur;
    std::stringstream ss(s);
    while (std::getline(ss, cur, sep)) out.push_back(BdtTrim(cur));
    return out;
}

static std::string BdtJsonEsc(const std::string& s)
{
    std::string o;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '"' || c == '\\') { o += '\\'; o += c; }
        else if (c == '\n') o += "\\n";
        else o += c;
    }
    return o;
}

static bool BdtStartsWith(const std::string& s, const std::string& p)
{
    return s.size() >= p.size() && s.compare(0, p.size(), p) == 0;
}

// --------------------------------------------------------------------- config

struct BDTConfig {
    std::string dataset;
    std::string tree         = "features";
    std::string labelBranch  = "label";
    std::string signal       = "4";
    std::string background   = "other";
    std::string weights      = "";
    std::string variables    = "default";
    std::string split        = "holdout";
    int         folds        = 5;
    double      trainFrac    = 0.7;
    int         seed         = 12345;
    std::string norm         = "numEvents";
    std::string tmva         = "NTrees=800:MaxDepth=3:BoostType=Grad:Shrinkage=0.1:"
                               "UseBaggedBoost:BaggedSampleFraction=0.5:"
                               "SeparationType=GiniIndex:nCuts=20";
    std::string outDir       = "spdroot_mephi/bdt_prod/runs";
    std::string workDir      = "spdroot_mephi/bdt_prod/work";
    std::string tag          = "";
    bool        resume       = false;
    bool        keepWork     = false;
    bool        verbose      = true;
};

struct BDTResult {
    std::string tag;
    bool   ok = false;
    double auc = 0.0;
    double aucErr = 0.0;
    double aucUnweighted = 0.0;
    std::vector<double> foldAuc;
    std::vector<std::string> variables;
    Long64_t nSignal = 0, nBackground = 0;
    std::string err;
};

// ------------------------------------------------------------------ names/sets

static const int kBdtNC = 9;
static const char* kBdtClassNames[kBdtNC] = {
    "pi0_primary_merged",
    "pi0_primary",
    "pi0_secondary",
    "eta_primary",
    "gamma_primary",
    "antineutron",
    "merged_clusters_besides_primpi0",
    "contains_charged_particle_aw",
    "other"
};

static int BdtClassByName(const std::string& nm)
{
    for (int i = 0; i < kBdtNC; ++i) if (nm == kBdtClassNames[i]) return i;
    return -1;
}

// 22 переменные старой модели
static const char* kBdtDefaultVars[] = {
    "eratio", "lwidth", "Reta", "Rphi", "deltaE", "s1_divided_s9",
    "s9_minus_s1_over_s25_minus_s1", "m2_plus_s1_over_s4", "s6_over_s9",
    "m2_plus_s1_over_s9", "etaCog25", "phiCog25", "Sxx25", "Syy25", "Sxy25",
    "r2", "tailsImportance", "kappa",
    "clusterEnergy", "centralEta", "centralPhi", "centralZ"
};
static const int kBdtNDefault = 22;

// "all" = default + детекторные/энергетические переменные
static const char* kBdtExtraVars[] = {
    "eta", "phi", "clusterPt", "noise_edep",
    "centralHit_x", "centralHit_y", "centralHit_z", "n_cells"
};
static const int kBdtNExtra = 8;

// ------------------------------------------------------------------- parsing

static BDTConfig BdtParseConfig(const std::string& s)
{
    BDTConfig c;
    std::vector<std::string> toks = BdtSplit(s, ';');
    for (size_t i = 0; i < toks.size(); ++i) {
        const std::string& tok = toks[i];
        if (tok.empty()) continue;
        size_t p = tok.find('=');
        if (p == std::string::npos) {
            std::fprintf(stderr, "BDTTrain: ignoring token without '=': '%s'\n", tok.c_str());
            continue;
        }
        std::string key = BdtTrim(tok.substr(0, p));
        std::string val = BdtTrim(tok.substr(p + 1));
        for (size_t k = 0; k < key.size(); ++k) key[k] = (char)std::tolower(key[k]);

        if      (key == "dataset")     c.dataset = val;
        else if (key == "tree")        c.tree = val;
        else if (key == "labelbranch") c.labelBranch = val;
        else if (key == "signal")      c.signal = val;
        else if (key == "background")  c.background = val;
        else if (key == "weights")     c.weights = val;
        else if (key == "variables")   c.variables = val;
        else if (key == "split")       c.split = val;
        else if (key == "folds")       c.folds = std::atoi(val.c_str());
        else if (key == "trainfrac")   c.trainFrac = std::atof(val.c_str());
        else if (key == "seed")        c.seed = std::atoi(val.c_str());
        else if (key == "norm")        c.norm = val;
        else if (key == "tmva")        c.tmva = val;
        else if (key == "outdir")      c.outDir = val;
        else if (key == "workdir")     c.workDir = val;
        else if (key == "tag")         c.tag = val;
        else if (key == "resume")      c.resume = (std::atoi(val.c_str()) != 0);
        else if (key == "keepwork")    c.keepWork = (std::atoi(val.c_str()) != 0);
        else if (key == "verbose")     c.verbose = (std::atoi(val.c_str()) != 0);
        else std::fprintf(stderr, "BDTTrain: unknown option '%s' ignored\n", key.c_str());
    }
    return c;
}

static bool BdtResolveClasses(const std::string& sigSpec, const std::string& bkgSpec,
                              std::set<int>& sig, std::set<int>& bkg, std::string& err)
{
    sig.clear(); bkg.clear();

    std::vector<std::string> st = BdtSplit(sigSpec, ',');
    for (size_t i = 0; i < st.size(); ++i) {
        if (st[i].empty()) continue;
        int code = -1;
        if (st[i].size() == 1 && std::isdigit((unsigned char)st[i][0])) code = st[i][0] - '0';
        else if (st[i].size() > 1 && (std::isdigit((unsigned char)st[i][0]) || st[i][0] == '-')) code = std::atoi(st[i].c_str());
        else code = BdtClassByName(st[i]);
        if (code < 0 || code >= kBdtNC) {
            err = "unknown signal class token '" + st[i] + "'";
            return false;
        }
        sig.insert(code);
    }
    if (sig.empty()) { err = "signal class list is empty"; return false; }

    std::vector<std::string> bt = BdtSplit(bkgSpec, ',');
    bool useOther = false;
    for (size_t i = 0; i < bt.size(); ++i) {
        if (bt[i].empty()) continue;
        if (bt[i] == "other" || bt[i] == "*" || bt[i] == "rest") { useOther = true; continue; }
        int code = -1;
        if (bt[i].size() == 1 && std::isdigit((unsigned char)bt[i][0])) code = bt[i][0] - '0';
        else if (bt[i].size() > 1 && (std::isdigit((unsigned char)bt[i][0]) || bt[i][0] == '-')) code = std::atoi(bt[i].c_str());
        else code = BdtClassByName(bt[i]);
        if (code < 0 || code >= kBdtNC) {
            err = "unknown background class token '" + bt[i] + "'";
            return false;
        }
        bkg.insert(code);
    }
    if (useOther) {
        for (int c = 0; c < kBdtNC; ++c) if (!sig.count(c)) bkg.insert(c);
    }
    if (bkg.empty()) { err = "background class list is empty"; return false; }
    for (std::set<int>::iterator it = sig.begin(); it != sig.end(); ++it) {
        if (bkg.count(*it)) { err = "class " + std::to_string(*it) + " is in both signal and background"; return false; }
    }
    return true;
}

static bool BdtResolveVariables(const std::string& spec, TTree* t,
                                std::vector<std::string>& vars, std::string& err)
{
    vars.clear();
    std::string base = spec;
    std::vector<std::string> excludes;
    size_t p = spec.find(':');
    if (p != std::string::npos) {
        base = BdtTrim(spec.substr(0, p));
        excludes = BdtSplit(spec.substr(p + 1), ',');
    }

    if (base == "default" || base == "all") {
        for (int i = 0; i < kBdtNDefault; ++i) vars.push_back(kBdtDefaultVars[i]);
        if (base == "all") for (int i = 0; i < kBdtNExtra; ++i) vars.push_back(kBdtExtraVars[i]);
    } else if (!base.empty()) {
        vars = BdtSplit(base, ',');
    }
    if (vars.empty()) { err = "empty variable list"; return false; }

    for (size_t i = 0; i < excludes.size(); ++i) {
        if (excludes[i].empty()) continue;
        std::vector<std::string>::iterator it = std::find(vars.begin(), vars.end(), excludes[i]);
        if (it != vars.end()) vars.erase(it);
    }

    for (size_t i = 0; i < vars.size(); ++i) {
        if (!t->GetBranch(vars[i].c_str())) {
            err = "variable branch not found in tree: " + vars[i];
            return false;
        }
    }
    return true;
}

struct WeightSpec {
    std::string def;
    std::map<int, std::string> byClass;
    bool useWeights = false;
};

static bool BdtParseWeights(const std::string& spec, WeightSpec& out, std::string& err)
{
    out = WeightSpec();
    out.def = "1.0";
    out.useWeights = false;

    std::vector<std::string> toks = BdtSplit(spec, ',');
    for (size_t i = 0; i < toks.size(); ++i) {
        if (toks[i].empty()) continue;
        size_t p = toks[i].find(':');
        if (p == std::string::npos) {
            // одно выражение на все классы
            out.def = toks[i];
            out.useWeights = true;
            continue;
        }
        std::string key = BdtTrim(toks[i].substr(0, p));
        std::string expr = BdtTrim(toks[i].substr(p + 1));
        if (expr.empty()) { err = "empty weight expression for '" + key + "'"; return false; }
        if (key == "*" || key == "other") { out.def = expr; out.useWeights = true; continue; }
        int code = -1;
        if (key.size() <= 2 && (std::isdigit((unsigned char)key[0]) || key[0] == '-')) code = std::atoi(key.c_str());
        else code = BdtClassByName(key);
        if (code < 0 || code >= kBdtNC) { err = "unknown class in weights: '" + key + "'"; return false; }
        out.byClass[code] = expr;
        out.useWeights = true;
    }
    return true;
}

static std::string BdtLeafType(TTree* t, const std::string& name)
{
    if (!t) return "";
    TBranch* b = t->GetBranch(name.c_str());
    if (!b) return "";
    TLeaf* l = b->GetLeaf(b->GetName());
    return l ? std::string(l->GetTypeName()) : std::string();
}

// ------------------------------------------------------------- work tree build

struct BdtVarBuf {
    std::string name;
    char type = 0;         // 'F', 'D', 'I'
    Float_t fv = 0;
    Double_t dv = 0;
    Int_t iv = 0;

    bool bind(TTree* t)
    {
        const std::string tn = BdtLeafType(t, name);
        if (tn == "Float_t")       { type = 'F'; t->SetBranchAddress(name.c_str(), &fv); return true; }
        if (tn == "Double_t")      { type = 'D'; t->SetBranchAddress(name.c_str(), &dv); return true; }
        if (tn == "Int_t" || tn == "Short_t" || tn == "UInt_t" || tn == "UShort_t"
            || tn == "Char_t" || tn == "UChar_t") { type = 'I'; t->SetBranchAddress(name.c_str(), &iv); return true; }
        return false;
    }
    float value() const
    {
        if (type == 'F') return fv;
        if (type == 'D') return (float)dv;
        return (float)iv;
    }
};

static bool BdtBuildWorkTree(const BDTConfig& cfg,
                             const std::vector<std::string>& vars,
                             const std::set<int>& sig, const std::set<int>& bkg,
                             const WeightSpec& wspec,
                             const std::string& workFile,
                             Long64_t& nSig, Long64_t& nBkg,
                             std::string& err)
{
    TFile* fin = TFile::Open(cfg.dataset.c_str(), "READ");
    if (!fin || fin->IsZombie()) { err = "cannot open dataset " + cfg.dataset; return false; }
    TTree* t = (TTree*)fin->Get(cfg.tree.c_str());
    if (!t) { err = "tree not found: " + cfg.tree; fin->Close(); return false; }

    const std::string lt = BdtLeafType(t, cfg.labelBranch);
    if (lt.find("Int") == std::string::npos && lt.find("Short") == std::string::npos) {
        err = "label branch '" + cfg.labelBranch + "' has type '" + lt + "' (integer expected)";
        fin->Close();
        return false;
    }

    const Long64_t n = t->GetEntries();
    std::vector<int>    label(n, -1);
    std::vector<double> wraw(n, 1.0);
    std::vector<int>    foldOf(n, -1);
    std::vector<char>   keep(n, 0);

    Int_t lbl = -1;
    t->SetBranchAddress(cfg.labelBranch.c_str(), &lbl);

    // ---- weights (pass 1) ---------------------------------------------------
    std::map<std::string, TTreeFormula*> formulas;
    auto getFormula = [&](const std::string& expr) -> TTreeFormula* {
        std::map<std::string, TTreeFormula*>::iterator it = formulas.find(expr);
        if (it != formulas.end()) return it->second;
        TString nm = Form("bdtWf%d", (int)formulas.size());
        TTreeFormula* f = new TTreeFormula(nm, expr.c_str(), t);
        if (f->GetNdim() <= 0 && expr != "1.0" && expr != "1") {
            std::fprintf(stderr, "BDTTrain: weight expression has no variables: '%s'\n", expr.c_str());
        }
        formulas[expr] = f;
        return f;
    };

    Long64_t nBadWeight = 0, nOther = 0;
    std::map<int, Long64_t> nPerClass;
    std::map<int, double>   sumPerClass;

    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        label[i] = lbl;
        const bool isSig = sig.count(lbl) > 0;
        const bool isBkg = bkg.count(lbl) > 0;
        if (!isSig && !isBkg) { nOther++; continue; }

        std::string expr = wspec.def;
        std::map<int, std::string>::const_iterator it = wspec.byClass.find(lbl);
        if (it != wspec.byClass.end()) expr = it->second;

        double w = 1.0;
        if (wspec.useWeights) {
            TTreeFormula* f = getFormula(expr);
            w = f->EvalInstance();
        }
        if (!std::isfinite(w) || w <= 0.0) { nBadWeight++; continue; }

        wraw[i] = w;
        keep[i] = 1;
        nPerClass[lbl]++;
        sumPerClass[lbl] += w;
    }

    for (std::map<std::string, TTreeFormula*>::iterator it = formulas.begin();
         it != formulas.end(); ++it) delete it->second;
    formulas.clear();

    // ---- per-class normalisation -------------------------------------------
    std::map<int, double> scale;
    for (std::map<int, double>::iterator it = sumPerClass.begin(); it != sumPerClass.end(); ++it) {
        scale[it->first] = 1.0;
        if (cfg.norm == "perclassequal" || cfg.norm == "perClassEqual") {
            if (it->second > 0.0) scale[it->first] = 1.0 / it->second;
            if (nPerClass[it->first] < 5) {
                std::fprintf(stderr,
                    "BDTTrain: WARNING class %d has only %lld events; perClassEqual gives them "
                    "a large total weight\n", it->first, (long long)nPerClass[it->first]);
            }
        }
    }

    // ---- split (stratified by class) ---------------------------------------
    const int nFolds = (cfg.split == "kfold") ? std::max(2, cfg.folds) : 2;
    for (int c = 0; c < kBdtNC; ++c) {
        std::vector<Long64_t> idx;
        for (Long64_t i = 0; i < n; ++i) if (keep[i] && label[i] == c) idx.push_back(i);
        if (idx.empty()) continue;
        std::mt19937 rng((unsigned)(cfg.seed + 7919 * c));
        std::shuffle(idx.begin(), idx.end(), rng);
        if (cfg.split == "kfold") {
            for (size_t p = 0; p < idx.size(); ++p) foldOf[idx[p]] = (int)(p % (size_t)nFolds);
        } else {
            const size_t nTest = (size_t)std::llround((1.0 - cfg.trainFrac) * (double)idx.size());
            for (size_t p = 0; p < idx.size(); ++p)
                foldOf[idx[p]] = (p < nTest) ? 0 : 1;
        }
    }

    // ---- write work tree (pass 2) ------------------------------------------
    gSystem->mkdir(cfg.workDir.c_str(), kTRUE);
    TFile* fout = new TFile(workFile.c_str(), "RECREATE");
    if (!fout || fout->IsZombie()) { err = "cannot create " + workFile; fin->Close(); return false; }
    TTree* tw = new TTree("bdt", "binary training tree");

    std::vector<BdtVarBuf> bufs(vars.size());
    std::vector<Float_t>   outv(vars.size(), 0.0f);
    for (size_t v = 0; v < vars.size(); ++v) {
        bufs[v].name = vars[v];
        if (!bufs[v].bind(t)) { err = "unsupported branch type for variable " + vars[v]; return false; }
        tw->Branch(vars[v].c_str(), &outv[v], Form("%s/F", vars[v].c_str()));
    }

    // kinematics spectators (for efficiency-vs-pt/eta plots of the best model);
    // skipped when the same name is already a training variable
    auto isVar = [&](const std::string& nm) {
        for (size_t v = 0; v < vars.size(); ++v) if (vars[v] == nm) return true;
        return false;
    };
    Float_t sp_eta = 0.0f, sp_phi = 0.0f, sp_pt = 0.0f;
    Int_t   sp_nc = 0;
    const bool spEta = !isVar("eta")       && t->GetBranch("eta")       != nullptr;
    const bool spPhi = !isVar("phi")       && t->GetBranch("phi")       != nullptr;
    const bool spPt  = !isVar("clusterPt") && t->GetBranch("clusterPt") != nullptr;
    const bool spNc  = !isVar("n_cells")   && t->GetBranch("n_cells")   != nullptr;
    if (spEta) { tw->Branch("eta",       &sp_eta, "eta/F");       t->SetBranchAddress("eta", &sp_eta); }
    if (spPhi) { tw->Branch("phi",       &sp_phi, "phi/F");       t->SetBranchAddress("phi", &sp_phi); }
    if (spPt)  { tw->Branch("clusterPt", &sp_pt,  "clusterPt/F"); t->SetBranchAddress("clusterPt", &sp_pt); }
    if (spNc)  { tw->Branch("n_cells",   &sp_nc,  "n_cells/I");   t->SetBranchAddress("n_cells", &sp_nc); }

    Int_t   o_label = 0, o_fold = 0, o_class = 0;
    Float_t o_w = 1.0f;
    tw->Branch("bdtLabel", &o_label, "bdtLabel/I");
    tw->Branch("bdtWeight", &o_w, "bdtWeight/F");
    tw->Branch("foldId", &o_fold, "foldId/I");
    tw->Branch("classId", &o_class, "classId/I");

    nSig = 0; nBkg = 0;
    for (Long64_t i = 0; i < n; ++i) {
        if (!keep[i]) continue;
        t->GetEntry(i);
        for (size_t v = 0; v < vars.size(); ++v) outv[v] = bufs[v].value();
        o_label = sig.count(label[i]) ? 1 : 0;
        o_w     = (Float_t)(wraw[i] * scale[label[i]]);
        o_fold  = foldOf[i];
        o_class = label[i];
        tw->Fill();
        if (o_label) nSig++; else nBkg++;
    }

    // ---- report -------------------------------------------------------------
    if (cfg.verbose) {
        std::printf("\n=== BDTTrain: work tree ===\n");
        std::printf("dataset   : %s (tree %s, %lld entries)\n",
                    cfg.dataset.c_str(), cfg.tree.c_str(), (long long)n);
        std::printf("signal    : "); for (std::set<int>::iterator it = sig.begin(); it != sig.end(); ++it) std::printf("%d ", *it);
        std::printf("(n=%lld)\n", (long long)nSig);
        std::printf("background: "); for (std::set<int>::iterator it = bkg.begin(); it != bkg.end(); ++it) std::printf("%d ", *it);
        std::printf("(n=%lld)\n", (long long)nBkg);
        std::printf("classes not used: %lld ; bad weights dropped: %lld\n", (long long)nOther, (long long)nBadWeight);
        std::printf("split     : %s", cfg.split.c_str());
        if (cfg.split == "kfold") std::printf(" (folds=%d)", nFolds);
        else std::printf(" (trainFrac=%.2f)", cfg.trainFrac);
        std::printf(" ; norm=%s\n", cfg.norm.c_str());
        std::printf("weights   : %s\n", wspec.useWeights ? cfg.weights.c_str() : "<none>");
        std::printf("%-10s %-42s %8s %14s\n", "label", "class", "n", "sum(w)");
        for (std::map<int, Long64_t>::iterator it = nPerClass.begin(); it != nPerClass.end(); ++it) {
            std::printf("%-10d %-42s %8lld %14.4g\n", it->first,
                        (it->first >= 0 && it->first < kBdtNC) ? kBdtClassNames[it->first] : "?",
                        (long long)it->second, sumPerClass[it->first] * scale[it->first]);
        }
        for (int k = 0; k < nFolds; ++k) {
            Long64_t ns = 0, nb = 0;
            for (Long64_t i = 0; i < n; ++i) {
                if (!keep[i] || foldOf[i] != k) continue;
                if (sig.count(label[i])) ns++; else nb++;
            }
            std::printf("  fold %d: nSignal=%lld nBackground=%lld\n", k, (long long)ns, (long long)nb);
        }
    }

    fout->cd();
    tw->Write("", TObject::kOverwrite);
    fout->Close();
    delete fout;
    fin->Close();
    delete fin;
    return true;
}

// -------------------------------------------------------------------- metrics

struct BdtRoc {
    std::vector<double> tpr, fpr, thr;
};

static double BdtRocCurve(const std::vector<double>& score, const std::vector<int>& isSig,
                          const std::vector<double>& w, bool weighted, BdtRoc* out)
{
    const size_t n = score.size();
    std::vector<size_t> idx(n);
    for (size_t i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return score[a] > score[b]; });

    double wS = 0.0, wB = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double wi = weighted ? w[i] : 1.0;
        if (isSig[i]) wS += wi; else wB += wi;
    }
    if (wS <= 0.0 || wB <= 0.0) return 0.0;

    double auc = 0.0, accS = 0.0, accB = 0.0;
    double prevTpr = 0.0, prevFpr = 0.0;
    if (out) { out->tpr.clear(); out->fpr.clear(); out->thr.clear(); }

    for (size_t j = 0; j < n; ++j) {
        const size_t i = idx[j];
        const double wi = weighted ? w[i] : 1.0;
        if (isSig[i]) accS += wi; else accB += wi;
        const double tpr = accS / wS;
        const double fpr = accB / wB;
        auc += (fpr - prevFpr) * 0.5 * (tpr + prevTpr);
        prevTpr = tpr; prevFpr = fpr;
        if (out) {
            out->tpr.push_back(tpr);
            out->fpr.push_back(fpr);
            out->thr.push_back(score[i]);
        }
    }
    return auc;
}

// background rejection at fixed signal efficiency (linear interpolation in tpr)
static double BdtRejAtTpr(const BdtRoc& r, double tprTarget)
{
    if (r.tpr.empty()) return 0.0;
    for (size_t i = 0; i < r.tpr.size(); ++i) {
        if (r.tpr[i] >= tprTarget) {
            double fpr = r.fpr[i];
            if (i > 0 && r.tpr[i] > r.tpr[i - 1]) {
                const double t = (tprTarget - r.tpr[i - 1]) / (r.tpr[i] - r.tpr[i - 1]);
                fpr = r.fpr[i - 1] + t * (r.fpr[i] - r.fpr[i - 1]);
            }
            return 1.0 - fpr;
        }
    }
    return 1.0 - r.fpr.back();
}

static double BdtTprAtFpr(const BdtRoc& r, double fprTarget)
{
    if (r.fpr.empty()) return 0.0;
    for (size_t i = 0; i < r.fpr.size(); ++i) {
        if (r.fpr[i] >= fprTarget) {
            double tpr = r.tpr[i];
            if (i > 0 && r.fpr[i] > r.fpr[i - 1]) {
                const double t = (fprTarget - r.fpr[i - 1]) / (r.fpr[i] - r.fpr[i - 1]);
                tpr = r.tpr[i - 1] + t * (r.tpr[i] - r.tpr[i - 1]);
            }
            return tpr;
        }
    }
    return r.tpr.back();
}

struct BdtFoldMetrics {
    int    fold = 0;
    double auc = 0.0, aucUnweighted = 0.0;
    double rejAt50 = 0.0, rejAt80 = 0.0, rejAt90 = 0.0;
    double effAtRej90 = 0.0, effAtRej95 = 0.0, effAtRej99 = 0.0;
    double thrAtEff80 = 0.0;
    Long64_t nSigTest = 0, nBkgTest = 0;
    double wSigTest = 0.0, wBkgTest = 0.0;
    std::map<int, double> bkgPassFraction;   // class -> weighted fraction passing cut at eff80
    std::map<int, double> sigEffPerClass;    // class -> weighted efficiency at eff80
    BdtRoc roc;
};

static bool BdtRunFold(const BDTConfig& cfg, const std::string& workFile,
                       const std::vector<std::string>& vars, int fold,
                       const std::string& foldDir, BdtFoldMetrics& m, std::string& err)
{
    TFile* fw = TFile::Open(workFile.c_str(), "READ");
    if (!fw || fw->IsZombie()) { err = "cannot open work tree " + workFile; return false; }
    TTree* tw = (TTree*)fw->Get("bdt");
    if (!tw) { err = "work tree 'bdt' not found"; fw->Close(); return false; }

    // TMVA reads the events through cuts on the work tree itself: no copies, and the
    // training/testing roles are explicit (otherwise TMVA re-splits the combined trees)
    const TCut cutSigTrain(Form("bdtLabel==1 && foldId!=%d", fold));
    const TCut cutSigTest(Form("bdtLabel==1 && foldId==%d",  fold));
    const TCut cutBkgTrain(Form("bdtLabel==0 && foldId!=%d", fold));
    const TCut cutBkgTest(Form("bdtLabel==0 && foldId==%d",  fold));

    const Long64_t nSTr = tw->GetEntries(cutSigTrain);
    const Long64_t nBTr = tw->GetEntries(cutBkgTrain);
    const Long64_t nSTe = tw->GetEntries(cutSigTest);
    const Long64_t nBTe = tw->GetEntries(cutBkgTest);
    if (nSTr == 0 || nBTr == 0 || nSTe == 0 || nBTe == 0) {
        err = Form("empty fold %d (train sig=%lld bkg=%lld, test sig=%lld bkg=%lld)",
                   fold, (long long)nSTr, (long long)nBTr, (long long)nSTe, (long long)nBTe);
        fw->Close();
        return false;
    }

    gSystem->mkdir(foldDir.c_str(), kTRUE);
    const std::string oldCwd = gSystem->WorkingDirectory();
    if (gSystem->cd(foldDir.c_str()) != 1) { err = "cannot cd to " + foldDir; fw->Close(); return false; }

    TFile* fm = new TFile("model.root", "RECREATE");
    if (!fm || fm->IsZombie()) { err = "cannot create model.root"; gSystem->cd(oldCwd.c_str()); fw->Close(); return false; }

    TMVA::Tools::Instance();
    TMVA::Factory* factory = new TMVA::Factory(
        "TMVAClassification", fm,
        "!V:!Silent:Color:DrawProgressBar:Transformations=I:AnalysisType=Classification");
    TMVA::DataLoader* dl = new TMVA::DataLoader("dataset");
    for (size_t v = 0; v < vars.size(); ++v) dl->AddVariable(vars[v].c_str(), "", "", 'F');

    dl->AddTree(tw, "Signal",     1.0, cutSigTrain, TMVA::Types::kTraining);
    dl->AddTree(tw, "Signal",     1.0, cutSigTest,  TMVA::Types::kTesting);
    dl->AddTree(tw, "Background", 1.0, cutBkgTrain, TMVA::Types::kTraining);
    dl->AddTree(tw, "Background", 1.0, cutBkgTest,  TMVA::Types::kTesting);
    dl->SetSignalWeightExpression("bdtWeight");
    dl->SetBackgroundWeightExpression("bdtWeight");

    std::string norm = cfg.norm;
    for (size_t i = 0; i < norm.size(); ++i) norm[i] = (char)std::tolower(norm[i]);
    TString normOpt = "NumEvents";
    if (norm == "equalnumevents") normOpt = "EqualNumEvents";
    else if (norm == "none")      normOpt = "None";

    dl->PrepareTrainingAndTestTree("", Form("NormMode=%s:!V", normOpt.Data()));

    factory->BookMethod(dl, TMVA::Types::kBDT, "BDTG", cfg.tmva.c_str());
    factory->TrainAllMethods();
    factory->TestAllMethods();
    factory->EvaluateAllMethods();

    delete factory;
    delete dl;
    fm->Close();
    delete fm;
    gSystem->cd(oldCwd.c_str());

    // ---- reader on the held-out fold ---------------------------------------
    const std::string wfile = foldDir + "/dataset/weights/TMVAClassification_BDTG.weights.xml";
    if (gSystem->AccessPathName(wfile.c_str())) { err = "weights file not written: " + wfile; fw->Close(); return false; }

    TMVA::Reader* reader = new TMVA::Reader("!V:!Silent");
    std::vector<Float_t> buf(vars.size(), 0.0f);
    for (size_t v = 0; v < vars.size(); ++v) reader->AddVariable(vars[v].c_str(), &buf[v]);
    reader->BookMVA("BDTG", wfile.c_str());

    Float_t wgt = 1.0f;
    Int_t   lbl = 0, cls = 0, fid = 0;
    Float_t sp_eta = 0.0f, sp_phi = 0.0f, sp_pt = 0.0f;
    Int_t   sp_nc = 0;
    auto isVar2 = [&](const std::string& nm) {
        for (size_t v = 0; v < vars.size(); ++v) if (vars[v] == nm) return true;
        return false;
    };
    const bool hasEta = !isVar2("eta")       && tw->GetBranch("eta")       != nullptr;
    const bool hasPhi = !isVar2("phi")       && tw->GetBranch("phi")       != nullptr;
    const bool hasPt  = !isVar2("clusterPt") && tw->GetBranch("clusterPt") != nullptr;
    const bool hasNc  = !isVar2("n_cells")   && tw->GetBranch("n_cells")   != nullptr;
    if (hasEta) tw->SetBranchAddress("eta", &sp_eta);
    if (hasPhi) tw->SetBranchAddress("phi", &sp_phi);
    if (hasPt)  tw->SetBranchAddress("clusterPt", &sp_pt);
    if (hasNc)  tw->SetBranchAddress("n_cells", &sp_nc);
    tw->SetBranchAddress("bdtWeight", &wgt);
    tw->SetBranchAddress("bdtLabel", &lbl);
    tw->SetBranchAddress("classId", &cls);
    tw->SetBranchAddress("foldId", &fid);
    for (size_t v = 0; v < vars.size(); ++v) tw->SetBranchAddress(vars[v].c_str(), &buf[v]);

    std::vector<double> score, weight;
    std::vector<int>    isSig, classId;
    std::vector<double> etaV, phiV, ptV;
    std::vector<int>    ncV;
    const Long64_t nAll = tw->GetEntries();
    for (Long64_t i = 0; i < nAll; ++i) {
        tw->GetEntry(i);
        if (fid != fold) continue;
        score.push_back(reader->EvaluateMVA("BDTG"));
        weight.push_back(wgt);
        isSig.push_back(lbl);
        classId.push_back(cls);
        etaV.push_back(sp_eta); phiV.push_back(sp_phi);
        ptV.push_back(sp_pt);   ncV.push_back(sp_nc);
    }
    delete reader;

    m.fold = fold;
    m.nSigTest = nSTe;
    m.nBkgTest = nBTe;
    m.auc = 0.0; m.aucUnweighted = 0.0;
    m.auc = BdtRocCurve(score, isSig, weight, true, &m.roc);
    m.aucUnweighted = BdtRocCurve(score, isSig, weight, false, nullptr);

    m.rejAt50 = BdtRejAtTpr(m.roc, 0.50);
    m.rejAt80 = BdtRejAtTpr(m.roc, 0.80);
    m.rejAt90 = BdtRejAtTpr(m.roc, 0.90);
    m.effAtRej90 = BdtTprAtFpr(m.roc, 0.10);
    m.effAtRej95 = BdtTprAtFpr(m.roc, 0.05);
    m.effAtRej99 = BdtTprAtFpr(m.roc, 0.01);

    // threshold at eps_sig = 0.8
    double thr80 = 0.0;
    for (size_t i = 0; i < m.roc.tpr.size(); ++i) {
        if (m.roc.tpr[i] >= 0.80) {
            if (i > 0 && m.roc.tpr[i] > m.roc.tpr[i - 1]) {
                const double t = (0.80 - m.roc.tpr[i - 1]) / (m.roc.tpr[i] - m.roc.tpr[i - 1]);
                thr80 = m.roc.thr[i - 1] + t * (m.roc.thr[i] - m.roc.thr[i - 1]);
            } else {
                thr80 = m.roc.thr[i];
            }
            break;
        }
    }
    if (m.roc.tpr.empty()) thr80 = 0.0;
    m.thrAtEff80 = thr80;

    // per-class composition at that working point
    std::map<int, double> wSum, wPass;
    double wS = 0.0, wB = 0.0;
    for (size_t i = 0; i < score.size(); ++i) {
        wSum[classId[i]] += weight[i];
        if (isSig[i]) wS += weight[i]; else wB += weight[i];
        if (score[i] >= thr80) wPass[classId[i]] += weight[i];
    }
    m.wSigTest = wS; m.wBkgTest = wB;
    // distinguish by membership in the config classes
    std::set<int> sigCls, bkgCls;
    {
        std::string e;
        if (!BdtResolveClasses(cfg.signal, cfg.background, sigCls, bkgCls, e)) {
            err = e; fw->Close(); return false;
        }
    }
    for (std::map<int, double>::iterator it = wSum.begin(); it != wSum.end(); ++it) {
        if (it->second <= 0.0) continue;
        const double frac = wPass[it->first] / it->second;
        if (sigCls.count(it->first)) m.sigEffPerClass[it->first] = frac;
        else                         m.bkgPassFraction[it->first] = frac;
    }

    // save per-fold artifacts
    {
        std::ofstream roc(Form("%s/roc.csv", foldDir.c_str()));
        roc << "tpr,fpr,threshold\n";
        for (size_t i = 0; i < m.roc.tpr.size(); ++i) {
            roc << std::setprecision(8) << m.roc.tpr[i] << "," << m.roc.fpr[i] << ","
                << m.roc.thr[i] << "\n";
        }
    }
    {
        TFile* fs = new TFile(Form("%s/scores.root", foldDir.c_str()), "RECREATE");
        TTree* ts = new TTree("scores", "test-set scores");
        Double_t s_score = 0, s_w = 0, s_eta = 0, s_phi = 0, s_pt = 0;
        Int_t s_lbl = 0, s_cls = 0, s_nc = 0;
        ts->Branch("score", &s_score, "score/D");
        ts->Branch("weight", &s_w, "weight/D");
        ts->Branch("label", &s_lbl, "label/I");
        ts->Branch("classId", &s_cls, "classId/I");
        if (hasEta) ts->Branch("eta", &s_eta, "eta/D");
        if (hasPhi) ts->Branch("phi", &s_phi, "phi/D");
        if (hasPt)  ts->Branch("clusterPt", &s_pt, "clusterPt/D");
        if (hasNc)  ts->Branch("n_cells", &s_nc, "n_cells/I");
        for (size_t i = 0; i < score.size(); ++i) {
            s_score = score[i]; s_w = weight[i]; s_lbl = isSig[i]; s_cls = classId[i];
            s_eta = etaV[i]; s_phi = phiV[i]; s_pt = ptV[i]; s_nc = ncV[i];
            ts->Fill();
        }
        fs->cd();
        ts->Write("", TObject::kOverwrite);
        fs->Close();
        delete fs;
    }

    fw->Close();
    delete fw;
    return true;
}

// ------------------------------------------------------------------- helpers

static std::string BdtAbsPath(const std::string& p)
{
    TString s = gSystem->ExpandPathName(p.c_str());
    if (s.Length() == 0) return p;
    if (s[0] != '/') s = TString(gSystem->WorkingDirectory()) + "/" + s;
    return std::string(s.Data());
}

static std::string BdtTmvaParam(const std::string& opts, const std::string& key)
{
    std::string k = key + "=";
    size_t p = opts.find(k);
    if (p == std::string::npos) return "";
    size_t e = opts.find(':', p);
    return opts.substr(p + k.size(), (e == std::string::npos) ? std::string::npos : e - p - k.size());
}

static std::string BdtMakeTag(const BDTConfig& cfg)
{
    std::string nt = BdtTmvaParam(cfg.tmva, "NTrees");   if (nt.empty()) nt = "def";
    std::string md = BdtTmvaParam(cfg.tmva, "MaxDepth"); if (md.empty()) md = "def";
    std::string bt = BdtTmvaParam(cfg.tmva, "BoostType");if (bt.empty()) bt = "def";
    std::string sig = cfg.signal, bkg = cfg.background;
    for (size_t i = 0; i < sig.size(); ++i) if (sig[i] == ',' || sig[i] == ' ') sig[i] = '-';
    for (size_t i = 0; i < bkg.size(); ++i) if (bkg[i] == ',' || bkg[i] == ' ') bkg[i] = '-';

    std::ostringstream base;
    base << "s" << sig << "_b" << bkg << "_NT" << nt << "_D" << md << "_" << bt;
    const std::string key = cfg.tmva + "|" + cfg.weights + "|" + cfg.variables + "|" +
                            cfg.split + "|" + std::to_string(cfg.folds) + "|" +
                            (cfg.split == "holdout" ? std::to_string(cfg.trainFrac) : "") + "|" +
                            std::to_string(cfg.seed) + "|" + cfg.norm;
    const size_t h = std::hash<std::string>()(key);
    std::ostringstream tag;
    tag << base.str() << "_" << std::hex << (h & 0xffffffffu);
    return tag.str();
}

static bool BdtWriteText(const std::string& path, const std::string& txt)
{
    std::ofstream f(path.c_str());
    if (!f) return false;
    f << txt;
    return true;
}

static bool BdtReadMetricsAuc(const std::string& path, double& auc, double& aucErr)
{
    std::ifstream f(path.c_str());
    if (!f) return false;
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string s = ss.str();
    auto grab = [&](const std::string& key, double& out) -> bool {
        size_t p = s.find("\"" + key + "\"");
        if (p == std::string::npos) return false;
        p = s.find(':', p);
        if (p == std::string::npos) return false;
        out = std::atof(s.c_str() + p + 1);
        return true;
    };
    if (!grab("auc", auc)) return false;
    if (!grab("auc_err", aucErr)) aucErr = 0.0;
    return true;
}

// ---------------------------------------------------------------------- train

int BDTTrain(const BDTConfig& cfgIn, BDTResult* out)
{
    BDTConfig cfg = cfgIn;
    BDTResult local;
    BDTResult* res = out ? out : &local;
    *res = BDTResult();
    const std::chrono::steady_clock::time_point tStart = std::chrono::steady_clock::now();

    if (cfg.dataset.empty()) {
        res->err = "dataset is required (dataset=/path/to/features.root)";
        std::fprintf(stderr, "BDTTrain: %s\n", res->err.c_str());
        return 1;
    }
    cfg.dataset  = BdtAbsPath(cfg.dataset);
    cfg.outDir   = BdtAbsPath(cfg.outDir);
    cfg.workDir  = BdtAbsPath(cfg.workDir);
    if (cfg.tag.empty()) cfg.tag = BdtMakeTag(cfg);
    res->tag = cfg.tag;

    const std::string runDir = cfg.outDir + "/" + cfg.tag;
    const std::string workFile = cfg.workDir + "/" + cfg.tag + ".root";
    const std::string metricsPath = runDir + "/metrics.json";

    if (cfg.resume && !gSystem->AccessPathName(metricsPath.c_str())) {
        double a = 0.0, e = 0.0;
        if (BdtReadMetricsAuc(metricsPath, a, e)) {
            res->auc = a; res->aucErr = e; res->ok = true;
            std::printf("BDTTrain: resume, existing %s (auc=%.5f +- %.5f)\n",
                        metricsPath.c_str(), a, e);
            return 0;
        }
    }

    // ---- classes / variables / weights ------------------------------------
    std::set<int> sig, bkg;
    std::string err;
    if (!BdtResolveClasses(cfg.signal, cfg.background, sig, bkg, err)) {
        res->err = err; std::fprintf(stderr, "BDTTrain: %s\n", err.c_str()); return 1;
    }
    WeightSpec wspec;
    if (!BdtParseWeights(cfg.weights, wspec, err)) {
        res->err = err; std::fprintf(stderr, "BDTTrain: %s\n", err.c_str()); return 1;
    }
    {
        TFile* f = TFile::Open(cfg.dataset.c_str(), "READ");
        if (!f || f->IsZombie()) { res->err = "cannot open " + cfg.dataset; return 1; }
        TTree* t = (TTree*)f->Get(cfg.tree.c_str());
        if (!t) { res->err = "tree not found: " + cfg.tree; f->Close(); delete f; return 1; }
        if (!BdtResolveVariables(cfg.variables, t, res->variables, err)) {
            res->err = err; f->Close(); delete f; return 1;
        }
        f->Close();
        delete f;
    }

    // ---- work tree ---------------------------------------------------------
    gSystem->mkdir(cfg.workDir.c_str(), kTRUE);
    Long64_t nSig = 0, nBkg = 0;
    if (!BdtBuildWorkTree(cfg, res->variables, sig, bkg, wspec, workFile,
                          nSig, nBkg, err)) {
        res->err = err; std::fprintf(stderr, "BDTTrain: %s\n", err.c_str()); return 1;
    }
    res->nSignal = nSig;
    res->nBackground = nBkg;

    const int nModels = (cfg.split == "kfold") ? std::max(2, cfg.folds) : 1;

    // ---- train the folds ---------------------------------------------------
    std::vector<BdtFoldMetrics> fm(nModels);
    for (int k = 0; k < nModels; ++k) {
        const std::string foldDir = runDir + "/fold" + std::to_string(k);
        if (cfg.verbose) std::printf("\n--- fold %d/%d (%s) ---\n", k + 1, nModels, foldDir.c_str());
        if (!BdtRunFold(cfg, workFile, res->variables, k, foldDir, fm[k], err)) {
            res->err = err; std::fprintf(stderr, "BDTTrain: %s\n", err.c_str());
            if (!cfg.keepWork) gSystem->Unlink(workFile.c_str());
            return 1;
        }
        res->foldAuc.push_back(fm[k].auc);
    }
    const double wallS = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - tStart).count();

    // ---- aggregate ---------------------------------------------------------
    double sum = 0.0;
    for (int k = 0; k < nModels; ++k) sum += fm[k].auc;
    res->auc = sum / (double)nModels;
    double var = 0.0;
    if (nModels > 1) {
        for (int k = 0; k < nModels; ++k) var += (fm[k].auc - res->auc) * (fm[k].auc - res->auc);
        res->aucErr = std::sqrt(var / (double)(nModels - 1));
    } else {
        res->aucErr = 0.0;
    }
    res->aucUnweighted = fm[0].aucUnweighted;

    // ---- artifacts ---------------------------------------------------------
    {
        std::ostringstream js;
        js << "{\n";
        js << "  \"tag\": \"" << BdtJsonEsc(cfg.tag) << "\",\n";
        js << "  \"dataset\": \"" << BdtJsonEsc(cfg.dataset) << "\",\n";
        js << "  \"tree\": \"" << BdtJsonEsc(cfg.tree) << "\",\n";
        js << "  \"signal\": \"" << BdtJsonEsc(cfg.signal) << "\",\n";
        js << "  \"background\": \"" << BdtJsonEsc(cfg.background) << "\",\n";
        js << "  \"weights\": \"" << BdtJsonEsc(cfg.weights) << "\",\n";
        js << "  \"norm\": \"" << BdtJsonEsc(cfg.norm) << "\",\n";
        js << "  \"split\": \"" << BdtJsonEsc(cfg.split) << "\",\n";
        js << "  \"folds_requested\": " << cfg.folds << ",\n";
        js << "  \"train_frac\": " << cfg.trainFrac << ",\n";
        js << "  \"seed\": " << cfg.seed << ",\n";
        js << "  \"tmva\": \"" << BdtJsonEsc(cfg.tmva) << "\",\n";
        js << "  \"variables\": [";
        for (size_t i = 0; i < res->variables.size(); ++i) {
            js << (i ? ", " : "") << "\"" << BdtJsonEsc(res->variables[i]) << "\"";
        }
        js << "],\n";
        js << "  \"n_signal\": " << nSig << ",\n";
        js << "  \"n_background\": " << nBkg << ",\n";
        js << "  \"wall_s\": " << std::setprecision(6) << wallS << ",\n";
        js << "  \"auc\": " << std::setprecision(10) << res->auc << ",\n";
        js << "  \"auc_err\": " << res->aucErr << ",\n";
        js << "  \"auc_unweighted\": " << res->aucUnweighted << ",\n";
        js << "  \"fold_results\": [";
        for (int k = 0; k < nModels; ++k) {
            js << (k ? ", " : "") << "{\"fold\": " << k
               << ", \"auc\": " << fm[k].auc
               << ", \"auc_unweighted\": " << fm[k].aucUnweighted
               << ", \"n_signal_test\": " << fm[k].nSigTest
               << ", \"n_background_test\": " << fm[k].nBkgTest << "}";
        }
        js << "],\n";
        js << "  \"working_points\": {\"rej_bkg_at_eff50\": " << fm[0].rejAt50
           << ", \"rej_bkg_at_eff80\": " << fm[0].rejAt80
           << ", \"rej_bkg_at_eff90\": " << fm[0].rejAt90
           << ", \"eff_sig_at_rej90\": " << fm[0].effAtRej90
           << ", \"eff_sig_at_rej95\": " << fm[0].effAtRej95
           << ", \"eff_sig_at_rej99\": " << fm[0].effAtRej99
           << ", \"threshold_at_eff80\": " << fm[0].thrAtEff80 << "},\n";
        js << "  \"background_pass_at_eff80\": {";
        bool first = true;
        for (std::map<int, double>::iterator it = fm[0].bkgPassFraction.begin();
             it != fm[0].bkgPassFraction.end(); ++it) {
            js << (first ? "" : ", ") << "\"" << it->first << "\": " << it->second;
            first = false;
        }
        js << "},\n";
        js << "  \"signal_eff_at_eff80\": {";
        first = true;
        for (std::map<int, double>::iterator it = fm[0].sigEffPerClass.begin();
             it != fm[0].sigEffPerClass.end(); ++it) {
            js << (first ? "" : ", ") << "\"" << it->first << "\": " << it->second;
            first = false;
        }
        js << "}\n}\n";

        gSystem->mkdir(runDir.c_str(), kTRUE);
        if (!BdtWriteText(runDir + "/config.json", js.str())) {
            std::fprintf(stderr, "BDTTrain: cannot write config.json in %s\n", runDir.c_str());
        }
        if (!BdtWriteText(metricsPath, js.str())) {
            std::fprintf(stderr, "BDTTrain: cannot write metrics.json in %s\n", runDir.c_str());
        }
        if (nModels == 1) {
            gSystem->CopyFile((runDir + "/fold0/roc.csv").c_str(), (runDir + "/roc.csv").c_str(), kTRUE);
        }
    }

    if (!cfg.keepWork) gSystem->Unlink(workFile.c_str());

    if (cfg.verbose) {
        std::printf("\n=== BDTTrain result ===\n");
        std::printf("tag        : %s\n", cfg.tag.c_str());
        std::printf("auc        : %.6f", res->auc);
        if (nModels > 1) std::printf(" +- %.6f (n=%d folds)", res->aucErr, nModels);
        std::printf("\n");
        for (int k = 0; k < nModels; ++k) {
            std::printf("  fold %d: auc=%.6f (nSigTest=%lld nBkgTest=%lld)\n",
                        k, fm[k].auc, (long long)fm[k].nSigTest, (long long)fm[k].nBkgTest);
        }
        std::printf("working points (fold 0): rej@eff50=%.4f rej@eff80=%.4f rej@eff90=%.4f\n",
                    fm[0].rejAt50, fm[0].rejAt80, fm[0].rejAt90);
        std::printf("artifacts  : %s\n", runDir.c_str());
    }

    res->ok = true;
    return 0;
}

int BDTTrain(const char* options)
{
    BDTConfig cfg = BdtParseConfig(options ? options : "");
    return BDTTrain(cfg, nullptr);
}

int BDTTrain(const std::string& options)
{
    return BDTTrain(options.c_str());
}

// CLI entry: root -l -b -q 'BDTTrainBinary.C+("dataset=...; signal=4")'
int BDTTrainBinary(const char* options)
{
    return BDTTrain(options);
}
