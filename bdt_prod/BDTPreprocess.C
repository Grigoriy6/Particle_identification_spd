// BDTPreprocess.C
//
// Сырой размеченный ECAL-датасет (clusters + cells + metadata) -> дерево
// "features" с 18 shape-признаками, ключами, меткой класса (0..8) и весом w=1.
//
// Формулы признаков перенесены дословно из fillTreeAllClutstersData.C
// (legacy-геометрия: CellSizeEta / CellSizePhi = 0.04, окна 3x3, 5x5, 3x5,
// 3x7, 7x7, 2x2, 3x2, 7x3), поэтому признаки совпадают со старой моделью.
//
// Использование:
//   root -l -b -q 'BDTPreprocess.C+("raw.root","features.root")'
//   root -l -b -q 'BDTPreprocess.C+("raw.root","features.root", 2000)'   // smoke
//
// Инварианты входа (контролируются):
//   * cells записаны блоками по кластеру, в том же порядке, что clusters;
//   * ключ кластера = (file_id, run_id, event_id, cluster_id);
//   * clusters.n_cells == число строк блока;
//   * sum(cells.energy) == clusters.energy.

#include "TFile.h"
#include "TTree.h"
#include "TBranch.h"
#include "TLeaf.h"
#include "TString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "TObject.h"

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <ctime>
#include <string>
#include <vector>
#include <set>
#include <tuple>
#include <random>
#include <fstream>
#include <sstream>
#include <cctype>
#include <numeric>
#include <algorithm>
#include <limits>

// ---------------------------------------------------------------- legacy math

struct HitData {
    double eta   = 0.0;
    double phi   = 0.0;
    double theta = 0.0;
    double energy = 0.0;
    double x = 0.0, y = 0.0, z = 0.0;
};

inline double CellSizeEta(double eta)
{
    const double etaMax  = 1.15;
    const double dEtaMin = 0.017;
    const double dEtaMax = 0.032;
    double aeta = std::fabs(eta);
    if (aeta > etaMax) aeta = etaMax;
    return dEtaMax - (dEtaMax - dEtaMin) * (aeta / etaMax);
}

const double CellSizePhi = 0.04;

inline bool IsHitInWindow(const HitData& hit, double etaCenter, double phiCenter,
                          int nCellsEta, int nCellsPhi)
{
    const double dEta = CellSizeEta(etaCenter);
    const double dPhi = CellSizePhi;

    const double halfEta = 0.5 * nCellsEta * dEta;
    const double halfPhi = 0.5 * nCellsPhi * dPhi;

    double dEtaHit = std::fabs(hit.eta - etaCenter);
    double dPhiHit = std::fabs(hit.phi - phiCenter);
    if (dPhiHit > M_PI) dPhiHit = 2 * M_PI - dPhiHit;

    return (dEtaHit <= halfEta && dPhiHit <= halfPhi);
}

double ComputeEnergyInWindow(const std::vector<HitData>& hits, double etaCenter,
                             double phiCenter, int nCellsEta, int nCellsPhi)
{
    double sumE = 0.0;
    for (size_t i = 0; i < hits.size(); ++i) {
        if (!IsHitInWindow(hits[i], etaCenter, phiCenter, nCellsEta, nCellsPhi)) continue;
        sumE += hits[i].energy;
    }
    return sumE;
}

std::vector<HitData> FindTwoMaxima2D(const std::vector<HitData>& hits, double dR = 0.05)
{
    std::vector<HitData> localMaxima;
    for (size_t i = 0; i < hits.size(); ++i) {
        const HitData& h = hits[i];
        bool isMax = true;
        for (size_t j = 0; j < hits.size(); ++j) {
            if (i == j) continue;
            const HitData& hj = hits[j];
            double dTheta = h.theta - hj.theta;
            double dPhi   = h.phi   - hj.phi;
            if (dPhi >  M_PI) dPhi -= 2 * M_PI;
            if (dPhi < -M_PI) dPhi += 2 * M_PI;
            double deltaR = std::sqrt(dTheta * dTheta + dPhi * dPhi);
            if (deltaR <= dR && hj.energy > h.energy) { isMax = false; break; }
        }
        if (isMax) localMaxima.push_back(h);
    }
    if (localMaxima.size() <= 2) return localMaxima;

    std::sort(localMaxima.begin(), localMaxima.end(),
              [](const HitData& a, const HitData& b) { return a.energy > b.energy; });
    std::vector<HitData> out;
    out.push_back(localMaxima[0]);
    out.push_back(localMaxima[1]);
    return out;
}

std::pair<double, double> FindMaxEnergyHitEtaPhi(const std::vector<HitData>& hits)
{
    if (hits.empty()) return std::make_pair(0.0, 0.0);
    size_t imax = 0;
    for (size_t i = 1; i < hits.size(); ++i) if (hits[i].energy > hits[imax].energy) imax = i;
    return std::make_pair(hits[imax].eta, hits[imax].phi);
}

HitData FindMinEnergyHitBetweenMaxima(const std::vector<HitData>& hits,
                                      const HitData& max1, const HitData& max2)
{
    double etaMin = std::min(max1.eta, max2.eta);
    double etaMax = std::max(max1.eta, max2.eta);
    double phiMin = std::min(max1.phi, max2.phi);
    double phiMax = std::max(max1.phi, max2.phi);

    HitData minHit;   // legacy left this uninitialised; zero-initialised here
    bool found = false;
    double minEnergy = std::numeric_limits<double>::max();

    for (size_t i = 0; i < hits.size(); ++i) {
        const HitData& hit = hits[i];
        if (hit.eta >= etaMin && hit.eta <= etaMax &&
            hit.phi >= phiMin && hit.phi <= phiMax) {
            if (hit.energy < minEnergy) { minEnergy = hit.energy; minHit = hit; found = true; }
        }
    }
    if (!found) minHit = HitData();
    return minHit;
}

double ComputeLateralWidthEtaPhi_Rectangular(const std::vector<HitData>& hits,
                                             double etaCenter, double phiCenter,
                                             int nCellsEta = 3, int nCellsPhi = 5)
{
    const double dEta = CellSizeEta(etaCenter);
    const double dPhi = CellSizePhi;

    const double halfEta = 0.5 * nCellsEta * dEta;
    const double halfPhi = 0.5 * nCellsPhi * dPhi;

    double sumE = 0.0, sumEta = 0.0, sumEta2 = 0.0;
    for (size_t i = 0; i < hits.size(); ++i) {
        const HitData& hit = hits[i];
        double dEtaHit = std::fabs(hit.eta - etaCenter);
        double dPhiHit = std::fabs(hit.phi - phiCenter);
        if (dPhiHit > M_PI) dPhiHit = 2 * M_PI - dPhiHit;
        if (dEtaHit <= halfEta && dPhiHit <= halfPhi) {
            sumE    += hit.energy;
            sumEta  += hit.energy * hit.eta;
            sumEta2 += hit.energy * hit.eta * hit.eta;
        }
    }
    if (sumE <= 0.0) return 0.0;
    double meanEta = sumEta / sumE;
    double variance = (sumEta2 / sumE) - (meanEta * meanEta);
    return (variance > 0) ? std::sqrt(variance) : 0.0;
}

double ComputeR_Eta(const std::vector<HitData>& hits, double etaCenter, double phiCenter)
{
    double e3x7 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 3, 7);
    double e7x7 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 7, 7);
    if (e7x7 <= 0) return 0.0;
    return e3x7 / e7x7;
}

double ComputeR_Phi(const std::vector<HitData>& hits, double etaCenter, double phiCenter)
{
    double e7x3 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 7, 3);
    double e7x7 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 7, 7);
    if (e7x7 <= 0) return 0.0;
    return e7x3 / e7x7;
}

double Compute_s1_divided_s9(const std::vector<HitData>& hits, double etaCenter,
                             double phiCenter, double firstLargestEnergy)
{
    double e3x3 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 3, 3);
    if (e3x3 <= 0) return 0.0;
    return firstLargestEnergy / e3x3;
}

double Compute_s9_minus_s1_over_s25_minus_s1(const std::vector<HitData>& hits,
                                             double etaCenter, double phiCenter,
                                             double firstLargestEnergy)
{
    double s9  = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 3, 3);
    double s25 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 5, 5);
    double num = s9  - firstLargestEnergy;
    double den = s25 - firstLargestEnergy;
    if (den <= 0) return 0.0;
    return num / den;
}

double Compute_m2_plus_s1_over_s4(const std::vector<HitData>& hits, double etaCenter,
                                  double phiCenter, double firstLargestEnergy,
                                  double secondLargestEnergy)
{
    double s4 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 2, 2);
    if (s4 <= 0) return 0.0;
    return (secondLargestEnergy + firstLargestEnergy) / s4;
}

double Compute_s6_over_s9(const std::vector<HitData>& hits, double etaCenter, double phiCenter)
{
    double s6 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 3, 2);
    double s9 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 3, 3);
    if (s6 <= 0) return 0.0;
    if (s9 <= 0) return 0.0;
    return s6 / s9;
}

double Compute_m2_plus_s1_over_s9(const std::vector<HitData>& hits, double etaCenter,
                                  double phiCenter, double firstLargestEnergy,
                                  double secondLargestEnergy)
{
    double s9 = ComputeEnergyInWindow(hits, etaCenter, phiCenter, 3, 3);
    if (s9 <= 0) return 0.0;
    return (secondLargestEnergy + firstLargestEnergy) / s9;
}

std::pair<double, double> ComputeClusterCenter(const std::vector<HitData>& hits)
{
    if (hits.empty()) return std::make_pair(0.0, 0.0);
    double sumE = 0.0, sumEta = 0.0, sumCosPhi = 0.0, sumSinPhi = 0.0;
    for (size_t i = 0; i < hits.size(); ++i) {
        double E = hits[i].energy;
        sumE      += E;
        sumEta    += hits[i].eta * E;
        sumCosPhi += std::cos(hits[i].phi) * E;
        sumSinPhi += std::sin(hits[i].phi) * E;
    }
    if (sumE <= 0.0) return std::make_pair(0.0, 0.0);
    return std::make_pair(sumEta / sumE, std::atan2(sumSinPhi, sumCosPhi));
}

HitData FindClosestHitToClusterCenter(const std::vector<HitData>& hits)
{
    if (hits.empty()) return HitData();
    std::pair<double, double> center = ComputeClusterCenter(hits);
    const double etaCenter = center.first;
    const double phiCenter = center.second;

    HitData closestHit;
    double minDist = std::numeric_limits<double>::max();
    for (size_t i = 0; i < hits.size(); ++i) {
        double dEta = hits[i].eta - etaCenter;
        double dPhi = hits[i].phi - phiCenter;
        if (dPhi >  M_PI) dPhi -= 2 * M_PI;
        if (dPhi < -M_PI) dPhi += 2 * M_PI;
        double dist = std::sqrt(dEta * dEta + dPhi * dPhi);
        if (dist < minDist) { minDist = dist; closestHit = hits[i]; }
    }
    return closestHit;
}

struct ShowerShapeMoments { double Sxx = 0.0; double Syy = 0.0; double Sxy = 0.0; };

double ComputeR2(const ShowerShapeMoments& m) { return m.Sxx + m.Syy; }

ShowerShapeMoments ComputeShowerShapeMoments(const std::vector<HitData>& hits,
                                             double etaCenter, double phiCenter)
{
    double sumE = 0.0, sumXX = 0.0, sumYY = 0.0, sumXY = 0.0;
    for (size_t i = 0; i < hits.size(); ++i) {
        const HitData& hit = hits[i];
        if (!IsHitInWindow(hit, etaCenter, phiCenter, 5, 5)) continue;
        double E = hit.energy;
        double dEta = hit.eta - etaCenter;
        double dPhi = hit.phi - phiCenter;
        if (dPhi >  M_PI) dPhi -= 2 * M_PI;
        else if (dPhi < -M_PI) dPhi += 2 * M_PI;
        sumE  += E;
        sumXX += E * dEta * dEta;
        sumYY += E * dPhi * dPhi;
        sumXY += E * dEta * dPhi;
    }
    if (sumE <= 0.0) return ShowerShapeMoments();
    ShowerShapeMoments m;
    m.Sxx = sumXX / sumE;
    m.Syy = sumYY / sumE;
    m.Sxy = sumXY / sumE;
    return m;
}

double ComputeTailsImportance(const std::vector<HitData>& hits,
                              double etaCenter, double phiCenter)
{
    double sumE = 0.0, sumR2 = 0.0, sumR4 = 0.0;
    for (size_t i = 0; i < hits.size(); ++i) {
        const HitData& hit = hits[i];
        if (!IsHitInWindow(hit, etaCenter, phiCenter, 5, 5)) continue;
        double E = hit.energy;
        double dEta = hit.eta - etaCenter;
        double dPhi = hit.phi - phiCenter;
        if (dPhi >  M_PI) dPhi -= 2 * M_PI;
        else if (dPhi < -M_PI) dPhi += 2 * M_PI;
        double r2 = dEta * dEta + dPhi * dPhi;
        sumE  += E;
        sumR2 += E * r2;
        sumR4 += E * r2 * r2;
    }
    if (sumE <= 0.0 || sumR4 <= 0.0) return 0.0;
    double r2_avg = sumR2 / sumE;
    double r4_avg = sumR4 / sumE;
    return 1.0 - (r2_avg * r2_avg) / r4_avg;
}

double ComputeShapeKappa(const ShowerShapeMoments& m)
{
    double traceS = m.Sxx + m.Syy;
    double detS   = m.Sxx * m.Syy - m.Sxy * m.Sxy;
    if (traceS <= 0.0) return 0.0;
    return 1.0 - 4.0 * detS / (traceS * traceS);
}

// ------------------------------------------------------------------ config/io

struct PreprocConfig {
    std::string rawFile;
    std::string outFile;
    std::string clustersTree = "clusters";
    std::string cellsTree    = "cells";
    std::string labelBranch  = "label";
    int    minCells    = 2;      // legacy: 1-cell clusters were dropped
    double minEnergy   = 0.0;    // 0 = no cut (pT filter already applied at labelling)
    double maxAbsEta   = -1.0;   // < 0 = no cut
    long   maxClusters = -1;     // smoke test
    // optional binary relabeling + weights + split (written into the same tree)
    std::string signal     = "";        // "1,2,3,4,5,7,8" or names; "" = no labeling
    std::string background = "other";   // "other" = all classes not in signal
    std::string weights    = "";        // "0:1.0, 1:1.2506, ..." per-class factor
    std::string split      = "holdout"; // holdout | kfold
    int         folds      = 5;
    double      trainFrac  = 0.7;
    int         seed       = 12345;
    std::string metaFile   = "";        // optional JSON with the settings
    bool   verbose     = true;
};

namespace {

const int kNC = 9;
const char* kStaticClassNames[kNC] = {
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

const int kNF = 18;
const char* kFeatureNames[kNF] = {
    "eratio", "lwidth", "Reta", "Rphi", "deltaE", "s1_divided_s9",
    "s9_minus_s1_over_s25_minus_s1", "m2_plus_s1_over_s4", "s6_over_s9",
    "m2_plus_s1_over_s9", "etaCog25", "phiCog25", "Sxx25", "Syy25", "Sxy25",
    "r2", "tailsImportance", "kappa"
};

bool HasBranch(TTree* t, const char* name)
{
    return t && t->GetBranch(name) != nullptr;
}

std::string LeafType(TTree* t, const char* name)
{
    TBranch* b = t ? t->GetBranch(name) : nullptr;
    if (!b) return "";
    TLeaf* l = b->GetLeaf(b->GetName());
    return l ? std::string(l->GetTypeName()) : std::string();
}

std::string BdtTrimLocal(const std::string& s)
{
    size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

std::string DirName(const std::string& path)
{
    size_t p = path.find_last_of('/');
    if (p == std::string::npos) return std::string(".");
    return path.substr(0, p);
}

bool BdtParseClasses(const std::string& sigSpec, const std::string& bkgSpec,
                     std::set<int>& sig, std::set<int>& bkg, std::string& err)
{
    sig.clear(); bkg.clear();
    std::vector<std::string> st;
    { std::stringstream ss(sigSpec); std::string t;
      while (std::getline(ss, t, ',')) st.push_back(BdtTrimLocal(t)); }
    for (size_t i = 0; i < st.size(); ++i) {
        if (st[i].empty()) continue;
        int code = -1;
        if (!st[i].empty() && (std::isdigit((unsigned char)st[i][0]) || st[i][0] == '-'))
            code = std::atoi(st[i].c_str());
        else {
            for (int c = 0; c < kNC; ++c) if (st[i] == kStaticClassNames[c]) { code = c; break; }
        }
        if (code < 0 || code >= kNC) { err = "unknown signal class token '" + st[i] + "'"; return false; }
        sig.insert(code);
    }
    if (sig.empty()) { err = "signal class list is empty"; return false; }

    std::vector<std::string> bt;
    { std::stringstream ss(bkgSpec); std::string t;
      while (std::getline(ss, t, ',')) bt.push_back(BdtTrimLocal(t)); }
    bool useOther = false;
    for (size_t i = 0; i < bt.size(); ++i) {
        if (bt[i].empty()) continue;
        if (bt[i] == "other" || bt[i] == "*" || bt[i] == "rest") { useOther = true; continue; }
        int code = -1;
        if (!bt[i].empty() && (std::isdigit((unsigned char)bt[i][0]) || bt[i][0] == '-'))
            code = std::atoi(bt[i].c_str());
        else {
            for (int c = 0; c < kNC; ++c) if (bt[i] == kStaticClassNames[c]) { code = c; break; }
        }
        if (code < 0 || code >= kNC) { err = "unknown background class token '" + bt[i] + "'"; return false; }
        bkg.insert(code);
    }
    if (useOther) for (int c = 0; c < kNC; ++c) if (!sig.count(c)) bkg.insert(c);
    if (bkg.empty()) { err = "background class list is empty"; return false; }
    for (std::set<int>::iterator it = sig.begin(); it != sig.end(); ++it)
        if (bkg.count(*it)) { err = "class " + std::to_string(*it) + " is in both signal and background"; return false; }
    if (sig.size() + bkg.size() != (size_t)kNC) {
        err = "signal + background must cover all " + std::to_string(kNC) + " classes";
        return false;
    }
    return true;
}

bool BdtParseWeightFactors(const std::string& spec, std::vector<double>& w, std::string& err)
{
    w.assign(kNC, 1.0);
    if (spec.empty()) return true;
    std::stringstream ss(spec);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        tok = BdtTrimLocal(tok);
        if (tok.empty()) continue;
        size_t p = tok.find(':');
        if (p == std::string::npos) { err = "weight token without ':' ('" + tok + "')"; return false; }
        std::string key = BdtTrimLocal(tok.substr(0, p));
        std::string val = BdtTrimLocal(tok.substr(p + 1));
        int code = -1;
        if (key == "*" || key == "other") return false;   // a single default is ambiguous here
        if (!key.empty() && (std::isdigit((unsigned char)key[0]) || key[0] == '-')) code = std::atoi(key.c_str());
        else { for (int c = 0; c < kNC; ++c) if (key == kStaticClassNames[c]) { code = c; break; } }
        if (code < 0 || code >= kNC) { err = "unknown class in weights: '" + key + "'"; return false; }
        const double f = std::atof(val.c_str());
        if (!std::isfinite(f) || f < 0.0) { err = "bad weight factor for class " + key; return false; }
        w[code] = f;
    }
    return true;
}

}  // namespace

// --------------------------------------------------------------------- main

int BDTPreprocess(const PreprocConfig& cfg)
{
    if (cfg.rawFile.empty() || cfg.outFile.empty()) {
        std::fprintf(stderr, "BDTPreprocess: rawFile and outFile are required\n");
        return 1;
    }
    TFile* fin = TFile::Open(cfg.rawFile.c_str(), "READ");
    if (!fin || fin->IsZombie()) {
        std::fprintf(stderr, "BDTPreprocess: cannot open %s\n", cfg.rawFile.c_str());
        return 1;
    }

    TTree* tcl = (TTree*)fin->Get(cfg.clustersTree.c_str());
    TTree* tce = (TTree*)fin->Get(cfg.cellsTree.c_str());
    if (!tcl || !tce) {
        std::fprintf(stderr, "BDTPreprocess: trees '%s'/'%s' not found in %s\n",
                     cfg.clustersTree.c_str(), cfg.cellsTree.c_str(), cfg.rawFile.c_str());
        return 1;
    }

    // ---- required branches -------------------------------------------------
    const char* keys[4] = {"file_id", "run_id", "event_id", "cluster_id"};
    for (int i = 0; i < 4; ++i) {
        if (!HasBranch(tcl, keys[i]) || !HasBranch(tce, keys[i])) {
            std::fprintf(stderr,
                "BDTPreprocess: missing mandatory key branch '%s' "
                "(file_id is mandatory: without it the cluster key is ambiguous)\n", keys[i]);
            return 1;
        }
    }
    if (!HasBranch(tcl, "energy") || !HasBranch(tcl, "n_cells") ||
        !HasBranch(tcl, cfg.labelBranch.c_str())) {
        std::fprintf(stderr, "BDTPreprocess: clusters must have 'energy', 'n_cells' and '%s'\n",
                     cfg.labelBranch.c_str());
        return 1;
    }
    {
        const std::string lt = LeafType(tcl, cfg.labelBranch.c_str());
        if (lt.find("Int") == std::string::npos && lt.find("Short") == std::string::npos) {
            std::fprintf(stderr, "BDTPreprocess: label branch '%s' has type '%s' (integer expected)\n",
                         cfg.labelBranch.c_str(), lt.c_str());
            return 1;
        }
    }
    const char* cellVars[6] = {"energy", "eta", "phi", "x", "y", "z"};
    for (int i = 0; i < 6; ++i) {
        if (!HasBranch(tce, cellVars[i])) {
            std::fprintf(stderr, "BDTPreprocess: cells tree must have '%s'\n", cellVars[i]);
            return 1;
        }
    }

    // ---- class names from the file (pointer-to-pointer idiom) --------------
    std::string* fname = nullptr;
    bool haveNameBranch = HasBranch(tcl, "label_name");
    if (haveNameBranch) tcl->SetBranchAddress("label_name", &fname);

    // ---- metadata from input (optional) ------------------------------------
    std::vector<std::pair<std::string, std::string> > inMeta;
    TTree* tmeta = (TTree*)fin->Get("metadata");
    if (tmeta) {
        std::string *k = nullptr, *v = nullptr;
        tmeta->SetBranchAddress("key", &k);
        tmeta->SetBranchAddress("value", &v);
        for (Long64_t i = 0; i < tmeta->GetEntries(); ++i) {
            tmeta->GetEntry(i);
            if (k && v) inMeta.push_back(std::make_pair(*k, *v));
        }
        tmeta->ResetBranchAddresses();
    }
    std::string rulesVersion;
    for (size_t i = 0; i < inMeta.size(); ++i) {
        if (inMeta[i].first == "param.label_rules_version") rulesVersion = inMeta[i].second;
    }

    // ---- output ------------------------------------------------------------
    gSystem->mkdir(DirName(cfg.outFile).c_str(), kTRUE);
    TFile* fout = new TFile(cfg.outFile.c_str(), "RECREATE");
    if (!fout || fout->IsZombie()) {
        std::fprintf(stderr, "BDTPreprocess: cannot create %s\n", cfg.outFile.c_str());
        return 1;
    }

    TTree* tf = new TTree("features", "ECAL cluster BDT features (legacy geometry)");

    Int_t   b_fileId = -1, b_runId = -1, b_eventId = -1, b_clusterId = -1;
    Int_t   b_label = -1;
    Int_t   b_nCells = 0, b_nParts = 0, b_part = 0;
    Float_t b_clusterEnergy = 0, b_clustersEnergy = 0, b_clusterPt = 0;
    Float_t b_eta = 0, b_phi = 0, b_noise = 0;
    Float_t b_cx = 0, b_cy = 0, b_cz = 0;
    Float_t b_cEta = 0, b_cPhi = 0, b_cZ = 0;
    Float_t b_w = 1.0f;
    Float_t b_f[kNF];
    for (int i = 0; i < kNF; ++i) b_f[i] = 0.0f;

    tf->Branch("file_id",    &b_fileId,    "file_id/I");
    tf->Branch("run_id",     &b_runId,     "run_id/I");
    tf->Branch("event_id",   &b_eventId,   "event_id/I");
    tf->Branch("cluster_id", &b_clusterId, "cluster_id/I");
    tf->Branch("label",      &b_label,     "label/I");
    tf->Branch("n_cells",    &b_nCells,    "n_cells/I");
    tf->Branch("part",       &b_part,      "part/I");
    tf->Branch("n_parts",    &b_nParts,    "n_parts/I");
    tf->Branch("clusterEnergy",  &b_clusterEnergy,  "clusterEnergy/F");
    tf->Branch("clustersEnergy", &b_clustersEnergy, "clustersEnergy/F");
    tf->Branch("clusterPt",      &b_clusterPt,      "clusterPt/F");
    tf->Branch("eta",            &b_eta,            "eta/F");
    tf->Branch("phi",            &b_phi,            "phi/F");
    tf->Branch("noise_edep",     &b_noise,          "noise_edep/F");
    tf->Branch("centralHit_x",   &b_cx,             "centralHit_x/F");
    tf->Branch("centralHit_y",   &b_cy,             "centralHit_y/F");
    tf->Branch("centralHit_z",   &b_cz,             "centralHit_z/F");
    tf->Branch("centralEta",     &b_cEta,           "centralEta/F");
    tf->Branch("centralPhi",     &b_cPhi,           "centralPhi/F");
    tf->Branch("centralZ",       &b_cZ,             "centralZ/F");
    for (int i = 0; i < kNF; ++i) {
        tf->Branch(kFeatureNames[i], &b_f[i], Form("%s/F", kFeatureNames[i]));
    }
    tf->Branch("w", &b_w, "w/F");

    const bool labeling = !cfg.signal.empty();
    Int_t   b_bdtLabel  = 0;
    Int_t   b_foldId    = -1;
    Float_t b_bdtWeight = 1.0f;
    if (labeling) {
        tf->Branch("bdtLabel",  &b_bdtLabel,  "bdtLabel/I");
        tf->Branch("bdtWeight", &b_bdtWeight, "bdtWeight/F");
        tf->Branch("foldId",    &b_foldId,    "foldId/I");
    }

    // ---- input branch addresses -------------------------------------------
    Int_t   c_fileId = -1, c_runId = -1, c_eventId = -1, c_clusterId = -1;
    Double_t c_energy = 0.0, c_eta = 0.0, c_phi = 0.0, c_noise = 0.0;
    Int_t    c_nCells = 0;

    tcl->SetBranchAddress("file_id",    &c_fileId);
    tcl->SetBranchAddress("run_id",     &c_runId);
    tcl->SetBranchAddress("event_id",   &c_eventId);
    tcl->SetBranchAddress("cluster_id", &c_clusterId);
    tcl->SetBranchAddress("energy",     &c_energy);
    tcl->SetBranchAddress("n_cells",    &c_nCells);
    tcl->SetBranchAddress(cfg.labelBranch.c_str(), &b_label);
    if (HasBranch(tcl, "noise_edep")) tcl->SetBranchAddress("noise_edep", &c_noise);
    if (HasBranch(tcl, "eta"))        tcl->SetBranchAddress("eta", &c_eta);
    if (HasBranch(tcl, "phi"))        tcl->SetBranchAddress("phi", &c_phi);

    Int_t    e_fileId = -1, e_runId = -1, e_eventId = -1, e_clusterId = -1, e_part = 0;
    Double_t e_energy = 0.0, e_eta = 0.0, e_phi = 0.0, e_x = 0.0, e_y = 0.0, e_z = 0.0;
    tce->SetBranchAddress("file_id",    &e_fileId);
    tce->SetBranchAddress("run_id",     &e_runId);
    tce->SetBranchAddress("event_id",   &e_eventId);
    tce->SetBranchAddress("cluster_id", &e_clusterId);
    tce->SetBranchAddress("energy",     &e_energy);
    tce->SetBranchAddress("eta",        &e_eta);
    tce->SetBranchAddress("phi",        &e_phi);
    tce->SetBranchAddress("x",          &e_x);
    tce->SetBranchAddress("y",          &e_y);
    tce->SetBranchAddress("z",          &e_z);
    const bool havePart = HasBranch(tce, "part");
    if (havePart) tce->SetBranchAddress("part", &e_part);

    // ---- optional relabeling: classes, weights, folds ----------------------
    std::set<int> sigSet, bkgSet;
    std::vector<double> wfactor(kNC, 1.0);
    std::vector<int> foldOf;
    if (labeling) {
        std::string lerr;
        if (!BdtParseClasses(cfg.signal, cfg.background, sigSet, bkgSet, lerr)) {
            std::fprintf(stderr, "BDTPreprocess: %s\n", lerr.c_str());
            return 1;
        }
        if (!BdtParseWeightFactors(cfg.weights, wfactor, lerr)) {
            std::fprintf(stderr, "BDTPreprocess: %s\n", lerr.c_str());
            return 1;
        }
        // pre-pass over clusters: exactly the entries that survive the cuts
        const Long64_t nCl = tcl->GetEntries();
        std::vector<std::vector<Long64_t> > perClass(kNC);
        for (Long64_t i = 0; i < nCl; ++i) {
            tcl->GetEntry(i);
            if (c_nCells <= 0 || c_nCells < cfg.minCells) continue;
            if (cfg.minEnergy > 0.0 && c_energy < cfg.minEnergy) continue;
            if (cfg.maxAbsEta > 0.0 && std::fabs(c_eta) > cfg.maxAbsEta) continue;
            if (b_label < 0 || b_label >= kNC) continue;
            perClass[b_label].push_back(i);
        }
        foldOf.assign((size_t)nCl, -1);
        const int nFolds = (cfg.split == "kfold") ? std::max(2, cfg.folds) : 2;
        for (int c = 0; c < kNC; ++c) {
            std::vector<Long64_t>& idx = perClass[c];
            if (idx.empty()) continue;
            std::mt19937 rng((unsigned)(cfg.seed + 7919 * c));
            std::shuffle(idx.begin(), idx.end(), rng);
            if (cfg.split == "kfold") {
                for (size_t p = 0; p < idx.size(); ++p) foldOf[idx[p]] = (int)(p % (size_t)nFolds);
            } else {
                const size_t nTest =
                    (size_t)std::llround((1.0 - cfg.trainFrac) * (double)idx.size());
                for (size_t p = 0; p < idx.size(); ++p) foldOf[idx[p]] = (p < nTest) ? 0 : 1;
            }
        }
        if (cfg.verbose) {
            std::printf("labeling   : signal={");
            for (std::set<int>::iterator it = sigSet.begin(); it != sigSet.end(); ++it)
                std::printf("%s%d", (it == sigSet.begin() ? "" : ","), *it);
            std::printf("} background={");
            bool firstB = true;
            for (std::set<int>::iterator it = bkgSet.begin(); it != bkgSet.end(); ++it) {
                std::printf("%s%d", firstB ? "" : ",", *it);
                firstB = false;
            }
            std::printf("} split=%s\n", cfg.split.c_str());
        }
    }

    // ---- counters ----------------------------------------------------------
    const Long64_t nClustersIn = tcl->GetEntries();
    const Long64_t nCellsIn    = tce->GetEntries();
    Long64_t nWritten = 0, nSkippedMinCells = 0, nSkippedEnergy = 0;
    Long64_t nSkippedEta = 0, nSkippedNoCells = 0;
    Long64_t nEnergyBad = 0, nKeyBad = 0, nCellsBad = 0, nNonFinite = 0;
    Long64_t nLabelSig = 0, nLabelBkg = 0;
    double   wSumSig = 0.0, wSumBkg = 0.0;
    Long64_t nCls[kNC]; double eSum[kNC], eMin[kNC], eMax[kNC], ncSum[kNC];
    for (int i = 0; i < kNC; ++i) {
        nCls[i] = 0; eSum[i] = 0.0; eMin[i] = 1e30; eMax[i] = -1e30; ncSum[i] = 0.0;
    }

    double fMin[kNF], fMax[kNF], fSum[kNF];
    Long64_t fNonFinite[kNF];
    for (int i = 0; i < kNF; ++i) {
        fMin[i] = 1e30; fMax[i] = -1e30; fSum[i] = 0.0; fNonFinite[i] = 0;
    }

    std::string clsName[kNC];
    bool nameSeen[kNC];
    for (int i = 0; i < kNC; ++i) nameSeen[i] = false;

    Long64_t cellCursor = 0;
    const Long64_t nLimit =
        (cfg.maxClusters > 0 && cfg.maxClusters < nClustersIn) ? cfg.maxClusters : nClustersIn;

    for (Long64_t icl = 0; icl < nLimit; ++icl) {
        tcl->GetEntry(icl);

        const Int_t n = c_nCells;
        if (n <= 0) { nSkippedNoCells++; continue; }
        if (cellCursor + n > nCellsIn) {
            std::fprintf(stderr,
                "BDTPreprocess: cells exhausted at cluster %lld (need %d more, have %lld)\n",
                (long long)icl, n, (long long)(nCellsIn - cellCursor));
            nCellsBad++;
            break;
        }

        std::vector<HitData> hits;
        std::vector<int> hitParts;
        hits.reserve(n);
        hitParts.reserve(n);
        bool keyMismatch = false;

        for (Int_t j = 0; j < n; ++j) {
            tce->GetEntry(cellCursor);
            if (e_fileId != c_fileId || e_runId != c_runId ||
                e_eventId != c_eventId || e_clusterId != c_clusterId) {
                keyMismatch = true;
                break;
            }
            HitData h;
            h.energy = e_energy;
            h.eta    = e_eta;
            h.phi    = e_phi;
            h.x      = e_x;
            h.y      = e_y;
            h.z      = e_z;
            const double rr = e_x * e_x + e_y * e_y + e_z * e_z;
            h.theta = (rr > 0) ? std::acos(e_z / std::sqrt(rr)) : 0.0;
            hits.push_back(h);
            hitParts.push_back(havePart ? e_part : 0);
            cellCursor++;
        }
        if (keyMismatch) {
            nKeyBad++;
            std::fprintf(stderr,
                "BDTPreprocess: key mismatch at cluster %lld (file/run/event/cluster "
                "%d/%d/%d/%d vs cell %d/%d/%d/%d)\n",
                (long long)icl, c_fileId, c_runId, c_eventId, c_clusterId,
                e_fileId, e_runId, e_eventId, e_clusterId);
            break;
        }

        double sumE = 0.0;
        for (size_t ih = 0; ih < hits.size(); ++ih) sumE += hits[ih].energy;
        if (std::fabs(sumE - c_energy) > 1e-4 * std::max(1.0, std::fabs(c_energy))) nEnergyBad++;

        if (cfg.minEnergy > 0.0 && sumE < cfg.minEnergy) { nSkippedEnergy++; continue; }
        if ((int)hits.size() < cfg.minCells) { nSkippedMinCells++; continue; }

        // ---- legacy features ------------------------------------------------
        std::vector<HitData> top2 = FindTwoMaxima2D(hits, 0.05);
        std::pair<double, double> center = ComputeClusterCenter(hits);
        const double etaC = center.first;
        const double phiC = center.second;

        if (cfg.maxAbsEta > 0.0 && std::fabs(c_eta) > cfg.maxAbsEta) { nSkippedEta++; continue; }

        const double e1 = top2.size() > 0 ? top2[0].energy : 0.0;
        const double e2 = top2.size() > 1 ? top2[1].energy : 0.0;
        const double lwidth = ComputeLateralWidthEtaPhi_Rectangular(hits, etaC, phiC);

        b_f[0] = (Float_t)((e1 + e2 > 0) ? (e1 - e2) / (e1 + e2) : 0.0);
        b_f[1] = (Float_t)lwidth;
        b_f[2] = (Float_t)ComputeR_Eta(hits, etaC, phiC);
        b_f[3] = (Float_t)ComputeR_Phi(hits, etaC, phiC);

        double deltaE = 0.0;
        if (top2.size() > 1) {
            HitData minBetweenMax = FindMinEnergyHitBetweenMaxima(hits, top2[0], top2[1]);
            deltaE = top2[1].energy - minBetweenMax.energy;
        }
        b_f[4] = (Float_t)deltaE;
        b_f[5] = (Float_t)Compute_s1_divided_s9(hits, etaC, phiC, e1);
        b_f[6] = (Float_t)Compute_s9_minus_s1_over_s25_minus_s1(hits, etaC, phiC, e1);
        b_f[7] = (Float_t)Compute_m2_plus_s1_over_s4(hits, etaC, phiC, e1, e2);
        b_f[8] = (Float_t)Compute_s6_over_s9(hits, etaC, phiC);
        b_f[9] = (Float_t)Compute_m2_plus_s1_over_s9(hits, etaC, phiC, e1, e2);

        std::pair<double, double> maxE = FindMaxEnergyHitEtaPhi(hits);
        b_f[10] = (Float_t)(etaC - maxE.first);
        b_f[11] = (Float_t)(phiC - maxE.second);

        ShowerShapeMoments m25 = ComputeShowerShapeMoments(hits, etaC, phiC);
        b_f[12] = (Float_t)m25.Sxx;
        b_f[13] = (Float_t)m25.Syy;
        b_f[14] = (Float_t)m25.Sxy;
        b_f[15] = (Float_t)ComputeR2(m25);
        b_f[16] = (Float_t)ComputeTailsImportance(hits, etaC, phiC);
        b_f[17] = (Float_t)ComputeShapeKappa(m25);

        bool finite = true;
        for (int i = 0; i < kNF; ++i) {
            if (!std::isfinite((double)b_f[i])) { finite = false; fNonFinite[i]++; }
        }
        if (!finite) { nNonFinite++; continue; }

        // ---- bookkeeping ----------------------------------------------------
        HitData central = FindClosestHitToClusterCenter(hits);
        const double rperp = std::sqrt(central.x * central.x + central.y * central.y);
        const double r3d   = std::sqrt(rperp * rperp + central.z * central.z);

        b_fileId  = c_fileId;  b_runId  = c_runId;
        b_eventId = c_eventId; b_clusterId = c_clusterId;
        b_nCells  = (Int_t)hits.size();
        b_clusterEnergy  = (Float_t)sumE;
        b_clustersEnergy = (Float_t)c_energy;
        b_clusterPt = (Float_t)(sumE * (r3d > 0 ? rperp / r3d : 0.0));
        b_eta   = (Float_t)c_eta;
        b_phi   = (Float_t)c_phi;
        b_noise = (Float_t)c_noise;
        b_cx = (Float_t)central.x; b_cy = (Float_t)central.y; b_cz = (Float_t)central.z;
        b_cEta = (rperp > 0) ? (Float_t)std::log((r3d + central.z) / rperp) : 0.0f;
        b_cPhi = (Float_t)std::atan2(central.y, central.x);
        b_cZ   = (Float_t)central.z;
        b_w    = 1.0f;

        if (labeling) {
            const int lblc = b_label;
            const bool isSig = sigSet.count(lblc) > 0;
            b_bdtLabel  = isSig ? 1 : 0;
            b_bdtWeight = (Float_t)wfactor[lblc];
            b_foldId    = (icl < (Long64_t)foldOf.size() && foldOf[icl] >= 0) ? foldOf[icl] : 0;
            if (isSig) { nLabelSig++; wSumSig += b_bdtWeight; }
            else       { nLabelBkg++; wSumBkg += b_bdtWeight; }
        }

        int partOfMax = 0, nParts = 0;
        {
            double best = -1.0;
            size_t imax = 0;
            for (size_t ih = 0; ih < hits.size(); ++ih) {
                if (hits[ih].energy > best) { best = (int)hits[ih].energy; imax = ih; }
            }
            partOfMax = hitParts[imax];
            bool seen0 = false, seen1 = false;
            for (size_t ih = 0; ih < hitParts.size(); ++ih) {
                if (hitParts[ih] == 0) seen0 = true; else seen1 = true;
            }
            nParts = (seen0 ? 1 : 0) + (seen1 ? 1 : 0);
        }
        b_part  = partOfMax;
        b_nParts = nParts;

        const int lbl = b_label;
        if (lbl >= 0 && lbl < kNC) {
            nCls[lbl]++;
            eSum[lbl] += sumE;
            if (sumE < eMin[lbl]) eMin[lbl] = sumE;
            if (sumE > eMax[lbl]) eMax[lbl] = sumE;
            ncSum[lbl] += (double)hits.size();
            if (haveNameBranch && fname && !nameSeen[lbl]) {
                clsName[lbl] = *fname;
                nameSeen[lbl] = true;
            }
        } else {
            std::fprintf(stderr, "BDTPreprocess: label %d outside [0,%d) - aborting\n", lbl, kNC);
            nKeyBad++;
            break;
        }

        for (int i = 0; i < kNF; ++i) {
            const double v = (double)b_f[i];
            if (v < fMin[i]) fMin[i] = v;
            if (v > fMax[i]) fMax[i] = v;
            fSum[i] += v;
        }

        tf->Fill();
        nWritten++;
    }

    // ---- label names must match the static table ---------------------------
    int rc = 0;
    for (int c = 0; c < kNC; ++c) {
        if (!nameSeen[c]) continue;
        if (clsName[c] != kStaticClassNames[c]) {
            std::fprintf(stderr,
                "BDTPreprocess: label %d is '%s' in the file but '%s' in this macro - "
                "the labelling rules version differs; refusing to write a usable file "
                "(update kStaticClassNames or use a compatible dataset)\n",
                c, clsName[c].c_str(), kStaticClassNames[c]);
            rc = 3;
        }
    }

    // ---- QA printout -------------------------------------------------------
    if (cfg.verbose) {
        std::printf("\n=== BDTPreprocess ===\n");
        std::printf("input     : %s\n", cfg.rawFile.c_str());
        std::printf("output    : %s\n", cfg.outFile.c_str());
        std::printf("clusters  : in=%lld written=%lld\n",
                    (long long)nClustersIn, (long long)nWritten);
        std::printf("cells     : in=%lld consumed=%lld\n",
                    (long long)nCellsIn, (long long)cellCursor);
        std::printf("skipped   : minCells=%lld  minEnergy=%lld  maxAbsEta=%lld  noCells=%lld  nonFinite=%lld\n",
                    (long long)nSkippedMinCells, (long long)nSkippedEnergy,
                    (long long)nSkippedEta, (long long)nSkippedNoCells, (long long)nNonFinite);
        std::printf("integrity : energy_mismatch=%lld  key_mismatch=%lld  cell_count_mismatch=%lld\n",
                    (long long)nEnergyBad, (long long)nKeyBad, (long long)nCellsBad);
        std::printf("label rules version : %s\n", rulesVersion.empty() ? "<none>" : rulesVersion.c_str());

        std::printf("\n%-6s %-42s %8s %10s %10s %10s %8s\n",
                    "label", "class", "n", "meanE", "minE", "maxE", "meanNc");
        for (int c = 0; c < kNC; ++c) {
            const char* nm = nameSeen[c] ? clsName[c].c_str() : kStaticClassNames[c];
            const double meanE = nCls[c] ? eSum[c] / (double)nCls[c] : 0.0;
            std::printf("%-6d %-42s %8lld %10.3f %10.3f %10.3f %8.1f\n", c, nm,
                        (long long)nCls[c], meanE,
                        nCls[c] ? eMin[c] : 0.0, nCls[c] ? eMax[c] : 0.0,
                        nCls[c] ? ncSum[c] / (double)nCls[c] : 0.0);
        }

        std::printf("\n%-32s %12s %12s %12s %8s\n", "feature", "min", "max", "mean", "nonfin");
        for (int i = 0; i < kNF; ++i) {
            const double mean = nWritten ? fSum[i] / (double)nWritten : 0.0;
            std::printf("%-32s %12.5g %12.5g %12.5g %8lld\n", kFeatureNames[i],
                        fMin[i], fMax[i], mean, (long long)fNonFinite[i]);
        }
    }

    // ---- class_summary -----------------------------------------------------
    TTree* tsum = new TTree("class_summary", "clusters per class");
    Int_t s_label = 0; std::string s_name; Long64_t s_n = 0;
    Double_t s_meanE = 0, s_minE = 0, s_maxE = 0, s_meanNc = 0;
    tsum->Branch("label",  &s_label, "label/I");
    tsum->Branch("name",   &s_name);
    tsum->Branch("n",      &s_n, "n/L");
    tsum->Branch("meanE",  &s_meanE, "meanE/D");
    tsum->Branch("minE",   &s_minE, "minE/D");
    tsum->Branch("maxE",   &s_maxE, "maxE/D");
    tsum->Branch("meanNc", &s_meanNc, "meanNc/D");
    for (int c = 0; c < kNC; ++c) {
        s_label  = c;
        s_name   = nameSeen[c] ? clsName[c] : std::string(kStaticClassNames[c]);
        s_n      = nCls[c];
        s_meanE  = nCls[c] ? eSum[c] / (double)nCls[c] : 0.0;
        s_minE   = nCls[c] ? eMin[c] : 0.0;
        s_maxE   = nCls[c] ? eMax[c] : 0.0;
        s_meanNc = nCls[c] ? ncSum[c] / (double)nCls[c] : 0.0;
        tsum->Fill();
    }

    // ---- metadata ----------------------------------------------------------
    TTree* tmo = new TTree("metadata", "provenance");
    std::string m_stage, m_key, m_val;
    tmo->Branch("stage", &m_stage);
    tmo->Branch("key",   &m_key);
    tmo->Branch("value", &m_val);
    for (size_t i = 0; i < inMeta.size(); ++i) {
        m_stage = "input"; m_key = inMeta[i].first; m_val = inMeta[i].second;
        tmo->Fill();
    }
    m_stage = "preproc";
    m_key = "macro";        m_val = "BDTPreprocess.C";                 tmo->Fill();
    m_key = "geometry";     m_val = "legacy";                         tmo->Fill();
    m_key = "minCells";     m_val = std::to_string(cfg.minCells);      tmo->Fill();
    m_key = "minEnergy";    m_val = std::to_string(cfg.minEnergy);     tmo->Fill();
    m_key = "maxAbsEta";    m_val = std::to_string(cfg.maxAbsEta);     tmo->Fill();
    m_key = "input";        m_val = cfg.rawFile;                       tmo->Fill();
    m_key = "root_version"; m_val = gROOT->GetVersion();               tmo->Fill();
    {
        time_t now = time(NULL);
        char buf[64];
        std::strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", localtime(&now));
        m_key = "created"; m_val = buf;                                tmo->Fill();
    }
    if (!rulesVersion.empty()) {
        m_key = "label_rules_version"; m_val = rulesVersion;           tmo->Fill();
    }
    m_key = "clusters_in";   m_val = std::to_string((long long)nClustersIn);  tmo->Fill();
    m_key = "clusters_out";  m_val = std::to_string((long long)nWritten);     tmo->Fill();
    m_key = "cells_in";      m_val = std::to_string((long long)nCellsIn);     tmo->Fill();
    m_key = "cells_consumed";m_val = std::to_string((long long)cellCursor);   tmo->Fill();
    m_key = "energy_mismatch"; m_val = std::to_string((long long)nEnergyBad); tmo->Fill();
    m_key = "nonfinite_dropped"; m_val = std::to_string((long long)nNonFinite); tmo->Fill();
    for (int c = 0; c < kNC; ++c) {
        m_stage = "label";
        m_key = "label." + std::to_string(c) + ".name";
        m_val = nameSeen[c] ? clsName[c] : std::string(kStaticClassNames[c]);
        tmo->Fill();
    }

    if (labeling) {
        m_stage = "label";
        m_key = "signal";     m_val = cfg.signal;     tmo->Fill();
        m_key = "background"; m_val = cfg.background; tmo->Fill();
        m_key = "weights";    m_val = cfg.weights;    tmo->Fill();
        m_key = "split";      m_val = cfg.split;      tmo->Fill();
        m_key = "folds";      m_val = std::to_string(cfg.folds);     tmo->Fill();
        m_key = "train_frac"; m_val = std::to_string(cfg.trainFrac); tmo->Fill();
        m_key = "seed";       m_val = std::to_string(cfg.seed);      tmo->Fill();
        m_key = "n_signal";   m_val = std::to_string((long long)nLabelSig); tmo->Fill();
        m_key = "n_background"; m_val = std::to_string((long long)nLabelBkg); tmo->Fill();
        m_key = "sum_weight_signal";     m_val = std::to_string(wSumSig); tmo->Fill();
        m_key = "sum_weight_background"; m_val = std::to_string(wSumBkg); tmo->Fill();
        for (int c = 0; c < kNC; ++c) {
            m_key = "label." + std::to_string(c) + ".weight";
            m_val = std::to_string(wfactor[c]);
            tmo->Fill();
        }
    }

    // ---- write & close -----------------------------------------------------
    fout->cd();
    tf->Write("", TObject::kOverwrite);
    tsum->Write("", TObject::kOverwrite);
    tmo->Write("", TObject::kOverwrite);
    fout->Close();
    fin->Close();
    delete fout;
    delete fin;

    // ---- optional standalone metadata (JSON) -------------------------------
    if (labeling && !cfg.metaFile.empty()) {
        gSystem->mkdir(DirName(cfg.metaFile).c_str(), kTRUE);
        std::ostringstream js;
        js << "{\n";
        js << "  \"input\": \"" << cfg.rawFile << "\",\n";
        js << "  \"output\": \"" << cfg.outFile << "\",\n";
        js << "  \"tree\": \"features\",\n";
        js << "  \"rows\": " << (long long)nWritten << ",\n";
        js << "  \"settings\": {\"geometry\": \"legacy\", \"minCells\": " << cfg.minCells
           << ", \"minEnergy\": " << cfg.minEnergy << ", \"maxAbsEta\": " << cfg.maxAbsEta
           << ", \"clustersIn\": " << (long long)nClustersIn
           << ", \"cellsIn\": " << (long long)nCellsIn
           << ", \"nonFiniteDropped\": " << (long long)nNonFinite
           << ", \"energyMismatch\": " << (long long)nEnergyBad << "},\n";
        js << "  \"labelRulesVersion\": \"" << rulesVersion << "\",\n";
        js << "  \"labeling\": {\"signal\": \"" << cfg.signal
           << "\", \"background\": \"" << cfg.background
           << "\", \"split\": \"" << cfg.split
           << "\", \"folds\": " << cfg.folds
           << ", \"trainFrac\": " << cfg.trainFrac
           << ", \"seed\": " << cfg.seed << "},\n";
        js << "  \"nSignal\": " << (long long)nLabelSig
           << ", \"nBackground\": " << (long long)nLabelBkg
           << ", \"sumWeightSignal\": " << wSumSig
           << ", \"sumWeightBackground\": " << wSumBkg << ",\n";
        js << "  \"classes\": [\n";
        for (int c = 0; c < kNC; ++c) {
            const char* nm = nameSeen[c] ? clsName[c].c_str() : kStaticClassNames[c];
            js << "    {\"label\": " << c << ", \"name\": \"" << nm << "\", \"n\": "
               << (long long)nCls[c] << ", \"share\": "
               << (nWritten ? (double)nCls[c] / (double)nWritten : 0.0)
               << ", \"signal\": " << (sigSet.count(c) ? 1 : 0)
               << ", \"weight\": " << wfactor[c]
               << ", \"sumWeight\": " << (double)nCls[c] * wfactor[c] << "}"
               << (c + 1 < kNC ? "," : "") << "\n";
        }
        js << "  ]\n}\n";
        std::ofstream mf(cfg.metaFile.c_str());
        if (mf) mf << js.str();
        else std::fprintf(stderr, "BDTPreprocess: cannot write meta file %s\n", cfg.metaFile.c_str());
    }

    if (nKeyBad) return 4;
    if (nCellsBad && (double)nCellsBad > 0.01 * (double)nClustersIn) return 5;
    return rc;
}

int BDTPreprocess(const char* rawFile, const char* outFile,
                  long maxClusters = -1, int minCells = 2)
{
    PreprocConfig cfg;
    cfg.rawFile = rawFile;
    cfg.outFile = outFile;
    cfg.maxClusters = maxClusters;
    cfg.minCells = minCells;
    return BDTPreprocess(cfg);
}

// preprocessing + binary relabeling + per-class weights + fold ids
int BDTPreprocess(const char* rawFile, const char* outFile,
                  const char* signal, const char* background,
                  const char* weights, const char* metaFile)
{
    PreprocConfig cfg;
    cfg.rawFile    = rawFile;
    cfg.outFile    = outFile;
    cfg.signal     = signal ? signal : "";
    cfg.background = background ? background : "other";
    cfg.weights    = weights ? weights : "";
    cfg.metaFile   = metaFile ? metaFile : "";
    return BDTPreprocess(cfg);
}

int BDTPreprocessLabeled(const char* rawFile, const char* outFile,
                         const char* signal, const char* background,
                         const char* weights, const char* metaFile,
                         const char* split = "holdout", int folds = 5,
                         double trainFrac = 0.7, int seed = 12345)
{
    PreprocConfig cfg;
    cfg.rawFile   = rawFile;
    cfg.outFile   = outFile;
    cfg.signal    = signal ? signal : "";
    cfg.background = background ? background : "other";
    cfg.weights   = weights ? weights : "";
    cfg.metaFile  = metaFile ? metaFile : "";
    cfg.split     = split ? split : "holdout";
    cfg.folds     = folds;
    cfg.trainFrac = trainFrac;
    cfg.seed      = seed;
    return BDTPreprocess(cfg);
}
