//______________________________________________________________________________
// ClusterTreeStatistics.C
//
// Dataset-wide statistics of the MC particle trees ("reaction trees") that
// produced the ECAL clusters of a MarkedDataset.root written by
// LabelFilterRawDataset.C.
//
// Input (MarkedDataset.root):
//   clusters : run_id, event_id, cluster_id, energy, eta, phi, n_cells,
//              noise_edep, pdg_s0/s1/s2, label, label_name
//   mcparts  : run_id, event_id, cluster_id, first_state, last_state, pdg,
//              generation, edep, mcuniqueid, motherid
//
// The mcparts rows of one cluster form a forest: motherid is the global MC id
// of another row of the same cluster (-1 or unresolved => the row is a root).
// Every cluster is reduced to a canonical, isomorphism-invariant tree key, so
// the same physics topology gets the same key regardless of mc ids or row
// order.  Three keys are kept:
//
//   PDG-only      : 111(22,22)                (roots of a forest joined by '+')
//   state-aware   : 111[states=1,0](22[states=2,3],22[states=2,3])
//   deposit-aware : 111*(22*,22*)             (* = last_state==3 && edep!=0)
//
// Unlike the debug block of LabelFilterRawDataset.C (which builds such tables
// for the 'other' class only), this macro reports ALL clusters and ALL labels,
// and writes the complete tables to CSV / ROOT instead of stdout only.
//
// Report blocks:
//   Dataset            - clusters, events, mcparts rows, empty trees
//   Integrity          - duplicate/unmatched/self mothers, cycles, orphans
//   Tree shape         - nodes / roots / energy nodes / depth (min, mean, max)
//   Rows by PDG        - rows, clusters, summed edep per PDG
//   Root species       - what starts the trees
//   state x generation - row cross-tab
//   Tree types         - three complete type tables (PDG / state / deposit)
//   Types per label    - top topologies inside every label class
//   Sample clusters    - optional indented tree dumps (cts_dumpLimit)
//
// Outputs in outDir (created if missing):
//   tree_statistics.root  : 'cluster_types' (per cluster), 'tree_types'
//                           (per type), shape histograms
//   tree_types_pdg.csv, tree_types_states.csv, tree_types_deposit.csv
//   label_top_types.csv
//
// Run (cwd macro/):
//   root -l -b -q 'spdroot_mephi/ClusterTreeStatistics.C()'
//
// Signature:
//   ClusterTreeStatistics(inFile, outDir, maxEvents = -1,
//                         dumpLimit = -1, topN = -1)
//   maxEvents > 0  : stop after that many distinct (run,event_id) events
//   dumpLimit >= 0 : print indented trees for the first N clusters
//   topN > 0       : rows in the console type tables
//______________________________________________________________________________

#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TH1D.h>
#include <TSystem.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <map>
#include <set>
#include <string>
#include <cmath>
#include <algorithm>

/* ============================================================================
 * Editable switches
 * ==========================================================================*/

Int_t  cts_topN        = 40;    /* console rows in the all-cluster tables */
Int_t  cts_topPerLabel = 8;     /* console rows per label-class table */
Int_t  cts_dumpLimit   = 0;     /* first N clusters: indented tree dump */
Bool_t cts_writeRoot   = kTRUE;
Bool_t cts_writeCsv    = kTRUE;

const Int_t cts_nLabels = 9;

/* ============================================================================
 * Small helpers
 * ==========================================================================*/

const char* cts_labelName(Int_t l)
{
    switch (l) {
        case 0: return "pi0_primary_merged";
        case 1: return "pi0_primary";
        case 2: return "pi0_secondary";
        case 3: return "eta_primary";
        case 4: return "gamma_primary";
        case 5: return "antineutron";
        case 6: return "merged_clusters_besides_primpi0";
        case 7: return "contains_charged_particle_aw";
        case 8: return "other";
        default: return "?";
    }
}

std::string cts_pdgName(Int_t pdg)
{
    TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
    if (p && p->GetName() && p->GetName()[0]) return std::string(p->GetName());
    return std::string(Form("pdg_%d", pdg));
}

std::string cts_elide(const std::string& s, size_t n)
{
    if (s.size() <= n) return s;
    if (n < 3) return s.substr(0, n);
    return s.substr(0, n - 3) + "...";
}

/* ============================================================================
 * Input row / map key / canonical token / type accumulator
 * ==========================================================================*/

struct CtsRow {
    Int_t    mcId;
    Int_t    motherId;
    Int_t    pdg;
    Int_t    generation;
    Int_t    firstState;
    Int_t    lastState;
    Double_t edep;
};

struct CtsClusterKey {
    Int_t run;
    Int_t ev;
    Int_t cl;
    Bool_t operator<(const CtsClusterKey& o) const
    {
        if (run != o.run) return run < o.run;
        if (ev  != o.ev)  return ev  < o.ev;
        return cl < o.cl;
    }
};

struct CtsToken {
    std::string key, display;
    std::string stateKey, stateDisplay;
    std::string depKey, depDisplay;
};

struct CtsStat {
    Long64_t clusters;
    Long64_t perLabel[cts_nLabels];
    Double_t sumNodes;
    Double_t sumEnergy;
    Double_t sumEdep;
    std::string display;

    CtsStat() : clusters(0), sumNodes(0), sumEnergy(0), sumEdep(0)
    {
        for (Int_t i = 0; i < cts_nLabels; ++i) perLabel[i] = 0;
    }
};

Bool_t cts_cmpKey(const CtsToken& a, const CtsToken& b)
{
    if (a.key != b.key) return a.key < b.key;
    return a.stateKey < b.stateKey;
}

Bool_t cts_cmpState(const CtsToken& a, const CtsToken& b)
{
    if (a.stateKey != b.stateKey) return a.stateKey < b.stateKey;
    return a.key < b.key;
}

Bool_t cts_cmpDep(const CtsToken& a, const CtsToken& b)
{
    if (a.depKey != b.depKey) return a.depKey < b.depKey;
    return a.stateKey < b.stateKey;
}

Bool_t cts_cmpTypeCount(const std::pair<Long64_t, std::string>& a,
                        const std::pair<Long64_t, std::string>& b)
{
    if (a.first != b.first) return a.first > b.first;
    return a.second < b.second;
}

/* ------------------------------------------------------------------------ */

Bool_t cts_isDepositor(const CtsRow& r)
{
    return r.lastState == 3 && r.edep != 0.0;
}

CtsToken cts_makeToken(Int_t i,
                       const std::vector<CtsRow>& rows,
                       const std::vector<std::vector<int> >& ch,
                       std::vector<char>& state,
                       std::vector<CtsToken>& memo,
                       Bool_t& cycle)
{
    if (state[i] == 2) return memo[i];
    if (state[i] == 1) {
        /* back edge: break the cycle with a placeholder token */
        cycle = kTRUE;
        CtsToken c;
        c.key = c.display = c.stateKey = c.stateDisplay =
            c.depKey = c.depDisplay = "cyc";
        return c;
    }
    state[i] = 1;

    std::vector<CtsToken> kids;
    for (size_t k = 0; k < ch[i].size(); ++k)
        kids.push_back(cts_makeToken(ch[i][k], rows, ch, state, memo, cycle));

    std::vector<CtsToken> kidsPdg   = kids;
    std::vector<CtsToken> kidsState = kids;
    std::vector<CtsToken> kidsDep   = kids;
    std::sort(kidsPdg.begin(),   kidsPdg.end(),   cts_cmpKey);
    std::sort(kidsState.begin(), kidsState.end(), cts_cmpState);
    std::sort(kidsDep.begin(),   kidsDep.end(),   cts_cmpDep);

    std::string ck, cd, sk, sd, dk, dd;
    for (size_t k = 0; k < kidsPdg.size(); ++k) {
        if (k) { ck += ","; cd += ","; }
        ck += kidsPdg[k].key;
        cd += kidsPdg[k].display;
    }
    for (size_t k = 0; k < kidsState.size(); ++k) {
        if (k) { sk += ","; sd += ","; }
        sk += kidsState[k].stateKey;
        sd += kidsState[k].stateDisplay;
    }
    for (size_t k = 0; k < kidsDep.size(); ++k) {
        if (k) { dk += ","; dd += ","; }
        dk += kidsDep[k].depKey;
        dd += kidsDep[k].depDisplay;
    }

    const CtsRow& r = rows[i];
    const Bool_t dep = cts_isDepositor(r);
    const std::string nm = cts_pdgName(r.pdg);

    CtsToken res;
    res.key     = std::string(Form("%d(%s)", r.pdg, ck.c_str()));
    res.display = std::string(Form("%s(%s)", nm.c_str(), cd.c_str()));
    res.stateKey = std::string(Form("%d[states=%d,%d](%s)",
                                    r.pdg, r.firstState, r.lastState, sk.c_str()));
    res.stateDisplay = std::string(Form("%s[states=%d,%d](%s)",
                                         nm.c_str(), r.firstState, r.lastState,
                                         sd.c_str()));
    res.depKey = std::string(Form("%d%s(%s)", r.pdg, dep ? "*" : "", dk.c_str()));
    res.depDisplay = std::string(Form("%s%s(%s)", nm.c_str(), dep ? "*" : "",
                                      dd.c_str()));

    memo[i]  = res;
    state[i] = 2;
    return res;
}

Int_t cts_depth(Int_t i, const std::vector<std::vector<int> >& ch,
                std::vector<int>& memo, std::vector<char>& state)
{
    if (memo[i] >= 0) return memo[i];
    if (state[i] == 1) return 1;   /* cycle guard */
    state[i] = 1;
    Int_t best = 0;
    for (size_t k = 0; k < ch[i].size(); ++k) {
        Int_t d = cts_depth(ch[i][k], ch, memo, state);
        if (d > best) best = d;
    }
    state[i] = 0;
    memo[i] = best + 1;
    return memo[i];
}

/* Accumulate one cluster into a type table. */
void cts_add(std::map<std::string, CtsStat>& types,
             const std::string& key, const std::string& display,
             Int_t label, Int_t nodes, Double_t energy, Double_t edep)
{
    CtsStat& s = types[key];
    s.clusters++;
    if (label >= 0 && label < cts_nLabels) s.perLabel[label]++;
    s.sumNodes  += nodes;
    s.sumEnergy += energy;
    s.sumEdep   += edep;
    if (s.display.empty()) s.display = display;
}

/* Compact label composition of one type, e.g. "5:93.1 0:4.2". */
std::string cts_mix(const CtsStat& s)
{
    std::string out;
    for (Int_t l = 0; l < cts_nLabels; ++l) {
        if (s.perLabel[l] <= 0) continue;
        Double_t p = 100.0 * (Double_t)s.perLabel[l] / (Double_t)s.clusters;
        if (p < 0.05) continue;
        if (!out.empty()) out += " ";
        out += Form("%d:%.1f", l, p);
    }
    return out;
}

/* ============================================================================
 * Report / file writers
 * ==========================================================================*/

void cts_printTypeTable(const char* title,
                        const std::map<std::string, CtsStat>& types,
                        Long64_t nClusters, Int_t topN)
{
    std::vector<std::pair<Long64_t, std::string> > order;
    for (std::map<std::string, CtsStat>::const_iterator it = types.begin();
         it != types.end(); ++it)
        order.push_back(std::make_pair(it->second.clusters, it->first));
    std::sort(order.begin(), order.end(), cts_cmpTypeCount);

    Long64_t shown = 0, covered = 0;
    std::cout << "\n=== " << title << " ===" << std::endl;
    std::cout << "distinct types: " << types.size() << std::endl;
    std::cout << std::left << std::setw(6) << "rank"
              << std::setw(66) << "key"
              << std::right << std::setw(9) << "clusters"
              << std::setw(8) << "%all"
              << std::setw(7) << "nodes"
              << std::setw(8) << "E(GeV)"
              << "  label mix (% of this type)" << std::endl;

    for (size_t i = 0; i < order.size() && (Int_t)i < topN; ++i) {
        const std::string& k = order[i].second;
        const CtsStat& s = types.find(k)->second;
        ++shown;
        covered += s.clusters;
        std::cout << std::left << std::setw(6) << (i + 1)
                  << std::setw(66) << cts_elide(k, 64)
                  << std::right << std::setw(9) << s.clusters
                  << std::setw(8) << Form("%.2f", 100.0 * s.clusters / nClusters)
                  << std::setw(7) << Form("%.2f", s.sumNodes / s.clusters)
                  << std::setw(8) << Form("%.2f", s.sumEnergy / s.clusters)
                  << "  " << cts_mix(s) << std::endl;
    }
    if ((Int_t)order.size() > topN)
        std::cout << "  ... " << (order.size() - (size_t)topN)
                  << " more types in the CSV" << std::endl;
    if (nClusters > 0)
        std::cout << "top " << shown << " types cover "
                  << Form("%.2f", 100.0 * covered / nClusters) << "% of clusters"
                  << std::endl;
}

void cts_printLabelTables(const std::map<std::string, CtsStat>& types,
                          Long64_t nClusters, const Long64_t* labelClusters,
                          Int_t topPerLabel)
{
    std::cout << "\n=== Top reaction-tree types per label class ===" << std::endl;
    for (Int_t l = 0; l < cts_nLabels; ++l) {
        std::vector<std::pair<Long64_t, std::string> > order;
        Int_t distinct = 0;
        for (std::map<std::string, CtsStat>::const_iterator it = types.begin();
             it != types.end(); ++it) {
            if (it->second.perLabel[l] <= 0) continue;
            ++distinct;
            order.push_back(std::make_pair(it->second.perLabel[l], it->first));
        }
        std::sort(order.begin(), order.end(), cts_cmpTypeCount);

        std::cout << "\n-- " << l << " " << cts_labelName(l) << ": "
                  << labelClusters[l] << " clusters ("
                  << Form("%.2f", 100.0 * labelClusters[l] / nClusters)
                  << "%), distinct types: " << distinct << std::endl;
        for (size_t i = 0; i < order.size() && (Int_t)i < topPerLabel; ++i) {
            const std::string& k = order[i].second;
            std::cout << "   " << std::right << std::setw(4) << (i + 1)
                      << std::setw(9) << order[i].first
                      << std::setw(8)
                      << Form("%.2f", 100.0 * order[i].first /
                                      (labelClusters[l] ? labelClusters[l] : 1))
                      << "  " << cts_elide(k, 64) << std::endl;
        }
    }
}

void cts_writeTypesCsv(const TString& path, const char* keyCol,
                       const char* dispCol,
                       const std::map<std::string, CtsStat>& types,
                       Long64_t nClusters)
{
    std::ofstream csv(path.Data());
    if (!csv) {
        std::cerr << "ERROR: cannot write " << path << std::endl;
        return;
    }
    csv << keyCol << "," << dispCol << ",clusters,share_all";
    for (Int_t l = 0; l < cts_nLabels; ++l)
        csv << ",label" << l << "_share";
    csv << ",nodes_mean,energy_mean,edep_mean" << std::endl;
    csv << std::scientific;

    std::vector<std::pair<Long64_t, std::string> > order;
    for (std::map<std::string, CtsStat>::const_iterator it = types.begin();
         it != types.end(); ++it)
        order.push_back(std::make_pair(it->second.clusters, it->first));
    std::sort(order.begin(), order.end(), cts_cmpTypeCount);

    for (size_t i = 0; i < order.size(); ++i) {
        const std::string& k = order[i].second;
        const CtsStat& s = types.find(k)->second;
        csv << "\"" << k << "\",\"" << s.display << "\"," << s.clusters << ","
            << (nClusters ? (Double_t)s.clusters / nClusters : 0.0);
        for (Int_t l = 0; l < cts_nLabels; ++l)
            csv << "," << (s.clusters ? (Double_t)s.perLabel[l] / s.clusters : 0.0);
        csv << "," << s.sumNodes / s.clusters
            << "," << s.sumEnergy / s.clusters
            << "," << s.sumEdep / s.clusters << std::endl;
    }
    csv.close();
    std::cout << "Saved " << path << std::endl;
}

void cts_writeLabelTopCsv(const TString& path,
                          const std::map<std::string, CtsStat>& types,
                          const Long64_t* labelClusters, Int_t topPerLabel)
{
    std::ofstream csv(path.Data());
    if (!csv) {
        std::cerr << "ERROR: cannot write " << path << std::endl;
        return;
    }
    csv << "label,label_name,rank,key,display,clusters,share_in_label" << std::endl;
    csv << std::scientific;

    for (Int_t l = 0; l < cts_nLabels; ++l) {
        std::vector<std::pair<Long64_t, std::string> > order;
        for (std::map<std::string, CtsStat>::const_iterator it = types.begin();
             it != types.end(); ++it)
            if (it->second.perLabel[l] > 0)
                order.push_back(std::make_pair(it->second.perLabel[l], it->first));
        std::sort(order.begin(), order.end(), cts_cmpTypeCount);
        for (size_t i = 0; i < order.size() && (Int_t)i < topPerLabel; ++i) {
            const CtsStat& s = types.find(order[i].second)->second;
            csv << l << "," << cts_labelName(l) << "," << (i + 1) << ",\""
                << order[i].second << "\",\"" << s.display << "\","
                << order[i].first << ","
                << (labelClusters[l]
                        ? (Double_t)order[i].first / labelClusters[l] : 0.0)
                << std::endl;
        }
    }
    csv.close();
    std::cout << "Saved " << path << std::endl;
}

/* Indented dump of one cluster forest, names + [first,last] states. */
void cts_dumpCluster(std::ostream& os, Int_t depth, Int_t idx,
                     const std::vector<CtsRow>& rows,
                     const std::vector<std::vector<int> >& ch,
                     std::vector<char>& seen)
{
    if (seen[idx]) return;
    seen[idx] = 1;
    const CtsRow& r = rows[idx];
    os << std::string(4 * depth, ' ') << "- " << cts_pdgName(r.pdg)
       << " (pdg=" << r.pdg << ", gen=" << r.generation
       << ", states=" << r.firstState << "," << r.lastState
       << ", edep=" << r.edep
       << (cts_isDepositor(r) ? ", deposits" : "")
       << ", mc=" << r.mcId << ", mother=" << r.motherId << ")"
       << std::endl;
    for (size_t k = 0; k < ch[idx].size(); ++k)
        cts_dumpCluster(os, depth + 1, ch[idx][k], rows, ch, seen);
}

/* ============================================================================
 * Main macro
 * ==========================================================================*/

void ClusterTreeStatistics(
    const TString& inFile    = "spdroot_mephi/dataset_labeled/minbias/StandardLabelDataset.root",
    const TString& outDir    = "spdroot_mephi/GlobalFilterResults/TreeStatistics",
    Int_t          maxEvents = -1,
    Int_t          dumpLimit = -1,
    Int_t          topN      = -1)
{
    if (dumpLimit >= 0) cts_dumpLimit = dumpLimit;
    if (topN > 0)       cts_topN      = topN;

    /* ------------------------------- input ---------------------------------- */

    TFile* fin = TFile::Open(inFile, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: cannot open input file: " << inFile << std::endl;
        return;
    }
    TTree* tClusters = (TTree*)fin->Get("clusters");
    TTree* tMCParts  = (TTree*)fin->Get("mcparts");
    if (!tClusters || !tMCParts) {
        std::cerr << "ERROR: need 'clusters' and 'mcparts' trees in " << inFile
                  << std::endl;
        delete fin;
        return;
    }
    if (!tMCParts->GetBranch("mcuniqueid") || !tMCParts->GetBranch("motherid")) {
        std::cerr << "ERROR: 'mcparts' has no mcuniqueid/motherid branches; "
                     "input must be a MarkedDataset from LabelFilterRawDataset.C"
                  << std::endl;
        delete fin;
        return;
    }

    Int_t    cl_runId = 0, cl_eventId = 0, cl_clusterId = 0, cl_nCells = 0;
    Int_t    cl_label = 0;
    Double_t cl_energy = 0, cl_eta = 0, cl_phi = 0, cl_noise = 0;
    tClusters->SetBranchAddress("run_id",     &cl_runId);
    tClusters->SetBranchAddress("event_id",   &cl_eventId);
    tClusters->SetBranchAddress("cluster_id", &cl_clusterId);
    tClusters->SetBranchAddress("energy",     &cl_energy);
    tClusters->SetBranchAddress("eta",        &cl_eta);
    tClusters->SetBranchAddress("phi",        &cl_phi);
    tClusters->SetBranchAddress("label",      &cl_label);
    if (tClusters->GetBranch("n_cells"))    tClusters->SetBranchAddress("n_cells", &cl_nCells);
    if (tClusters->GetBranch("noise_edep")) tClusters->SetBranchAddress("noise_edep", &cl_noise);

    Int_t    mp_runId = 0, mp_eventId = 0, mp_clusterId = 0;
    Int_t    mp_firstState = 0, mp_lastState = 0, mp_pdg = 0, mp_generation = 0;
    Int_t    mp_mcId = 0, mp_motherId = 0;
    Double_t mp_edep = 0;

    tMCParts->SetBranchAddress("run_id",      &mp_runId);
    tMCParts->SetBranchAddress("event_id",    &mp_eventId);
    tMCParts->SetBranchAddress("cluster_id",  &mp_clusterId);
    tMCParts->SetBranchAddress("first_state", &mp_firstState);
    tMCParts->SetBranchAddress("last_state",  &mp_lastState);
    tMCParts->SetBranchAddress("pdg",         &mp_pdg);
    tMCParts->SetBranchAddress("generation",  &mp_generation);
    tMCParts->SetBranchAddress("edep",        &mp_edep);
    tMCParts->SetBranchAddress("mcuniqueid",  &mp_mcId);
    tMCParts->SetBranchAddress("motherid",    &mp_motherId);

    /* ------------------------ read mcparts into memory ----------------------- */

    std::map<CtsClusterKey, std::vector<CtsRow> > parts;
    Long64_t nMpRows = tMCParts->GetEntries();
    for (Long64_t im = 0; im < nMpRows; ++im) {
        tMCParts->GetEntry(im);
        CtsClusterKey k;
        k.run = mp_runId; k.ev = mp_eventId; k.cl = mp_clusterId;

        CtsRow r;
        r.mcId       = mp_mcId;
        r.motherId   = mp_motherId;
        r.pdg        = mp_pdg;
        r.generation = mp_generation;
        r.firstState = mp_firstState;
        r.lastState  = mp_lastState;
        r.edep       = mp_edep;
        parts[k].push_back(r);
    }
    std::cout << "Read " << nMpRows << " mcparts rows for " << parts.size()
              << " distinct (run,event,cluster) keys" << std::endl;

    /* ------------------------------ outputs ---------------------------------- */

    if (gSystem->AccessPathName(outDir.Data(), kFileExists))
        gSystem->mkdir(outDir.Data(), kTRUE);

    TFile* fout = 0;
    TTree* tClusterTypes = 0;
    TH1D* hNodes = 0;  TH1D* hRoots = 0;  TH1D* hEnergyNodes = 0;
    TH1D* hDepth = 0;  TH1D* hRowsPerCluster = 0;

    Int_t    o_run = 0, o_ev = 0, o_cl = 0, o_label = 0;
    Int_t    o_nCells = 0, o_nodes = 0, o_roots = 0, o_eNodes = 0, o_depth = 0;
    Double_t o_energy = 0, o_edep = 0;
    std::string o_key, o_keyState, o_keyDep, o_display;

    if (cts_writeRoot) {
        fout = TFile::Open(TString(outDir) + "/tree_statistics.root", "RECREATE");
        if (!fout || fout->IsZombie()) {
            std::cerr << "WARNING: cannot create ROOT output in " << outDir
                      << "; continuing without it" << std::endl;
            fout = 0;
        }
    }
    if (fout) {
        hNodes = new TH1D("hNodes", "mcparts rows per cluster", 31, -0.5, 30.5);
        hRoots = new TH1D("hRoots", "tree roots per cluster", 11, -0.5, 10.5);
        hEnergyNodes = new TH1D("hEnergyNodes",
                                "energy nodes (last_state==3, edep!=0) per cluster",
                                21, -0.5, 20.5);
        hDepth = new TH1D("hDepth", "tree depth per cluster", 21, -0.5, 20.5);
        hRowsPerCluster = new TH1D("hRowsPerCluster",
                                   "mcparts rows per cluster", 200, 0.0, 50.0);
        hNodes->SetDirectory(fout);
        hRoots->SetDirectory(fout);
        hEnergyNodes->SetDirectory(fout);
        hDepth->SetDirectory(fout);
        hRowsPerCluster->SetDirectory(fout);

        tClusterTypes = new TTree("cluster_types",
                                  "canonical reaction-tree type per cluster");
        tClusterTypes->Branch("run_id",     &o_run,     "run_id/I");
        tClusterTypes->Branch("event_id",   &o_ev,      "event_id/I");
        tClusterTypes->Branch("cluster_id", &o_cl,      "cluster_id/I");
        tClusterTypes->Branch("label",      &o_label,   "label/I");
        tClusterTypes->Branch("energy",     &o_energy,  "energy/D");
        tClusterTypes->Branch("n_cells",    &o_nCells,  "n_cells/I");
        tClusterTypes->Branch("nodes",      &o_nodes,   "nodes/I");
        tClusterTypes->Branch("roots",      &o_roots,   "roots/I");
        tClusterTypes->Branch("energy_nodes", &o_eNodes, "energy_nodes/I");
        tClusterTypes->Branch("depth",      &o_depth,   "depth/I");
        tClusterTypes->Branch("edep_sum",   &o_edep,    "edep_sum/D");
        tClusterTypes->Branch("key",        &o_key);
        tClusterTypes->Branch("key_state",  &o_keyState);
        tClusterTypes->Branch("key_deposit",&o_keyDep);
        tClusterTypes->Branch("display",    &o_display);
    }

    /* ------------------------------ accumulators ----------------------------- */

    std::map<std::string, CtsStat> typesPdg, typesState, typesDep;
    Long64_t labelClusters[cts_nLabels];
    for (Int_t l = 0; l < cts_nLabels; ++l) labelClusters[l] = 0;

    Long64_t nClusters = 0, nClustersWithRows = 0, nEmpty = 0;
    Long64_t nRows = 0, nDupIds = 0, nUnmatchedMother = 0, nSelfMother = 0;
    Long64_t nCycles = 0, nMultiRoot = 0;
    Long64_t nEnergyNodes = 0, nDepositors = 0, nAncestors = 0;
    Long64_t nNoiseClusters = 0;
    Double_t sumNoiseFrac = 0.0;

    std::map<Int_t, Long64_t> pdgRows;        /* pdg -> rows */
    std::map<Int_t, Long64_t> pdgClusters;    /* pdg -> clusters containing */
    std::map<Int_t, Double_t> pdgEdep;        /* pdg -> summed edep */
    std::map<Int_t, Long64_t> rootPdgRows;    /* pdg -> root rows */
    std::map<Int_t, Long64_t> rootPdgClusters;
    std::map<std::pair<Int_t, Int_t>, Long64_t> stateGen;  /* (state, gen) -> rows */

    Int_t nodesMin = 1000000000, nodesMax = -1;
    Int_t rootsMin = 1000000000, rootsMax = -1;
    Int_t eNodesMin = 1000000000, eNodesMax = -1;
    Int_t depthMin = 1000000000, depthMax = -1;

    std::set<Long64_t> eventKeys;
    std::set<CtsClusterKey> seenClusterKeys;

    Long64_t nClu = tClusters->GetEntries();
    Int_t processedEvents = 0;
    Long64_t lastEventKey = -1;

    /* ------------------------------- main loop ------------------------------- */

    for (Long64_t ic = 0; ic < nClu; ++ic) {
        tClusters->GetEntry(ic);

        Long64_t evKey = ((Long64_t)cl_runId << 32) |
                         (Long64_t)(cl_eventId & 0xffffffff);
        if (maxEvents > 0 && evKey != lastEventKey && processedEvents >= maxEvents)
            break;
        if (evKey != lastEventKey) {
            ++processedEvents;
            lastEventKey = evKey;
        }
        eventKeys.insert(evKey);

        CtsClusterKey key;
        key.run = cl_runId; key.ev = cl_eventId; key.cl = cl_clusterId;
        seenClusterKeys.insert(key);

        std::vector<CtsRow> rows;
        std::map<CtsClusterKey, std::vector<CtsRow> >::iterator itp = parts.find(key);
        if (itp != parts.end()) rows = itp->second;

        const Int_t n = (Int_t)rows.size();
        ++nClusters;
        nRows += n;
        if (n > 0) ++nClustersWithRows; else ++nEmpty;
        if (cl_label >= 0 && cl_label < cts_nLabels) labelClusters[cl_label]++;

        /* ---- forest construction ---- */
        std::map<Int_t, Int_t> idxById;
        for (Int_t i = 0; i < n; ++i) {
            std::map<Int_t, Int_t>::iterator f = idxById.find(rows[i].mcId);
            if (f == idxById.end()) idxById[rows[i].mcId] = i;
            else ++nDupIds;
        }

        std::vector<std::vector<int> > ch(n);
        std::vector<Int_t> roots;
        for (Int_t i = 0; i < n; ++i) {
            Int_t mid = rows[i].motherId;
            if (mid < 0) { roots.push_back(i); continue; }
            if (mid == rows[i].mcId) { ++nSelfMother; roots.push_back(i); continue; }
            std::map<Int_t, Int_t>::iterator f = idxById.find(mid);
            if (f == idxById.end()) { ++nUnmatchedMother; roots.push_back(i); }
            else ch[f->second].push_back(i);
        }

        /* ---- canonical keys ---- */
        Bool_t cycle = kFALSE;
        std::vector<char>     state(n, 0);
        std::vector<CtsToken> memo(n);
        for (size_t r = 0; r < roots.size(); ++r)
            cts_makeToken(roots[r], rows, ch, state, memo, cycle);
        for (Int_t i = 0; i < n; ++i)          /* cycles not reachable from a root */
            if (state[i] == 0) cts_makeToken(i, rows, ch, state, memo, cycle);

        std::vector<CtsToken> rootTok;
        for (Int_t i = 0; i < n; ++i) {
            if (state[i] != 2) continue;
            if (idxById[rows[i].mcId] != i) continue;   /* duplicate id row */
            Int_t mid = rows[i].motherId;
            std::map<Int_t, Int_t>::iterator f = idxById.find(mid);
            if (mid < 0 || mid == rows[i].mcId || f == idxById.end() || f->second == i)
                rootTok.push_back(memo[i]);
        }
        if (rootTok.empty()) {   /* pure cycle: fall back to all visited nodes */
            for (Int_t i = 0; i < n; ++i)
                if (state[i] == 2) rootTok.push_back(memo[i]);
        }
        std::vector<CtsToken> rootTokState = rootTok;
        std::vector<CtsToken> rootTokDep   = rootTok;
        std::sort(rootTok.begin(),      rootTok.end(),      cts_cmpKey);
        std::sort(rootTokState.begin(), rootTokState.end(), cts_cmpState);
        std::sort(rootTokDep.begin(),   rootTokDep.end(),   cts_cmpDep);

        std::string keyPdg = "empty", dispPdg = "empty";
        std::string keySt  = "empty", dispSt  = "empty";
        std::string keyDep = "empty", dispDep = "empty";
        if (n > 0) {
            keyPdg.clear(); dispPdg.clear();
            keySt.clear();  dispSt.clear();
            keyDep.clear(); dispDep.clear();
            for (size_t r = 0; r < rootTok.size(); ++r) {
                if (r) { keyPdg += "+"; dispPdg += "+"; }
                keyPdg += rootTok[r].key;
                dispPdg += rootTok[r].display;
            }
            for (size_t r = 0; r < rootTokState.size(); ++r) {
                if (r) { keySt += "+"; dispSt += "+"; }
                keySt += rootTokState[r].stateKey;
                dispSt += rootTokState[r].stateDisplay;
            }
            for (size_t r = 0; r < rootTokDep.size(); ++r) {
                if (r) { keyDep += "+"; dispDep += "+"; }
                keyDep += rootTokDep[r].depKey;
                dispDep += rootTokDep[r].depDisplay;
            }
        }

        if (cycle) ++nCycles;

        /* ---- shape ---- */
        std::vector<int> depthMemo(n, -1);
        std::vector<char> depthState(n, 0);
        Int_t treeDepth = 0;
        for (Int_t i = 0; i < n; ++i) {
            Int_t d = cts_depth(i, ch, depthMemo, depthState);
            if (d > treeDepth) treeDepth = d;
        }
        Int_t nE = 0;
        Double_t edepSum = 0.0;
        for (Int_t i = 0; i < n; ++i)
            if (cts_isDepositor(rows[i])) { ++nE; edepSum += rows[i].edep; }
        nEnergyNodes += nE;
        if ((Int_t)roots.size() > 1) ++nMultiRoot;

        if (n < nodesMin) nodesMin = n;
        if (n > nodesMax) nodesMax = n;
        if ((Int_t)roots.size() < rootsMin) rootsMin = (Int_t)roots.size();
        if ((Int_t)roots.size() > rootsMax) rootsMax = (Int_t)roots.size();
        if (nE < eNodesMin) eNodesMin = nE;
        if (nE > eNodesMax) eNodesMax = nE;
        if (treeDepth < depthMin) depthMin = treeDepth;
        if (treeDepth > depthMax) depthMax = treeDepth;

        /* ---- composition / cross-tabs ---- */
        std::set<Int_t> pdgs;
        for (Int_t i = 0; i < n; ++i) {
            ++pdgRows[rows[i].pdg];
            pdgEdep[rows[i].pdg] += rows[i].edep;
            pdgs.insert(rows[i].pdg);
            ++stateGen[std::make_pair(rows[i].firstState, rows[i].generation)];
            if (rows[i].lastState == 3) ++nDepositors;
            else                        ++nAncestors;

            Int_t mid = rows[i].motherId;
            std::map<Int_t, Int_t>::iterator f = idxById.find(mid);
            if (mid < 0 || mid == rows[i].mcId || f == idxById.end() || f->second == i) {
                ++rootPdgRows[rows[i].pdg];
                ++rootPdgClusters[rows[i].pdg];
            }
        }
        for (std::set<Int_t>::iterator it = pdgs.begin(); it != pdgs.end(); ++it)
            ++pdgClusters[*it];

        /* ---- noise ---- */
        if (cl_noise > 0.0) {
            ++nNoiseClusters;
            if (cl_energy > 0.0) sumNoiseFrac += cl_noise / cl_energy;
        }

        /* ---- type tables ---- */
        cts_add(typesPdg,   keyPdg, dispPdg, cl_label, n, cl_energy, edepSum);
        cts_add(typesState, keySt,  dispSt,  cl_label, n, cl_energy, edepSum);
        cts_add(typesDep,   keyDep, dispDep, cl_label, n, cl_energy, edepSum);

        /* ---- ROOT outputs ---- */
        if (hNodes)          hNodes->Fill(n < 30 ? n : 30);
        if (hRoots)          hRoots->Fill((Int_t)roots.size() < 10 ? (Int_t)roots.size() : 10);
        if (hEnergyNodes)    hEnergyNodes->Fill(nE < 20 ? nE : 20);
        if (hDepth)          hDepth->Fill(treeDepth < 20 ? treeDepth : 20);
        if (hRowsPerCluster) hRowsPerCluster->Fill(n);
        if (tClusterTypes) {
            o_run = cl_runId; o_ev = cl_eventId; o_cl = cl_clusterId;
            o_label = cl_label; o_energy = cl_energy; o_nCells = cl_nCells;
            o_nodes = n; o_roots = (Int_t)roots.size();
            o_eNodes = nE; o_depth = treeDepth; o_edep = edepSum;
            o_key = keyPdg; o_keyState = keySt; o_keyDep = keyDep;
            o_display = dispPdg;
            tClusterTypes->Fill();
        }

        /* ---- optional dump ---- */
        if (cts_dumpLimit > 0 && nClusters <= cts_dumpLimit) {
            std::cout << "\n[DUMP] run=" << cl_runId << " event=" << cl_eventId
                      << " cluster=" << cl_clusterId
                      << " label=" << cl_label << " (" << cts_labelName(cl_label) << ")"
                      << " E=" << cl_energy << " n_cells=" << cl_nCells
                      << " noise=" << cl_noise << std::endl;
            std::cout << "  key:        " << keyPdg << std::endl;
            std::cout << "  stateKey:   " << keySt << std::endl;
            std::cout << "  depositKey: " << keyDep << std::endl;
            std::vector<char> seen(n, 0);
            for (Int_t i = 0; i < n; ++i) {
                Int_t mid = rows[i].motherId;
                std::map<Int_t, Int_t>::iterator f = idxById.find(mid);
                if (mid < 0 || mid == rows[i].mcId || f == idxById.end() || f->second == i)
                    cts_dumpCluster(std::cout, 1, i, rows, ch, seen);
            }
            for (Int_t i = 0; i < n; ++i)
                if (!seen[i]) cts_dumpCluster(std::cout, 1, i, rows, ch, seen);
        }
    }

    /* --------------------- orphan mcparts (no cluster entry) ------------------ */

    Long64_t nOrphanKeys = 0, nOrphanRows = 0;
    for (std::map<CtsClusterKey, std::vector<CtsRow> >::const_iterator itp =
             parts.begin(); itp != parts.end(); ++itp) {
        if (seenClusterKeys.find(itp->first) == seenClusterKeys.end()) {
            ++nOrphanKeys;
            nOrphanRows += (Long64_t)itp->second.size();
        }
    }

    if (fout) {
        fout->cd();
        TTree* tTypes = new TTree("tree_types",
                                  "canonical reaction-tree types (all clusters)");
        std::string ttFormat, ttKey, ttDisplay;
        Long64_t ttClusters = 0, ttLabel[cts_nLabels];
        Double_t ttNodesMean = 0, ttEnergyMean = 0, ttEdepMean = 0;
        tTypes->Branch("format", &ttFormat);
        tTypes->Branch("key", &ttKey);
        tTypes->Branch("display", &ttDisplay);
        tTypes->Branch("clusters", &ttClusters, "clusters/L");
        for (Int_t l = 0; l < cts_nLabels; ++l) {
            TString nm = Form("label%d", l);
            tTypes->Branch(nm.Data(), &ttLabel[l], Form("%s/L", nm.Data()));
        }
        tTypes->Branch("nodes_mean",  &ttNodesMean,  "nodes_mean/D");
        tTypes->Branch("energy_mean", &ttEnergyMean, "energy_mean/D");
        tTypes->Branch("edep_mean",   &ttEdepMean,   "edep_mean/D");

        const std::map<std::string, CtsStat>* maps[3] =
            { &typesPdg, &typesState, &typesDep };
        const char* names[3] = { "pdg", "states", "deposit" };
        for (Int_t m = 0; m < 3; ++m) {
            for (std::map<std::string, CtsStat>::const_iterator it = maps[m]->begin();
                 it != maps[m]->end(); ++it) {
                ttFormat = names[m];
                ttKey = it->first;
                ttDisplay = it->second.display;
                ttClusters = it->second.clusters;
                for (Int_t l = 0; l < cts_nLabels; ++l)
                    ttLabel[l] = it->second.perLabel[l];
                ttNodesMean  = it->second.sumNodes / it->second.clusters;
                ttEnergyMean = it->second.sumEnergy / it->second.clusters;
                ttEdepMean   = it->second.sumEdep / it->second.clusters;
                tTypes->Fill();
            }
        }
        fout->cd();
        hNodes->Write();
        hRoots->Write();
        hEnergyNodes->Write();
        hDepth->Write();
        hRowsPerCluster->Write();
        tClusterTypes->Write();
        tTypes->Write();
        fout->Close();
        std::cout << "Saved " << TString(outDir) + "/tree_statistics.root"
                  << std::endl;
        delete fout;
        fout = 0;
    }

    /* --------------------------------- CSVs ---------------------------------- */

    if (cts_writeCsv) {
        cts_writeTypesCsv(TString(outDir) + "/tree_types_pdg.csv",
                          "key_pdg", "display", typesPdg, nClusters);
        cts_writeTypesCsv(TString(outDir) + "/tree_types_states.csv",
                          "key_states", "display", typesState, nClusters);
        cts_writeTypesCsv(TString(outDir) + "/tree_types_deposit.csv",
                          "key_deposit", "display", typesDep, nClusters);
        cts_writeLabelTopCsv(TString(outDir) + "/label_top_types.csv",
                             typesPdg, labelClusters, cts_topPerLabel);
    }

    /* ------------------------------- report ---------------------------------- */

    Double_t nEvents = (Double_t)eventKeys.size();

    std::cout << "\n=== Dataset ===" << std::endl;
    std::cout << "Input:                 " << inFile << std::endl;
    std::cout << "Clusters read:         " << nClusters << std::endl;
    std::cout << "Distinct events:       " << (Long64_t)nEvents << std::endl;
    std::cout << "Clusters/event:        "
              << (nEvents > 0 ? nClusters / nEvents : 0.0) << std::endl;
    std::cout << "mcparts rows:          " << nRows << std::endl;
    std::cout << "Rows/cluster:          "
              << (nClusters > 0 ? (Double_t)nRows / nClusters : 0.0) << std::endl;
    std::cout << "Clusters without rows: " << nEmpty << " ("
              << Form("%.2f", 100.0 * nEmpty / nClusters) << "%)" << std::endl;
    std::cout << "Clusters with >1 root: " << nMultiRoot << std::endl;
    std::cout << "Clusters with noise:   " << nNoiseClusters << " ("
              << Form("%.2f", 100.0 * nNoiseClusters / nClusters) << "%)"
              << ", mean noise/E = "
              << Form("%.3f", nNoiseClusters ? sumNoiseFrac / nNoiseClusters : 0.0)
              << std::endl;

    std::cout << "\n=== Integrity ===" << std::endl;
    std::cout << "Duplicate mcuniqueid rows: " << nDupIds << std::endl;
    std::cout << "Unmatched motherid rows:   " << nUnmatchedMother
              << " (mother outside the cluster -> treated as root)" << std::endl;
    std::cout << "Self-mother rows:          " << nSelfMother << std::endl;
    std::cout << "Clusters with a cycle:     " << nCycles << std::endl;
    std::cout << "Orphan mcparts keys:       " << nOrphanKeys << " keys / "
              << nOrphanRows << " rows (no cluster entry)" << std::endl;

    Long64_t nRoots = 0;
    for (std::map<Int_t, Long64_t>::const_iterator it = rootPdgRows.begin();
         it != rootPdgRows.end(); ++it) nRoots += it->second;

    std::cout << "\n=== Tree shape ===" << std::endl;
    std::cout << std::left << std::setw(14) << "quantity"
              << std::right << std::setw(8) << "min"
              << std::setw(10) << "mean" << std::setw(10) << "max" << std::endl;
    std::cout << std::left << std::setw(14) << "nodes"
              << std::right << std::setw(8) << (nClusters ? nodesMin : 0)
              << std::setw(10) << Form("%.2f", nClusters ? (Double_t)nRows / nClusters : 0.0)
              << std::setw(10) << nodesMax << std::endl;
    std::cout << std::left << std::setw(14) << "roots"
              << std::right << std::setw(8) << (nClusters ? rootsMin : 0)
              << std::setw(10) << Form("%.2f", nClusters ? (Double_t)nRoots / nClusters : 0.0)
              << std::setw(10) << rootsMax << std::endl;
    std::cout << std::left << std::setw(14) << "energy nodes"
              << std::right << std::setw(8) << (nClusters ? eNodesMin : 0)
              << std::setw(10) << Form("%.2f", nClusters ? (Double_t)nEnergyNodes / nClusters : 0.0)
              << std::setw(10) << eNodesMax << std::endl;
    std::cout << std::left << std::setw(14) << "depth"
              << std::right << std::setw(8) << (nClusters ? depthMin : 0)
              << std::setw(10) << "-"
              << std::setw(10) << depthMax << std::endl;
    std::cout << "depositors (last_state==3): " << nDepositors
              << ", structural ancestors: " << nAncestors << std::endl;

    std::cout << "\n=== Rows by PDG ===" << std::endl;
    std::cout << std::left << std::setw(9) << "pdg"
              << std::setw(12) << "name"
              << std::right << std::setw(10) << "rows"
              << std::setw(8) << "%rows"
              << std::setw(10) << "clusters"
              << std::setw(8) << "%cl"
              << std::setw(10) << "sumE" << std::endl;
    {
        std::vector<std::pair<Long64_t, Int_t> > order;
        for (std::map<Int_t, Long64_t>::const_iterator it = pdgRows.begin();
             it != pdgRows.end(); ++it)
            order.push_back(std::make_pair(it->second, it->first));
        std::sort(order.begin(), order.end(),
                  [](const std::pair<Long64_t, Int_t>& a,
                     const std::pair<Long64_t, Int_t>& b) {
                      if (a.first != b.first) return a.first > b.first;
                      return a.second < b.second;
                  });
        for (size_t i = 0; i < order.size() && i < 30; ++i) {
            Int_t p = order[i].second;
            std::cout << std::left << std::setw(9) << p
                      << std::setw(12) << cts_elide(cts_pdgName(p), 11)
                      << std::right << std::setw(10) << pdgRows[p]
                      << std::setw(8) << Form("%.2f", 100.0 * pdgRows[p] / nRows)
                      << std::setw(10) << pdgClusters[p]
                      << std::setw(8) << Form("%.2f", 100.0 * pdgClusters[p] / nClusters)
                      << std::setw(10) << Form("%.2f", pdgEdep[p]) << std::endl;
        }
        if ((Long64_t)order.size() > 30)
            std::cout << "  ... " << (order.size() - 30) << " more PDG codes"
                      << std::endl;
    }

    std::cout << "\n=== Root species (PDG of tree roots) ===" << std::endl;
    {
        std::vector<std::pair<Long64_t, Int_t> > order;
        for (std::map<Int_t, Long64_t>::const_iterator it = rootPdgRows.begin();
             it != rootPdgRows.end(); ++it)
            order.push_back(std::make_pair(it->second, it->first));
        std::sort(order.begin(), order.end(),
                  [](const std::pair<Long64_t, Int_t>& a,
                     const std::pair<Long64_t, Int_t>& b) {
                      if (a.first != b.first) return a.first > b.first;
                      return a.second < b.second;
                  });
        for (size_t i = 0; i < order.size() && i < 30; ++i) {
            Int_t p = order[i].second;
            std::cout << "  " << std::left << std::setw(9) << p
                      << std::setw(12) << cts_elide(cts_pdgName(p), 11)
                      << std::right << std::setw(10) << rootPdgRows[p]
                      << std::setw(8) << Form("%.2f", 100.0 * rootPdgRows[p] / nRoots)
                      << std::setw(10) << rootPdgClusters[p] << " clusters"
                      << std::endl;
        }
    }

    std::cout << "\n=== Rows by (first_state, generation) ===" << std::endl;
    {
        std::set<Int_t> gens, states;
        for (std::map<std::pair<Int_t, Int_t>, Long64_t>::const_iterator it =
                 stateGen.begin(); it != stateGen.end(); ++it) {
            states.insert(it->first.first);
            gens.insert(it->first.second);
        }
        std::cout << std::left << std::setw(8) << "state\\gen";
        for (std::set<Int_t>::iterator g = gens.begin(); g != gens.end(); ++g)
            std::cout << std::right << std::setw(9) << *g;
        std::cout << std::setw(10) << "total" << std::endl;
        for (std::set<Int_t>::iterator s = states.begin(); s != states.end(); ++s) {
            std::cout << std::left << std::setw(8) << *s;
            Long64_t rowTot = 0;
            for (std::set<Int_t>::iterator g = gens.begin(); g != gens.end(); ++g) {
                std::map<std::pair<Int_t, Int_t>, Long64_t>::const_iterator f =
                    stateGen.find(std::make_pair(*s, *g));
                Long64_t c = (f == stateGen.end()) ? 0 : f->second;
                rowTot += c;
                std::cout << std::right << std::setw(9) << c;
            }
            std::cout << std::setw(10) << rowTot << std::endl;
        }
    }

    cts_printTypeTable("Reaction-tree types (PDG only)", typesPdg, nClusters, cts_topN);
    cts_printTypeTable("Reaction-tree types (state-aware)",
                       typesState, nClusters, cts_topN);
    cts_printTypeTable("Reaction-tree types (deposit-aware)",
                       typesDep, nClusters, cts_topN);
    cts_printLabelTables(typesPdg, nClusters, labelClusters, cts_topPerLabel);

    std::cout << "\n=== Saved ===" << std::endl;
    std::cout << "outDir: " << outDir << std::endl;
    if (cts_writeRoot) std::cout << "  tree_statistics.root" << std::endl;
    if (cts_writeCsv) {
        std::cout << "  tree_types_pdg.csv\n"
                  << "  tree_types_states.csv\n"
                  << "  tree_types_deposit.csv\n"
                  << "  label_top_types.csv\n";
    }
}
