//______________________________________________________________________________
// InvariantMassFilter.C
//
// Reads a MarkedDataset.root produced by LabelFilterRawDataset.C and evaluates a
// purely kinematic pi0/eta veto based on the two-cluster invariant mass.
//
// For every event the macro forms all unordered pairs of clusters and computes
//   m = sqrt( max(0, 2 * E_i * E_j * (1 - cos(theta_ij)) ))
// from the cluster kinematics only (energy, eta, phi):
//   u = ( cos(phi) / cosh(eta),  sin(phi) / cosh(eta),  tanh(eta) )
//   cos(theta_ij) = u_i . u_j
// For each cluster it keeps
//   minDmPi0 = min over the other clusters of |m - m_pi0|
//   minDmEta = min over the other clusters of |m - m_eta|
// (a cluster in a single-cluster event has both set to +infinity, so it can
// never be vetoed).
//
// The veto is scanned over an absolute mass-window half-width dM: a cluster is
// rejected when a partner brings the invariant mass within dM of the target.
// Three ROC-like curves (background rejection vs signal efficiency) are built:
//
//   all-bkg : reject if (minDmPi0 < dM) || (minDmEta < dM)
//   pi0     : reject if (minDmPi0 < dM)
//   eta     : reject if (minDmEta < dM)
//
// Signal is the gamma_primary class (label 5). Backgrounds:
//   all-bkg : every non-signal class (0,1,2,3,4,6)
//   pi0     : pi0_primary (2) and pi0_secondary (3)   [not merged]
//   eta     : eta_primary (4)
// Labels are used ONLY to compute the signal efficiency and the background
// rejection; the filter itself never looks at a label.
//
// Default output directory is spdroot_mephi/train_data and it must already
// exist. Outputs:
//   mass_filter_roc_all_bkg.png / _pi0.png / _eta.png
//   mass_filter_roc.root   (3 TGraphs, canvases, diagnostic mass histograms)
//   mass_filter_roc.csv    (dM and the three efficiency/rejection pairs)
//______________________________________________________________________________

#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TAxis.h>
#include <TStyle.h>

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>
#include <limits>

/* ============================================================================
 * Editable switches / constants
 * ==========================================================================*/

Double_t imf_mPi0 = 0.134977;   /* GeV/c^2 */
Double_t imf_mEta = 0.547862;   /* GeV/c^2 */

Int_t imf_massNbins = 200;      /* pair-mass histogram bins (graphs + ROOT) */
Double_t imf_massMin = 0.0;     /* GeV/c^2 */
Double_t imf_massMax = 0.80;    /* GeV/c^2 */

/* Cluster kinematics histograms (all clusters) */
Int_t    imf_energyNbins    = 100;
Double_t imf_energyMin      = 0.0;    /* GeV */
Double_t imf_energyMax      = 10.0;   /* GeV */
Int_t    imf_energyLogNbins = 100;
Double_t imf_energyLogMin   = 0.02;   /* GeV */
Double_t imf_energyLogMax   = 10.0;   /* GeV */
Int_t    imf_etaNbins       = 80;
Double_t imf_etaMin         = -4.0;
Double_t imf_etaMax         = 4.0;

/* ============================================================================
 * Label codes (mirror LabelFilterRawDataset.C)
 * ==========================================================================*/

enum ImfLabel {
    kImfPi0Merged    = 0,
    kImfPi0Primary   = 1,
    kImfPi0Secondary = 2,
    kImfEtaPrimary   = 3,
    kImfGammaPrimary = 4,
    kImfAntineutron  = 5,
    kImfMergedOther  = 6,
    kImfCharged      = 7,
    kImfOther        = 8,
    kImfNLabels      = 9
};

Bool_t imf_isSignal(Int_t label) { return label == kImfGammaPrimary; }
Bool_t imf_isPi0(Int_t label)
{
    return label == kImfPi0Primary || label == kImfPi0Secondary;
}
Bool_t imf_isEta(Int_t label) { return label == kImfEtaPrimary; }

/* One input cluster (kinematics + label for metrics only). */
struct ImfCluster {
    Int_t    fileId;          /* needed: run/event repeat across merged files */
    Int_t    runId;
    Int_t    eventId;
    Int_t    clusterId;
    Int_t    label;
    Double_t energy;
    Double_t eta;
    Double_t phi;
    Double_t ux, uy, uz;      /* unit direction from eta/phi */
};

/* ============================================================================
 * Helpers
 * ==========================================================================*/

TString imf_join(const TString& dir, const TString& name)
{
    TString d = dir;
    while (d.EndsWith("/")) d.Remove(d.Length() - 1);
    return d + "/" + name;
}

/* Trapezoidal AUC of a (signal efficiency, background rejection) curve. The
   x axis (signal efficiency) is monotonically decreasing along the dM scan, so
   |dx| is used. */
Double_t imf_auc(const std::vector<Double_t>& eff,
                 const std::vector<Double_t>& rej)
{
    Double_t auc = 0.0;
    for (size_t i = 1; i < eff.size(); ++i) {
        Double_t dx = std::fabs(eff[i] - eff[i - 1]);
        Double_t yavg = 0.5 * (rej[i] + rej[i - 1]);
        auc += dx * yavg;
    }
    if (auc < 0.0) auc = 0.0;
    if (auc > 1.0) auc = 1.0;
    return auc;
}

/* Build and draw one ROC graph on a fresh canvas, annotate the AUC and save it
   as a PNG. Returns the graph (owned by ROOT). */
TGraph* imf_makeRoc(const TString& name, const TString& title,
                    const std::vector<Double_t>& eff,
                    const std::vector<Double_t>& rej,
                    Int_t color, std::vector<TCanvas*>& canvases,
                    const TString& pngPath)
{
    TGraph* g = new TGraph((Int_t)eff.size(), eff.data(), rej.data());
    g->SetName(name);
    g->SetTitle(title);
    g->SetMarkerStyle(20);
    g->SetMarkerSize(0.6);
    g->SetMarkerColor(color);
    g->SetLineColor(color);
    g->SetLineWidth(2);
    g->GetXaxis()->SetRangeUser(0.0, 1.0);
    g->GetYaxis()->SetRangeUser(0.0, 1.0);

    Double_t auc = imf_auc(eff, rej);

    TCanvas* c = new TCanvas(name + "_canvas", name, 800, 600);
    c->SetGrid();
    gStyle->SetOptStat(0);
    g->Draw("ALP");

    TLatex* latex = new TLatex();
    latex->SetNDC();
    latex->SetTextSize(0.045);
    latex->SetTextFont(42);
    latex->DrawLatex(0.15, 0.12, Form("AUC = %.4f", auc));

    c->Update();
    c->SaveAs(pngPath);
    canvases.push_back(c);
    std::cout << "Saved " << pngPath << "  (AUC = " << auc << ")" << std::endl;
    return g;
}

/* Draw one pair-mass histogram, mark the pi0/eta masses and save it as a PNG.
   When logy is true the y axis is logarithmic (useful for the sparsely
   populated high-mass region). Returns the histogram (owned by ROOT). */
TH1D* imf_makeMassPlot(const TString& name, const TString& title,
                       TH1D* h, std::vector<TCanvas*>& canvases,
                       const TString& pngPath, Bool_t logy)
{
    h->SetName(name);
    h->SetTitle(title);
    h->SetLineColor(kBlack);
    h->SetLineWidth(2);
    h->SetStats(0);
    h->GetXaxis()->SetTitle("m_{#gamma#gamma} (GeV/c^{2})");
    h->GetYaxis()->SetTitle("Pairs");

    TCanvas* c = new TCanvas(name + "_canvas", name, 800, 600);
    c->SetGrid();
    gStyle->SetOptStat(0);
    if (logy) {
        c->SetLogy();
        h->SetMinimum(0.5);
    }
    h->Draw("HIST");

    Double_t ymax = h->GetMaximum();
    Double_t yline = logy ? std::pow(10.0, std::log10(ymax) * 0.45) : ymax * 0.75;

    TLine* lPi0 = new TLine(imf_mPi0, logy ? h->GetMinimum() : 0.0, imf_mPi0, yline);
    lPi0->SetLineColor(kBlue);
    lPi0->SetLineStyle(2);
    lPi0->SetLineWidth(2);
    lPi0->Draw();

    TLine* lEta = new TLine(imf_mEta, logy ? h->GetMinimum() : 0.0, imf_mEta, yline);
    lEta->SetLineColor(kRed);
    lEta->SetLineStyle(2);
    lEta->SetLineWidth(2);
    lEta->Draw();

    TLatex* latex = new TLatex();
    latex->SetNDC();
    latex->SetTextSize(0.035);
    latex->SetTextFont(42);
    latex->SetTextColor(kBlue);
    latex->DrawLatex(0.16, 0.86, Form("m_{#pi^{0}} = %.3f", imf_mPi0));
    latex->SetTextColor(kRed);
    latex->DrawLatex(0.16, 0.81, Form("m_{#eta} = %.3f", imf_mEta));

    c->Update();
    c->SaveAs(pngPath);
    canvases.push_back(c);
    std::cout << "Saved " << pngPath << "  (entries = " << h->GetEntries()
              << ")" << std::endl;
    return h;
}

/* Draw one 1D histogram (energy / eta) and save it as a PNG. logx/logy select
   the axis scales. Returns the histogram (owned by ROOT). */
TH1D* imf_makeHistPlot(const TString& name, const TString& title,
                       const TString& xTitle, const TString& yTitle,
                       TH1D* h, std::vector<TCanvas*>& canvases,
                       const TString& pngPath, Bool_t logx, Bool_t logy)
{
    h->SetName(name);
    h->SetTitle(title);
    h->SetLineColor(kBlack);
    h->SetLineWidth(2);
    h->SetStats(0);
    h->GetXaxis()->SetTitle(xTitle);
    h->GetYaxis()->SetTitle(yTitle);

    TCanvas* c = new TCanvas(name + "_canvas", name, 800, 600);
    c->SetGrid();
    gStyle->SetOptStat(0);
    if (logx) c->SetLogx();
    if (logy) {
        c->SetLogy();
        if (h->GetMinimum() <= 0.0) h->SetMinimum(0.5);
    }
    h->Draw("HIST");
    c->Update();
    c->SaveAs(pngPath);
    canvases.push_back(c);
    std::cout << "Saved " << pngPath << "  (entries = " << h->GetEntries()
              << ")" << std::endl;
    return h;
}

/* ============================================================================
 * Main macro
 * ==========================================================================*/

void InvariantMassFilter(
    const TString& inFile = "spdroot_mephi/dataset_labeled/minbias/StandardLabelDataset.root",
    const TString& outDir = "spdroot_mephi/GlobalFilterResults/InvMassFilterResults",
    Int_t    maxEvents = -1,
    Int_t    nSteps    = 300,
    Double_t dMmax     = 0.30)
{
    /* ------------------------------- input ---------------------------------- */

    TFile* fin = TFile::Open(inFile, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: cannot open input file: " << inFile << std::endl;
        return;
    }

    TTree* tClusters = (TTree*)fin->Get("clusters");
    if (!tClusters) {
        std::cerr << "ERROR: no 'clusters' tree in " << inFile << std::endl;
        delete fin;
        return;
    }
    if (!tClusters->GetBranch("label")) {
        std::cerr << "ERROR: 'clusters' has no 'label' branch; input must be a "
                  << "MarkedDataset from LabelFilterRawDataset.C" << std::endl;
        delete fin;
        return;
    }

    Int_t    cl_runId = 0, cl_eventId = 0, cl_clusterId = 0, cl_label = 0;
    Int_t    cl_fileId = -1;           /* set only when the input has file_id */
    Double_t cl_energy = 0, cl_eta = 0, cl_phi = 0;

    if (tClusters->GetBranch("file_id")) tClusters->SetBranchAddress("file_id", &cl_fileId);
    tClusters->SetBranchAddress("run_id", &cl_runId);
    tClusters->SetBranchAddress("event_id", &cl_eventId);
    tClusters->SetBranchAddress("cluster_id", &cl_clusterId);
    tClusters->SetBranchAddress("energy", &cl_energy);
    tClusters->SetBranchAddress("eta", &cl_eta);
    tClusters->SetBranchAddress("phi", &cl_phi);
    tClusters->SetBranchAddress("label", &cl_label);

    /* ------------------------------ read + group ----------------------------- */

    std::vector<ImfCluster> cl;
    cl.reserve((size_t)tClusters->GetEntries());

    /* Key = ((file_id << 32) | run_id, event_id): a merged dataset restarts
       run/event numbering in every file, so file_id must be part of the key,
       otherwise clusters of unrelated events are paired together. */
    std::map<std::pair<Long64_t, Int_t>, std::vector<size_t> > eventMap;

    Long64_t nClu = tClusters->GetEntries();
    Int_t eventCount = 0;
    std::pair<Long64_t, Int_t> lastEventKey(-1, -1);
    Long64_t readClusters = 0;

    for (Long64_t ic = 0; ic < nClu; ++ic) {
        tClusters->GetEntry(ic);

        std::pair<Long64_t, Int_t> evKey(
            ((Long64_t)cl_fileId << 32) | (Long64_t)(cl_runId & 0xffffffff),
            cl_eventId);
        if (evKey != lastEventKey) {
            eventCount++;
            lastEventKey = evKey;
            if (maxEvents > 0 && eventCount > maxEvents) break;
        }

        ImfCluster c;
        c.fileId    = cl_fileId;
        c.runId     = cl_runId;
        c.eventId   = cl_eventId;
        c.clusterId = cl_clusterId;
        c.label     = cl_label;
        c.energy    = cl_energy;
        c.eta       = cl_eta;
        c.phi       = cl_phi;

        Double_t coshEta = std::cosh(c.eta);
        Double_t sinPhi  = std::sin(c.phi);
        Double_t cosPhi  = std::cos(c.phi);
        c.ux = (coshEta != 0.0) ? cosPhi / coshEta : 0.0;
        c.uy = (coshEta != 0.0) ? sinPhi / coshEta : 0.0;
        c.uz = std::tanh(c.eta);

        cl.push_back(c);
        readClusters++;
    }

    for (size_t i = 0; i < cl.size(); ++i)
        eventMap[std::make_pair(((Long64_t)cl[i].fileId << 32) |
                                (Long64_t)(cl[i].runId & 0xffffffff),
                                cl[i].eventId)].push_back(i);

    /* The input is fully loaded into memory; close it now so the histograms,
       graphs and canvases created below are NOT registered in the input file's
       directory. Otherwise closing the file at the end of the macro would
       delete those objects and leave the canvases empty in interactive mode. */
    delete fin;
    fin = 0;

    /* ------------------------------- metrics -------------------------------- */

    Long64_t nSignal = 0, nBkgAll = 0, nPi0 = 0, nEta = 0;
    for (size_t i = 0; i < cl.size(); ++i) {
        Int_t l = cl[i].label;
        if (imf_isSignal(l)) nSignal++;
        else                 nBkgAll++;
        if (imf_isPi0(l)) nPi0++;
        if (imf_isEta(l)) nEta++;
    }

    /* per-cluster closest invariant-mass distance to the targets */
    const Double_t kInf = std::numeric_limits<Double_t>::max();
    std::vector<Double_t> minDmPi0(cl.size(), kInf);
    std::vector<Double_t> minDmEta(cl.size(), kInf);

    Long64_t nPairs = 0;
    Int_t    nSingleClusterEvents = 0;

    for (std::map<std::pair<Long64_t, Int_t>, std::vector<size_t> >::const_iterator ev =
             eventMap.begin(); ev != eventMap.end(); ++ev) {
        const std::vector<size_t>& idx = ev->second;
        Int_t n = (Int_t)idx.size();
        if (n < 2) { nSingleClusterEvents++; continue; }

        for (Int_t a = 0; a < n; ++a) {
            for (Int_t b = a + 1; b < n; ++b) {
                size_t i = idx[a];
                size_t j = idx[b];

                Double_t cosTheta = cl[i].ux * cl[j].ux +
                                    cl[i].uy * cl[j].uy +
                                    cl[i].uz * cl[j].uz;
                if (cosTheta >  1.0) cosTheta =  1.0;
                if (cosTheta < -1.0) cosTheta = -1.0;

                Double_t m2 = 2.0 * cl[i].energy * cl[j].energy *
                              (1.0 - cosTheta);
                if (m2 < 0.0) m2 = 0.0;
                Double_t m = std::sqrt(m2);

                Double_t dmPi0 = std::fabs(m - imf_mPi0);
                Double_t dmEta = std::fabs(m - imf_mEta);

                if (dmPi0 < minDmPi0[i]) minDmPi0[i] = dmPi0;
                if (dmPi0 < minDmPi0[j]) minDmPi0[j] = dmPi0;
                if (dmEta < minDmEta[i]) minDmEta[i] = dmEta;
                if (dmEta < minDmEta[j]) minDmEta[j] = dmEta;

                nPairs++;
            }
        }
    }

    /* ------------------------------ ROC scan -------------------------------- */

    if (nSteps < 2) nSteps = 2;

    std::vector<Double_t> dM;
    std::vector<Double_t> sigEffAll, bkgRejAll;
    std::vector<Double_t> sigEffPi0, bkgRejPi0;
    std::vector<Double_t> sigEffEta, bkgRejEta;

    for (Int_t s = 0; s < nSteps; ++s) {
        Double_t cut = dMmax * s / (Double_t)(nSteps - 1);

        Long64_t sigPassAll = 0, bkgPassAll = 0;
        Long64_t sigPassPi0 = 0, bkgPassPi0 = 0;
        Long64_t sigPassEta = 0, bkgPassEta = 0;

        for (size_t i = 0; i < cl.size(); ++i) {
            Int_t l = cl[i].label;
            Bool_t rejAll = (minDmPi0[i] < cut) || (minDmEta[i] < cut);
            Bool_t rejPi0 = (minDmPi0[i] < cut);
            Bool_t rejEta = (minDmEta[i] < cut);

            if (imf_isSignal(l)) {
                if (!rejAll) sigPassAll++;
                if (!rejPi0) sigPassPi0++;
                if (!rejEta) sigPassEta++;
            } else {
                if (!rejAll) bkgPassAll++;
            }
            if (imf_isPi0(l) && !rejPi0) bkgPassPi0++;
            if (imf_isEta(l) && !rejEta) bkgPassEta++;
        }

        Double_t sAll = (nSignal > 0) ? (Double_t)sigPassAll / nSignal : 0.0;
        Double_t rAll = (nBkgAll > 0)
                        ? 1.0 - (Double_t)bkgPassAll / nBkgAll : 0.0;
        Double_t sPi0 = (nSignal > 0) ? (Double_t)sigPassPi0 / nSignal : 0.0;
        Double_t rPi0 = (nPi0 > 0) ? 1.0 - (Double_t)bkgPassPi0 / nPi0 : 0.0;
        Double_t sEta = (nSignal > 0) ? (Double_t)sigPassEta / nSignal : 0.0;
        Double_t rEta = (nEta > 0) ? 1.0 - (Double_t)bkgPassEta / nEta : 0.0;

        dM.push_back(cut);
        sigEffAll.push_back(sAll);   bkgRejAll.push_back(rAll);
        sigEffPi0.push_back(sPi0);   bkgRejPi0.push_back(rPi0);
        sigEffEta.push_back(sEta);   bkgRejEta.push_back(rEta);
    }

    /* --------------------- cluster kinematics histograms --------------------- */

    TH1D* hEnergyAll = new TH1D("hEnergyAll", "Cluster energy (all clusters)",
                                imf_energyNbins, imf_energyMin, imf_energyMax);

    std::vector<Double_t> energyEdges(imf_energyLogNbins + 1);
    Double_t lE0 = std::log(imf_energyLogMin);
    Double_t lE1 = std::log(imf_energyLogMax);
    for (Int_t b = 0; b <= imf_energyLogNbins; ++b)
        energyEdges[b] = std::exp(lE0 + (lE1 - lE0) * b / imf_energyLogNbins);

    TH1D* hEnergyLog = new TH1D("hEnergyLog", "Cluster energy (all clusters)",
                                imf_energyLogNbins, energyEdges.data());
    TH1D* hEtaAll    = new TH1D("hEtaAll", "Cluster #eta (all clusters)",
                                imf_etaNbins, imf_etaMin, imf_etaMax);

    Double_t kEmin = 1e30, kEmax = -1e30, kTmin = 1e30, kTmax = -1e30;
    for (size_t i = 0; i < cl.size(); ++i) {
        hEnergyAll->Fill(cl[i].energy);
        hEnergyLog->Fill(cl[i].energy);
        hEtaAll->Fill(cl[i].eta);
        if (cl[i].energy < kEmin) kEmin = cl[i].energy;
        if (cl[i].energy > kEmax) kEmax = cl[i].energy;
        if (cl[i].eta    < kTmin) kTmin = cl[i].eta;
        if (cl[i].eta    > kTmax) kTmax = cl[i].eta;
    }

    /* --------------------------- diagnostic masses --------------------------- */

    TH1D* hMassAll = new TH1D("hMassAll", "All cluster pairs",
                              imf_massNbins, imf_massMin, imf_massMax);
    TH1D* hMassPi0 = new TH1D("hMassPi0",
                              "#pi^{0} pairs (both clusters #pi^{0} primary+secondary)",
                              imf_massNbins, imf_massMin, imf_massMax);
    TH1D* hMassEta = new TH1D("hMassEta",
                              "#eta pairs (both clusters #eta primary)",
                              imf_massNbins, imf_massMin, imf_massMax);

    Long64_t nMassAll = 0, nMassPi0 = 0, nMassEta = 0;

    for (std::map<std::pair<Long64_t, Int_t>, std::vector<size_t> >::const_iterator ev =
             eventMap.begin(); ev != eventMap.end(); ++ev) {
        const std::vector<size_t>& idx = ev->second;
        Int_t n = (Int_t)idx.size();
        if (n < 2) continue;
        for (Int_t a = 0; a < n; ++a) {
            for (Int_t b = a + 1; b < n; ++b) {
                size_t i = idx[a];
                size_t j = idx[b];
                Double_t cosTheta = cl[i].ux * cl[j].ux +
                                    cl[i].uy * cl[j].uy +
                                    cl[i].uz * cl[j].uz;
                if (cosTheta >  1.0) cosTheta =  1.0;
                if (cosTheta < -1.0) cosTheta = -1.0;
                Double_t m2 = 2.0 * cl[i].energy * cl[j].energy *
                              (1.0 - cosTheta);
                if (m2 < 0.0) m2 = 0.0;
                Double_t m = std::sqrt(m2);

                hMassAll->Fill(m);
                nMassAll++;
                if (imf_isPi0(cl[i].label) && imf_isPi0(cl[j].label)) {
                    hMassPi0->Fill(m);
                    nMassPi0++;
                }
                if (imf_isEta(cl[i].label) && imf_isEta(cl[j].label)) {
                    hMassEta->Fill(m);
                    nMassEta++;
                }
            }
        }
    }

    /* --------------------------------- plots --------------------------------- */

    std::vector<TCanvas*> canvases;

    TGraph* gAll = imf_makeRoc("roc_all_bkg",
        "All background;#epsilon_{#gamma} (Signal Efficiency);Background Rejection",
        sigEffAll, bkgRejAll, kBlack, canvases,
        imf_join(outDir, "mass_filter_roc_all_bkg.png"));

    TGraph* gPi0 = imf_makeRoc("roc_pi0",
        "#pi^{0} (primary+secondary, not merged);#epsilon_{#gamma} (Signal Efficiency);R_{#pi^{0}}",
        sigEffPi0, bkgRejPi0, kBlue, canvases,
        imf_join(outDir, "mass_filter_roc_pi0.png"));

    TGraph* gEta = imf_makeRoc("roc_eta",
        "#eta (primary);#epsilon_{#gamma} (Signal Efficiency);R_{#eta}",
        sigEffEta, bkgRejEta, kRed, canvases,
        imf_join(outDir, "mass_filter_roc_eta.png"));

    /* pair-mass distributions (linear + log-y) */
    imf_makeMassPlot("mass_all_pairs", "All cluster pairs", hMassAll, canvases,
                     imf_join(outDir, "mass_dist_all_pairs.png"), kFALSE);
    imf_makeMassPlot("mass_all_pairs_log", "All cluster pairs", hMassAll, canvases,
                     imf_join(outDir, "mass_dist_all_pairs_log.png"), kTRUE);

    imf_makeMassPlot("mass_pi0_pairs",
                     "#pi^{0} pairs (both clusters #pi^{0} primary+secondary)",
                     hMassPi0, canvases,
                     imf_join(outDir, "mass_dist_pi0_pairs.png"), kFALSE);
    imf_makeMassPlot("mass_pi0_pairs_log",
                     "#pi^{0} pairs (both clusters #pi^{0} primary+secondary)",
                     hMassPi0, canvases,
                     imf_join(outDir, "mass_dist_pi0_pairs_log.png"), kTRUE);

    imf_makeMassPlot("mass_eta_pairs", "#eta pairs (both clusters #eta primary)",
                     hMassEta, canvases,
                     imf_join(outDir, "mass_dist_eta_pairs.png"), kFALSE);
    imf_makeMassPlot("mass_eta_pairs_log", "#eta pairs (both clusters #eta primary)",
                     hMassEta, canvases,
                     imf_join(outDir, "mass_dist_eta_pairs_log.png"), kTRUE);

    /* cluster kinematics distributions (all clusters) */
    imf_makeHistPlot("energy_all", "Cluster energy (all clusters)",
                     "E (GeV)", "Clusters", hEnergyAll, canvases,
                     imf_join(outDir, "dist_energy_all.png"), kFALSE, kFALSE);
    imf_makeHistPlot("energy_all_log", "Cluster energy (all clusters)",
                     "E (GeV)", "Clusters", hEnergyLog, canvases,
                     imf_join(outDir, "dist_energy_all_log.png"), kTRUE, kTRUE);
    imf_makeHistPlot("eta_all", "Cluster #eta (all clusters)",
                     "#eta", "Clusters", hEtaAll, canvases,
                     imf_join(outDir, "dist_eta_all.png"), kFALSE, kFALSE);

    TFile* fout = TFile::Open(imf_join(outDir, "mass_filter_roc.root"), "RECREATE");
    if (fout && !fout->IsZombie()) {
        gAll->Write("roc_all_bkg");
        gPi0->Write("roc_pi0");
        gEta->Write("roc_eta");
        for (size_t i = 0; i < canvases.size(); ++i)
            canvases[i]->Write();
        hMassAll->Write("hMassAll");
        hMassPi0->Write("hMassPi0");
        hMassEta->Write("hMassEta");
        hEnergyAll->Write("hEnergyAll");
        hEnergyLog->Write("hEnergyLog");
        hEtaAll->Write("hEtaAll");
        fout->Close();
        std::cout << "Saved " << imf_join(outDir, "mass_filter_roc.root") << std::endl;
    } else {
        std::cerr << "ERROR: cannot create output ROOT file in " << outDir
                  << std::endl;
    }
    if (fout) delete fout;

    /* ---------------------------------- CSV ---------------------------------- */

    std::ofstream csv(imf_join(outDir, "mass_filter_roc.csv").Data());
    if (csv) {
        csv << "dM,sig_eff_all,bkg_rej_all,sig_eff_pi0,bkg_rej_pi0,"
            << "sig_eff_eta,bkg_rej_eta" << std::endl;
        csv << std::scientific;
        for (size_t i = 0; i < dM.size(); ++i) {
            csv << dM[i] << ","
                << sigEffAll[i] << "," << bkgRejAll[i] << ","
                << sigEffPi0[i] << "," << bkgRejPi0[i] << ","
                << sigEffEta[i] << "," << bkgRejEta[i] << std::endl;
        }
        csv.close();
        std::cout << "Saved " << imf_join(outDir, "mass_filter_roc.csv") << std::endl;
    } else {
        std::cerr << "ERROR: cannot create CSV in " << outDir << std::endl;
    }

    /* -------------------------------- report --------------------------------- */

    auto pct = [](Long64_t n, Long64_t tot) {
        return tot > 0 ? 100.0 * n / tot : 0.0;
    };

    Double_t aucAll = imf_auc(sigEffAll, bkgRejAll);
    Double_t aucPi0 = imf_auc(sigEffPi0, bkgRejPi0);
    Double_t aucEta = imf_auc(sigEffEta, bkgRejEta);

    std::cout << "\n=== InvariantMassFilter ===" << std::endl;
    std::cout << "Input:  " << inFile << std::endl;
    std::cout << "Output dir: " << outDir << std::endl;
    std::cout << "m_pi0 = " << imf_mPi0 << " GeV, m_eta = " << imf_mEta
              << " GeV" << std::endl;
    std::cout << "dM scan: 0 .. " << dMmax << " GeV in " << nSteps
              << " steps" << std::endl;

    std::cout << "\n--- Dataset ---" << std::endl;
    std::cout << "Clusters read:        " << readClusters << std::endl;
    std::cout << "Distinct events:      " << eventMap.size() << std::endl;
    std::cout << "Single-cluster events:" << nSingleClusterEvents << std::endl;
    std::cout << "Cluster pairs:        " << nPairs << std::endl;
    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Signal   gamma_primary (5): " << nSignal
              << " (" << pct(nSignal, readClusters) << "%)" << std::endl;
    std::cout << "Background all  (0-4,6):    " << nBkgAll
              << " (" << pct(nBkgAll, readClusters) << "%)" << std::endl;
    std::cout << "Background pi0  (2,3):      " << nPi0 << std::endl;
    std::cout << "Background eta  (4):        " << nEta << std::endl;
    std::cout << std::defaultfloat;

    std::cout << "\n=== ROC Scan ===" << std::endl;
    std::cout << std::setw(10) << "dM"
              << std::setw(12) << "eps_all"
              << std::setw(12) << "rej_all"
              << std::setw(12) << "eps_pi0"
              << std::setw(12) << "rej_pi0"
              << std::setw(12) << "eps_eta"
              << std::setw(12) << "rej_eta" << std::endl;
    std::cout << std::fixed << std::setprecision(4);
    for (size_t i = 0; i < dM.size(); ++i) {
        std::cout << std::setw(10) << dM[i]
                  << std::setw(12) << sigEffAll[i]
                  << std::setw(12) << bkgRejAll[i]
                  << std::setw(12) << sigEffPi0[i]
                  << std::setw(12) << bkgRejPi0[i]
                  << std::setw(12) << sigEffEta[i]
                  << std::setw(12) << bkgRejEta[i] << std::endl;
    }
    std::cout << std::defaultfloat;

    std::cout << "\n=== AUC ===" << std::endl;
    std::cout << "all-bkg: " << aucAll << std::endl;
    std::cout << "pi0    : " << aucPi0 << std::endl;
    std::cout << "eta    : " << aucEta << std::endl;

    const Double_t targets[3] = {0.9, 0.8, 0.5};
    std::cout << "\n=== Working points (nearest signal efficiency) ===" << std::endl;
    for (Int_t t = 0; t < 3; ++t) {
        size_t bestAll = 0, bestPi0 = 0, bestEta = 0;
        Double_t dAll = 1e30, dPi0 = 1e30, dEta = 1e30;
        for (size_t i = 0; i < dM.size(); ++i) {
            if (std::fabs(sigEffAll[i] - targets[t]) < dAll) {
                dAll = std::fabs(sigEffAll[i] - targets[t]); bestAll = i;
            }
            if (std::fabs(sigEffPi0[i] - targets[t]) < dPi0) {
                dPi0 = std::fabs(sigEffPi0[i] - targets[t]); bestPi0 = i;
            }
            if (std::fabs(sigEffEta[i] - targets[t]) < dEta) {
                dEta = std::fabs(sigEffEta[i] - targets[t]); bestEta = i;
            }
        }
        std::cout << std::fixed << std::setprecision(4);
        std::cout << Form("eps~%.2f  all: dM=%.4f eps=%.4f rej=%.4f | "
                          "pi0: dM=%.4f eps=%.4f rej=%.4f | "
                          "eta: dM=%.4f eps=%.4f rej=%.4f",
                          targets[t],
                          dM[bestAll], sigEffAll[bestAll], bkgRejAll[bestAll],
                          dM[bestPi0], sigEffPi0[bestPi0], bkgRejPi0[bestPi0],
                          dM[bestEta], sigEffEta[bestEta], bkgRejEta[bestEta])
                  << std::endl;
        std::cout << std::defaultfloat;
    }

    /* ----------------------- cluster kinematics report --------------------- */

    Double_t medProb[1] = {0.5}, medE[1], medT[1];
    hEnergyAll->GetQuantiles(1, medE, medProb);
    hEtaAll->GetQuantiles(1, medT, medProb);
    std::cout << "\n=== Cluster kinematics (all clusters) ===" << std::endl;
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "N:            " << (Long64_t)hEnergyAll->GetEntries()
              << std::endl;
    std::cout << "energy (GeV): mean=" << hEnergyAll->GetMean()
              << " rms=" << hEnergyAll->GetRMS()
              << " min=" << kEmin << " max=" << kEmax
              << " median=" << medE[0] << std::endl;
    std::cout << "eta:          mean=" << hEtaAll->GetMean()
              << " rms=" << hEtaAll->GetRMS()
              << " min=" << kTmin << " max=" << kTmax
              << " median=" << medT[0] << std::endl;
    std::cout << std::defaultfloat;

    /* ------------------------- pair-mass report ---------------------------- */

    std::cout << "\n=== Pair-mass histograms ===" << std::endl;
    std::cout << "All pairs:            " << nMassAll << std::endl;
    std::cout << "pi0 pairs (both 2/3): " << nMassPi0 << std::endl;
    std::cout << "eta pairs (both 4):   " << nMassEta << std::endl;
    std::cout << std::fixed << std::setprecision(0);
    std::cout << "  all: entries near m_pi0 [0.11,0.16] = "
              << hMassAll->Integral(hMassAll->FindBin(0.11),
                                    hMassAll->FindBin(0.16))
              << ", near m_eta [0.52,0.58] = "
              << hMassAll->Integral(hMassAll->FindBin(0.52),
                                    hMassAll->FindBin(0.58)) << std::endl;
    std::cout << "  pi0: entries near m_pi0 [0.11,0.16] = "
              << hMassPi0->Integral(hMassPi0->FindBin(0.11),
                                    hMassPi0->FindBin(0.16))
              << ", near m_eta [0.52,0.58] = "
              << hMassPi0->Integral(hMassPi0->FindBin(0.52),
                                    hMassPi0->FindBin(0.58)) << std::endl;
    std::cout << "  eta: entries near m_pi0 [0.11,0.16] = "
              << hMassEta->Integral(hMassEta->FindBin(0.11),
                                    hMassEta->FindBin(0.16))
              << ", near m_eta [0.52,0.58] = "
              << hMassEta->Integral(hMassEta->FindBin(0.52),
                                    hMassEta->FindBin(0.58)) << std::endl;
    std::cout << std::defaultfloat;
}
