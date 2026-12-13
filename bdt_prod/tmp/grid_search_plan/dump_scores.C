// dump_scores.C — convert runs/<tag>/fold0/scores.root into a plain CSV that is
// safe to commit to git and easy to plot.
//
//   root -n -l -b -q 'dump_scores.C+("runs/<tag>/fold0/scores.root","best/scores.csv")'
//
// Columns: score,weight,label,classId,eta,phi,clusterPt,n_cells
// (kinematic columns are present only if the trainer wrote them as spectators;
//  otherwise they stay empty/zero).

#include "TFile.h"
#include "TTree.h"
#include <cstdio>

int dump_scores(const char* inFile, const char* outCsv = "scores.csv")
{
    TFile* f = TFile::Open(inFile, "READ");
    if (!f || f->IsZombie()) { std::fprintf(stderr, "dump_scores: cannot open %s\n", inFile); return 1; }
    TTree* t = (TTree*)f->Get("scores");
    if (!t) { std::fprintf(stderr, "dump_scores: no 'scores' tree in %s\n", inFile); f->Close(); return 1; }

    Double_t score = 0, w = 0, eta = 0, phi = 0, pt = 0;
    Int_t lbl = 0, cls = 0, nc = 0;
    t->SetBranchAddress("score", &score);
    t->SetBranchAddress("weight", &w);
    t->SetBranchAddress("label", &lbl);
    t->SetBranchAddress("classId", &cls);
    const bool hasEta = t->GetBranch("eta") != nullptr;
    const bool hasPhi = t->GetBranch("phi") != nullptr;
    const bool hasPt  = t->GetBranch("clusterPt") != nullptr;
    const bool hasNc  = t->GetBranch("n_cells") != nullptr;
    if (hasEta) t->SetBranchAddress("eta", &eta);
    if (hasPhi) t->SetBranchAddress("phi", &phi);
    if (hasPt)  t->SetBranchAddress("clusterPt", &pt);
    if (hasNc)  t->SetBranchAddress("n_cells", &nc);

    std::FILE* o = std::fopen(outCsv, "w");
    if (!o) { std::fprintf(stderr, "dump_scores: cannot write %s\n", outCsv); f->Close(); return 1; }
    std::fprintf(o, "score,weight,label,classId,eta,phi,clusterPt,n_cells\n");

    const Long64_t n = t->GetEntries();
    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);
        std::fprintf(o, "%.8g,%.8g,%d,%d,%.6f,%.6f,%.6f,%d\n",
                     score, w, lbl, cls, eta, phi, pt, nc);
    }
    std::fclose(o);
    std::printf("dump_scores: %lld rows -> %s\n", (long long)n, outCsv);
    f->Close();
    return 0;
}
