//______________________________________________________________________________
// Reco2RawDatasetFullMCTree.C
//
// Same input as Reco2RawDataset.C (RECO DST with MCEvent., MCParticles,
// EcalMCHits, RCEcalClusters, MCEcalClustersInfo), same cluster selection and
// the same 'clusters' / 'cells' output, but the 'mcparts' tree is NOT the
// collapsed fData forest.  For every accepted cluster the macro takes the
// particles that really contributed (SpdEcalClusterMCInfo::fData entries; the
// energy nodes are those with last_state == 3 and edep != 0) and walks up the
// TRUE MC mother chain (SpdMCParticle::GetMotherId()) in MCParticles, adding
// every ancestor that the cluster-info maker omitted (e.g. the pi0 in
// K_S0 -> pi0 -> gamma, the e+/e- in gamma -> e+e- -> gamma_brem) and keeps
// climbing up to the parton.  Quarks/gluons/systems are never stored.
//
// The climb has deliberately NO stop at generation 0.  Because partons are
// never written, "the mother is absent from the cluster rows" then means
// exactly one thing: the row is the first hadron produced by hadronisation,
// i.e. the particle that came straight out of a parton / the primary
// interaction.  That is the definition of a forest root used by
// LabelFilterRawDataset.C and by the tree viewer.  Stopping at generation 0
// used to cut chains like f2(2203) -> rho -> ... in the middle and left rows
// whose mother exists in the event but was not written for the cluster
// (701 such rows in the minbias sample: false roots for the labeller).
//
// The resulting forest is rebuilt by matching motherid to another row's
// mcuniqueid (within one cluster).
//
// mcparts schema (superset of Reco2RawDataset.C):
//   run_id, event_id, cluster_id, file_id
//   first_state, last_state : from fData; -1 for ancestors that are not in fData
//   pdg, generation, edep   : edep = 0 for ancestors that are not in fData
//   mcuniqueid              : global MC particle id
//   motherid                : TRUE global MC mother id (MCParticles) for every
//                             row.  For a root it is still the true id of the
//                             unseen parton mother (>= 0); a row is a root
//                             because that id is not present among the cluster
//                             rows, not because motherid is -1.  motherid < 0
//                             means "no MC mother at all" (beam/primary).
//   fdata_motherid          : local fData parent id (the collapsed link), -1
//   in_fdata, is_contributor: flags (is_contributor = last_state==3 && edep!=0)
//   state_known             : 1 = row from fData (first/last state are real),
//                             0 = ancestor added from MCParticles
//                             (first_state = last_state = -1)
//   depth                   : distance from the cluster forest root (0 = root)
//   start_x/y/z, start_px/py/pz, start_E, start_t, vproc, vmodule
//
// Labelling (see LabelFilterRawDataset.C) is purely topological: an ENERGY row
// is edep != 0, a ROOT is a row whose mother is not written in the cluster,
// primary classes (1/2/4/5) require the candidate itself to be a root, and the
// charge test and the strict exclusivity are evaluated over the energy rows
// only.  Ancestry rows (edep == 0) are transparent.  Consequences on the
// minbias sample: class 0 stays at the charged-contributor count, resonance-fed
// pi0 (omega -> pi0 gamma, Delta -> pi0 N, K* -> pi0 K, eta' -> pi0 gamma ...)
// lands in pi0_secondary, and gamma_primary is 0 because every generation-1
// photon has a hadron mother and therefore is not a root.
//
// Multi-cycle input: a production file can hold several cycles of the 'spdsim'
// tree (the output was opened for writing more than once).  By default only the
// highest cycle is read - it is the complete write (4000 events in the minbias
// example, while ;62 holds 3968 entries of the same stream).  Set
// f2r_useAllCycles = kTRUE to read every cycle, e.g. for a real concatenation of
// sub-files.  The cycles may duplicate events: in the minbias file the union of
// ;62 and ;63 gives 7968 event entries but exactly the same 3407 clustered
// events as ;63 alone.
//
// Caveat: the state regions (0..3) are a property of the cluster MC info, not
// of MCParticles, so ancestors absent from fData carry first_state = last_state
// = -1 and state_known = 0.
//
// Run (cwd macro/):
//   root -l -b -q 'spdroot_mephi/Reco2RawDatasetFullMCTree.C()'
//   root -l -b -q 'spdroot_mephi/Reco2RawDatasetFullMCTree.C("in.root","out.root",100,kFALSE,kTRUE)'
//   root -l -b -q 'spdroot_mephi/Reco2RawDatasetFullMCTree.C("in.root","out.root",-1,kFALSE,kFALSE,7)'
//______________________________________________________________________________

#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <vector>
#include <map>
#include <set>
#include <algorithm>

#include <TSystem.h>
#include <TString.h>
#include <TFile.h>
#include <TTree.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TVector3.h>

#include "FairFileSource.h"
#include "SpdMCDataIterator.h"
#include "SpdEcalRCCluster.h"
#include "SpdEcalClusterMCInfo.h"
#include "SpdEcalMCHit.h"
#include "SpdMCParticle.h"
#include "SpdMCEvent.h"

/* ============================================================================
 * Editable switches
 * ==========================================================================*/

Int_t  f2r_debugPrintLimit = 20;   /* clusters dumped in debug mode */

/* Accepted leading PDGs (as in Reco2RawDataset.C). */
std::vector<Int_t> f2r_targetPdg = { 22, 111 };

/* Same non-critical filters as Reco2RawDataset.C, so that the cluster set
   (and therefore cluster_id numbering) matches its output exactly. */
Bool_t f2r_filterParticles = kTRUE;
Bool_t f2r_filterPdg       = kFALSE;
Bool_t f2r_filterEnergy    = kTRUE;

/* True-tree switches.
 *
 * The climb goes from every contributor up to the parton and partons are never
 * stored (f2r_skipPartons), so the top row of every cluster tree is the first
 * hadron produced by hadronisation (the particle that came straight out of a
 * parton).  Therefore "the mother is absent from the cluster rows" means
 * exactly "the mother is a parton": that is the root definition used by
 * LabelFilterRawDataset.C and by the tree viewer.
 *
 * There is deliberately NO stop at generation 0: such a stop cut e.g.
 * f2(2203) -> rho chains in the middle and produced 701 rows in the minbias
 * sample whose mother exists in the event but was not written for the cluster
 * (false roots for the labeller). */
Bool_t f2r_skipPartons       = kTRUE;  /* never store quarks/gluons/systems          */
Int_t  f2r_maxDepth          = 50;     /* hard guard against broken chains          */

/* Read every 'spdsim' cycle of the input file, not only the highest one.
 *
 * A production file can contain several cycles of the 'spdsim' tree: the output
 * was opened for writing more than once.  The minbias example RECO DST has
 *   ;62 - 3968 entries, written 06:06:41
 *   ;63 - 4000 entries, written 06:08:52
 * Standard ROOT reads only the highest cycle (;63 -> 4000 events), which is the
 * default here.
 *
 * CAUTION: the cycles are NOT necessarily disjoint.  In that same file ;62 is a
 * partial earlier write of the SAME event stream: reading both passes 7968
 * event entries, but only 6786 distinct (run, event) pairs survive and 3379 of
 * them have an identical cluster signature - the union equals exactly the 3407
 * events of the ;63-only run.  Enable this switch only when you know that the
 * cycles hold different events (a true concatenation of sub-files). */
Bool_t f2r_useAllCycles      = kFALSE; /* kTRUE = read every 'spdsim' cycle        */

/* ============================================================================
 * Helpers
 * ==========================================================================*/

Bool_t f2r_isPartonOrSystem(Int_t pdg)
{
    Int_t a = (pdg < 0) ? -pdg : pdg;
    if (a >= 1 && a <= 6)  return kTRUE;      /* quarks                    */
    if (a == 21 || a == 9) return kTRUE;      /* gluon                     */
    if (a >= 81 && a <= 100) return kTRUE;    /* PYTHIA systems/strings    */
    if (a >= 1101 && a < 6000 &&
        (a % 1000 == 101 || a % 1000 == 103)) return kTRUE;  /* diquarks   */
    return kFALSE;
}

std::string f2r_pdgName(Int_t pdg)
{
    TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
    if (p && p->GetName() && p->GetName()[0]) return std::string(p->GetName());
    return std::string(Form("pdg_%d", pdg));
}

/* ROOT file may contain several cycles of the 'spdsim' tree (the output was
   opened for writing more than once).  TFile::Get() returns the highest cycle
   only, so the other cycles have to be added to the input chain explicitly -
   but only when f2r_useAllCycles is set, because the cycles may duplicate
   events.  Returns the cycle numbers in ascending order; when 'entries' is
   given it is filled with the number of entries of each cycle. */
std::vector<Int_t> f2r_treeCycles(const TString& file,
                                  std::vector<Long64_t>* entries = 0)
{
    std::vector<Int_t> cycles;
    if (entries) entries->clear();

    TFile* f = TFile::Open(file, "READ");
    if (!f || f->IsZombie()) {
        if (f) delete f;
        return cycles;
    }

    std::vector<std::pair<Int_t, Long64_t> > found;
    TIter next(f->GetListOfKeys());
    TKey* key = 0;
    while ((key = (TKey*)next())) {
        if (TString(key->GetName()) != "spdsim") continue;
        Long64_t n = -1;
        TObject* obj = key->ReadObj();
        TTree* t = dynamic_cast<TTree*>(obj);
        if (t) n = t->GetEntries();
        found.push_back(std::make_pair(key->GetCycle(), n));
    }

    f->Close();
    delete f;

    std::sort(found.begin(), found.end());
    for (size_t i = 0; i < found.size(); ++i) {
        cycles.push_back(found[i].first);
        if (entries) entries->push_back(found[i].second);
    }
    return cycles;
}

/* SpdMCDataIterator subclass giving access to the protected FairFileSource. */
class SpdMCDataIteratorAllCycles : public SpdMCDataIterator {
public:
    void AddCycleFile(const TString& file, Int_t cycle)
    {
        if (!fSource) return;

        TChain* chain = fSource->GetInChain();
        if (!chain) return;

        chain->AddFile(Form("%s/spdsim;%d", file.Data(), cycle));
        fNEvents = (Int_t)chain->GetEntries();
        fNFiles  = 2;            /* makes NextEvent() renumber event_id */
        GenerateRunId();
    }
};

struct F2rNode {
    Int_t    id, motherTrue, treeMother, fdataMother, pdg, gen, fs, ls, vproc, vmod;
    Double_t edep, x, y, z, px, py, pz, energy, time;
    Bool_t   inFdata, isContrib;

    F2rNode()
        : id(-1), motherTrue(-1), treeMother(-1), fdataMother(-1), pdg(0), gen(-1),
          fs(-1), ls(-1), vproc(0), vmod(0), edep(0),
          x(0), y(0), z(0), px(0), py(0), pz(0), energy(0), time(0),
          inFdata(kFALSE), isContrib(kFALSE) {}
};

/* Copy the MCParticles part of a node; fData fields are set by the caller. */
void f2r_copyMC(const SpdMCParticle* p, F2rNode& n)
{
    if (!p) return;
    n.id         = p->GetId();
    n.motherTrue = p->GetMotherId();
    n.pdg        = p->GetPdgCode();
    n.gen        = p->GetGeneration();
    n.vproc      = p->GetVProcess();
    n.vmod       = p->GetVModule();
    TVector3 pos = p->GetStartPos();
    TVector3 mom = p->GetStartMom();
    n.x = pos.X(); n.y = pos.Y(); n.z = pos.Z();
    n.px = mom.X(); n.py = mom.Y(); n.pz = mom.Z();
    n.energy = p->GetStartEnergy();
    n.time   = p->GetStartTime();
}

/* Indented dump of one true chain (used in debug mode). */
void f2r_printNode(const F2rNode& n, Int_t depth)
{
    std::cout << std::string(4 * depth, ' ') << "- " << f2r_pdgName(n.pdg)
              << " [pdg=" << n.pdg << ", gen=" << n.gen
              << ", states=" << n.fs << "," << n.ls
              << ", edep=" << n.edep
              << ", mc=" << n.id << ", mother=" << n.motherTrue
              << (n.inFdata ? ", fdata" : ", ADDED")
              << (n.isContrib ? ", contributor" : "")
              << "]" << std::endl;
}

/* ============================================================================
 * Main macro
 * ==========================================================================*/

void Reco2RawDatasetFullMCTree(
    const TString& inFile = "rucio/r.MC2025_S2.minbias-P8-spdroot4174-dev.27GeV-UU.PROD2025-020.RECO.1.011230.root",
    const TString& outFile = "spdroot_mephi/dataset_raw_hits_data/minbias_raw_detailed/testminbias_fullmc.root",
    Int_t  maxEvents = -1,
    Bool_t append    = kFALSE,
    Bool_t debug     = kFALSE,
    Int_t  fileId    = 0)
{
    /* ------------------------------ output ---------------------------------- */

    TFile* fout = 0;
    TTree* tClusters = 0;
    TTree* tCells = 0;
    TTree* tMCParts = 0;

    Int_t    cl_runId = 0, cl_eventId = 0, cl_clusterId = 0, cl_fileId = 0;
    Int_t    cl_nCells = 0;
    Double_t cl_energy = 0, cl_eta = 0, cl_phi = 0, cl_noise = 0;
    std::vector<int>* cl_pdgS0 = 0;
    std::vector<int>* cl_pdgS1 = 0;
    std::vector<int>* cl_pdgS2 = 0;

    Int_t    ce_runId = 0, ce_eventId = 0, ce_clusterId = 0, ce_fileId = 0;
    Int_t    ce_cellId = 0;
    Int_t    ce_part = -1;
    Double_t ce_energy = 0, ce_eta = 0, ce_phi = 0, ce_x = 0, ce_y = 0, ce_z = 0;

    Int_t    mp_runId = 0, mp_eventId = 0, mp_clusterId = 0, mp_fileId = 0;
    Int_t    mp_firstState = -1, mp_lastState = -1, mp_pdg = 0, mp_generation = -1;
    Double_t mp_edep = 0;
    Int_t    mp_mcUniqueId = -1, mp_motherId = -1, mp_fdataMotherId = -1;
    Int_t    mp_inFdata = 0, mp_isContrib = 0, mp_stateKnown = 0, mp_depth = 0;
    Double_t mp_x = 0, mp_y = 0, mp_z = 0;
    Double_t mp_px = 0, mp_py = 0, mp_pz = 0, mp_energy = 0, mp_time = 0;
    Int_t    mp_vproc = 0, mp_vmod = 0;

    int clusterIdSeq = 0;

    if (!debug) {
        if (append && !gSystem->AccessPathName(outFile)) {
            fout = TFile::Open(outFile, "UPDATE");
        } else {
            fout = TFile::Open(outFile, "RECREATE");
        }
        if (!fout || fout->IsZombie()) {
            std::cerr << "ERROR: cannot open output ROOT file: " << outFile
                      << std::endl;
            return;
        }

        tClusters = (TTree*)fout->Get("clusters");
        if (tClusters) {
            tClusters->SetBranchAddress("run_id",     &cl_runId);
            tClusters->SetBranchAddress("event_id",   &cl_eventId);
            tClusters->SetBranchAddress("cluster_id", &cl_clusterId);
            if (tClusters->GetBranch("file_id"))
                tClusters->SetBranchAddress("file_id", &cl_fileId);
            tClusters->SetBranchAddress("energy",     &cl_energy);
            tClusters->SetBranchAddress("eta",        &cl_eta);
            tClusters->SetBranchAddress("phi",        &cl_phi);
            tClusters->SetBranchAddress("n_cells",    &cl_nCells);
            tClusters->SetBranchAddress("noise_edep", &cl_noise);
            tClusters->SetBranchAddress("pdg_s0",     &cl_pdgS0);
            tClusters->SetBranchAddress("pdg_s1",     &cl_pdgS1);
            tClusters->SetBranchAddress("pdg_s2",     &cl_pdgS2);
            if (tClusters->GetEntries() > 0)
                clusterIdSeq = (int)tClusters->GetMaximum("cluster_id") + 1;
        } else {
            tClusters = new TTree("clusters", "ECAL clusters (full MC truth)");
            tClusters->Branch("run_id",     &cl_runId,     "run_id/I");
            tClusters->Branch("event_id",   &cl_eventId,   "event_id/I");
            tClusters->Branch("cluster_id", &cl_clusterId, "cluster_id/I");
            tClusters->Branch("file_id",    &cl_fileId,    "file_id/I");
            tClusters->Branch("energy",     &cl_energy,    "energy/D");
            tClusters->Branch("eta",        &cl_eta,       "eta/D");
            tClusters->Branch("phi",        &cl_phi,       "phi/D");
            tClusters->Branch("n_cells",    &cl_nCells,    "n_cells/I");
            tClusters->Branch("noise_edep", &cl_noise,     "noise_edep/D");
            tClusters->Branch("pdg_s0", &cl_pdgS0);
            tClusters->Branch("pdg_s1", &cl_pdgS1);
            tClusters->Branch("pdg_s2", &cl_pdgS2);
        }
        if (!cl_pdgS0) cl_pdgS0 = new std::vector<int>();
        if (!cl_pdgS1) cl_pdgS1 = new std::vector<int>();
        if (!cl_pdgS2) cl_pdgS2 = new std::vector<int>();

        tCells = (TTree*)fout->Get("cells");
        if (tCells) {
            tCells->SetBranchAddress("run_id",     &ce_runId);
            tCells->SetBranchAddress("event_id",   &ce_eventId);
            tCells->SetBranchAddress("cluster_id", &ce_clusterId);
            if (tCells->GetBranch("file_id"))
                tCells->SetBranchAddress("file_id", &ce_fileId);
            tCells->SetBranchAddress("cell_id",    &ce_cellId);
            tCells->SetBranchAddress("energy",     &ce_energy);
            tCells->SetBranchAddress("eta",        &ce_eta);
            tCells->SetBranchAddress("phi",        &ce_phi);
            tCells->SetBranchAddress("x",          &ce_x);
            tCells->SetBranchAddress("y",          &ce_y);
            tCells->SetBranchAddress("z",          &ce_z);
            tCells->SetBranchAddress("part",       &ce_part);
        } else {
            tCells = new TTree("cells", "ECAL cluster cells");
            tCells->Branch("run_id",     &ce_runId,     "run_id/I");
            tCells->Branch("event_id",   &ce_eventId,   "event_id/I");
            tCells->Branch("cluster_id", &ce_clusterId, "cluster_id/I");
            tCells->Branch("file_id",    &ce_fileId,    "file_id/I");
            tCells->Branch("cell_id",    &ce_cellId,    "cell_id/I");
            tCells->Branch("energy",     &ce_energy,    "energy/D");
            tCells->Branch("eta",        &ce_eta,       "eta/D");
            tCells->Branch("phi",        &ce_phi,       "phi/D");
            tCells->Branch("x",          &ce_x,         "x/D");
            tCells->Branch("y",          &ce_y,         "y/D");
            tCells->Branch("z",          &ce_z,         "z/D");
            tCells->Branch("part",       &ce_part,      "part/I");
        }

        tMCParts = (TTree*)fout->Get("mcparts");
        if (tMCParts) {
            std::cerr << "ERROR: output already has an 'mcparts' tree; "
                         "use a fresh file (append=kFALSE)" << std::endl;
            fout->Close();
            delete fout;
            return;
        }
        tMCParts = new TTree("mcparts",
                             "cluster MC particles (full true chains)");
        tMCParts->Branch("run_id",     &mp_runId,     "run_id/I");
        tMCParts->Branch("event_id",   &mp_eventId,   "event_id/I");
        tMCParts->Branch("cluster_id", &mp_clusterId, "cluster_id/I");
        tMCParts->Branch("file_id",    &mp_fileId,    "file_id/I");
        tMCParts->Branch("first_state", &mp_firstState, "first_state/I");
        tMCParts->Branch("last_state",  &mp_lastState,  "last_state/I");
        tMCParts->Branch("pdg",        &mp_pdg,        "pdg/I");
        tMCParts->Branch("generation", &mp_generation, "generation/I");
        tMCParts->Branch("edep",       &mp_edep,       "edep/D");
        tMCParts->Branch("mcuniqueid", &mp_mcUniqueId, "mcuniqueid/I");
        tMCParts->Branch("motherid",   &mp_motherId,   "motherid/I");
        tMCParts->Branch("fdata_motherid", &mp_fdataMotherId, "fdata_motherid/I");
        tMCParts->Branch("in_fdata",   &mp_inFdata,    "in_fdata/I");
        tMCParts->Branch("is_contributor", &mp_isContrib, "is_contributor/I");
        tMCParts->Branch("state_known", &mp_stateKnown, "state_known/I");
        tMCParts->Branch("depth",      &mp_depth,      "depth/I");
        tMCParts->Branch("start_x",    &mp_x,          "start_x/D");
        tMCParts->Branch("start_y",    &mp_y,          "start_y/D");
        tMCParts->Branch("start_z",    &mp_z,          "start_z/D");
        tMCParts->Branch("start_px",   &mp_px,         "start_px/D");
        tMCParts->Branch("start_py",   &mp_py,         "start_py/D");
        tMCParts->Branch("start_pz",   &mp_pz,         "start_pz/D");
        tMCParts->Branch("start_E",    &mp_energy,     "start_E/D");
        tMCParts->Branch("start_t",    &mp_time,       "start_t/D");
        tMCParts->Branch("vproc",      &mp_vproc,      "vproc/I");
        tMCParts->Branch("vmodule",    &mp_vmod,       "vmodule/I");
    }

    /* ------------------------------ iterator -------------------------------- */

    SpdMCDataIteratorAllCycles* IT = new SpdMCDataIteratorAllCycles();
    IT->AddSourceFile(inFile);
    IT->ActivateBranch("MCEvent.");
    IT->ActivateBranch("MCParticles");
    IT->ActivateBranch("EcalMCHits");
    IT->ActivateBranch("RCEcalClusters");
    IT->ActivateBranch("MCEcalClustersInfo");
    IT->Init();

    /* Init() opened the highest 'spdsim' cycle.  Report the cycles that are
       present; add the lower ones only on request (they may duplicate events). */
    std::vector<Long64_t> treeEntries;
    std::vector<Int_t> treeCycles = f2r_treeCycles(inFile, &treeEntries);
    if (treeCycles.size() > 1) {
        std::cout << "Input contains " << treeCycles.size()
                  << " 'spdsim' cycles:" << std::endl;
        for (size_t ic = 0; ic < treeCycles.size(); ++ic)
            std::cout << "  ;" << treeCycles[ic] << "  "
                      << ((ic < treeEntries.size()) ? treeEntries[ic] : (Long64_t)-1)
                      << " entries" << std::endl;
        if (f2r_useAllCycles) {
            for (size_t ic = 0; ic + 1 < treeCycles.size(); ++ic) {
                std::cout << "  add cycle " << treeCycles[ic] << std::endl;
                IT->AddCycleFile(inFile, treeCycles[ic]);
            }
        } else {
            std::cout << "  reading the highest cycle only; set "
                         "f2r_useAllCycles = kTRUE to read all of them "
                         "(cycles may duplicate events)" << std::endl;
        }
    }
    IT->Reset();

    const SpdMCEvent* Event_ = IT->GetEvent();
    const TClonesArray* Particles_ = IT->GetParticles();
    const TClonesArray* EcalHits_ = IT->GetEcalHits();
    const TClonesArray* EcalClustersRC_ = IT->GetEcalClustersRC();
    const TClonesArray* EcalClustersMCInfo_ = IT->GetEcalClustersMCInfo();

    /* ------------------------------ counters -------------------------------- */

    Long64_t g_clustersSeen = 0, g_nullRC = 0, g_nullMCInfo = 0;
    Long64_t g_zeroParticles = 0, g_invalidId = 0, g_nullParticle = 0;
    Long64_t g_rejParticles = 0, g_rejPdg = 0, g_rejEnergy = 0;
    Long64_t g_clusters = 0, g_rows = 0, g_rowsFdata = 0, g_rowsExtra = 0;
    Long64_t g_clustersWithExtra = 0;
    Long64_t g_partonStop = 0, g_missingMother = 0;
    Long64_t g_cycles = 0, g_depthStop = 0, g_cutMother = 0;
    Long64_t g_events = 0;
    Int_t    g_maxDepth = 0;

    int debugClustersPrinted = 0;
    int eventCount = 0;

    /* ------------------------------- main loop ------------------------------ */

    while (IT->NextEvent()) {
        if (maxEvents > 0 && eventCount >= maxEvents) break;
        ++eventCount;
        ++g_events;

        Int_t runId = IT->GetRunId();
        Int_t eventId = Event_ ? Event_->GetEventId() : -1;

        for (int icl = 0; icl < EcalClustersRC_->GetEntriesFast(); ++icl) {
            ++g_clustersSeen;

            SpdEcalRCCluster* rcCluster = (SpdEcalRCCluster*)EcalClustersRC_->At(icl);
            if (!rcCluster) { ++g_nullRC; continue; }

            Int_t clusterMCInfoId = rcCluster->GetInfoId();
            SpdEcalClusterMCInfo* clusterMCInfo =
                (SpdEcalClusterMCInfo*)EcalClustersMCInfo_->At(clusterMCInfoId);
            if (!clusterMCInfo) { ++g_nullMCInfo; continue; }

            Int_t nParticles = clusterMCInfo->GetNParticles();

            Bool_t badZeroParticles = (nParticles == 0);
            if (badZeroParticles) ++g_zeroParticles;

            Int_t mcParticleId = (nParticles > 0) ? clusterMCInfo->GetParticleId() : -1;
            Bool_t badInvalidId = (nParticles > 0 && mcParticleId == -1);
            if (badInvalidId) ++g_invalidId;

            SpdMCParticle* mcParticle = 0;
            if (mcParticleId >= 0 && Particles_)
                mcParticle = (SpdMCParticle*)Particles_->At(mcParticleId);
            Bool_t badNullParticle = (nParticles > 0 && mcParticleId >= 0 && !mcParticle);
            if (badNullParticle) ++g_nullParticle;

            Bool_t badNoLeading = (badZeroParticles || badInvalidId || badNullParticle);
            Int_t pdg = mcParticle ? mcParticle->GetPdgCode() : 0;
            Bool_t hasLeading = (mcParticle != 0);
            Bool_t pdgOk = hasLeading &&
                (std::find(f2r_targetPdg.begin(), f2r_targetPdg.end(), pdg) !=
                 f2r_targetPdg.end());
            Bool_t badWrongPdg = (hasLeading && !pdgOk);

            Bool_t rejectedByParticles = (f2r_filterParticles && badNoLeading);
            Bool_t rejectedByPdg = (!rejectedByParticles && f2r_filterPdg && badWrongPdg);
            if (rejectedByParticles) ++g_rejParticles;
            else if (rejectedByPdg) ++g_rejPdg;

            if (rejectedByParticles || rejectedByPdg) continue;

            /* cluster energy (sum of cell energies), needed by the energy filter */
            const std::vector<Int_t>& eIds = rcCluster->GetCells();
            double sumE = 0.0;
            for (size_t ih = 0; ih < eIds.size(); ++ih) {
                SpdEcalMCHit* h = (SpdEcalMCHit*)EcalHits_->At(eIds[ih]);
                if (h) sumE += h->GetEnergy();
            }
            if (sumE <= 0 && f2r_filterEnergy) { ++g_rejEnergy; continue; }

            int clusterId = clusterIdSeq++;
            Bool_t detailed = (debug && debugClustersPrinted < f2r_debugPrintLimit);

            /* ------------------- fData nodes + true ancestors ------------------ */

            std::map<Int_t, F2rNode> nodes;
            std::vector<Int_t> fdataIds;

            if (cl_pdgS0) cl_pdgS0->clear();
            if (cl_pdgS1) cl_pdgS1->clear();
            if (cl_pdgS2) cl_pdgS2->clear();

            for (Int_t ip = 0; ip < nParticles; ++ip) {
                Int_t id = clusterMCInfo->GetParticleId(ip);
                Int_t fs = clusterMCInfo->GetParticleFirstState(ip);
                Int_t ls = clusterMCInfo->GetParticleLastState(ip);
                Int_t ppdg = clusterMCInfo->GetParticlePdg(ip);
                Double_t edep = clusterMCInfo->GetParticleEdep(ip);
                Int_t locMid = clusterMCInfo->GetParticleLocalMotherId(ip);

                if (cl_pdgS0 && fs == 0) cl_pdgS0->push_back(ppdg);
                else if (cl_pdgS1 && fs == 1) cl_pdgS1->push_back(ppdg);
                else if (cl_pdgS2 && fs == 2) cl_pdgS2->push_back(ppdg);

                if (nodes.find(id) != nodes.end()) continue;

                F2rNode n;
                n.id = id;
                n.fs = fs;
                n.ls = ls;
                n.pdg = ppdg;
                n.edep = edep;
                n.inFdata = kTRUE;
                n.isContrib = (ls == 3 && edep != 0.0);
                n.fdataMother = (locMid >= 0 && locMid < nParticles)
                                ? clusterMCInfo->GetParticleId(locMid) : -1;

                SpdMCParticle* p = 0;
                if (id >= 0 && Particles_ && id < Particles_->GetEntriesFast())
                    p = (SpdMCParticle*)Particles_->At(id);
                if (p) {
                    f2r_copyMC(p, n);
                    /* fData wins for the state/edep/fdata-link fields */
                    n.fs = fs; n.ls = ls; n.edep = edep;
                    n.fdataMother = (locMid >= 0 && locMid < nParticles)
                                    ? clusterMCInfo->GetParticleId(locMid) : -1;
                    n.inFdata = kTRUE;
                    n.isContrib = (ls == 3 && edep != 0.0);
                } else {
                    n.motherTrue = n.fdataMother;   /* fall back to the local link */
                    ++g_missingMother;
                }

                nodes[id] = n;
                fdataIds.push_back(id);
            }

            /* walk up the true mother chain of every fData particle */
            for (size_t s = 0; s < fdataIds.size(); ++s) {
                Int_t cur = fdataIds[s];
                Int_t guard = 0;
                Bool_t hitGuard = kFALSE;
                std::set<Int_t> seen;
                while (kTRUE) {
                    if (guard++ >= f2r_maxDepth) { hitGuard = kTRUE; break; }
                    if (!seen.insert(cur).second) { ++g_cycles; break; }
                    std::map<Int_t, F2rNode>::iterator itn = nodes.find(cur);
                    if (itn == nodes.end()) break;
                    F2rNode& cn = itn->second;
                    Int_t mid = cn.motherTrue;
                    if (mid < 0) break;
                    SpdMCParticle* mp = 0;
                    if (Particles_ && mid < Particles_->GetEntriesFast())
                        mp = (SpdMCParticle*)Particles_->At(mid);
                    if (!mp) { ++g_missingMother; break; }
                    if (f2r_skipPartons && f2r_isPartonOrSystem(mp->GetPdgCode())) {
                        ++g_partonStop; break;
                    }
                    if (nodes.find(mid) == nodes.end()) {
                        F2rNode an;
                        f2r_copyMC(mp, an);
                        nodes[mid] = an;
                    }
                    cur = mid;
                }
                if (hitGuard) ++g_depthStop;
            }

            /* close the forest: a mother outside the emitted set becomes a root */
            for (std::map<Int_t, F2rNode>::iterator itc = nodes.begin();
                 itc != nodes.end(); ++itc) {
                Int_t m0 = itc->second.motherTrue;
                itc->second.treeMother =
                    (m0 >= 0 && nodes.find(m0) != nodes.end()) ? m0 : -1;
                if (m0 >= 0 && itc->second.treeMother < 0) ++g_cutMother;
            }

            /* ------------------------- emission order ------------------------ */

            std::map<Int_t, std::vector<Int_t> > kids;
            std::vector<Int_t> roots;
            for (std::map<Int_t, F2rNode>::iterator it = nodes.begin();
                 it != nodes.end(); ++it) {
                Int_t id = it->first;
                Int_t m = it->second.treeMother;
                std::map<Int_t, F2rNode>::iterator im =
                    (m >= 0) ? nodes.find(m) : nodes.end();
                if (m < 0 || im == nodes.end() || m == id) roots.push_back(id);
                else kids[m].push_back(id);
            }
            std::sort(roots.begin(), roots.end());
            for (std::map<Int_t, std::vector<Int_t> >::iterator it = kids.begin();
                 it != kids.end(); ++it)
                std::sort(it->second.begin(), it->second.end());

            std::vector<std::pair<Int_t, Int_t> > order;   /* (id, depth) */
            std::set<Int_t> emitted;
            std::vector<std::pair<Int_t, Int_t> > dfs;
            for (Int_t r = (Int_t)roots.size() - 1; r >= 0; --r)
                dfs.push_back(std::make_pair(roots[r], 0));

            while (!dfs.empty()) {
                std::pair<Int_t, Int_t> top = dfs.back();
                dfs.pop_back();
                Int_t id = top.first;
                Int_t depth = top.second;
                if (!emitted.insert(id).second) continue;
                order.push_back(top);
                std::map<Int_t, std::vector<Int_t> >::iterator ik = kids.find(id);
                if (ik == kids.end()) continue;
                for (Int_t k = (Int_t)ik->second.size() - 1; k >= 0; --k)
                    dfs.push_back(std::make_pair(ik->second[k], depth + 1));
            }
            for (std::map<Int_t, F2rNode>::iterator it = nodes.begin();
                 it != nodes.end(); ++it)
                if (!emitted.count(it->first)) order.push_back(std::make_pair(it->first, 0));

            /* ------------------------------ mcparts -------------------------- */

            Long64_t extraBefore = g_rowsExtra;
            for (size_t oi = 0; oi < order.size(); ++oi) {
                std::map<Int_t, F2rNode>::iterator itn = nodes.find(order[oi].first);
                if (itn == nodes.end()) continue;
                F2rNode& n = itn->second;

                mp_runId = runId;
                mp_eventId = eventId;
                mp_clusterId = clusterId;
                mp_fileId = fileId;
                mp_firstState = n.fs;
                mp_lastState = n.ls;
                mp_pdg = n.pdg;
                mp_generation = n.gen;
                mp_edep = n.edep;
                mp_mcUniqueId = n.id;
                mp_motherId = n.motherTrue;
                mp_fdataMotherId = n.fdataMother;
                mp_inFdata = n.inFdata ? 1 : 0;
                mp_isContrib = n.isContrib ? 1 : 0;
                mp_stateKnown = n.inFdata ? 1 : 0;
                mp_depth = order[oi].second;
                mp_x = n.x; mp_y = n.y; mp_z = n.z;
                mp_px = n.px; mp_py = n.py; mp_pz = n.pz;
                mp_energy = n.energy; mp_time = n.time;
                mp_vproc = n.vproc; mp_vmod = n.vmod;

                if (!debug) tMCParts->Fill();
                ++g_rows;
                if (n.inFdata) ++g_rowsFdata; else ++g_rowsExtra;
                if (order[oi].second > g_maxDepth) g_maxDepth = order[oi].second;
            }
            if (g_rowsExtra > extraBefore) ++g_clustersWithExtra;

            /* -------------------------------- cells -------------------------- */

            Int_t nCells = (Int_t)eIds.size();
            double sumEta = 0.0, sumCosPhi = 0.0, sumSinPhi = 0.0;
            for (Int_t i = 0; i < nCells; ++i) {
                SpdEcalMCHit* hit = (SpdEcalMCHit*)EcalHits_->At(eIds[i]);
                if (!hit) continue;
                TVector3 pos = hit->GetPosition();
                double energy = hit->GetEnergy();
                int part = hit->IsBarrelHit() ? 0 : (hit->IsEndcapHit() ? 1 : -1);
                sumEta += energy * pos.Eta();
                sumCosPhi += energy * std::cos(pos.Phi());
                sumSinPhi += energy * std::sin(pos.Phi());

                if (!debug) {
                    ce_runId = runId;
                    ce_eventId = eventId;
                    ce_clusterId = clusterId;
                    ce_fileId = fileId;
                    ce_cellId = i;
                    ce_energy = energy;
                    ce_eta = pos.Eta();
                    ce_phi = pos.Phi();
                    ce_x = pos.X(); ce_y = pos.Y(); ce_z = pos.Z();
                    ce_part = part;
                    tCells->Fill();
                }
            }

            /* ------------------------------ clusters ------------------------- */

            double clusterEta = (sumE > 0) ? (sumEta / sumE) : 0.0;
            double clusterPhi = (sumE > 0) ? std::atan2(sumSinPhi, sumCosPhi) : 0.0;

            if (!debug) {
                cl_runId = runId;
                cl_eventId = eventId;
                cl_clusterId = clusterId;
                cl_fileId = fileId;
                cl_energy = sumE;
                cl_eta = clusterEta;
                cl_phi = clusterPhi;
                cl_nCells = nCells;
                cl_noise = clusterMCInfo->GetNoiseEdep();
                tClusters->Fill();
            }
            ++g_clusters;

            /* -------------------------------- debug -------------------------- */

            if (detailed) {
                std::cout << "[CLUSTER] run=" << runId << " event=" << eventId
                          << " cluster=" << clusterId
                          << " E=" << sumE << " n_cells=" << nCells
                          << " n_fdata=" << nParticles
                          << " n_nodes=" << nodes.size() << std::endl;
                std::cout << "  true tree (" << order.size() << " nodes, "
                          << (order.size() - fdataIds.size()) << " added):"
                          << std::endl;
                for (size_t oi = 0; oi < order.size(); ++oi) {
                    std::map<Int_t, F2rNode>::iterator itn = nodes.find(order[oi].first);
                    if (itn == nodes.end()) continue;
                    f2r_printNode(itn->second, order[oi].second);
                }
                ++debugClustersPrinted;
            }
        }
    }

    /* ------------------------------ finalize -------------------------------- */

    if (fout) {
        fout->cd();
        tMCParts->Write();
        tClusters->Write();
        tCells->Write();
        fout->Close();
        std::cout << "Output file: " << outFile << std::endl;
        delete fout;
        fout = 0;
    }

    std::cout << "\n=== Reco2RawDatasetFullMCTree ===" << std::endl;
    std::cout << "Input:  " << inFile << std::endl;
    if (debug) std::cout << "Output: (debug run: no file written)" << std::endl;
    else       std::cout << "Output: " << outFile << std::endl;
    std::cout << "Events processed:        " << g_events << std::endl;
    std::cout << "Clusters seen/kept:      " << g_clustersSeen << " / "
              << g_clusters << std::endl;
    std::cout << "mcparts rows:            " << g_rows
              << "  (in fData: " << g_rowsFdata
              << ", added ancestors: " << g_rowsExtra << ")" << std::endl;
    std::cout << "Clusters with added nodes: " << g_clustersWithExtra
              << " (" << (g_clusters ? 100.0 * g_clustersWithExtra / g_clusters : 0.0)
              << "%)" << std::endl;
    std::cout << "Max depth:               " << g_maxDepth << std::endl;
    std::cout << "Rejections: null RC " << g_nullRC
              << ", null MCInfo " << g_nullMCInfo
              << ", particles " << g_rejParticles
              << ", pdg " << g_rejPdg
              << ", energy " << g_rejEnergy << std::endl;
    std::cout << "Warnings: missing MCParticle " << g_missingMother
              << ", parton stop " << g_partonStop
              << ", mother outside cluster " << g_cutMother
              << ", cycles " << g_cycles
              << ", depth guard " << g_depthStop << std::endl;
    std::cout << "Rows per cluster:        "
              << (g_clusters ? (double)g_rows / g_clusters : 0.0) << std::endl;
}
