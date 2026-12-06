//______________________________________________________________________________
// LabelFilterRawDataset.C
//
// Reads a RawDataset.root produced by Reco2RawDataset.C (mcparts must carry the
// mcuniqueid / motherid branches), optionally drops clusters below an energy
// threshold, and writes a MarkedDataset.root in which the clusters tree has two
// extra branches:
//
//   label       : Int_t class code
//   label_name  : string class name
//
// cells and mcparts are copied for the surviving (passing) clusters only.
//
// Energy filter: controlled by the useEnergyFilter (default kTRUE) and
// minEnergy (default 1.0 GeV) arguments. A cluster passes when
// !useEnergyFilter || (cluster.energy > minEnergy). The filter is applied
// BEFORE classification and BEFORE every statistic, so all counters in the
// report (class tallies, warnings, 'other' reaction-tree block) refer to
// passing clusters only. Filtered clusters are reported separately.
//
// The per-cluster class is derived only from the cluster's mcparts rows
// (joined on run_id,event_id,cluster_id) using the parent links
// motherid -> mcuniqueid to rebuild the reaction forest.
//
// Energy nodes: D_C = { rows with last_state == 3 && edep != 0 }.  The edep
// that structural ancestors (last_state 1/2) receive by propagation is NOT
// treated as an energy deposit.  A node "has branch energy" if it or any of
// its descendants in the cluster forest is in D_C.
//
// Charge is read from TDatabasePDG::Charge(pdg) when the particle is
// registered there. For PDG nuclear codes (+-10LZZZAAAI, e.g. 1000010020
// deuteron, 1000020040 He-4) that TDatabasePDG does not know, the atomic
// number Z is parsed from the code and the ion is treated as charged
// (charge = sign(pdg) * Z). A genuinely unknown non-nuclear PDG is treated as
// neutral and tallied in the report.
//
// Topology: how the reaction tree of a cluster is computed
//
//   Every cluster owns a set of mcparts rows (run_id, event_id, cluster_id).
//
//   energy row     : a row with edep != 0 (isEnergyRow). These are the particles
//                    that really put energy into the cluster. They come from
//                    SpdEcalClusterMCInfo.fData (Reco2RawDataset.C).
//   energy node    : a row with last_state == 3 && edep != 0 (isEnergy). Used
//                    for branch-energy checks and classes 3/5.
//   ancestry row   : a row with edep == 0. These were added by
//                    Reco2RawDatasetFullMCTree.C while climbing
//                    MCParticles::GetMotherId() (state_known = 0). They carry
//                    tree structure only and are transparent for energy
//                    exclusivity, but their charge is still considered by class 0.
//   mother / child : row.motherid is the GLOBAL MC id of the mother; a row is
//                    attached as a child to the row with mcuniqueid == motherid
//                    when that row belongs to the same cluster.
//   root           : a row whose mother is NOT written in the cluster. The
//                    full-MC builder climbs from every contributor up to the
//                    parton and never stores partons (f2r_skipPartons), so an
//                    absent mother means exactly one thing: the particle is the
//                    first hadron produced by hadronisation, i.e. the particle
//                    that came straight out of a parton / the primary
//                    interaction. motherid < 0 means "no MC mother at all"
//                    (beam or primary particle). Verified on minbias: 0 of the
//                    95 483 such links point to a particle that exists
//                    elsewhere in the event.
//   depositor      : a row with last_state == 3 and edep != 0 (the particle that
//                    actually reached the calorimeter). Used only to answer
//                    "does this branch contain energy".
//
//   primary / prompt particle : the particle itself is a root.
//   secondary particle        : the particle has a mother row in the cluster.
//
// Classes, numbered in the order of the checks (first match wins):
//
//   0 pi0_primary_merged           : root pi0, nE >= 2 (branch-energy photon
//                                    children), energy-exclusivity.
//   1 pi0_primary                  : root pi0, nE == 1, energy-exclusivity.
//   2 pi0_secondary                : non-root pi0 with exactly ONE direct photon
//                                    child that is an energy node (isEnergy);
//                                    the only last_state==3 rows allowed are this
//                                    pi0 and that photon. Other rows are ignored.
//   3 eta_primary                  : root eta, nE == 1, energy-exclusivity.
//   4 gamma_primary                : exactly one last_state==3 row; it is a
//                                    photon (isEnergy), and its mother is a
//                                    photon with generation == 0. The mother
//                                    need not be a root; state_known is not
//                                    checked.
//   5 antineutron                  : exactly ONE contributor
//                                    (last_state == 3 && edep != 0) and that
//                                    contributor is an antineutron (pdg -2112).
//                                    Ancestry rows are not contributors.
//   6 merged_clusters_besides_primpi0
//                                  : two or more contributors, i.e. several
//                                    particles merged into one cluster, and this
//                                    is not the primary merged pi0 (class 0).
//   7 contains_charged_particle_aw : any row (energy or ancestry) with non-zero
//                                    charge.
//   8 other                        : everything else
//
// Classes 0/1/3 use exclusivity over ENERGY rows only: ancestry rows
// (edep == 0) are transparent. nE is the number of direct photon children whose
// branch contains an energy node (last_state == 3 && edep != 0).
// A "contributor" is a row with last_state == 3 && edep != 0 (is_contributor in
// the dataset); the code 0..4 classes are unaffected by classes 5..7, but the
// charged class is now evaluated AFTER the pi0/eta/gamma and merged classes, so
// a cluster with a charged hadron and a pi0 signature is labelled by the pi0.
//______________________________________________________________________________

#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <algorithm>

#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TMath.h>

/* ============================================================================
 * Editable switches
 * ==========================================================================*/

/* Number of clusters printed in full in debug mode (<=0 disables). */
Int_t lrd_debugPrintLimit = 20;

/* Number of 'other' clusters whose reaction tree is dumped indented in debug
   mode (<=0 disables). */
Int_t lrd_debugOtherTreeDump = 10;

/* Number of distinct 'other' reaction-tree types listed in the tree-type table
   in debug mode (<=0 disables the tree-type table). */
Int_t lrd_debugOtherTreeTypeLimit = 30;

/* Additional state-aware tree-type table: the same canonical topologies, but
   every node also carries its first/last state, e.g.
   310[states=1,2](22[states=2,3]). The PDG-only table above is kept unchanged
   for backward-compatible counts. */
Bool_t lrd_debugOtherTreeStateTable   = kTRUE;
Bool_t lrd_debugOtherTreeStateSamples = kTRUE;
Int_t  lrd_debugOtherTreeStateLimit   = 30;

/* ============================================================================
 * Label codes
 * ==========================================================================*/

/* Label codes are numbered in the order of the checks (first match wins):
 *   0 pi0_primary_merged
 *   1 pi0_primary
 *   2 pi0_secondary
 *   3 eta_primary
 *   4 gamma_primary
 *   5 antineutron
 *   6 merged_clusters_besides_primpi0
 *   7 contains_charged_particle_aw
 *   8 other
 * The numbering changed with the introduction of the last two physics classes,
 * so labels produced by older versions of this macro are not comparable. */
enum LrdLabel {
    kLrdPi0Merged    = 0,
    kLrdPi0Primary   = 1,
    kLrdPi0Secondary = 2,
    kLrdEtaPrimary   = 3,
    kLrdGammaPrimary = 4,
    kLrdAntineutron  = 5,
    kLrdMergedOther  = 6,
    kLrdCharged      = 7,
    kLrdOther        = 8,
    kLrdNLabels      = 9
};

std::string lrd_labelName(Int_t code)
{
    switch (code) {
        case kLrdPi0Merged:    return "pi0_primary_merged";
        case kLrdPi0Primary:   return "pi0_primary";
        case kLrdPi0Secondary: return "pi0_secondary";
        case kLrdEtaPrimary:   return "eta_primary";
        case kLrdGammaPrimary: return "gamma_primary";
        case kLrdAntineutron:  return "antineutron";
        case kLrdMergedOther:  return "merged_clusters_besides_primpi0";
        case kLrdCharged:      return "contains_charged_particle_aw";
        default:               return "other";
    }
}

/* One mcparts row of a cluster (already joined). */
struct LrdRow {
    Int_t    mcId;
    Int_t    motherId;
    Int_t    pdg;
    Int_t    generation;
    Int_t    firstState;
    Int_t    lastState;
    Double_t edep;
};

/* Why a cluster ended up as 'other' (first matching category, debug only). */
enum LrdOtherReason {
    kOrZeroParticles    = 0,
    kOrNoCandidate      = 1,
    kOrSecondaryMerged  = 2,
    kOrPrimaryPi0Extra  = 3,
    kOrEtaExtraShape    = 4,
    kOrGammaBlocked     = 5,
    kOrUnknown          = 6,
    kOrNReasons         = 7
};

std::string lrd_reasonName(Int_t r)
{
    switch (r) {
        case kOrZeroParticles:   return "zero_particles";
        case kOrNoCandidate:     return "no_candidate";
        case kOrSecondaryMerged: return "secondary_merged_pi0";
        case kOrPrimaryPi0Extra: return "primary_pi0_extra";
        case kOrEtaExtraShape:   return "eta_extra_or_shape";
        case kOrGammaBlocked:    return "gamma_blocked";
        default:                 return "other_unknown";
    }
}

/* Per-cluster reaction-tree metrics, filled by lrd_classify for debug. */
struct LrdStats {
    Int_t reason;
    Int_t nNodes;
    Int_t nRoots;
    Int_t nEnergyNodes;
    Int_t nDepositors;      /* last_state == 3 */
    Int_t nAncestors;       /* last_state == 1 or 2 */
    Bool_t hasGen1Pi0;
    Bool_t hasGen2Pi0;
    Bool_t hasGen1Eta;
    Bool_t hasGen1GammaEnergy;
    Bool_t hasSecondaryMerged;
    Int_t  rootPdg[64];     /* pdg of root rows (capped) */
    Int_t  nRootPdg;

    LrdStats()
    {
        reason = kOrUnknown; nNodes = nRoots = nEnergyNodes = 0;
        nDepositors = nAncestors = 0;
        hasGen1Pi0 = hasGen2Pi0 = hasGen1Eta = hasGen1GammaEnergy = kFALSE;
        hasSecondaryMerged = kFALSE;
        nRootPdg = 0;
    }
};

/* ============================================================================
 * Helpers
 * ==========================================================================*/

/* Atomic number Z encoded in a PDG nuclear code (+-10LZZZAAAI); 0 if not an
   ion.  The 10-digit code is laid out as
       digits:  1 0 L Z Z Z A A A I
   so with a = |pdg|:  Z = (a/1e4)%1000, A = (a/10)%1000, I = a%10. */
Int_t lrd_nuclearZ(Int_t pdg)
{
    Int_t a = (pdg < 0) ? -pdg : pdg;
    if (a < 1000000000 || a >= 2000000000) return 0;
    Int_t Z = (a / 10000) % 1000;
    Int_t A = (a / 10) % 1000;
    if (Z <= 0 || A < Z) return 0;
    return Z;
}

/* Human-readable PDG name: TDatabasePDG, else nuclear-code fallback, else "?". */
std::string lrd_pdgName(Int_t pdg)
{
    TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
    if (p) return std::string(p->GetName());
    Int_t a = (pdg < 0) ? -pdg : pdg;
    Int_t Z = lrd_nuclearZ(pdg);
    if (Z > 0) {
        Int_t A = (a / 10) % 1000;
        return std::string(Form("ion(Z=%d,A=%d)", Z, A));
    }
    return "?";
}

/* Charge from PDG: TDatabasePDG first, then the PDG nuclear-code format for
   ions the database does not know (e.g. 1000010020 deuteron, 1000020040 He-4).
   Any non-zero charge -> charged. Genuinely unknown (non-nuclear) PDG -> neutral. */
Bool_t lrd_isCharged(Int_t pdg,
                     std::map<Int_t, Int_t>& cache,
                     std::map<Int_t, Long64_t>& unknown,
                     std::map<Int_t, Long64_t>& nuclearResolved)
{
    std::map<Int_t, Int_t>::iterator it = cache.find(pdg);
    if (it != cache.end()) return it->second != 0;

    TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
    Int_t c = 0;
    if (p) {
        c = (p->Charge() != 0.0) ? 1 : 0;
    } else if (lrd_nuclearZ(pdg) > 0) {
        c = 1;                       /* ion: charge = sign(pdg) * Z != 0 */
        nuclearResolved[pdg]++;
    } else {
        unknown[pdg]++;
    }
    cache[pdg] = c;
    return c != 0;
}

/* "node or any descendant is an energy node" (memoised, cycle-safe). */
Int_t lrd_branchEnergy(Int_t i,
                       const std::vector<std::vector<int> >& ch,
                       const std::vector<char>& isEnergy,
                       std::vector<Int_t>& memo,
                       std::vector<char>& state)
{
    if (state[i] == 2) return memo[i];
    if (state[i] == 1) return isEnergy[i] ? 1 : 0;   /* cycle back-edge */

    state[i] = 1;
    Int_t r = isEnergy[i] ? 1 : 0;
    for (size_t k = 0; k < ch[i].size(); ++k)
        if (lrd_branchEnergy(ch[i][k], ch, isEnergy, memo, state)) r = 1;
    memo[i] = r;
    state[i] = 2;
    return r;
}

/* Collect an indented text rendering of one cluster's reaction forest. */
void lrd_collectReactionTreeNode(const std::vector<LrdRow>& rows,
                                 const std::vector<std::vector<int> >& ch,
                                 Int_t locId, Int_t depth,
                                 std::vector<char>& visited,
                                 std::vector<std::string>& out)
{
    if (locId < 0 || locId >= (Int_t)rows.size()) return;
    if (visited[locId]) return;
    visited[locId] = 1;
    (void)ch;
    std::string line;
    for (Int_t d = 0; d < depth; ++d) line += "  ";
    line += std::string(Form("mc=%d pdg=%d name=%s mother=%d [states=%d,%d] g=%d edep=%g",
                             rows[locId].mcId, rows[locId].pdg,
                             lrd_pdgName(rows[locId].pdg).c_str(),
                             rows[locId].motherId,
                             rows[locId].firstState, rows[locId].lastState,
                             rows[locId].generation, rows[locId].edep));
    out.push_back(line);
}

void lrd_collectReactionTree(const std::vector<LrdRow>& rows,
                             Int_t clusterId,
                             std::vector<std::string>& out)
{
    Int_t n = (Int_t)rows.size();
    out.push_back(std::string(Form("[OTHER-TREE] cluster_id=%d n_particles=%d",
                                   clusterId, n)));
    if (n < 1) return;

    std::map<Int_t, Int_t> idxById;
    for (Int_t i = 0; i < n; ++i)
        if (idxById.find(rows[i].mcId) == idxById.end()) idxById[rows[i].mcId] = i;

    std::vector<std::vector<int> > ch(n);
    std::vector<Int_t> roots;
    for (Int_t i = 0; i < n; ++i) {
        Int_t mid = rows[i].motherId;
        std::map<Int_t, Int_t>::iterator it = (mid < 0) ? idxById.end() : idxById.find(mid);
        if (it == idxById.end() || it->second == i) roots.push_back(i);
        else ch[it->second].push_back(i);
    }

    std::vector<char> visited(n, 0);
    for (size_t r = 0; r < roots.size(); ++r)
        lrd_collectReactionTreeNode(rows, ch, roots[r], 1, visited, out);
    for (Int_t i = 0; i < n; ++i)
        if (!visited[i])
            lrd_collectReactionTreeNode(rows, ch, i, 1, visited, out);
}

/* Canonical 'other' reaction-tree type: a PDG-only isomorphism-invariant key
   plus a human-readable rendering that uses particle names.  Node order is
   normalised by sorting siblings and roots on their key, so permuted mc ids or
   row order yield the same type. */
struct LrdKey {
    std::string key;
    std::string display;
    std::string stateKey;
    std::string stateDisplay;
};

LrdKey lrd_canonToken(Int_t i,
                      const std::vector<LrdRow>& rows,
                      const std::vector<std::vector<int> >& ch,
                      std::vector<char>& state,
                      std::vector<LrdKey>& memo)
{
    if (state[i] == 2) return memo[i];
    if (state[i] == 1) {
        LrdKey c;
        c.key = c.display = c.stateKey = c.stateDisplay = "cyc";
        return c;
    }
    state[i] = 1;

    std::vector<LrdKey> kids;
    for (size_t k = 0; k < ch[i].size(); ++k)
        kids.push_back(lrd_canonToken(ch[i][k], rows, ch, state, memo));

    /* PDG-only key: keep the historical ordering (sort by PDG key) so the
       existing type counts do not change. */
    std::vector<LrdKey> kidsPdg = kids;
    std::sort(kidsPdg.begin(), kidsPdg.end(),
              [](const LrdKey& a, const LrdKey& b) {
                  if (a.key != b.key) return a.key < b.key;
                  return a.stateKey < b.stateKey;
              });

    /* State-aware key: sort by the full state-aware canonical key. */
    std::vector<LrdKey> kidsState = kids;
    std::sort(kidsState.begin(), kidsState.end(),
              [](const LrdKey& a, const LrdKey& b) {
                  if (a.stateKey != b.stateKey) return a.stateKey < b.stateKey;
                  return a.key < b.key;
              });

    std::string ck, cd, sk, sd;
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

    LrdKey res;
    res.key     = std::string(Form("%d(%s)", rows[i].pdg, ck.c_str()));
    res.display = std::string(Form("%s(%s)", lrd_pdgName(rows[i].pdg).c_str(), cd.c_str()));
    res.stateKey = std::string(Form("%d[states=%d,%d](%s)",
                                    rows[i].pdg, rows[i].firstState,
                                    rows[i].lastState, sk.c_str()));
    res.stateDisplay = std::string(Form("%s[states=%d,%d](%s)",
                                        lrd_pdgName(rows[i].pdg).c_str(),
                                        rows[i].firstState, rows[i].lastState,
                                        sd.c_str()));
    memo[i]  = res;
    state[i] = 2;
    return res;
}

LrdKey lrd_reactionKey(const std::vector<LrdRow>& rows)
{
    LrdKey res;
    res.key = res.display = res.stateKey = res.stateDisplay = "empty";
    Int_t n = (Int_t)rows.size();
    if (n < 1) return res;

    std::map<Int_t, Int_t> idxById;
    for (Int_t i = 0; i < n; ++i)
        if (idxById.find(rows[i].mcId) == idxById.end()) idxById[rows[i].mcId] = i;

    std::vector<std::vector<int> > ch(n);
    std::vector<Int_t> roots;
    for (Int_t i = 0; i < n; ++i) {
        Int_t mid = rows[i].motherId;
        std::map<Int_t, Int_t>::iterator it = (mid < 0) ? idxById.end() : idxById.find(mid);
        if (it == idxById.end() || it->second == i) roots.push_back(i);
        else ch[it->second].push_back(i);
    }

    std::vector<char>    state(n, 0);
    std::vector<LrdKey>  memo(n);
    for (Int_t i = 0; i < n; ++i)
        lrd_canonToken(i, rows, ch, state, memo);

    std::vector<LrdKey> rk, rkState;
    for (size_t r = 0; r < roots.size(); ++r) {
        rk.push_back(memo[roots[r]]);
        rkState.push_back(memo[roots[r]]);
    }
    std::sort(rk.begin(), rk.end(),
              [](const LrdKey& a, const LrdKey& b) {
                  if (a.key != b.key) return a.key < b.key;
                  return a.stateKey < b.stateKey;
              });
    std::sort(rkState.begin(), rkState.end(),
              [](const LrdKey& a, const LrdKey& b) {
                  if (a.stateKey != b.stateKey) return a.stateKey < b.stateKey;
                  return a.key < b.key;
              });

    res.key.clear();
    res.display.clear();
    for (size_t r = 0; r < rk.size(); ++r) {
        if (r) { res.key += "+"; res.display += "+"; }
        res.key += rk[r].key;
        res.display += rk[r].display;
    }
    res.stateKey.clear();
    res.stateDisplay.clear();
    for (size_t r = 0; r < rkState.size(); ++r) {
        if (r) { res.stateKey += "+"; res.stateDisplay += "+"; }
        res.stateKey += rkState[r].stateKey;
        res.stateDisplay += rkState[r].stateDisplay;
    }
    return res;
}

/* Classify one cluster given its mcparts rows.  When 'out' is non-null the
   reaction-tree metrics and the 'other' reason are filled (debug only). */
Int_t lrd_classify(const std::vector<LrdRow>& rows,
                   std::map<Int_t, Int_t>& chargeCache,
                   std::map<Int_t, Long64_t>& unknownPdg,
                   std::map<Int_t, Long64_t>& nuclearResolved,
                   Long64_t& nUnmatchedMother,
                   Long64_t& nDupId,
                   LrdStats* out = 0)
{
    Int_t n = (Int_t)rows.size();
    if (n == 0) {
        if (out) { out->nNodes = 0; out->reason = kOrZeroParticles; }
        return kLrdOther;
    }

    /* index rows by global MC id (first occurrence wins) */
    std::map<Int_t, Int_t> idxById;
    for (Int_t i = 0; i < n; ++i) {
        if (idxById.find(rows[i].mcId) != idxById.end()) { nDupId++; continue; }
        idxById[rows[i].mcId] = i;
    }

    /* children adjacency from motherid -> mcuniqueid */
    std::vector<std::vector<int> > ch(n);
    for (Int_t i = 0; i < n; ++i) {
        Int_t mid = rows[i].motherId;
        if (mid < 0) continue;
        std::map<Int_t, Int_t>::iterator it = idxById.find(mid);
        if (it == idxById.end()) { nUnmatchedMother++; continue; }
        Int_t m = it->second;
        if (m == i) continue;
        ch[m].push_back(i);
    }

    /* energy nodes: last_state == 3 and edep != 0 */
    std::vector<char> isEnergy(n, 0);
    for (Int_t i = 0; i < n; ++i)
        if (rows[i].lastState == 3 && rows[i].edep != 0.0) isEnergy[i] = 1;

    /* topology: an ENERGY row is a row with edep != 0 (a real contributor);
       a ROOT is a row whose mother is not written among the cluster rows, i.e.
       the first hadron produced by hadronisation (partons are never stored).
       Ancestry rows (edep == 0) are transparent for every class decision. */
    std::vector<char> isEnergyRow(n, 0);
    std::vector<char> isRoot(n, 0);
    for (Int_t i = 0; i < n; ++i) {
        if (rows[i].edep != 0.0) isEnergyRow[i] = 1;
        Bool_t root = kTRUE;
        Int_t mid = rows[i].motherId;
        if (mid >= 0) {
            std::map<Int_t, Int_t>::iterator it = idxById.find(mid);
            if (it != idxById.end() && it->second != i) root = kFALSE;
        }
        isRoot[i] = root ? 1 : 0;
    }

    /* branch-has-energy */
    std::vector<Int_t> memo(n, -1);
    std::vector<char> state(n, 0);
    for (Int_t i = 0; i < n; ++i)
        lrd_branchEnergy(i, ch, isEnergy, memo, state);

    /* reaction-tree shape metrics (debug) */
    if (out) {
        out->nNodes = n;
        for (Int_t i = 0; i < n; ++i) {
            if (isEnergy[i]) out->nEnergyNodes++;
            if (rows[i].lastState == 3) out->nDepositors++;
            else if (rows[i].lastState == 1 || rows[i].lastState == 2) out->nAncestors++;

            Int_t mid = rows[i].motherId;
            Bool_t isRoot = kTRUE;
            if (mid >= 0) {
                std::map<Int_t, Int_t>::iterator it = idxById.find(mid);
                if (it != idxById.end() && it->second != i) isRoot = kFALSE;
            }
            if (isRoot) {
                out->nRoots++;
                if (out->nRootPdg < 64) out->rootPdg[out->nRootPdg++] = rows[i].pdg;
            }
        }
    }

    /* priority 3: non-root pi0 with exactly one direct photon child that is an
       energy node; the only last_state==3 rows allowed are this pi0 and that
       photon. Other rows are ignored. */
    for (Int_t i = 0; i < n; ++i) {
        if (rows[i].pdg != 111 || isRoot[i]) continue;

        Int_t nPhotEnergy = 0;
        Int_t photIdx = -1;
        for (size_t k = 0; k < ch[i].size(); ++k) {
            Int_t c = ch[i][k];
            if (rows[c].pdg == 22 && isEnergy[c]) {
                ++nPhotEnergy;
                photIdx = c;
            }
        }
        if (nPhotEnergy != 1) continue;

        Bool_t onlyAllowed = kTRUE;
        for (Int_t r = 0; r < n; ++r) {
            if (rows[r].lastState == 3 && r != i && r != photIdx) {
                onlyAllowed = kFALSE;
                break;
            }
        }
        if (onlyAllowed) return kLrdPi0Secondary;
    }

    Bool_t hasPrimaryMerged   = kFALSE;  /* root pi0, >=2 energy photons, exclusive */
    Bool_t hasPrimarySingle   = kFALSE;  /* root pi0, 1 energy photon, exclusive   */
    Bool_t hasEtaPrimary      = kFALSE;  /* root eta, 1 energy photon, exclusive   */

    /* reason diagnostics (for 'other') */
    Bool_t hasSecondaryMerged = kFALSE;
    Bool_t sawRootPi0Phot = kFALSE, sawSecPi0Phot = kFALSE, sawRootEtaPhot = kFALSE;

    for (Int_t i = 0; i < n; ++i) {
        Int_t pdg = rows[i].pdg;

        /* direct photon children */
        std::vector<int> phot;
        for (size_t k = 0; k < ch[i].size(); ++k)
            if (rows[ch[i][k]].pdg == 22) phot.push_back(ch[i][k]);

        if (pdg == 22) {
            if (out && rows[i].generation == 1 && memo[i]) out->hasGen1GammaEnergy = kTRUE;
            continue;
        }

        if (pdg != 111 && pdg != 221) continue;

        if (out) {
            if (pdg == 111) {
                if (rows[i].generation == 1)      out->hasGen1Pi0 = kTRUE;
                else if (rows[i].generation > 1)  out->hasGen2Pi0 = kTRUE;
            } else { /* pdg == 221 */
                if (rows[i].generation == 1)      out->hasGen1Eta = kTRUE;
            }
        }

        Int_t nE = 0;
        for (size_t k = 0; k < phot.size(); ++k)
            if (memo[phot[k]]) nE++;
        if (nE == 0) continue;

        if (pdg == 111) {
            if (isRoot[i]) sawRootPi0Phot = kTRUE;
            else {
                sawSecPi0Phot = kTRUE;
                if (nE >= 2) hasSecondaryMerged = kTRUE;
            }
        } else {
            if (isRoot[i]) sawRootEtaPhot = kTRUE;
        }

        /* strict exclusivity over the ENERGY rows: rows == {candidate} U {its
           photon children}; ancestry rows (edep == 0) are transparent */
        std::vector<char> allowed(n, 0);
        allowed[i] = 1;
        for (size_t k = 0; k < phot.size(); ++k) allowed[phot[k]] = 1;
        Bool_t exclusive = kTRUE;
        for (Int_t r = 0; r < n; ++r) {
            if (!isEnergyRow[r]) continue;
            if (!allowed[r]) { exclusive = kFALSE; break; }
        }

        if (pdg == 111) {
            if (isRoot[i]) {
                if (nE >= 2) {
                    if (exclusive) hasPrimaryMerged = kTRUE;
                } else if (nE == 1) {
                    if (exclusive) hasPrimarySingle = kTRUE;
                }
            }
        } else { /* pdg == 221 */
            if (isRoot[i] && nE == 1 && exclusive) hasEtaPrimary = kTRUE;
        }
    }

    if (hasPrimaryMerged) return kLrdPi0Merged;
    if (hasPrimarySingle) return kLrdPi0Primary;
    if (hasEtaPrimary)    return kLrdEtaPrimary;

    /* priority 5: the only last_state==3 row is a photon whose mother is a
       photon with generation == 0 (the mother need not be a root). */
    Int_t nLast3 = 0, last3Idx = -1;
    for (Int_t i = 0; i < n; ++i) {
        if (rows[i].lastState == 3) { ++nLast3; last3Idx = i; }
    }
    if (nLast3 == 1 && isEnergy[last3Idx] && rows[last3Idx].pdg == 22) {
        Int_t mid = rows[last3Idx].motherId;
        if (mid >= 0) {
            std::map<Int_t, Int_t>::iterator it = idxById.find(mid);
            if (it != idxById.end()) {
                Int_t m = it->second;
                if (rows[m].pdg == 22 && rows[m].generation == 0)
                    return kLrdGammaPrimary;
            }
        }
    }

    /* priority 5: exactly one contributor (a last_state==3 row) and it is an
       antineutron (pdg -2112). Ancestry rows are not contributors. */
    Int_t nContrib = 0, contribPdg = 0;
    for (Int_t i = 0; i < n; ++i) {
        if (!isEnergy[i]) continue;
        ++nContrib;
        contribPdg = rows[i].pdg;
    }
    if (nContrib == 1 && contribPdg == -2112) return kLrdAntineutron;

    /* priority 6: two or more contributors - several particles merged into one
       cluster, and this is not the primary merged pi0 (class 0, checked above). */
    if (nContrib >= 2) return kLrdMergedOther;

    /* priority 7: any charged row, including ancestry rows */
    for (Int_t i = 0; i < n; ++i) {
        if (lrd_isCharged(rows[i].pdg, chargeCache, unknownPdg, nuclearResolved))
            return kLrdCharged;
    }

    if (out) {
        out->hasSecondaryMerged = hasSecondaryMerged;
        if (!sawRootPi0Phot && !sawSecPi0Phot && !sawRootEtaPhot &&
            !out->hasGen1GammaEnergy)
            out->reason = kOrNoCandidate;
        else if (hasSecondaryMerged)          out->reason = kOrSecondaryMerged;
        else if (sawRootPi0Phot)              out->reason = kOrPrimaryPi0Extra;
        else if (out->hasGen1Eta)             out->reason = kOrEtaExtraShape;
        else if (out->hasGen1GammaEnergy)     out->reason = kOrGammaBlocked;
        else                                  out->reason = kOrUnknown;
    }
    return kLrdOther;
}

/* ============================================================================
 * Main macro
 * ==========================================================================*/

void LabelFilterRawDataset(
    const TString& inFile = "spdroot_mephi/dataset_raw_hits_data/minbias_raw_detailed/testminbias.root",
    const TString& outFile = "spdroot_mephi/dataset_labeled/minbias/StandardMt1GeVLabelDataset.root",
    Int_t    maxEvents       = -1,
    Bool_t   debug           = kTRUE,
    Bool_t   useEnergyFilter = kFALSE,
    Double_t minEnergy       = 1.0,
    Bool_t   usePtFilter     = kFALSE,
    Double_t minPt           = 1.0,
    Int_t    fileId          = -1)
{
    /* ------------------------------- input ---------------------------------- */

    TFile* fin = TFile::Open(inFile, "READ");
    if (!fin || fin->IsZombie()) {
        std::cerr << "ERROR: cannot open input file: " << inFile << std::endl;
        return;
    }

    TTree* tClusters = (TTree*)fin->Get("clusters");
    TTree* tMCParts  = (TTree*)fin->Get("mcparts");
    TTree* tCells    = (TTree*)fin->Get("cells");

    if (!tClusters) { std::cerr << "ERROR: no 'clusters' tree in " << inFile << std::endl; return; }
    if (!tMCParts)  { std::cerr << "ERROR: no 'mcparts' tree in "  << inFile << std::endl; return; }
    if (!tMCParts->GetBranch("mcuniqueid") || !tMCParts->GetBranch("motherid")) {
        std::cerr << "ERROR: 'mcparts' has no mcuniqueid/motherid branches.\n"
                  << "       Regenerate the RawDataset with the current Reco2RawDataset.C "
                  << "(debug=kFALSE) before labeling." << std::endl;
        return;
    }

    /* clusters branches */
    Int_t cl_runId = 0, cl_eventId = 0, cl_clusterId = 0, cl_nCells = 0;
    Int_t cl_fileId = -1;              /* set only when the input has file_id */
    Double_t cl_energy = 0, cl_eta = 0, cl_phi = 0, cl_noiseEdep = 0;
    std::vector<int>* cl_pdgS0 = 0;
    std::vector<int>* cl_pdgS1 = 0;
    std::vector<int>* cl_pdgS2 = 0;

    tClusters->SetBranchAddress("run_id", &cl_runId);
    tClusters->SetBranchAddress("event_id", &cl_eventId);
    tClusters->SetBranchAddress("cluster_id", &cl_clusterId);
    if (tClusters->GetBranch("file_id")) tClusters->SetBranchAddress("file_id", &cl_fileId);
    tClusters->SetBranchAddress("energy", &cl_energy);
    tClusters->SetBranchAddress("eta", &cl_eta);
    tClusters->SetBranchAddress("phi", &cl_phi);
    tClusters->SetBranchAddress("n_cells", &cl_nCells);
    tClusters->SetBranchAddress("noise_edep", &cl_noiseEdep);
    if (tClusters->GetBranch("pdg_s0")) tClusters->SetBranchAddress("pdg_s0", &cl_pdgS0);
    if (tClusters->GetBranch("pdg_s1")) tClusters->SetBranchAddress("pdg_s1", &cl_pdgS1);
    if (tClusters->GetBranch("pdg_s2")) tClusters->SetBranchAddress("pdg_s2", &cl_pdgS2);

    /* mcparts branches */
    Int_t mp_runId = 0, mp_eventId = 0, mp_clusterId = 0, mp_fileId = -1;
    Int_t mp_firstState = 0, mp_lastState = 0, mp_pdg = 0, mp_generation = 0;
    Int_t mp_mcId = 0, mp_motherId = -1;
    Double_t mp_edep = 0;

    tMCParts->SetBranchAddress("run_id", &mp_runId);
    tMCParts->SetBranchAddress("event_id", &mp_eventId);
    tMCParts->SetBranchAddress("cluster_id", &mp_clusterId);
    if (tMCParts->GetBranch("file_id")) tMCParts->SetBranchAddress("file_id", &mp_fileId);
    tMCParts->SetBranchAddress("first_state", &mp_firstState);
    tMCParts->SetBranchAddress("last_state", &mp_lastState);
    tMCParts->SetBranchAddress("pdg", &mp_pdg);
    tMCParts->SetBranchAddress("generation", &mp_generation);
    tMCParts->SetBranchAddress("edep", &mp_edep);
    tMCParts->SetBranchAddress("mcuniqueid", &mp_mcId);
    tMCParts->SetBranchAddress("motherid", &mp_motherId);

    /* cells branch (only cluster_id/file_id are needed; the rest is copied
       verbatim when the output tree is filled) */
    Int_t ce_clusterId = 0, ce_fileId = -1;
    if (tCells) {
        tCells->SetBranchAddress("cluster_id", &ce_clusterId);
        if (tCells->GetBranch("file_id")) tCells->SetBranchAddress("file_id", &ce_fileId);
    }

    /* file_id presence (fallback: write file_id from the fileId argument when
       the input does not carry the branch) */
    const Bool_t hasClFileId = (tClusters->GetBranch("file_id") != 0);
    const Bool_t hasMpFileId = (tMCParts->GetBranch("file_id") != 0);
    const Bool_t hasCeFileId = (tCells && tCells->GetBranch("file_id"));

    /* ------------------------------- output --------------------------------- */

    TFile* fout = 0;
    TTree* oClusters = 0;
    Int_t o_label = 0;
    std::string o_labelName;

    if (!debug) {
        fout = TFile::Open(outFile, "RECREATE");
        if (!fout || fout->IsZombie()) {
            std::cerr << "ERROR: cannot create output file: " << outFile << std::endl;
            return;
        }
        oClusters = new TTree("clusters", "ECAL clusters (marked)");
        oClusters->Branch("run_id", &cl_runId, "run_id/I");
        oClusters->Branch("event_id", &cl_eventId, "event_id/I");
        oClusters->Branch("cluster_id", &cl_clusterId, "cluster_id/I");
        oClusters->Branch("file_id", &cl_fileId, "file_id/I");
        oClusters->Branch("energy", &cl_energy, "energy/D");
        oClusters->Branch("eta", &cl_eta, "eta/D");
        oClusters->Branch("phi", &cl_phi, "phi/D");
        oClusters->Branch("n_cells", &cl_nCells, "n_cells/I");
        oClusters->Branch("noise_edep", &cl_noiseEdep, "noise_edep/D");
        oClusters->Branch("pdg_s0", &cl_pdgS0);
        oClusters->Branch("pdg_s1", &cl_pdgS1);
        oClusters->Branch("pdg_s2", &cl_pdgS2);
        oClusters->Branch("label", &o_label, "label/I");
        oClusters->Branch("label_name", &o_labelName);
    }

    /* ------------------------------ counters -------------------------------- */

    Long64_t g_totalClusters = 0;      /* clusters that pass the filter (labeled) */
    Long64_t g_inputClusters = 0;      /* every cluster seen in the input */
    Long64_t g_filteredClusters = 0;   /* clusters rejected by the energy filter */
    Long64_t g_classCount[kLrdNLabels];
    for (Int_t i = 0; i < kLrdNLabels; ++i) g_classCount[i] = 0;

    /* cluster_ids of passing clusters (output filtering of cells/mcparts) */
    /* (file_id, cluster_id) - cluster_id alone is not unique when the dataset
       was merged from several files (each file restarts its own numbering) */
    std::set<std::pair<Int_t, Int_t> > passClusterIds;

    std::map<Int_t, Int_t>      chargeCache;
    std::map<Int_t, Long64_t>   unknownPdg;
    std::map<Int_t, Long64_t>   nuclearResolved;
    Long64_t g_unmatchedMother = 0;
    Long64_t g_dupId = 0;
    Long64_t g_orphanMcparts = 0;

    Int_t g_debugPrinted = 0;

    /* ---- reaction-tree statistics for the 'other' class (debug only) ---- */
    Long64_t g_orCount = 0;
    Long64_t g_orReason[kOrNReasons];
    for (Int_t i = 0; i < kOrNReasons; ++i) g_orReason[i] = 0;
    Long64_t g_orNodesSum = 0, g_orRootsSum = 0, g_orEnergySum = 0;
    Int_t    g_orNodesMin = 999999, g_orNodesMax = 0;
    Int_t    g_orRootsMin = 999999, g_orRootsMax = 0;
    Int_t    g_orEnergyMin = 999999, g_orEnergyMax = 0;
    Long64_t g_orDepositors = 0, g_orAncestors = 0;
    Long64_t g_orFlagGen1Pi0 = 0, g_orFlagGen2Pi0 = 0, g_orFlagGen1Eta = 0;
    Long64_t g_orFlagGen1Gamma = 0, g_orFlagSecMerged = 0;
    Long64_t g_orNodeBins[8];   /* 0,1,2,3,4,5,6-10,>10 */
    Long64_t g_orRootBins[5];   /* 0,1,2,3,>3 */
    for (Int_t i = 0; i < 8; ++i) g_orNodeBins[i] = 0;
    for (Int_t i = 0; i < 5; ++i) g_orRootBins[i] = 0;
    std::map<Int_t, Long64_t> g_orPdgRows;       /* pdg -> rows */
    std::map<Int_t, Long64_t> g_orPdgClusters;   /* pdg -> clusters containing */
    std::map<Int_t, Long64_t> g_orRootPdgRows;   /* pdg -> root rows */
    std::map<std::pair<Int_t, Int_t>, Long64_t> g_orStateGen;  /* (first_state, generation) */
    std::vector<std::vector<std::string> > g_orDumps;
    Int_t g_orDumped = 0;

    /* reaction-tree type tallies: canonical key -> count / name display / sample */
    std::map<std::string, Long64_t> g_orTypeClusters;
    std::map<std::string, std::string> g_orTypeDisplay;
    std::map<std::string, std::vector<std::string> > g_orTypeSample;

    /* state-aware reaction-tree type tallies (first/last state in every node) */
    std::map<std::string, Long64_t> g_orStateTypeClusters;
    std::map<std::string, std::string> g_orStateTypeDisplay;
    std::map<std::string, std::vector<std::string> > g_orStateTypeSample;

    /* ------------------------------ main loop ------------------------------- */

    Long64_t nClu = tClusters->GetEntries();
    Long64_t nMp  = tMCParts->GetEntries();
    Long64_t mpCursor = 0;
    if (nMp > 0) tMCParts->GetEntry(mpCursor);

    Int_t eventCount = 0;
    Long64_t lastEventKey = -1;

    for (Long64_t ic = 0; ic < nClu; ++ic) {
        tClusters->GetEntry(ic);
        if (!hasClFileId && fileId >= 0) cl_fileId = fileId;

        Long64_t evKey = ((Long64_t)cl_runId << 32) | (Long64_t)(cl_eventId & 0xffffffff);
        if (evKey != lastEventKey) {
            eventCount++;
            lastEventKey = evKey;
            if (maxEvents > 0 && eventCount > maxEvents) break;
        }

        g_inputClusters++;

        /* energy and pT filters: applied before classification and all stats.
           pT ~= E / cosh(eta) (massless approximation). */
        Double_t cl_pt = (cl_eta > -1e9 && cl_eta < 1e9) ? (cl_energy / TMath::CosH(cl_eta)) : cl_energy;
        Bool_t pass = ((!useEnergyFilter) || (cl_energy > minEnergy))
                   && ((!usePtFilter)     || (cl_pt     > minPt));

        std::vector<LrdRow> rows;

        /* orphan mcparts rows with a cluster_id smaller than the current one */
        while (mpCursor < nMp && mp_clusterId < cl_clusterId) {
            g_orphanMcparts++;
            mpCursor++;
            if (mpCursor < nMp) tMCParts->GetEntry(mpCursor);
        }
        /* rows belonging to the current cluster (kept only when passing, but the
           cursor must advance either way to stay aligned with the clusters tree) */
        while (mpCursor < nMp && mp_clusterId == cl_clusterId) {
            if (pass) {
                LrdRow r;
                r.mcId       = mp_mcId;
                r.motherId   = mp_motherId;
                r.pdg        = mp_pdg;
                r.generation = mp_generation;
                r.firstState = mp_firstState;
                r.lastState  = mp_lastState;
                r.edep       = mp_edep;
                rows.push_back(r);
            }
            mpCursor++;
            if (mpCursor < nMp) tMCParts->GetEntry(mpCursor);
        }

        if (!pass) {
            g_filteredClusters++;
            if (debug && g_debugPrinted < lrd_debugPrintLimit) {
                std::cout << "[FILTER] run=" << cl_runId << ",event=" << cl_eventId
                          << ",cluster=" << cl_clusterId
                          << ",energy=" << cl_energy
                          << " <= minEnergy=" << minEnergy << " (dropped)" << std::endl;
            }
            continue;
        }

        LrdStats stats;
        Int_t label = lrd_classify(rows, chargeCache, unknownPdg, nuclearResolved,
                                   g_unmatchedMother, g_dupId, debug ? &stats : 0);
        g_classCount[label]++;
        g_totalClusters++;

        if (!debug) passClusterIds.insert(std::make_pair(cl_fileId, cl_clusterId));

        if (debug && label == kLrdOther) {
            g_orCount++;
            g_orReason[stats.reason]++;
            g_orNodesSum  += stats.nNodes;
            g_orRootsSum  += stats.nRoots;
            g_orEnergySum += stats.nEnergyNodes;
            if (stats.nNodes  < g_orNodesMin)  g_orNodesMin  = stats.nNodes;
            if (stats.nNodes  > g_orNodesMax)  g_orNodesMax  = stats.nNodes;
            if (stats.nRoots  < g_orRootsMin)  g_orRootsMin  = stats.nRoots;
            if (stats.nRoots  > g_orRootsMax)  g_orRootsMax  = stats.nRoots;
            if (stats.nEnergyNodes < g_orEnergyMin) g_orEnergyMin = stats.nEnergyNodes;
            if (stats.nEnergyNodes > g_orEnergyMax) g_orEnergyMax = stats.nEnergyNodes;
            g_orDepositors += stats.nDepositors;
            g_orAncestors  += stats.nAncestors;
            if (stats.hasGen1Pi0)         g_orFlagGen1Pi0++;
            if (stats.hasGen2Pi0)         g_orFlagGen2Pi0++;
            if (stats.hasGen1Eta)         g_orFlagGen1Eta++;
            if (stats.hasGen1GammaEnergy) g_orFlagGen1Gamma++;
            if (stats.hasSecondaryMerged) g_orFlagSecMerged++;

            Int_t nb = stats.nNodes;
            g_orNodeBins[(nb <= 5) ? nb : ((nb <= 10) ? 6 : 7)]++;
            Int_t rb = stats.nRoots;
            g_orRootBins[(rb <= 3) ? rb : 4]++;

            std::set<Int_t> localPdg;
            for (size_t k = 0; k < rows.size(); ++k) {
                g_orPdgRows[rows[k].pdg]++;
                localPdg.insert(rows[k].pdg);
                g_orStateGen[std::make_pair(rows[k].firstState, rows[k].generation)]++;
            }
            for (std::set<Int_t>::const_iterator it = localPdg.begin();
                 it != localPdg.end(); ++it)
                g_orPdgClusters[*it]++;

            for (Int_t rp = 0; rp < stats.nRootPdg; ++rp)
                g_orRootPdgRows[stats.rootPdg[rp]]++;

            if (lrd_debugOtherTreeDump > 0 && g_orDumped < lrd_debugOtherTreeDump) {
                std::vector<std::string> tree;
                lrd_collectReactionTree(rows, cl_clusterId, tree);
                g_orDumps.push_back(tree);
                g_orDumped++;
            }

            /* canonical reaction-tree type (PDG key + name display) */
            LrdKey typeKey = lrd_reactionKey(rows);
            g_orTypeClusters[typeKey.key]++;
            g_orTypeDisplay[typeKey.key] = typeKey.display;
            if (g_orTypeSample.find(typeKey.key) == g_orTypeSample.end()) {
                std::vector<std::string> tree;
                lrd_collectReactionTree(rows, cl_clusterId, tree);
                g_orTypeSample[typeKey.key] = tree;
            }

            /* same topology, but every node carries its first/last state */
            g_orStateTypeClusters[typeKey.stateKey]++;
            g_orStateTypeDisplay[typeKey.stateKey] = typeKey.stateDisplay;
            if (g_orStateTypeSample.find(typeKey.stateKey) == g_orStateTypeSample.end()) {
                std::vector<std::string> tree;
                lrd_collectReactionTree(rows, cl_clusterId, tree);
                g_orStateTypeSample[typeKey.stateKey] = tree;
            }
        }

        if (debug && g_debugPrinted < lrd_debugPrintLimit) {
            std::cout << "[LABEL] run=" << cl_runId << ",event=" << cl_eventId
                      << ",cluster=" << cl_clusterId
                      << ",label=" << label << " (" << lrd_labelName(label) << ")"
                      << ",n_particles=" << rows.size() << std::endl;
            for (size_t k = 0; k < rows.size(); ++k) {
                std::cout << "        mc=" << rows[k].mcId
                          << " mother=" << rows[k].motherId
                          << " pdg=" << rows[k].pdg
                          << " name=" << lrd_pdgName(rows[k].pdg)
                          << " g=" << rows[k].generation
                          << " [states=" << rows[k].firstState << ","
                          << rows[k].lastState << "]"
                          << " edep=" << rows[k].edep << std::endl;
            }
            g_debugPrinted++;
        }

        if (!debug) {
            o_label = label;
            o_labelName = lrd_labelName(label);
            oClusters->Fill();
        }
    }

    /* ------------------------------- write ---------------------------------- */

    if (!debug) {
        fout->cd();
        oClusters->Write("", TObject::kOverwrite);

        /* cells and mcparts: copy only rows of passing clusters (structure-only
           clones filled selectively, so share the input branch addresses) */
        if (tCells) {
            TTree* oCells = tCells->CloneTree(0);
            if (!hasCeFileId) oCells->Branch("file_id", &ce_fileId, "file_id/I");
            Long64_t nCe = tCells->GetEntries();
            for (Long64_t i = 0; i < nCe; ++i) {
                tCells->GetEntry(i);
                if (!hasCeFileId && fileId >= 0) ce_fileId = fileId;
                if (passClusterIds.count(std::make_pair(ce_fileId, ce_clusterId))) oCells->Fill();
            }
            oCells->Write("", TObject::kOverwrite);
        }
        TTree* oMCParts = tMCParts->CloneTree(0);
        if (!hasMpFileId) oMCParts->Branch("file_id", &mp_fileId, "file_id/I");
        Long64_t nMpAll = tMCParts->GetEntries();
        for (Long64_t i = 0; i < nMpAll; ++i) {
            tMCParts->GetEntry(i);
            if (!hasMpFileId && fileId >= 0) mp_fileId = fileId;
            if (passClusterIds.count(std::make_pair(mp_fileId, mp_clusterId))) oMCParts->Fill();
        }
        oMCParts->Write("", TObject::kOverwrite);

        fout->Close();
    }

    /* ------------------------------- report --------------------------------- */

    auto pct = [](Long64_t n, Long64_t tot) { return tot > 0 ? 100.0 * n / tot : 0.0; };

    std::cout << "\n=== Label Statistics ===" << std::endl;
    std::cout << "Input:  " << inFile << std::endl;
    if (debug) std::cout << "Output: (debug run: no file written)" << std::endl;
    else       std::cout << "Output: " << outFile << std::endl;
    if (useEnergyFilter)
        std::cout << "Energy filter: energy > " << minEnergy << " GeV (enabled)" << std::endl;
    else
        std::cout << "Energy filter: (disabled, minEnergy=" << minEnergy << " ignored)" << std::endl;
    if (usePtFilter)
        std::cout << "pT filter: energy/cosh(eta) > " << minPt << " GeV (enabled)" << std::endl;
    else
        std::cout << "pT filter: (disabled, minPt=" << minPt << " ignored)" << std::endl;
    std::cout << "Clusters in input: " << g_inputClusters << std::endl;
    std::cout << "Clusters filtered: " << g_filteredClusters
              << " (" << pct(g_filteredClusters, g_inputClusters) << "%)" << std::endl;
    std::cout << "Clusters labeled:  " << g_totalClusters
              << " (" << pct(g_totalClusters, g_inputClusters) << "%)" << std::endl;
    std::cout << std::fixed << std::setprecision(2);
    for (Int_t i = 0; i < kLrdNLabels; ++i) {
        std::cout << "  " << i << " " << std::setw(28) << std::left
                  << lrd_labelName(i) << std::right
                  << " : " << std::setw(10) << g_classCount[i]
                  << " (" << pct(g_classCount[i], g_totalClusters) << "%)" << std::endl;
    }
    std::cout << std::defaultfloat;

    std::cout << "\n--- Warnings ---" << std::endl;
    std::cout << "Unmatched motherid:  " << g_unmatchedMother << std::endl;
    std::cout << "Duplicate mcuniqueid: " << g_dupId << std::endl;
    std::cout << "Orphan mcparts rows:  " << g_orphanMcparts << std::endl;
    if (!nuclearResolved.empty()) {
        std::cout << "Nuclear PDG codes resolved via 10LZZZAAAI (treated as charged):" << std::endl;
        for (std::map<Int_t, Long64_t>::const_iterator it = nuclearResolved.begin();
             it != nuclearResolved.end(); ++it)
            std::cout << "  pdg " << it->first << " (Z=" << lrd_nuclearZ(it->first)
                      << ") : " << it->second << std::endl;
    }
    if (!unknownPdg.empty()) {
        std::cout << "PDG codes not found in TDatabasePDG and not nuclear (treated as neutral):"
                  << std::endl;
        for (std::map<Int_t, Long64_t>::const_iterator it = unknownPdg.begin();
             it != unknownPdg.end(); ++it)
            std::cout << "  pdg " << it->first << " : " << it->second << std::endl;
    }

    /* --------- reaction-tree statistics for the 'other' class --------- */

    if (debug) {
        std::cout << std::fixed << std::setprecision(2);
        std::cout << "\n=== Other clusters - reaction-tree statistics ===" << std::endl;
        std::cout << "Other clusters: " << g_orCount << " ("
                  << pct(g_orCount, g_totalClusters) << "% of all labeled)" << std::endl;

        if (g_orCount > 0) {
            /* reason for 'other' */
            std::cout << "\n-- Reason for 'other' --" << std::endl;
            std::cout << std::setw(24) << std::left << "reason" << std::right
                      << std::setw(12) << "count" << std::setw(9) << "%other" << std::endl;
            for (Int_t r = 0; r < kOrNReasons; ++r) {
                std::cout << std::setw(24) << std::left << lrd_reasonName(r) << std::right
                          << std::setw(12) << g_orReason[r]
                          << std::setw(9) << pct(g_orReason[r], g_orCount) << std::endl;
            }

            /* present-object flags */
            std::cout << "\n-- Present-object flags (may overlap) --" << std::endl;
            std::cout << "  gen-1 pi0 present:        " << g_orFlagGen1Pi0 << std::endl;
            std::cout << "  gen>1 pi0 present:        " << g_orFlagGen2Pi0 << std::endl;
            std::cout << "  gen-1 eta present:        " << g_orFlagGen1Eta << std::endl;
            std::cout << "  gen-1 gamma with energy:  " << g_orFlagGen1Gamma << std::endl;
            std::cout << "  secondary merged pi0:     " << g_orFlagSecMerged << std::endl;

            /* reaction-tree shape */
            double meanNodes  = (double)g_orNodesSum / g_orCount;
            double meanRoots  = (double)g_orRootsSum / g_orCount;
            double meanEnergy = (double)g_orEnergySum / g_orCount;
            std::cout << "\n-- Reaction-tree shape --" << std::endl;
            std::cout << "  nodes/cluster min/mean/max:        " << g_orNodesMin
                      << " / " << meanNodes << " / " << g_orNodesMax << std::endl;
            const char* nbl[8] = {"0","1","2","3","4","5","6-10",">10"};
            std::cout << "  nodes histogram: ";
            for (Int_t b = 0; b < 8; ++b) std::cout << nbl[b] << "=" << g_orNodeBins[b] << " ";
            std::cout << std::endl;
            std::cout << "  roots/cluster min/mean/max:        " << g_orRootsMin
                      << " / " << meanRoots << " / " << g_orRootsMax << std::endl;
            const char* rbl[5] = {"0","1","2","3",">3"};
            std::cout << "  roots histogram: ";
            for (Int_t b = 0; b < 5; ++b) std::cout << rbl[b] << "=" << g_orRootBins[b] << " ";
            std::cout << std::endl;
            std::cout << "  energy nodes/cluster min/mean/max: " << g_orEnergyMin
                      << " / " << meanEnergy << " / " << g_orEnergyMax << std::endl;
            std::cout << "  depositors (last_state=3):  " << g_orDepositors
                      << ", structural ancestors (1/2): " << g_orAncestors << std::endl;

            /* particle composition (all rows) */
            std::cout << "\n-- Particle composition over all 'other' rows --" << std::endl;
            std::vector<std::pair<Long64_t, Int_t> > order;
            Long64_t totalRows = 0;
            for (std::map<Int_t, Long64_t>::const_iterator it = g_orPdgRows.begin();
                 it != g_orPdgRows.end(); ++it) {
                order.push_back(std::make_pair(it->second, it->first));
                totalRows += it->second;
            }
            std::sort(order.begin(), order.end(),
                      [](const std::pair<Long64_t, Int_t>& a,
                         const std::pair<Long64_t, Int_t>& b) { return a.first > b.first; });
            std::cout << std::setw(10) << "PDG" << std::setw(20) << "Name"
                      << std::setw(10) << "rows" << std::setw(10) << "clusters"
                      << std::setw(8) << "%rows" << std::endl;
            for (size_t i = 0; i < order.size(); ++i) {
                Int_t p = order[i].second;
                std::cout << std::setw(10) << p
                          << std::setw(20) << lrd_pdgName(p)
                          << std::setw(10) << g_orPdgRows[p]
                          << std::setw(10) << g_orPdgClusters[p]
                          << std::setw(8) << pct(g_orPdgRows[p], totalRows) << std::endl;
            }

            /* root composition */
            std::cout << "\n-- Root rows composition --" << std::endl;
            std::vector<std::pair<Long64_t, Int_t> > rorder;
            Long64_t totalRoots = 0;
            for (std::map<Int_t, Long64_t>::const_iterator it = g_orRootPdgRows.begin();
                 it != g_orRootPdgRows.end(); ++it) {
                rorder.push_back(std::make_pair(it->second, it->first));
                totalRoots += it->second;
            }
            std::sort(rorder.begin(), rorder.end(),
                      [](const std::pair<Long64_t, Int_t>& a,
                         const std::pair<Long64_t, Int_t>& b) { return a.first > b.first; });
            std::cout << std::setw(10) << "PDG" << std::setw(20) << "Name"
                      << std::setw(10) << "roots" << std::setw(8) << "%roots" << std::endl;
            for (size_t i = 0; i < rorder.size(); ++i) {
                Int_t p = rorder[i].second;
                std::cout << std::setw(10) << p
                          << std::setw(20) << lrd_pdgName(p)
                          << std::setw(10) << g_orRootPdgRows[p]
                          << std::setw(8) << pct(g_orRootPdgRows[p], totalRoots) << std::endl;
            }

            /* state x generation cross-tab */
            std::set<Int_t> gens;
            for (std::map<std::pair<Int_t, Int_t>, Long64_t>::const_iterator it = g_orStateGen.begin();
                 it != g_orStateGen.end(); ++it)
                gens.insert(it->first.second);
            std::cout << "\n-- State x Generation ('other' rows) --" << std::endl;
            std::cout << std::setw(8) << "state";
            for (std::set<Int_t>::const_iterator g = gens.begin(); g != gens.end(); ++g)
                std::cout << std::setw(8) << *g;
            std::cout << std::setw(10) << "total" << std::endl;
            for (Int_t st = 0; st < 3; ++st) {
                std::cout << std::setw(8) << st;
                Long64_t rowTot = 0;
                for (std::set<Int_t>::const_iterator g = gens.begin(); g != gens.end(); ++g) {
                    std::map<std::pair<Int_t, Int_t>, Long64_t>::const_iterator it =
                        g_orStateGen.find(std::make_pair(st, *g));
                    Long64_t c = (it != g_orStateGen.end()) ? it->second : 0;
                    rowTot += c;
                    std::cout << std::setw(8) << c;
                }
                std::cout << std::setw(10) << rowTot << std::endl;
            }

            /* reaction-tree types (canonical PDG key -> cluster count) */
            if (lrd_debugOtherTreeTypeLimit > 0 && !g_orTypeClusters.empty()) {
                std::vector<std::pair<Long64_t, std::string> > torder;
                for (std::map<std::string, Long64_t>::const_iterator it = g_orTypeClusters.begin();
                     it != g_orTypeClusters.end(); ++it)
                    torder.push_back(std::make_pair(it->second, it->first));
                std::sort(torder.begin(), torder.end(),
                          [](const std::pair<Long64_t, std::string>& a,
                             const std::pair<Long64_t, std::string>& b) {
                              if (a.first != b.first) return a.first > b.first;
                              return a.second < b.second; });
                Int_t nShow = (Int_t)torder.size();
                if (nShow > lrd_debugOtherTreeTypeLimit) nShow = lrd_debugOtherTreeTypeLimit;

                std::cout << "\n-- Reaction-tree types ('other') --" << std::endl;
                std::cout << "distinct types: " << torder.size()
                          << " (over " << g_orCount << " 'other' clusters), showing "
                          << nShow << std::endl;
                std::cout << std::setw(10) << "clusters" << std::setw(9) << "%other"
                          << "  " << std::left << "type (name rendering)" << std::right
                          << std::endl;
                for (Int_t i = 0; i < nShow; ++i) {
                    const std::string& k = torder[i].second;
                    std::cout << std::setw(10) << torder[i].first
                              << std::setw(9) << pct(torder[i].first, g_orCount)
                              << "  " << std::left << g_orTypeDisplay[k] << std::right
                              << std::endl;
                    std::cout << std::left
                              << std::string(19, ' ') + "key: " + k + "\n"
                              << std::right;
                }

                /* one sample tree per shown type */
                std::cout << "\n-- Sample tree per shown type --" << std::endl;
                for (Int_t i = 0; i < nShow; ++i) {
                    const std::string& k = torder[i].second;
                    std::map<std::string, std::vector<std::string> >::const_iterator sit =
                        g_orTypeSample.find(k);
                    std::cout << "[other-type] " << g_orTypeDisplay[k]
                              << "  (key=" << k << ")" << std::endl;
                    if (sit != g_orTypeSample.end())
                        for (size_t l = 0; l < sit->second.size(); ++l)
                            std::cout << sit->second[l] << std::endl;
                }
            }

            /* state-aware reaction-tree types (first/last state in every node) */
            if (lrd_debugOtherTreeStateTable && lrd_debugOtherTreeStateLimit > 0 &&
                !g_orStateTypeClusters.empty()) {
                std::vector<std::pair<Long64_t, std::string> > sorder;
                for (std::map<std::string, Long64_t>::const_iterator it = g_orStateTypeClusters.begin();
                     it != g_orStateTypeClusters.end(); ++it)
                    sorder.push_back(std::make_pair(it->second, it->first));
                std::sort(sorder.begin(), sorder.end(),
                          [](const std::pair<Long64_t, std::string>& a,
                             const std::pair<Long64_t, std::string>& b) {
                              if (a.first != b.first) return a.first > b.first;
                              return a.second < b.second; });
                Int_t nShowState = (Int_t)sorder.size();
                if (nShowState > lrd_debugOtherTreeStateLimit)
                    nShowState = lrd_debugOtherTreeStateLimit;

                std::cout << "\n-- Reaction-tree types ('other', state-aware) --" << std::endl;
                std::cout << "distinct types: " << sorder.size()
                          << " (over " << g_orCount << " 'other' clusters), showing "
                          << nShowState << std::endl;
                std::cout << "states = first_state,last_state" << std::endl;
                std::cout << std::setw(10) << "clusters" << std::setw(9) << "%other"
                          << "  " << std::left << "type (name rendering with states)"
                          << std::right << std::endl;
                for (Int_t i = 0; i < nShowState; ++i) {
                    const std::string& k = sorder[i].second;
                    std::cout << std::setw(10) << sorder[i].first
                              << std::setw(9) << pct(sorder[i].first, g_orCount)
                              << "  " << std::left << g_orStateTypeDisplay[k] << std::right
                              << std::endl;
                    std::cout << std::left
                              << std::string(19, ' ') + "key: " + k + "\n"
                              << std::right;
                }

                if (lrd_debugOtherTreeStateSamples) {
                    std::cout << "\n-- Sample tree per shown state-aware type --" << std::endl;
                    for (Int_t i = 0; i < nShowState; ++i) {
                        const std::string& k = sorder[i].second;
                        std::map<std::string, std::vector<std::string> >::const_iterator sit =
                            g_orStateTypeSample.find(k);
                        std::cout << "[other-type-state] " << g_orStateTypeDisplay[k]
                                  << "  (key=" << k << ")" << std::endl;
                        if (sit != g_orStateTypeSample.end())
                            for (size_t l = 0; l < sit->second.size(); ++l)
                                std::cout << sit->second[l] << std::endl;
                    }
                }
            }

            /* sample reaction-tree dumps */
            if (!g_orDumps.empty()) {
                std::cout << "\n-- Sample reaction trees (first " << g_orDumps.size()
                          << " of " << g_orCount << " 'other' clusters) --" << std::endl;
                for (size_t d = 0; d < g_orDumps.size(); ++d)
                    for (size_t l = 0; l < g_orDumps[d].size(); ++l)
                        std::cout << g_orDumps[d][l] << std::endl;
            }
        }
        std::cout << std::defaultfloat;
    }

    if (fout) delete fout;
    delete fin;
}
