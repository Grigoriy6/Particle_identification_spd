//______________________________________________________________________________
// TreeStatisticsViewer.C
//
// Builds a self-contained HTML viewer of the true MC reaction trees of a
// MarkedDataset (output of LabelFilterRawDataset.C on a full-MC-tree raw file,
// i.e. the file written by Reco2RawDatasetFullMCTree.C).
//
// For every cluster the forest is rebuilt from mcparts (motherid -> mcuniqueid,
// within one cluster) and rendered as
//
//   pi0[0,1](gamma[1,3],gamma[1,3])
//   omega[gen=0](pi0[0,1](gamma[1,3]))
//
// where [first_state,last_state] comes from fData and [gen=g] marks ancestors
// that were added from MCParticles (state_known == 0).  Sibling subtrees and
// forest roots are sorted, so equal topologies always produce the same string.
//
// The scan is streaming.  Both trees are sorted by
// (file_id,run_id,event_id,cluster_id) and the mcparts rows of one cluster
// are contiguous, so the macro merge-joins them and keeps only the current
// cluster plus the aggregated tree table in memory: a 90M-cluster /
// 225M-row file runs in a few hundred MB (the earlier in-memory maps of
// std::map<std::string>/std::map<int> nodes needed tens of GB).
//
// Output: one HTML file with the dataset metadata header and an accordion over
// the label classes 0..8; every class expands into the table of its most
// populated trees (maxTreesPerClass, default 1000; 0 = all trees) with search,
// sorting and "show all".  The CSV always contains the full table of all trees.
//
// Usage (cwd macro/):
//   root -l -b -q 'spdroot_mephi/TreeStatisticsViewer.C()'
//   root -l -b -q 'spdroot_mephi/TreeStatisticsViewer.C("in.root","out.html")'
//   root -l -b -q 'spdroot_mephi/TreeStatisticsViewer.C("in.root","out.html",0,0,1e30,1000000)'
//______________________________________________________________________________

#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TSystem.h>

#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <set>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <utility>

/* ============================================================================
 * Small helpers
 * ==========================================================================*/

struct TsKey {
    Int_t file, run, ev, cl;
    Bool_t operator<(const TsKey& o) const
    {
        if (file != o.file) return file < o.file;
        if (run != o.run) return run < o.run;
        if (ev  != o.ev)  return ev  < o.ev;
        return cl < o.cl;
    }
};

struct TsNode {
    Int_t pdg, fs, ls, gen, mother;
    Bool_t known, contrib;
    Double_t pt;
    TsNode() : pdg(0), fs(-1), ls(-1), gen(-1), mother(-1),
               known(kFALSE), contrib(kFALSE), pt(0) {}
};

struct TsStat {
    Long64_t count;
    Double_t sumE, sumCells;
    Int_t    levels, nContrib, nRoots;
    std::string leaves, roots;
    TsStat() : count(0), sumE(0), sumCells(0), levels(0), nContrib(0), nRoots(0) {}
};

std::string ts_name(Int_t pdg)
{
    TParticlePDG* p = TDatabasePDG::Instance()->GetParticle(pdg);
    if (p && p->GetName() && p->GetName()[0]) return std::string(p->GetName());
    return std::string(Form("pdg_%d", pdg));
}

/* Dataset metadata (written by AddMetadata.C): key/value rows of strings. */
std::string ts_metaGet(const std::map<std::string, std::string>& m,
                       const std::string& key)
{
    std::map<std::string, std::string>::const_iterator it = m.find(key);
    if (it == m.end()) return std::string();
    return it->second;
}

Double_t ts_metaNum(const std::map<std::string, std::string>& m,
                    const std::string& key, Double_t dflt = 0.0)
{
    std::string v = ts_metaGet(m, key);
    if (v.empty()) return dflt;
    return atof(v.c_str());
}

/* JSON string escaping (trees contain only ascii, but be safe). */
std::string ts_json(const std::string& s)
{
    std::string o;
    o.reserve(s.size() + 2);
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '"' || c == '\\') { o += '\\'; o += c; }
        else if (c == '\n') o += "\\n";
        else o += c;
    }
    return o;
}

/* ---------------------------------------------------------------------------
 * Fast forest renderer
 *
 * The forests are tiny (a few nodes per cluster), so stl containers and
 * per-node allocation cost more than the work itself: 90M clusters x ~15
 * TDatabasePDG lookups and ~10 map allocations took hours.  Nodes are kept in
 * flat vectors and rendered with fixed-size scans; the canonical string is
 * unchanged (same sorting, same tags), only the mechanics are cheaper.
 * -------------------------------------------------------------------------*/

/* PDG -> name, memoised (TDatabasePDG::GetParticle is one of the hottest calls). */
const std::string& ts_nameCached(Int_t pdg)
{
    static std::map<Int_t, std::string> cache;
    std::map<Int_t, std::string>::iterator it = cache.find(pdg);
    if (it == cache.end())
        it = cache.insert(std::make_pair(pdg, ts_name(pdg))).first;
    return it->second;
}

struct TsPack {
    std::vector<Int_t>    uid, mother, pdg, fs, ls, gen;
    std::vector<UChar_t>  known, contrib;

    void clear()
    {
        uid.clear(); mother.clear(); pdg.clear(); fs.clear(); ls.clear();
        gen.clear(); known.clear(); contrib.clear();
    }
    Int_t size() const { return (Int_t)uid.size(); }
    Int_t motherIndex(Int_t i) const
    {
        Int_t m = mother[i];
        for (Int_t j = 0; j < size(); ++j)
            if (uid[j] == m) return j;
        return -1;
    }
    Int_t indexOf(Int_t id) const
    {
        for (Int_t j = 0; j < size(); ++j)
            if (uid[j] == id) return j;
        return -1;
    }
};

void ts_appendTag(std::string& out, const TsPack& p, Int_t i)
{
    char buf[40];
    if (p.known[i]) std::snprintf(buf, sizeof(buf), "[%d,%d]", p.fs[i], p.ls[i]);
    else            std::snprintf(buf, sizeof(buf), "[gen=%d]", p.gen[i]);
    out += buf;
}

void ts_renderSub(Int_t i, const TsPack& p,
                  const std::vector<Int_t>& head,
                  const std::vector<Int_t>& nxt,
                  std::string& out)
{
    out += ts_nameCached(p.pdg[i]);
    ts_appendTag(out, p, i);
    std::vector<std::string> sub;
    for (Int_t k = head[i]; k >= 0; k = nxt[k]) {
        sub.push_back(std::string());
        ts_renderSub(k, p, head, nxt, sub.back());
    }
    std::sort(sub.begin(), sub.end());
    out += '(';
    for (size_t s = 0; s < sub.size(); ++s) {
        if (s) out += ',';
        out += sub[s];
    }
    out += ')';
}

void ts_markSeen(Int_t i, const std::vector<Int_t>& head,
                 const std::vector<Int_t>& nxt, std::vector<UChar_t>& seen)
{
    if (seen[i]) return;
    seen[i] = 1;
    for (Int_t k = head[i]; k >= 0; k = nxt[k]) ts_markSeen(k, head, nxt, seen);
}

/* Render the whole forest of one cluster (roots joined by '+'). */
std::string ts_renderForestPack(const TsPack& p,
                                Int_t& levels, Int_t& nLeaves,
                                Int_t& nContrib, Int_t& nRoots,
                                std::string& leavesOut, std::string& rootsOut)
{
    levels = 0; nLeaves = 0; nContrib = 0; nRoots = 0;
    leavesOut.clear(); rootsOut.clear();
    Int_t n = p.size();
    if (n == 0) return std::string("empty");

    std::vector<Int_t>   head(n, -1), nxt(n, -1), midx(n, -1), depth(n, 0);
    std::vector<UChar_t> seen(n, 0);
    std::vector<Int_t>   roots;

    for (Int_t i = 0; i < n; ++i) {
        midx[i] = p.motherIndex(i);
        if (p.mother[i] < 0 || midx[i] < 0 || midx[i] == i) {
            roots.push_back(i);
            continue;
        }
        nxt[i] = head[midx[i]];
        head[midx[i]] = i;
    }

    for (Int_t i = 0; i < n; ++i) {
        Int_t d = 0, cur = i, guard = n + 1;
        while (guard-- > 0) {
            Int_t m = midx[cur];
            if (m < 0 || m == cur) break;
            ++d;
            cur = m;
        }
        depth[i] = d;
        if (d > levels) levels = d;
    }
    levels += 1;

    for (Int_t i = 0; i < n; ++i)
        if (p.contrib[i]) ++nContrib;

    std::vector<std::string> ln, rn;
    for (Int_t i = 0; i < n; ++i)
        if (head[i] < 0) ln.push_back(ts_nameCached(p.pdg[i]));
    for (size_t r = 0; r < roots.size(); ++r)
        rn.push_back(ts_nameCached(p.pdg[roots[r]]));
    std::sort(ln.begin(), ln.end());
    ln.erase(std::unique(ln.begin(), ln.end()), ln.end());
    std::sort(rn.begin(), rn.end());
    rn.erase(std::unique(rn.begin(), rn.end()), rn.end());
    nLeaves = (Int_t)ln.size();
    nRoots  = (Int_t)roots.size();
    for (size_t s = 0; s < ln.size(); ++s) {
        if (s) leavesOut += ',';
        leavesOut += ln[s];
    }
    for (size_t s = 0; s < rn.size(); ++s) {
        if (s) rootsOut += ',';
        rootsOut += rn[s];
    }

    std::vector<std::string> parts;
    for (size_t r = 0; r < roots.size(); ++r) {
        parts.push_back(std::string());
        ts_renderSub(roots[r], p, head, nxt, parts.back());
        ts_markSeen(roots[r], head, nxt, seen);
    }
    /* nodes unreachable from a root (cycle) are rendered as extra roots */
    for (Int_t i = 0; i < n; ++i) {
        if (seen[i]) continue;
        parts.push_back(std::string());
        ts_renderSub(i, p, head, nxt, parts.back());
        ts_markSeen(i, head, nxt, seen);
    }

    std::sort(parts.begin(), parts.end());
    std::string out;
    for (size_t i = 0; i < parts.size(); ++i) {
        if (i) out += '+';
        out += parts[i];
    }
    return out;
}

std::string ts_labelName(Int_t l)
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
        default: return Form("label_%d", l);
    }
}

std::string ts_num(Double_t v, Int_t prec)
{
    std::ostringstream os;
    os << std::fixed << std::setprecision(prec) << v;
    return os.str();
}

/* ============================================================================
 * Main macro
 * ==========================================================================*/

/* HTML table order: biggest trees first, ties by name. */
Bool_t ts_statGreater(const std::pair<const std::string, TsStat>* a,
                      const std::pair<const std::string, TsStat>* b)
{
    if (a->second.count != b->second.count)
        return a->second.count > b->second.count;
    return a->first < b->first;
}

/* Key comparison for the merge join (TsKey::operator< does the ordering). */
Int_t ts_keyCmp(const TsKey& a, const TsKey& b)
{
    if (a < b) return -1;
    if (b < a) return  1;
    return 0;
}

/* Forward cursor over the mcparts tree: one row at a time, no buffering.
   The rows of one cluster are contiguous, so a merge join needs only the
   current row (one lookahead) instead of a per-cluster container. */
struct TsMcCursor {
    TTree*   t;
    Long64_t idx, n;
    TsKey    key;
    Int_t    curFile;
    Int_t    pdg, fs, ls, gen, id, mother, known, contrib;

    TsMcCursor() : t(0), idx(0), n(0), curFile(-1),
                   pdg(0), fs(-1), ls(-1), gen(-1), id(0), mother(-1),
                   known(0), contrib(0)
    {
        key.file = key.run = key.ev = key.cl = 0;
    }

    void bind(TTree* tree)
    {
        t = tree;
        if (!t) return;
        t->SetBranchStatus("*", 0);
        const char* need[] = { "run_id", "event_id", "cluster_id", "file_id",
                               "pdg", "first_state", "last_state", "generation",
                               "mcuniqueid", "motherid", "state_known",
                               "is_contributor" };
        for (Int_t i = 0; i < 12; ++i)
            if (t->GetBranch(need[i])) t->SetBranchStatus(need[i], 1);
        t->SetBranchAddress("run_id",      &key.run);
        t->SetBranchAddress("event_id",    &key.ev);
        t->SetBranchAddress("cluster_id",  &key.cl);
        if (t->GetBranch("file_id"))
            t->SetBranchAddress("file_id", &curFile);
        t->SetBranchAddress("pdg",         &pdg);
        t->SetBranchAddress("first_state", &fs);
        t->SetBranchAddress("last_state",  &ls);
        t->SetBranchAddress("generation",  &gen);
        t->SetBranchAddress("mcuniqueid",  &id);
        t->SetBranchAddress("motherid",    &mother);
        t->SetBranchAddress("state_known", &known);
        if (t->GetBranch("is_contributor"))
            t->SetBranchAddress("is_contributor", &contrib);
        n = t->GetEntries();
    }

    Bool_t next()
    {
        if (!t || idx >= n) return kFALSE;
        t->GetEntry(idx++);
        key.file = curFile;
        return kTRUE;
    }
};

void TreeStatisticsViewer(
    const TString& inFile  = "spdroot_mephi/dataset_labeled/minbias/StandardLabelDatasetFullMC.root",
    const TString& outHtml = "spdroot_mephi/GlobalFilterResults/TreeViewer/tree_viewer.html",
    Double_t       ptMin   = 0.0,
    Double_t       enMin   = 0.0,
    Double_t       enMax   = 1e30,
    Long64_t       maxClusters = -1,
    Long64_t       maxTreesPerClass = 1000,
    Double_t       enDatasetMin = 0.0)
{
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

    /* ---------------- dataset metadata (optional, AddMetadata.C) ------------- */
    /* A dataset may carry a 'metadata' tree with key/value rows of std::string.
       After a hadd several blocks (raw/labeled/merged) can be present: the
       newest one, by created_unix, is used.  The block is only displayed; it
       does not change the scan below. */

    std::map<std::string, std::string> dsMeta;
    TTree* tMeta = (TTree*)fin->Get("metadata");
    if (tMeta) {
        std::string* mKey = new std::string();
        std::string* mVal = new std::string();
        std::string* mId  = new std::string();
        Long64_t     mUnix = 0;
        Bool_t       hasUnix = kFALSE;
        tMeta->SetBranchAddress("key",   &mKey);
        tMeta->SetBranchAddress("value", &mVal);
        if (tMeta->GetBranch("meta_id"))      tMeta->SetBranchAddress("meta_id", &mId);
        if (tMeta->GetBranch("created_unix")) {
            tMeta->SetBranchAddress("created_unix", &mUnix);
            hasUnix = kTRUE;
        }
        std::map<std::string, Long64_t> blockTime;
        std::map<std::string, std::map<std::string, std::string> > blockKV;
        for (Long64_t i = 0; i < tMeta->GetEntries(); ++i) {
            tMeta->GetEntry(i);
            std::string id = mId->empty() ? std::string("block0") : *mId;
            blockTime[id] = hasUnix ? mUnix : i + 1;
            blockKV[id][*mKey] = *mVal;
        }
        std::string bestId;
        Long64_t bestTime = -1;
        for (std::map<std::string, Long64_t>::iterator it = blockTime.begin();
             it != blockTime.end(); ++it)
            if (it->second > bestTime) { bestTime = it->second; bestId = it->first; }
        if (!bestId.empty()) dsMeta = blockKV[bestId];
        delete mKey; delete mVal; delete mId;
    }

    /* Pre-cuts declared by the dataset itself (AddMetadata.C).  A cut counts
       only when its switch says so and the threshold parses to a positive
       number; a missing key or an "NA" value means "this dataset had no such
       cut" and nothing is shown.  A threshold passed by the caller still wins
       for the energy window. */
    Bool_t   metaPtUsed = (ts_metaGet(dsMeta, "param.use_pt_filter") == "1");
    Bool_t   metaEnUsed = (ts_metaGet(dsMeta, "param.use_energy_filter") == "1");
    Double_t metaPtThr  = ts_metaNum(dsMeta, "param.pt_threshold", 0.0);
    Double_t metaEnThr  = ts_metaNum(dsMeta, "param.energy_threshold", 0.0);
    Double_t ptDatasetMin = (metaPtUsed && metaPtThr > 0.0) ? metaPtThr : 0.0;
    if (enDatasetMin <= 0.0 && metaEnUsed && metaEnThr > 0.0)
        enDatasetMin = metaEnThr;

    /* --------------------------- merge join scan ----------------------------- */
    /* Both trees are sorted by (file_id, run_id, event_id, cluster_id) and the
       mcparts rows of one cluster are contiguous, so the clusters tree can
       drive a streaming merge join: only the current cluster's nodes and the
       running aggregates are kept in memory. */

    tClusters->SetBranchStatus("*", 0);
    const char* clNeed[] = { "run_id", "event_id", "cluster_id", "file_id",
                             "energy", "eta", "n_cells", "label" };
    for (Int_t i = 0; i < 8; ++i)
        if (tClusters->GetBranch(clNeed[i]))
            tClusters->SetBranchStatus(clNeed[i], 1);

    Int_t    cl_run = 0, cl_ev = 0, cl_id = 0, cl_ncells = 0, cl_label = 0;
    Int_t    cl_file = -1;
    Double_t cl_e = 0, cl_eta = 0;

    tClusters->SetBranchAddress("run_id",     &cl_run);
    tClusters->SetBranchAddress("event_id",   &cl_ev);
    tClusters->SetBranchAddress("cluster_id", &cl_id);
    if (tClusters->GetBranch("file_id"))
        tClusters->SetBranchAddress("file_id", &cl_file);
    tClusters->SetBranchAddress("energy",     &cl_e);
    tClusters->SetBranchAddress("eta",        &cl_eta);
    tClusters->SetBranchAddress("n_cells",    &cl_ncells);
    tClusters->SetBranchAddress("label",      &cl_label);

    std::map<Int_t, std::map<std::string, TsStat> > byClass;
    TsPack pack;

    Long64_t nClusters = 0, nRows = 0, nAdded = 0, nCut = 0, nEmpty = 0;
    Long64_t nOrphan = 0;
    Double_t eSum = 0.0, eMin = 1e30, eMax = -1e30;
    Long64_t cellsSum = 0;
    /* events are counted on the fly: the clusters are sorted by
       (file_id, run_id, event_id, cluster_id), so a new event starts whenever
       that key changes (a 90M-cluster file would need 720 MB for a key list) */
    Long64_t nEvents = 0;
    Int_t    lastEvFile = 0, lastEvRun = 0, lastEvId = 0;

    TsMcCursor mc;
    mc.bind(tMCParts);
    Bool_t have = mc.next();

    Long64_t nC = tClusters->GetEntries();
    if (maxClusters >= 0 && maxClusters < nC) nC = maxClusters;

    for (Long64_t ic = 0; ic < nC; ++ic) {
        tClusters->GetEntry(ic);

        TsKey ck;
        ck.file = cl_file; ck.run = cl_run; ck.ev = cl_ev; ck.cl = cl_id;

        /* rows of clusters that are not in the clusters tree (should be 0) */
        while (have && ts_keyCmp(mc.key, ck) < 0) { ++nOrphan; have = mc.next(); }

        pack.clear();
        Bool_t hasRows = kFALSE;
        while (have && ts_keyCmp(mc.key, ck) == 0) {
            ++nRows;
            if (!(mc.known != 0)) ++nAdded;
            /* a repeated mcuniqueid keeps the last row, as the map did */
            Int_t rep = pack.indexOf(mc.id);
            if (rep < 0) {
                rep = pack.size();
                pack.uid.push_back(mc.id);
                pack.mother.push_back(mc.mother);
                pack.pdg.push_back(mc.pdg);
                pack.fs.push_back(mc.fs);
                pack.ls.push_back(mc.ls);
                pack.gen.push_back(mc.gen);
                pack.known.push_back(0);
                pack.contrib.push_back(0);
            }
            pack.mother[rep]  = mc.mother;
            pack.pdg[rep]     = mc.pdg;
            pack.fs[rep]      = mc.fs;
            pack.ls[rep]      = mc.ls;
            pack.gen[rep]     = mc.gen;
            pack.known[rep]   = (mc.known != 0);
            pack.contrib[rep] = (mc.contrib != 0);
            hasRows = kTRUE;
            have = mc.next();
        }

        for (Int_t i = 0; i < pack.size(); ++i) {
            Int_t m = pack.mother[i];
            if (m >= 0 && (m == pack.uid[i] || pack.motherIndex(i) < 0)) ++nCut;
        }

        /* pT of the cluster itself, from the clusters tree only:
           pT = E / cosh(eta) = E * sin(theta) */
        Double_t pt = (cl_e > 0.0) ? cl_e / std::cosh(cl_eta) : 0.0;
        if (ptMin > 0.0 && !(pt > ptMin)) continue;
        if (enMin > 0.0 && !(cl_e > enMin)) continue;
        if (enMax < 1e29 && !(cl_e < enMax)) continue;

        if (nClusters == 0 || cl_file != lastEvFile ||
            cl_run != lastEvRun || cl_ev != lastEvId)
            ++nEvents;
        lastEvFile = cl_file; lastEvRun = cl_run; lastEvId = cl_ev;
        ++nClusters;
        eSum += cl_e;
        if (cl_e < eMin) eMin = cl_e;
        if (cl_e > eMax) eMax = cl_e;
        cellsSum += cl_ncells;
        if (!hasRows) ++nEmpty;

        Int_t levels = 0, nLeaves = 0, nContrib = 0, nRoots = 0;
        std::string leaves, roots;
        std::string tree = ts_renderForestPack(pack, levels, nLeaves, nContrib,
                                               nRoots, leaves, roots);
        TsStat& s = byClass[cl_label][tree];
        if (s.count == 0) {
            s.levels = levels;
            s.nContrib = nContrib;
            s.nRoots = nRoots;
            s.leaves = leaves;
            s.roots = roots;
        }
        s.count++;
        s.sumE += cl_e;
        s.sumCells += cl_ncells;
    }
    /* rows left after a partial (maxClusters) run are not orphans: only a run
       that consumed the whole clusters tree can judge them */
    if (maxClusters < 0 || maxClusters >= tClusters->GetEntries())
        while (have) { ++nOrphan; have = mc.next(); }

    TString dir = outHtml;
    if (dir.Last('/') >= 0) dir = dir(0, dir.Last('/'));
    if (dir.Length() && gSystem->AccessPathName(dir.Data(), kFileExists))
        gSystem->mkdir(dir.Data(), kTRUE);

    /* ------------- per-class tables for the HTML (top-N, optional) ----------- */
    /* A big sample can produce over a million distinct trees; the HTML then
       becomes unusable, while the CSV stays the full record.  maxTreesPerClass
       limits the tables to the most populated trees (0 = keep everything;
       default 1000 per class). */

    std::map<Int_t, std::vector<const std::pair<const std::string, TsStat>*> > htmlTrees;
    Long64_t nShown = 0;
    for (std::map<Int_t, std::map<std::string, TsStat> >::iterator c = byClass.begin();
         c != byClass.end(); ++c) {
        std::vector<const std::pair<const std::string, TsStat>*>& v = htmlTrees[c->first];
        v.reserve(c->second.size());
        for (std::map<std::string, TsStat>::const_iterator t = c->second.begin();
             t != c->second.end(); ++t)
            v.push_back(&(*t));
        if (maxTreesPerClass > 0 && (Long64_t)v.size() > maxTreesPerClass) {
            std::sort(v.begin(), v.end(), ts_statGreater);
            v.resize((size_t)maxTreesPerClass);
        }
        nShown += (Long64_t)v.size();
    }

    /* --------------------------------- CSV ----------------------------------- */

    TString outCsv = outHtml;
    if (outCsv.EndsWith(".html")) outCsv.ReplaceAll(".html", ".csv");
    else outCsv += ".csv";

    {
        std::ofstream csv(outCsv.Data());
        if (csv) {
            csv << "label,label_name,tree,clusters,share_class,share_all,mean_E,mean_cells,levels,leaves,roots,contributors,roots_count\n";
            csv << std::scientific;
            for (std::map<Int_t, std::map<std::string, TsStat> >::iterator c =
                     byClass.begin(); c != byClass.end(); ++c) {
                Long64_t cls = 0;
                for (std::map<std::string, TsStat>::iterator t = c->second.begin();
                     t != c->second.end(); ++t) cls += t->second.count;
                for (std::map<std::string, TsStat>::iterator t = c->second.begin();
                     t != c->second.end(); ++t) {
                    csv << c->first << "," << ts_labelName(c->first) << ",\""
                        << t->first << "\"," << t->second.count << ","
                        << (cls ? (Double_t)t->second.count / cls : 0.0) << ","
                        << (nClusters ? (Double_t)t->second.count / nClusters : 0.0)
                        << "," << t->second.sumE / t->second.count
                        << "," << t->second.sumCells / t->second.count
                        << "," << t->second.levels
                        << ",\"" << t->second.leaves << "\",\"" << t->second.roots << "\","
                        << t->second.nContrib << "," << t->second.nRoots << "\n";
                }
            }
            csv.close();
            std::cout << "Saved " << outCsv << std::endl;
        }
    }

    /* --------------------------------- JSON ---------------------------------- */

    FileStat_t st;
    std::string fileSize = "?";
    std::string fileTime = "?";
    if (gSystem->GetPathInfo(inFile.Data(), st) == 0) {
        fileSize = std::string(Form("%.1f MB", st.fSize / 1048576.0));
        TDatime dt(st.fMtime);
        fileTime = std::string(dt.AsString());
    }

    Long64_t nTrees = 0;
    for (std::map<Int_t, std::map<std::string, TsStat> >::iterator c =
             byClass.begin(); c != byClass.end(); ++c)
        nTrees += (Long64_t)c->second.size();

    std::ostringstream js;
    js << "{\n";
    js << "  \"generated\": \"" << ts_json(TDatime().AsString()) << "\",\n";
    js << "  \"meta_clusters\": " << nClusters << ",\n";
    js << "  \"meta\": [\n";
    js << "    [\"input\", \"" << ts_json(inFile.Data()) << "\"],\n";
    js << "    [\"size\", \"" << fileSize << "\"],\n";
    js << "    [\"modified\", \"" << ts_json(fileTime) << "\"],\n";
    js << "    [\"events\", \"" << nEvents << "\"],\n";
    js << "    [\"clusters\", \"" << nClusters << "\"],\n";
    /* one row with the filters applied by the viewer itself */
    std::string vf;
    if (ptMin > 0.0)
        vf = std::string("pt > ") + ts_num(ptMin, 2) + " GeV (cluster, E/cosh(eta))";
    if (enMin > 0.0 || enMax < 1e29) {
        if (!vf.empty()) vf += "; ";
        if (enMin > 0.0 && enMax < 1e29)
            vf += "E in (" + ts_num(enMin, 2) + ", " + ts_num(enMax, 2) + ") GeV";
        else if (enMin > 0.0)
            vf += "E > " + ts_num(enMin, 2) + " GeV";
        else
            vf += "E < " + ts_num(enMax, 2) + " GeV";
    }
    if (vf.empty()) vf = "none";
    js << "    [\"viewer filters\", \"" << ts_json(vf) << "\"],\n";
    js << "    [\"clusters/event\", \"" << ts_num(nEvents ? (Double_t)nClusters / nEvents : 0, 2) << "\"],\n";
    js << "    [\"mcparts rows\", \"" << nRows << "\"],\n";
    js << "    [\"rows from fData\", \"" << (nRows - nAdded) << "\"],\n";
    js << "    [\"added ancestors\", \"" << nAdded << "\"],\n";
    js << "    [\"rows cut at parton (mother outside cluster)\", \"" << nCut << "\"],\n";
    js << "    [\"clusters without rows\", \"" << nEmpty << "\"],\n";
    js << "    [\"mcparts rows without cluster\", \"" << nOrphan << "\"],\n";
    js << "    [\"distinct trees\", \"" << nTrees << "\"],\n";
    if (maxTreesPerClass > 0 && nShown < nTrees)
        js << "    [\"trees on page\", \"" << nShown << " of " << nTrees
           << " (top by clusters; full list in CSV)\"],\n";
    if (nClusters)
        js << "    [\"energy min/mean/max, GeV\", \"" << ts_num(eMin, 3) << " / "
           << ts_num(eSum / nClusters, 3) << " / " << ts_num(eMax, 3) << "\"],\n";
    else
        js << "    [\"energy min/mean/max, GeV\", \"n/a (no cluster passes the cuts)\"],\n";
    js << "    [\"mean n_cells\", \"" << ts_num(nClusters ? (Double_t)cellsSum / nClusters : 0, 2) << "\"],\n";
    js << "    [\"labels\", \"" << ts_json("0..8") << "\"]";

    /* provenance and pre-cut rows declared by the dataset itself */
    std::vector<std::pair<std::string, std::string> > extra;
    if (!dsMeta.empty()) {
        const char* prov[] = { "chain.stage", "chain.input_label",
                               "chain.files_merged", "source.generator",
                               "producer.macro", "producer.created",
                               "producer.root_version" };
        for (Int_t i = 0; i < 7; ++i) {
            std::string v = ts_metaGet(dsMeta, prov[i]);
            if (!v.empty()) extra.push_back(std::make_pair(std::string(prov[i]), v));
        }
        if (ptDatasetMin > 0.0)
            extra.push_back(std::make_pair(
                std::string("pt cut"),
                std::string("> ") + ts_num(ptDatasetMin, 2) + " GeV (applied at labeling)"));
        if (enDatasetMin > 0.0)
            extra.push_back(std::make_pair(
                std::string("energy cut"),
                std::string("> ") + ts_num(enDatasetMin, 2) + " GeV (applied at labeling)"));
        std::string cin  = ts_metaGet(dsMeta, "count.clusters_in");
        std::string drop = ts_metaGet(dsMeta, "count.clusters_pt_dropped");
        if (cin == "NA") cin.clear();
        if (drop == "NA") drop.clear();
        if (!cin.empty()) {
            std::string v = cin + " clusters before the cut";
            if (!drop.empty()) v += " (" + drop + " dropped)";
            extra.push_back(std::make_pair(std::string("clusters before that cut"), v));
        }
    }
    for (size_t i = 0; i < extra.size(); ++i)
        js << ",\n    [\"" << ts_json(extra[i].first) << "\", \""
           << ts_json(extra[i].second) << "\"]";
    js << "\n";
    js << "  ],\n";
    js << "  \"notes\": [\n";
    js << "    \"Файл: " << ts_json(gSystem->BaseName(inFile.Data())) << " — MarkedDataset, деревья собраны по полной MC-истине (MCParticles).\",\n";
    js << "    \"Объём: " << nEvents << " событий, " << nClusters << " кластеров, " << nRows << " строк mcparts.\",\n";
    if (enDatasetMin > 0.0)
        js << "    \"Внимание: сам датасет уже обрезан по энергии — кластеры с E <= "
           << ts_num(enDatasetMin, 2)
           << " ГэВ в него не попали, поэтому все числа ниже относятся только к E > "
           << ts_num(enDatasetMin, 2) << " ГэВ.\",\n";
    if (ptDatasetMin > 0.0)
        js << "    \"Внимание: сам датасет уже обрезан по pT кластера — кластеры с pT = E/cosh(eta) <= "
           << ts_num(ptDatasetMin, 2)
           << " ГэВ в него не попали (это отбор при разметке, просмотрщик его не добавляет); "
           << "все числа ниже относятся только к pT > " << ts_num(ptDatasetMin, 2)
           << " ГэВ.\",\n";
    js << "    \"Метки: LabelFilterRawDataset.C, классы 0..6 (0 charged ... 6 other).\",\n";
    js << "    \"Дерево: предки по motherid добавлены до первичной частицы генератора (gen=0); партоны/системы не записаны.\",\n";
    js << "    \"Состояния: [first_state,last_state] из fData; у добавленных предков state_known=0 и в дереве стоит [gen=g].\",\n";
    js << "    \"Обрезка: если настоящая мать не попала в кластер (партонный разрыв), узел становится корнем леса.\",\n";
    js << "    \"Фильтры: «уровней» (корень = 1; omega(gamma()) = 2); «частица» — лист (по умолчанию), корень или любая, регистронезависимо.\",\n";
    js << "    \"pT-фильтр: pT кластера = E / cosh(eta) по ветвям energy и eta дерева clusters; mcparts для отбора не используется.\",\n";
    js << "    \"Энергетический отбор применён при генерации: кластеры с энергией вне окна исключены, вся статистика ниже пересчитана по оставшимся.\",\n";
    js << "    \"«Частиц» — в режиме «вкладчики» число строк с is_contributor=1 (реально давших энергию), в режиме «корни» — число независимых цепочек леса.\"\n";
    js << "  ],\n";
    js << "  \"classes\": [\n";

    Bool_t firstClass = kTRUE;
    for (Int_t l = 0; l < 9; ++l) {
        std::map<std::string, TsStat>* cm = byClass.count(l) ? &byClass[l] : 0;
        Long64_t cls = 0;
        if (cm)
            for (std::map<std::string, TsStat>::iterator t = cm->begin();
                 t != cm->end(); ++t) cls += t->second.count;
        if (!firstClass) js << ",\n";
        firstClass = kFALSE;
        js << "    {\"id\": " << l << ", \"name\": \""
           << ts_json(ts_labelName(l)) << "\", \"clusters\": " << cls
           << ", \"share\": " << (nClusters ? (Double_t)cls / nClusters : 0.0)
           << ", \"trees_total\": " << (cm ? (Long64_t)cm->size() : (Long64_t)0)
           << ", \"trees\": [\n";
        Bool_t firstTree = kTRUE;
        if (htmlTrees.count(l))
            for (size_t k = 0; k < htmlTrees[l].size(); ++k) {
                const std::string& tree = htmlTrees[l][k]->first;
                const TsStat&     st   = htmlTrees[l][k]->second;
                if (!firstTree) js << ",\n";
                firstTree = kFALSE;
                js << "      [\"" << ts_json(tree) << "\", " << st.count
                   << ", " << ts_num(st.sumE / st.count, 4)
                   << ", " << ts_num(st.sumCells / st.count, 4)
                   << ", " << st.levels
                   << ", \"" << ts_json(st.leaves) << "\""
                   << ", \"" << ts_json(st.roots) << "\""
                   << ", " << st.nContrib << ", " << st.nRoots << "]";
            }
        js << "\n    ]}";
    }
    js << "\n  ]\n}\n";

    /* --------------------------------- HTML ---------------------------------- */

    std::ofstream html(outHtml.Data());
    if (!html) {
        std::cerr << "ERROR: cannot write " << outHtml << std::endl;
        delete fin;
        return;
    }

    html << R"HTML(<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Деревья частиц в кластерах — MC truth</title>
<style>
 :root{--bg:#f6f7f9;--card:#fff;--ink:#1f2430;--muted:#6b7280;--line:#e4e7ec;--chip:#eef2f7;}
 *{box-sizing:border-box}
 body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.45 -apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif}
 header{padding:24px 28px 6px}
 h1{margin:0 0 4px;font-size:20px}
 .sub{color:var(--muted);font-size:12.5px;margin-bottom:14px}
 .grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(225px,1fr));gap:8px}
 .kv{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:8px 10px}
 .kv .k{color:var(--muted);font-size:10.5px;text-transform:uppercase;letter-spacing:.04em}
 .kv .v{font-variant-numeric:tabular-nums;font-size:13.5px;overflow-wrap:anywhere}
 .notes{margin:12px 0 0;padding:10px 12px;background:#fffaf0;border:1px solid #f0e2bd;border-radius:8px;color:#5b4a17;font-size:12.5px}
 .notes ul{margin:4px 0 0 18px;padding:0}
 #classes{padding:10px 28px 30px}
 details.cls{background:var(--card);border:1px solid var(--line);border-radius:10px;margin:8px 0;overflow:hidden}
 details.cls>summary{cursor:pointer;padding:10px 14px;display:flex;gap:10px;align-items:baseline;list-style:none;user-select:none}
 details.cls>summary::-webkit-details-marker{display:none}
 details.cls[open]>summary{border-bottom:1px solid var(--line)}
 .cid{display:inline-block;min-width:22px;height:22px;line-height:22px;text-align:center;background:var(--chip);border-radius:6px;font-weight:600;font-size:12px}
 .cname{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:12.5px}
 .ccount{font-variant-numeric:tabular-nums;font-weight:600}
 .cshare,.ctrees{color:var(--muted);font-size:12px}
 .body{padding:8px 14px 14px}
 .ctr{display:flex;gap:8px;align-items:center;margin:4px 0 8px;flex-wrap:wrap}
 input.q,input.lmin,input.lmax,input.part,input.cmin,input.cmax,select{padding:6px 8px;border:1px solid var(--line);border-radius:7px;font:inherit;background:#fff}
 input.q{flex:1;min-width:180px;max-width:340px}
 input.lmin,input.lmax,input.cmin,input.cmax{width:105px}
 input.part{width:150px}
 .shown{color:var(--muted);font-size:12px;margin-left:auto}
 table{width:100%;border-collapse:collapse;font-size:13px}
 th,td{padding:4px 8px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}
 th:nth-child(2),td:nth-child(2){text-align:left}
 td.tree{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:12.5px;white-space:normal;word-break:break-word}
 thead th{position:sticky;top:0;background:var(--card);color:var(--muted);font-weight:600;font-size:11px;text-transform:uppercase;letter-spacing:.03em;z-index:1}
 .more{margin:8px 0 0;padding:6px 10px;border:1px solid var(--line);border-radius:7px;background:#fff;cursor:pointer;font:inherit}
 .more:hover{background:var(--chip)}
 footer{padding:0 28px 30px;color:var(--muted);font-size:12px}
</style>
</head>
<body>
<header>
 <h1>Деревья частиц в кластерах — полная MC-истина</h1>
 <div class="sub" id="sub"></div>
 <div class="grid" id="meta"></div>
 <div class="notes" id="notes"></div>
</header>
<div id="classes"></div>
<footer id="foot"></footer>
<script>
const DATA = )HTML";

    html << js.str();

    html << R"HTML(;

const fmt = n => Number(n).toLocaleString('ru-RU');
const pct = x => (100 * x).toFixed(2) + ' %';
const esc = s => s.replace(/[&<>"]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));

document.getElementById('sub').textContent =
  'Кластеры ECAL, восстановленные до первичной частицы генератора. ' +
  DATA.meta.length + ' параметров датасета, ' + DATA.classes.length + ' классов.';
document.getElementById('meta').innerHTML = DATA.meta.map(([k, v]) =>
  '<div class="kv"><div class="k">' + esc(k) + '</div><div class="v">' + esc(v) + '</div></div>').join('');
document.getElementById('notes').innerHTML =
  '<b>Методика</b><ul>' + DATA.notes.map(n => '<li>' + esc(n) + '</li>').join('') + '</ul>';
document.getElementById('foot').textContent = 'Сгенерировано ' + DATA.generated;

const host = document.getElementById('classes');
DATA.classes.forEach(c => {
  const det = document.createElement('details');
  det.className = 'cls';
  const sm = document.createElement('summary');
  sm.innerHTML = '<span class="cid">' + c.id + '</span>' +
    '<span class="cname">' + esc(c.name) + '</span>' +
    '<span class="ccount">' + fmt(c.clusters) + '</span>' +
    '<span class="cshare">' + pct(c.share) + '</span>' +
    '<span class="ctrees">' +
    (c.trees_total && c.trees_total !== c.trees.length
       ? fmt(c.trees.length) + ' из ' + fmt(c.trees_total)
       : fmt(c.trees.length)) + ' деревьев</span>';
  det.appendChild(sm);
  const body = document.createElement('div');
  body.className = 'body';
  const ctr = document.createElement('div');
  ctr.className = 'ctr';
  ctr.innerHTML = '<input class="q" placeholder="фильтр по дереву…">' +
    '<input class="lmin" type="number" min="1" placeholder="уровней от">' +
    '<input class="lmax" type="number" min="1" placeholder="до">' +
    '<select class="pmode"><option value="leaf">лист</option>' +
    '<option value="root">корень</option><option value="any">любая</option></select>' +
    '<input class="part" placeholder="частица: gamma">' +
    '<select class="cmode"><option value="contrib">вкладчики</option>' +
    '<option value="roots">корни</option></select>' +
    '<input class="cmin" type="number" min="1" placeholder="частиц от">' +
    '<input class="cmax" type="number" min="1" placeholder="до">' +
    '<select class="sort"><option value="count">по количеству</option>' +
    '<option value="name">по имени</option></select>' +
    '<span class="shown"></span>';
  body.appendChild(ctr);
  const tbl = document.createElement('div');
  body.appendChild(tbl);
  det.appendChild(body);
  host.appendChild(det);

  const st = { q: '', sort: 'count', limit: 500, done: false,
               lmin: 0, lmax: 0, pmode: 'leaf', part: '',
               cmin: 0, cmax: 0, cmode: 'contrib' };
  const qEl = ctr.querySelector('.q');
  const sEl = ctr.querySelector('.sort');
  const lminEl = ctr.querySelector('.lmin');
  const lmaxEl = ctr.querySelector('.lmax');
  const pmEl = ctr.querySelector('.pmode');
  const partEl = ctr.querySelector('.part');
  const cmEl = ctr.querySelector('.cmode');
  const cminEl = ctr.querySelector('.cmin');
  const cmaxEl = ctr.querySelector('.cmax');
  const shownEl = ctr.querySelector('.shown');

  function render() {
    let rows = c.trees;
    if (st.q) rows = rows.filter(r => r[0].toLowerCase().indexOf(st.q) >= 0);
    if (st.lmin > 0) rows = rows.filter(r => r[4] >= st.lmin);
    if (st.lmax > 0) rows = rows.filter(r => r[4] <= st.lmax);
    if (st.part) {
      const p = st.part;
      rows = rows.filter(r => {
        const src = st.pmode === 'root' ? r[6] : (st.pmode === 'any' ? r[0] : r[5]);
        return src.toLowerCase().indexOf(p) >= 0;
      });
    }
    if (st.cmin > 0 || st.cmax > 0) {
      const idx = st.cmode === 'roots' ? 8 : 7;
      rows = rows.filter(r => (st.cmin <= 0 || r[idx] >= st.cmin) &&
                              (st.cmax <= 0 || r[idx] <= st.cmax));
    }
    rows = rows.slice();
    if (st.sort === 'count') rows.sort((a, b) => b[1] - a[1]);
    else rows.sort((a, b) => a[0] < b[0] ? -1 : (a[0] > b[0] ? 1 : 0));

    const total = rows.length;
    const view = rows.slice(0, st.limit);
    let html = '<table><thead><tr><th>#</th><th>дерево</th><th>ур.</th><th>част.</th><th>кор.</th>' +
      '<th>кластеров</th><th>% класса</th><th>% всего</th><th>⟨E⟩, ГэВ</th><th>⟨cells⟩</th></tr></thead><tbody>';
    view.forEach((r, i) => {
      html += '<tr><td>' + (i + 1) + '</td>' +
        '<td class="tree">' + esc(r[0]) + '</td>' +
        '<td>' + r[4] + '</td>' +
        '<td>' + r[7] + '</td>' +
        '<td>' + r[8] + '</td>' +
        '<td>' + fmt(r[1]) + '</td>' +
        '<td>' + pct(r[1] / c.clusters) + '</td>' +
        '<td>' + pct(r[1] / DATA.meta_clusters) + '</td>' +
        '<td>' + Number(r[2]).toFixed(2) + '</td>' +
        '<td>' + Number(r[3]).toFixed(2) + '</td></tr>';
    });
    html += '</tbody></table>';
    tbl.innerHTML = html;
    shownEl.textContent = total > st.limit
      ? 'показано ' + fmt(st.limit) + ' из ' + fmt(total)
      : fmt(total) + ' деревьев';
    if (total > st.limit) {
      const b = document.createElement('button');
      b.className = 'more';
      b.textContent = 'показать все';
      b.onclick = () => { st.limit = total; render(); };
      tbl.appendChild(b);
    }
  }

  det.addEventListener('toggle', () => {
    if (det.open && !st.done) { st.done = true; render(); }
  });
  qEl.addEventListener('input', e => { st.q = e.target.value.toLowerCase(); st.limit = 500; render(); });
  sEl.addEventListener('change', e => { st.sort = e.target.value; render(); });
  lminEl.addEventListener('input', e => { st.lmin = parseInt(e.target.value) || 0; st.limit = 500; render(); });
  lmaxEl.addEventListener('input', e => { st.lmax = parseInt(e.target.value) || 0; st.limit = 500; render(); });
  pmEl.addEventListener('change', e => { st.pmode = e.target.value; render(); });
  partEl.addEventListener('input', e => { st.part = e.target.value.toLowerCase(); st.limit = 500; render(); });
  cmEl.addEventListener('change', e => { st.cmode = e.target.value; render(); });
  cminEl.addEventListener('input', e => { st.cmin = parseInt(e.target.value) || 0; st.limit = 500; render(); });
  cmaxEl.addEventListener('input', e => { st.cmax = parseInt(e.target.value) || 0; st.limit = 500; render(); });
});
</script>
</body>
</html>
)HTML";

    html.close();
    std::cout << "Saved " << outHtml << std::endl;
    delete fin;
    std::cout << "Clusters: " << nClusters
              << ", rows: " << nRows
              << ", added: " << nAdded
              << ", distinct trees: " << nTrees << std::endl;
}
