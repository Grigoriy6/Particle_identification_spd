// ValidateFinal.C — comprehensive validation of a labeled pT-cut dataset.
//
// Usage (defaults match the 9899-file pT>1.0 GeV production):
//   root -l -b -q 'ValidateFinal.C("marked.root")'
//   root -l -b -q 'ValidateFinal.C("marked.root", 9899, 891154165, 39596000,
//        "<manifest_sha256>", "<macro_md5>", 1.0)'
//
// Checks: trees present, metadata present, file_id coverage, cluster-key
// uniqueness and file_id ordering, pT cut applied, mcparts subset of clusters,
// and metadata counters/hashes/params.
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <unordered_set>
#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TMath.h>
#include <TSystem.h>

static inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
static inline uint64_t ckey(int fid, int run, int ev, int cl) {
    return mix64((uint64_t)(uint32_t)fid) ^ (mix64((uint64_t)(uint32_t)run) << 1)
         ^ (mix64((uint64_t)(uint32_t)ev) << 2) ^ (mix64((uint64_t)(uint32_t)cl) << 3);
}

void ValidateFinal(const char* path,
                   Long64_t    expFiles        = 9899,
                   Long64_t    expClustersIn   = 891154165,
                   Long64_t    expEvents       = 39596000,
                   const char* expManifestSha  = "a9f2675c2736c8fbb170fa4738362b15e913135f91296ce821c22f274652ed23",
                   const char* expMacroMd5     = "bf3fe7828a89a17476f9e8e3ea70d185",
                   double      expMinPt        = 1.0,
                   bool        expAllFiles     = true)
{
    int fails = 0;
    auto chk = [&](bool ok, const char* what) {
        printf("%s %s\n", ok ? "OK  " : "FAIL", what);
        if (!ok) fails++;
    };

    TFile* f = TFile::Open(path, "READ");
    if (!f || f->IsZombie()) { printf("RESULT FAIL (cannot open)\n"); gSystem->Exit(2); }

    TTree* c = (TTree*)f->Get("clusters");
    TTree* e = (TTree*)f->Get("cells");
    TTree* m = (TTree*)f->Get("mcparts");
    TTree* md = (TTree*)f->Get("metadata");
    chk(c && e && m, "trees clusters/cells/mcparts present");
    chk(md != nullptr, "metadata tree present");
    if (!c || !e || !m || !md) { printf("RESULT FAIL\n"); gSystem->Exit(1); }

    Long64_t nC = c->GetEntries(), nE = e->GetEntries(), nM = m->GetEntries();
    printf("entries: clusters=%lld cells=%lld mcparts=%lld\n", nC, nE, nM);

    chk(c->GetBranch("label") && c->GetBranch("label_name"), "clusters has label/label_name");
    bool fidInRange = c->GetMinimum("file_id") >= 1.0 && c->GetMaximum("file_id") <= (double)expFiles;
    bool fidFull    = c->GetMinimum("file_id") == 1.0 && c->GetMaximum("file_id") == (double)expFiles;
    chk(fidInRange && (!expAllFiles || fidFull),
        expAllFiles ? "file_id min/max == 1..expFiles" : "file_id within 1..expFiles");

    // one pass: file_id coverage, key uniqueness, file_id non-decreasing
    std::unordered_set<uint64_t> cset;
    cset.reserve((size_t)nC * 2 + 16);
    Int_t fid, run, ev, cl;
    c->SetBranchAddress("file_id", &fid);
    c->SetBranchAddress("run_id", &run);
    c->SetBranchAddress("event_id", &ev);
    c->SetBranchAddress("cluster_id", &cl);
    Long64_t dup = 0, orderbad = 0;
    int prevfid = -1;
    std::unordered_set<int> fids;
    for (Long64_t i = 0; i < nC; ++i) {
        c->GetEntry(i);
        if (fid < prevfid) orderbad++;
        prevfid = fid;
        fids.insert(fid);
        if (!cset.insert(ckey(fid, run, ev, cl)).second) dup++;
    }
    printf("distinct_file_ids=%zu duplicates=%lld file_id_order_violations=%lld\n",
           fids.size(), dup, orderbad);
    chk(expAllFiles ? (fids.size() == (size_t)expFiles)
                    : (fids.size() > 0 && fids.size() <= (size_t)expFiles),
        expAllFiles ? "all expFiles file_ids present" : "file_ids non-empty subset of 1..expFiles");
    chk(dup == 0, "cluster keys unique");
    chk(orderbad == 0, "clusters ordered by non-decreasing file_id");

    // pT cut: no cluster with E/cosh(eta) <= expMinPt
    Long64_t bad_pt = c->GetEntries(Form("energy/TMath::CosH(eta) <= %g", expMinPt));
    printf("clusters with E/cosh(eta)<=%g: %lld\n", expMinPt, bad_pt);
    chk(bad_pt == 0, "no cluster below pT threshold");

    // mcparts keys subset of clusters
    m->SetBranchAddress("file_id", &fid);
    m->SetBranchAddress("run_id", &run);
    m->SetBranchAddress("event_id", &ev);
    m->SetBranchAddress("cluster_id", &cl);
    Long64_t missing = 0;
    for (Long64_t i = 0; i < nM; ++i) {
        m->GetEntry(i);
        if (cset.find(ckey(fid, run, ev, cl)) == cset.end()) missing++;
    }
    printf("mcparts rows without matching cluster: %lld\n", missing);
    chk(missing == 0, "all mcparts keys present in clusters");

    // metadata checks
    std::map<std::string, std::string> kv;
    std::unordered_set<std::string> keys;
    std::unordered_set<std::string> metaids;
    std::string *pMetaId = nullptr, *pCreated = nullptr, *pStage = nullptr, *pKey = nullptr, *pValue = nullptr;
    Long64_t sUnix = 0;
    md->SetBranchAddress("meta_id", &pMetaId);
    md->SetBranchAddress("created", &pCreated);
    md->SetBranchAddress("created_unix", &sUnix);
    md->SetBranchAddress("stage", &pStage);
    md->SetBranchAddress("key", &pKey);
    md->SetBranchAddress("value", &pValue);
    Long64_t nrows = 0, dupkeys = 0;
    for (Long64_t i = 0; i < md->GetEntries(); ++i) {
        md->GetEntry(i);
        nrows++;
        metaids.insert(*pMetaId);
        if (!keys.insert(*pKey).second) dupkeys++;
        kv[*pKey] = *pValue;
    }
    printf("metadata rows=%lld distinct_keys=%zu distinct_meta_ids=%zu dupkeys=%lld\n",
           nrows, keys.size(), metaids.size(), dupkeys);
    chk(nrows > 0 && metaids.size() == 1, "single metadata block");
    chk(dupkeys == 0, "metadata keys unique");

    auto eq = [&](const char* k, const std::string& want) {
        auto it = kv.find(k);
        bool ok = (it != kv.end() && it->second == want);
        if (!ok) printf("   %s = '%s' (want '%s')\n", k,
                        it == kv.end() ? "<missing>" : it->second.c_str(), want.c_str());
        return ok;
    };
    chk(eq("param.pt_threshold", Form("%g", expMinPt)), "param.pt_threshold matches");
    chk(eq("param.use_pt_filter", "1"), "param.use_pt_filter == 1");
    chk(eq("param.use_energy_filter", "0"), "param.use_energy_filter == 0");
    chk(kv.count("param.energy_threshold") == 1, "param.energy_threshold present");
    chk(eq("chain.files_merged", Form("%lld", expFiles)), "chain.files_merged matches");
    chk(eq("chain.input_manifest_sha256", expManifestSha), "manifest sha256 matches");
    chk(eq("producer.macro_md5", expMacroMd5), "macro md5 matches");
    chk(eq("param.label_rules_version", expMacroMd5), "label_rules_version matches");
    chk(eq("count.clusters", Form("%lld", nC)), "count.clusters == entries");
    chk(eq("count.cells", Form("%lld", nE)), "count.cells == entries");
    chk(eq("count.mcparts_rows", Form("%lld", nM)), "count.mcparts_rows == entries");
    chk(eq("count.clusters_in", Form("%lld", expClustersIn)), "count.clusters_in matches");
    chk(eq("count.clusters_out", Form("%lld", nC)), "count.clusters_out == entries");
    chk(eq("count.clusters_pt_dropped", Form("%lld", expClustersIn - nC)), "count.clusters_pt_dropped matches");
    chk(eq("count.events_processed", Form("%lld", expEvents)), "count.events_processed matches");

    printf("RESULT %s (fails=%d)\n", fails == 0 ? "OK" : "FAIL", fails);
    gSystem->Exit(fails == 0 ? 0 : 1);
}
