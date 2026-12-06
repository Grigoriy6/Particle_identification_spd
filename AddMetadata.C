// AddMetadata.C
//
// Embeds provenance metadata into the final labeled ROOT file as a `metadata`
// tree with denormalised columns:
//   meta_id/C  created/C  created_unix/L  stage/C  key/C  value/C
//
// Usage:
//   root -l -b -q 'AddMetadata.C("final.root","full_all_manifest.tsv",
//        "/afs/.../scripts/LabelFilterRawDataset.C",
//        "labeled","PYTHIA8 minbias, p+p, 27 GeV","v4174-dev",
//        1.0, 1, 0, 890000000, -1)'
//
// Optional trailing args:
//   events_processed (>=0 -> writes count.events_processed)
//   energy_threshold (<0 -> param.energy_threshold = NA)
//   input_label      (default "full_all"; used in chain.input_label/source.file)
//
// Example for a non-full_all generation:
//   AddMetadata.C(..., 1000, -1, "prompt_gamma_1000")
//
// Writes in UPDATE mode on a copy (cp -> UPDATE tmp -> mv) for crash safety.
// Replaces any existing `metadata` tree.

#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TROOT.h>
#include <TDatime.h>
#include <TMD5.h>
#include <TMath.h>
#include <TSystem.h>

static std::string am_num(Long64_t v) { return std::string(Form("%lld", v)); }
static std::string am_numd(double v)  { return std::string(Form("%g", v)); }

static Long64_t am_countLines(const char* path)
{
    std::ifstream in(path);
    Long64_t n = 0;
    std::string line;
    while (std::getline(in, line)) if (!line.empty()) n++;
    return n;
}

static std::string am_sha256(const char* path)
{
    TString cmd = Form("sha256sum '%s' 2>/dev/null | cut -d' ' -f1", path);
    TString out = gSystem->GetFromPipe(cmd);
    out.ReplaceAll("\n", "");
    out.ReplaceAll(" ", "");
    return std::string(out.Data());
}

void AddMetadata(const char* finalFile,
                 const char* manifest,
                 const char* macroPath,
                 const char* stage           = "labeled",
                 const char* generator       = "PYTHIA8 minbias, p+p, 27 GeV",
                 const char* spdroot         = "v4174-dev",
                 double      pt_threshold    = 1.0,
                 int         use_pt_filter   = 1,
                 int         use_energy_filter = 0,
                 Long64_t    clusters_in     = -1,
                 Long64_t    events_processed = -1,
                 double      energy_threshold = -1,
                 const char* input_label     = "full_all")
{
    /* -------- read counts / versions from the final file -------- */
    TFile* fr = TFile::Open(finalFile, "READ");
    if (!fr || fr->IsZombie()) { printf("ERROR: cannot open %s\n", finalFile); gSystem->Exit(1); }
    TTree* tc = (TTree*)fr->Get("clusters");
    TTree* te = (TTree*)fr->Get("cells");
    TTree* tm = (TTree*)fr->Get("mcparts");
    if (!tc) { printf("ERROR: no clusters tree\n"); gSystem->Exit(1); }
    Long64_t nClusters = tc->GetEntries();
    Long64_t nCells    = te ? te->GetEntries() : 0;
    Long64_t nMcparts  = tm ? tm->GetEntries() : 0;
    Int_t fileVersion  = fr->GetVersion();
    fr->Close();
    delete fr;

    Long64_t filesMerged = am_countLines(manifest);
    std::string inputLabel = (input_label && input_label[0]) ? input_label : "full_all";
    std::string manifestSha = am_sha256(manifest);
    std::string macroMd5;
    TMD5* md5 = TMD5::FileChecksum(macroPath);
    if (md5) { macroMd5 = std::string(md5->AsString()); delete md5; }
    else     { macroMd5 = "NA"; }

    Long64_t dropped = (clusters_in >= 0) ? (clusters_in - nClusters) : -1;

    /* -------- meta_id / timestamps -------- */
    TDatime dt;
    std::string created = std::string(Form("%04d-%02d-%02d %02d:%02d:%02d",
        dt.GetYear(), dt.GetMonth(), dt.GetDay(),
        dt.GetHour(), dt.GetMinute(), dt.GetSecond()));
    Long64_t createdUnix = (Long64_t)dt.Convert();
    std::string stamp = std::string(Form("%04d%02d%02dT%02d%02d%02d",
        dt.GetYear(), dt.GetMonth(), dt.GetDay(),
        dt.GetHour(), dt.GetMinute(), dt.GetSecond()));
    UInt_t h = (UInt_t)(createdUnix & 0xffffff) ^ (UInt_t)(nClusters & 0xffffff);
    TString tag = Form("%s", stage);
    if (use_pt_filter) tag += Form("_pt%d", (int)TMath::Floor(pt_threshold));
    std::string metaId = std::string(Form("%s:%s:%06x", tag.Data(), stamp.c_str(), h));

    /* -------- build key/value rows -------- */
    std::vector<std::pair<std::string,std::string> > rows;
    auto add = [&](const char* k, const std::string& v) { rows.push_back(std::make_pair(std::string(k), v)); };

    add("meta.schema_version", "1");
    add("schema.mcparts_version", "2");
    add("chain.stage", stage);
    add("chain.input_label", inputLabel + " (" + am_num(filesMerged) + " files)");
    add("chain.input_manifest", manifest);
    add("chain.input_manifest_sha256", manifestSha);
    add("chain.files_merged", am_num(filesMerged));
    add("chain.file_id_source", "row order (1-based) of chain.input_manifest");
    add("source.file", inputLabel + " (" + am_num(filesMerged) + " files; see manifest)");
    add("source.n_files", am_num(filesMerged));
    add("source.kind", "manifest");
    add("source.generator", generator);
    add("producer.spdroot", spdroot);
    add("producer.macro", gSystem->BaseName(macroPath));
    add("producer.macro_path", macroPath);
    add("producer.macro_md5", macroMd5);
    add("producer.created", created);
    add("producer.root_version", std::string(gROOT->GetVersion()));
    add("producer.file_version", am_num((Long64_t)fileVersion));
    add("param.pt_threshold", am_numd(pt_threshold));
    add("param.use_pt_filter", am_num(use_pt_filter));
    add("param.use_energy_filter", am_num(use_energy_filter));
    add("param.energy_threshold", (energy_threshold >= 0) ? am_numd(energy_threshold) : std::string("NA"));
    add("param.energy_filter_note", "pT = E/cosh(eta) <= E, so pT>1 implies E>1");
    add("param.label_rules_version", macroMd5);
    add("count.clusters", am_num(nClusters));
    add("count.cells", am_num(nCells));
    add("count.mcparts_rows", am_num(nMcparts));
    add("count.clusters_in", (clusters_in >= 0) ? am_num(clusters_in) : std::string("NA"));
    add("count.clusters_out", am_num(nClusters));
    add("count.clusters_pt_dropped", (dropped >= 0) ? am_num(dropped) : std::string("NA"));
    if (events_processed >= 0)
        add("count.events_processed", am_num(events_processed));

    /* -------- cp -> UPDATE on copy -> mv -------- */
    TString tmp = TString(finalFile) + ".meta.tmp";
    if (gSystem->CopyFile(finalFile, tmp, kTRUE) != 0) {
        printf("ERROR: copy %s -> %s failed\n", finalFile, tmp.Data()); gSystem->Exit(1);
    }

    TFile* f = TFile::Open(tmp, "UPDATE");
    if (!f || f->IsZombie()) { printf("ERROR: cannot open tmp for UPDATE\n"); gSystem->Exit(1); }
    f->Delete("metadata;*");

    TTree* mt = new TTree("metadata", "provenance metadata (key/value)");
    std::string bMetaId, bCreated, bStage, bKey, bValue;
    Long64_t bCreatedUnix = 0;
    mt->Branch("meta_id", &bMetaId);
    mt->Branch("created", &bCreated);
    mt->Branch("created_unix", &bCreatedUnix, "created_unix/L");
    mt->Branch("stage", &bStage);
    mt->Branch("key", &bKey);
    mt->Branch("value", &bValue);

    for (size_t i = 0; i < rows.size(); ++i) {
        bMetaId = metaId; bCreated = created; bCreatedUnix = createdUnix; bStage = stage;
        bKey = rows[i].first; bValue = rows[i].second;
        mt->Fill();
    }
    f->cd();
    mt->Write("", TObject::kOverwrite);
    f->Close();
    delete f;

    if (gSystem->Rename(tmp, finalFile) != 0) {
        printf("ERROR: rename %s -> %s failed\n", tmp.Data(), finalFile); gSystem->Exit(1);
    }

    printf("METADATA_OK file=%s meta_id=%s rows=%zu clusters=%lld cells=%lld mcparts=%lld clusters_in=%lld dropped=%lld\n",
           finalFile, metaId.c_str(), rows.size(), nClusters, nCells, nMcparts,
           clusters_in, dropped);
    gSystem->Exit(0);
}
