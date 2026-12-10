// Load JetCorrector.cc, JetUncertainty.cc and processForestSimple.C first.
// Synthetic checks of the control-region family (hUnfoldingRegion*):
//  - analysis_contract::dijetRegion against an independent classification, including region edges;
//  - region 1 == passesDijetSelection;
//  - membership, accounting (truth = response gen marginal + miss; measured = response reco marginal + fake),
//    Sumw2 and controlled/studied routing;
//  - the (recoRegion = 1) slice reproduces the extended response category by category;
//  - output keys and the contract string; the data-only TH3D is written for data only.
#include <stdexcept>
void test_unfolding_region() {
    TH1::AddDirectory(false);
    auto check = [](bool ok, const char *why) { if (!ok) throw std::runtime_error(why); };

    // 1. Region function: independent reference classification.
    auto reference = [](float l, float s, float el, float es, float dphi, float etaMax) {
        if (!(std::abs(el) <= etaMax && std::abs(es) <= etaMax && std::abs(dphi) >= 2.09439510239319549f)) return 0;
        if (l >= 50.f && s >= 40.f) return 1;
        if (l >= 50.f && s >= 35.f && s < 40.f) return 2;
        if (l >= 50.f && s >= 30.f && s < 35.f) return 3;
        if (l >= 40.f && l < 50.f && s >= 35.f) return 4;
        if (l >= 40.f && l < 50.f && s >= 30.f && s < 35.f) return 5;
        return 0;
    };
    const float pts[] = {25.f, 29.99f, 30.f, 34.99f, 35.f, 39.99f, 40.f, 45.f, 49.99f, 50.f, 60.f, 120.f};
    const float etas[] = {0.f, 1.9f, -1.9f, 1.91f};
    const float dphis[] = {3.14f, 2.0944f, 2.09f, 0.1f};
    int nFunction = 0;
    for (float l : pts) for (float s : pts) for (float el : etas) for (float es : etas) for (float dp : dphis) {
        if (s > l) continue;   // sorted pairs only
        const int r = analysis_contract::dijetRegion(l, s, el, es, dp, 1.9f);
        check(r == reference(l, s, el, es, dp, 1.9f), "dijetRegion vs reference");
        check((r == 1) == analysis_contract::passesDijetSelection(l, s, el, es, dp, 1.9f), "region 1 == signal");
        ++nFunction;
    }
    check(analysis_contract::dijetRegion(std::nanf(""), 40.f, 0.f, 0.f, 3.f, 1.9f) == 0, "NaN pT");

    // 2. Histogram filling through prepareUnfolding.
    Histograms hs; createHistograms(hs, true);
    auto makeReco = [](float pt, float eta, float phi) {
        RecoJet j{}; j.recoPt = j.refPtSmeared = pt; j.recoEta = eta; j.recoPhi = phi; j.refPt = pt; return j;
    };
    auto families = [&]() {
        return std::vector<RegionUnfoldingHistograms *>{&hs.unfoldingRegion, &hs.unfoldingRegionJerDefExtra,
                                                        &hs.unfoldingRegionControlled, &hs.unfoldingRegionStudied};
    };
    auto reset = [&]() {
        for (auto *e : {&hs.unfoldingExtended, &hs.unfoldingExtendedJerDefExtra,
                        &hs.unfoldingExtendedControlled, &hs.unfoldingExtendedStudied})
            for (int i = 0; i < nEtaCuts; ++i) {
                for (auto *h : {e->truth[i].get(), e->matchedTruth[i].get(), e->miss[i].get(), e->response[i].get()}) {
                    h->Reset(); h->Sumw2();
                }
                for (auto *h : {e->measured[i].get(), e->matchedMeasured[i].get(), e->fake[i].get()}) h->Reset();
            }
        for (auto *r : families())
            for (int i = 0; i < nEtaCuts; ++i) {
                for (auto *h : {r->truth[i].get(), r->miss[i].get(), r->response[i].get()}) { h->Reset(); h->Sumw2(); }
                for (auto *h : {r->measured[i].get(), r->fake[i].get()}) h->Reset();
            }
    };
    auto sparseValue = [](THnSparse *h, int *c) { auto k = h->GetBin(c, false); return k < 0 ? 0. : h->GetBinContent(k); };
    auto sparseError2 = [](THnSparse *h, int *c) { auto k = h->GetBin(c, false); return k < 0 ? 0. : h->GetBinError2(k); };
    auto verify = [&](RegionUnfoldingHistograms &r, ExtendedUnfoldingHistograms &e, int i,
                      bool truth, int genRegion, int recoRegion, float w) {
        const bool measured = recoRegion > 0;
        check(r.truth[i]->GetEntries() == (truth ? 1 : 0), "region truth membership");
        check(r.response[i]->GetEntries() == (truth && measured ? 1 : 0), "region response membership");
        check(r.miss[i]->GetEntries() == (truth && !measured ? 1 : 0), "region misses");
        check(r.measured[i]->GetEntries() == (measured ? 1 : 0), "region measured");
        check(r.fake[i]->GetEntries() == (measured && !truth ? 1 : 0), "region fakes");
        // truth accounting and the gen region coordinate
        int dims[3] = {0, 1, 2};
        auto responseTruth = std::unique_ptr<THnSparse>(r.response[i]->Projection(3, dims, "E"));
        for (Long64_t b = 0; b < r.truth[i]->GetNbins(); ++b) {
            int c[3]; const double v = r.truth[i]->GetBinContent(b, c);
            check(r.truth[i]->GetAxis(2)->GetBinCenter(c[2]) == genRegion, "gen region coordinate");
            check(v == w && r.truth[i]->GetBinError2(b) == w * w, "region truth weight/Sumw2");
            check(v == sparseValue(responseTruth.get(), c) + sparseValue(r.miss[i].get(), c), "region truth accounting");
            check(r.truth[i]->GetBinError2(b) == sparseError2(responseTruth.get(), c) + sparseError2(r.miss[i].get(), c),
                  "region truth Sumw2 partition");
        }
        // measured accounting (TH3: response reco marginal + fake)
        int rdims[3] = {3, 4, 5};
        auto responseReco = std::unique_ptr<THnSparse>(r.response[i]->Projection(3, rdims, "E"));
        double total = 0.;
        for (int b = 0; b < r.measured[i]->GetNcells(); ++b) {
            const double m = r.measured[i]->GetBinContent(b);
            if (m == 0.) continue;
            total += m;
            int bx, by, bz; r.measured[i]->GetBinXYZ(b, bx, by, bz);
            check(r.measured[i]->GetZaxis()->GetBinCenter(bz) == recoRegion, "reco region coordinate");
            int c[3] = {bx, by, bz};
            check(m == sparseValue(responseReco.get(), c) + r.fake[i]->GetBinContent(b), "region measured accounting");
        }
        check(total == (measured ? w : 0.), "region measured total");
        // identity with the extended family: reco region 1 slice, gen region 1 -> category 2, others -> 1
        double extendedResponse = 0., regionSlice = 0.;
        for (Long64_t b = 0; b < e.response[i]->GetNbins(); ++b) {
            int c[5]; const double v = e.response[i]->GetBinContent(b, c);
            extendedResponse += v;
            check(c[4] == (genRegion == 1 ? 2 : 1), "extended category vs gen region");
        }
        for (Long64_t b = 0; b < r.response[i]->GetNbins(); ++b) {
            int c[6]; const double v = r.response[i]->GetBinContent(b, c);
            if (r.response[i]->GetAxis(5)->GetBinCenter(c[5]) == 1) regionSlice += v;
        }
        check(extendedResponse == regionSlice, "extended response == region response, reco region 1");
        check(e.miss[i]->GetEntries() == (truth && recoRegion != 1 ? 1 : 0), "extended miss == region miss or CR");
    };

    int cases = 0;
    for (bool pp : {false, true}) for (bool pb : {false, true})
    for (bool controlled : {false, true}) for (float w : {2.5f, -.75f})
    for (int scenario = 0; scenario < 20; ++scenario) {
        reset(); isFillControlledSample = controlled;
        std::vector<GenJet> gen{{100.f, .2f, 0.f, -1.f}, {60.f, -.2f, 3.14f, -1.f}};
        std::vector<RecoJet> reco{makeReco(100, .2, 0), makeReco(60, -.2, 3.14)};
        if (scenario == 1) gen[1].pt = 37;                        // gen region 2
        if (scenario == 2) gen[1].pt = 32;                        // gen region 3
        if (scenario == 3) { gen[0].pt = 45; gen[1].pt = 41; }    // gen region 4
        if (scenario == 4) { gen[0].pt = 45; gen[1].pt = 31; }    // gen region 5
        if (scenario == 5) gen[1].pt = 25;                        // gen region 0
        if (scenario == 6) reco[1].refPtSmeared = 38;             // reco region 2
        if (scenario == 7) reco[1].refPtSmeared = 30;             // reco region 3 (lower edge)
        if (scenario == 8) { reco[0].refPtSmeared = 49.9f; reco[1].refPtSmeared = 40; }   // reco region 4
        if (scenario == 9) { reco[0].refPtSmeared = 40; reco[1].refPtSmeared = 34.9f; }   // reco region 5 (edges)
        if (scenario == 10) reco[1].refPtSmeared = 29.9f;         // reco region 0
        if (scenario == 11) { reco[1].refPtSmeared = 35; reco[1].recoPhi = .1; }  // CR pT, dphi fails
        if (scenario == 12) { reco[1].refPtSmeared = 35; reco[0].recoEta = 1.8; } // CR pT, eta may fail
        if (scenario == 13) reco.clear();
        if (scenario == 14) reco.resize(1);
        if (scenario == 15) gen.clear();
        if (scenario == 16) { gen.clear(); reco[1].refPtSmeared = 33; }          // CR fake
        if (scenario == 17) { gen[1].pt = 33; reco[1].refPtSmeared = 33; }       // CR to CR
        if (scenario == 18) { reco.push_back(makeReco(80, .8, 3.14)); }          // rank displacement
        if (scenario == 19) { gen[0].pt = 1500; gen[1].pt = 1200; }              // overflow, fiducial
        prepareUnfolding(pp, pb, true, w, gen, reco, hs.hGenDijetPtEtaCMVsRecoPtEtaCMArr,
            hs.hGenDijetPtEtaCMMissArr, hs.hRecoDijetPtEtaCMFakeArr, hs.hUnfoldingPairClassificationArr,
            nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, -1, nullptr, nullptr, nullptr,
            &hs.unfoldingExtended, &hs.unfoldingExtendedControlled, &hs.unfoldingExtendedStudied,
            &hs.unfoldingRegion, &hs.unfoldingRegionControlled, &hs.unfoldingRegionStudied);
        for (int i = 0; i < nEtaCuts; ++i) {
            // independent expectation from the sorted pairs
            auto sortedGen = gen; std::sort(sortedGen.begin(), sortedGen.end(), [](const GenJet &a, const GenJet &b) { return a.pt > b.pt; });
            auto sortedReco = reco; std::sort(sortedReco.begin(), sortedReco.end(), [](const RecoJet &a, const RecoJet &b) { return a.refPtSmeared > b.refPtSmeared; });
            const bool truth = gen.size() >= 2;
            const int genRegion = truth ? reference(sortedGen[0].pt, sortedGen[1].pt,
                etaCM(sortedGen[0].eta, analysis_contract::kNominalEtaShift, pb, true, pp),
                etaCM(sortedGen[1].eta, analysis_contract::kNominalEtaShift, pb, true, pp),
                deltaPhi(sortedGen[0].phi, sortedGen[1].phi), etaCuts[i]) : 0;
            const int recoRegion = reco.size() >= 2 ? reference(sortedReco[0].refPtSmeared, sortedReco[1].refPtSmeared,
                etaCM(sortedReco[0].recoEta, analysis_contract::kNominalEtaShift, pb, true, pp),
                etaCM(sortedReco[1].recoEta, analysis_contract::kNominalEtaShift, pb, true, pp),
                deltaPhi(sortedReco[0].recoPhi, sortedReco[1].recoPhi), etaCuts[i]) : 0;
            verify(hs.unfoldingRegion, hs.unfoldingExtended, i, truth, genRegion, recoRegion, w);
            verify(controlled ? hs.unfoldingRegionControlled : hs.unfoldingRegionStudied,
                   controlled ? hs.unfoldingExtendedControlled : hs.unfoldingExtendedStudied, i, truth, genRegion, recoRegion, w);
            verify(controlled ? hs.unfoldingRegionStudied : hs.unfoldingRegionControlled,
                   controlled ? hs.unfoldingExtendedStudied : hs.unfoldingExtendedControlled, i, false, 0, 0, w);
        }
        ++cases;
    }

    // 3. Caller modes through processRecoDijets (both JER families get a region fill).
    JERSmearingHelper jer;
    for (auto mode : {JERSmearingMode::Hybrid, JERSmearingMode::Stochastic, JERSmearingMode::TruthToPseudoReco})
    for (bool eta : {false, true}) for (int nr : {0, 1, 2}) {
        reset(); isFillControlledSample = true;
        std::vector<GenJet> gen{{100.f, .2f, 0.f, -1.f}, {60.f, -.2f, 3.14f, -1.f}};
        std::vector<RecoJet> reco{makeReco(100, .2, 0), makeReco(60, -.2, 3.14)}; reco.resize(nr);
        processRecoDijets(true, true, true, 1.f, reco, gen, hs, &jer, mode, eta);
        for (int i = 0; i < nEtaCuts; ++i) {
            verify(hs.unfoldingRegion, hs.unfoldingExtended, i, true, 1, nr == 2 ? 1 : 0, 1.f);
            verify(hs.unfoldingRegionJerDefExtra, hs.unfoldingExtendedJerDefExtra, i, true, 1, nr == 2 ? 1 : 0, 1.f);
            verify(hs.unfoldingRegionControlled, hs.unfoldingExtendedControlled, i, true, 1, nr == 2 ? 1 : 0, 1.f);
        }
        check(hs.hRecoDijetPtEtaCMRegion->GetEntries() == 0, "data region histogram not filled in MC");
    }

    // 4. Data path: the TH3D gets the JEC-corrected pair, region 1 == hRecoDijetPtEtaCM.
    {
        Histograms hd; createHistograms(hd, false);
        std::vector<GenJet> none;
        for (float sub : {60.f, 38.f, 31.f, 25.f}) {
            std::vector<RecoJet> reco{makeReco(100, .2, 0), makeReco(sub, -.2, 3.14)};
            for (auto &j : reco) j.refPt = -1.f;   // data jets carry no reference (ref histograms are MC-only)
            processRecoDijets(false, true, false, 1.f, reco, none, hd, &jer, JERSmearingMode::Hybrid, false);
        }
        check(hd.hRecoDijetPtEtaCMRegion->GetEntries() == 3, "data region entries");
        auto *z = hd.hRecoDijetPtEtaCMRegion->GetZaxis();
        auto regionSum = [&](int r) {
            return hd.hRecoDijetPtEtaCMRegion->Integral(0, -1, 0, -1, z->FindFixBin(r), z->FindFixBin(r));
        };
        check(regionSum(1) == 1 && regionSum(2) == 1 && regionSum(3) == 1, "data region classification");
        check(regionSum(1) == hd.hRecoDijetPtEtaCM->Integral(0, -1, 0, -1), "data region 1 == hRecoDijetPtEtaCM");
    }

    // 5. Output keys and contract (MC): 5 objects x 6 families x nEtaCuts (nominal, Controlled, Studied and the
    //    JerDefExtra full / Controlled / Studied copies added 2026-12-10); data TH3D absent in MC.
    TString path = "/tmp/jetAnalysis-unfolding-region.root";
    writeOutput(path, hs, true, JERSmearingMode::Hybrid, false);
    TFile file(path, "READ");
    check(file.Get("unfoldingRegionContract") != nullptr, "missing region metadata");
    check(file.Get("hRecoDijetPtEtaCMRegion") == nullptr, "data-only region histogram written in MC");
    int persisted = 0;
    for (auto *key : *file.GetListOfKeys())
        if (std::string(key->GetName()).find("hUnfoldingRegion") == 0) ++persisted;
    check(persisted == 5 * 6 * nEtaCuts, "missing region output keys");
    std::cout << "region unfolding: " << nFunction << " region-function points, " << cases
              << " fill cases, accounting, extended identity, caller modes, data path and "
              << persisted << " keys passed\n";
}
