#ifndef TauPolarization_TauPolarization_h
#define TauPolarization_TauPolarization_h

#include <cstddef>
#include <vector>

#include <AnalyzerFramework/AnalyzerCore.h>

#include "MyCorrection.h"

// tau polarization in W -> tau nu,  tasks : 
//   GenStudy : generator-level polarimeter (MC only)
//   MuTauSR  : reco-level ttbar -> mu tau_h selection (data and MC).
//   MuTauCR  : control regions (RecoTausCR) anti-iso tau , Medium tau x >= 1 b / 0 b
//   ZMuMu    : Z -> mu mu + jets CR (ZMuMuEvents), DY modelling validation
//   ZTauTau  : Z -> tau_mu tau_h (ZTauTauEvents): 0 b jets, no jet-count requirement,
//              Medium (region 4) and anti-iso (region 5) tau_h; Phase C (DM1 TES, closure)
//   WTauDesign : W -> tau_h nu (Phase D, WTauEvents): one tau_h (loose DeepTau, WP levels stored), no
//              isolated lepton; single-tau (HPS180, PNet130) and MET trigger decisions stored. MC: no
//              trigger requirement unless --userflags TrgTau180; data (Tau stream): HPS180 or PNet130
class TauPolarization final : public AnalyzerCore {
public:
    void initializeAnalyzer() override;
    void executeEvent() override;

private:
    void RegisterTasks();

    void ValidateGenStudy();
    void BookGenStudy();
    void RunGenStudy();

    void BookMuTauSR();
    void BookMuTauCR();
    void BookZTauTau();
    // SR: RecoTaus (region 0); CR: RecoTausCR (regions 1 to 3); ZTT: ZTauTauEvents (4, 5)
    enum class MuTauMode { SR, CR, ZTT };
    void BindRecoFields(RNTupleHandle &h);
    void RunMuTau(MuTauMode mode);

    void BookZMuMu();
    void RunZMuMu();
    // W -> mu nu control region 
    void BookWMuNu();
    void RunWMuNu();
    struct WMuNuRow {
        float weight = 0.f;      // MC weight x trigger lumi x pileup x muon ID / iso / trigger SFs (1 on data)
        float muPt = 0.f, muEta = 0.f, muPhi = 0.f;
        int muCharge = 0;
        float met = 0.f, metPhi = 0.f, mT = 0.f, wPt = 0.f, dphi = 0.f;   // PUPPI MET; W pT = |pT(mu) + MET|
        int nJet = 0, nBJet = 0;
        float jet1Pt = 0.f;
        // fixed-WP b-tag event weight (BTV method 1a, ParT Medium, selected jets; not in `weight`, 1 on data) and,
        // with --userflags Syst, varied / nominal ratios of the b-tag (heavy, light) and pileup weights
        float btagWeight = 1.f;
        float wBtagHeavyUp = 1.f, wBtagHeavyDown = 1.f, wBtagLightUp = 1.f, wBtagLightDown = 1.f;
        float wPUUp = 1.f, wPUDown = 1.f;
        int nTauMedium = 0;      // tau_h (Medium vsJet, VVLoose vsE, VLoose vsMu), pT > 20 GeV, dR(mu) > 0.4
        float genWPt = -1.f;     // MC: pT of the generated W (last copy), -1 if none
    };
    WMuNuRow wmRow_;
    RNTupleHandle wMuNu_;

    // b-tag event weight of method 1a over jets passing `use`, with heavy / light variations (Syst only)
    struct BTagWeights { float nom = 1.f, hUp = 1.f, hDown = 1.f, lUp = 1.f, lDown = 1.f; };
    void AddBTagJet(BTagWeights &bw, float eta, float pt, int flav, bool tagged) const;
    // b-tag weight and the b-tag / pileup ratios into a W row (MC; ratios only with --userflags Syst)
    template <typename Row> void FillBTagPU(Row &row, const BTagWeights &bw, const Event &ev) const {
        if (IsDATA)
            return;
        row.btagWeight = bw.nom;
        if (!doSyst_)
            return;
        const auto ratio = [](float n, float v) { return n != 0.f ? v / n : 1.f; };
        row.wBtagHeavyUp = ratio(bw.nom, bw.hUp);
        row.wBtagHeavyDown = ratio(bw.nom, bw.hDown);
        row.wBtagLightUp = ratio(bw.nom, bw.lUp);
        row.wBtagLightDown = ratio(bw.nom, bw.lDown);
        const float nPU = myCorr->GetPUWeight(ev.nTrueInt());
        row.wPUUp = ratio(nPU, myCorr->GetPUWeight(ev.nTrueInt(), MyCorrection::variation::up));
        row.wPUDown = ratio(nPU, myCorr->GetPUWeight(ev.nTrueInt(), MyCorrection::variation::down));
    }
    void ValidateWTauDesign();
    void BookWTauDesign();
    void RunWTauDesign();
    struct WTauRow {
        float weight = 0.f;      // MC weight x pileup (no tau_h ID SFs, no luminosity); 1 on data
        // DeepTau 2018v2p5 WP levels of the selected tau_h (NanoAOD: vsJet / vsE 1 VVVLoose .. 8 VVTight,
        // vsMu 1 VLoose .. 4 Tight) and the ID SFs for every WP the 2024 POG file provides (vsE: VVLoose,
        // Tight only), so the WP combination of the single-tau trigger SF can be chosen in the scripts
        int idVsJet = 0, idVsE = 0, idVsMu = 0;
        // vsJet SFs depend on the vsE WP they are paired with: M / T with vsE VVLoose (sfVsJetM) or Tight (..eT)
        float sfVsJetM = 1.f, sfVsJetMeT = 1.f, sfVsJetT = 1.f, sfVsEVVL = 1.f, sfVsET = 1.f, sfVsMuVL = 1.f, sfVsMuT = 1.f;
        float tauPt = 0.f, tauPtTesUp = 0.f, tauPtTesDown = 0.f, tauEta = 0.f, tauPhi = 0.f;
        int tauDM = -1, tauDMUParT = -1, tauCharge = 0;
        bool tauVsETight = false;// vsE Tight (selection uses VVLoose)
        bool tauPassMedium = false;// vsJet Medium (selection: VVLoose; fails Medium = fake-factor application region)
        float leadTkRatio = -1.f;
        float upsilon = -9.f, upsilonTesUp = -9.f, upsilonTesDown = -9.f;
        int nTau = 0;            // tau_h candidates passing the ID
        float met = 0.f, metPhi = 0.f, mT = 0.f;   // PUPPI MET
        int nJet = 0, nBJet = 0;
        float jet1Pt = 0.f;
        // fixed-WP b-tag event weight (BTV method 1a, ParT Medium, selected jets; not in `weight`, 1 on data) and,
        // with --userflags Syst, varied / nominal ratios of the b-tag (heavy, light) and pileup weights
        float btagWeight = 1.f;
        float wBtagHeavyUp = 1.f, wBtagHeavyDown = 1.f, wBtagLightUp = 1.f, wBtagLightDown = 1.f;
        float wPUUp = 1.f, wPUDown = 1.f;
        // trigger decisions
        bool trgTau180 = false;          // HLT_LooseDeepTauPFTauHPS180_L2NN_eta2p1
        bool trgTau180Match = false;     // ... and the tau_h matched to a tau trigger object (dR < 0.5)
        bool trgPNet130L = false, trgPNet130M = false, trgPNet130T = false;  // HLT_SinglePNetTauhPFJet130_*_L2NN_eta2p3
        bool tauTrigObjMatch = false;    // tau_h matched to a tau trigger object (any single-tau path fired)
        bool trgMETNoMu120 = false, trgMETNoMu120HT60 = false, trgMETNoMu140 = false;
        bool trgMET120 = false;          // HLT_PFMET120_PFMHT120_IDTight
        bool trgMET120IsoTrk50 = false;  // HLT_MET120_IsoTrk50
        // matched generator tau from a W (genFlav 5): polarimeter and W pT
        int genFlav = -1, genDM = -1, genOrigin = -1, genCharge = 0;
        bool genValidE = false;
        float genOmegaE = -9.f, genUpsilon = -9.f, genVisPt = 0.f, genTauPt = 0.f, genWPt = -1.f;
        bool genValid = false;   // exact polarimeter (from the stored angles; omegaE is used for the templates)
        float genOmega = -9.f;
        // --userflags Syst (MC): theory weights w_var / w_nom of TauPolarization::ComputeModelWeights (LHE muR,
        // muF and correlated, PS ISR / FSR, LHE PDF members); inclusive sums per sample in SystSumW
        float wMuRUp = 1.f, wMuRDown = 1.f, wMuFUp = 1.f, wMuFDown = 1.f, wMuRFUp = 1.f, wMuRFDown = 1.f;
        float wISRUp = 1.f, wISRDown = 1.f, wFSRUp = 1.f, wFSRDown = 1.f;
        std::vector<float> wPdf;
        std::vector<short> laneNJet, laneNBJet;
        std::vector<float> laneMet, laneMetPhi;
    };
    WTauRow wRow_;
    RNTupleHandle wTau_;

    struct ZMuMuRow {
        float weight = 0.f;
        float btagWeight = 1.f;
        int nJet = 0, nBJet = 0;
        float mll = 0.f, ptll = 0.f;
        float mu1Pt = 0.f, mu2Pt = 0.f;
        float jet1Pt = 0.f, jet2Pt = 0.f, ht = 0.f;
        float met = 0.f;
        float lheHT = -1.f;      // LHE_HT (-1 on data / if absent): DY HT-bin coverage studies
    };

    struct GenTauRow {
        float weight = 0.f;
        int charge = 0;
        int origin = 0;          // 0 = W, 1 = t -> W
        int ancestorPdgId = 0;
        int genDM = 0;           // from GenPart daughters (-1 leptonic, 15 other)
        int visTauDM = -1;       // GenVisTau_status of the matched GenVisTau, -1 if none
        int chargedPdgId = 0;
        int nPhotons = 0;
        bool valid = false;      // omega computed
        bool clamped = false;    // |omega| > 1 from stored-precision kinematics, clamped
        float omega = -9.f;
        bool validE = false;     // omegaE computed
        float omegaE = -9.f;     // polarimeter projected onto lab energies (TauPolarimeter.h)
        float cosThetaStar = -9.f;
        float cosPsi = -9.f;
        float x = -9.f;
        float upsilon = -9.f;
        float tauPt = 0.f, tauEta = 0.f, tauE = 0.f;
        float visPt = 0.f, visEta = 0.f, visE = 0.f, visM = 0.f;
        float visTauDR = -1.f;   // dR(daughter sum, matched GenVisTau)
        float visTauRelDE = -9.f;// (E_daughters - E_GenVisTau) / E_GenVisTau
        float nuResidual = -1.f; // |(tau - vis) - stored nu_tau| / E_tau, -1 if nu not stored
        bool validLep = false;   // leptonic decays: omegaLep computed (TauPolarimeter.h, OmegaLeptonic)
        float omegaLep = -9.f;
        // Z -> tau tau (--userflags GenZ): the other tau of the same Z, -1 / -9 otherwise
        float pairMass = -1.f;   // m(tau tau) at generator level
        int partnerDM = -9;
        bool partnerValid = false;
        float partnerOmega = -9.f; // omegaE (hadronic, gen DM 0 / 1) or omega_l (leptonic)
    };

    // One row per selected mu tau_h event (OS and SS), before the sign cut.
    struct RecoTauRow {
        float weight = 0.f;      // full central weight (1 on data), b-tag weight included
        float btagWeight = 1.f;  // fixed-WP b-tag event weight (1 on data)
        int region = 0;          // 0 SR, 1 anti-iso tau (>= 1 b), 2 Medium tau 0 b, 3 anti-iso tau 0 b;
                                 // -1: only a JES/JER lane passes (Syst runs)
        bool tauPassMedium = true;
        bool oppositeSign = false;
        int nJet = 0, nBJet = 0;
        // single-tau trigger tag-and-probe: W -> tau_h nu trigger OR decisions, tau_h matched to a tau trigger
        // object (dR < 0.5, only evaluated if a path fired), DeepTau vsE / vsMu levels (NanoAOD integers)
        bool trgTau180 = false, trgPNet130L = false, trgPNet130M = false, trgPNet130T = false;
        bool tauTrigObjMatch = false;
        int idVsE = 0, idVsMu = 0;
        // --userflags Syst: jet counts per JES/JER lane and weight ratios varied / nominal
        // (1 on data). Not re-evaluated per JES/JER lane: MET, m_T, the b-tag weight.
        int nJetJESUp = 0, nJetJESDown = 0, nJetJERUp = 0, nJetJERDown = 0;
        int nBJetJESUp = 0, nBJetJESDown = 0, nBJetJERUp = 0, nBJetJERDown = 0;
        // JME regrouped JES sources (kJESRegrouped order) x (up, down): jet / b-jet counts (Syst, MC; empty on data)
        std::vector<short> laneJESNJet, laneJESNBJet;
        float wTauIDvsJetUp = 1.f, wTauIDvsJetDown = 1.f, wTauIDvsEUp = 1.f, wTauIDvsEDown = 1.f;
        float wTauIDvsMuUp = 1.f, wTauIDvsMuDown = 1.f;
        float wMuIDUp = 1.f, wMuIDDown = 1.f, wMuIsoUp = 1.f, wMuIsoDown = 1.f;
        float wMuTrigUp = 1.f, wMuTrigDown = 1.f, wPUUp = 1.f, wPUDown = 1.f;
        float wBtagHeavyUp = 1.f, wBtagHeavyDown = 1.f, wBtagLightUp = 1.f, wBtagLightDown = 1.f;
        float wISRUp = 1.f, wISRDown = 1.f, wFSRUp = 1.f, wFSRDown = 1.f;
        // tt / theory modelling (Syst, MC): LHE scale (muR, muF; correlated pair), MiNNLO
        // top-pT reweighting and hdamp (powheg TTLL / TTLJ only, 1 otherwise), LHE PDF
        // members (w_var / w_nom, stored as given, half precision). Selection-level ratios;
        // the inclusive sums per sample are in the histogram SystSumW for renormalization.
        float wMuRUp = 1.f, wMuRDown = 1.f, wMuFUp = 1.f, wMuFDown = 1.f;
        float wMuRFUp = 1.f, wMuRFDown = 1.f;
        float wTopPt = 1.f, wHdampUp = 1.f, wHdampDown = 1.f;
        std::vector<float> wPdf;
        float muonPt = 0.f, muonEta = 0.f, muonPhi = 0.f;
        float tauPt = 0.f;       // TES-corrected
        float tauMiniAODPt = 0.f;
        float tauEta = 0.f, tauPhi = 0.f, tauMass = 0.f;  // TES-corrected tau_h four-vector
        int tauCharge = 0;
        int tauDM = -1;
        int tauDMUParT = -1;
        float leadTkRatio = -1.f;// Tau_leadTkPtOverTauPt (relative to the MiniAOD pT)
        float upsilon = -9.f;    // 2 R - 1 with R rescaled to the TES-corrected pT
        float upsilonTesUp = -9.f, upsilonTesDown = -9.f;
        float tauPtTesUp = 0.f, tauPtTesDown = 0.f;
        float mVis = 0.f, mT = 0.f, met = 0.f, metPhi = 0.f;
        float jet1Pt = 0.f;      // leading selected jet (0 if none)
        float lheHT = -1.f;      // LHE_HT (-1 on data / if absent)
        int genFlav = -1;        // Tau_genPartFlav, -1 on data
        // Matched generator tau from a W (genFlav 5 only), -9/-1 otherwise.
        int genDM = -1;
        int genCharge = 0;
        int genOrigin = -1;
        int genNPhotons = -1;
        bool genValid = false;
        bool genClamped = false;
        float genOmega = -9.f;
        bool genValidE = false;
        float genOmegaE = -9.f;   // use this for DM1 template weights
        float genUpsilon = -9.f;
        float genX = -9.f;
        float genVisPt = 0.f;
        float genTauPt = 0.f;
        float genMatchDR = -1.f;
        // The other tau from the same Z (ZTauTau), for the pair (spin-correlated) reweighting:
        // m(tau tau) and its polarimeter (omegaE if hadronic gen DM 0 / 1, omega_l if leptonic).
        float genPairMass = -1.f;
        int genPartnerDM = -9;
        bool genPartnerValid = false;
        float genPartnerOmega = -9.f;
    };

    GenTauRow genRow_;
    RNTupleHandle genTaus_;
    RecoTauRow recoRow_;
    RNTupleHandle recoTaus_;
    RNTupleHandle recoTausCR_;
    RNTupleHandle recoTausZ_;
    bool doSyst_ = false;       // --userflags Syst
    bool isPowhegTT_ = false;   // TTLL_powheg / TTLJ_powheg*: top-pT and hdamp reweighting apply

    struct ModelWeights {
        float muRUp = 1.f, muRDown = 1.f, muFUp = 1.f, muFDown = 1.f, muRFUp = 1.f, muRFDown = 1.f;
        float isrUp = 1.f, isrDown = 1.f, fsrUp = 1.f, fsrDown = 1.f;
        float topPt = 1.f, hdampUp = 1.f, hdampDown = 1.f;
        std::vector<float> pdf;
    };
    ModelWeights model_;
    void ComputeModelWeights();
    float TauIDSFvsJet(const TauView::TauID &id, const TauView &tau, MyCorrection::variation syst = MyCorrection::variation::nom) const;

    ZMuMuRow zRow_;
    RNTupleHandle zMuMu_;
};

#endif
