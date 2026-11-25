#ifndef TauPolarization_TauPolarimeter_h
#define TauPolarization_TauPolarimeter_h

#include <vector>
#include "TLorentzVector.h"

// per-tau polarimeter and template helpers

// conventions
// 1) metric (+,-,-,-), GeV. 
// 2) P_tau is quoted for tau-, the same formulas are applied to both charges 
//    (the charged pion of a tau+ decay is treated exactly as the pi- of a tau- decay), so omega measures P(tau-) = -P(tau+) for either charge.

namespace TauPol {

constexpr double kTauMass = 1.77686;
constexpr double kPiChargedMass = 0.13957039;
constexpr double kPiNeutralMass = 0.1349768;

enum GenDecayMode : int {
    kDMLeptonic = -1,
    kDM0 = 0,   // h nu
    kDM1 = 1,   // h pi0 nu
    kDM2 = 2,   // h 2pi0 nu
    kDM10 = 10, // 3h nu
    kDM11 = 11, // 3h pi0 nu
    kDMOther = 15,
};

// 5 * (nCharged - 1) + nPi0, with anything outside {0,1,2,10,11} is mapped to 15
int GenDecayModeFromCounts(int nChargedHadrons, int nPi0);

double PdgMass(int pdgId, double storedMass);

struct PolarimeterResult {
    bool valid = false;
    float omega = -9.f;         // S_z / U in [-1, 1]
    float cosThetaStar = -9.f;  // visible system (pi for DM0, rho for DM1) vs z, tau rest frame
    float cosPsi = -9.f;        // DM1: pi+- in the (pi+- + neutral) frame vs that system's direction
    float x = -9.f;             // E_vis / E_tau (lab)
    float upsilon = -9.f;       // 2 E_charged / E_vis - 1 (lab)
    int genDM = kDMOther;
    bool clamped = false;       // |omega| exceeded 1 (imprecise inputs) and was clamped
    double u = 0.;              // unpolarized density U (for toy reweighting); rate ~ U (1 + P omega)
    // Polarimeter projected onto the lab energies (E_tau, E_vis, E_charged) and m_vis:
    // omegaE = int S_z / int U over the decay configurations those quantities allow.
    // DM0: equal to omega (already energy based). DM1: see OmegaEnergyDM1.
    // (1 + P omegaE) / (1 + P_gen omegaE) is the exact reweighting for any observable
    // built from those quantities (Upsilon, x, visible pT); |omegaE| <= 1 by construction.
    bool validE = false;
    float omegaE = -9.f;
};

// tau, charged, neutral are lab four-vectors
// neutral may be (0,0,0,0) for DM0. omega is computed for genDM 0 and 1 only, 
// x, upsilon and the angles are filled whenever the kinematics allow. 
// neutrino is defined as N = tau - (charged + neutral)
PolarimeterResult ComputePolarimeter(const TLorentzVector &tau, const TLorentzVector &charged, const TLorentzVector &neutral, int genDM);

// DM1 polarimeter averaged over the unmeasured rho-decay azimuth: integrates U and S_z
// along the curve of (cos psi, phi) that reproduces the lab energy of the charged pion,
// at the rho direction fixed by E_rho. Inputs are lab energies and masses (GeV).
// Returns NaN if no configuration matches. nPhi is the azimuthal grid size.
double OmegaEnergyDM1(double eTau, double mTau, double eRho, double eCharged, double mRho,
                      double mCharged, double mNeutral, int nPhi = 128);

// Leptonic decays tau -> l nu nu: the decay density integrated over the two unobserved
// neutrinos, with x = 2 E*_l / m_tau and theta the lepton angle to z in the tau rest frame
// (massless lepton), is x^2 [(3 - 2x) + P cos(theta) (1 - 2x)], so
//   omega_l = cos(theta) (1 - 2x) / (3 - 2x),   |omega_l| <= 1,
// which is exact for reweighting any observable built from the lepton four-vector. The same
// CP convention as the hadronic modes applies (tau+ -> l+ treated as tau- -> l-), so the value
// measures P(tau-) for either charge. x is clipped to [0, 1]. Returns NaN for an invalid input.
double OmegaLeptonic(const TLorentzVector &tau, const TLorentzVector &lepton);

// w(P) = (1 + P omega) / (1 + pGen omega), uncapped (+inf if the denominator is not positive).
double RawTemplateWeight(float omega, float pTarget, float pGen);
// min(RawTemplateWeight, cap). a weight is capped iff raw > cap.
float TemplateWeight(float omega, float pTarget, float pGen, float cap);

float UpsilonFromRatio(float leadTkPtOverTauPt);                    // 2R - 1
float ShiftedRatio(float ratio, float miniAODPt, float shiftedPt);  // R * Pt0 / Pt'

// shape-only Fisher information per event
// nPlus/nMinus are the weighted yields per bin of the P = +1 / -1 templates, acceptance included and not renormalized. 
// bins with F_b(P) <= 0 are skipped
double ShapeFisherInformation(const std::vector<double> &nPlus, const std::vector<double> &nMinus, double p);

} // namespace TauPol

#endif
