// TopDeadConeMassShiftVetoHook.h
//
// CMSSW integration of main116 mode 9b ("dead cone off, emission veto"):
// the shower is run with a light top (mass mShower), so that its radiation
// pattern has (almost) no dead cone, while the physical top mass is kept
// for everything else. The three steps (cf. TopDeadConeOffBase +
// TopDeadConeOffVetoHook in the standalone Pythia8 main116.h example):
//
// 1. Before the shower the top pair is shifted to mShower, conserving the
//    pair four-momentum. A single top is shifted together with the other
//    outgoing particle of the hard process with the largest pair mass,
//    which keeps its mass. The original momenta and (Breit-Wigner) masses
//    are stored.
// 2. During the shower, t -> t g emissions outside the phase space of the
//    physical top are rejected (if usePhysPS is set), so that a top never
//    loses more energy than a physical top could. The veto is applied in
//    the standard doVetoFSREmission hook (no enhanceEmission extension of
//    Pythia needed), with the evolution variables reconstructed from the
//    post-branching momenta. A vetoed emission is equivalent to a rejected
//    trial in the veto algorithm. Statistically equivalent to mode 9.
// 3. After the shower, before the tops decay, the tops are shifted back to
//    the original masses, preferably as a pair (a single top with its
//    recoil partner), conserving the pair four-momentum, so that the
//    emitted gluons are not touched. If the pair mass is too small, each
//    top is restored together with its colour partner (the dipole whose
//    phase space step 2 checked), else with the final-state parton giving
//    the largest pair mass, else all final partons of the hard system are
//    rescaled in its rest frame. Partners are only taken from the hard
//    system, whose four-momentum must be kept for the beam remnants.
//    Events where all fails are vetoed. The process-record tops are
//    restored too, since Pythia attaches the decay products by boosting
//    them from the process-record top to the showered one, which needs
//    equal masses.
//
// For hard processes with a top pair or a single top or antitop (e.g.
// Top:all); events without a top are not changed. Hard processes with more
// than one top of the same sign are left alone (counted in nSkipProc).
//
// No special Pythia settings are required (this hook uses only standard
// UserHooks and does NOT need Enhancements:doEnhanceTrial /
// UncertaintyBands:doVariations).
//
// Configuration via the ParameterSet entries:
//   "showerMass"  : mass of the top used in the shower (default 5 GeV;
//                   172.5 = closure test against unmodified Pythia).
//   "usePhysPS"   : apply the physical-top phase-space limit (default
//                   true). false = mode 10, diagnostic only.

#ifndef GeneratorInterface_Pythia8Interface_TopDeadConeMassShiftVetoHook_h
#define GeneratorInterface_Pythia8Interface_TopDeadConeMassShiftVetoHook_h

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/PluginManager/interface/PluginFactory.h"
#include "Pythia8/Pythia.h"
#include <memory>
#include "GeneratorInterface/Pythia8Interface/interface/CustomHook.h"

class TopDeadConeMassShiftVetoHook : public Pythia8::UserHooks {
public:
  TopDeadConeMassShiftVetoHook(const edm::ParameterSet& iConfig);
  ~TopDeadConeMassShiftVetoHook() override;

  // Step 1. Shift the tops to the shower mass. A top-antitop pair is
  // shifted against itself; a single top against the other outgoing
  // particle of the hard process with the largest pair mass (the light
  // quark in t-channel, the antiquark in s-channel, the W in tW), which
  // keeps its own mass. Events without a top are left alone.
  bool canVetoProcessLevel() override { return true; }
  bool doVetoProcessLevel(Pythia8::Event& process) override;

  // Step 3. Restore the physical masses before the tops decay.
  bool canVetoPartonLevelEarly() override { return true; }
  bool doVetoPartonLevelEarly(const Pythia8::Event& event) override;

  // Step 2. Veto t -> t g emissions outside the physical-top phase space.
  bool canVetoFSREmission() override { return usePhysPS; }
  bool doVetoFSREmission(int sizeOld, const Pythia8::Event& event,
    int iSys, bool inResonance) override;

private:
  // Is the t -> t g trial (pT2, z) with dipole and recoiler masses squared
  // m2Dip and m2Rec of the light-top shower inside the phase space of the
  // physical top? Counts the trials and rejections.
  bool passPhysicalPS(int idRad, double pT2, double z, double m2Dip,
    double m2Rec);

  // Restore the mass of top iT together with one partner of the hard
  // system: its colour partner if possible, else the parton (not a top)
  // giving the largest pair mass. Returns false if no partner works.
  bool restoreSingle(Pythia8::Event& event, const std::vector<int>& iHard,
    int iT, double mT);

  // Fallback: rescale the three-momenta of all final partons of the hard
  // system in its rest frame, with the tops at their physical masses.
  bool restoreGlobal(Pythia8::Event& event, const std::vector<int>& iHard,
    const std::vector<int>& iFin);

  // End-of-run statistics (called from the destructor). Mirrors
  // TopDeadConeOffVetoHook::printStatistics in the standalone main116.h.
  void printStatistics() const;

  // A top of the hard process: its index and original momentum and mass
  // in the process record, and its recoil partner (the other top, or for
  // a single top another outgoing particle of the hard process).
  struct TopInfo {
    int iProc = -1, id = 0, iProcPartner = -1;
    Pythia8::Vec4 pOrig, pPartnerOrig;
    double mOrig = 0.;
  };

  double mShower;   // top mass used in the shower (default 5 GeV)
  bool   usePhysPS; // apply the physical-top phase-space limit

  Pythia8::Event* processPtr = nullptr;
  std::vector<TopInfo> tops;
  double mPhys[2] = {172.5, 172.5};
  std::vector<double> deltaTheta;

  // Bookkeeping for the end-of-run report.
  long nTrial = 0, nRejectPS = 0, nRestore = 0, nFail = 0, nRetry = 0,
       nPair = 0, nColPartner = 0, nMaxMass = 0, nGlobal = 0, nLowE = 0,
       nLowEProc = 0, nSingleTop = 0, nPartner = 0, nTopRestore = 0,
       nSkipProc = 0, nSkip = 0;
  double sumDeltaE = 0.;
};

REGISTER_USERHOOK(TopDeadConeMassShiftVetoHook);
#endif
