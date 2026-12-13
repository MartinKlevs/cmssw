// MasslessTopWeight.h
//
// CMSSW integration of the top-quark dead-cone reweighting hook.
// Top version of MasslessBWeightHook: it softens (rather than removes) the
// top-quark dead cone by reweighting the FSR trial-emission probability so
// that the dead cone is effectively shifted from the nominal top mass (mT)
// to a smaller target mass (mTgt, e.g. the bottom mass).
//
// The top is kept massive in the shower, but the emission probability is
// reweighted by
//
//     W = ((theta^2 + theta0^2) / (theta^2 + thetaTgt^2))^2
//
// where theta is the emission angle, theta0 = mT / E (nominal dead-cone
// angle) and thetaTgt = mTgt / E (target dead-cone angle). For mTgt = 0 this
// reduces to the full dead-cone removal  W = (1 + (theta0/theta)^2)^2, and
// for mTgt = mT the weight is 1 (no change).
//
// IMPORTANT (top vs bottom): because mT ~ 172.5 GeV is so large, the weight
// is much bigger than in the b case (in the deep collinear limit it can reach
// (mT/mTgt)^4). The weight is therefore capped at a configurable maximum
// (maxWeight, default 1000, the same numerical-spike guard as hardcoded in
// MasslessBWeightHook), and a warning is emitted if the calculated weight
// exceeds the configured UncertaintyBands:overSampleFSR. Keep overSampleFSR
// large enough (your local Pythia build raises the maximum to 100) or the
// shower efficiency drops; alternatively lower topTarget / maxWeight.
//
// To be used together with the Pythia settings
//     6:m0 = 172.5                      (top kept massive; do NOT set to 0)
//     Enhancements:doEnhanceTrial  = on
//     UncertaintyBands:doVariations = on
//     UncertaintyBands:List           = { dummy fsr:muRfac=1.0 }
//     UncertaintyBands:overSampleFSR  = 100.0
// so that the "delayed acceptance" path in SimpleTimeShower::pTnext() is
// active and the physical accept probability (including the dead cone) is
// stored in dip.pAccept. The enhanceEmission hook then multiplies it by W.
//
// Requires the locally-modified Pythia build (the enhanceEmission UserHook
// added to SimpleTimeShower.cc / UserHooks.h).
//
// The top mass, target mass and weight cap are configurable via the
// ParameterSet entries "topMass" (default 172.5 GeV), "topTarget" (default
// 4.8 GeV, the bottom mass) and "maxWeight" (default 1000).

#ifndef GeneratorInterface_Pythia8Interface_MasslessTopWeight_h
#define GeneratorInterface_Pythia8Interface_MasslessTopWeight_h

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/PluginManager/interface/PluginFactory.h"
#include "Pythia8/Pythia.h"
#include <memory>
#include "GeneratorInterface/Pythia8Interface/interface/CustomHook.h"

class MasslessTopWeightHook : public Pythia8::UserHooks {
public:
  MasslessTopWeightHook(const edm::ParameterSet& iConfig);
  ~MasslessTopWeightHook() override;

  // Tell Pythia we want to enhance trial emissions.
  bool canEnhanceEmission() override { return true; }
  // The core reweighting logic. iRad, iRec, iEmt are indices in workEvent.
  double enhanceEmission(int beamKind, int iRad, int iRec, int iEmt) override;

private:
  double mT;       // nominal top mass (e.g. 172.5 GeV)
  double mTgt;     // target top mass (e.g. 4.8 GeV, the bottom mass)
  double maxWeight; // cap on the enhancement weight (default 1000)

  // Bookkeeping for the end-of-run report: emit at most the first 1000
  // over-sampling warnings, count ALL occurrences (printed + suppressed),
  // and report the largest observed weight, the capped weight fraction and
  // the lost weight fraction in the destructor.
  long nWarnings = 0;           // total over-sampling warnings (all counted)
  long nWarningsPrinted = 0;    // warnings actually printed (max 1000)
  long nWeights = 0;            // number of computed enhancement weights
  long nCapped = 0;             // number of weights hitting the maxWeight cap
  double maxWeightSeen = 0.0;   // largest raw weight seen
  double sumWeight = 0.0;       // sum of raw (uncapped) weights
  double sumWeightCapped = 0.0; // sum of weights after the maxWeight cap
};

REGISTER_USERHOOK(MasslessTopWeightHook);
#endif
