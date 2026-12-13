// MasslessTopWeight.cc
//
// Implementation of the MasslessTopWeightHook that reweights trial emissions
// in the FSR shower to soften the top-quark dead cone. Top version of
// MasslessBWeightHook; the logic mirrors the standalone Pythia8 main116.cc
// example.

#include "MasslessTopWeight.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include "Pythia8/Logger.h"

MasslessTopWeightHook::MasslessTopWeightHook(const edm::ParameterSet& iConfig)
    // "topMass"   is the nominal top mass (default 172.5 GeV).
    // "topTarget" is the target mass used in the reweighting weight (default
    // 4.8 GeV, the bottom mass, shifting the dead cone from the top to the
    // bottom scale). Set to 0.0 for full dead-cone removal.
    // "maxWeight" caps the enhancement weight (default 1000, the same
    // numerical-spike guard as hardcoded in MasslessBWeightHook; lower it if
    // the calculated weights exceed the over-sampling factor).
    : mT(iConfig.exists("topMass") ? iConfig.getParameter<double>("topMass") : 172.5),
      mTgt(iConfig.exists("topTarget") ? iConfig.getParameter<double>("topTarget") : 4.8),
      maxWeight(iConfig.exists("maxWeight") ? iConfig.getParameter<double>("maxWeight") : 1000.0) {}

MasslessTopWeightHook::~MasslessTopWeightHook() {
  // Report once at the end of the run: the largest weight seen, how many
  // warnings were emitted (0 if none, 1000 if the cap was reached), the
  // fraction of weights hitting the cap, and the fractional lost sum of
  // weights due to the capping.
  if (nWeights > 0 && sumWeight > 0.0) {
    double fracCapped = double(nCapped) / double(nWeights);
    double fracLost = (sumWeight - sumWeightCapped) / sumWeight;
    std::cout << "MasslessTopWeightHook: largest enhancement weight seen = "
              << maxWeightSeen << "; over-sampling warnings total = "
              << nWarnings << " (of which " << nWarningsPrinted
              << " printed, capped at 1000); fraction of weights capped "
              << "at " << maxWeight << " = " << nCapped << " / " << nWeights
              << " = " << fracCapped << "; fractional lost sum of weights "
              << "due to capping = " << fracLost << " (sum raw = "
              << sumWeight << ", sum capped = " << sumWeightCapped << ")"
              << std::endl;
  } else {
    std::cout << "MasslessTopWeightHook: largest enhancement weight seen = "
              << maxWeightSeen << "; over-sampling warnings total = "
              << nWarnings << " (of which " << nWarningsPrinted
              << " printed, capped at 1000); no enhancement weights "
              << "computed (no capped fraction to report)." << std::endl;
  }
}

double MasslessTopWeightHook::enhanceEmission(int /*beamKind*/,
                                              int iRad,
                                              int /*iRec*/,
                                              int iEmt) {
  // Only target top quarks (PDG id = 6).
  if (std::abs(workEvent[iRad].id()) != 6)
    return 1.0;

  // Radiator energy after the splitting.
  double energy = workEvent[iRad].e();
  if (energy <= mT)
    return 1.0;  // avoid unphysical kinematics

  // Splitting angle between the radiator and the emitted parton.
  Pythia8::Vec4 pRad = workEvent[iRad].p();
  Pythia8::Vec4 pEmt = workEvent[iEmt].p();
  double thetaEmt = Pythia8::theta(pRad, pEmt);

  // Protect against perfectly collinear emissions.
  if (thetaEmt < 1e-9)
    return 1.0;

  // Regulated weight to shift the dead cone from mT to mTgt:
  //   W = ((theta^2 + theta0^2) / (theta^2 + thetaTgt^2))^2
  // where theta0 = mT / E (nominal dead-cone angle) and
  // thetaTgt = mTgt / E (target dead-cone angle).
  // For mTgt = 0 this reduces to the full dead-cone removal
  //   W = (1 + (theta0/theta)^2)^2,
  // and for mTgt = mT the weight is 1 (no change).
  double thetaEmt2 = Pythia8::pow2(thetaEmt);
  double thetaZero2 = Pythia8::pow2(mT / energy);
  double thetaTgt2 = Pythia8::pow2(mTgt / energy);
  double weight = Pythia8::pow2((thetaEmt2 + thetaZero2) /
                                (thetaEmt2 + thetaTgt2));

  // Warn if the weight exceeds the over-sampling factor, since then the
  // trial over-sampling is insufficient and the shower efficiency drops.
  // (Because mT is large this can happen often; raise
  // UncertaintyBands:overSampleFSR or lower topTarget / maxWeight.)
  // Only the first 1000 warnings are printed, but every occurrence is
  // counted (nWarnings) and the totals are reported at the end of the run
  // (destructor).
  maxWeightSeen = std::max(maxWeightSeen, weight);
  double overSampleFSR = settingsPtr->parm("UncertaintyBands:overSampleFSR");
  if (weight > overSampleFSR) {
    // Count every over-sampling occurrence, printed or suppressed.
    ++nWarnings;
    if (nWarningsPrinted < 1000) {
      ++nWarningsPrinted;
      loggerPtr->warningMsg("MasslessTopWeightHook::enhanceEmission",
        "Calculated enhancement weight " + std::to_string(weight) +
        " exceeds the oversampling factor of " + std::to_string(overSampleFSR) +
        " for this emission. Consider increasing either "
        "UncertaintyBands:overSampleFSR or the target mass.");
      if (nWarningsPrinted == 1000)
        loggerPtr->warningMsg("MasslessTopWeightHook::enhanceEmission",
          "Reached the limit of 1000 over-sampling warnings; suppressing "
          "further messages (totals will be reported at the end).");
    }
  }

  // Track how many weights were computed, how many hit the cap, and the
  // sums of raw vs capped weights, so the capped fraction and the lost
  // weight fraction can be reported at the end of the run (destructor).
  ++nWeights;
  double cappedWeight = std::min(weight, maxWeight);
  if (weight > maxWeight)
    ++nCapped;
  sumWeight += weight;
  sumWeightCapped += cappedWeight;

  // Cap at maxWeight (default 1000, the b hook's numerical-spike guard) to
  // avoid numerical spikes in the deep collinear limit.
  return cappedWeight;
}
