// MasslessTopLHEInput.h
//
// CMSSW integration of a UserHook that makes the final-state top quarks
// coming from the LHE (hard process) massless before the shower runs, while
// preserving the momentum balance of the event.
//
// This is needed because the Pythia setting "6:m0 = 0.0" only affects
// top quarks created by Pythia itself (e.g. FSR top emissions) and does NOT
// massless-ize the top quarks that come from the LHE hard process. Without
// this hook, the top emitted by the hard process would still carry its
// nominal mass (172.5 GeV), defeating the purpose of turning off the dead
// cone.
//
// Two cases are handled:
//  (a) top not from a resonance decay (e.g. a top-initiated hard process
//      outgoing parton, or a top from g -> ttbar in the ME): the top's
//      3-momentum is preserved, its energy is set to |p|, and its stored
//      mass is set to 0.
//  (b) top that IS the daughter of a resonance (e.g. a single-top process
//      t W): the resonance's mass is preserved by rescaling all of the
//      resonance's direct daughters by a common factor alpha in the
//      resonance rest frame, so that the top becomes massless and the total
//      energy of the daughters equals the resonance mass. For every
//      rescaled daughter that has descendants, the 4-momentum change is
//      propagated recursively (Lorentz boost) to all descendants, preserving
//      momentum conservation in the decay chain.
//
// Incoming top quarks (e.g. from a top-initiated hard process in the 5FS) are
// NOT modified -- changing their 4-momentum would distort the hard ME PDF
// kinematics.
//
// To be used together with the Pythia setting
//     6:m0 = 0.0
// and (optionally) a MassRestorationTopHook attached to the same
// Pythia8Hadronizer, to restore the top mass after the shower and before the
// top decays.
//
// This hook uses only standard Pythia UserHooks (no modified Pythia needed).

#ifndef GeneratorInterface_Pythia8Interface_MasslessTopLHEInput_h
#define GeneratorInterface_Pythia8Interface_MasslessTopLHEInput_h

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/PluginManager/interface/PluginFactory.h"
#include "Pythia8/Pythia.h"
#include "GeneratorInterface/Pythia8Interface/interface/CustomHook.h"

class MasslessTopLHEInputHook : public Pythia8::UserHooks {
public:
  MasslessTopLHEInputHook(const edm::ParameterSet& iConfig);
  ~MasslessTopLHEInputHook() override {}

  // Massless-ize the final-state top quarks coming from the LHE.
  bool canVetoProcessLevel() override { return true; }
  bool doVetoProcessLevel(Pythia8::Event& event) override;
};

REGISTER_USERHOOK(MasslessTopLHEInputHook);
#endif
