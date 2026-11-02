// MassRestorationTop.h
//
// CMSSW integration of a UserHook that disables the top-quark dead cone by
// massless-izing the top pair AFTER the (massive) ttbar matrix element is
// built, showering the tops as massless, and restoring the top masses AFTER
// the shower but BEFORE the top decays.
//
// ---------------------------------------------------------------------------
// UNSUPPORTED ON PYTHIA 8.3 (2026-10-29): the constructor now throws
// cms::Exception. Pythia 8.3 decays the tops (t -> bW, Breit-Wigner masses)
// during hard-process generation, before doVetoProcessLevel fires, so the
// massless-ize stage always breaks the parent-daughter kinematics and every
// ttbar event is rejected by the conservation check (validated on 8.3.17:
// 0/300 ttbar accepted, standalone and in CMSSW). A massless top cannot host
// its bW decay system (m_b + m_W ~ 85 GeV) and Pythia 8.3 provides no way to
// delay the decays until after the mass restoration. Use MasslessTopWeightHook
// instead. Full diagnosis: main116_FIXES.md in the pythia8-releases examples.
// ---------------------------------------------------------------------------
//
// This hook is a two-stage port of the standalone Pythia8 main116.cc
// "MassRestorationHook" (mode 5, the only massless + restoration mode that is
// enabled there):
//   Stage 1 (canVetoProcessLevel): after the hard process, make the ttbar pair
//     massless while conserving total energy and momentum, using the two-body
//     massless on-shell kinematics (Pythia's pShift). This must be done in a
//     HOOK, not with "6:m0 = 0.0": the top mass enters the gg->ttbar /
//     qqbar->ttbar matrix element and the resonance width, so setting the PDG
//     mass to zero makes the matrix element fail to initialize ("resonance
//     mass too small for id = 6"). By massless-izing the already-built,
//     on-shell tops in a hook, the massive matrix element is left untouched.
//   Stage 2 (canVetoPartonLevelEarly): after the shower and before the top
//     decays, restore the top mass(es) by a global rescale of the hard-process
//     system in its CM frame (set the tops' masses to mT, then bisect for a
//     common momentum scale factor f so total energy equals the system's
//     invariant mass, rescale all 3-momenta by f, boost back to the lab).
//     This must run BEFORE the decay (canVetoPartonLevelEarly), unlike the b
//     version which restores at canVetoPartonLevel, because the top decays
//     (t -> bW) before hadronization.
//
// IMPORTANT: do NOT set "6:m0 = 0.0" together with this hook. The top must
// keep its nominal PDG mass (6:m0 = 172.5, the Pythia default) so the ttbar
// matrix element builds; this hook is what makes the tops massless in the
// shower.
//
// For LHE-input tops (a pre-generated ttbar sample) the top is already in the
// event record; in that case also attach a MasslessTopLHEInputHook (or rely on
// this hook's process-level stage) to massless-ize the LHE tops.
//
// The top mass to restore is configurable via the ParameterSet entry "topMass"
// (default 172.5 GeV).
//
// This hook uses only standard Pythia UserHooks (no modified Pythia needed).

#ifndef GeneratorInterface_Pythia8Interface_MassRestorationTop_h
#define GeneratorInterface_Pythia8Interface_MassRestorationTop_h

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/PluginManager/interface/PluginFactory.h"
#include "Pythia8/Pythia.h"
#include <memory>
#include "GeneratorInterface/Pythia8Interface/interface/CustomHook.h"

class MassRestorationTopHook : public Pythia8::UserHooks {
public:
  MassRestorationTopHook(const edm::ParameterSet& iConfig);
  ~MassRestorationTopHook() override {}

  // Stage 1: after the hard process, make the ttbar pair massless (conserving
  // E, p) so the shower runs with a massless top (no dead cone).
  bool canVetoProcessLevel() override { return true; }
  bool doVetoProcessLevel(Pythia8::Event& process) override;
  // Stage 2: restore the top masses after the shower, before the top decays.
  bool canVetoPartonLevelEarly() override { return true; }
  bool doVetoPartonLevelEarly(const Pythia8::Event& constEvent) override;

private:
  double topMass_;  // the target top mass to restore (e.g. 172.5 GeV)
};

REGISTER_USERHOOK(MassRestorationTopHook);
#endif
