// MassRestorationTop.cc
//
// Implementation of the MassRestorationTopHook. Top version of
// MassRestorationHook: it restores the mass of the top quarks in the hard
// process after the parton shower and before the top decays, by a global
// rescale of the hard-process system in its CM frame.
//
// Ported from the standalone Pythia8 main116.cc example.
//
// ---------------------------------------------------------------------------
// IMPORTANT (2026-10-29): THIS HOOK CANNOT WORK WITH PYTHIA 8.3.
//
// The constructor now throws cms::Exception so that requesting this hook
// fails fast with a clear message, instead of silently generating a sample
// in which every ttbar event is rejected (validated on Pythia 8.3.17,
// standalone and in CMSSW: 0/300 ttbar accepted, ~1800
// "energy-momentum not conserved" errors per 300 events).
//
// Root cause: Pythia 8.3 performs the top resonance decays (t -> bW, with
// Breit-Wigner-sampled masses) during hard-process generation, BEFORE
// doVetoProcessLevel fires. Massless-izing the top parents therefore breaks
// the parent-daughter kinematics by ~|m_BW - m_restore| ~ 2.6 GeV per top,
// which the final conservation check always rejects for ttbar (2 tops).
// A massless top cannot host its own bW decay system (m_b + m_W ~ 85 GeV),
// so the chains can neither be kept nor rebuilt within the UserHooks API,
// and there is no way to delay the decays until after the mass restoration.
// (The b-quark analogue works only because b quarks do not decay until
// after hadronization.) See
//   /eos/user/m/mklevs/top_analysis_files/pythia8-releases/examples/main116_FIXES.md
// for the full diagnosis and the validated fixes to the standalone example.
//
// Alternative: use MasslessTopWeightHook (FSR emission reweighting, shifts
// the dead cone from mT to topTarget), which is validated end-to-end.
// ---------------------------------------------------------------------------

#include "MassRestorationTop.h"

#include "FWCore/Utilities/interface/Exception.h"

#include <cmath>
#include <vector>

MassRestorationTopHook::MassRestorationTopHook(const edm::ParameterSet& iConfig)
    // "topMass" is the mass to restore to the top quarks (default 172.5 GeV).
    : topMass_(iConfig.exists("topMass") ? iConfig.getParameter<double>("topMass") : 172.5) {
  // Fail fast: the massless-ize/restore scheme is unimplementable on
  // Pythia 8.3 (see the file header comment for the full diagnosis).
  throw cms::Exception("MassRestorationTopHookUnsupported")
      << "MassRestorationTopHook (topMass = " << topMass_ << " GeV) cannot be used\n"
      << "with Pythia 8.3.x: the top resonance decays (t -> bW) are performed\n"
      << "during hard-process generation, BEFORE doVetoProcessLevel fires, so\n"
      << "massless-izing the top parents breaks the parent-daughter kinematics\n"
      << "(~2.6 GeV per top) and every ttbar event fails Pythia's conservation\n"
      << "check (validated: 0/300 ttbar events accepted). A massless top cannot\n"
      << "host its bW decay system (m_b + m_W ~ 85 GeV), and Pythia 8.3 offers\n"
      << "no way to delay the decays until after the mass restoration.\n"
      << "Use MasslessTopWeightHook (FSR emission reweighting, shifts the dead\n"
      << "cone from topMass to topTarget) instead; see main116_FIXES.md for the\n"
      << "full diagnosis.";
}

// The two hook stages below are kept as reference implementations of the
// original main116.cc mode-5 port (they document what the scheme intended),
// but they are unreachable because the constructor throws.

// Stage 1: after the (massive) ttbar matrix element is built, make the top
// pair massless while conserving total energy and momentum. This is done in a
// hook (rather than with "6:m0 = 0.0") because the top mass enters the ttbar
// matrix element and resonance width; zeroing the PDG mass would make the
// matrix element fail to initialize. pShift re-places the two tops on a
// massless on-shell two-body kinematics with the same total 4-momentum, so
// energy and momentum are conserved. Ported from main116.cc mode 5.
bool MassRestorationTopHook::doVetoProcessLevel(Pythia8::Event& process) {
  int t1 = -1, t2 = -1;
  for (int i = 0; i < process.size(); ++i) {
    if (std::abs(process[i].id()) == 6) {
      if (t1 == -1)
        t1 = i;
      else if (t2 == -1)
        t2 = i;
    }
  }

  if (t1 != -1 && t2 != -1) {
    Pythia8::Vec4 p1 = process[t1].p();
    Pythia8::Vec4 p2 = process[t2].p();
    if (Pythia8::pShift(p1, p2, 0.0, 0.0)) {
      process[t1].p(p1);
      process[t1].m(0.0);
      process[t2].p(p2);
      process[t2].m(0.0);
    }
  }

  // Do not veto; let the shower proceed with the massless tops.
  return false;
}

bool MassRestorationTopHook::doVetoPartonLevelEarly(const Pythia8::Event& constEvent) {
  Pythia8::Event& event = const_cast<Pythia8::Event&>(constEvent);

  // Use the hard process system (system 0) to balance recoil globally.
  std::vector<int> sysIndices;
  Pythia8::Vec4 pSum;
  int t1 = -1, t2 = -1;

  int nOut = partonSystemsPtr->sizeOut(0);
  for (int i = 0; i < nOut; ++i) {
    int idx = partonSystemsPtr->getOut(0, i);
    if (event[idx].isFinal()) {  // should be final at this stage
      sysIndices.push_back(idx);
      pSum += event[idx].p();
      if (std::abs(event[idx].id()) == 6) {
        if (t1 == -1)
          t1 = idx;
        else
          t2 = idx;
      }
    }
  }

  // Need at least one top. If there are two (ttbar), restore both; if there
  // is one (single top), restore just that one (the global rescale below
  // still balances the system).
  if (t1 == -1)
    return false;

  // Boost to the CM frame of the hard system.
  Pythia8::RotBstMatrix MtoCM;
  MtoCM.bstback(pSum);
  for (int idx : sysIndices)
    event[idx].rotbst(MtoCM);

  // Restore top mass(es).
  event[t1].m(topMass_);
  if (t2 != -1)
    event[t2].m(topMass_);

  // Find the momentum scaling factor f that conserves energy: total energy
  // after rescaling must equal the invariant mass of the system (targetE).
  double fLow = 0.0, fHigh = 1.0, f = 1.0;
  double targetE = pSum.mCalc();

  double minE = 0;
  for (int idx : sysIndices)
    minE += event[idx].m();
  if (minE > targetE)
    return true;  // kinematically impossible, veto

  for (int iter = 0; iter < 50; ++iter) {
    f = 0.5 * (fLow + fHigh);
    double currentE = 0;
    for (int idx : sysIndices) {
      double p = event[idx].pAbs() * f;
      currentE += std::sqrt(p * p + Pythia8::pow2(event[idx].m()));
    }
    if (currentE > targetE)
      fHigh = f;
    else
      fLow = f;
  }

  // Apply the rescaling.
  for (int idx : sysIndices) {
    Pythia8::Vec4 p = event[idx].p();
    p.px(p.px() * f);
    p.py(p.py() * f);
    p.pz(p.pz() * f);
    p.e(std::sqrt(p.pAbs2() + Pythia8::pow2(event[idx].m())));
    event[idx].p(p);
  }

  // Boost back to the lab frame.
  Pythia8::RotBstMatrix MtoLab;
  MtoLab.bst(pSum);
  for (int idx : sysIndices)
    event[idx].rotbst(MtoLab);

  // Return false so Pythia proceeds to the resonance decays (top -> bW) with
  // the modified event.
  return false;
}
