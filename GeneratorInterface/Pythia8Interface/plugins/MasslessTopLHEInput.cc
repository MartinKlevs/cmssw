// MasslessTopLHEInput.cc
//
// Implementation of the MasslessTopLHEInputHook that makes the final-state
// top quarks coming from the LHE massless before the shower runs, while
// preserving the mass of any resonance (single-top W, ...) that the top came
// from.
//
// Top version of MasslessLHEInputHook. The logic is the same, with the target
// quark changed from the b quark (id 5) to the top quark (id 6):
//
//  (a) top not from a resonance decay (e.g. a top-initiated hard process
//      outgoing parton, or a top from g -> ttbar in the ME): the top's
//      3-momentum is preserved, its energy is set to |p|, and its stored
//      mass is set to 0. (No resonance mass to preserve in this case; the
//      small energy shift is absorbed into the rest of the event.)
//
//  (b) top from a resonance decay (e.g. single-top t W): All of the
//      resonance's direct daughters are rescaled by a common factor alpha in
//      the resonance rest frame, so that (i) every final-state top daughter
//      becomes massless and (ii) the total energy of the daughters equals
//      the resonance mass. This preserves the resonance mass exactly. For
//      every rescaled daughter that itself has descendants, the daughter's
//      4-momentum change is propagated to ALL of its descendants
//      (recursively) using the Lorentz boost that maps the daughter's
//      original 4-momentum to its new 4-momentum. This preserves momentum
//      conservation at every level of the decay chain.
//
// Incoming top quarks (e.g. from a top-initiated hard process in the 5FS) are
// NOT modified -- changing their 4-momentum would distort the hard ME PDF
// kinematics.

#include "MasslessTopLHEInput.h"

#include <cmath>
#include <vector>

namespace {

// Walk up the mother chain from index iT, return the index of the first
// resonance ancestor, or -1 if none found. A top quark from ttbar has no
// resonance parent (its parent is a gluon or quark), so it falls into case (a)
// above. A single-top top has the W (or the t itself from a resonance) as its
// parent.
bool isResonanceId(int idAbs) {
  // Resonances that can produce a top in their decay. We match by absolute
  // PDG id. (The ttbar system itself is not a "resonance" in this sense.)
  return (idAbs == 23 ||   // Z0
          idAbs == 24 ||   // W+/W-  (single-top: t W)
          idAbs == 25 ||   // Higgs
          idAbs == 35 ||   // H0
          idAbs == 36 ||   // A0
          idAbs == 37 ||   // H+
          idAbs == 32 ||   // Z'
          idAbs == 33);    // W'
}

int findResonanceAncestor(const Pythia8::Event& event, int iT) {
  int i = iT;
  for (int step = 0; step < event.size() && i > 0; ++step) {
    int m1 = event[i].mother1();
    int m2 = event[i].mother2();
    int iMother = (m1 > 0) ? m1 : m2;
    if (iMother <= 0 || iMother >= event.size())
      break;
    if (isResonanceId(std::abs(event[iMother].id()))) {
      return iMother;
    }
    i = iMother;
  }
  return -1;
}

// Recursively apply a Lorentz transformation T to all descendants of
// particle i (modifying their 4-momenta). T must be a Lorentz transformation,
// so the "resonance = sum of descendants" relations are preserved at every
// level of the decay tree.
void transformDescendants(Pythia8::Event& event, int i,
                          const Pythia8::RotBstMatrix& T) {
  std::vector<int> daughters = event[i].daughterList();
  for (int iD : daughters) {
    if (iD <= 0 || iD >= event.size())
      continue;
    Pythia8::Vec4 p = event[iD].p();
    p.rotbst(T);
    event[iD].p(p);
    transformDescendants(event, iD, T);
  }
}

}  // namespace

MasslessTopLHEInputHook::MasslessTopLHEInputHook(const edm::ParameterSet& /*iConfig*/) {}

bool MasslessTopLHEInputHook::doVetoProcessLevel(Pythia8::Event& event) {
  // We may visit the same resonance more than once if it has two top
  // daughters. Track which resonance indices have already been rescaled to
  // avoid double-processing.
  std::vector<int> alreadyDone;

  for (int i = 0; i < event.size(); ++i) {
    if (std::abs(event[i].id()) != 6 || !event[i].isFinal())
      continue;

    int iRes = findResonanceAncestor(event, i);
    if (iRes < 0) {
      // Case (a): top not from a resonance. Just make it massless, preserving
      // the 3-momentum.
      double pAbs = event[i].pAbs();
      event[i].e(pAbs);
      event[i].m(0.0);
      continue;
    }

    // Check we haven't already rescaled this resonance.
    bool skip = false;
    for (int idx : alreadyDone) {
      if (idx == iRes) {
        skip = true;
        break;
      }
    }
    if (skip)
      continue;
    alreadyDone.push_back(iRes);

    // Case (b): top from a resonance. Rescale all the resonance daughters by
    // a common factor alpha in the resonance rest frame.
    Pythia8::Vec4 pRes = event[iRes].p();
    double mRes = pRes.mCalc();
    if (mRes <= 0.)
      continue;

    std::vector<int> daughters = event[iRes].daughterList();
    if (daughters.empty())
      continue;

    Pythia8::RotBstMatrix toRes;
    toRes.bstback(pRes);

    // Pre-compute, per daughter, the 3-momentum magnitude and the mass, in
    // the resonance rest frame.
    struct DaughterKin {
      int idx;
      double pMag;  // 3-momentum magnitude in the resonance rest frame
      double mass;  // 0 for tops being massless-ized, original mass otherwise
      bool isTop;   // is this a top/antitop we want to make massless?
    };
    std::vector<DaughterKin> dks;
    for (int iD : daughters) {
      if (iD <= 0 || iD >= event.size())
        continue;
      Pythia8::Vec4 pD = event[iD].p();
      pD.rotbst(toRes);
      DaughterKin dk;
      dk.idx = iD;
      dk.pMag = pD.pAbs();
      dk.isTop = (std::abs(event[iD].id()) == 6 && event[iD].isFinal());
      dk.mass = dk.isTop ? 0.0 : event[iD].m();
      dks.push_back(dk);
    }
    if (dks.empty())
      continue;

    // f(alpha) = sum_d E_d'(alpha) - mRes, where for top daughters
    // E_d' = alpha * |p_d| (massless) and for other daughters
    // E_d' = sqrt(alpha^2 * p_d^2 + m_d^2) (on-shell with original mass).
    // f is monotonically increasing in alpha, so a unique root exists and
    // can be found by bisection.
    auto totalEnergy = [&](double alpha) -> double {
      double E = 0.0;
      for (const auto& dk : dks) {
        double pAlpha = alpha * dk.pMag;
        E += std::sqrt(pAlpha * pAlpha + dk.mass * dk.mass);
      }
      return E;
    };
    auto f = [&](double alpha) { return totalEnergy(alpha) - mRes; };

    double aLo = 0.0, aHi = 1.0;
    while (f(aHi) < 0.0 && aHi < 1e6) {
      aHi *= 2.0;
    }
    for (int iter = 0; iter < 200; ++iter) {
      double mid = 0.5 * (aLo + aHi);
      if (f(mid) < 0.0)
        aLo = mid;
      else
        aHi = mid;
      if (aHi - aLo < 1e-12 * aHi)
        break;
    }
    double alpha = 0.5 * (aLo + aHi);
    if (alpha <= 0.0 || alpha > 1e6)
      continue;  // numerical failure -- give up on this resonance

    // Apply the rescaling: for each daughter, scale the 3-momentum by alpha
    // (in the resonance rest frame), recompute the energy with the (new)
    // mass, and boost back to the lab frame.
    Pythia8::RotBstMatrix fromRes;
    fromRes.bst(pRes);

    for (const auto& dk : dks) {
      int iD = dk.idx;

      // Save the daughter's original lab-frame 4-momentum before rescaling.
      Pythia8::Vec4 pDOrig = event[iD].p();

      // Apply the rescaling in the resonance rest frame.
      Pythia8::Vec4 pD = pDOrig;
      pD.rotbst(toRes);
      double oldMag = pD.pAbs();
      double newMass = dk.isTop ? 0.0 : event[iD].m();
      if (oldMag > 0.0) {
        pD.rescale3(alpha);
        double newPMag = alpha * oldMag;
        pD.e(std::sqrt(newPMag * newPMag + newMass * newMass));
      } else {
        pD.e(newMass);
      }
      pD.rotbst(fromRes);

      // Install the daughter's new 4-momentum.
      event[iD].p(pD);
      if (dk.isTop) {
        event[iD].m(0.0);
      }

      // Propagate the daughter's 4-momentum change to ALL of its descendants
      // (recursively). This is essential for kinematic consistency: when a
      // daughter's 4-momentum changes, the daughter's descendants'
      // 4-momenta must also change so that the daughter still equals the sum
      // of its descendants. The boost T = bst(pDOrig, pDNew) is a Lorentz
      // transformation, so every "resonance = sum of its descendants"
      // relation is preserved.
      //
      // The boost formula requires pOrig^2 == pNew^2, i.e. the daughter's
      // invariant mass must be preserved. This is true for non-top daughters
      // (whose mass is preserved by the rescaling). For top daughters the
      // mass is changed to 0 -- but the top is a leaf of the decay tree at
      // this point (it decays later, after the shower), so it has no
      // descendants and the propagation is not needed for it.
      if (alpha != 1.0) {
        Pythia8::Vec4 pDNew = event[iD].p();
        double m2Orig = pDOrig.m2Calc();
        double m2New  = pDNew.m2Calc();
        if (std::abs(m2Orig - m2New) <=
            1e-9 * (m2Orig + m2New + 1.0)) {
          Pythia8::RotBstMatrix T;
          T.bst(pDOrig, pDNew);
          transformDescendants(event, iD, T);
        }
      }
    }
  }

  // Do not veto; let the shower proceed with the modified top quarks.
  return false;
}
