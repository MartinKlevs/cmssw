// TopDeadConeMassShiftVetoHook.cc
//
// CMSSW integration of main116 mode 9b: the top is showered with a light
// mass (mShower, default 5 GeV) so that its dead cone is effectively off,
// while the physical top mass is kept for everything else. The three steps
// mirror TopDeadConeOffBase + TopDeadConeOffVetoHook in the standalone
// Pythia8 main116.h example; see the header for the details.

#include "TopDeadConeMassShiftVeto.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

using namespace Pythia8;

TopDeadConeMassShiftVetoHook::TopDeadConeMassShiftVetoHook(
  const edm::ParameterSet& iConfig)
  : mShower(iConfig.exists("showerMass")
      ? iConfig.getParameter<double>("showerMass") : 5.),
    usePhysPS(iConfig.exists("usePhysPS")
      ? iConfig.getParameter<bool>("usePhysPS") : true) {}

TopDeadConeMassShiftVetoHook::~TopDeadConeMassShiftVetoHook() {
  printStatistics();
}

//==========================================================================

// 1. Shift the tops to the shower mass (Step 1 of the header comment).
// A top-antitop pair is shifted against itself; a single top against the
// other outgoing particle of the hard process with the largest pair mass
// (the light quark in t-channel, the antiquark in s-channel, the W in tW),
// which keeps its own mass. Events without a top are left alone.
bool TopDeadConeMassShiftVetoHook::doVetoProcessLevel(Event& process) {
  processPtr = &process;
  tops.clear();
  deltaTheta.clear();
  std::vector<int> iOut;
  for (int i = 0; i < process.size(); ++i)
    if ( (process[i].statusAbs() == 22 || process[i].statusAbs() == 23)
      && process[i].mother1() == 3) iOut.push_back(i);
  int iT = -1, iA = -1, nTop = 0;
  for (int i : iOut) if (process[i].idAbs() == 6) {
    ++nTop;
    if (process[i].id() > 0) iT = i; else iA = i;
  }
  if (nTop == 0) return false;
  if (nTop > 2 || (nTop == 2 && (iT < 0 || iA < 0))) {
    ++nSkipProc; return false; }
  auto store = [&](int iTop, int iPartner) {
    TopInfo t;
    t.iProc = iTop; t.id = process[iTop].id();
    t.pOrig = process[iTop].p(); t.mOrig = process[iTop].m();
    t.iProcPartner = iPartner; t.pPartnerOrig = process[iPartner].p();
    tops.push_back(t);
    mPhys[t.id > 0 ? 0 : 1] = t.mOrig;
  };
  if (nTop == 2) {
    store(iT, iA); store(iA, iT);
    Vec4 pTop = process[iT].p(), pAnti = process[iA].p();
    if (!pShift(pTop, pAnti, mShower, mShower)) return true;
    process[iT].p(pTop);  process[iT].m(mShower);
    process[iA].p(pAnti); process[iA].m(mShower);
  } else {
    int iTop = (iT >= 0) ? iT : iA, iPartner = -1;
    double m2Max = 0.;
    for (int i : iOut) if (i != iTop) {
      double m2 = (process[iTop].p() + process[i].p()).m2Calc();
      if (m2 > m2Max) { m2Max = m2; iPartner = i; }
    }
    if (iPartner < 0) return true;
    store(iTop, iPartner);
    Vec4 pTop = process[iTop].p(), pP = process[iPartner].p();
    if (!pShift(pTop, pP, mShower, process[iPartner].m())) return true;
    process[iTop].p(pTop); process[iTop].m(mShower);
    process[iPartner].p(pP);
    ++nSingleTop;
  }
  // Tops with lab energy below their mass already from the shift.
  for (const TopInfo& t : tops)
    nLowEProc += (process[t.iProc].e() < t.mOrig);
  return false;
}

//==========================================================================

// 2. Veto t -> t g emissions outside the physical-top phase space.
// SimpleTimeShower::branch appends the new radiator, emission and recoiler
// in this order (local recoil, the default). The evolution variables are
// reconstructed in the dipole rest frame: the branching sets
// emt = (1 - r) emt0 and rad = rad0 + r emt0, r = m2Rad / m2, where emt0
// carries the energy fraction 1 - z of radiator + emission. For an incoming
// recoiler, the shower works with the outgoing momentum
// 2 pBefore - pAfter of the recoiler, which is massless.
bool TopDeadConeMassShiftVetoHook::doVetoFSREmission(int sizeOld,
  const Event& event, int /*iSys*/, bool /*inResonance*/) {
  // Only veto in events whose tops were actually shifted to mShower. In
  // events without tops, and in skipped events (more than one top of a
  // sign, e.g. ttH / four-top), the tops keep their physical masses and
  // the shower already respects their phase space: applying the light-top
  // correction here would artificially reject valid emissions (and use
  // stale per-event masses). tops is cleared at the start of every
  // doVetoProcessLevel and only filled when the shift was applied.
  if (tops.empty()) return false;
  if (event.size() - sizeOld < 3) return false;
  const Particle& rad = event[sizeOld];
  const Particle& emt = event[sizeOld + 1];
  const Particle& rec = event[sizeOld + 2];
  if (rad.idAbs() != 6 || emt.id() != 21) return false;
  if (rad.status() != 51 || emt.status() != 51) { ++nSkip; return false; }
  Vec4 pRecNow = rec.p();
  double m2Rec = rec.m2();
  if (rec.status() == -53) {
    int iRecBef = rec.daughter1();
    if (iRecBef <= 0) { ++nSkip; return false; }
    pRecNow = 2. * event[iRecBef].p() - rec.p();
    m2Rec = 0.;
  } else if (rec.status() != 52) { ++nSkip; return false; }
  Vec4 pDip = rad.p() + emt.p() + pRecNow;
  RotBstMatrix toDip;
  toDip.bstback(pDip);
  Vec4 pRad = rad.p(), pEmt = emt.p();
  pRad.rotbst(toDip);
  pEmt.rotbst(toDip);
  double m2    = (pRad + pEmt).m2Calc();
  double m2Rad = pow2(rad.m());
  double z     = 1. - pEmt.e() / ((1. - m2Rad / m2) * (pRad + pEmt).e());
  double pT2   = z * (1. - z) * (m2 - m2Rad);
  return !passPhysicalPS(rad.id(), pT2, z, pDip.m2Calc(), m2Rec);
}

//==========================================================================

// 3. Restore the physical masses before the tops decay (Step 3 of the
// header comment). A single top is restored first with (the final copy of)
// its recoil partner, then via the single/global fallbacks.
bool TopDeadConeMassShiftVetoHook::doVetoPartonLevelEarly(
  const Event& eventIn) {
  if (tops.empty()) return false;
  Event& event = const_cast<Event&>(eventIn);
  ++nRestore;
  // Final copies of the tops and of the single-top recoil partner.
  std::vector<int> iFin;
  for (TopInfo& t : tops) {
    int iF = -1;
    for (int i = 0; i < event.size(); ++i)
      if (event[i].isFinal() && event[i].id() == t.id)
        iF = (iF < 0) ? i : -2;
    if (iF < 0) { ++nFail; return true; }
    iFin.push_back(iF);
  }
  // Final partons of the hard system, the only allowed partners.
  std::vector<int> iHard;
  for (int i = 0; i < partonSystemsPtr->sizeOut(0); ++i) {
    int iOut = partonSystemsPtr->getOut(0, i);
    if (event[iOut].isFinal()) iHard.push_back(iOut);
  }
  std::vector<Vec4> pBef;
  for (int j = 0; j < int(tops.size()); ++j) {
    pBef.push_back(event[iFin[j]].p());
    // Tops that have lost more energy than a physical top could.
    nLowE += (event[iFin[j]].e() < tops[j].mOrig);
    ++nTopRestore;
  }
  // A retried parton level would have showered the restored tops.
  if (abs(event[iFin[0]].m() - mShower) > 1e-6) ++nRetry;
  bool done = false;
  if (tops.size() == 2) {
    Vec4 pTop = event[iFin[0]].p(), pAnti = event[iFin[1]].p();
    if (pShift(pTop, pAnti, tops[0].mOrig, tops[1].mOrig)) {
      ++nPair; done = true;
      event[iFin[0]].p(pTop);  event[iFin[0]].m(tops[0].mOrig);
      event[iFin[1]].p(pAnti); event[iFin[1]].m(tops[1].mOrig);
    }
  } else {
    // Single top: first with (the final copy of) its recoil partner.
    int iP = event[tops[0].iProcPartner].iBotCopyId();
    if (iP > 0 && event[iP].isFinal()
      && std::find(iHard.begin(), iHard.end(), iP) != iHard.end()) {
      Vec4 pT = event[iFin[0]].p(), pP = event[iP].p();
      if (pShift(pT, pP, tops[0].mOrig, event[iP].m())) {
        ++nPartner; done = true;
        event[iFin[0]].p(pT); event[iFin[0]].m(tops[0].mOrig);
        event[iP].p(pP);
      }
    }
  }
  if (!done) {
    bool allSingle = true;
    for (int j = 0; j < int(tops.size()); ++j)
      allSingle = allSingle
        && restoreSingle(event, iHard, iFin[j], tops[j].mOrig);
    if (!allSingle) {
      if (restoreGlobal(event, iHard, iFin)) ++nGlobal;
      else { ++nFail; return true; }
    }
  }
  // Size of the restoration: change of direction and energy of the tops,
  // as (top, antitop), -1 for a missing one.
  deltaTheta = {-1., -1.};
  for (int j = 0; j < int(tops.size()); ++j) {
    deltaTheta[tops[j].id > 0 ? 0 : 1] = theta(pBef[j], event[iFin[j]].p());
    sumDeltaE += abs(event[iFin[j]].e() - pBef[j].e());
  }
  // Restore the process record: Pythia attaches the decay products by
  // boosting them from the process-record particle to the showered one.
  for (const TopInfo& t : tops) {
    (*processPtr)[t.iProc].p(t.pOrig); (*processPtr)[t.iProc].m(t.mOrig);
    if (tops.size() == 1) (*processPtr)[t.iProcPartner].p(t.pPartnerOrig);
  }
  return false;
}

//==========================================================================

// Phase-space check of an FSR trial (pT2, z) for a top radiator of mass m,
// when the shower was run with top mass mShower (cf.
// SimpleTimeShower::pT2nextQCD). m2Dip and m2Rec are the dipole and
// recoiler masses squared of the actual trial; the dipole mass is
// corrected for the heavier radiator, keeping 2 pRad.pRec fixed.
static bool topPassPS(double pT2, double z, double m2DipIn, double m2Rec,
  double mShower, double m) {
  if (z <= 0. || z >= 1.) return false;
  double m2Dip = m2DipIn + pow2(m) - pow2(mShower);
  double m2DipCorr = pow2(sqrt(m2Dip) - sqrt(m2Rec)) - pow2(m);
  if (m2DipCorr <= 4. * pT2) return false;
  double zMin = 0.5 - sqrtpos( 0.25 - pT2 / m2DipCorr );
  if (zMin < 1e-8) zMin = pT2 / m2DipCorr;
  double m2 = pow2(m) + pT2 / (z * (1. - z));
  return z > zMin && z < 1. - zMin
    && m2 * m2Dip < z * (1. - z) * pow2(m2Dip + m2 - m2Rec);
}

//==========================================================================

// Is the t -> t g trial (pT2, z) with dipole and recoiler masses squared
// m2Dip and m2Rec of the light-top shower inside the phase space of the
// physical top? Counts the trials and rejections.
bool TopDeadConeMassShiftVetoHook::passPhysicalPS(int idRad, double pT2,
  double z, double m2Dip, double m2Rec) {
  ++nTrial;
  if (topPassPS(pT2, z, m2Dip, m2Rec, mShower, mPhys[idRad > 0 ? 0 : 1]))
    return true;
  ++nRejectPS;
  return false;
}

//==========================================================================

// Restore the mass of top iT together with one partner of the hard
// system: its colour partner if possible, else the parton (not a top)
// giving the largest pair mass. Returns false if no partner works.
bool TopDeadConeMassShiftVetoHook::restoreSingle(Event& event,
  const std::vector<int>& iHard, int iT, double mT) {
  if (abs(event[iT].m() - mT) < 1e-9) return true;
  int colT = (event[iT].id() > 0) ? event[iT].col() : event[iT].acol();
  int iColPartner = -1, iMaxMass = -1;
  double m2Max = 0.;
  for (int i : iHard) {
    if (event[i].idAbs() == 6) continue;
    if (colT > 0 && ( (event[iT].id() > 0 && event[i].acol() == colT)
      || (event[iT].id() < 0 && event[i].col() == colT) )) iColPartner = i;
    double m2 = (event[iT].p() + event[i].p()).m2Calc();
    if (m2 > m2Max) { m2Max = m2; iMaxMass = i; }
  }
  for (int iP : {iColPartner, iMaxMass}) {
    if (iP < 0) continue;
    Vec4 pT = event[iT].p(), pP = event[iP].p();
    if (!pShift(pT, pP, mT, event[iP].m())) continue;
    event[iT].p(pT); event[iT].m(mT);
    event[iP].p(pP);
    if (iP == iColPartner) ++nColPartner; else ++nMaxMass;
    return true;
  }
  return false;
}

//==========================================================================

// Fallback: rescale the three-momenta of all final partons of the hard
// system in its rest frame, with the tops at their physical masses.
bool TopDeadConeMassShiftVetoHook::restoreGlobal(Event& event,
  const std::vector<int>& iHard, const std::vector<int>& iFin) {
  for (int j = 0; j < int(iFin.size()); ++j)
    event[iFin[j]].m(tops[j].mOrig);
  Vec4 pSum;
  double mSum = 0.;
  for (int i : iHard) { pSum += event[i].p(); mSum += event[i].m(); }
  double mSys = pSum.mCalc();
  if (mSum >= mSys) return false;
  RotBstMatrix toCM;
  toCM.bstback(pSum);
  std::vector<Vec4> pCM;
  for (int i : iHard) { Vec4 pNow = event[i].p(); pNow.rotbst(toCM);
    pCM.push_back(pNow); }
  // Find the common scale factor of the three-momenta by bisection.
  double fLow = 0., fHigh = 1.;
  auto eTot = [&](double f) { double e = 0.;
    for (int j = 0; j < int(iHard.size()); ++j)
      e += sqrt( pow2(f) * pCM[j].pAbs2() + pow2(event[iHard[j]].m()) );
    return e; };
  while (eTot(fHigh) < mSys) fHigh *= 2.;
  for (int iter = 0; iter < 60; ++iter) {
    double f = 0.5 * (fLow + fHigh);
    if (eTot(f) > mSys) fHigh = f; else fLow = f;
  }
  double f = 0.5 * (fLow + fHigh);
  RotBstMatrix toLab;
  toLab.bst(pSum);
  for (int j = 0; j < int(iHard.size()); ++j) {
    Vec4 pNow( f * pCM[j].px(), f * pCM[j].py(), f * pCM[j].pz(), 0.);
    pNow.e( sqrt( pNow.pAbs2() + pow2(event[iHard[j]].m()) ) );
    pNow.rotbst(toLab);
    event[iHard[j]].p(pNow);
  }
  return true;
}

//==========================================================================

// End-of-run statistics, mirroring TopDeadConeOffVetoHook in main116.h.
void TopDeadConeMassShiftVetoHook::printStatistics() const {
  std::cout << "\n TopDeadConeMassShiftVetoHook (mShower = " << mShower
            << " GeV" << (usePhysPS ? ", physical-top phase space" : "")
            << ")\n"
            << "   t -> t g trials " << nTrial << ", rejected outside"
            << " physical phase space " << nRejectPS << " ("
            << 100. * nRejectPS / std::max(1L, nTrial) << " %)\n"
            << "   mass restorations " << nRestore << ", failed (event"
            << " vetoed) " << nFail << " ("
            << 100. * nFail / std::max(1L, nRestore) << " %)"
            << ", showered with physical mass (retries) " << nRetry << "\n"
            << "   single-top events " << nSingleTop << ", restored with"
            << " their recoil partner " << nPartner << "\n"
            << "   restored as pair " << nPair << "; single tops restored"
            << " with colour partner " << nColPartner
            << ", with max-mass partner " << nMaxMass
            << "; global rescaling " << nGlobal << "\n"
            << "   tops with E_lab < m_t before restoration " << nLowE << " ("
            << 100. * nLowE / std::max(1L, nTopRestore) << " % of tops), of"
            << " which already after the shift to mShower " << nLowEProc
            << "\n"
            << "   mean |Delta E| per top " << sumDeltaE
               / std::max(1L, nTopRestore) << " GeV\n"
            << "   hard processes with more than one top of a sign, left"
            << " alone " << nSkipProc << "\n"
            << "   emissions with an unexpected record layout, not checked "
            << nSkip << "\n";
}
