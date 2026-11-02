# -*- coding: utf-8 -*-
# Pythia8DeadConeTopHooks_cfi.py
#
# Example configuration file showing how to use the top-quark dead-cone hooks
# (MasslessTopLHEInputHook, MassRestorationTopHook, MasslessTopWeightHook)
# with the standard CMSSW Pythia8 generator.
#
# These hooks port the b-quark dead-cone hooks to the top quark. The three
# options correspond to the three options in the standalone Pythia8 main116.cc
# example.
#
# HOW TO USE
# -----------
# Add this line to your generator configuration:
#
#   import GeneratorInterface.Pythia8Interface.Pythia8DeadConeTopHooks_cfi
#
# then replace the 'Pythia8:parameters' list in your Pythia8Hadronizer (or
# Pythia8HepMC3Hadronizer) filter with one of the example configurations below,
# e.g.:
#
#   process.generator = GeneratorInterface.Pythia8Interface.Pythia8DeadConeTopHooks_cfi.exampleDeadConeTopGenerator
#
# The examples demonstrate two different strategies:
#
# Option 1 (recommended for LHE):  make the LHE top quarks massless (massless
#   shower) and restore the top mass after the shower, BEFORE the top decays.
#   This uses only standard Pythia UserHooks (no modified Pythia needed).
#
#   MasslessTopLHEInputHook -- massless-izes the final-state top quarks coming
#   from the LHE hard process before the shower runs. (Needed because the
#   setting 6:m0 = 0.0 only affects top quarks created by Pythia itself, not
#   the top quarks from the LHE hard process.)
#
#   MassRestorationTopHook -- restores the top masses after the shower and
#   before the top decays, by a global rescale of the hard-process system in
#   its CM frame. Runs at canVetoPartonLevelEarly (unlike the b version, which
#   runs at canVetoPartonLevel).
#
# Option 2 (reweighting): soften the top dead cone by reweighting the FSR
#   trial-emission probability, while keeping the top massive. This REQUIRES
#   the locally-modified Pythia build (the enhanceEmission UserHook added to
#   SimpleTimeShower.cc / UserHooks.h).
#
#   MasslessTopWeightHook -- reweights the FSR trial-emission probability by
#   W = ((theta^2 + theta0^2)/(theta^2 + thetaTgt^2))^2, where theta0 = mT/E
#   and thetaTgt = mTgt/E. For mTgt = 4.8 GeV the dead cone is shifted from
#   the top scale to the bottom scale.
#
# IMPORTANT: top vs bottom
#   * The top mass is 172.5 GeV, so the dead-cone angle theta0 = mT/E is much
#     larger than for the b quark, and the reweighting weight is much bigger.
#     Keep UncertaintyBands:overSampleFSR large (your local Pythia build
#     raises the maximum to 100) or lower topTarget / maxWeight, otherwise the
#     shower efficiency drops.
#   * The top decays (t -> bW) before hadronization. Mass restoration must
#     therefore happen BEFORE the decay (canVetoPartonLevelEarly), not after
#     (canVetoPartonLevel) as in the b case.

from Configurations.PConfig import PConfig
from Configuration.StandardSequences.GeometryIdeal import geometry
import FWCore.ParameterSet.Config as cms

process = PConfig.process

process.maxEvents = cms.untracked.int32(1000)
process.messages = cms.Service("MessageLogger",
    default = cms.untracked.PSet(
        threshold = cms.string("WARNING")
    )
)

# ---------------------------------------------------------------------------
# Top-quark dead-cone settings
# ---------------------------------------------------------------------------

# Option 1: massless-ize the LHE tops + restore the top mass before the decay.
# Uses only standard Pythia UserHooks (no modified Pythia needed).
process.pythia8DeadConeTopRestorationSettings = cms.vstring(
    # Make the top quark massless in the shower.
    '6:m0 = 0.0',
)

# Option 2: soften the top dead cone by reweighting FSR emissions (massive
# top). Requires the locally-modified Pythia build.
process.pythia8DeadConeTopWeightSettings = cms.vstring(
    # The top quark stays massive (do NOT set 6:m0 = 0.0 for this option).
    # Enable the enhance-emission path.
    'Enhancements:doEnhanceTrial = on',
    # Enable the uncertainty-band machinery so the delayed-acceptance path in
    # SimpleTimeShower::pTnext() is active and the physical accept probability
    # (including the dead cone) is stored in dip.pAccept.
    'UncertaintyBands:doVariations = on',
    'UncertaintyBands:List = { dummy fsr:muRfac=1.0 }',
    # Over-sample the FSR to compensate for the large top dead-cone weight.
    # Your local Pythia build raises the maximum to 100.
    'UncertaintyBands:overSampleFSR = 100.0',
)

# ---------------------------------------------------------------------------
# Example generators
# ---------------------------------------------------------------------------

# Option 1 (recommended for LHE): massless shower + mass restoration before
# the top decays.
process.exampleDeadConeTopRestorationGenerator = cms.EDFilter(
    "Pythia8HadronizerFilter",
    maxEvents = cms.uint32(1),
    pythia8 = cms.PSet(
        # ...your usual LHE / hard-process settings here...
        parameters = process.pythia8DeadConeTopRestorationSettings,
        # Attach the two hooks. The MasslessTopLHEInputHook runs at process
        # level (massless-izes the LHE tops); the MassRestorationTopHook runs
        # at parton level early (restores the top mass before the decay).
        UserCustomization = cms.VPSet(
            cms.PSet(
                pluginName = cms.string("MasslessTopLHEInputHook"),
            ),
            cms.PSet(
                pluginName = cms.string("MassRestorationTopHook"),
                # Mass to restore to the top quarks (GeV).
                topMass = cms.double(172.5),
            ),
        ),
    ),
)

# Option 2: reweight the FSR emissions to soften the top dead cone (massive
# top). Requires the locally-modified Pythia build.
process.exampleDeadConeTopWeightGenerator = cms.EDFilter(
    "Pythia8HadronizerFilter",
    maxEvents = cms.uint32(1),
    pythia8 = cms.PSet(
        # ...your usual LHE / hard-process settings here...
        parameters = process.pythia8DeadConeTopWeightSettings,
        UserCustomization = cms.VPSet(
            cms.PSet(
                pluginName = cms.string("MasslessTopWeightHook"),
                # Nominal top mass (GeV), used as the source of the dead cone.
                topMass = cms.double(172.5),
                # Target mass (GeV) the dead cone is shifted to. 4.8 GeV
                # (bottom mass) shifts the dead cone from the top to the bottom
                # scale. Use 0.0 for full dead-cone removal.
                topTarget = cms.double(4.8),
                # Cap on the enhancement weight. Because mT is large the
                # weight can get big; lower this (or raise overSampleFSR) to
                # keep the over-sampling sufficient.
                maxWeight = cms.double(100.0),
            ),
        ),
    ),
)

# Note: if you use the HepMC3 variant of the hadronizer, the cfi and hooks are
# the same; just change the filter type to "Pythia8HepMC3HadronizerFilter".
