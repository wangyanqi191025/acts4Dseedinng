// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/detail/UtilityFunctions.hpp"

#include <algorithm>
#include <numeric>
#include <utility>

namespace Acts {
// constructor
template <typename external_spacepoint_t>
SeedFilter<external_spacepoint_t>::SeedFilter(
    const SeedFilterConfig& config,
    IExperimentCuts<external_spacepoint_t>* expCuts /* = 0*/)
    : m_cfg(config), m_experimentCuts(expCuts) {
  if (!config.isInInternalUnits) {
    throw std::runtime_error(
        "SeedFilterConfig not in ACTS internal units in SeedFilter");
  }
}

template <typename external_spacepoint_t>
SeedFilter<external_spacepoint_t>::SeedFilter(
    const SeedFilterConfig& config, std::unique_ptr<const Acts::Logger> logger,
    IExperimentCuts<external_spacepoint_t>* expCuts /* = 0*/)
    : m_cfg(config), m_logger(std::move(logger)), m_experimentCuts(expCuts) {
  if (!config.isInInternalUnits) {
    throw std::runtime_error(
        "SeedFilterConfig not in ACTS internal units in SeedFilter");
  }
}

// function to filter seeds based on all seeds with same bottom- and
// middle-spacepoint.
// return vector must contain weight of each seed
template <typename external_spacepoint_t>
void SeedFilter<external_spacepoint_t>::filterSeeds_2SpFixed(
    const Acts::SpacePointMutableData& mutableData,
    const external_spacepoint_t& bottomSP,
    const external_spacepoint_t& middleSP,
    const std::vector<const external_spacepoint_t*>& topSpVec,
    const std::vector<float>& invHelixDiameterVec,
    const std::vector<float>& impactParametersVec,
    SeedFilterState& seedFilterState,
    CandidatesForMiddleSp<const external_spacepoint_t>& candidates_collector)
    const {
  // seed confirmation
  SeedConfirmationRangeConfig seedConfRange;
  if (m_cfg.seedConfirmation) {
    // check if bottom SP is in the central or forward region
    seedConfRange =
        (bottomSP.z() > m_cfg.centralSeedConfirmationRange.zMaxSeedConf ||
         bottomSP.z() < m_cfg.centralSeedConfirmationRange.zMinSeedConf)
            ? m_cfg.forwardSeedConfirmationRange
            : m_cfg.centralSeedConfirmationRange;
    // set the minimum number of top SP depending on whether the bottom SP is
    // in the central or forward region
    seedFilterState.nTopSeedConf =
        bottomSP.radius() > seedConfRange.rMaxSeedConf
            ? seedConfRange.nTopForLargeR
            : seedConfRange.nTopForSmallR;
  }

  std::size_t maxWeightSeedIndex = 0;
  bool maxWeightSeed = false;
  float weightMax = std::numeric_limits<float>::lowest();
  float zOrigin = seedFilterState.zOrigin;

  // initialize original index locations
  std::vector<std::size_t> topSPIndexVec(topSpVec.size());
  for (std::size_t i(0); i < topSPIndexVec.size(); ++i) {
    topSPIndexVec[i] = i;
  }

  if (topSpVec.size() > 2) {
    // sort indexes based on comparing values in invHelixDiameterVec
    std::ranges::sort(topSPIndexVec, {},
                      [&invHelixDiameterVec](const std::size_t t) {
                        return invHelixDiameterVec[t];
                      });
  }

  // vector containing the radius of all compatible seeds
  std::vector<float> compatibleSeedR;
  compatibleSeedR.reserve(m_cfg.compatSeedLimit);

  std::size_t beginCompTopIndex = 0;
  // loop over top SPs and other compatible top SP candidates
  for (const std::size_t topSPIndex : topSPIndexVec) {
    // if two compatible seeds with high distance in r are found, compatible
    // seeds span 5 layers
    compatibleSeedR.clear();

    float invHelixDiameter = invHelixDiameterVec[topSPIndex];
    float lowerLimitCurv = invHelixDiameter - m_cfg.deltaInvHelixDiameter;
    float upperLimitCurv = invHelixDiameter + m_cfg.deltaInvHelixDiameter;
    // use deltaR instead of top radius
    float currentTopR = m_cfg.useDeltaRorTopRadius
                            ? mutableData.deltaR(topSpVec[topSPIndex]->index())
                            : topSpVec[topSPIndex]->radius();
    float impact = impactParametersVec[topSPIndex];

    float weight = -(impact * m_cfg.impactWeightFactor);

    // loop over compatible top SP candidates
    for (std::size_t variableCompTopIndex = beginCompTopIndex;
         variableCompTopIndex < topSPIndexVec.size(); variableCompTopIndex++) {
      std::size_t compatibleTopSPIndex = topSPIndexVec[variableCompTopIndex];
      if (compatibleTopSPIndex == topSPIndex) {
        continue;
      }

      float otherTopR =
          m_cfg.useDeltaRorTopRadius
              ? mutableData.deltaR(topSpVec[compatibleTopSPIndex]->index())
              : topSpVec[compatibleTopSPIndex]->radius();

      // curvature difference within limits?
      if (invHelixDiameterVec[compatibleTopSPIndex] < lowerLimitCurv) {
        // the SPs are sorted in curvature so we skip unnecessary iterations
        beginCompTopIndex = variableCompTopIndex + 1;
        continue;
      }
      if (invHelixDiameterVec[compatibleTopSPIndex] > upperLimitCurv) {
        // the SPs are sorted in curvature so we skip unnecessary iterations
        break;
      }
      // compared top SP should have at least deltaRMin distance
      float deltaR = currentTopR - otherTopR;
      if (std::abs(deltaR) < m_cfg.deltaRMin) {
        continue;
      }
      bool newCompSeed = true;
      for (const float previousDiameter : compatibleSeedR) {
        // original ATLAS code uses higher min distance for 2nd found compatible
        // seed (20mm instead of 5mm)
        // add new compatible seed only if distance larger than rmin to all
        // other compatible seeds
        if (std::abs(previousDiameter - otherTopR) < m_cfg.deltaRMin) {
          newCompSeed = false;
          break;
        }
      }
      if (newCompSeed) {
        compatibleSeedR.push_back(otherTopR);
        weight += m_cfg.compatSeedWeight;
      }
      if (compatibleSeedR.size() >= m_cfg.compatSeedLimit) {
        break;
      }
    }

    if (m_experimentCuts != nullptr) {
      // add detector specific considerations on the seed weight
      weight += m_experimentCuts->seedWeight(bottomSP, middleSP,
                                             *topSpVec[topSPIndex]);
      // discard seeds according to detector specific cuts (e.g.: weight)
      if (!m_experimentCuts->singleSeedCut(weight, bottomSP, middleSP,
                                           *topSpVec[topSPIndex])) {
        continue;
      }
    }

    // increment in seed weight if number of compatible seeds is larger than
    // numSeedIncrement
    if (compatibleSeedR.size() > m_cfg.numSeedIncrement) {
      weight += m_cfg.seedWeightIncrement;
    }

    if (m_cfg.seedConfirmation) {
      // seed confirmation cuts - keep seeds if they have specific values of
      // impact parameter, z-origin and number of compatible seeds inside a
      // pre-defined range that also depends on the region of the detector (i.e.
      // forward or central region) defined by SeedConfirmationRange
      int deltaSeedConf =
          compatibleSeedR.size() + 1 - seedFilterState.nTopSeedConf;
      if (deltaSeedConf < 0 ||
          (candidates_collector.nHighQualityCandidates() != 0 &&
           deltaSeedConf == 0)) {
        continue;
      }
      bool seedRangeCuts =
          bottomSP.radius() < seedConfRange.seedConfMinBottomRadius ||
          std::abs(zOrigin) > seedConfRange.seedConfMaxZOrigin;
      if (seedRangeCuts && deltaSeedConf == 0 &&
          impact > seedConfRange.minImpactSeedConf) {
        continue;
      }

      // term on the weight that depends on the value of zOrigin
      weight += -(std::abs(zOrigin) * m_cfg.zOriginWeightFactor) +
                m_cfg.compatSeedWeight;

      // skip a bad quality seed if any of its constituents has a weight larger
      // than the seed weight
      if (weight < mutableData.quality(bottomSP.index()) &&
          weight < mutableData.quality(middleSP.index()) &&
          weight < mutableData.quality(topSpVec[topSPIndex]->index())) {
        continue;
      }

      if (deltaSeedConf > 0) {
        // if we have not yet reached our max number of quality seeds we add the
        // new seed to outCont

        // Internally, "push" will also check the max number of quality seeds
        // for a middle sp.
        // If this is reached, we remove the seed with the lowest weight.
        candidates_collector.push(bottomSP, middleSP, *topSpVec[topSPIndex],
                                  weight, zOrigin, true);
      } else if (weight > weightMax) {
        // store weight and index of the best "lower quality" seed
        weightMax = weight;
        maxWeightSeedIndex = topSPIndex;
        maxWeightSeed = true;
      }
    } else {
      // keep the normal behavior without seed quality confirmation
      // if we have not yet reached our max number of seeds we add the new seed
      // to outCont

      candidates_collector.push(bottomSP, middleSP, *topSpVec[topSPIndex],
                                weight, zOrigin, false);
    }
  }  // loop on tops
  // if no high quality seed was found for a certain middle+bottom SP pair,
  // lower quality seeds can be accepted
  if (m_cfg.seedConfirmation && maxWeightSeed &&
      candidates_collector.nHighQualityCandidates() == 0) {
    // if we have not yet reached our max number of seeds we add the new seed to
    // outCont

    candidates_collector.push(bottomSP, middleSP, *topSpVec[maxWeightSeedIndex],
                              weightMax, zOrigin, false);
  }
}

// after creating all seeds with a common middle space point, filter again

template <typename external_spacepoint_t>
template <typename collection_t>
void SeedFilter<external_spacepoint_t>::filterSeeds_1SpFixed(
    Acts::SpacePointMutableData& mutableData,
    CandidatesForMiddleSp<const external_spacepoint_t>& candidates_collector,
    collection_t& outputCollection) const {
  // retrieve all candidates
  // this collection is already sorted
  // higher weights first
  std::size_t numQualitySeeds = candidates_collector.nHighQualityCandidates();
  auto extended_collection = candidates_collector.storage();
  filterSeeds_1SpFixed(mutableData, extended_collection, numQualitySeeds,
                       outputCollection);
}

template <typename external_spacepoint_t>
template <typename collection_t>
void SeedFilter<external_spacepoint_t>::filterSeeds_1SpFixed(
    Acts::SpacePointMutableData& mutableData,
    std::vector<typename CandidatesForMiddleSp<
        const external_spacepoint_t>::value_type>& candidates,
    const std::size_t numQualitySeeds, collection_t& outputCollection) const {
  if (m_experimentCuts != nullptr) {
    candidates = m_experimentCuts->cutPerMiddleSP(std::move(candidates));
  }
ACTS_VERBOSE("m_cfg.applyTripletTimeChi2Cut: "<<m_cfg.applyTripletTimeChi2Cut<<" , m_config.tripletTimeChi2Cut: "<<m_cfg.tripletTimeChi2Cut);

                                              // 5.991464547107982 for 0.05
                                              // 9.210340371976182 for 0.01
                                              // 13.815510557964274 for 0.001
                                              // 18.420680743952364 for 0.0001
                                              // 23.025850929940457 for 0.00001
  // ACTS_VERBOSE("Filtering seeds for 1SpFixed with "
  //              << candidates.size() << " candidates"
  //               << " and " << numQualitySeeds << " quality seeds."
  //              << " Max seeds per SpM: " << m_cfg.maxSeedsPerSpM);
  unsigned int maxSeeds = candidates.size();

  if (maxSeeds > m_cfg.maxSeedsPerSpM) {
    maxSeeds = m_cfg.maxSeedsPerSpM + 1;
  }

  // default filter removes the last seeds if maximum amount exceeded
  // ordering by weight by filterSeeds_2SpFixed means these are the lowest
  // weight seeds
  unsigned int numTotalSeeds = 0;
  for (const auto& [bottom, medium, top, bestSeedQuality, zOrigin,
                    qualitySeed] : candidates) {
    // stop if we reach the maximum number of seeds
    // ACTS_VERBOSE("Considering seed: [b=" << bottom->index()
    //                                 << ", m=" << medium->index()
    //                                 << ", t=" << top->index()
    //                                 << "], quality=" << bestSeedQuality
    //                                 << ", vertexZ=" << zOrigin
    //                                 << ", qualitySeed=" << qualitySeed);
    if (numTotalSeeds >= maxSeeds) {
      break;
    }

    if (m_cfg.seedConfirmation) {
      // continue if higher-quality seeds were found
      if (numQualitySeeds > 0 && !qualitySeed) {
        continue;
      }
      if (bestSeedQuality < mutableData.quality(bottom->index()) &&
          bestSeedQuality < mutableData.quality(medium->index()) &&
          bestSeedQuality < mutableData.quality(top->index())) {
        continue;
      }
    }

    // set quality of seed components
    mutableData.setQuality(bottom->index(), bestSeedQuality);
    mutableData.setQuality(medium->index(), bestSeedQuality);
    mutableData.setQuality(top->index(), bestSeedQuality);

    Acts::Seed<external_spacepoint_t> seed{*bottom, *medium, *top};
    seed.setVertexZ(zOrigin);
    seed.setQuality(bestSeedQuality);
    ACTS_VERBOSE(" seed bottom sp index: " << bottom->index()
                                    << " x: " << bottom->x() << " y: " << bottom->y() << " z: " << bottom->z() << " t: " << bottom->t().value_or(99999)
                                    << " middle sp index: " << medium->index()
                                    << " x: " << medium->x() << " y: " << medium->y() << " z: " << medium->z() << " t: " << medium->t().value_or(99999)
                                    << " top sp index: " << top->index()
                                    << " x: " << top->x() << " y: " << top->y() << " z: " << top->z() << " t: " << top->t().value_or(99999));
    if (m_cfg.applyTripletTimeChi2Cut and bottom->t().has_value() and medium->t().has_value() and top->t().has_value()) 
    {
      const float bottomT0 = bottom->t().value() - std::sqrt(bottom->radius() * bottom->radius() + bottom->z() * bottom->z());
      const float middleT0 = medium->t().value() - std::sqrt(medium->radius() * medium->radius() + medium->z() * medium->z());
      const float topT0 = top->t().value() - std::sqrt(top->radius() * top->radius() + top->z() * top->z());
      const float meanT0 = (bottomT0 + middleT0 + topT0) / 3.;
      const float meanVarT = (bottom->varianceT().value() + medium->varianceT().value() + top->varianceT().value()) / 3.;
      const float s2_t0 = ((bottomT0 - meanT0) * (bottomT0 - meanT0) +
                              (middleT0 - meanT0) * (middleT0 - meanT0) +
                              (topT0 - meanT0) * (topT0 - meanT0)) /
                             2.;
      const float chi2_t0 = 2 * s2_t0 / (meanVarT );
      ACTS_VERBOSE(" seed bottom t0: " << bottomT0
                                    << " middle t0: " << middleT0
                                    << " top t0: " << topT0
                                    << " mean t0: " << meanT0
                                    << " mean var t: " << meanVarT
                                    << " s2 t0: " << s2_t0
                                    << " chi2 t0: " << chi2_t0);
      if (chi2_t0 > m_cfg.tripletTimeChi2Cut) 
      {
        ACTS_INFO(" seed bottom sp index: " << bottom->index()
                                    << " x: " << bottom->x() << " y: " << bottom->y() << " z: " << bottom->z() << " t: " << bottom->t().value_or(99999)
                                    << " middle sp index: " << medium->index()
                                    << " x: " << medium->x() << " y: " << medium->y() << " z: " << medium->z() << " t: " << medium->t().value_or(99999)
                                    << " top sp index: " << top->index()
                                    << " x: " << top->x() << " y: " << top->y() << " z: " << top->z() << " t: " << top->t().value_or(99999));
    
        ACTS_INFO(" seed bottom t0: " << bottomT0
                                    << " middle t0: " << middleT0
                                    << " top t0: " << topT0
                                    << " mean t0: " << meanT0
                                    << " mean var t: " << meanVarT
                                    << " s2 t0: " << s2_t0
                                    << " chi2 t0: " << chi2_t0);
        ACTS_INFO(" seed rejected due to time chi2 cut: " << chi2_t0 << " > " << m_cfg.tripletTimeChi2Cut);
        continue;
      }
    }
    ACTS_VERBOSE("Adding seed: [b=" << bottom->index() << ", m="
                                    << medium->index() << ", t=" << top->index()
                                    << "], quality=" << bestSeedQuality
                                    << ", vertexZ=" << zOrigin);
    Acts::detail::pushBackOrInsertAtEnd(outputCollection, std::move(seed));
    ++numTotalSeeds;
  }
  ACTS_VERBOSE("Identified " << numTotalSeeds << " seeds");
}

}  // namespace Acts
