/***************************************************************************
 *            stl/signal_family.hpp
 *
 *  Copyright  2026  Luca Geretti
 ****************************************************************************/

/*
 *  This file is part of Ariadne STL.
 *
 *  Ariadne STL is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne STL is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne STL. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file stl/signal_family.hpp
 *  @brief Abstract families of signals and refinable existence candidates.
 */

#ifndef ARIADNE_STL_SIGNAL_FAMILY_HPP
#define ARIADNE_STL_SIGNAL_FAMILY_HPP

#include <functional>
#include <memory>
#include <vector>

#include "stl/signal.hpp"

namespace Ariadne {

/** @brief A potentially feasible subset of a physical signal family.
 *  @details A successful certification guarantees a nonempty subset of
 *  the target family and an oracle enclosing every signal of this candidate.
 *  The same physical choices must be represented by all queries. A null
 *  oracle means unresolved feasibility, not emptiness. Refinement may
 *  return any collection of subfamilies; it is not required to cover the
 *  candidate because unsuccessful witness search never proves absence.
 */
template<class Signal>
class SignalWitnessCandidateInterface {
  public:
    using SignalHandle = std::shared_ptr<const Signal>;
    using Handle = std::shared_ptr<const SignalWitnessCandidateInterface<Signal>>;

    virtual ~SignalWitnessCandidateInterface() = default;
    /** @brief Enclose the candidate and certify that it contains a physical signal. */
    virtual SignalHandle certify() const = 0;
    /** @brief Produce refined candidates, without assuming existence. */
    virtual std::vector<Handle> refine() const { return {}; }
};

/** @brief Evidence provider for one physical family of validated signals.
 *  @details The signal interface is the observation oracle; it need not
 *  describe a single exact trajectory. The family exposes alternatives
 *  separately and distinguishes outer coverage from certified existence.
 *  All providers must refer to the same target family of physical signals,
 *  defined over the intended verification domain. Oracles may provide
 *  partial observations, following the underlying monitor's semantics.
 *  Outer pieces may admit spurious signals and need not be physically
 *  realizable. They must be valid outer observation oracles.
 */
template<class Signal>
class SignalFamilyInterface {
    static_assert(Same<typename Signal::Paradigm, ValidatedTag>);

  public:
    using SignalType = Signal;
    using WitnessCandidate = SignalWitnessCandidateInterface<Signal>;
    using WitnessHandle = typename WitnessCandidate::Handle;
    using CoverVisitor = std::function<bool(const Signal&)>;
    using WitnessVisitor = std::function<bool(const WitnessHandle&)>;

    virtual ~SignalFamilyInterface() = default;

    /** @brief Visit covering observation oracles until the visitor returns false.
     *  @return True only if the visited pieces cover the entire physical
     *  family and traversal completed. A complete cover with zero pieces
     *  certifies an empty family. An incomplete cover, even if it has no
     *  pieces, proves neither emptiness nor existence.
     */
    virtual bool visit_cover(const CoverVisitor&) const { return false; }

    /** @brief Visit initial witness candidates until the visitor returns false.
     *  @details No completeness claim is required of this enumeration.
     */
    virtual void visit_witness_candidates(const WitnessVisitor&) const {}
};

/** @brief Validated family of irregularly sampled signals. */
using SampledSignalFamilyInterface = SignalFamilyInterface<SampledSignalInterface<ValidatedTag>>;
/** @brief Validated family of integer-step signals. */
using DiscreteTimeSignalFamilyInterface = SignalFamilyInterface<DiscreteTimeSignalInterface<ValidatedTag>>;
/** @brief Validated family of continuous physical-time signals. */
using ContinuousTimeSignalFamilyInterface = SignalFamilyInterface<ContinuousTimeSignalInterface<ValidatedTag>>;

} // namespace Ariadne

#endif // ARIADNE_STL_SIGNAL_FAMILY_HPP
