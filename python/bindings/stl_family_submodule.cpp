/***************************************************************************
 *            python/bindings/stl_family_submodule.cpp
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

/** @file python/bindings/stl_family_submodule.cpp
 *  @brief Bind validated signal families and their witness search.
 */

#include <memory>
#include <utility>
#include <vector>

#include "pybind11.hpp"
#include "stl_precision_bindings.hpp"

#include "ariadne-stl.hpp"

using namespace Ariadne;
namespace py = pybind11;

namespace {

using TimeConversion = Rational (*)(const py::handle&);

/** @brief Check an optional provider callback without treating false as absent. */
void require_callback(const py::object& callback) {
    if (!callback.is_none() && !PyCallable_Check(callback.ptr()))
        throw py::type_error("STL evidence provider must be callable or None");
}

/** @brief Require an explicit Boolean coverage or visitor decision. */
bool explicit_bool(const py::handle& value) {
    if (!py::isinstance<py::bool_>(value))
        throw py::type_error("STL coverage and visitor decisions must be Python bool");
    return py::cast<bool>(value);
}

/** @brief Adapt Python certification and refinement to the native candidate interface.
 *  @details The shared signal and candidate holders preserve lifetimes across
 *  deferred refinement and return the actual candidate, not a copied wrapper.
 *  The callbacks are invoked synchronously by the Python monitoring entry
 *  points; they are subject to the same numerical preconditions as C++.
 */
template<class Signal>
class PythonWitnessCandidate final : public SignalWitnessCandidateInterface<Signal> {
    using Base = SignalWitnessCandidateInterface<Signal>;
    py::object _certify;
    py::object _refine;

  public:
    PythonWitnessCandidate(py::object certify, py::object refine, STLPrecision precision = dp)
        : Base(precision), _certify(std::move(certify)), _refine(std::move(refine)) {
        require_callback(_certify);
        require_callback(_refine);
        if (_certify.is_none())
            throw py::type_error("STL witness certification callback is required");
    }

    typename Base::SignalHandle certify() const override {
        py::gil_scoped_acquire lock;
        const auto value = _certify();
        if (value.is_none())
            return {};
        return value.template cast<std::shared_ptr<Signal>>();
    }

    std::vector<typename Base::Handle> refine() const override {
        py::gil_scoped_acquire lock;
        std::vector<typename Base::Handle> result;
        if (!_refine.is_none()) {
            const auto children = _refine().template cast<py::iterable>();
            for (const auto& child: children) {
                if (child.is_none())
                    throw py::type_error("STL refinement cannot contain a null candidate");
                result.push_back(child.template cast<std::shared_ptr<Base>>());
            }
        }
        return result;
    }
};

/** @brief Lazy Python providers of the two independent native evidence channels.
 *  @details The cover callback returns (iterable, complete), where complete
 *  is a bool or a zero-argument bool callback evaluated only after complete
 *  traversal. The witness callback returns an iterable of initial candidates.
 *  No callback is required for an unavailable channel.
 */
template<class Signal>
class PythonSignalFamily final : public SignalFamilyInterface<Signal> {
    using Base = SignalFamilyInterface<Signal>;
    using Candidate = typename Base::WitnessCandidate;
    py::object _cover;
    py::object _witnesses;

    template<class Visitor>
    bool traverse_cover(Visitor&& visit) const {
        py::gil_scoped_acquire lock;
        if (_cover.is_none())
            return false;
        const auto description = _cover().template cast<py::tuple>();
        if (description.size() != 2u)
            throw py::value_error("STL cover callback must return (iterable, complete)");
        const auto pieces = description[0].template cast<py::iterable>();
        const py::object completion = description[1];
        for (const auto& item: pieces) {
            if (item.is_none())
                throw py::type_error("STL cover cannot contain a null signal");
            const auto signal = item.template cast<std::shared_ptr<Signal>>();
            if (!visit(*signal, item))
                return false;
        }
        if (PyCallable_Check(completion.ptr()))
            return explicit_bool(completion());
        return explicit_bool(completion);
    }

  public:
    PythonSignalFamily(py::object cover, py::object witnesses, STLPrecision precision = dp)
        : Base(precision), _cover(std::move(cover)), _witnesses(std::move(witnesses)) {
        require_callback(_cover);
        require_callback(_witnesses);
    }

    bool visit_cover(const typename Base::CoverVisitor& visit) const override {
        return traverse_cover([&](const Signal& signal, const py::handle&) { return visit(signal); });
    }

    /** @brief Give Python visitors the original owning Python signal object. */
    bool visit_python_cover(const py::function& visit) const {
        return traverse_cover([&](const Signal&, const py::handle& item) { return explicit_bool(visit(item)); });
    }

    void visit_witness_candidates(const typename Base::WitnessVisitor& visit) const override {
        py::gil_scoped_acquire lock;
        if (_witnesses.is_none())
            return;
        const auto candidates = _witnesses().template cast<py::iterable>();
        for (const auto& item: candidates) {
            if (item.is_none())
                throw py::type_error("STL family cannot contain a null candidate");
            const auto candidate = item.template cast<std::shared_ptr<Candidate>>();
            if (!visit(candidate))
                return;
        }
    }
};

template<class Signal>
void export_family(py::module& m, const char* family_interface, const char* family_name,
                   const char* candidate_interface, const char* candidate_name,
                   TimeConversion time) {
    using Family = SignalFamilyInterface<Signal>;
    using Candidate = SignalWitnessCandidateInterface<Signal>;
    using PythonFamily = PythonSignalFamily<Signal>;
    using PythonCandidate = PythonWitnessCandidate<Signal>;

    py::class_<Candidate, std::shared_ptr<Candidate>>(m, candidate_interface)
        .def("precision", [](const Candidate& candidate) { return STLPython::native_to_python(candidate.precision()); })
        .def("certify", [](const Candidate& candidate) {
            // Python has no const-qualified object view. The provider
            // contract requires treating certified observations as read-only.
            return std::const_pointer_cast<Signal>(candidate.certify());
        })
        .def("refine", [](const Candidate& candidate) {
            py::list children;
            for (const auto& child: candidate.refine())
                children.append(py::cast(std::const_pointer_cast<Candidate>(child)));
            return children;
        });
    py::class_<PythonCandidate, Candidate, std::shared_ptr<PythonCandidate>>(m, candidate_name)
        .def(py::init([](py::object certify, py::object refine, const py::object& precision) {
                 return std::make_shared<PythonCandidate>(std::move(certify), std::move(refine), STLPython::precision_from_python(precision));
             }),
             py::arg("certify"), py::arg("refine") = py::none(), py::arg("precision") = py::cast(dp));

    py::class_<Family, std::shared_ptr<Family>>(m, family_interface)
        .def("precision", [](const Family& family) { return STLPython::native_to_python(family.precision()); })
        .def("visit_witness_candidates", [](const Family& family, const py::function& visitor) { family.visit_witness_candidates([&](const typename Family::WitnessHandle& candidate) {
                                                                                                     return explicit_bool(visitor(py::cast(std::const_pointer_cast<Candidate>(candidate))));
                                                                                                 }); }, py::arg("visitor"));
    // A native cover visitor can receive a borrowed stack-local oracle.
    // Expose direct Python cover traversal only on the owning Python
    // provider, rather than let a borrowed native oracle escape to Python.
    py::class_<PythonFamily, Family, std::shared_ptr<PythonFamily>>(m, family_name)
        .def(py::init([](py::object cover, py::object witnesses, const py::object& precision) {
                 return std::make_shared<PythonFamily>(std::move(cover), std::move(witnesses), STLPython::precision_from_python(precision));
             }),
             py::arg("cover") = py::none(), py::arg("witnesses") = py::none(), py::arg("precision") = py::cast(dp))
        .def("visit_cover", &PythonFamily::visit_python_cover, py::arg("visitor"));

    if constexpr (Same<Signal, ContinuousTimeSignalInterface<ValidatedTag>>) {
        const auto universal = [time](const STLFormula& f, const Family& family, const py::object& t,
                                      const STLSignalFamilyMonitorOptions& options, const STLContinuousMonitorOptions& continuous) {
            return Ariadne::all(f, family, time(t), options, continuous);
        };
        const auto existential = [time](const STLFormula& f, const Family& family, const py::object& t,
                                        const STLSignalFamilyMonitorOptions& options, const STLContinuousMonitorOptions& continuous) {
            return Ariadne::exists(f, family, time(t), options, continuous);
        };
        for (const auto* name: {"all", "A"})
            m.def(name, universal, py::arg("formula"), py::arg("family"), py::arg("time"),
                  py::arg("options") = STLSignalFamilyMonitorOptions(), py::arg("continuous") = STLContinuousMonitorOptions());
        for (const auto* name: {"exists", "E"})
            m.def(name, existential, py::arg("formula"), py::arg("family"), py::arg("time"),
                  py::arg("options") = STLSignalFamilyMonitorOptions(), py::arg("continuous") = STLContinuousMonitorOptions());
        m.def("find_signal_witness", [time](const STLFormula& f, const Family& family, const py::object& t, const STLSignalFamilyMonitorOptions& options, const STLContinuousMonitorOptions& continuous) { return std::const_pointer_cast<Candidate>(Ariadne::find_signal_witness(f, family, time(t), options, continuous)); }, py::arg("formula"), py::arg("family"), py::arg("time"), py::arg("options") = STLSignalFamilyMonitorOptions(), py::arg("continuous") = STLContinuousMonitorOptions());
    } else {
        const auto universal = [time](const STLFormula& f, const Family& family, const py::object& t,
                                      const STLSignalFamilyMonitorOptions& options) {
            return Ariadne::all(f, family, time(t), options);
        };
        const auto existential = [time](const STLFormula& f, const Family& family, const py::object& t,
                                        const STLSignalFamilyMonitorOptions& options) {
            return Ariadne::exists(f, family, time(t), options);
        };
        for (const auto* name: {"all", "A"})
            m.def(name, universal, py::arg("formula"), py::arg("family"), py::arg("time"),
                  py::arg("options") = STLSignalFamilyMonitorOptions());
        for (const auto* name: {"exists", "E"})
            m.def(name, existential, py::arg("formula"), py::arg("family"), py::arg("time"),
                  py::arg("options") = STLSignalFamilyMonitorOptions());
        m.def("find_signal_witness", [time](const STLFormula& f, const Family& family, const py::object& t, const STLSignalFamilyMonitorOptions& options) { return std::const_pointer_cast<Candidate>(Ariadne::find_signal_witness(f, family, time(t), options)); }, py::arg("formula"), py::arg("family"), py::arg("time"), py::arg("options") = STLSignalFamilyMonitorOptions());
    }
}

} // namespace

void stl_family_submodule(py::module& m, TimeConversion time) {
    py::class_<STLSignalFamilyMonitorOptions>(m, "STLSignalFamilyMonitorOptions")
        .def(py::init([](SizeType cover, SizeType witnesses, SizeType depth) {
                 return STLSignalFamilyMonitorOptions{cover, witnesses, depth};
             }),
             py::arg("maximum_cover_signals") = STLSignalFamilyMonitorOptions{}.maximum_cover_signals,
             py::arg("maximum_witness_candidates") = STLSignalFamilyMonitorOptions{}.maximum_witness_candidates,
             py::arg("maximum_refinement_depth") = STLSignalFamilyMonitorOptions{}.maximum_refinement_depth)
        .def_readwrite("maximum_cover_signals", &STLSignalFamilyMonitorOptions::maximum_cover_signals)
        .def_readwrite("maximum_witness_candidates", &STLSignalFamilyMonitorOptions::maximum_witness_candidates)
        .def_readwrite("maximum_refinement_depth", &STLSignalFamilyMonitorOptions::maximum_refinement_depth);

    export_family<SampledSignalInterface<ValidatedTag>>(m, "SampledSignalFamilyInterface", "SampledSignalFamily",
                                                        "SampledSignalWitnessCandidateInterface", "SampledSignalWitnessCandidate", time);
    export_family<DiscreteTimeSignalInterface<ValidatedTag>>(m, "DiscreteTimeSignalFamilyInterface", "DiscreteTimeSignalFamily",
                                                             "DiscreteTimeSignalWitnessCandidateInterface", "DiscreteTimeSignalWitnessCandidate", time);
    export_family<ContinuousTimeSignalInterface<ValidatedTag>>(m, "ContinuousTimeSignalFamilyInterface", "ContinuousTimeSignalFamily",
                                                               "ContinuousTimeSignalWitnessCandidateInterface", "ContinuousTimeSignalWitnessCandidate", time);
}
