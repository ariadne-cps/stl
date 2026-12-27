/***************************************************************************
 *            python/bindings/stl_submodule.cpp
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

/** @file python/bindings/stl_submodule.cpp
 *  @brief Expose STL formula construction and sampled monitors to Python.
 */

#include <memory>
#include <sstream>

#include "pybind11.hpp"
#include "stl_precision_bindings.hpp"

#include "ariadne-stl.hpp"

using namespace Ariadne;
namespace py = pybind11;
namespace {
template<class X>
std::string printed(const X& x) {
    std::ostringstream stream;
    stream << x;
    return stream.str();
}
Integer python_integer(const py::handle& obj) {
    if (py::isinstance<py::bool_>(obj)) {
        throw py::type_error("STL time must not be a boolean");
    }
    return Integer(py::str(obj).cast<std::string>());
}
Rational exact_time(const py::handle& obj) {
    if (py::isinstance<py::int_>(obj)) {
        return Rational(python_integer(obj));
    }
    if (py::isinstance<Integer>(obj)) {
        return Rational(py::cast<Integer>(obj));
    }
    return py::cast<Rational>(obj);
}
STLTimeInterval interval_from_python(const py::object& obj) {
    if (py::isinstance<STLTimeInterval>(obj)) {
        return obj.cast<STLTimeInterval>();
    }
    if (py::isinstance<py::tuple>(obj) || py::isinstance<py::list>(obj)) {
        auto seq = obj.cast<py::sequence>();
        if (seq.size() != 2) {
            throw py::value_error("STL time interval requires two endpoints");
        }
        return STLTimeInterval(exact_time(seq[0]), exact_time(seq[1]));
    }
    throw py::type_error("Expected STLTimeInterval or an endpoint pair");
}
std::vector<std::string> names_of(const Set<Identifier>& vars) {
    std::vector<std::string> names;
    for (const auto& v: vars) {
        names.push_back(printed(v));
    }
    return names;
}
// Accept the Geometry handle, an exact box, or a registered Geometry interface.
ValidatedEuclideanCompactSet state_set_from_python(const py::handle& obj) {
    if (py::isinstance<ValidatedEuclideanCompactSet>(obj)) {
        return py::cast<ValidatedEuclideanCompactSet>(obj);
    }
    if (py::isinstance<FloatDPExactBox>(obj)) {
        return stl_compact_set(py::cast<FloatDPExactBox>(obj));
    }
    if (py::isinstance<ValidatedEuclideanCompactSetInterface>(obj)) {
        const auto& source = py::cast<const ValidatedEuclideanCompactSetInterface&>(obj);
        std::unique_ptr<SetInterfaceBase<RealVector>> copy(source.clone());
        const auto* compact = dynamic_cast<const ValidatedEuclideanCompactSetInterface*>(copy.get());
        if (!compact) {
            throw py::type_error("Invalid compact-set clone");
        }
        (void)copy.release();
        return ValidatedEuclideanCompactSet(compact);
    }
    throw py::type_error("Expected a validated compact set or exact box");
}
// Select the representation from the producer's declared arithmetic.
// In particular, do not let Python's implicit scalar/vector conversions
// turn a DP callback result into apparently native MP evidence.
template<class P>
STLSampleValue<P> native_state_from_python(const py::handle& obj, const STLPrecision& precision) {
    using MPState = STLMPState<P>;
    using DPState = typename STLSignalTraits<P>::ValueType;
    if (std::holds_alternative<MultiplePrecision>(precision)) {
        if (!py::isinstance<MPState>(obj)) {
            throw py::type_error("MP STL producer must return its native MP vector");
        }
        return STLSampleValue<P>(std::in_place_type<MPState>, py::cast<MPState>(obj));
    }
    if (py::isinstance<MPState>(obj)) {
        throw py::type_error("DP STL producer cannot return an MP state");
    }
    if constexpr (Same<P, ApproximateTag>) {
        return STLSampleValue<P>(std::in_place_type<DPState>, py::cast<DPState>(obj));
    } else {
        return STLSampleValue<P>(std::in_place_type<DPState>, state_set_from_python(obj));
    }
}
Integer exact_step(const py::handle& obj) {
    if (py::isinstance<py::int_>(obj)) {
        return python_integer(obj);
    }
    return py::cast<Integer>(obj);
}
RationalInterval physical_interval(const py::handle& obj) {
    if (!py::isinstance<py::tuple>(obj) && !py::isinstance<py::list>(obj)) {
        throw py::type_error("Expected a pair of physical-time endpoints");
    }
    auto seq = py::cast<py::sequence>(obj);
    if (seq.size() != 2) {
        throw py::value_error("Expected two physical-time endpoints");
    }
    return RationalInterval(exact_time(seq[0]), exact_time(seq[1]));
}
py::tuple endpoints(const RationalInterval& time) {
    return py::make_tuple(time.lower_bound(), time.upper_bound());
}
// Python receives the same abstract compact-set handle as C++.
void export_signal_set(py::module& m) {
    py::class_<ValidatedEuclideanCompactSet>(m, "ValidatedSTLStateSet")
        .def(py::init([](const py::object& set) { return state_set_from_python(set); }))
        .def("dimension", &ValidatedEuclideanCompactSet::dimension)
        .def("bounding_box", &ValidatedEuclideanCompactSet::bounding_box)
        .def("inside", &ValidatedEuclideanCompactSet::inside)
        .def("separated", &ValidatedEuclideanCompactSet::separated);
}
// Keep the C++ homogeneous result carrier in Python. A plain list loses
// precision metadata when empty. Iteration and indexing expose native values.
template<class Result>
void export_quantitative_result(py::module& m, const char* name) {
    py::class_<Result>(m, name)
        .def("precision", [](const Result& result) { return STLPython::native_to_python(result.precision()); })
        .def("values", [](const Result& result) { return STLPython::native_to_python(result.values()); })
        .def("__len__", [](const Result& result) {
            return std::visit([](const auto& data) { return data.size(); }, result.values());
        })
        .def("__getitem__", [](const Result& result, py::ssize_t index) {
            return std::visit([index](const auto& data) {
                const auto n = static_cast<py::ssize_t>(data.size());
                const auto i = index < 0 ? index + n : index;
                if (i < 0 || i >= n) {
                    throw py::index_error("STL result index out of range");
                }
                return py::cast(data[static_cast<std::size_t>(i)], py::return_value_policy::copy);
            },
                              result.values());
        })
        .def("__getitem__", [](const Result& result, const py::slice& slice) {
            return STLPython::native_to_python(result.values()).attr("__getitem__")(slice);
        })
        .def("__iter__", [](const Result& result) {
            // The Python list iterator owns the snapshot; it can outlive
            // the C++ result and cannot mutate its stored evidence.
            return py::iter(STLPython::native_to_python(result.values()));
        });
}

template<class P>
void export_signal(py::module& m, const char* name, const char* interface_name) {
    using Interface = SampledSignalInterface<P>;
    using Signal = BasicSTLSampledSignal<P>;
    using Scalar = typename STLSignalTraits<P>::ScalarType;
    auto interface = py::class_<Interface, std::shared_ptr<Interface>>(m, interface_name);
    interface.def("space", &Interface::space, py::return_value_policy::copy)
        .def("dimension", &Interface::dimension)
        .def("size", &Interface::size)
        .def("__len__", &Interface::size)
        .def("empty", &Interface::empty)
        .def("time", &Interface::time)
        .def("value", &Interface::value)
        .def("precision", [](const Interface& s) { return STLPython::native_to_python(s.precision()); })
        .def("sample_value", [](const Interface& s, SizeType i) { return STLPython::native_to_python(s.sample_value(i)); })
        .def("observe", [](const Interface& s, const EffectiveScalarMultivariateFunction& f, SizeType i) { return STLPython::native_to_python(s.observe(f, i)); }, py::arg("function"), py::arg("index"))
        .def("evaluate", [](const Interface& s, const py::object& t) { return s.evaluate(exact_time(t)); })
        .def("evaluate_range", [](const Interface& s, const EffectiveScalarMultivariateFunction& f, SizeType i) { return s.evaluate_range(f, i); }, py::arg("function"), py::arg("index"))
        .def("index", [](const Interface& s, const py::object& t) { return s.index(exact_time(t)); });
    if constexpr (Same<P, ValidatedTag>) {
        interface.def("range", [](const Interface& s, const py::object& time) { return s.range(physical_interval(time)); }, py::arg("time"));
        interface.def("observe", [](const Interface& s, const EffectiveScalarMultivariateFunction& f, const py::object& time) { return STLPython::native_to_python(s.observe(f, physical_interval(time))); }, py::arg("function"), py::arg("time"));
        interface.def("evaluate_range", [](const Interface& s, const EffectiveScalarMultivariateFunction& f, const py::object& time) { return s.evaluate_range(f, physical_interval(time)); }, py::arg("function"), py::arg("time"));
    }
    auto cls = py::class_<Signal, Interface, std::shared_ptr<Signal>>(m, name);
    cls.def(py::init<const RealSpace&>())
        .def(py::init([](const RealSpace& space, const py::object& precision) {
                 return Signal(space, STLPython::precision_from_python(precision));
             }),
             py::arg("space"), py::arg("precision"))
        .def("append", [](Signal& s, const py::object& t, const py::object& values) {
            if (py::isinstance<STLMPState<P>>(values)) {
                s.append_native(exact_time(t), values.cast<STLMPState<P>>());
            } else {
                stl_require_dp(s.precision());
                s.append(exact_time(t), values.cast<Vector<Scalar>>());
            }
        })
        .def("append_native", [](Signal& s, const py::object& t, const py::object& values) {
            if (!py::isinstance<STLMPState<P>>(values)) {
                throw py::type_error("Expected a native MP state vector");
            }
            s.append_native(exact_time(t), values.cast<STLMPState<P>>());
        });
    if constexpr (Same<P, ApproximateTag>) {
        cls.def("append_point", [](Signal& s, const py::object& t, const FloatDPApproximationPoint& point) { s.append_point(exact_time(t), point); });
        cls.def("values", [](const Signal& s, SizeType i) { return s.value(i).vector(); });
    } else {
        cls.def("append_set", [](Signal& s, const py::object& t, const py::object& set) { s.append_set(exact_time(t), state_set_from_python(set)); });
        cls.def("append_box", [](Signal& s, const py::object& t, const FloatDPExactBox& box) { s.append_box(exact_time(t), box); });
    }
    m.def("satisfies", [](const STLFormula& f, const Interface& s, const py::object& t) { return satisfies(f, s, exact_time(t)); }, py::arg("formula"), py::arg("signal"), py::arg("time"));
    m.def("robustness", [](const STLFormula& f, const Interface& s, const py::object& t) { return STLPython::native_to_python(standard_robustness(f, s, exact_time(t))); }, py::arg("formula"), py::arg("signal"), py::arg("time"));
    m.def("satisfaction_trace", [](const STLFormula& f, const Interface& s) { return satisfaction_trace(f, s); }, py::arg("formula"), py::arg("signal"));
    m.def("robustness_trace", [](const STLFormula& f, const Interface& s) { return standard_robustness_trace(f, s); }, py::arg("formula"), py::arg("signal"));
}
template<class P>
void export_discrete_signal(py::module& m, const char* interface_name, const char* name) {
    using Interface = DiscreteTimeSignalInterface<P>;
    using Base = SampledSignalInterface<P>;
    using Signal = FunctionalDiscreteTimeSignal<P>;
    using Value = typename STLSignalTraits<P>::ValueType;
    py::class_<Interface, Base, std::shared_ptr<Interface>>(m, interface_name)
        .def("first_step", &Interface::first_step)
        .def("step", &Interface::step)
        .def("evaluate", [](const Interface& s, const py::object& k) { return s.evaluate(exact_step(k)); })
        .def("state_at", [](const Interface& s, const py::object& k) {
            return STLPython::native_to_python(s.sample_value(s.index(Rational(exact_step(k)))));
        });
    py::class_<Signal, Interface, std::shared_ptr<Signal>>(m, name)
        .def(py::init([](const RealSpace& space, const py::object& first, SizeType n, py::function callback) {
            return Signal(space, exact_step(first), n, [callback](const Integer& k) -> Value {
                py::gil_scoped_acquire lock;
                if constexpr (Same<P, ApproximateTag>) {
                    return callback(k).cast<Value>();
                } else {
                    return state_set_from_python(callback(k));
                }
            });
        }))
        .def(py::init([](const RealSpace& space, const py::object& first, SizeType n, py::function callback, const py::object& precision) {
                 const auto pr = STLPython::precision_from_python(precision);
                 return Signal(space, exact_step(first), n, pr, [callback, pr](const Integer& k) {
                     py::gil_scoped_acquire lock;
                     return native_state_from_python<P>(callback(k), pr);
                 });
             }),
             py::arg("space"), py::arg("first"), py::arg("size"), py::arg("callback"), py::arg("precision"));
}
void export_continuous_signals(py::module& m) {
    using ApproximateInterface = ContinuousTimeSignalInterface<ApproximateTag>;
    using ApproximateSignal = FunctionalContinuousTimeSignal<ApproximateTag>;
    py::class_<ApproximateInterface, std::shared_ptr<ApproximateInterface>>(m, "ApproximateContinuousTimeSignalInterface")
        .def("space", &ApproximateInterface::space, py::return_value_policy::copy)
        .def("domain", [](const ApproximateInterface& s) { return endpoints(s.domain()); })
        .def("precision", [](const ApproximateInterface& s) { return STLPython::native_to_python(s.precision()); })
        .def("state_at", [](const ApproximateInterface& s, const py::object& t) { return STLPython::native_to_python(s.state_at(exact_time(t))); })
        .def("observe", [](const ApproximateInterface& s, const EffectiveScalarMultivariateFunction& f, const py::object& t) { return STLPython::native_to_python(s.observe(f, exact_time(t))); }, py::arg("function"), py::arg("time"))
        .def("evaluate", [](const ApproximateInterface& s, const py::object& t) { return s.evaluate(exact_time(t)); })
        .def("evaluate_range", [](const ApproximateInterface& s, const EffectiveScalarMultivariateFunction& f, const py::object& t) { return s.evaluate_range(f, exact_time(t)); }, py::arg("function"), py::arg("time"));
    py::class_<ApproximateSignal, ApproximateInterface, std::shared_ptr<ApproximateSignal>>(m, "ApproximateContinuousTimeSignal")
        .def(py::init([](const RealSpace& space, const py::object& domain, py::function callback) {
            return ApproximateSignal(space, physical_interval(domain), [callback](const Rational& t) {
                py::gil_scoped_acquire lock;
                return callback(t).cast<FloatDPApproximationPoint>();
            });
        }))
        .def(py::init([](const RealSpace& space, const py::object& domain, py::function callback, const py::object& precision) {
                 const auto pr = STLPython::precision_from_python(precision);
                 return ApproximateSignal(space, physical_interval(domain), pr, [callback, pr](const Rational& t) {
                     py::gil_scoped_acquire lock;
                     return native_state_from_python<ApproximateTag>(callback(t), pr);
                 });
             }),
             py::arg("space"), py::arg("domain"), py::arg("callback"), py::arg("precision"));
    using ValidatedInterface = ContinuousTimeSignalInterface<ValidatedTag>;
    using ValidatedSignal = FunctionalContinuousTimeSignal<ValidatedTag>;
    py::class_<ValidatedInterface, std::shared_ptr<ValidatedInterface>>(m, "ValidatedContinuousTimeSignalInterface")
        .def("space", &ValidatedInterface::space, py::return_value_policy::copy)
        .def("domain", [](const ValidatedInterface& s) { return endpoints(s.domain()); })
        .def("precision", [](const ValidatedInterface& s) { return STLPython::native_to_python(s.precision()); })
        .def("state_at", [](const ValidatedInterface& s, const py::object& t) { return STLPython::native_to_python(s.state_at(exact_time(t))); })
        .def("state_range", [](const ValidatedInterface& s, const py::object& t) { return STLPython::native_to_python(s.state_range(physical_interval(t))); })
        .def("observe", [](const ValidatedInterface& s, const EffectiveScalarMultivariateFunction& f, const py::object& t) {
            if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
                return STLPython::native_to_python(s.observe(f, physical_interval(t)));
            }
            return STLPython::native_to_python(s.observe(f, exact_time(t))); }, py::arg("function"), py::arg("time"))
        .def("evaluate", [](const ValidatedInterface& s, const py::object& t) { return s.evaluate(exact_time(t)); })
        .def("range", [](const ValidatedInterface& s, const py::object& time) { return s.range(physical_interval(time)); })
        .def("evaluate_range", [](const ValidatedInterface& s, const EffectiveScalarMultivariateFunction& f, const py::object& t) {
            if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
                return s.evaluate_range(f, physical_interval(t));
            }
            return s.evaluate_range(f, exact_time(t)); });
    py::class_<ValidatedSignal, ValidatedInterface, std::shared_ptr<ValidatedSignal>>(m, "ValidatedContinuousTimeSignal")
        .def(py::init([](const RealSpace& space, const py::object& domain, py::function point, py::function range) {
            return ValidatedSignal(space, physical_interval(domain), [point](const Rational& t) {
                    py::gil_scoped_acquire lock;
                    return state_set_from_python(point(t)); }, [range](const RationalInterval& time) {
                    py::gil_scoped_acquire lock;
                    return state_set_from_python(range(endpoints(time))); });
        }))
        .def(py::init([](const RealSpace& space, const py::object& domain, py::function point, py::function range, const py::object& precision) {
                 const auto pr = STLPython::precision_from_python(precision);
                 return ValidatedSignal(space, physical_interval(domain), pr, [point, pr](const Rational& t) {
                py::gil_scoped_acquire lock;
                return native_state_from_python<ValidatedTag>(point(t), pr); }, [range, pr](const RationalInterval& time) {
                py::gil_scoped_acquire lock;
                return native_state_from_python<ValidatedTag>(range(endpoints(time)), pr); });
             }),
             py::arg("space"), py::arg("domain"), py::arg("point"), py::arg("range"), py::arg("precision"));
}
} // namespace

void stl_family_submodule(py::module&, Rational (*)(const py::handle&));

void stl_submodule(py::module& m) {
    py::class_<STLTimeInterval>(m, "STLTimeInterval")
        .def(py::init([](const py::object& a, const py::object& b) { return STLTimeInterval(exact_time(a), exact_time(b)); }))
        .def("lower", &STLTimeInterval::lower, py::return_value_policy::copy)
        .def("upper", &STLTimeInterval::upper, py::return_value_policy::copy)
        .def("width", &STLTimeInterval::width)
        .def("contains", [](const STLTimeInterval& i, const py::object& t) { return i.contains(exact_time(t)); })
        .def("__eq__", [](const STLTimeInterval& a, const STLTimeInterval& b) { return a == b; })
        .def("__str__", &printed<STLTimeInterval>);
    py::enum_<STLComparison>(m, "STLComparison")
        .value("Less", STLComparison::Less)
        .value("LessEqual", STLComparison::LessEqual)
        .value("Greater", STLComparison::Greater)
        .value("GreaterEqual", STLComparison::GreaterEqual);
    py::enum_<STLFormulaKind>(m, "STLFormulaKind")
        .value("TrueConstant", STLFormulaKind::TrueConstant)
        .value("FalseConstant", STLFormulaKind::FalseConstant)
        .value("Atom", STLFormulaKind::Atom)
        .value("Not", STLFormulaKind::Not)
        .value("And", STLFormulaKind::And)
        .value("Or", STLFormulaKind::Or)
        .value("Always", STLFormulaKind::Always)
        .value("Eventually", STLFormulaKind::Eventually)
        .value("Until", STLFormulaKind::Until)
        .value("Release", STLFormulaKind::Release);
    py::class_<STLAtomicPredicate>(m, "STLAtomicPredicate")
        .def(py::init<const ContinuousPredicate&>())
        .def(py::init<const RealExpression&, STLComparison>())
        .def(py::init<const EffectiveScalarMultivariateFunction&, STLComparison>())
        .def("comparison", &STLAtomicPredicate::comparison)
        .def("is_symbolic", &STLAtomicPredicate::is_symbolic)
        .def("expression", &STLAtomicPredicate::expression, py::return_value_policy::copy)
        .def("function", &STLAtomicPredicate::function, py::return_value_policy::copy)
        .def("variables", [](const STLAtomicPredicate& p) { return names_of(p.variables()); })
        .def("margin", &STLAtomicPredicate::margin)
        .def("complement", &STLAtomicPredicate::complement)
        .def("__str__", &printed<STLAtomicPredicate>);
    m.def("identical", [](const STLAtomicPredicate& a, const STLAtomicPredicate& b) { return identical(a, b); });
    py::class_<STLFormula>(m, "STLFormula")
        .def(py::init<Bool>())
        .def(py::init<const STLAtomicPredicate&>())
        .def("kind", &STLFormula::kind)
        .def("arity", &STLFormula::arity)
        .def("child", &STLFormula::child, py::return_value_policy::copy)
        .def("atomic_predicate", &STLFormula::atomic_predicate, py::return_value_policy::copy)
        .def("interval", &STLFormula::interval, py::return_value_policy::copy)
        .def("horizon", &STLFormula::horizon)
        .def("variables", [](const STLFormula& f) { return names_of(f.variables()); })
        .def("__invert__", [](const STLFormula& f) { return !f; })
        .def("__and__", [](const STLFormula& a, const STLFormula& b) { return a && b; })
        .def("__or__", [](const STLFormula& a, const STLFormula& b) { return a || b; })
        .def("__bool__", [](const STLFormula&) -> bool { throw py::type_error("STL formulas are not Python booleans; use &, | and ~"); })
        .def("__str__", &printed<STLFormula>);
    m.def("truth", []() { return truth(); });
    m.def("falsity", []() { return falsity(); });
    m.def("predicate", [](const STLAtomicPredicate& p) { return predicate(p); });
    m.def("predicate", [](const ContinuousPredicate& p) { return predicate(p); });
    m.def("predicate", [](const RealExpression& e, STLComparison c) { return predicate(e, c); });
    m.def("predicate", [](const EffectiveScalarMultivariateFunction& f, STLComparison c) { return predicate(f, c); });
    m.def("implies", [](const STLFormula& a, const STLFormula& b) { return implies(a, b); });
    m.def("identical", [](const STLFormula& a, const STLFormula& b) { return identical(a, b); });
    m.def("negation_normal_form", &negation_normal_form);
    auto globally = [](const STLFormula& f, const py::object& i) { return G(f, interval_from_python(i)); };
    auto finally = [](const STLFormula& f, const py::object& i) { return F(f, interval_from_python(i)); };
    auto until_op = [](const STLFormula& f, const STLFormula& g, const py::object& i) { return U(f, g, interval_from_python(i)); };
    auto release_op = [](const STLFormula& f, const STLFormula& g, const py::object& i) { return R(f, g, interval_from_python(i)); };
    m.def("always", globally);
    m.def("G", globally);
    m.def("eventually", finally);
    m.def("F", finally);
    m.def("until", until_op);
    m.def("U", until_op);
    m.def("release", release_op);
    m.def("R", release_op);
    export_signal_set(m);
    export_quantitative_result<STLRobustnessTrace<ApproximateTag>>(m, "ApproximateSTLRobustnessTrace");
    export_quantitative_result<STLRobustnessTrace<ValidatedTag>>(m, "ValidatedSTLRobustnessTrace");
    export_quantitative_result<STLRobustnessGradient<ApproximateTag>>(m, "ApproximateSTLRobustnessGradient");
    export_quantitative_result<STLRobustnessGradient<ValidatedTag>>(m, "ValidatedSTLRobustnessGradient");
    export_signal<ApproximateTag>(m, "ApproximateSTLSampledSignal", "ApproximateSampledSignalInterface");
    export_signal<ValidatedTag>(m, "ValidatedSTLSampledSignal", "ValidatedSampledSignalInterface");
    m.attr("STLSampledSignal") = m.attr("ApproximateSTLSampledSignal");
    export_discrete_signal<ApproximateTag>(m, "ApproximateDiscreteTimeSignalInterface", "ApproximateDiscreteTimeSignal");
    export_discrete_signal<ValidatedTag>(m, "ValidatedDiscreteTimeSignalInterface", "ValidatedDiscreteTimeSignal");
    export_continuous_signals(m);
    py::class_<STLContinuousMonitorOptions>(m, "STLContinuousMonitorOptions")
        .def(py::init([](const py::object& step, SizeType budget) {
                 return STLContinuousMonitorOptions(exact_time(step), budget);
             }),
             py::arg("maximum_step") = py::cast(Rational(1, 10)), py::arg("maximum_evaluations") = STLContinuousMonitorOptions().maximum_evaluations())
        .def("maximum_step", &STLContinuousMonitorOptions::maximum_step, py::return_value_policy::copy)
        .def("maximum_evaluations", &STLContinuousMonitorOptions::maximum_evaluations);
    stl_family_submodule(m, exact_time);
    using ApproximateContinuous = ContinuousTimeSignalInterface<ApproximateTag>;
    using ValidatedContinuous = ContinuousTimeSignalInterface<ValidatedTag>;
    m.def("satisfies", [](const STLFormula& f, const ApproximateContinuous& s, const py::object& t, const STLContinuousMonitorOptions& options) { return satisfies(f, s, exact_time(t), options); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("options") = STLContinuousMonitorOptions());
    m.def("robustness", [](const STLFormula& f, const ApproximateContinuous& s, const py::object& t, const STLContinuousMonitorOptions& options) { return STLPython::native_to_python(standard_robustness(f, s, exact_time(t), options)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("options") = STLContinuousMonitorOptions());
    m.def("satisfies", [](const STLFormula& f, const ValidatedContinuous& s, const py::object& t, const STLContinuousMonitorOptions& options) {
        if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
            return satisfies(f, s, physical_interval(t), options);
        }
        return satisfies(f, s, exact_time(t), options); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("options") = STLContinuousMonitorOptions());
    m.def("robustness", [](const STLFormula& f, const ValidatedContinuous& s, const py::object& t, const STLContinuousMonitorOptions& options) {
        if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
            return STLPython::native_to_python(standard_robustness(f, s, physical_interval(t), options));
        }
        return STLPython::native_to_python(standard_robustness(f, s, exact_time(t), options)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("options") = STLContinuousMonitorOptions());
    py::class_<STLStandardSemantics>(m, "STLStandardSemantics")
        .def(py::init<>());
    py::class_<STLSmoothSemantics>(m, "STLSmoothSemantics")
        .def(py::init([](const py::object& beta) {
                 return STLSmoothSemantics(exact_time(beta));
             }),
             py::arg("beta") = py::cast(Rational(10)))
        .def("beta", &STLSmoothSemantics::beta, py::return_value_policy::copy);
    using ApproximateSampled = SampledSignalInterface<ApproximateTag>;
    using ValidatedSampled = SampledSignalInterface<ValidatedTag>;
    m.def("robustness", [](const STLFormula& f, const ApproximateSampled& s, const py::object& t, const STLStandardSemantics&) { return STLPython::native_to_python(standard_robustness(f, s, exact_time(t))); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"));
    m.def("robustness_trace", [](const STLFormula& f, const ApproximateSampled& s, const STLStandardSemantics&) { return standard_robustness_trace(f, s); }, py::arg("formula"), py::arg("signal"), py::arg("semantics"));
    m.def("robustness", [](const STLFormula& f, const ApproximateSampled& s, const py::object& t, const STLSmoothSemantics& semantics) { return STLPython::native_to_python(smooth_robustness(f, s, exact_time(t), semantics)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"));
    m.def("robustness_trace", [](const STLFormula& f, const ApproximateSampled& s, const STLSmoothSemantics& semantics) { return smooth_robustness_trace(f, s, semantics); }, py::arg("formula"), py::arg("signal"), py::arg("semantics"));
    m.def("robustness", [](const STLFormula& f, const ValidatedSampled& s, const py::object& t, const STLStandardSemantics&) { return STLPython::native_to_python(standard_robustness(f, s, exact_time(t))); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"));
    m.def("robustness_trace", [](const STLFormula& f, const ValidatedSampled& s, const STLStandardSemantics&) { return standard_robustness_trace(f, s); }, py::arg("formula"), py::arg("signal"), py::arg("semantics"));
    m.def("robustness", [](const STLFormula& f, const ValidatedSampled& s, const py::object& t, const STLSmoothSemantics& semantics) { return STLPython::native_to_python(smooth_robustness(f, s, exact_time(t), semantics)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"));
    m.def("robustness_trace", [](const STLFormula& f, const ValidatedSampled& s, const STLSmoothSemantics& semantics) { return smooth_robustness_trace(f, s, semantics); }, py::arg("formula"), py::arg("signal"), py::arg("semantics"));
    m.def("smooth_robustness_enclosure", [](const STLFormula& f, const ValidatedSampled& s, const py::object& t, const STLSmoothSemantics& semantics) { return STLPython::native_to_python(smooth_robustness_bounds(f, s, exact_time(t), semantics)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics") = STLSmoothSemantics());
    m.def("robustness", [](const STLFormula& f, const ApproximateContinuous& s, const py::object& t, const STLStandardSemantics&, const STLContinuousMonitorOptions& grid) { return STLPython::native_to_python(standard_robustness(f, s, exact_time(t), grid)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"), py::arg("grid") = STLContinuousMonitorOptions());
    m.def("robustness", [](const STLFormula& f, const ApproximateContinuous& s, const py::object& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) { return STLPython::native_to_python(smooth_robustness(f, s, exact_time(t), semantics, grid)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"), py::arg("grid") = STLContinuousMonitorOptions());
    m.def("robustness", [](const STLFormula& f, const ValidatedContinuous& s, const py::object& t, const STLStandardSemantics&, const STLContinuousMonitorOptions& grid) {
        if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
            return STLPython::native_to_python(standard_robustness(f, s, physical_interval(t), grid));
        }
        return STLPython::native_to_python(standard_robustness(f, s, exact_time(t), grid)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"), py::arg("grid") = STLContinuousMonitorOptions());
    m.def("robustness", [](const STLFormula& f, const ValidatedContinuous& s, const py::object& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
        if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
            return STLPython::native_to_python(smooth_robustness(f, s, physical_interval(t), semantics, grid));
        }
        return STLPython::native_to_python(smooth_robustness(f, s, exact_time(t), semantics, grid)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"), py::arg("grid") = STLContinuousMonitorOptions());
    m.def("smooth_robustness_enclosure", [](const STLFormula& f, const ValidatedContinuous& s, const py::object& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
        if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
            return STLPython::native_to_python(smooth_robustness_bounds(f, s, physical_interval(t), semantics, grid));
        }
        return STLPython::native_to_python(smooth_robustness_bounds(f, s, exact_time(t), semantics, grid)); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics") = STLSmoothSemantics(), py::arg("grid") = STLContinuousMonitorOptions());
    m.def("smooth_robustness_enclosure_trace", [](const STLFormula& f, const ValidatedSampled& s, const STLSmoothSemantics& semantics) { return smooth_robustness_bounds_trace(f, s, semantics); }, py::arg("formula"), py::arg("signal"), py::arg("semantics") = STLSmoothSemantics());
    m.def("robustness_gradient", [](const STLFormula& f, const ApproximateSampled& s, const py::object& t, const STLSmoothSemantics& semantics) { return smooth_robustness_gradient(f, s, exact_time(t), semantics); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"));
    m.def("robustness_gradient", [](const STLFormula& f, const ValidatedSampled& s, const py::object& t, const STLSmoothSemantics& semantics) { return smooth_robustness_gradient(f, s, exact_time(t), semantics); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"));
    m.def("robustness_gradient", [](const STLFormula& f, const ApproximateContinuous& s, const py::object& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) { return smooth_robustness_gradient(f, s, exact_time(t), semantics, grid); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"), py::arg("grid") = STLContinuousMonitorOptions());
    m.def("robustness_gradient", [](const STLFormula& f, const ValidatedContinuous& s, const py::object& t, const STLSmoothSemantics& semantics, const STLContinuousMonitorOptions& grid) {
        if (py::isinstance<py::tuple>(t) || py::isinstance<py::list>(t)) {
            return smooth_robustness_gradient(f, s, physical_interval(t), semantics, grid);
        }
        return smooth_robustness_gradient(f, s, exact_time(t), semantics, grid); }, py::arg("formula"), py::arg("signal"), py::arg("time"), py::arg("semantics"), py::arg("grid") = STLContinuousMonitorOptions());
}
