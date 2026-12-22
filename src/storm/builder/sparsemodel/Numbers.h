#pragma once

#include <cmath>
#include <type_traits>

#include "storm/adapters/IntervalAdapter.h"
#include "storm/adapters/RationalFunctionAdapter.h"
#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCode.h"
#include "storm/utility/constants.h"

/*!
 * Operations on the numbers that occur as probabilities, rates, and rewards of the built model: reals (double or rational numbers), intervals of reals,
 * and rational functions.
 */
namespace storm::builder::sparsemodel {

/// The kind of numbers that may occur as probabilities, rates, and rewards.
enum class NumberDomain { Reals, Intervals, RationalFunctions };

template<typename Number>
constexpr NumberDomain numberDomainOf =
    std::is_same_v<Number, storm::RationalFunction> ? NumberDomain::RationalFunctions
                                                    : (storm::IsIntervalType<Number> ? NumberDomain::Intervals : NumberDomain::Reals);

namespace numbers {

/// Converts numbers between the types used during exploration and the value type of the model. Rounds to the nearest double if necessary.
template<typename Target, typename Source>
inline Target convert(Source const& value) {
    using storm::storage::sparse::compiledexpressions::toNearestDouble;
    if constexpr (std::is_same_v<Target, double> && std::is_same_v<Source, storm::RationalNumber>) {
        return toNearestDouble(value);
    } else if constexpr (std::is_same_v<Target, storm::Interval> && std::is_same_v<Source, storm::RationalInterval>) {
        return storm::Interval(toNearestDouble(value.lower()), toNearestDouble(value.upper()));
    } else {
        return storm::utility::convertNumber<Target>(value);
    }
}

/// Floating point computations might yield infinity or NaN (e.g. due to a division by zero).
template<typename Number>
inline bool isFinite(Number const& value) {
    if constexpr (std::is_same_v<Number, double>) {
        return std::isfinite(value);
    } else if constexpr (std::is_same_v<Number, storm::Interval>) {
        return std::isfinite(value.lower()) && std::isfinite(value.upper());
    } else {
        return true;
    }
}

/// Rational functions are only considered to be negative if they are constant.
template<typename Number>
inline bool isNegative(Number const& value) {
    if constexpr (numberDomainOf<Number> == NumberDomain::RationalFunctions) {
        return storm::utility::isConstant(value) && !storm::utility::isNonNegative(value);
    } else if constexpr (numberDomainOf<Number> == NumberDomain::Intervals) {
        return value.lower() < storm::utility::zero<storm::IntervalBaseType<Number>>();
    } else {
        return value < storm::utility::zero<Number>();
    }
}

/// Checks whether a division by the given (non-negative) number is possible.
template<typename Number>
inline bool isInvertible(Number const& value) {
    if constexpr (numberDomainOf<Number> == NumberDomain::Intervals) {
        return !isNegative(value) && !storm::utility::isZero(value.lower());
    } else {
        return !storm::utility::isZero(value);
    }
}

/// Checks whether the given sum of probabilities might be one. Sums that depend on parameters are not checked.
template<typename Number, typename Tolerance>
inline bool mightBeOne(Number const& sum, Tolerance const& tolerance) {
    if constexpr (numberDomainOf<Number> == NumberDomain::RationalFunctions) {
        return !storm::utility::isConstant(sum) || storm::utility::isOne(sum);
    } else {
        auto const one = storm::utility::one<Tolerance>();
        if constexpr (numberDomainOf<Number> == NumberDomain::Intervals) {
            return sum.lower() <= one + tolerance && sum.upper() >= one - tolerance;
        } else {
            return sum <= one + tolerance && sum >= one - tolerance;
        }
    }
}

}  // namespace numbers
}  // namespace storm::builder::sparsemodel
