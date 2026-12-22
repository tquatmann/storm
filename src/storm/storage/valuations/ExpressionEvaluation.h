#pragma once

#include <memory>
#include <vector>

#include "storm/expressions/Expression.h"
#include "storm/languages/umb/GenericVector.h"
#include "storm/languages/umb/ModelIndex.h"
#include "storm/languages/umb/UmbModelForward.h"

namespace storm::expressions {
class ExpressionManager;
}

namespace storm::storage::sparse {

class ValuationsStorage;

/*!
 * The arithmetic that is used to evaluate expressions.
 */
enum class ExpressionArithmetic {
    Default,  /// 64-bit integers (overflows are detected and raise an error) and doubles
    Exact     /// integers and rational numbers of arbitrary precision
};

/*!
 * Evaluates the given expression for each entity (e.g. for each state).
 *
 * The expression is compiled once (per valuation class) and is then evaluated directly on the packed valuations. This is much faster than loading all
 * variable values of an entity into an ExpressionEvaluator.
 *
 * Variables of the expression are matched with the variables of the valuations by their name.
 * Boolean, integer (signed and unsigned), double, and rational variables are supported. Integers with more than 64 bits and rationals require Exact
 * arithmetic. An exception is thrown if
 *   - the expression refers to a variable that is unknown for some entity, or that has an unsupported type (strings and intervals)
 *   - the evaluation reads an optional variable that has no value for the considered entity
 *   - the evaluation fails, e.g., due to an integer overflow or (with Exact arithmetic) a division by zero.
 * With Default arithmetic, divisions by zero yield infinity or NaN.
 *
 * @return A vector with one entry per entity. Its type is given by the type of the expression:
 *   - bool for Boolean expressions
 *   - int64_t for integer expressions
 *   - double (Default arithmetic) or storm::RationalNumber (Exact arithmetic) for rational expressions. Note that the operator '/' always yields a rational.
 */
storm::umb::GenericVector evaluateExpression(ValuationsStorage const& valuations, storm::expressions::Expression const& expression,
                                             ExpressionArithmetic arithmetic = ExpressionArithmetic::Default);

/*!
 * Evaluates multiple expressions in a single pass over the entities. See evaluateExpression.
 */
std::vector<storm::umb::GenericVector> evaluateExpressions(ValuationsStorage const& valuations, std::vector<storm::expressions::Expression> const& expressions,
                                                           ExpressionArithmetic arithmetic = ExpressionArithmetic::Default);

}  // namespace storm::storage::sparse

namespace storm::umb {

/// The kinds of entities of a UMB model that may have valuations.
using EntityKind = ModelIndex::Annotation::AppliesTo;

/*!
 * Creates an expression manager that declares all variables that occur in the valuations of the given kind of entities.
 * Interval variables are skipped since there is no corresponding expression type.
 */
std::shared_ptr<storm::expressions::ExpressionManager> createExpressionManagerForValuations(UmbModel const& model, EntityKind entityKind);

/*!
 * Evaluates the given expression for each entity (e.g. each state) of the UMB model, using the valuations that are part of the UMB model.
 * See storm::storage::sparse::evaluateExpression for details.
 */
GenericVector evaluateExpression(UmbModel const& model, EntityKind entityKind, storm::expressions::Expression const& expression,
                                 storm::storage::sparse::ExpressionArithmetic arithmetic = storm::storage::sparse::ExpressionArithmetic::Default);

/*!
 * Evaluates multiple expressions in a single pass over the entities. See evaluateExpression.
 */
std::vector<GenericVector> evaluateExpressions(UmbModel const& model, EntityKind entityKind, std::vector<storm::expressions::Expression> const& expressions,
                                               storm::storage::sparse::ExpressionArithmetic arithmetic = storm::storage::sparse::ExpressionArithmetic::Default);

}  // namespace storm::umb
