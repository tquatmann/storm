#include "storm/languages/jani/VariablesToConstantsTransformer.h"

#include <map>
#include <optional>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/languages/jani/Constant.h"
#include "storm/languages/jani/Model.h"
#include "storm/languages/jani/Variable.h"
#include "storm/languages/jani/traverser/AssignmentsFinder.h"
#include "storm/languages/jani/types/BoundedType.h"
#include "storm/languages/jani/visitor/JaniExpressionSubstitutionVisitor.h"

#include "storm/exceptions/UnexpectedException.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/expressions/Expressions.h"
#include "storm/languages/jani/expressions/JaniExpressions.h"

namespace storm {

namespace jani {
namespace detail {
storm::jani::Constant createConstantFromVariable(storm::jani::Variable const& variable) {
    STORM_LOG_ASSERT(variable.hasInitExpression(),
                     "Trying to convert variable " << variable.getName() << " to a constant, but the variable does not have an initial value.");
    // For the name we use the name of the expression variable to assert uniqueness.
    return storm::jani::Constant(variable.getExpressionVariable().getName(), variable.getExpressionVariable(), variable.getInitExpression());
}

using Substitution = std::map<storm::expressions::Variable, storm::expressions::Expression>;

/// Retrieves the values of all constants that are defined.
Substitution getConstantSubstitution(Model const& model) {
    Substitution result;
    for (auto const& constant : model.getConstants()) {
        if (constant.isDefined()) {
            result[constant.getExpressionVariable()] = substituteJaniExpression(constant.getExpression(), result, false);
        }
    }
    return result;
}

/// Checks whether the initial value of the variable violates its bounds. Only considers values that are known, e.g., that do not depend on undefined constants.
bool isKnownToBeOutOfBounds(storm::jani::Variable const& variable, Substitution const& constantSubstitution) {
    if (!variable.getType().isBoundedType()) {
        return false;
    }
    auto const& type = variable.getType().asBoundedType();
    auto getValue = [&constantSubstitution](storm::expressions::Expression const& expression) -> std::optional<storm::RationalNumber> {
        auto const value = substituteJaniExpression(expression, constantSubstitution, false).simplify();
        return value.isLiteral() && value.hasNumericalType() ? std::make_optional(value.evaluateAsRational()) : std::nullopt;
    };
    auto const initialValue = getValue(variable.getInitExpression());
    if (!initialValue) {
        return false;
    }
    auto const lowerBound = type.hasLowerBound() ? getValue(type.getLowerBound()) : std::nullopt;
    auto const upperBound = type.hasUpperBound() ? getValue(type.getUpperBound()) : std::nullopt;
    return (lowerBound && *initialValue < *lowerBound) || (upperBound && *initialValue > *upperBound);
}

template<typename JaniStructureType>
bool canTransformVariable(storm::jani::Variable const& variable, JaniStructureType const& janiStructure, Substitution const& constantSubstitution) {
    // It does not make sense to do this for transient variables.
    if (variable.isTransient()) {
        return false;
    }
    // The jani specification only allows these two types of constants.
    if (!(variable.getType().isBasicType() || variable.getType().isBoundedType())) {
        return false;
    }
    // The variable should have a known initial value.
    if (!variable.hasInitExpression()) {
        return false;
    }
    // Keep variables with an invalid initial value so that the error can still be reported when building the model.
    if (isKnownToBeOutOfBounds(variable, constantSubstitution)) {
        return false;
    }
    // Finally, there should be no assignment that assignes a value to this variable.
    auto assignmentTypes = storm::jani::AssignmentsFinder().find(janiStructure, variable);
    return !assignmentTypes.hasEdgeAssignment && !assignmentTypes.hasEdgeDestinationAssignment && !assignmentTypes.hasLocationAssignment;
}
}  // namespace detail

void VariablesToConstantsTransformer::transform(Model& model) {
    // It is dangerous to erase a variable from a set of variables while iterating over the set.
    // Therefore, we store the variables and erase them later.
    std::vector<storm::expressions::Variable> variablesToErase;
    auto const constantSubstitution = detail::getConstantSubstitution(model);
    for (auto const& globalVar : model.getGlobalVariables()) {
        if (detail::canTransformVariable(globalVar, model, constantSubstitution)) {
            variablesToErase.push_back(globalVar.getExpressionVariable());
        }
    }
    for (auto const& varToErase : variablesToErase) {
        STORM_LOG_INFO("Transformed Variable " << varToErase.getName() << " to a constant since it is not assigned any value.");
        auto erasedJaniVariable = model.getGlobalVariables().eraseVariable(varToErase);
        auto createdConstant = detail::createConstantFromVariable(*erasedJaniVariable);
        model.addConstant(createdConstant);
    }
    for (auto& aut : model.getAutomata()) {
        variablesToErase.clear();
        for (auto const& localVar : aut.getVariables()) {
            if (detail::canTransformVariable(localVar, aut, constantSubstitution)) {
                variablesToErase.push_back(localVar.getExpressionVariable());
            }
        }
        for (auto const& varToErase : variablesToErase) {
            STORM_LOG_INFO("Transformed Variable " << varToErase.getName() << " to a constant since it is not assigned any value.");
            auto erasedJaniVariable = aut.getVariables().eraseVariable(varToErase);
            auto createdConstant = detail::createConstantFromVariable(*erasedJaniVariable);
            model.addConstant(createdConstant);
        }
    }
}
}  // namespace jani
}  // namespace storm
