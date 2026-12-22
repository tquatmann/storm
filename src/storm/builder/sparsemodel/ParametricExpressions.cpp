#include "storm/builder/sparsemodel/ParametricExpressions.h"

#include <optional>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/expressions/BinaryNumericalFunctionExpression.h"
#include "storm/expressions/IfThenElseExpression.h"
#include "storm/expressions/UnaryNumericalFunctionExpression.h"
#include "storm/expressions/VariableExpression.h"
#include "storm/utility/constants.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

ParametricExpressions::ParametricExpressions(std::set<storm::expressions::Variable> const& parameters)
    : parametricVariables(parameters), cache(std::make_shared<storm::RawPolynomialCache>()) {
    for (auto const& parameter : parameters) {
        storm::RawPolynomial const polynomial(storm::createRFVariable(parameter.getName()));
        parameterValues.emplace(parameter.getIndex(), storm::RationalFunction(storm::Polynomial(polynomial, cache)));
    }
}

void ParametricExpressions::addParametricTransientVariable(storm::expressions::Variable const& variable, uint64_t slot) {
    parametricVariables.insert(variable);
    transientVariableSlots.emplace(variable.getIndex(), static_cast<uint32_t>(slot));
    parametricSlots.insert(slot);
}

bool ParametricExpressions::dependsOnParameters(storm::expressions::Expression const& expression) const {
    return expression.containsVariable(parametricVariables);
}

uint32_t ParametricExpressions::addNode(Node const& node) {
    nodes.push_back(node);
    return static_cast<uint32_t>(nodes.size() - 1);
}

uint32_t ParametricExpressions::addConstant(storm::RationalFunction&& value) {
    constants.push_back(std::move(value));
    return addNode({Node::Type::Constant, {}, static_cast<uint32_t>(constants.size() - 1)});
}

storm::RationalFunction ParametricExpressions::apply(Node::Type type, storm::RationalFunction const& first, storm::RationalFunction const& second) {
    switch (type) {
        case Node::Type::Plus:
            return first + second;
        case Node::Type::Minus:
            return first - second;
        case Node::Type::Times:
            return first * second;
        case Node::Type::Divide:
            STORM_LOG_THROW(!storm::utility::isZero(second), storm::exceptions::WrongFormatException,
                            "Division by zero in the expression (" << first << ") / (" << second << ").");
            return first / second;
        default:
            STORM_LOG_ASSERT(false, "Unexpected type of binary operation.");
            return first;
    }
}

storm::RationalFunction ParametricExpressions::applyPower(storm::RationalFunction const& base, int64_t exponent) {
    STORM_LOG_THROW(exponent >= 0 || !storm::utility::isZero(base), storm::exceptions::WrongFormatException, "Power of zero with a negative exponent.");
    return exponent == 0 ? storm::utility::one<storm::RationalFunction>() : storm::utility::pow(base, exponent);
}

uint32_t ParametricExpressions::add(storm::expressions::Expression const& expression, Compiler& compiler) {
    if (!dependsOnParameters(expression)) {
        CompiledExpression const compiled = compiler.compile(expression, ValueKind::Real);
        if (compiled.isConstant) {
            return addConstant(storm::utility::convertNumber<storm::RationalFunction>(compiler.constantValue(compiled)));
        }
        return addNode({Node::Type::ParameterFree, compiled});
    }
    auto const& base = expression.getBaseExpression();
    if (base.isVariableExpression()) {
        auto const index = base.asVariableExpression().getVariable().getIndex();
        if (auto const it = parameterValues.find(index); it != parameterValues.end()) {
            return addConstant(storm::RationalFunction(it->second));
        }
        return addNode({Node::Type::TransientVariable, {}, transientVariableSlots.at(index)});
    }
    if (base.isIfThenElseExpression()) {
        auto const& ite = base.asIfThenElseExpression();
        storm::expressions::Expression const condition(ite.getCondition());
        STORM_LOG_THROW(!dependsOnParameters(condition), storm::exceptions::InvalidArgumentException,
                        "The condition '" << condition << "' depends on a parameter.");
        Node node{Node::Type::IfThenElse, compiler.compile(condition, ValueKind::Bool)};
        node.first = add(storm::expressions::Expression(ite.getThenExpression()), compiler);
        node.second = add(storm::expressions::Expression(ite.getElseExpression()), compiler);
        return addNode(node);
    }
    if (base.isUnaryNumericalFunctionExpression()) {
        auto const& unary = base.asUnaryNumericalFunctionExpression();
        if (unary.getOperatorType() == storm::expressions::UnaryNumericalFunctionExpression::OperatorType::Minus) {
            uint32_t const operand = add(storm::expressions::Expression(unary.getOperand()), compiler);
            if (nodes[operand].type == Node::Type::Constant) {
                return addConstant(-constants[nodes[operand].first]);
            }
            return addNode({Node::Type::Negate, {}, operand});
        }
    }
    if (base.isBinaryNumericalFunctionExpression()) {
        using OT = storm::expressions::BinaryNumericalFunctionExpression::OperatorType;
        auto const& binary = base.asBinaryNumericalFunctionExpression();
        storm::expressions::Expression const firstOperand(binary.getFirstOperand()), secondOperand(binary.getSecondOperand());
        if (binary.getOperatorType() == OT::Power) {
            STORM_LOG_THROW(!dependsOnParameters(secondOperand), storm::exceptions::InvalidArgumentException,
                            "The exponent in '" << expression << "' depends on a parameter.");
            return addNode({Node::Type::Power, compiler.compile(secondOperand, ValueKind::Int), add(firstOperand, compiler)});
        }
        std::optional<Node::Type> type;
        switch (binary.getOperatorType()) {
            case OT::Plus:
                type = Node::Type::Plus;
                break;
            case OT::Minus:
                type = Node::Type::Minus;
                break;
            case OT::Times:
                type = Node::Type::Times;
                break;
            case OT::Divide:
                type = Node::Type::Divide;
                break;
            default:
                break;
        }
        if (type) {
            uint32_t const first = add(firstOperand, compiler);
            uint32_t const second = add(secondOperand, compiler);
            if (nodes[first].type == Node::Type::Constant && nodes[second].type == Node::Type::Constant) {
                auto const& divisor = constants[nodes[second].first];
                if (*type != Node::Type::Divide || !storm::utility::isZero(divisor)) {
                    return addConstant(apply(*type, constants[nodes[first].first], divisor));
                }
            }
            return addNode({*type, {}, first, second});
        }
    }
    STORM_LOG_THROW(false, storm::exceptions::InvalidArgumentException,
                    "The expression '" << expression << "' is not a rational function over the parameters.");
    return 0;
}

storm::RationalFunction ParametricExpressions::evaluate(uint32_t index, Evaluator& evaluator, ParametricEvaluationContext const& context) const {
    auto const& node = nodes[index];
    switch (node.type) {
        case Node::Type::ParameterFree:
            return storm::utility::convertNumber<storm::RationalFunction>(evaluator.evaluateReal(node.expression, context));
        case Node::Type::Constant:
            return constants[node.first];
        case Node::Type::TransientVariable:
            return context.parametricValues[node.first];
        case Node::Type::Power:
            return applyPower(evaluate(node.first, evaluator, context), evaluator.evaluateInt(node.expression, context));
        case Node::Type::Negate:
            return -evaluate(node.first, evaluator, context);
        case Node::Type::IfThenElse:
            return evaluate(evaluator.evaluateBool(node.expression, context) ? node.first : node.second, evaluator, context);
        default:
            return apply(node.type, evaluate(node.first, evaluator, context), evaluate(node.second, evaluator, context));
    }
}

}  // namespace storm::builder::sparsemodel
