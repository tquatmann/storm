#pragma once

#include <cstdint>
#include <memory>
#include <set>
#include <unordered_map>
#include <vector>

#include "storm/adapters/RationalFunctionAdapter.h"
#include "storm/expressions/Expression.h"
#include "storm/expressions/Variable.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCode.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCompiler.h"

namespace storm::builder::sparsemodel {

/// The values that are needed to evaluate an expression that may depend on parameters.
struct ParametricEvaluationContext
    : storm::storage::sparse::compiledexpressions::EvaluationContext<storm::storage::sparse::compiledexpressions::ExactArithmetic> {
    /// For each transient variable that depends on parameters: its value (indexed by the slot of the variable)
    storm::RationalFunction const* parametricValues{nullptr};
};

/*!
 * Expressions whose values are rational functions over parameters. Subexpressions without parameters are compiled expressions.
 * The evaluation shares polynomials (and their caches), so it must not be used by multiple threads.
 */
class ParametricExpressions {
   public:
    using ExactArithmetic = storm::storage::sparse::compiledexpressions::ExactArithmetic;
    using CompiledExpression = storm::storage::sparse::compiledexpressions::CompiledExpression;
    using Evaluator = storm::storage::sparse::compiledexpressions::CompiledExpressionEvaluator<ExactArithmetic>;
    using ValueKind = storm::storage::sparse::compiledexpressions::ValueKind;
    using Compiler = storm::storage::sparse::compiledexpressions::ExpressionCompiler<ExactArithmetic>;

    /*!
     * @param parameters the variables that are considered to be parameters
     */
    ParametricExpressions(std::set<storm::expressions::Variable> const& parameters);

    /// Declares that the value of the given transient variable may depend on parameters.
    void addParametricTransientVariable(storm::expressions::Variable const& variable, uint64_t slot);
    bool isParametricTransientVariable(uint64_t slot) const {
        return parametricSlots.contains(slot);
    }

    /// Checks whether the value of the expression may depend on parameters.
    bool dependsOnParameters(storm::expressions::Expression const& expression) const;

    /// Adds an expression and returns its index. The given compiler is used for all subexpressions that do not depend on parameters.
    uint32_t add(storm::expressions::Expression const& expression, Compiler& compiler);

    storm::RationalFunction evaluate(uint32_t index, Evaluator& evaluator, ParametricEvaluationContext const& context) const;

   private:
    struct Node {
        enum class Type : uint8_t { ParameterFree, Constant, TransientVariable, Plus, Minus, Times, Divide, Power, Negate, IfThenElse };
        Type type;
        CompiledExpression expression;  // ParameterFree, the exponent of Power, or the condition of IfThenElse
        uint32_t first{0}, second{0};   // indices of the operands, of the constant, or the slot of the transient variable
    };
    uint32_t addNode(Node const& node);
    uint32_t addConstant(storm::RationalFunction&& value);
    static storm::RationalFunction apply(Node::Type type, storm::RationalFunction const& first, storm::RationalFunction const& second);
    static storm::RationalFunction applyPower(storm::RationalFunction const& base, int64_t exponent);

    std::set<storm::expressions::Variable> parametricVariables;             // parameters and transient variables
    std::unordered_map<uint64_t, storm::RationalFunction> parameterValues;  // expression variable index -> rational function
    std::unordered_map<uint64_t, uint32_t> transientVariableSlots;          // expression variable index -> slot
    std::set<uint64_t> parametricSlots;
    std::shared_ptr<storm::RawPolynomialCache> cache;
    std::vector<Node> nodes;
    std::vector<storm::RationalFunction> constants;
};

}  // namespace storm::builder::sparsemodel
