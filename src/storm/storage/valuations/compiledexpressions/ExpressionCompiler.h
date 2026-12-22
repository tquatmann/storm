#pragma once

#include <optional>
#include <unordered_map>
#include <vector>

#include "storm/expressions/Expression.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCode.h"
#include "storm/storage/valuations/compiledexpressions/PackedLayout.h"

namespace storm::expressions {
class BaseExpression;
}

namespace storm::storage::sparse::compiledexpressions {

/*!
 * Maps expression variables that are not part of the packed valuation to slots. The user provides the values of these variables whenever an
 * expression is evaluated (see EvaluationContext::unpackedValues). Examples are transient variables of JANI models or variables with rational values.
 */
class UnpackedVariables {
   public:
    void add(storm::expressions::Variable const& variable, ValueKind kind);
    std::optional<uint64_t> getSlot(storm::expressions::Variable const& variable) const;
    ValueKind getKind(uint64_t slot) const {
        return kinds[slot];
    }
    uint64_t size() const {
        return kinds.size();
    }
    storm::expressions::Variable const& getVariable(uint64_t slot) const {
        return variables[slot];
    }

   private:
    std::unordered_map<uint64_t, uint64_t> lookup;  // expression variable index -> slot
    std::vector<ValueKind> kinds;
    std::vector<storm::expressions::Variable> variables;
};

/*!
 * Compiles Storm expressions into short lists of instructions that directly work on packed valuations.
 * Performs type checking, constant folding, and some peephole optimizations.
 *
 * The semantics follows the JANI and PRISM languages. In particular (and in contrast to storm::expressions::ExpressionEvaluator):
 * - "/" is always a real division (also for integer operands).
 * - "%" computes the Euclidean remainder. Storm encodes x % y as ite(x >= 0, x mod y, (x mod y) + y) (PRISM semantics); this pattern is
 *   recognized and replaced by a Euclidean remainder.
 * - Integer arithmetic is exact or fails (overflow detection in default mode). This includes powers of integers if the exponent is known to be
 *   non-negative and if the result is not converted to a real anyway. Other powers are computed on reals.
 * - Reading an optional variable that has no value is an error.
 * - Reals that are used where integers are required (e.g. assigned to integer variables) must be integral.
 */
template<typename Arithmetic>
class ExpressionCompiler {
   public:
    ExpressionCompiler(ExpressionCode<Arithmetic>& expressionCode, PackedLayout const& layout, UnpackedVariables const& unpackedVariables);

    /*!
     * Compiles the given expression. If a result kind is requested, the result is converted to that kind (Int->Real, Real->Int with integrality check).
     */
    CompiledExpression compile(storm::expressions::Expression const& expression, std::optional<ValueKind> requestedKind = std::nullopt);

    /*!
     * Creates a constant expression
     */
    CompiledExpression constant(typename Arithmetic::Real const& value);
    CompiledExpression constantBool(bool value);

    /*!
     * Evaluates a constant expression (as compiled by this compiler). Requires expr.isConstant.
     */
    typename Arithmetic::Value constantValue(CompiledExpression const& expr) const;

   private:
    struct Result {
        ValueKind kind;
        bool isConstant;
    };

    /// Generates code for the given expression.
    /// @param realContext If true, the result will be converted to a real anyway. Integer powers may then be computed with floating point numbers.
    Result gen(storm::expressions::BaseExpression const& expression, bool realContext = false);
    Result genLoad(PackedVariable const& variable);
    Result genBinaryNumerical(storm::expressions::BaseExpression const& expression, bool realContext);
    Result genRelation(storm::expressions::BaseExpression const& expression);
    Result genIte(storm::expressions::BaseExpression const& expression, bool realContext);
    std::optional<Result> tryGenEuclideanModulo(storm::expressions::BaseExpression const& expression);
    std::optional<Result> tryGenVarConstComparison(storm::expressions::BaseExpression const& expression);
    /// Conservative check whether the value of an integer expression is always non-negative.
    bool isNonNegativeInteger(storm::expressions::BaseExpression const& expression) const;
    void coerce(Result& r, ValueKind target);
    Result foldIfConstant(uint32_t start, Result r);
    void optimize(uint32_t start);

    uint32_t emit(Instruction const& instr);
    void push(int delta);
    void emitPushInt(int64_t value);
    void emitPushReal(typename Arithmetic::Real const& value);
    void emitPushValue(typename Arithmetic::Value const& value, ValueKind kind);

    ExpressionCode<Arithmetic>& expressionCode;
    PackedLayout const& layout;
    UnpackedVariables const& unpackedVariables;
    int64_t depth{0};
};

}  // namespace storm::storage::sparse::compiledexpressions
