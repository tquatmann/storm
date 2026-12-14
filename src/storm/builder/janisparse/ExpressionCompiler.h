#pragma once

#include <optional>
#include <unordered_map>
#include <vector>

#include "storm/builder/janisparse/ExpressionProgram.h"
#include "storm/builder/janisparse/StateLayout.h"
#include "storm/expressions/Expression.h"

namespace storm::expressions {
class BaseExpression;
}

namespace storm::builder::janisparse {

/*!
 * Maps expression variables that are not part of the packed state (i.e. transient variables) to slots.
 */
class TransientSlots {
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
 * Compiles Storm expressions into code for the expression VM. Performs JANI-compliant typing, constant folding and some peephole optimizations.
 *
 * JANI-specific semantics that are handled here (and that differ from Storm's default expression evaluation):
 * - "/" is always a real division (also for integer operands).
 * - "%" computes the Euclidean remainder. Storm encodes x % y as ite(x >= 0, x mod y, (x mod y) + y) (PRISM semantics); this pattern is
 *   recognized and replaced by a Euclidean remainder.
 * - Integer arithmetic is exact or fails (overflow detection in default mode).
 * - Reals that are used where integers are required (e.g. assigned to integer variables) must be integral.
 */
template<typename Arithmetic>
class ExpressionCompiler {
   public:
    ExpressionCompiler(Program<Arithmetic>& program, StateLayout const& layout, TransientSlots const& transientSlots);

    /*!
     * Compiles the given expression. If a result kind is requested, the result is converted to that kind (Int->Real, Real->Int with integrality check).
     */
    ExprRef compile(storm::expressions::Expression const& expression, std::optional<ValueKind> requestedKind = std::nullopt);

    /*!
     * Creates a constant expression
     */
    ExprRef constant(typename Arithmetic::Real const& value);
    ExprRef constantBool(bool value);

    /*!
     * Evaluates a constant expression (as compiled by this compiler). Requires expr.isConstant.
     */
    typename Arithmetic::Value constantValue(ExprRef const& expr) const;

   private:
    struct Result {
        ValueKind kind;
        bool isConstant;
    };

    Result gen(storm::expressions::BaseExpression const& expression);
    Result genBinaryNumerical(storm::expressions::BaseExpression const& expression);
    Result genRelation(storm::expressions::BaseExpression const& expression);
    Result genIte(storm::expressions::BaseExpression const& expression);
    std::optional<Result> tryGenEuclideanModulo(storm::expressions::BaseExpression const& expression);
    std::optional<Result> tryGenVarConstComparison(storm::expressions::BaseExpression const& expression);
    void coerce(Result& r, ValueKind target);
    Result foldIfConstant(uint32_t start, Result r);
    void optimize(uint32_t start);

    uint32_t emit(Instr const& instr);
    void push(int delta);
    void emitPushInt(int64_t value);
    void emitPushReal(typename Arithmetic::Real const& value);
    void emitPushValue(typename Arithmetic::Value const& value, ValueKind kind);

    Program<Arithmetic>& program;
    StateLayout const& layout;
    TransientSlots const& transientSlots;
    int64_t depth{0};
};

}  // namespace storm::builder::janisparse
