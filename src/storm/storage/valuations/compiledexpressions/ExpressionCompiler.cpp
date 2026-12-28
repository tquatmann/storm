#include "storm/storage/valuations/compiledexpressions/ExpressionCompiler.h"

#include <algorithm>
#include <limits>
#include <sstream>

#include "storm/exceptions/BaseException.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/exceptions/OutOfRangeException.h"
#include "storm/expressions/BinaryBooleanFunctionExpression.h"
#include "storm/expressions/BinaryNumericalFunctionExpression.h"
#include "storm/expressions/BinaryRelationExpression.h"
#include "storm/expressions/BooleanLiteralExpression.h"
#include "storm/expressions/IfThenElseExpression.h"
#include "storm/expressions/IntegerLiteralExpression.h"
#include "storm/expressions/PredicateExpression.h"
#include "storm/expressions/RationalLiteralExpression.h"
#include "storm/expressions/SyntacticalEqualityCheckVisitor.h"
#include "storm/expressions/UnaryBooleanFunctionExpression.h"
#include "storm/expressions/UnaryNumericalFunctionExpression.h"
#include "storm/expressions/VariableExpression.h"
#include "storm/utility/constants.h"

namespace storm::storage::sparse::compiledexpressions {

// ----------------------------------------------------------------------------------------------------------------
// UnpackedVariables
// ----------------------------------------------------------------------------------------------------------------

void UnpackedVariables::add(storm::expressions::Variable const& variable, ValueKind kind) {
    bool const inserted = lookup.emplace(variable.getIndex(), kinds.size()).second;
    STORM_LOG_ASSERT(inserted, "Variable added twice.");
    (void)inserted;
    kinds.push_back(kind);
    variables.push_back(variable);
}

std::optional<uint64_t> UnpackedVariables::getSlot(storm::expressions::Variable const& variable) const {
    if (auto it = lookup.find(variable.getIndex()); it != lookup.end()) {
        return it->second;
    }
    return std::nullopt;
}

// ----------------------------------------------------------------------------------------------------------------
// Compiler
// ----------------------------------------------------------------------------------------------------------------

namespace {
std::string kindToString(ValueKind k) {
    switch (k) {
        case ValueKind::Bool:
            return "bool";
        case ValueKind::Int:
            return "int";
        case ValueKind::Real:
            return "real";
    }
    return "?";
}

bool isNumeric(ValueKind k) {
    return k != ValueKind::Bool;
}
}  // namespace

template<typename Arithmetic>
ExpressionCompiler<Arithmetic>::ExpressionCompiler(ExpressionCode<Arithmetic>& expressionCode, PackedLayout const& layout,
                                                   UnpackedVariables const& unpackedVariables)
    : expressionCode(expressionCode), layout(layout), unpackedVariables(unpackedVariables) {}

template<typename Arithmetic>
uint32_t ExpressionCompiler<Arithmetic>::emit(Instruction const& instr) {
    expressionCode.instructions.push_back(instr);
    return static_cast<uint32_t>(expressionCode.instructions.size() - 1);
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::push(int delta) {
    depth += delta;
    STORM_LOG_ASSERT(depth >= 0, "Negative stack depth.");
    expressionCode.maxStackDepth = std::max<uint32_t>(expressionCode.maxStackDepth, static_cast<uint32_t>(depth));
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::emitPushInt(int64_t value) {
    Instruction instr{Op::PushInt};
    instr.imm.i = value;
    emit(instr);
    push(1);
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::emitPushReal(typename Arithmetic::Real const& value) {
    Instruction instr{Op::PushReal};
    if constexpr (Arithmetic::IsExact) {
        instr.a = static_cast<uint32_t>(expressionCode.realPool.size());
        expressionCode.realPool.push_back(value);
    } else {
        instr.imm.d = value;
    }
    emit(instr);
    push(1);
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::emitPushValue(typename Arithmetic::Value const& value, ValueKind kind) {
    if constexpr (Arithmetic::IsExact) {
        if (kind == ValueKind::Real) {
            emitPushReal(value);
        } else if (kind == ValueKind::Bool || Arithmetic::fitsInt64(value)) {
            emitPushInt(Arithmetic::toInt(value));
        } else {
            emitPushReal(value);  // integers are represented as rational numbers anyway
        }
    } else {
        if (kind == ValueKind::Real) {
            emitPushReal(value.d);
        } else {
            emitPushInt(value.i);
        }
    }
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::coerce(Result& r, ValueKind target) {
    if (r.kind == target) {
        return;
    }
    STORM_LOG_THROW(isNumeric(r.kind) && isNumeric(target), storm::exceptions::WrongFormatException,
                    "Type error in expression: expected " << kindToString(target) << " but got " << kindToString(r.kind) << ".");
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    // Find the start of the code of r (only needed for folding constants): if r is constant, it is a single push instruction.
    emit(Instruction{target == ValueKind::Real ? Op::IntToReal : Op::RealToIntExact});
    r.kind = target;
    if (r.isConstant) {
        r = foldIfConstant(start - 1, r);
    }
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::foldIfConstant(uint32_t start, Result r) {
    if (!r.isConstant || expressionCode.instructions.size() - start <= 1) {
        return r;
    }
    expressionCode.instructions.push_back(Instruction{Op::Ret});
    typename Arithmetic::Value value;
    try {
        CompiledExpressionEvaluator<Arithmetic> evaluator(expressionCode);
        EvaluationContext<Arithmetic> ctx;
        value = evaluator.evaluate(CompiledExpression{start, r.kind, false}, ctx);
    } catch (storm::exceptions::BaseException const&) {
        // Evaluation failed (e.g. division by zero in an unreachable branch). Keep the code; errors will be raised at runtime if it is ever executed.
        expressionCode.instructions.pop_back();
        r.isConstant = false;
        return r;
    }
    expressionCode.instructions.resize(start);
    depth -= 1;
    emitPushValue(value, r.kind);
    return r;
}

namespace {
bool isJump(Op op) {
    return op == Op::Jump || op == Op::JumpIfFalsePop || op == Op::JumpIfFalseKeep || op == Op::JumpIfTrueKeep;
}
bool isVarConstComparison(Op op) {
    return op >= Op::VarEqConst && op <= Op::VarGeConst;
}
Op shiftComparison(Op op, Op base) {
    return static_cast<Op>(static_cast<uint8_t>(base) + (static_cast<uint8_t>(op) - static_cast<uint8_t>(Op::VarEqConst)));
}
/// Instructions that only push a single value (and read nothing from the stack)
bool isLeaf(Op op) {
    return op == Op::LoadVar || op == Op::LoadVarReal || op == Op::LoadVarStraddle || op == Op::LoadVarChecked || op == Op::LoadVarSigned ||
           op == Op::LoadVarDouble || op == Op::LoadUnpacked || op == Op::PushInt || op == Op::PushReal;
}

/*!
 * Peephole optimizer for the code of a single expression (default arithmetic only). Instructions are appended one by one and fused with
 * the end of the already optimized code where possible. Fusing never moves the entry point of a jump target: an instruction that is
 * a jump target is never merged into its predecessor (instructions *at* a jump target may be replaced by an equivalent sequence).
 */
class Peephole {
   public:
    static constexpr uint32_t NoTarget = std::numeric_limits<uint32_t>::max();
    // Fusing only shrinks distances, except for duplicated Ret instructions (at most one per instruction in between): new <= 2 * old.
    static constexpr uint32_t MaxFusedDistance = 30000;

    void append(Instruction instr, bool pinned, uint32_t target, uint32_t distance) {
        if (!pinned && !out.empty() && tryFuse(instr, target, distance)) {
            return;
        }
        push(instr, pinned, target);
    }

    std::vector<Instruction> out;
    std::vector<bool> pinned;      // true if the instruction is a jump target
    std::vector<uint32_t> target;  // old index of the jump target (or NoTarget)

   private:
    void push(Instruction const& instr, bool pin, uint32_t t) {
        out.push_back(instr);
        pinned.push_back(pin);
        target.push_back(t);
    }
    Instruction pop(bool& pin) {
        Instruction result = out.back();
        pin = pinned.back();
        out.pop_back();
        pinned.pop_back();
        target.pop_back();
        return result;
    }

    bool tryFuse(Instruction const& instr, uint32_t t, uint32_t distance) {
        Instruction& last = out.back();
        switch (instr.op) {
            case Op::IntToReal:
                if (last.op == Op::PushInt) {
                    last.op = Op::PushReal;
                    last.imm.d = static_cast<double>(last.imm.i);
                    return true;
                }
                if (last.op == Op::LoadVar) {
                    last.op = Op::LoadVarReal;
                    return true;
                }
                return false;
            case Op::IntToRealSecond:
                if (isLeaf(last.op) && target.back() == NoTarget) {
                    // [L, IntToRealSecond] -> [IntToReal, L]. The pin stays with the position.
                    bool pin;
                    Instruction leaf = pop(pin);
                    append(Instruction{Op::IntToReal}, pin, NoTarget, 0);
                    append(leaf, false, NoTarget, 0);
                    return true;
                }
                return false;
            case Op::SquareR:
                if (last.op == Op::PushReal || last.op == Op::PushInt) {
                    last = Instruction{Op::Square};  // the (constant) exponent is no longer pushed
                    return true;
                }
                return false;
            case Op::AddI:
            case Op::SubI:
            case Op::MulI:
            case Op::AddR:
            case Op::SubR:
            case Op::MulR:
            case Op::DivR:
                return fuseBinaryWithConstant(instr.op);
            case Op::JumpIfFalseKeep:
            case Op::JumpIfFalsePop:
                if (isVarConstComparison(last.op) && distance <= MaxFusedDistance) {
                    last.op = shiftComparison(last.op, instr.op == Op::JumpIfFalseKeep ? Op::VarEqConstJF : Op::VarEqConstJFPop);
                    target.back() = t;
                    return true;
                }
                return false;
            case Op::Ret:
                if (last.op == Op::LoadVar || last.op == Op::LoadUnpacked || isVarConstComparison(last.op)) {
                    last.op = last.op == Op::LoadVar ? Op::LoadVarRet
                                                     : (last.op == Op::LoadUnpacked ? Op::LoadUnpackedRet : shiftComparison(last.op, Op::VarEqConstRet));
                    return true;
                }
                return false;
            default:
                return false;
        }
    }

    bool fuseBinaryWithConstant(Op op) {
        bool const isInt = op == Op::AddI || op == Op::SubI || op == Op::MulI;
        Op const constantOp = isInt ? Op::PushInt : Op::PushReal;
        Instruction& last = out.back();
        if (last.op == constantOp) {
            // [x, c, op] -> [x, opImm c]
            Op fused;
            switch (op) {
                case Op::AddI:
                    fused = Op::AddIImm;
                    break;
                case Op::SubI:
                    fused = Op::SubIImm;
                    break;
                case Op::MulI:
                    fused = Op::MulIImm;
                    break;
                case Op::AddR:
                    fused = Op::AddRImm;
                    break;
                case Op::SubR:
                    fused = Op::SubRImm;
                    break;
                case Op::MulR:
                    fused = Op::MulRImm;
                    break;
                default:
                    fused = Op::DivRImm;
                    break;
            }
            last.op = fused;
            return true;
        }
        uint64_t const n = out.size();
        if (n >= 2 && out[n - 2].op == constantOp && isLeaf(last.op) && last.op != Op::PushInt && last.op != Op::PushReal && !pinned[n - 1] &&
            target[n - 1] == NoTarget) {
            // [c, L, op] -> [L, op' c] where op' takes the constant as its left operand
            Op fused;
            switch (op) {
                case Op::AddI:
                    fused = Op::AddIImm;
                    break;
                case Op::SubI:
                    fused = Op::RSubIImm;
                    break;
                case Op::MulI:
                    fused = Op::MulIImm;
                    break;
                case Op::AddR:
                    fused = Op::AddRImm;
                    break;
                case Op::SubR:
                    fused = Op::RSubRImm;
                    break;
                case Op::MulR:
                    fused = Op::MulRImm;
                    break;
                default:
                    fused = Op::RDivRImm;
                    break;
            }
            Instruction constant = out[n - 2];
            out[n - 2] = last;
            last = constant;
            last.op = fused;
            return true;
        }
        return false;
    }
};
}  // namespace

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::optimize(uint32_t start) {
    auto& code = expressionCode.instructions;
    uint32_t const end = static_cast<uint32_t>(code.size());

    // Jump threading
    for (uint32_t i = start; i < end; ++i) {
        Instruction& instr = code[i];
        if (instr.op == Op::JumpIfFalseKeep || instr.op == Op::JumpIfTrueKeep || instr.op == Op::Jump) {
            // The value on the stack is the same at the target, so the target's jump is taken as well.
            while (code[instr.a].op == instr.op) {
                instr.a = code[instr.a].a;
            }
        }
        if (instr.op == Op::JumpIfFalseKeep && code[instr.a].op == Op::JumpIfFalsePop) {
            // If false: the value is popped at the target and we continue at its target. If true: both pop.
            instr.op = Op::JumpIfFalsePop;
            instr.a = code[instr.a].a;
        }
        if (instr.op == Op::Jump && code[instr.a].op == Op::Ret) {
            instr = Instruction{Op::Ret};
        }
    }

    std::vector<bool> isTarget(end - start, false);
    for (uint32_t i = start; i < end; ++i) {
        if (isJump(code[i].op)) {
            isTarget[code[i].a - start] = true;
        }
    }

    Peephole peephole;
    std::vector<uint32_t> newIndex(end - start);
    for (uint32_t i = start; i < end; ++i) {
        Instruction const instr = code[i];
        bool const jump = isJump(instr.op);
        newIndex[i - start] = static_cast<uint32_t>(peephole.out.size());
        if (instr.op == Op::Ret && isTarget[i - start] && !peephole.out.empty()) {
            // Fuse a copy of the Ret into the predecessor and keep the original as the jump target.
            peephole.append(instr, false, Peephole::NoTarget, 0);
            if (peephole.out.back().op == Op::Ret) {
                peephole.out.pop_back();
                peephole.pinned.pop_back();
                peephole.target.pop_back();
            }
            newIndex[i - start] = static_cast<uint32_t>(peephole.out.size());
            peephole.out.push_back(instr);
            peephole.pinned.push_back(true);
            peephole.target.push_back(Peephole::NoTarget);
            continue;
        }
        peephole.append(instr, isTarget[i - start], jump ? instr.a : Peephole::NoTarget, jump ? instr.a - i : 0);
    }

    // Resolve jump targets
    auto& out = peephole.out;
    for (uint32_t k = 0; k < out.size(); ++k) {
        if (peephole.target[k] == Peephole::NoTarget) {
            continue;
        }
        uint32_t const t = newIndex[peephole.target[k] - start];
        if (isJump(out[k].op)) {
            out[k].a = start + t;
        } else {
            STORM_LOG_ASSERT(t > k && t - k <= std::numeric_limits<uint16_t>::max(), "Invalid jump distance.");
            out[k].offset = static_cast<uint16_t>(t - k);
        }
    }
    code.resize(start);
    code.insert(code.end(), out.begin(), out.end());
}

template<typename Arithmetic>
CompiledExpression ExpressionCompiler<Arithmetic>::compile(storm::expressions::Expression const& expression, std::optional<ValueKind> requestedKind) {
    STORM_LOG_THROW(expression.isInitialized(), storm::exceptions::InvalidArgumentException, "Can not compile uninitialized expression.");
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    depth = 0;
    Result r;
    try {
        r = gen(expression.getBaseExpression(), requestedKind == ValueKind::Real);
        if (requestedKind) {
            coerce(r, *requestedKind);
        }
    } catch (storm::exceptions::BaseException const& e) {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException, "Unable to compile expression '" << expression << "': " << e.what());
    }
    emit(Instruction{Op::Ret});
    STORM_LOG_ASSERT(depth == 1, "Unexpected stack depth after compilation.");
    if constexpr (!Arithmetic::IsExact) {
        if (!r.isConstant) {
            optimize(start);
        }
    }
    bool const isSingleInstruction = !Arithmetic::IsExact && !r.isConstant && returnsResult(expressionCode.instructions[start].op);
    return CompiledExpression{start, r.kind, r.isConstant, isSingleInstruction};
}

template<typename Arithmetic>
CompiledExpression ExpressionCompiler<Arithmetic>::constant(typename Arithmetic::Real const& value) {
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    depth = 0;
    emitPushReal(value);
    emit(Instruction{Op::Ret});
    return CompiledExpression{start, ValueKind::Real, true};
}

template<typename Arithmetic>
CompiledExpression ExpressionCompiler<Arithmetic>::constantBool(bool value) {
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    depth = 0;
    emitPushInt(value ? 1 : 0);
    emit(Instruction{Op::Ret});
    return CompiledExpression{start, ValueKind::Bool, true};
}

template<typename Arithmetic>
typename Arithmetic::Value ExpressionCompiler<Arithmetic>::constantValue(CompiledExpression const& expr) const {
    STORM_LOG_ASSERT(expr.isConstant, "Expression is not constant.");
    CompiledExpressionEvaluator<Arithmetic> evaluator(expressionCode);
    EvaluationContext<Arithmetic> ctx;
    return evaluator.evaluate(expr, ctx);
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::genLoad(PackedVariable const& variable) {
    if (variable.presenceBit) {
        Instruction check{Op::RequirePresent};
        check.a = *variable.presenceBit / 64;
        check.shift = static_cast<uint8_t>(*variable.presenceBit % 64);
        check.imm.i = static_cast<int64_t>(expressionCode.optionalVariableNames.size());
        expressionCode.optionalVariableNames.push_back(variable.name());
        emit(check);
    }
    using enum PackedVariable::Encoding;
    if (variable.isWide()) {
        STORM_LOG_THROW(Arithmetic::IsExact, storm::exceptions::NotSupportedException,
                        "The value of variable '" << variable.name() << "' (" << variable.bitWidth << " bits"
                                                  << (variable.encoding == Rational ? ", rational" : "")
                                                  << ") can only be processed with exact arithmetic (pedantic mode).");
        Instruction instr{Op::LoadVarWide};
        instr.a = variable.bitOffset;
        instr.mask = variable.bitWidth;
        instr.shift = static_cast<uint8_t>(variable.encoding);
        instr.imm.i = variable.offset;
        emit(instr);
        push(1);
        return {variable.encoding == Rational ? ValueKind::Real : ValueKind::Int, false};
    }
    Instruction instr{variable.straddles ? Op::LoadVarStraddle : Op::LoadVar};
    instr.a = variable.word;
    instr.shift = static_cast<uint8_t>(variable.shift);
    instr.mask = variable.mask;
    instr.imm.i = variable.offset;
    if (variable.encoding == SignedInt || variable.encoding == Double || variable.mayExceedInt64) {
        instr.op = variable.encoding == SignedInt ? Op::LoadVarSigned : (variable.encoding == Double ? Op::LoadVarDouble : Op::LoadVarChecked);
        instr.offset = static_cast<uint16_t>(variable.bitWidth);
    }
    emit(instr);
    push(1);
    if (variable.encoding == Bool && variable.bitWidth > 1) {
        // Normalize to 0 or 1
        emitPushInt(0);
        emit(Instruction{Op::NeI});
        push(-1);
    }
    return {variable.encoding == Bool ? ValueKind::Bool : (variable.encoding == Double ? ValueKind::Real : ValueKind::Int), false};
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::gen(storm::expressions::BaseExpression const& e, bool realContext) {
    using namespace storm::expressions;
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());

    if (e.isBooleanLiteralExpression()) {
        emitPushInt(e.asBooleanLiteralExpression().getValue() ? 1 : 0);
        return {ValueKind::Bool, true};
    }
    if (e.isIntegerLiteralExpression()) {
        emitPushInt(e.asIntegerLiteralExpression().getValue());
        return {ValueKind::Int, true};
    }
    if (e.isRationalLiteralExpression()) {
        if constexpr (Arithmetic::IsExact) {
            emitPushReal(e.asRationalLiteralExpression().getValue());
        } else {
            emitPushReal(toNearestDouble(e.asRationalLiteralExpression().getValue()));
        }
        return {ValueKind::Real, true};
    }
    if (e.isVariableExpression()) {
        auto const& variable = e.asVariableExpression().getVariable();
        if (auto index = layout.getVariableIndex(variable)) {
            return genLoad(layout.getVariable(*index));
        }
        if (auto slot = unpackedVariables.getSlot(variable)) {
            Instruction instr{Op::LoadUnpacked};
            instr.a = static_cast<uint32_t>(*slot);
            emit(instr);
            push(1);
            return {unpackedVariables.getKind(*slot), false};
        }
        auto const& unsupported = layout.getUnsupportedVariables();
        STORM_LOG_THROW(std::find(unsupported.begin(), unsupported.end(), variable) == unsupported.end(), storm::exceptions::NotSupportedException,
                        "The value of variable '" << variable.getName() << "' is a string or an interval, which is not supported in expressions.");
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                        "The expression refers to '" << variable.getName() << "' for which no value is available (undefined constant?).");
    }
    if (e.isUnaryBooleanFunctionExpression()) {
        Result r = gen(*e.asUnaryBooleanFunctionExpression().getOperand());
        STORM_LOG_THROW(r.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Negation of non-boolean expression.");
        emit(Instruction{Op::Not});
        return foldIfConstant(start, r);
    }
    if (e.isBinaryBooleanFunctionExpression()) {
        auto const& be = e.asBinaryBooleanFunctionExpression();
        using OT = BinaryBooleanFunctionExpression::OperatorType;
        auto const op = be.getOperatorType();
        if (op == OT::And || op == OT::Or || op == OT::Implies) {
            Result left = gen(*be.getFirstOperand());
            STORM_LOG_THROW(left.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Boolean connective with non-boolean operand.");
            if (op == OT::Implies) {
                emit(Instruction{Op::Not});
                left = foldIfConstant(start, left);
            }
            bool const isAnd = (op == OT::And);
            if (left.isConstant) {
                // Short-circuit at compile time
                bool const value = expressionCode.instructions.back().imm.i != 0;
                if (value != isAnd) {
                    // (false && x) = false and (true || x) = true
                    return {ValueKind::Bool, true};
                }
                // (true && x) = x and (false || x) = x
                expressionCode.instructions.resize(start);
                depth -= 1;
                Result right = gen(*be.getSecondOperand());
                STORM_LOG_THROW(right.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Boolean connective with non-boolean operand.");
                return right;
            }
            uint32_t const jumpIndex = emit(Instruction{isAnd ? Op::JumpIfFalseKeep : Op::JumpIfTrueKeep});
            push(-1);
            uint32_t const rightStart = static_cast<uint32_t>(expressionCode.instructions.size());
            Result right = gen(*be.getSecondOperand());
            STORM_LOG_THROW(right.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Boolean connective with non-boolean operand.");
            if (right.isConstant) {
                bool const value = expressionCode.instructions.back().imm.i != 0;
                if (value == isAnd) {
                    // (x && true) = x and (x || false) = x
                    expressionCode.instructions.resize(rightStart - 1);  // also removes the jump
                    depth -= 1;
                    push(1);
                    return left;
                }
            }
            expressionCode.instructions[jumpIndex].a = static_cast<uint32_t>(expressionCode.instructions.size());
            return {ValueKind::Bool, false};
        }
        Result left = gen(*be.getFirstOperand());
        Result right = gen(*be.getSecondOperand());
        STORM_LOG_THROW(left.kind == ValueKind::Bool && right.kind == ValueKind::Bool, storm::exceptions::WrongFormatException,
                        "Boolean connective with non-boolean operand.");
        if (op == OT::Xor) {
            emit(Instruction{Op::Xor});
        } else {
            STORM_LOG_ASSERT(op == OT::Iff, "Unexpected operator.");
            emit(Instruction{Op::EqI});
        }
        push(-1);
        return foldIfConstant(start, {ValueKind::Bool, left.isConstant && right.isConstant});
    }
    if (e.isBinaryNumericalFunctionExpression()) {
        return genBinaryNumerical(e, realContext);
    }
    if (e.isUnaryNumericalFunctionExpression()) {
        auto const& ue = e.asUnaryNumericalFunctionExpression();
        using OT = UnaryNumericalFunctionExpression::OperatorType;
        bool const isTrigonometric = ue.getOperatorType() == OT::Sin || ue.getOperatorType() == OT::Cos;
        Result r = gen(*ue.getOperand(), isTrigonometric || (realContext && ue.getOperatorType() == OT::Minus));
        STORM_LOG_THROW(isNumeric(r.kind), storm::exceptions::WrongFormatException, "Numerical function with non-numerical operand.");
        switch (ue.getOperatorType()) {
            case OT::Minus:
                emit(Instruction{r.kind == ValueKind::Int ? Op::NegI : Op::NegR});
                break;
            case OT::Floor:
            case OT::Ceil:
                if (r.kind == ValueKind::Real) {
                    emit(Instruction{ue.getOperatorType() == OT::Floor ? Op::Floor : Op::Ceil});
                    r.kind = ValueKind::Int;
                }
                break;
            case OT::Sin:
            case OT::Cos:
                coerce(r, ValueKind::Real);
                emit(Instruction{ue.getOperatorType() == OT::Sin ? Op::Sin : Op::Cos});
                break;
        }
        return foldIfConstant(start, r);
    }
    if (e.isBinaryRelationExpression()) {
        return genRelation(e);
    }
    if (e.isIfThenElseExpression()) {
        return genIte(e, realContext);
    }
    if (e.isPredicateExpression()) {
        auto const& pe = e.asPredicateExpression();
        bool allConst = true;
        for (uint64_t i = 0; i < pe.getArity(); ++i) {
            Result r = gen(*pe.getOperand(i));
            STORM_LOG_THROW(r.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Predicate with non-boolean operand.");
            allConst &= r.isConstant;
        }
        STORM_LOG_THROW(pe.getArity() > 0, storm::exceptions::WrongFormatException, "Predicate without operands.");
        Instruction instr{Op::AtLeastOne};
        using PT = PredicateExpression::PredicateType;
        instr.op = pe.getPredicateType() == PT::AtLeastOneOf ? Op::AtLeastOne : (pe.getPredicateType() == PT::AtMostOneOf ? Op::AtMostOne : Op::ExactlyOne);
        instr.a = static_cast<uint32_t>(pe.getArity());
        emit(instr);
        push(-static_cast<int>(pe.getArity()) + 1);
        return foldIfConstant(start, {ValueKind::Bool, allConst});
    }
    STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "Unsupported expression: " << e << ".");
}

template<typename Arithmetic>
bool ExpressionCompiler<Arithmetic>::isNonNegativeInteger(storm::expressions::BaseExpression const& e) const {
    using namespace storm::expressions;
    if (e.isIntegerLiteralExpression()) {
        return e.asIntegerLiteralExpression().getValue() >= 0;
    }
    if (e.isVariableExpression()) {
        auto const index = layout.getVariableIndex(e.asVariableExpression().getVariable());
        return index && layout.getVariable(*index).encoding == PackedVariable::Encoding::UnsignedInt && layout.getVariable(*index).lower >= 0;
    }
    if (e.isIfThenElseExpression()) {
        auto const& ite = e.asIfThenElseExpression();
        return isNonNegativeInteger(*ite.getThenExpression()) && isNonNegativeInteger(*ite.getElseExpression());
    }
    if (e.isBinaryNumericalFunctionExpression()) {
        auto const& be = e.asBinaryNumericalFunctionExpression();
        using OT = BinaryNumericalFunctionExpression::OperatorType;
        bool const first = isNonNegativeInteger(*be.getFirstOperand());
        bool const second = isNonNegativeInteger(*be.getSecondOperand());
        switch (be.getOperatorType()) {
            case OT::Plus:
            case OT::Times:
            case OT::Min:
            case OT::Power:
                return first && second;
            case OT::Max:
                return first || second;
            default:
                return false;
        }
    }
    return false;
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::genBinaryNumerical(storm::expressions::BaseExpression const& e,
                                                                                                   bool realContext) {
    using namespace storm::expressions;
    using OT = BinaryNumericalFunctionExpression::OperatorType;
    auto const& be = e.asBinaryNumericalFunctionExpression();
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    auto const op = be.getOperatorType();
    bool const yieldsReal = op == OT::Divide || op == OT::Logarithm;
    bool const operandsInRealContext = yieldsReal || (realContext && op != OT::Modulo);
    Result left = gen(*be.getFirstOperand(), operandsInRealContext);
    Result right = gen(*be.getSecondOperand(), operandsInRealContext && op != OT::Power);
    STORM_LOG_THROW(isNumeric(left.kind) && isNumeric(right.kind), storm::exceptions::WrongFormatException,
                    "Numerical function with non-numerical operand in " << e << ".");
    bool const isConst = left.isConstant && right.isConstant;

    // Determine the kind in which the operation is carried out.
    bool forceReal = yieldsReal;
    if (op == OT::Power) {
        Instruction const& last = expressionCode.instructions.back();
        bool const nonNegativeExponent = right.isConstant ? (last.op == Op::PushInt && last.imm.i >= 0) : isNonNegativeInteger(*be.getSecondOperand());
        forceReal = realContext || !nonNegativeExponent;
    }
    bool const useInt = !forceReal && left.kind == ValueKind::Int && right.kind == ValueKind::Int;
    if (!useInt) {
        if (right.kind == ValueKind::Int) {
            emit(Instruction{Op::IntToReal});
            right.kind = ValueKind::Real;
        }
        if (left.kind == ValueKind::Int) {
            emit(Instruction{Op::IntToRealSecond});
            left.kind = ValueKind::Real;
        }
    }
    Op instrOp;
    ValueKind resultKind = useInt ? ValueKind::Int : ValueKind::Real;
    switch (op) {
        case OT::Plus:
            instrOp = useInt ? Op::AddI : Op::AddR;
            break;
        case OT::Minus:
            instrOp = useInt ? Op::SubI : Op::SubR;
            break;
        case OT::Times:
            instrOp = useInt ? Op::MulI : Op::MulR;
            break;
        case OT::Min:
            instrOp = useInt ? Op::MinI : Op::MinR;
            break;
        case OT::Max:
            instrOp = useInt ? Op::MaxI : Op::MaxR;
            break;
        case OT::Modulo:
            // This is only used as part of the pattern created by storm::expressions::operator%, for which it does not matter if the Euclidean remainder
            // is taken here.
            instrOp = useInt ? Op::EModI : Op::EModR;
            break;
        case OT::Divide:
            instrOp = Op::DivR;
            break;
        case OT::Power: {
            instrOp = useInt ? Op::PowI : Op::PowR;
            auto const& exponent = *be.getSecondOperand();
            if (!useInt && right.isConstant && !exponent.containsVariables()) {
                try {
                    if (exponent.evaluateAsDouble() == 2.0) {
                        instrOp = Op::SquareR;
                    }
                } catch (storm::exceptions::BaseException const&) {
                    // keep the general power
                }
            }
            break;
        }
        case OT::Logarithm:
            instrOp = Op::LogR;
            break;
        default:
            STORM_LOG_THROW(false, storm::exceptions::NotSupportedException, "Unsupported operator in " << e << ".");
    }
    emit(Instruction{instrOp});
    push(-1);
    return foldIfConstant(start, {resultKind, isConst});
}

template<typename Arithmetic>
std::optional<typename ExpressionCompiler<Arithmetic>::Result> ExpressionCompiler<Arithmetic>::tryGenVarConstComparison(
    storm::expressions::BaseExpression const& e) {
    using namespace storm::expressions;
    auto const& re = e.asBinaryRelationExpression();
    auto first = re.getFirstOperand();
    auto second = re.getSecondOperand();
    RelationType rel = re.getRelationType();
    auto mirror = [](RelationType r) {
        switch (r) {
            case RelationType::Less:
                return RelationType::Greater;
            case RelationType::LessOrEqual:
                return RelationType::GreaterOrEqual;
            case RelationType::Greater:
                return RelationType::Less;
            case RelationType::GreaterOrEqual:
                return RelationType::LessOrEqual;
            default:
                return r;
        }
    };
    if (!first->isVariableExpression() && second->isVariableExpression()) {
        std::swap(first, second);
        rel = mirror(rel);
    }
    if (!first->isVariableExpression() || !second->isIntegerLiteralExpression()) {
        return std::nullopt;
    }
    auto index = layout.getVariableIndex(first->asVariableExpression().getVariable());
    if (!index) {
        return std::nullopt;
    }
    auto const& pv = layout.getVariable(*index);
    if (pv.encoding != PackedVariable::Encoding::UnsignedInt || pv.presenceBit || pv.straddles || pv.bitWidth >= 63) {
        return std::nullopt;
    }
    int64_t const constant = second->asIntegerLiteralExpression().getValue();
    int64_t shifted;
    if (__builtin_sub_overflow(constant, pv.offset, &shifted)) {
        return std::nullopt;
    }
    Instruction instr{Op::VarEqConst};
    switch (rel) {
        case RelationType::Equal:
            instr.op = Op::VarEqConst;
            break;
        case RelationType::NotEqual:
            instr.op = Op::VarNeConst;
            break;
        case RelationType::Less:
            instr.op = Op::VarLtConst;
            break;
        case RelationType::LessOrEqual:
            instr.op = Op::VarLeConst;
            break;
        case RelationType::Greater:
            instr.op = Op::VarGtConst;
            break;
        case RelationType::GreaterOrEqual:
            instr.op = Op::VarGeConst;
            break;
    }
    instr.a = pv.word;
    instr.shift = static_cast<uint8_t>(pv.shift);
    instr.mask = pv.mask;
    instr.imm.i = shifted;
    emit(instr);
    push(1);
    return Result{ValueKind::Bool, false};
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::genRelation(storm::expressions::BaseExpression const& e) {
    using namespace storm::expressions;
    if (auto fused = tryGenVarConstComparison(e)) {
        return *fused;
    }
    auto const& re = e.asBinaryRelationExpression();
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    Result left = gen(*re.getFirstOperand());
    Result right = gen(*re.getSecondOperand());
    bool const isConst = left.isConstant && right.isConstant;
    auto const rel = re.getRelationType();
    bool useInt;
    if (left.kind == ValueKind::Bool || right.kind == ValueKind::Bool) {
        STORM_LOG_THROW(left.kind == right.kind && (rel == RelationType::Equal || rel == RelationType::NotEqual), storm::exceptions::WrongFormatException,
                        "Invalid comparison involving boolean operands: " << e << ".");
        useInt = true;
    } else {
        useInt = left.kind == ValueKind::Int && right.kind == ValueKind::Int;
        if (!useInt) {
            if (right.kind == ValueKind::Int) {
                emit(Instruction{Op::IntToReal});
            }
            if (left.kind == ValueKind::Int) {
                emit(Instruction{Op::IntToRealSecond});
            }
        }
    }
    Op op{Op::Nop};
    switch (rel) {
        case RelationType::Equal:
            op = useInt ? Op::EqI : Op::EqR;
            break;
        case RelationType::NotEqual:
            op = useInt ? Op::NeI : Op::NeR;
            break;
        case RelationType::Less:
            op = useInt ? Op::LtI : Op::LtR;
            break;
        case RelationType::LessOrEqual:
            op = useInt ? Op::LeI : Op::LeR;
            break;
        case RelationType::Greater:
            op = useInt ? Op::GtI : Op::GtR;
            break;
        case RelationType::GreaterOrEqual:
            op = useInt ? Op::GeI : Op::GeR;
            break;
    }
    emit(Instruction{op});
    push(-1);
    return foldIfConstant(start, {ValueKind::Bool, isConst});
}

template<typename Arithmetic>
std::optional<typename ExpressionCompiler<Arithmetic>::Result> ExpressionCompiler<Arithmetic>::tryGenEuclideanModulo(
    storm::expressions::BaseExpression const& e) {
    // Recognizes ite(R >= 0, R, R + |B|) for R = A mod B as created by storm::expressions::operator% and replaces it by the Euclidean remainder.
    using namespace storm::expressions;
    auto const& ite = e.asIfThenElseExpression();
    auto cond = ite.getCondition();
    auto thenExpr = ite.getThenExpression();
    auto elseExpr = ite.getElseExpression();
    if (!cond->isBinaryRelationExpression() || !thenExpr->isBinaryNumericalFunctionExpression() || !elseExpr->isBinaryNumericalFunctionExpression()) {
        return std::nullopt;
    }
    auto const& c = cond->asBinaryRelationExpression();
    auto const& t = thenExpr->asBinaryNumericalFunctionExpression();
    auto const& el = elseExpr->asBinaryNumericalFunctionExpression();
    using OT = BinaryNumericalFunctionExpression::OperatorType;
    if (c.getRelationType() != RelationType::GreaterOrEqual || t.getOperatorType() != OT::Modulo || el.getOperatorType() != OT::Plus) {
        return std::nullopt;
    }
    if (!c.getSecondOperand()->isIntegerLiteralExpression() || c.getSecondOperand()->asIntegerLiteralExpression().getValue() != 0) {
        return std::nullopt;
    }
    SyntacticalEqualityCheckVisitor eq;
    Expression const A(t.getFirstOperand()), B(t.getSecondOperand()), R(thenExpr), summand(el.getSecondOperand());
    if (!eq.isSyntacticallyEqual(Expression(c.getFirstOperand()), R) || !eq.isSyntacticallyEqual(Expression(el.getFirstOperand()), R)) {
        return std::nullopt;
    }
    auto literalValue = [](Expression const& expression) -> std::optional<storm::RationalNumber> {
        return expression.isLiteral() && expression.hasNumericalType() ? std::make_optional(expression.evaluateAsRational()) : std::nullopt;
    };
    if (auto const value = literalValue(B)) {
        auto const summandValue = literalValue(summand);
        if (!summandValue || *summandValue != storm::utility::abs(*value)) {
            return std::nullopt;
        }
    } else if (!eq.isSyntacticallyEqual(summand, storm::expressions::abs(B))) {
        return std::nullopt;
    }
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    Result left = gen(A.getBaseExpression());
    Result right = gen(B.getBaseExpression());
    bool const useInt = left.kind == ValueKind::Int && right.kind == ValueKind::Int;
    if (!useInt) {
        if (right.kind == ValueKind::Int) {
            emit(Instruction{Op::IntToReal});
        }
        if (left.kind == ValueKind::Int) {
            emit(Instruction{Op::IntToRealSecond});
        }
    }
    emit(Instruction{useInt ? Op::EModI : Op::EModR});
    push(-1);
    return foldIfConstant(start, {useInt ? ValueKind::Int : ValueKind::Real, left.isConstant && right.isConstant});
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::genIte(storm::expressions::BaseExpression const& e, bool realContext) {
    if (auto emod = tryGenEuclideanModulo(e)) {
        return *emod;
    }
    auto const& ite = e.asIfThenElseExpression();
    uint32_t const start = static_cast<uint32_t>(expressionCode.instructions.size());
    Result cond = gen(*ite.getCondition());
    STORM_LOG_THROW(cond.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Non-boolean condition in " << e << ".");
    if (cond.isConstant) {
        bool const value = expressionCode.instructions.back().imm.i != 0;
        expressionCode.instructions.resize(start);
        depth -= 1;
        // Note: if the branches have different kinds, the result kind should be the more general one. We approximate this by converting int to real only
        // if the other branch is real (which requires generating it), so we just generate the chosen branch here.
        return gen(value ? *ite.getThenExpression() : *ite.getElseExpression(), realContext);
    }
    uint32_t const jumpToElse = emit(Instruction{Op::JumpIfFalsePop});
    push(-1);
    int64_t const depthBefore = depth;
    Result thenResult = gen(*ite.getThenExpression(), realContext);
    uint32_t const thenNop = emit(Instruction{Op::Nop});
    uint32_t const jumpToEnd = emit(Instruction{Op::Jump});
    depth = depthBefore;
    expressionCode.instructions[jumpToElse].a = static_cast<uint32_t>(expressionCode.instructions.size());
    Result elseResult = gen(*ite.getElseExpression(), realContext);
    ValueKind kind = thenResult.kind;
    if (thenResult.kind != elseResult.kind) {
        STORM_LOG_THROW(isNumeric(thenResult.kind) && isNumeric(elseResult.kind), storm::exceptions::WrongFormatException,
                        "Branches of " << e << " have incompatible types.");
        kind = ValueKind::Real;
        if (thenResult.kind == ValueKind::Int) {
            expressionCode.instructions[thenNop].op = Op::IntToReal;
        } else {
            emit(Instruction{Op::IntToReal});
        }
    }
    expressionCode.instructions[jumpToEnd].a = static_cast<uint32_t>(expressionCode.instructions.size());
    return {kind, false};
}

template class ExpressionCompiler<DefaultArithmetic>;
template class ExpressionCompiler<ExactArithmetic>;

}  // namespace storm::storage::sparse::compiledexpressions
