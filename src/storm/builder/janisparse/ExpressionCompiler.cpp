#include "storm/builder/janisparse/ExpressionCompiler.h"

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

namespace storm::builder::janisparse {

void throwEvaluationError(std::string const& message) {
    STORM_LOG_THROW(false, storm::exceptions::WrongFormatException, "Error while evaluating an expression of the JANI model: " << message);
}

namespace detail {
void throwOverflow(char const* op, int64_t a, int64_t b) {
    std::stringstream ss;
    ss << "Integer overflow while computing " << a << " " << op << " " << b
       << ". JANI integers are unbounded; consider the pedantic (exact) mode, which uses arbitrary precision arithmetic.";
    throwEvaluationError(ss.str());
}
}  // namespace detail

int64_t ExactArithmetic::toInt(Value const& v) {
    if (!storm::utility::isInteger(v)) {
        std::stringstream ss;
        ss << "The value " << v << " is used where an integer is required but it is not integral.";
        throwEvaluationError(ss.str());
    }
    static storm::RationalNumber const minInt64(rationalFromInt(std::numeric_limits<int64_t>::min()));
    static storm::RationalNumber const maxInt64(rationalFromInt(std::numeric_limits<int64_t>::max()));
    if (v < minInt64 || v > maxInt64) {
        std::stringstream ss;
        ss << "The integer value " << v << " can not be stored in a state variable (exceeds 64 bits).";
        throwEvaluationError(ss.str());
    }
    return storm::utility::convertNumber<int64_t>(v);
}

// ----------------------------------------------------------------------------------------------------------------
// Exact VM
// ----------------------------------------------------------------------------------------------------------------

namespace {
using Q = storm::RationalNumber;

Q exactEuclideanModulo(Q const& a, Q const& b) {
    if (carl::isZero(b)) {
        throwEvaluationError("Modulo by zero.");
    }
    Q const absB = b < Q(0) ? Q(-b) : b;
    return a - absB * storm::utility::floor<Q>(a / absB);
}

Q exactTruncatedModulo(Q const& a, Q const& b) {
    if (carl::isZero(b)) {
        throwEvaluationError("Modulo by zero.");
    }
    Q const quotient = a / b;
    Q const truncated = quotient < Q(0) ? storm::utility::ceil<Q>(quotient) : storm::utility::floor<Q>(quotient);
    return a - b * truncated;
}

Q exactPow(Q const& base, Q const& exponent) {
    if (!storm::utility::isInteger(exponent)) {
        std::stringstream ss;
        ss << "Can not compute " << base << "^" << exponent << " exactly (non-integral exponent).";
        throwEvaluationError(ss.str());
    }
    int64_t const e = ExactArithmetic::toInt(exponent);
    if (e < 0) {
        if (carl::isZero(base)) {
            throwEvaluationError("Division by zero in power with negative exponent.");
        }
        return storm::utility::one<Q>() / storm::utility::pow<Q>(base, -e);
    }
    return storm::utility::pow<Q>(base, e);
}
}  // namespace

template<>
void Evaluator<ExactArithmetic>::run(uint32_t start, EvaluationContext<ExactArithmetic> const& ctx) {
    Instr const* const code = program->code.data();
    Instr const* pc = code + start;
    Value* sp = stack.data() - 1;
    uint64_t const* const state = ctx.state;
    auto boolValue = [](bool b) { return b ? storm::utility::one<Q>() : storm::utility::zero<Q>(); };
    while (true) {
        switch (pc->op) {
            case Op::PushInt:
                *(++sp) = rationalFromInt(pc->imm.i);
                break;
            case Op::PushReal:
                *(++sp) = program->realPool[pc->a];
                break;
            case Op::LoadVar:
                *(++sp) = rationalFromInt(static_cast<int64_t>(((state[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i)));
                break;
            case Op::LoadVarStraddle: {
                uint64_t raw = (state[pc->a] >> pc->shift) | (state[pc->a + 1] << (64 - pc->shift));
                *(++sp) = rationalFromInt(static_cast<int64_t>((raw & pc->mask) + static_cast<uint64_t>(pc->imm.i)));
                break;
            }
            case Op::LoadTransient:
                *(++sp) = ctx.transients[pc->a];
                break;
            case Op::IntToReal:
            case Op::IntToRealSecond:
            case Op::Nop:
                break;
            case Op::RealToIntExact:
                if (!storm::utility::isInteger(*sp)) {
                    std::stringstream ss;
                    ss << "The value " << *sp << " is used where an integer is required but it is not integral.";
                    throwEvaluationError(ss.str());
                }
                break;
            case Op::Pop:
                --sp;
                break;
            case Op::Jump:
                pc = code + pc->a;
                continue;
            case Op::JumpIfFalsePop:
                if (carl::isZero(*(sp--))) {
                    pc = code + pc->a;
                    continue;
                }
                break;
            case Op::JumpIfFalseKeep:
                if (carl::isZero(*sp)) {
                    pc = code + pc->a;
                    continue;
                }
                --sp;
                break;
            case Op::JumpIfTrueKeep:
                if (!carl::isZero(*sp)) {
                    pc = code + pc->a;
                    continue;
                }
                --sp;
                break;
            case Op::Not:
                *sp = boolValue(carl::isZero(*sp));
                break;
            case Op::Xor:
                --sp;
                *sp = boolValue(carl::isZero(*sp) != carl::isZero(sp[1]));
                break;
            case Op::NegI:
            case Op::NegR:
                *sp = -*sp;
                break;
            case Op::AddI:
            case Op::AddR:
                --sp;
                *sp += sp[1];
                break;
            case Op::SubI:
            case Op::SubR:
                --sp;
                *sp -= sp[1];
                break;
            case Op::MulI:
            case Op::MulR:
                --sp;
                *sp *= sp[1];
                break;
            case Op::MinI:
            case Op::MinR:
                --sp;
                if (sp[1] < *sp) {
                    *sp = sp[1];
                }
                break;
            case Op::MaxI:
            case Op::MaxR:
                --sp;
                if (sp[1] > *sp) {
                    *sp = sp[1];
                }
                break;
            case Op::ModI:
            case Op::ModR:
                --sp;
                *sp = exactTruncatedModulo(*sp, sp[1]);
                break;
            case Op::EModI:
            case Op::EModR:
                --sp;
                *sp = exactEuclideanModulo(*sp, sp[1]);
                break;
            case Op::DivR:
                --sp;
                if (carl::isZero(sp[1])) {
                    throwEvaluationError("Division by zero.");
                }
                *sp /= sp[1];
                break;
            case Op::PowR:
                --sp;
                *sp = exactPow(*sp, sp[1]);
                break;
            case Op::SquareR:
                --sp;
                *sp = *sp * *sp;
                break;
            case Op::LogR:
            case Op::Sin:
            case Op::Cos:
                throwEvaluationError("Logarithms and trigonometric functions can not be evaluated exactly (pedantic mode).");
            case Op::Floor:
                *sp = storm::utility::floor<Q>(*sp);
                break;
            case Op::Ceil:
                *sp = storm::utility::ceil<Q>(*sp);
                break;
            case Op::EqI:
            case Op::EqR:
                --sp;
                *sp = boolValue(*sp == sp[1]);
                break;
            case Op::NeI:
            case Op::NeR:
                --sp;
                *sp = boolValue(*sp != sp[1]);
                break;
            case Op::LtI:
            case Op::LtR:
                --sp;
                *sp = boolValue(*sp < sp[1]);
                break;
            case Op::LeI:
            case Op::LeR:
                --sp;
                *sp = boolValue(*sp <= sp[1]);
                break;
            case Op::GtI:
            case Op::GtR:
                --sp;
                *sp = boolValue(*sp > sp[1]);
                break;
            case Op::GeI:
            case Op::GeR:
                --sp;
                *sp = boolValue(*sp >= sp[1]);
                break;
            case Op::AtLeastOne:
            case Op::AtMostOne:
            case Op::ExactlyOne: {
                uint64_t count = 0;
                for (uint32_t k = 0; k < pc->a; ++k) {
                    count += !carl::isZero(sp[-static_cast<int64_t>(k)]);
                }
                sp -= pc->a - 1;
                *sp = boolValue((pc->op == Op::AtLeastOne) ? (count >= 1) : ((pc->op == Op::AtMostOne) ? (count <= 1) : (count == 1)));
                break;
            }
            case Op::VarEqConst:
            case Op::VarNeConst:
            case Op::VarLtConst:
            case Op::VarLeConst:
            case Op::VarGtConst:
            case Op::VarGeConst: {
                int64_t const raw = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask);
                bool r;
                switch (pc->op) {
                    case Op::VarEqConst:
                        r = raw == pc->imm.i;
                        break;
                    case Op::VarNeConst:
                        r = raw != pc->imm.i;
                        break;
                    case Op::VarLtConst:
                        r = raw < pc->imm.i;
                        break;
                    case Op::VarLeConst:
                        r = raw <= pc->imm.i;
                        break;
                    case Op::VarGtConst:
                        r = raw > pc->imm.i;
                        break;
                    default:
                        r = raw >= pc->imm.i;
                        break;
                }
                *(++sp) = boolValue(r);
                break;
            }
            case Op::Ret:
                STORM_LOG_ASSERT(sp == stack.data(), "Unexpected stack state after evaluation.");
                return;
            case Op::LoadVarReal:
            case Op::Square:
            case Op::AddIImm:
            case Op::SubIImm:
            case Op::MulIImm:
            case Op::RSubIImm:
            case Op::AddRImm:
            case Op::SubRImm:
            case Op::MulRImm:
            case Op::DivRImm:
            case Op::RSubRImm:
            case Op::RDivRImm:
            case Op::VarEqConstJF:
            case Op::VarNeConstJF:
            case Op::VarLtConstJF:
            case Op::VarLeConstJF:
            case Op::VarGtConstJF:
            case Op::VarGeConstJF:
            case Op::VarEqConstJFPop:
            case Op::VarNeConstJFPop:
            case Op::VarLtConstJFPop:
            case Op::VarLeConstJFPop:
            case Op::VarGtConstJFPop:
            case Op::VarGeConstJFPop:
            case Op::LoadVarRet:
            case Op::LoadTransientRet:
            case Op::VarEqConstRet:
            case Op::VarNeConstRet:
            case Op::VarLtConstRet:
            case Op::VarLeConstRet:
            case Op::VarGtConstRet:
            case Op::VarGeConstRet:
            case Op::NumOps:
                STORM_LOG_ASSERT(false, "Invalid opcode (fused instructions are not used in pedantic mode).");
                return;
        }
        ++pc;
    }
}

// ----------------------------------------------------------------------------------------------------------------
// TransientSlots
// ----------------------------------------------------------------------------------------------------------------

void TransientSlots::add(storm::expressions::Variable const& variable, ValueKind kind) {
    bool const inserted = lookup.emplace(variable.getIndex(), kinds.size()).second;
    STORM_LOG_ASSERT(inserted, "Transient variable added twice.");
    (void)inserted;
    kinds.push_back(kind);
    variables.push_back(variable);
}

std::optional<uint64_t> TransientSlots::getSlot(storm::expressions::Variable const& variable) const {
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
ExpressionCompiler<Arithmetic>::ExpressionCompiler(Program<Arithmetic>& program, StateLayout const& layout, TransientSlots const& transientSlots)
    : program(program), layout(layout), transientSlots(transientSlots) {}

template<typename Arithmetic>
uint32_t ExpressionCompiler<Arithmetic>::emit(Instr const& instr) {
    program.code.push_back(instr);
    return static_cast<uint32_t>(program.code.size() - 1);
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::push(int delta) {
    depth += delta;
    STORM_LOG_ASSERT(depth >= 0, "Negative stack depth.");
    program.maxStackDepth = std::max<uint32_t>(program.maxStackDepth, static_cast<uint32_t>(depth));
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::emitPushInt(int64_t value) {
    Instr instr{Op::PushInt};
    instr.imm.i = value;
    emit(instr);
    push(1);
}

template<typename Arithmetic>
void ExpressionCompiler<Arithmetic>::emitPushReal(typename Arithmetic::Real const& value) {
    Instr instr{Op::PushReal};
    if constexpr (Arithmetic::IsExact) {
        instr.a = static_cast<uint32_t>(program.realPool.size());
        program.realPool.push_back(value);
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
        } else {
            emitPushInt(Arithmetic::toInt(value));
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
                    "Type error in JANI expression: expected " << kindToString(target) << " but got " << kindToString(r.kind) << ".");
    uint32_t const start = static_cast<uint32_t>(program.code.size());
    // Find the start of the code of r (only needed for folding constants): if r is constant, it is a single push instruction.
    emit(Instr{target == ValueKind::Real ? Op::IntToReal : Op::RealToIntExact});
    r.kind = target;
    if (r.isConstant) {
        r = foldIfConstant(start - 1, r);
    }
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::foldIfConstant(uint32_t start, Result r) {
    if (!r.isConstant || program.code.size() - start <= 1) {
        return r;
    }
    program.code.push_back(Instr{Op::Ret});
    try {
        Evaluator<Arithmetic> evaluator(program);
        EvaluationContext<Arithmetic> ctx;
        typename Arithmetic::Value value = evaluator.evaluate(ExprRef{start, r.kind, false}, ctx);
        program.code.resize(start);
        depth -= 1;
        emitPushValue(value, r.kind);
        return r;
    } catch (storm::exceptions::BaseException const&) {
        // Evaluation failed (e.g. division by zero in an unreachable branch). Keep the code; errors will be raised at runtime if it is ever executed.
        program.code.pop_back();
        r.isConstant = false;
        return r;
    }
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
    return op == Op::LoadVar || op == Op::LoadVarReal || op == Op::LoadVarStraddle || op == Op::LoadTransient || op == Op::PushInt || op == Op::PushReal;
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

    void append(Instr instr, bool pinned, uint32_t target, uint32_t distance) {
        if (!pinned && !out.empty() && tryFuse(instr, target, distance)) {
            return;
        }
        push(instr, pinned, target);
    }

    std::vector<Instr> out;
    std::vector<bool> pinned;      // true if the instruction is a jump target
    std::vector<uint32_t> target;  // old index of the jump target (or NoTarget)

   private:
    void push(Instr const& instr, bool pin, uint32_t t) {
        out.push_back(instr);
        pinned.push_back(pin);
        target.push_back(t);
    }
    Instr pop(bool& pin) {
        Instr result = out.back();
        pin = pinned.back();
        out.pop_back();
        pinned.pop_back();
        target.pop_back();
        return result;
    }

    bool tryFuse(Instr const& instr, uint32_t t, uint32_t distance) {
        Instr& last = out.back();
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
                    Instr leaf = pop(pin);
                    append(Instr{Op::IntToReal}, pin, NoTarget, 0);
                    append(leaf, false, NoTarget, 0);
                    return true;
                }
                return false;
            case Op::SquareR:
                if (last.op == Op::PushReal || last.op == Op::PushInt) {
                    last = Instr{Op::Square};  // the (constant) exponent is no longer pushed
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
                if (last.op == Op::LoadVar || last.op == Op::LoadTransient || isVarConstComparison(last.op)) {
                    last.op = last.op == Op::LoadVar ? Op::LoadVarRet
                                                     : (last.op == Op::LoadTransient ? Op::LoadTransientRet : shiftComparison(last.op, Op::VarEqConstRet));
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
        Instr& last = out.back();
        if (last.op == constantOp) {
            // [x, c, op] -> [x, opImm c]
            if (op == Op::DivR && last.imm.d == 0.0) {
                return false;  // keep the runtime error
            }
            Op fused;
            switch (op) {
                case Op::AddI: fused = Op::AddIImm; break;
                case Op::SubI: fused = Op::SubIImm; break;
                case Op::MulI: fused = Op::MulIImm; break;
                case Op::AddR: fused = Op::AddRImm; break;
                case Op::SubR: fused = Op::SubRImm; break;
                case Op::MulR: fused = Op::MulRImm; break;
                default: fused = Op::DivRImm; break;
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
                case Op::AddI: fused = Op::AddIImm; break;
                case Op::SubI: fused = Op::RSubIImm; break;
                case Op::MulI: fused = Op::MulIImm; break;
                case Op::AddR: fused = Op::AddRImm; break;
                case Op::SubR: fused = Op::RSubRImm; break;
                case Op::MulR: fused = Op::MulRImm; break;
                default: fused = Op::RDivRImm; break;
            }
            Instr constant = out[n - 2];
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
    auto& code = program.code;
    uint32_t const end = static_cast<uint32_t>(code.size());

    // Jump threading
    for (uint32_t i = start; i < end; ++i) {
        Instr& instr = code[i];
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
            instr = Instr{Op::Ret};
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
        Instr const instr = code[i];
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
ExprRef ExpressionCompiler<Arithmetic>::compile(storm::expressions::Expression const& expression, std::optional<ValueKind> requestedKind) {
    STORM_LOG_THROW(expression.isInitialized(), storm::exceptions::InvalidArgumentException, "Can not compile uninitialized expression.");
    uint32_t const start = static_cast<uint32_t>(program.code.size());
    depth = 0;
    Result r;
    try {
        r = gen(expression.getBaseExpression());
        if (requestedKind) {
            coerce(r, *requestedKind);
        }
    } catch (storm::exceptions::BaseException const& e) {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException, "Unable to compile expression '" << expression << "': " << e.what());
    }
    emit(Instr{Op::Ret});
    STORM_LOG_ASSERT(depth == 1, "Unexpected stack depth after compilation.");
    if constexpr (!Arithmetic::IsExact) {
        if (!r.isConstant) {
            optimize(start);
        }
    }
    return ExprRef{start, r.kind, r.isConstant};
}

template<typename Arithmetic>
ExprRef ExpressionCompiler<Arithmetic>::constant(typename Arithmetic::Real const& value) {
    uint32_t const start = static_cast<uint32_t>(program.code.size());
    depth = 0;
    emitPushReal(value);
    emit(Instr{Op::Ret});
    return ExprRef{start, ValueKind::Real, true};
}

template<typename Arithmetic>
ExprRef ExpressionCompiler<Arithmetic>::constantBool(bool value) {
    uint32_t const start = static_cast<uint32_t>(program.code.size());
    depth = 0;
    emitPushInt(value ? 1 : 0);
    emit(Instr{Op::Ret});
    return ExprRef{start, ValueKind::Bool, true};
}

template<typename Arithmetic>
typename Arithmetic::Value ExpressionCompiler<Arithmetic>::constantValue(ExprRef const& expr) const {
    STORM_LOG_ASSERT(expr.isConstant, "Expression is not constant.");
    Evaluator<Arithmetic> evaluator(program);
    EvaluationContext<Arithmetic> ctx;
    return evaluator.evaluate(expr, ctx);
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::gen(storm::expressions::BaseExpression const& e) {
    using namespace storm::expressions;
    uint32_t const start = static_cast<uint32_t>(program.code.size());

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
            emitPushReal(e.asRationalLiteralExpression().getValueAsDouble());
        }
        return {ValueKind::Real, true};
    }
    if (e.isVariableExpression()) {
        auto const& variable = e.asVariableExpression().getVariable();
        if (auto index = layout.getVariableIndex(variable)) {
            auto const& pv = layout.getVariable(*index);
            Instr instr{pv.straddles ? Op::LoadVarStraddle : Op::LoadVar};
            instr.a = pv.word;
            instr.shift = static_cast<uint8_t>(pv.shift);
            instr.mask = pv.mask;
            instr.imm.i = pv.lower;
            emit(instr);
            push(1);
            return {pv.kind == PackedVariable::Kind::Bool ? ValueKind::Bool : ValueKind::Int, false};
        }
        if (auto slot = transientSlots.getSlot(variable)) {
            Instr instr{Op::LoadTransient};
            instr.a = static_cast<uint32_t>(*slot);
            emit(instr);
            push(1);
            return {transientSlots.getKind(*slot), false};
        }
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                        "The expression refers to '" << variable.getName() << "' which is neither a state variable nor a transient variable (undefined constant?).");
    }
    if (e.isUnaryBooleanFunctionExpression()) {
        Result r = gen(*e.asUnaryBooleanFunctionExpression().getOperand());
        STORM_LOG_THROW(r.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Negation of non-boolean expression.");
        emit(Instr{Op::Not});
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
                emit(Instr{Op::Not});
                left = foldIfConstant(start, left);
            }
            bool const isAnd = (op == OT::And);
            if (left.isConstant) {
                // Short-circuit at compile time
                bool const value = program.code.back().imm.i != 0;
                if (value != isAnd) {
                    // (false && x) = false and (true || x) = true
                    return {ValueKind::Bool, true};
                }
                // (true && x) = x and (false || x) = x
                program.code.resize(start);
                depth -= 1;
                Result right = gen(*be.getSecondOperand());
                STORM_LOG_THROW(right.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Boolean connective with non-boolean operand.");
                return right;
            }
            uint32_t const jumpIndex = emit(Instr{isAnd ? Op::JumpIfFalseKeep : Op::JumpIfTrueKeep});
            push(-1);
            uint32_t const rightStart = static_cast<uint32_t>(program.code.size());
            Result right = gen(*be.getSecondOperand());
            STORM_LOG_THROW(right.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Boolean connective with non-boolean operand.");
            if (right.isConstant) {
                bool const value = program.code.back().imm.i != 0;
                if (value == isAnd) {
                    // (x && true) = x and (x || false) = x
                    program.code.resize(rightStart - 1);  // also removes the jump
                    depth -= 1;
                    push(1);
                    return left;
                }
            }
            program.code[jumpIndex].a = static_cast<uint32_t>(program.code.size());
            return {ValueKind::Bool, false};
        }
        Result left = gen(*be.getFirstOperand());
        Result right = gen(*be.getSecondOperand());
        STORM_LOG_THROW(left.kind == ValueKind::Bool && right.kind == ValueKind::Bool, storm::exceptions::WrongFormatException,
                        "Boolean connective with non-boolean operand.");
        if (op == OT::Xor) {
            emit(Instr{Op::Xor});
        } else {
            STORM_LOG_ASSERT(op == OT::Iff, "Unexpected operator.");
            emit(Instr{Op::EqI});
        }
        push(-1);
        return foldIfConstant(start, {ValueKind::Bool, left.isConstant && right.isConstant});
    }
    if (e.isBinaryNumericalFunctionExpression()) {
        return genBinaryNumerical(e);
    }
    if (e.isUnaryNumericalFunctionExpression()) {
        auto const& ue = e.asUnaryNumericalFunctionExpression();
        using OT = UnaryNumericalFunctionExpression::OperatorType;
        Result r = gen(*ue.getOperand());
        STORM_LOG_THROW(isNumeric(r.kind), storm::exceptions::WrongFormatException, "Numerical function with non-numerical operand.");
        switch (ue.getOperatorType()) {
            case OT::Minus:
                emit(Instr{r.kind == ValueKind::Int ? Op::NegI : Op::NegR});
                break;
            case OT::Floor:
            case OT::Ceil:
                if (r.kind == ValueKind::Real) {
                    emit(Instr{ue.getOperatorType() == OT::Floor ? Op::Floor : Op::Ceil});
                    r.kind = ValueKind::Int;
                }
                break;
            case OT::Sin:
            case OT::Cos:
                coerce(r, ValueKind::Real);
                emit(Instr{ue.getOperatorType() == OT::Sin ? Op::Sin : Op::Cos});
                break;
        }
        return foldIfConstant(start, r);
    }
    if (e.isBinaryRelationExpression()) {
        return genRelation(e);
    }
    if (e.isIfThenElseExpression()) {
        return genIte(e);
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
        Instr instr{Op::AtLeastOne};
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
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::genBinaryNumerical(storm::expressions::BaseExpression const& e) {
    using namespace storm::expressions;
    using OT = BinaryNumericalFunctionExpression::OperatorType;
    auto const& be = e.asBinaryNumericalFunctionExpression();
    uint32_t const start = static_cast<uint32_t>(program.code.size());
    Result left = gen(*be.getFirstOperand());
    uint32_t const rightStart = static_cast<uint32_t>(program.code.size());
    Result right = gen(*be.getSecondOperand());
    STORM_LOG_THROW(isNumeric(left.kind) && isNumeric(right.kind), storm::exceptions::WrongFormatException,
                    "Numerical function with non-numerical operand in " << e << ".");
    bool const isConst = left.isConstant && right.isConstant;
    auto const op = be.getOperatorType();

    // Determine the kind in which the operation is carried out.
    bool forceReal = (op == OT::Divide || op == OT::Power || op == OT::Logarithm);
    bool const useInt = !forceReal && left.kind == ValueKind::Int && right.kind == ValueKind::Int;
    if (!useInt) {
        if (right.kind == ValueKind::Int) {
            emit(Instr{Op::IntToReal});
            right.kind = ValueKind::Real;
        }
        if (left.kind == ValueKind::Int) {
            emit(Instr{Op::IntToRealSecond});
            left.kind = ValueKind::Real;
        }
    }
    (void)rightStart;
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
            instrOp = useInt ? Op::ModI : Op::ModR;
            break;
        case OT::Divide:
            instrOp = Op::DivR;
            break;
        case OT::Power: {
            instrOp = Op::PowR;
            auto const& exponent = *be.getSecondOperand();
            if (right.isConstant && !exponent.containsVariables()) {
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
    emit(Instr{instrOp});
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
    if (pv.straddles || pv.bitWidth >= 63 || pv.kind == PackedVariable::Kind::Bool) {
        return std::nullopt;
    }
    int64_t const constant = second->asIntegerLiteralExpression().getValue();
    int64_t shifted;
    if (__builtin_sub_overflow(constant, pv.lower, &shifted)) {
        return std::nullopt;
    }
    Instr instr{Op::VarEqConst};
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
    uint32_t const start = static_cast<uint32_t>(program.code.size());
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
                emit(Instr{Op::IntToReal});
            }
            if (left.kind == ValueKind::Int) {
                emit(Instr{Op::IntToRealSecond});
            }
        }
    }
    Op op;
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
    emit(Instr{op});
    push(-1);
    return foldIfConstant(start, {ValueKind::Bool, isConst});
}

template<typename Arithmetic>
std::optional<typename ExpressionCompiler<Arithmetic>::Result> ExpressionCompiler<Arithmetic>::tryGenEuclideanModulo(
    storm::expressions::BaseExpression const& e) {
    // Recognizes ite(A >= 0, A mod B, (A mod B) + B) as created by storm::expressions::operator% and replaces it by the Euclidean remainder.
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
    Expression A(t.getFirstOperand()), B(t.getSecondOperand());
    if (!eq.isSyntacticallyEqual(Expression(c.getFirstOperand()), A) || !eq.isSyntacticallyEqual(Expression(el.getFirstOperand()), Expression(thenExpr)) ||
        !eq.isSyntacticallyEqual(Expression(el.getSecondOperand()), B)) {
        return std::nullopt;
    }
    uint32_t const start = static_cast<uint32_t>(program.code.size());
    Result left = gen(A.getBaseExpression());
    Result right = gen(B.getBaseExpression());
    bool const useInt = left.kind == ValueKind::Int && right.kind == ValueKind::Int;
    if (!useInt) {
        if (right.kind == ValueKind::Int) {
            emit(Instr{Op::IntToReal});
        }
        if (left.kind == ValueKind::Int) {
            emit(Instr{Op::IntToRealSecond});
        }
    }
    emit(Instr{useInt ? Op::EModI : Op::EModR});
    push(-1);
    return foldIfConstant(start, {useInt ? ValueKind::Int : ValueKind::Real, left.isConstant && right.isConstant});
}

template<typename Arithmetic>
typename ExpressionCompiler<Arithmetic>::Result ExpressionCompiler<Arithmetic>::genIte(storm::expressions::BaseExpression const& e) {
    if (auto emod = tryGenEuclideanModulo(e)) {
        return *emod;
    }
    auto const& ite = e.asIfThenElseExpression();
    uint32_t const start = static_cast<uint32_t>(program.code.size());
    Result cond = gen(*ite.getCondition());
    STORM_LOG_THROW(cond.kind == ValueKind::Bool, storm::exceptions::WrongFormatException, "Non-boolean condition in " << e << ".");
    if (cond.isConstant) {
        bool const value = program.code.back().imm.i != 0;
        program.code.resize(start);
        depth -= 1;
        // Note: if the branches have different kinds, the result kind should be the more general one. We approximate this by converting int to real only
        // if the other branch is real (which requires generating it), so we just generate the chosen branch here.
        return gen(value ? *ite.getThenExpression() : *ite.getElseExpression());
    }
    uint32_t const jumpToElse = emit(Instr{Op::JumpIfFalsePop});
    push(-1);
    int64_t const depthBefore = depth;
    Result thenResult = gen(*ite.getThenExpression());
    uint32_t const thenNop = emit(Instr{Op::Nop});
    uint32_t const jumpToEnd = emit(Instr{Op::Jump});
    depth = depthBefore;
    program.code[jumpToElse].a = static_cast<uint32_t>(program.code.size());
    Result elseResult = gen(*ite.getElseExpression());
    ValueKind kind = thenResult.kind;
    if (thenResult.kind != elseResult.kind) {
        STORM_LOG_THROW(isNumeric(thenResult.kind) && isNumeric(elseResult.kind), storm::exceptions::WrongFormatException,
                        "Branches of " << e << " have incompatible types.");
        kind = ValueKind::Real;
        if (thenResult.kind == ValueKind::Int) {
            program.code[thenNop].op = Op::IntToReal;
        } else {
            emit(Instr{Op::IntToReal});
        }
    }
    program.code[jumpToEnd].a = static_cast<uint32_t>(program.code.size());
    return {kind, false};
}

template class ExpressionCompiler<DefaultArithmetic>;
template class ExpressionCompiler<ExactArithmetic>;

}  // namespace storm::builder::janisparse
