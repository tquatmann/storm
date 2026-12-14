#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/utility/constants.h"
#include "storm/utility/macros.h"

namespace storm::builder::janisparse {

/*!
 * Value kinds of JANI expressions. Note that we follow the JANI typing rules (e.g. "/" always yields a real),
 * which differ from Storm's internal expression types in some corner cases.
 */
enum class ValueKind : uint8_t { Bool, Int, Real };

/*!
 * Operations of the expression virtual machine. The VM is a simple stack machine on 8-byte slots (default mode)
 * or on rational numbers (pedantic mode).
 */
enum class Op : uint8_t {
    PushInt,          // push imm.i
    PushReal,         // push imm.d (default) or realPool[a] (pedantic)
    LoadVar,          // push lower + ((state[a] >> shift) & mask)
    LoadVarStraddle,  // same, but the variable spans state[a] and state[a+1]
    LoadTransient,    // push transient slot a
    IntToReal,
    IntToRealSecond,  // converts the element below the top
    RealToIntExact,  // converts a real to int and fails if the value is not integral
    Pop,
    Nop,
    Jump,              // pc = a
    JumpIfFalsePop,    // if (!top) pc = a; pop
    JumpIfFalseKeep,   // if (!top) pc = a (keep top); else pop
    JumpIfTrueKeep,    // if (top) pc = a (keep top); else pop
    Not,
    Xor,
    NegI,
    AddI,
    SubI,
    MulI,
    MinI,
    MaxI,
    ModI,   // truncated remainder (C++ semantics; Storm's raw modulo)
    EModI,  // Euclidean remainder (JANI semantics)
    NegR,
    AddR,
    SubR,
    MulR,
    DivR,
    MinR,
    MaxR,
    PowR,
    SquareR,  // pops the (constant) exponent 2 and squares the operand; exactly the same result as pow(x, 2)
    LogR,
    ModR,
    EModR,
    Floor,  // real -> int
    Ceil,   // real -> int
    Sin,
    Cos,
    EqI,
    NeI,
    LtI,
    LeI,
    GtI,
    GeI,
    EqR,
    NeR,
    LtR,
    LeR,
    GtR,
    GeR,
    AtLeastOne,  // pops a values
    AtMostOne,   // pops a values
    ExactlyOne,  // pops a values
    // Superinstructions: compare a (non-straddling) state variable with a constant. imm.i holds (constant - lower).
    VarEqConst,
    VarNeConst,
    VarLtConst,
    VarLeConst,
    VarGtConst,
    VarGeConst,
    // Fused instructions. These are only produced by the peephole optimizer for the default arithmetic.
    LoadVarReal,  // LoadVar; IntToReal
    Square,       // x * x
    AddIImm,      // top + imm.i (overflow-checked)
    SubIImm,      // top - imm.i
    MulIImm,      // top * imm.i
    RSubIImm,     // imm.i - top
    AddRImm,      // top + imm.d
    SubRImm,      // top - imm.d
    MulRImm,      // top * imm.d
    DivRImm,      // top / imm.d (imm.d != 0)
    RSubRImm,     // imm.d - top
    RDivRImm,     // imm.d / top
    // VarXxConst; JumpIfFalseKeep: if the comparison fails, push false and pc += offset. Otherwise, continue without pushing.
    VarEqConstJF,
    VarNeConstJF,
    VarLtConstJF,
    VarLeConstJF,
    VarGtConstJF,
    VarGeConstJF,
    // VarXxConst; JumpIfFalsePop: if the comparison fails, pc += offset. Nothing is pushed.
    VarEqConstJFPop,
    VarNeConstJFPop,
    VarLtConstJFPop,
    VarLeConstJFPop,
    VarGtConstJFPop,
    VarGeConstJFPop,
    // Instruction; Ret
    LoadVarRet,
    LoadTransientRet,
    VarEqConstRet,
    VarNeConstRet,
    VarLtConstRet,
    VarLeConstRet,
    VarGtConstRet,
    VarGeConstRet,
    Ret,
    NumOps  // not an instruction; number of opcodes
};

struct Instr {
    Op op;
    uint8_t shift{0};
    uint16_t offset{0};  // relative forward jump distance of fused compare-and-branch instructions
    uint32_t a{0};
    uint64_t mask{0};
    union {
        int64_t i;
        double d;
    } imm{0};
};
static_assert(sizeof(Instr) == 24, "Unexpected instruction size");

/*!
 * Default arithmetic: 64-bit integers (with overflow detection) and doubles. Booleans are stored as 0/1 integers.
 */
struct DefaultArithmetic {
    union Value {
        int64_t i;
        double d;
    };
    using Real = double;
    static constexpr bool IsExact = false;

    static Value fromInt(int64_t v) {
        Value r;
        r.i = v;
        return r;
    }
    static Value fromReal(double v) {
        Value r;
        r.d = v;
        return r;
    }
    static Value fromBool(bool v) {
        return fromInt(v ? 1 : 0);
    }
    static bool toBool(Value const& v) {
        return v.i != 0;
    }
    static int64_t toInt(Value const& v) {
        return v.i;
    }
    static double toReal(Value const& v) {
        return v.d;
    }
};

/*!
 * Pedantic arithmetic: all numerical values are arbitrary precision rationals (integers are rationals with denominator one).
 */
/// Exact conversion of a 64-bit integer to a rational number (GMP has no constructor for long long).
inline storm::RationalNumber rationalFromInt(int64_t v) {
    if constexpr (sizeof(long) == sizeof(int64_t) && std::is_constructible_v<storm::RationalNumber, long>) {
        return storm::RationalNumber(static_cast<long>(v));
    } else {
        return storm::utility::convertNumber<storm::RationalNumber>(static_cast<int_fast64_t>(v));
    }
}

struct ExactArithmetic {
    using Value = storm::RationalNumber;
    using Real = storm::RationalNumber;
    static constexpr bool IsExact = true;

    static Value fromInt(int64_t v) {
        return rationalFromInt(v);
    }
    static Value fromReal(Real const& v) {
        return v;
    }
    static Value fromBool(bool v) {
        return Value(v ? 1 : 0);
    }
    static bool toBool(Value const& v) {
        return !carl::isZero(v);
    }
    static int64_t toInt(Value const& v);  // throws if not an integer or if not representable
    static Real const& toReal(Value const& v) {
        return v;
    }
};

[[noreturn]] void throwEvaluationError(std::string const& message);

/*!
 * A compiled expression: the start of its code within a Program plus some meta information.
 */
struct ExprRef {
    uint32_t start{0};
    ValueKind kind{ValueKind::Bool};
    bool isConstant{false};  // if true, the code is a single Push instruction followed by Ret
};

/*!
 * Holds the code of many compiled expressions. The program is immutable after compilation and can therefore be shared among threads.
 */
template<typename Arithmetic>
class Program {
   public:
    std::vector<Instr> code;
    std::vector<typename Arithmetic::Real> realPool;  // only used in pedantic mode
    uint32_t maxStackDepth{1};
};

/*!
 * The (thread-local) context in which expressions are evaluated.
 */
template<typename Arithmetic>
struct EvaluationContext {
    uint64_t const* state{nullptr};
    typename Arithmetic::Value const* transients{nullptr};
};

/*!
 * Evaluates compiled expressions. Each thread needs its own evaluator (it owns the stack).
 */
template<typename Arithmetic>
class Evaluator {
   public:
    using Value = typename Arithmetic::Value;
    using Real = typename Arithmetic::Real;

    explicit Evaluator(Program<Arithmetic> const& program) : program(&program), stack(program.maxStackDepth + 2) {}

    Value const& evaluate(ExprRef const& expr, EvaluationContext<Arithmetic> const& ctx) {
        if constexpr (!Arithmetic::IsExact) {
            if (expr.isConstant) {
                // The code is a single PushInt/PushReal: its immediate holds the value (same bit layout as Value)
                stack[0].i = program->code[expr.start].imm.i;
                return stack[0];
            }
            if (evaluateSingleInstruction(program->code[expr.start], ctx)) {
                return stack[0];
            }
        }
        run(expr.start, ctx);
        return stack[0];
    }

    bool evaluateBool(ExprRef const& expr, EvaluationContext<Arithmetic> const& ctx) {
        return Arithmetic::toBool(evaluate(expr, ctx));
    }
    int64_t evaluateInt(ExprRef const& expr, EvaluationContext<Arithmetic> const& ctx) {
        return Arithmetic::toInt(evaluate(expr, ctx));
    }
    Real evaluateReal(ExprRef const& expr, EvaluationContext<Arithmetic> const& ctx) {
        return Arithmetic::toReal(evaluate(expr, ctx));
    }

   private:
    void run(uint32_t start, EvaluationContext<Arithmetic> const& ctx);

    /// Handles expressions that consist of a single (fused) instruction without entering the VM loop. Returns false for other expressions.
    bool evaluateSingleInstruction(Instr const& instr, EvaluationContext<Arithmetic> const& ctx) {
        auto const raw = [&]() { return static_cast<int64_t>((ctx.state[instr.a] >> instr.shift) & instr.mask); };
        switch (instr.op) {
            case Op::LoadVarRet:
                stack[0].i = raw() + instr.imm.i;
                return true;
            case Op::LoadTransientRet:
                stack[0] = ctx.transients[instr.a];
                return true;
            case Op::VarEqConstRet:
                stack[0].i = raw() == instr.imm.i;
                return true;
            case Op::VarNeConstRet:
                stack[0].i = raw() != instr.imm.i;
                return true;
            case Op::VarLtConstRet:
                stack[0].i = raw() < instr.imm.i;
                return true;
            case Op::VarLeConstRet:
                stack[0].i = raw() <= instr.imm.i;
                return true;
            case Op::VarGtConstRet:
                stack[0].i = raw() > instr.imm.i;
                return true;
            case Op::VarGeConstRet:
                stack[0].i = raw() >= instr.imm.i;
                return true;
            default:
                return false;
        }
    }

    Program<Arithmetic> const* program;
    std::vector<Value> stack;
};

// --- Implementation of the default VM (header-inline for performance) ---

#if defined(__GNUC__) || defined(__clang__)
#define STORM_JANISPARSE_THREADED_DISPATCH 1
#else
#define STORM_JANISPARSE_THREADED_DISPATCH 0
#endif

#if STORM_JANISPARSE_THREADED_DISPATCH
#define VM_CASE(name) L_##name:
#define VM_JUMP goto* labels[static_cast<uint8_t>(pc->op)]
#define VM_NEXT \
    ++pc;       \
    VM_JUMP
#define VM_DISPATCH_BEGIN VM_JUMP;
#define VM_DISPATCH_END
#else
#define VM_CASE(name) case Op::name:
#define VM_JUMP continue
#define VM_NEXT \
    ++pc;       \
    continue
#define VM_DISPATCH_BEGIN \
    while (true) {        \
        switch (pc->op) {
#define VM_DISPATCH_END \
    default:            \
        STORM_LOG_ASSERT(false, "Invalid opcode."); \
        return;         \
        }               \
        }
#endif

namespace detail {
inline int64_t euclideanModulo(int64_t a, int64_t b) {
    if (b == 0) {
        throwEvaluationError("Modulo by zero.");
    }
    if (b == -1) {
        return 0;
    }
    int64_t r = a % b;
    if (r < 0) {
        r += (b < 0) ? -b : b;
    }
    return r;
}
inline int64_t truncatedModulo(int64_t a, int64_t b) {
    if (b == 0) {
        throwEvaluationError("Modulo by zero.");
    }
    if (b == -1) {
        return 0;
    }
    return a % b;
}
inline double euclideanModulo(double a, double b) {
    double r = std::fmod(a, b);
    if (r < 0) {
        r += std::abs(b);
    }
    return r;
}
/*!
 * Converts a real to an integer. In JANI, reals are not assignable to integers, so the value must be integral. As floating point computations
 * are inexact, values that are within a small relative distance of an integer are rounded (e.g. 30.000000000001 -> 30).
 */
inline int64_t realToIntExact(double d) {
    double const rounded = std::nearbyint(d);
    if (!(rounded >= -9223372036854775808.0 && rounded < 9223372036854775808.0) || std::abs(d - rounded) > 1e-9 * std::max(1.0, std::abs(d))) {
        throwEvaluationError("The real value " + std::to_string(d) + " is used where an integer is required but it is not integral.");
    }
    return static_cast<int64_t>(rounded);
}
inline int64_t floorToInt(double d) {
    return realToIntExact(std::floor(d));
}
inline int64_t ceilToInt(double d) {
    return realToIntExact(std::ceil(d));
}
[[noreturn]] void throwOverflow(char const* op, int64_t a, int64_t b);
}  // namespace detail

template<>
inline void Evaluator<DefaultArithmetic>::run(uint32_t start, EvaluationContext<DefaultArithmetic> const& ctx) {
    Instr const* const code = program->code.data();
    Instr const* pc = code + start;
    Value* sp = stack.data() - 1;  // points to top element
    uint64_t const* const state = ctx.state;
#if STORM_JANISPARSE_THREADED_DISPATCH
    // Threaded dispatch: every instruction handler jumps directly to the handler of the next instruction (one indirect branch per handler
    // instead of a single shared one, which is much easier to predict).
    static void* const labels[] = {
        &&L_PushInt,
        &&L_PushReal,
        &&L_LoadVar,
        &&L_LoadVarStraddle,
        &&L_LoadTransient,
        &&L_IntToReal,
        &&L_IntToRealSecond,
        &&L_RealToIntExact,
        &&L_Pop,
        &&L_Nop,
        &&L_Jump,
        &&L_JumpIfFalsePop,
        &&L_JumpIfFalseKeep,
        &&L_JumpIfTrueKeep,
        &&L_Not,
        &&L_Xor,
        &&L_NegI,
        &&L_AddI,
        &&L_SubI,
        &&L_MulI,
        &&L_MinI,
        &&L_MaxI,
        &&L_ModI,
        &&L_EModI,
        &&L_NegR,
        &&L_AddR,
        &&L_SubR,
        &&L_MulR,
        &&L_DivR,
        &&L_MinR,
        &&L_MaxR,
        &&L_PowR,
        &&L_SquareR,
        &&L_LogR,
        &&L_ModR,
        &&L_EModR,
        &&L_Floor,
        &&L_Ceil,
        &&L_Sin,
        &&L_Cos,
        &&L_EqI,
        &&L_NeI,
        &&L_LtI,
        &&L_LeI,
        &&L_GtI,
        &&L_GeI,
        &&L_EqR,
        &&L_NeR,
        &&L_LtR,
        &&L_LeR,
        &&L_GtR,
        &&L_GeR,
        &&L_AtLeastOne,
        &&L_AtMostOne,
        &&L_ExactlyOne,
        &&L_VarEqConst,
        &&L_VarNeConst,
        &&L_VarLtConst,
        &&L_VarLeConst,
        &&L_VarGtConst,
        &&L_VarGeConst,
        &&L_LoadVarReal,
        &&L_Square,
        &&L_AddIImm,
        &&L_SubIImm,
        &&L_MulIImm,
        &&L_RSubIImm,
        &&L_AddRImm,
        &&L_SubRImm,
        &&L_MulRImm,
        &&L_DivRImm,
        &&L_RSubRImm,
        &&L_RDivRImm,
        &&L_VarEqConstJF,
        &&L_VarNeConstJF,
        &&L_VarLtConstJF,
        &&L_VarLeConstJF,
        &&L_VarGtConstJF,
        &&L_VarGeConstJF,
        &&L_VarEqConstJFPop,
        &&L_VarNeConstJFPop,
        &&L_VarLtConstJFPop,
        &&L_VarLeConstJFPop,
        &&L_VarGtConstJFPop,
        &&L_VarGeConstJFPop,
        &&L_LoadVarRet,
        &&L_LoadTransientRet,
        &&L_VarEqConstRet,
        &&L_VarNeConstRet,
        &&L_VarLtConstRet,
        &&L_VarLeConstRet,
        &&L_VarGtConstRet,
        &&L_VarGeConstRet,
        &&L_Ret};
    static_assert(sizeof(labels) / sizeof(labels[0]) == static_cast<size_t>(Op::NumOps), "Label table does not match the opcodes.");
#endif
    VM_DISPATCH_BEGIN
            VM_CASE(PushInt)
                (++sp)->i = pc->imm.i;
                VM_NEXT;
            VM_CASE(PushReal)
                (++sp)->d = pc->imm.d;
                VM_NEXT;
            VM_CASE(LoadVar)
                (++sp)->i = static_cast<int64_t>(((state[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i));
                VM_NEXT;
            VM_CASE(LoadVarStraddle) {
                uint64_t raw = (state[pc->a] >> pc->shift) | (state[pc->a + 1] << (64 - pc->shift));
                (++sp)->i = static_cast<int64_t>((raw & pc->mask) + static_cast<uint64_t>(pc->imm.i));
                VM_NEXT;
            }
            VM_CASE(LoadTransient)
                *(++sp) = ctx.transients[pc->a];
                VM_NEXT;
            VM_CASE(IntToReal)
                sp->d = static_cast<double>(sp->i);
                VM_NEXT;
            VM_CASE(IntToRealSecond)
                sp[-1].d = static_cast<double>(sp[-1].i);
                VM_NEXT;
            VM_CASE(Nop)
                VM_NEXT;
            VM_CASE(RealToIntExact)
                sp->i = detail::realToIntExact(sp->d);
                VM_NEXT;
            VM_CASE(Pop)
                --sp;
                VM_NEXT;
            VM_CASE(Jump)
                pc = code + pc->a;
                VM_JUMP;
            VM_CASE(JumpIfFalsePop)
                if ((sp--)->i == 0) {
                    pc = code + pc->a;
                    VM_JUMP;
                }
                VM_NEXT;
            VM_CASE(JumpIfFalseKeep)
                if (sp->i == 0) {
                    pc = code + pc->a;
                    VM_JUMP;
                }
                --sp;
                VM_NEXT;
            VM_CASE(JumpIfTrueKeep)
                if (sp->i != 0) {
                    pc = code + pc->a;
                    VM_JUMP;
                }
                --sp;
                VM_NEXT;
            VM_CASE(Not)
                sp->i = sp->i == 0 ? 1 : 0;
                VM_NEXT;
            VM_CASE(Xor)
                --sp;
                sp->i = (sp->i != 0) != (sp[1].i != 0) ? 1 : 0;
                VM_NEXT;
            VM_CASE(NegI)
                if (sp->i == std::numeric_limits<int64_t>::min()) {
                    detail::throwOverflow("-", 0, sp->i);
                }
                sp->i = -sp->i;
                VM_NEXT;
            VM_CASE(AddI)
                --sp;
                if (int64_t r; __builtin_add_overflow(sp->i, sp[1].i, &r)) {
                    detail::throwOverflow("+", sp->i, sp[1].i);
                } else {
                    sp->i = r;
                }
                VM_NEXT;
            VM_CASE(SubI)
                --sp;
                if (int64_t r; __builtin_sub_overflow(sp->i, sp[1].i, &r)) {
                    detail::throwOverflow("-", sp->i, sp[1].i);
                } else {
                    sp->i = r;
                }
                VM_NEXT;
            VM_CASE(MulI)
                --sp;
                if (int64_t r; __builtin_mul_overflow(sp->i, sp[1].i, &r)) {
                    detail::throwOverflow("*", sp->i, sp[1].i);
                } else {
                    sp->i = r;
                }
                VM_NEXT;
            VM_CASE(MinI)
                --sp;
                sp->i = std::min(sp->i, sp[1].i);
                VM_NEXT;
            VM_CASE(MaxI)
                --sp;
                sp->i = std::max(sp->i, sp[1].i);
                VM_NEXT;
            VM_CASE(ModI)
                --sp;
                sp->i = detail::truncatedModulo(sp->i, sp[1].i);
                VM_NEXT;
            VM_CASE(EModI)
                --sp;
                sp->i = detail::euclideanModulo(sp->i, sp[1].i);
                VM_NEXT;
            VM_CASE(NegR)
                sp->d = -sp->d;
                VM_NEXT;
            VM_CASE(AddR)
                --sp;
                sp->d += sp[1].d;
                VM_NEXT;
            VM_CASE(SubR)
                --sp;
                sp->d -= sp[1].d;
                VM_NEXT;
            VM_CASE(MulR)
                --sp;
                sp->d *= sp[1].d;
                VM_NEXT;
            VM_CASE(DivR)
                --sp;
                if (sp[1].d == 0.0) {
                    throwEvaluationError("Division by zero.");
                }
                sp->d /= sp[1].d;
                VM_NEXT;
            VM_CASE(MinR)
                --sp;
                sp->d = std::min(sp->d, sp[1].d);
                VM_NEXT;
            VM_CASE(MaxR)
                --sp;
                sp->d = std::max(sp->d, sp[1].d);
                VM_NEXT;
            VM_CASE(PowR)
                --sp;
                sp->d = std::pow(sp->d, sp[1].d);
                VM_NEXT;
            VM_CASE(SquareR)
                --sp;
                sp->d = sp->d * sp->d;
                VM_NEXT;
            VM_CASE(LogR) {
                --sp;
                double const b = sp[1].d;
                sp->d = (b == 2.0) ? std::log2(sp->d) : ((b == 10.0) ? std::log10(sp->d) : std::log2(sp->d) / std::log2(b));
                VM_NEXT;
            }
            VM_CASE(ModR)
                --sp;
                sp->d = std::fmod(sp->d, sp[1].d);
                VM_NEXT;
            VM_CASE(EModR)
                --sp;
                sp->d = detail::euclideanModulo(sp->d, sp[1].d);
                VM_NEXT;
            VM_CASE(Floor)
                sp->i = detail::floorToInt(sp->d);
                VM_NEXT;
            VM_CASE(Ceil)
                sp->i = detail::ceilToInt(sp->d);
                VM_NEXT;
            VM_CASE(Sin)
                sp->d = std::sin(sp->d);
                VM_NEXT;
            VM_CASE(Cos)
                sp->d = std::cos(sp->d);
                VM_NEXT;
            VM_CASE(EqI)
                --sp;
                sp->i = sp->i == sp[1].i;
                VM_NEXT;
            VM_CASE(NeI)
                --sp;
                sp->i = sp->i != sp[1].i;
                VM_NEXT;
            VM_CASE(LtI)
                --sp;
                sp->i = sp->i < sp[1].i;
                VM_NEXT;
            VM_CASE(LeI)
                --sp;
                sp->i = sp->i <= sp[1].i;
                VM_NEXT;
            VM_CASE(GtI)
                --sp;
                sp->i = sp->i > sp[1].i;
                VM_NEXT;
            VM_CASE(GeI)
                --sp;
                sp->i = sp->i >= sp[1].i;
                VM_NEXT;
            VM_CASE(EqR)
                --sp;
                sp->i = sp->d == sp[1].d;
                VM_NEXT;
            VM_CASE(NeR)
                --sp;
                sp->i = sp->d != sp[1].d;
                VM_NEXT;
            VM_CASE(LtR)
                --sp;
                sp->i = sp->d < sp[1].d;
                VM_NEXT;
            VM_CASE(LeR)
                --sp;
                sp->i = sp->d <= sp[1].d;
                VM_NEXT;
            VM_CASE(GtR)
                --sp;
                sp->i = sp->d > sp[1].d;
                VM_NEXT;
            VM_CASE(GeR)
                --sp;
                sp->i = sp->d >= sp[1].d;
                VM_NEXT;
            VM_CASE(AtLeastOne)
            VM_CASE(AtMostOne)
            VM_CASE(ExactlyOne) {
                uint64_t count = 0;
                for (uint32_t k = 0; k < pc->a; ++k) {
                    count += (sp[-static_cast<int64_t>(k)].i != 0);
                }
                sp -= pc->a - 1;
                sp->i = (pc->op == Op::AtLeastOne) ? (count >= 1) : ((pc->op == Op::AtMostOne) ? (count <= 1) : (count == 1));
                VM_NEXT;
            }
            VM_CASE(VarEqConst)
                (++sp)->i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) == pc->imm.i;
                VM_NEXT;
            VM_CASE(VarNeConst)
                (++sp)->i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) != pc->imm.i;
                VM_NEXT;
            VM_CASE(VarLtConst)
                (++sp)->i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) < pc->imm.i;
                VM_NEXT;
            VM_CASE(VarLeConst)
                (++sp)->i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i;
                VM_NEXT;
            VM_CASE(VarGtConst)
                (++sp)->i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) > pc->imm.i;
                VM_NEXT;
            VM_CASE(VarGeConst)
                (++sp)->i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i;
                VM_NEXT;
            VM_CASE(LoadVarReal)
                (++sp)->d = static_cast<double>(static_cast<int64_t>(((state[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i)));
                VM_NEXT;
            VM_CASE(Square)
                sp->d = sp->d * sp->d;
                VM_NEXT;
            VM_CASE(AddIImm)
                if (int64_t r; __builtin_add_overflow(sp->i, pc->imm.i, &r)) {
                    detail::throwOverflow("+", sp->i, pc->imm.i);
                } else {
                    sp->i = r;
                }
                VM_NEXT;
            VM_CASE(SubIImm)
                if (int64_t r; __builtin_sub_overflow(sp->i, pc->imm.i, &r)) {
                    detail::throwOverflow("-", sp->i, pc->imm.i);
                } else {
                    sp->i = r;
                }
                VM_NEXT;
            VM_CASE(MulIImm)
                if (int64_t r; __builtin_mul_overflow(sp->i, pc->imm.i, &r)) {
                    detail::throwOverflow("*", sp->i, pc->imm.i);
                } else {
                    sp->i = r;
                }
                VM_NEXT;
            VM_CASE(RSubIImm)
                if (int64_t r; __builtin_sub_overflow(pc->imm.i, sp->i, &r)) {
                    detail::throwOverflow("-", pc->imm.i, sp->i);
                } else {
                    sp->i = r;
                }
                VM_NEXT;
            VM_CASE(AddRImm)
                sp->d = sp->d + pc->imm.d;
                VM_NEXT;
            VM_CASE(SubRImm)
                sp->d = sp->d - pc->imm.d;
                VM_NEXT;
            VM_CASE(MulRImm)
                sp->d = sp->d * pc->imm.d;
                VM_NEXT;
            VM_CASE(DivRImm)
                sp->d = sp->d / pc->imm.d;
                VM_NEXT;
            VM_CASE(RSubRImm)
                sp->d = pc->imm.d - sp->d;
                VM_NEXT;
            VM_CASE(RDivRImm)
                if (sp->d == 0.0) {
                    throwEvaluationError("Division by zero.");
                }
                sp->d = pc->imm.d / sp->d;
                VM_NEXT;
            VM_CASE(VarEqConstJF)
                if (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) == pc->imm.i) {
                    VM_NEXT;
                }
                (++sp)->i = 0;
                pc += pc->offset;
                VM_JUMP;
            VM_CASE(VarNeConstJF)
                if (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) != pc->imm.i) {
                    VM_NEXT;
                }
                (++sp)->i = 0;
                pc += pc->offset;
                VM_JUMP;
            VM_CASE(VarLtConstJF)
                if (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) < pc->imm.i) {
                    VM_NEXT;
                }
                (++sp)->i = 0;
                pc += pc->offset;
                VM_JUMP;
            VM_CASE(VarLeConstJF)
                if (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i) {
                    VM_NEXT;
                }
                (++sp)->i = 0;
                pc += pc->offset;
                VM_JUMP;
            VM_CASE(VarGtConstJF)
                if (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) > pc->imm.i) {
                    VM_NEXT;
                }
                (++sp)->i = 0;
                pc += pc->offset;
                VM_JUMP;
            VM_CASE(VarGeConstJF)
                if (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i) {
                    VM_NEXT;
                }
                (++sp)->i = 0;
                pc += pc->offset;
                VM_JUMP;
            VM_CASE(VarEqConstJFPop)
                pc += (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) == pc->imm.i) ? 1 : pc->offset;
                VM_JUMP;
            VM_CASE(VarNeConstJFPop)
                pc += (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) != pc->imm.i) ? 1 : pc->offset;
                VM_JUMP;
            VM_CASE(VarLtConstJFPop)
                pc += (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) < pc->imm.i) ? 1 : pc->offset;
                VM_JUMP;
            VM_CASE(VarLeConstJFPop)
                pc += (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i) ? 1 : pc->offset;
                VM_JUMP;
            VM_CASE(VarGtConstJFPop)
                pc += (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) > pc->imm.i) ? 1 : pc->offset;
                VM_JUMP;
            VM_CASE(VarGeConstJFPop)
                pc += (static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i) ? 1 : pc->offset;
                VM_JUMP;
            VM_CASE(LoadVarRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0].i = static_cast<int64_t>(((state[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i));
                return;
            VM_CASE(LoadTransientRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0] = ctx.transients[pc->a];
                return;
            VM_CASE(VarEqConstRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0].i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) == pc->imm.i;
                return;
            VM_CASE(VarNeConstRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0].i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) != pc->imm.i;
                return;
            VM_CASE(VarLtConstRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0].i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) < pc->imm.i;
                return;
            VM_CASE(VarLeConstRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0].i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i;
                return;
            VM_CASE(VarGtConstRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0].i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) > pc->imm.i;
                return;
            VM_CASE(VarGeConstRet)
                STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
                stack[0].i = static_cast<int64_t>((state[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i;
                return;
            VM_CASE(Ret)
                STORM_LOG_ASSERT(sp == stack.data(), "Unexpected stack state after evaluation.");
                return;
    VM_DISPATCH_END
}

#undef VM_CASE
#undef VM_JUMP
#undef VM_NEXT
#undef VM_DISPATCH_BEGIN
#undef VM_DISPATCH_END

// The exact VM is implemented in the cpp file (performance is less critical there).
template<>
void Evaluator<ExactArithmetic>::run(uint32_t start, EvaluationContext<ExactArithmetic> const& ctx);

}  // namespace storm::builder::janisparse
