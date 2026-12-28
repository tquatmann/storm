#pragma once

#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/utility/constants.h"
#include "storm/utility/int128.h"
#include "storm/utility/macros.h"

namespace storm::storage::sparse::compiledexpressions {

/*!
 * Kinds of values that expressions evaluate to. We follow mathematical typing rules as in JANI and PRISM (e.g. "/" always yields a real),
 * which differ from Storm's internal expression types in some corner cases.
 */
enum class ValueKind : uint8_t { Bool, Int, Real };

/*!
 * Operations of compiled expressions. Expressions are evaluated on a stack with 8-byte slots (DefaultArithmetic) or rational numbers (ExactArithmetic).
 * "words" refers to the 64-bit words of the packed valuation (see PackedLayout).
 */
enum class Op : uint8_t {
    PushInt,          // push imm.i
    PushReal,         // push imm.d (DefaultArithmetic) or realPool[a] (ExactArithmetic)
    LoadVar,          // push imm.i + ((words[a] >> shift) & mask)
    LoadVarStraddle,  // same, but the variable spans words[a] and words[a+1]
    LoadUnpacked,     // push unpackedValues[a]
    // Loads for the less common encodings. The variable has 'offset' bits and may span words[a] and words[a+1].
    LoadVarChecked,  // unsigned integer where imm.i + bits might exceed 64-bit integers (which is an error in DefaultArithmetic)
    LoadVarSigned,   // two's complement integer plus imm.i (with overflow check)
    LoadVarDouble,   // 64-bit floating point number
    LoadVarWide,     // only for ExactArithmetic: integers with more than 64 bits and rationals. a is the position of the first bit, mask is the number
                     // of bits, shift is the PackedVariable::Encoding, and imm.i is added to the value.
    RequirePresent,  // fails if the bit at position 'shift' of words[a] is not set. imm.i is the index of the variable's name in optionalVariableNames
    IntToReal,
    IntToRealSecond,  // converts the element below the top
    RealToIntExact,   // converts a real to int and fails if the value is not integral
    Pop,
    Nop,
    Jump,             // pc = a
    JumpIfFalsePop,   // if (!top) pc = a; pop
    JumpIfFalseKeep,  // if (!top) pc = a (keep top); else pop
    JumpIfTrueKeep,   // if (top) pc = a (keep top); else pop
    Not,
    Xor,
    NegI,
    AddI,
    SubI,
    MulI,
    MinI,
    MaxI,
    EModI,  // Euclidean remainder
    NegR,
    AddR,
    SubR,
    MulR,
    DivR,
    MinR,
    MaxR,
    PowR,
    PowI,     // integer power with a non-negative exponent
    SquareR,  // pops the (constant) exponent 2 and squares the operand; exactly the same result as pow(x, 2)
    LogR,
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
    // Superinstructions: compare a (non-straddling) unsigned integer variable with a constant. imm.i holds (constant - variable offset).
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
    DivRImm,      // top / imm.d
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
    LoadUnpackedRet,
    VarEqConstRet,
    VarNeConstRet,
    VarLtConstRet,
    VarLeConstRet,
    VarGtConstRet,
    VarGeConstRet,
    Ret,
    NumOps  // not an instruction; number of opcodes
};

struct Instruction {
    Op op;
    uint8_t shift{0};
    uint16_t offset{0};  // relative forward jump distance of fused compare-and-branch instructions or bit width of some loads
    uint32_t a{0};
    uint64_t mask{0};
    union {
        int64_t i;
        double d;
    } imm{0};
};
static_assert(sizeof(Instruction) == 24, "Unexpected instruction size");

/// True for (fused) instructions that load or compare a single variable and directly return the result.
constexpr bool returnsResult(Op op) {
    switch (op) {
        case Op::LoadVarRet:
        case Op::LoadUnpackedRet:
        case Op::VarEqConstRet:
        case Op::VarNeConstRet:
        case Op::VarLtConstRet:
        case Op::VarLeConstRet:
        case Op::VarGtConstRet:
        case Op::VarGeConstRet:
            return true;
        default:
            return false;
    }
}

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

/// Exact conversion of a 64-bit integer to a rational number (GMP has no constructor for long long).
inline storm::RationalNumber rationalFromInt(int64_t v) {
    if constexpr (sizeof(long) == sizeof(int64_t) && std::is_constructible_v<storm::RationalNumber, long>) {
        return storm::RationalNumber(static_cast<long>(v));
    } else {
        return storm::utility::convertNumber<storm::RationalNumber>(static_cast<int_fast64_t>(v));
    }
}

/// Retrieves the double that is closest to the given number. In contrast, storm::utility::convertNumber rounds towards zero if GMP is used (so that, e.g.,
/// 1/5 does not become 0.2).
double toNearestDouble(storm::RationalNumber const& value);

/*!
 * Exact (pedantic) arithmetic: all numerical values are arbitrary precision rationals (integers are rationals with denominator one).
 */
struct ExactArithmetic {
    using Value = storm::RationalNumber;
    using Real = storm::RationalNumber;
    static constexpr bool IsExact = true;
#if defined(STORM_HAVE_CLN) && defined(STORM_USE_CLN_EA)
    // Copies of a CLN number share their data. The reference counter is not protected against concurrent accesses.
    static constexpr bool IsThreadSafe = false;
#else
    static constexpr bool IsThreadSafe = true;
#endif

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
    static int64_t toInt(Value const& v);   // throws if not an integer or if not representable
    static bool fitsInt64(Value const& v);  // true iff toInt succeeds
    static Real const& toReal(Value const& v) {
        return v;
    }
};

[[noreturn]] void throwEvaluationError(std::string const& message);

/*!
 * A compiled expression: the start of its instructions within an ExpressionCode plus some meta information.
 */
struct CompiledExpression {
    uint32_t start{0};
    ValueKind kind{ValueKind::Bool};
    bool isConstant{false};           // if true, the code is a single Push instruction followed by Ret
    bool isSingleInstruction{false};  // if true, the code is a single instruction that also returns the result (see returnsResult)
};

/*!
 * Holds the instructions of many compiled expressions. It is immutable after compilation and can therefore be shared among threads.
 */
template<typename Arithmetic>
class ExpressionCode {
   public:
    std::vector<Instruction> instructions;
    std::vector<typename Arithmetic::Real> realPool;  // only used for ExactArithmetic
    std::vector<std::string> optionalVariableNames;   // for error messages
    uint32_t maxStackDepth{1};
};

/*!
 * The (thread-local) context in which expressions are evaluated.
 */
template<typename Arithmetic>
struct EvaluationContext {
    /// The packed valuation. For variables that span several words, the respective words need to be available.
    uint64_t const* words{nullptr};
    /// Values for variables that are not part of the packed valuation (see UnpackedVariables)
    typename Arithmetic::Value const* unpackedValues{nullptr};
};

/*!
 * Evaluates compiled expressions. Each thread needs its own evaluator (it owns the stack).
 */
template<typename Arithmetic>
class CompiledExpressionEvaluator {
   public:
    using Value = typename Arithmetic::Value;
    using Real = typename Arithmetic::Real;

    explicit CompiledExpressionEvaluator(ExpressionCode<Arithmetic> const& expressionCode)
        : expressionCode(&expressionCode), stack(expressionCode.maxStackDepth + 2) {}

    Value const& evaluate(CompiledExpression const& expr, EvaluationContext<Arithmetic> const& ctx) {
        if constexpr (!Arithmetic::IsExact) {
            if (expr.isConstant) {
                // The code is a single PushInt/PushReal: its immediate holds the value (same bit layout as Value)
                stack[0].i = expressionCode->instructions[expr.start].imm.i;
                return stack[0];
            }
            if (expr.isSingleInstruction && evaluateSingleInstruction(expressionCode->instructions[expr.start], ctx)) {
                return stack[0];
            }
        }
        run(expr.start, ctx);
        return stack[0];
    }

    bool evaluateBool(CompiledExpression const& expr, EvaluationContext<Arithmetic> const& ctx) {
        return Arithmetic::toBool(evaluate(expr, ctx));
    }
    int64_t evaluateInt(CompiledExpression const& expr, EvaluationContext<Arithmetic> const& ctx) {
        return Arithmetic::toInt(evaluate(expr, ctx));
    }
    Real evaluateReal(CompiledExpression const& expr, EvaluationContext<Arithmetic> const& ctx) {
        return Arithmetic::toReal(evaluate(expr, ctx));
    }

   private:
    void run(uint32_t start, EvaluationContext<Arithmetic> const& ctx);

    /// Executes instructions for which returnsResult holds without entering the interpreter loop. Returns false for other instructions.
    bool evaluateSingleInstruction(Instruction const& instr, EvaluationContext<Arithmetic> const& ctx) {
        auto const raw = [&]() { return static_cast<int64_t>((ctx.words[instr.a] >> instr.shift) & instr.mask); };
        switch (instr.op) {
            case Op::LoadVarRet:
                stack[0].i = raw() + instr.imm.i;
                return true;
            case Op::LoadUnpackedRet:
                stack[0] = ctx.unpackedValues[instr.a];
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

    ExpressionCode<Arithmetic> const* expressionCode;
    std::vector<Value> stack;
};

// --- Implementation of the default interpreter (header-inline for performance) ---

#if defined(__GNUC__) || defined(__clang__)
#define STORM_COMPILED_EXPRESSIONS_THREADED_DISPATCH 1
#else
#define STORM_COMPILED_EXPRESSIONS_THREADED_DISPATCH 0
#endif

#if STORM_COMPILED_EXPRESSIONS_THREADED_DISPATCH
#define INSTRUCTION(name) L_##name:
#define EXECUTE_CURRENT goto* labels[static_cast<uint8_t>(pc->op)]
#define EXECUTE_NEXT \
    ++pc;            \
    EXECUTE_CURRENT
#define DISPATCH_BEGIN EXECUTE_CURRENT;
#define DISPATCH_END
#else
#define INSTRUCTION(name) case Op::name:
#define EXECUTE_CURRENT continue
#define EXECUTE_NEXT \
    ++pc;            \
    continue
#define DISPATCH_BEGIN \
    while (true) {     \
        switch (pc->op) {
#define DISPATCH_END                                \
    default:                                        \
        STORM_LOG_ASSERT(false, "Invalid opcode."); \
        return;                                     \
        }                                           \
        }
#endif

namespace detail {
[[noreturn]] void throwOverflow(char const* op, int64_t a, int64_t b);
[[noreturn]] void throwMissingValue(std::string const& variableName);
[[noreturn]] void throwExceedsInt64();
[[noreturn]] void throwNotIntegral(double value);

inline int64_t euclideanModulo(int64_t a, int64_t b) {
    if (b == 0) {
        throwEvaluationError("Modulo by zero.");
    }
    if (b == -1) {
        return 0;
    }
    int64_t r = a % b;
    if (r < 0) {
        r = (b < 0) ? r - b : r + b;
    }
    return r;
}
/// Computes base^exponent. Fails if the result does not fit into 64 bits.
inline int64_t integerPower(int64_t base, int64_t exponent) {
    if (exponent < 0) {
        throwEvaluationError("Integer power with a negative exponent.");
    }
    int64_t result = 1;
    int64_t factor = base;
    for (int64_t e = exponent; e != 0;) {
        if ((e & 1) != 0 && __builtin_mul_overflow(result, factor, &result)) {
            throwOverflow("^", base, exponent);
        }
        e >>= 1;
        // If the square of the factor is needed at all, its overflow implies an overflow of the result.
        if (e != 0 && __builtin_mul_overflow(factor, factor, &factor)) {
            throwOverflow("^", base, exponent);
        }
    }
    return result;
}
inline double euclideanModulo(double a, double b) {
    double r = std::fmod(a, b);
    if (r < 0) {
        r += std::abs(b);
    }
    return r;
}
/*!
 * Converts a real to an integer. Reals are not assignable to integers, so the value must be integral. As floating point computations
 * are inexact, values that are very close to an integer are rounded (e.g. 30.000000000001 -> 30). The tolerance is relative to the size of the
 * value but at most 10^-6 (or two units in the last place).
 */
inline int64_t realToIntExact(double d) {
    double const rounded = std::nearbyint(d);
    bool ok = rounded >= -9223372036854775808.0 && rounded < 9223372036854775808.0;  // false for NaN
    if (ok && d != rounded) {
        double const absolute = std::abs(d);
        double const twoUlps = 2.0 * (std::nextafter(absolute, std::numeric_limits<double>::infinity()) - absolute);
        double const tolerance = std::min(0.1, std::max(twoUlps, std::min(1e-6, 1e-9 * std::max(1.0, absolute))));
        ok = std::abs(d - rounded) <= tolerance;
    }
    if (!ok) {
        throwNotIntegral(d);
    }
    return static_cast<int64_t>(rounded);
}
inline int64_t floorToInt(double d) {
    return realToIntExact(std::floor(d));
}
inline int64_t ceilToInt(double d) {
    return realToIntExact(std::ceil(d));
}

/// Reads the bits of the variable that is loaded by the given instruction
inline uint64_t readBits(Instruction const& instruction, uint64_t const* words) {
    uint64_t result = words[instruction.a] >> instruction.shift;
    if (instruction.shift + instruction.offset > 64) {
        result |= words[instruction.a + 1] << (64 - instruction.shift);
    }
    return result & instruction.mask;
}
inline int64_t readSignedBits(Instruction const& instruction, uint64_t const* words) {
    uint32_t const unusedBits = 64 - instruction.offset;
    return static_cast<int64_t>(readBits(instruction, words) << unusedBits) >> unusedBits;
}
inline int64_t toInt64Checked(storm::int128_t value) {
    if (value < std::numeric_limits<int64_t>::min() || value > std::numeric_limits<int64_t>::max()) {
        throwExceedsInt64();
    }
    return static_cast<int64_t>(value);
}
}  // namespace detail

#if STORM_COMPILED_EXPRESSIONS_THREADED_DISPATCH
// Taking the address of a label and jumping to it is a (widely supported) extension of the C++ standard.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
#endif
template<>
inline void CompiledExpressionEvaluator<DefaultArithmetic>::run(uint32_t start, EvaluationContext<DefaultArithmetic> const& ctx) {
    Instruction const* const code = expressionCode->instructions.data();
    Instruction const* pc = code + start;
    Value* sp = stack.data() - 1;  // points to top element
    uint64_t const* const words = ctx.words;
#if STORM_COMPILED_EXPRESSIONS_THREADED_DISPATCH
    // Threaded dispatch: every instruction handler jumps directly to the handler of the next instruction (one indirect branch per handler
    // instead of a single shared one, which is much easier to predict).
    static void* const labels[] = {&&L_PushInt,
                                   &&L_PushReal,
                                   &&L_LoadVar,
                                   &&L_LoadVarStraddle,
                                   &&L_LoadUnpacked,
                                   &&L_LoadVarChecked,
                                   &&L_LoadVarSigned,
                                   &&L_LoadVarDouble,
                                   &&L_LoadVarWide,
                                   &&L_RequirePresent,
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
                                   &&L_EModI,
                                   &&L_NegR,
                                   &&L_AddR,
                                   &&L_SubR,
                                   &&L_MulR,
                                   &&L_DivR,
                                   &&L_MinR,
                                   &&L_MaxR,
                                   &&L_PowR,
                                   &&L_PowI,
                                   &&L_SquareR,
                                   &&L_LogR,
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
                                   &&L_LoadUnpackedRet,
                                   &&L_VarEqConstRet,
                                   &&L_VarNeConstRet,
                                   &&L_VarLtConstRet,
                                   &&L_VarLeConstRet,
                                   &&L_VarGtConstRet,
                                   &&L_VarGeConstRet,
                                   &&L_Ret};
    static_assert(sizeof(labels) / sizeof(labels[0]) == static_cast<size_t>(Op::NumOps), "Label table does not match the opcodes.");
#endif
    DISPATCH_BEGIN
    INSTRUCTION(PushInt)
    (++sp)->i = pc->imm.i;
    EXECUTE_NEXT;
    INSTRUCTION(PushReal)
    (++sp)->d = pc->imm.d;
    EXECUTE_NEXT;
    INSTRUCTION(LoadVar)
    (++sp)->i = static_cast<int64_t>(((words[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i));
    EXECUTE_NEXT;
    INSTRUCTION(LoadVarStraddle) {
        uint64_t raw = (words[pc->a] >> pc->shift) | (words[pc->a + 1] << (64 - pc->shift));
        (++sp)->i = static_cast<int64_t>((raw & pc->mask) + static_cast<uint64_t>(pc->imm.i));
        EXECUTE_NEXT;
    }
    INSTRUCTION(LoadUnpacked)
    *(++sp) = ctx.unpackedValues[pc->a];
    EXECUTE_NEXT;
    INSTRUCTION(LoadVarChecked)
    (++sp)->i = detail::toInt64Checked(static_cast<storm::int128_t>(detail::readBits(*pc, words)) + pc->imm.i);
    EXECUTE_NEXT;
    INSTRUCTION(LoadVarSigned)
    (++sp)->i = detail::toInt64Checked(static_cast<storm::int128_t>(detail::readSignedBits(*pc, words)) + pc->imm.i);
    EXECUTE_NEXT;
    INSTRUCTION(LoadVarDouble)
    (++sp)->d = std::bit_cast<double>(detail::readBits(*pc, words));
    EXECUTE_NEXT;
    INSTRUCTION(LoadVarWide)
    throwEvaluationError("Integers with more than 64 bits and rational numbers require exact arithmetic.");
    INSTRUCTION(RequirePresent)
    if (((words[pc->a] >> pc->shift) & 1) == 0) {
        detail::throwMissingValue(expressionCode->optionalVariableNames[pc->imm.i]);
    }
    EXECUTE_NEXT;
    INSTRUCTION(IntToReal)
    sp->d = static_cast<double>(sp->i);
    EXECUTE_NEXT;
    INSTRUCTION(IntToRealSecond)
    sp[-1].d = static_cast<double>(sp[-1].i);
    EXECUTE_NEXT;
    INSTRUCTION(Nop)
    EXECUTE_NEXT;
    INSTRUCTION(RealToIntExact)
    sp->i = detail::realToIntExact(sp->d);
    EXECUTE_NEXT;
    INSTRUCTION(Pop)
    --sp;
    EXECUTE_NEXT;
    INSTRUCTION(Jump)
    pc = code + pc->a;
    EXECUTE_CURRENT;
    INSTRUCTION(JumpIfFalsePop)
    if ((sp--)->i == 0) {
        pc = code + pc->a;
        EXECUTE_CURRENT;
    }
    EXECUTE_NEXT;
    INSTRUCTION(JumpIfFalseKeep)
    if (sp->i == 0) {
        pc = code + pc->a;
        EXECUTE_CURRENT;
    }
    --sp;
    EXECUTE_NEXT;
    INSTRUCTION(JumpIfTrueKeep)
    if (sp->i != 0) {
        pc = code + pc->a;
        EXECUTE_CURRENT;
    }
    --sp;
    EXECUTE_NEXT;
    INSTRUCTION(Not)
    sp->i = sp->i == 0 ? 1 : 0;
    EXECUTE_NEXT;
    INSTRUCTION(Xor)
    --sp;
    sp->i = (sp->i != 0) != (sp[1].i != 0) ? 1 : 0;
    EXECUTE_NEXT;
    INSTRUCTION(NegI)
    if (sp->i == std::numeric_limits<int64_t>::min()) {
        detail::throwOverflow("-", 0, sp->i);
    }
    sp->i = -sp->i;
    EXECUTE_NEXT;
    INSTRUCTION(AddI)
    --sp;
    if (int64_t r; __builtin_add_overflow(sp->i, sp[1].i, &r)) {
        detail::throwOverflow("+", sp->i, sp[1].i);
    } else {
        sp->i = r;
    }
    EXECUTE_NEXT;
    INSTRUCTION(SubI)
    --sp;
    if (int64_t r; __builtin_sub_overflow(sp->i, sp[1].i, &r)) {
        detail::throwOverflow("-", sp->i, sp[1].i);
    } else {
        sp->i = r;
    }
    EXECUTE_NEXT;
    INSTRUCTION(MulI)
    --sp;
    if (int64_t r; __builtin_mul_overflow(sp->i, sp[1].i, &r)) {
        detail::throwOverflow("*", sp->i, sp[1].i);
    } else {
        sp->i = r;
    }
    EXECUTE_NEXT;
    INSTRUCTION(MinI)
    --sp;
    sp->i = std::min(sp->i, sp[1].i);
    EXECUTE_NEXT;
    INSTRUCTION(MaxI)
    --sp;
    sp->i = std::max(sp->i, sp[1].i);
    EXECUTE_NEXT;
    INSTRUCTION(EModI)
    --sp;
    sp->i = detail::euclideanModulo(sp->i, sp[1].i);
    EXECUTE_NEXT;
    INSTRUCTION(NegR)
    sp->d = -sp->d;
    EXECUTE_NEXT;
    INSTRUCTION(AddR)
    --sp;
    sp->d += sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(SubR)
    --sp;
    sp->d -= sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(MulR)
    --sp;
    sp->d *= sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(DivR)
    --sp;
    // Division by zero yields infinity or NaN (as in PRISM). Users of the result check for finiteness where necessary.
    sp->d /= sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(MinR)
    --sp;
    sp->d = std::min(sp->d, sp[1].d);
    EXECUTE_NEXT;
    INSTRUCTION(MaxR)
    --sp;
    sp->d = std::max(sp->d, sp[1].d);
    EXECUTE_NEXT;
    INSTRUCTION(PowR)
    --sp;
    sp->d = std::pow(sp->d, sp[1].d);
    EXECUTE_NEXT;
    INSTRUCTION(PowI)
    --sp;
    sp->i = detail::integerPower(sp->i, sp[1].i);
    EXECUTE_NEXT;
    INSTRUCTION(SquareR)
    --sp;
    sp->d = sp->d * sp->d;
    EXECUTE_NEXT;
    INSTRUCTION(LogR) {
        --sp;
        double const b = sp[1].d;
        sp->d = (b == 2.0) ? std::log2(sp->d) : ((b == 10.0) ? std::log10(sp->d) : std::log2(sp->d) / std::log2(b));
        EXECUTE_NEXT;
    }
    INSTRUCTION(EModR)
    --sp;
    sp->d = detail::euclideanModulo(sp->d, sp[1].d);
    EXECUTE_NEXT;
    INSTRUCTION(Floor)
    sp->i = detail::floorToInt(sp->d);
    EXECUTE_NEXT;
    INSTRUCTION(Ceil)
    sp->i = detail::ceilToInt(sp->d);
    EXECUTE_NEXT;
    INSTRUCTION(Sin)
    sp->d = std::sin(sp->d);
    EXECUTE_NEXT;
    INSTRUCTION(Cos)
    sp->d = std::cos(sp->d);
    EXECUTE_NEXT;
    INSTRUCTION(EqI)
    --sp;
    sp->i = sp->i == sp[1].i;
    EXECUTE_NEXT;
    INSTRUCTION(NeI)
    --sp;
    sp->i = sp->i != sp[1].i;
    EXECUTE_NEXT;
    INSTRUCTION(LtI)
    --sp;
    sp->i = sp->i < sp[1].i;
    EXECUTE_NEXT;
    INSTRUCTION(LeI)
    --sp;
    sp->i = sp->i <= sp[1].i;
    EXECUTE_NEXT;
    INSTRUCTION(GtI)
    --sp;
    sp->i = sp->i > sp[1].i;
    EXECUTE_NEXT;
    INSTRUCTION(GeI)
    --sp;
    sp->i = sp->i >= sp[1].i;
    EXECUTE_NEXT;
    INSTRUCTION(EqR)
    --sp;
    sp->i = sp->d == sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(NeR)
    --sp;
    sp->i = sp->d != sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(LtR)
    --sp;
    sp->i = sp->d < sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(LeR)
    --sp;
    sp->i = sp->d <= sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(GtR)
    --sp;
    sp->i = sp->d > sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(GeR)
    --sp;
    sp->i = sp->d >= sp[1].d;
    EXECUTE_NEXT;
    INSTRUCTION(AtLeastOne)
    INSTRUCTION(AtMostOne)
    INSTRUCTION(ExactlyOne) {
        uint64_t count = 0;
        for (uint32_t k = 0; k < pc->a; ++k) {
            count += (sp[-static_cast<int64_t>(k)].i != 0);
        }
        sp -= pc->a - 1;
        sp->i = (pc->op == Op::AtLeastOne) ? (count >= 1) : ((pc->op == Op::AtMostOne) ? (count <= 1) : (count == 1));
        EXECUTE_NEXT;
    }
    INSTRUCTION(VarEqConst)
    (++sp)->i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) == pc->imm.i;
    EXECUTE_NEXT;
    INSTRUCTION(VarNeConst)
    (++sp)->i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) != pc->imm.i;
    EXECUTE_NEXT;
    INSTRUCTION(VarLtConst)
    (++sp)->i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) < pc->imm.i;
    EXECUTE_NEXT;
    INSTRUCTION(VarLeConst)
    (++sp)->i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i;
    EXECUTE_NEXT;
    INSTRUCTION(VarGtConst)
    (++sp)->i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) > pc->imm.i;
    EXECUTE_NEXT;
    INSTRUCTION(VarGeConst)
    (++sp)->i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i;
    EXECUTE_NEXT;
    INSTRUCTION(LoadVarReal)
    (++sp)->d = static_cast<double>(static_cast<int64_t>(((words[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i)));
    EXECUTE_NEXT;
    INSTRUCTION(Square)
    sp->d = sp->d * sp->d;
    EXECUTE_NEXT;
    INSTRUCTION(AddIImm)
    if (int64_t r; __builtin_add_overflow(sp->i, pc->imm.i, &r)) {
        detail::throwOverflow("+", sp->i, pc->imm.i);
    } else {
        sp->i = r;
    }
    EXECUTE_NEXT;
    INSTRUCTION(SubIImm)
    if (int64_t r; __builtin_sub_overflow(sp->i, pc->imm.i, &r)) {
        detail::throwOverflow("-", sp->i, pc->imm.i);
    } else {
        sp->i = r;
    }
    EXECUTE_NEXT;
    INSTRUCTION(MulIImm)
    if (int64_t r; __builtin_mul_overflow(sp->i, pc->imm.i, &r)) {
        detail::throwOverflow("*", sp->i, pc->imm.i);
    } else {
        sp->i = r;
    }
    EXECUTE_NEXT;
    INSTRUCTION(RSubIImm)
    if (int64_t r; __builtin_sub_overflow(pc->imm.i, sp->i, &r)) {
        detail::throwOverflow("-", pc->imm.i, sp->i);
    } else {
        sp->i = r;
    }
    EXECUTE_NEXT;
    INSTRUCTION(AddRImm)
    sp->d = sp->d + pc->imm.d;
    EXECUTE_NEXT;
    INSTRUCTION(SubRImm)
    sp->d = sp->d - pc->imm.d;
    EXECUTE_NEXT;
    INSTRUCTION(MulRImm)
    sp->d = sp->d * pc->imm.d;
    EXECUTE_NEXT;
    INSTRUCTION(DivRImm)
    sp->d = sp->d / pc->imm.d;
    EXECUTE_NEXT;
    INSTRUCTION(RSubRImm)
    sp->d = pc->imm.d - sp->d;
    EXECUTE_NEXT;
    INSTRUCTION(RDivRImm)
    sp->d = pc->imm.d / sp->d;
    EXECUTE_NEXT;
    INSTRUCTION(VarEqConstJF)
    if (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) == pc->imm.i) {
        EXECUTE_NEXT;
    }
    (++sp)->i = 0;
    pc += pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarNeConstJF)
    if (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) != pc->imm.i) {
        EXECUTE_NEXT;
    }
    (++sp)->i = 0;
    pc += pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarLtConstJF)
    if (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) < pc->imm.i) {
        EXECUTE_NEXT;
    }
    (++sp)->i = 0;
    pc += pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarLeConstJF)
    if (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i) {
        EXECUTE_NEXT;
    }
    (++sp)->i = 0;
    pc += pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarGtConstJF)
    if (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) > pc->imm.i) {
        EXECUTE_NEXT;
    }
    (++sp)->i = 0;
    pc += pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarGeConstJF)
    if (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i) {
        EXECUTE_NEXT;
    }
    (++sp)->i = 0;
    pc += pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarEqConstJFPop)
    pc += (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) == pc->imm.i) ? 1 : pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarNeConstJFPop)
    pc += (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) != pc->imm.i) ? 1 : pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarLtConstJFPop)
    pc += (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) < pc->imm.i) ? 1 : pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarLeConstJFPop)
    pc += (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i) ? 1 : pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarGtConstJFPop)
    pc += (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) > pc->imm.i) ? 1 : pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(VarGeConstJFPop)
    pc += (static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i) ? 1 : pc->offset;
    EXECUTE_CURRENT;
    INSTRUCTION(LoadVarRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0].i = static_cast<int64_t>(((words[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i));
    return;
    INSTRUCTION(LoadUnpackedRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0] = ctx.unpackedValues[pc->a];
    return;
    INSTRUCTION(VarEqConstRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0].i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) == pc->imm.i;
    return;
    INSTRUCTION(VarNeConstRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0].i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) != pc->imm.i;
    return;
    INSTRUCTION(VarLtConstRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0].i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) < pc->imm.i;
    return;
    INSTRUCTION(VarLeConstRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0].i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) <= pc->imm.i;
    return;
    INSTRUCTION(VarGtConstRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0].i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) > pc->imm.i;
    return;
    INSTRUCTION(VarGeConstRet)
    STORM_LOG_ASSERT(sp + 1 == stack.data(), "Unexpected stack state after evaluation.");
    stack[0].i = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask) >= pc->imm.i;
    return;
    INSTRUCTION(Ret)
    STORM_LOG_ASSERT(sp == stack.data(), "Unexpected stack state after evaluation.");
    return;
    DISPATCH_END
}
#if STORM_COMPILED_EXPRESSIONS_THREADED_DISPATCH
#pragma GCC diagnostic pop
#endif

#undef INSTRUCTION
#undef EXECUTE_CURRENT
#undef EXECUTE_NEXT
#undef DISPATCH_BEGIN
#undef DISPATCH_END

// The exact interpreter is implemented in the cpp file (performance is less critical there).
template<>
void CompiledExpressionEvaluator<ExactArithmetic>::run(uint32_t start, EvaluationContext<ExactArithmetic> const& ctx);

}  // namespace storm::storage::sparse::compiledexpressions
