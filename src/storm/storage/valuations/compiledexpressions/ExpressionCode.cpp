#include "storm/storage/valuations/compiledexpressions/ExpressionCode.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <sstream>
#include <type_traits>

#include "storm/storage/valuations/compiledexpressions/PackedLayout.h"

namespace storm::storage::sparse::compiledexpressions {

void throwEvaluationError(std::string const& message) {
    // Do not log an error: it is fine if (constant) subexpressions that are never evaluated during the exploration are erroneous.
    throw storm::exceptions::WrongFormatException() << "Error while evaluating an expression: " << message;
}

namespace detail {
void throwOverflow(char const* op, int64_t a, int64_t b) {
    std::stringstream ss;
    ss << "Integer overflow while computing " << a << " " << op << " " << b
       << ". Consider the pedantic (exact) mode, which uses arbitrary precision arithmetic.";
    throwEvaluationError(ss.str());
}
void throwMissingValue(std::string const& variableName) {
    throwEvaluationError("The optional variable '" + variableName + "' has no value.");
}
void throwNotIntegral(double value) {
    std::stringstream ss;
    ss.precision(std::numeric_limits<double>::max_digits10);
    ss << "The real value " << value << " is used where an integer is required but it is not integral.";
    throwEvaluationError(ss.str());
}
void throwExceedsInt64() {
    throwEvaluationError(
        "The value of a variable exceeds the range of 64-bit integers. Consider the pedantic (exact) mode, which uses arbitrary precision arithmetic.");
}
}  // namespace detail

namespace {
template<typename RationalType>
double toNearestDoubleHelper(RationalType const& value) {
    double const approximation = storm::utility::convertNumber<double>(value);
    if constexpr (std::is_same_v<RationalType, storm::GmpRationalNumber>) {
        if (!std::isfinite(approximation)) {
            return approximation;
        }
        // The approximation is obtained by truncation, i.e., the value lies between the approximation and the next double that is further away from zero.
        RationalType const lower(approximation);  // exact
        if (lower == value) {
            return approximation;
        }
        double const next = std::nextafter(approximation, value < 0 ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity());
        if (!std::isfinite(next)) {
            return approximation;
        }
        RationalType const middle = (lower + RationalType(next)) / 2;
        int const comparison = value < 0 ? cmp(middle, value) : cmp(value, middle);
        // In case of a tie, choose the double whose last bit is zero
        bool const roundAway = comparison > 0 || (comparison == 0 && (std::bit_cast<uint64_t>(approximation) & 1) != 0);
        return roundAway ? next : approximation;
    } else {
        return approximation;
    }
}
}  // namespace

double toNearestDouble(storm::RationalNumber const& value) {
    return toNearestDoubleHelper(value);
}

bool ExactArithmetic::fitsInt64(Value const& v) {
    static storm::RationalNumber const minInt64(rationalFromInt(std::numeric_limits<int64_t>::min()));
    static storm::RationalNumber const maxInt64(rationalFromInt(std::numeric_limits<int64_t>::max()));
    return storm::utility::isInteger(v) && v >= minInt64 && v <= maxInt64;
}

int64_t ExactArithmetic::toInt(Value const& v) {
    if (!fitsInt64(v)) {
        std::stringstream ss;
        if (storm::utility::isInteger(v)) {
            ss << "The integer value " << v << " exceeds the range of 64-bit integers.";
        } else {
            ss << "The value " << v << " is used where an integer is required but it is not integral.";
        }
        throwEvaluationError(ss.str());
    }
    return storm::utility::convertNumber<int64_t>(v);
}

// ----------------------------------------------------------------------------------------------------------------
// Exact interpreter
// ----------------------------------------------------------------------------------------------------------------

namespace {
using Q = storm::RationalNumber;

using Z = storm::NumberTraits<storm::RationalNumber>::IntegerType;

/// Reads an integer of arbitrary size
Z readInteger(uint64_t const* words, uint64_t bitOffset, uint64_t bitWidth, bool isSigned) {
    static Z const twoTo32 = storm::utility::pow<Z>(Z(2), 32);
    Z result(0);
    Z weight(1);
    uint64_t lastBit = 0;
    for (uint64_t i = 0; i < bitWidth; i += 32) {
        uint64_t const bits = std::min<uint64_t>(32, bitWidth - i);
        uint64_t const position = bitOffset + i;
        uint64_t chunk = words[position / 64] >> (position % 64);
        if (position % 64 + bits > 64) {
            chunk |= words[position / 64 + 1] << (64 - position % 64);
        }
        chunk &= (uint64_t(1) << bits) - 1;
        lastBit = chunk >> (bits - 1);
        result += weight * storm::utility::convertNumber<Z>(chunk);
        weight *= (bits == 32) ? twoTo32 : storm::utility::pow<Z>(Z(2), bits);
    }
    if (isSigned && lastBit != 0) {
        result -= weight;  // two's complement
    }
    return result;
}

Q readWide(uint64_t const* words, uint64_t bitOffset, uint64_t bitWidth, PackedVariable::Encoding encoding) {
    if (encoding == PackedVariable::Encoding::Rational) {
        uint64_t const half = bitWidth / 2;
        Z const denominator = readInteger(words, bitOffset + half, half, false);
        if (carl::isZero(denominator)) {
            throwEvaluationError("Invalid rational number with denominator zero.");
        }
        return Q(readInteger(words, bitOffset, half, true)) / Q(denominator);
    }
    return Q(readInteger(words, bitOffset, bitWidth, encoding == PackedVariable::Encoding::WideSignedInt));
}

Q exactEuclideanModulo(Q const& a, Q const& b) {
    if (carl::isZero(b)) {
        throwEvaluationError("Modulo by zero.");
    }
    Q const absB = b < Q(0) ? Q(-b) : b;
    return a - absB * storm::utility::floor<Q>(a / absB);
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
void CompiledExpressionEvaluator<ExactArithmetic>::run(uint32_t start, EvaluationContext<ExactArithmetic> const& ctx) {
    Instruction const* const code = expressionCode->instructions.data();
    Instruction const* pc = code + start;
    Value* sp = stack.data() - 1;
    uint64_t const* const words = ctx.words;
    auto boolValue = [](bool b) { return b ? storm::utility::one<Q>() : storm::utility::zero<Q>(); };
    while (true) {
        switch (pc->op) {
            case Op::PushInt:
                *(++sp) = rationalFromInt(pc->imm.i);
                break;
            case Op::PushReal:
                *(++sp) = expressionCode->realPool[pc->a];
                break;
            case Op::LoadVar:
                *(++sp) = rationalFromInt(static_cast<int64_t>(((words[pc->a] >> pc->shift) & pc->mask) + static_cast<uint64_t>(pc->imm.i)));
                break;
            case Op::LoadVarStraddle: {
                uint64_t raw = (words[pc->a] >> pc->shift) | (words[pc->a + 1] << (64 - pc->shift));
                *(++sp) = rationalFromInt(static_cast<int64_t>((raw & pc->mask) + static_cast<uint64_t>(pc->imm.i)));
                break;
            }
            case Op::LoadUnpacked:
                *(++sp) = ctx.unpackedValues[pc->a];
                break;
            case Op::LoadVarChecked: {
                uint64_t const bits = detail::readBits(*pc, words);
                *(++sp) = storm::utility::convertNumber<Q>(bits) + rationalFromInt(pc->imm.i);
                break;
            }
            case Op::LoadVarSigned:
                *(++sp) = rationalFromInt(detail::readSignedBits(*pc, words)) + rationalFromInt(pc->imm.i);
                break;
            case Op::LoadVarDouble: {
                double const value = std::bit_cast<double>(detail::readBits(*pc, words));
                if (!std::isfinite(value)) {
                    throwEvaluationError("Infinite or undefined floating point values have no exact representation.");
                }
                *(++sp) = storm::utility::convertNumber<Q>(value);
                break;
            }
            case Op::LoadVarWide:
                *(++sp) = readWide(words, pc->a, pc->mask, static_cast<PackedVariable::Encoding>(pc->shift)) + rationalFromInt(pc->imm.i);
                break;
            case Op::RequirePresent:
                if (((words[pc->a] >> pc->shift) & 1) == 0) {
                    detail::throwMissingValue(expressionCode->optionalVariableNames[pc->imm.i]);
                }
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
            case Op::PowI:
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
                int64_t const raw = static_cast<int64_t>((words[pc->a] >> pc->shift) & pc->mask);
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
            case Op::LoadUnpackedRet:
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

}  // namespace storm::storage::sparse::compiledexpressions
