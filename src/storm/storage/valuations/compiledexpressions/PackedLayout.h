#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "storm/expressions/Variable.h"
#include "storm/storage/valuations/ValuationDescription.h"

namespace storm::expressions {
class ExpressionManager;
}

namespace storm::storage::sparse::compiledexpressions {

/*!
 * Describes where and how the value of a variable is stored within a bit-packed valuation.
 * A valuation is accessed as a sequence of 64-bit words. The first bit of the valuation is the least significant bit of the first word.
 */
struct PackedVariable {
    enum class Encoding : uint8_t {
        Bool,         // false iff all stored bits are zero
        UnsignedInt,  // value = (stored bits as unsigned integer) + offset
        SignedInt,    // value = (stored bits in two's complement) + offset
        Double,       // IEEE 754 double (64 bit)
        // The following encodings can only be accessed with ExactArithmetic
        WideUnsignedInt,  // like UnsignedInt but with more than 64 bits
        WideSignedInt,    // like SignedInt but with more than 64 bits
        Rational          // signed numerator (first half of the bits) and unsigned denominator (second half)
    };

    storm::expressions::Variable variable;
    Encoding encoding{Encoding::Bool};
    int64_t offset{0};           // only for integer encodings
    int64_t lower{0};            // smallest value (integer encodings) that is allowed (if declared) or representable
    int64_t upper{0};            // largest value (integer encodings) that is allowed (if declared) or representable. Capped at the largest 64-bit integer.
    bool mayExceedInt64{false};  // true if there are stored bits that represent an integer which does not fit into int64_t
    std::optional<uint32_t> presenceBit;  // only for optional variables: position of the bit that tells whether the variable has a value

    uint32_t bitOffset{0};
    uint32_t bitWidth{0};
    // Derived data for fast access
    uint32_t word{0};       // index of the 64-bit word holding the least significant bit
    uint32_t shift{0};      // bit position within that word
    uint64_t mask{0};       // (1 << bitWidth) - 1
    bool straddles{false};  // true if the variable spans two 64-bit words

    std::string const& name() const {
        return variable.getName();
    }

    inline uint64_t readRaw(uint64_t const* words) const {
        uint64_t v = words[word] >> shift;
        if (straddles) {
            v |= words[word + 1] << (64 - shift);
        }
        return v & mask;
    }

    inline void writeRaw(uint64_t* words, uint64_t raw) const {
        words[word] = (words[word] & ~(mask << shift)) | (raw << shift);
        if (straddles) {
            uint64_t const highMask = mask >> (64 - shift);
            words[word + 1] = (words[word + 1] & ~highMask) | (raw >> (64 - shift));
        }
    }

    /// Reads the value of a Bool or UnsignedInt variable. Must not be called for other encodings.
    inline int64_t read(uint64_t const* words) const {
        return static_cast<int64_t>(readRaw(words) + static_cast<uint64_t>(offset));
    }

    /// Writes the value of a Bool or UnsignedInt variable. The caller must make sure that the value is within [lower, upper].
    inline void write(uint64_t* words, int64_t value) const {
        writeRaw(words, static_cast<uint64_t>(value) - static_cast<uint64_t>(offset));
    }

    /// True if the variable has more than 64 bits. Such variables can not be accessed with the read and write methods of this class.
    bool isWide() const {
        return encoding == Encoding::WideUnsignedInt || encoding == Encoding::WideSignedInt || encoding == Encoding::Rational;
    }

    inline bool inBounds(int64_t value) const {
        return value >= lower && value <= upper;
    }
};

/*!
 * The layout of all variables of a class of valuations (as described by a UMB compliant ValuationClassDescription).
 * Strings and intervals can not be used in compiled expressions. Such variables are listed separately, see getUnsupportedVariables().
 */
class PackedLayout {
   public:
    /*!
     * @param manager provides the expression variables (matched by name). Variables of the description that are not declared in the manager are skipped.
     */
    PackedLayout(ValuationClassDescription const& description, storm::expressions::ExpressionManager const& manager);

    std::vector<PackedVariable> const& getVariables() const {
        return variables;
    }
    PackedVariable const& getVariable(uint64_t index) const {
        return variables[index];
    }

    /// Returns the index of the given variable (in getVariables()) or std::nullopt if there is no such variable.
    std::optional<uint64_t> getVariableIndex(storm::expressions::Variable const& variable) const;

    /// Variables that are part of the description but can not be accessed by compiled expressions.
    std::vector<storm::expressions::Variable> const& getUnsupportedVariables() const {
        return unsupportedVariables;
    }

    uint64_t getNumberOfBits() const {
        return numberOfBits;
    }
    /// The number of 64-bit words covered by a valuation (at least one). Buffers should have one additional word.
    uint64_t getNumberOfWords() const {
        return numberOfWords;
    }
    uint64_t getNumberOfBytes() const {
        return numberOfBytes;
    }

    ValuationClassDescription const& getDescription() const {
        return description;
    }

    /// Only for layouts where all variables have Bool or UnsignedInt encoding.
    std::string toString(uint64_t const* words) const;

   private:
    ValuationClassDescription description;
    std::vector<PackedVariable> variables;
    std::vector<storm::expressions::Variable> unsupportedVariables;
    std::unordered_map<uint64_t, uint64_t> variableIndexLookup;  // expression-variable index -> index in variables
    uint64_t numberOfBits{0};
    uint64_t numberOfWords{0};
    uint64_t numberOfBytes{0};
};

}  // namespace storm::storage::sparse::compiledexpressions
