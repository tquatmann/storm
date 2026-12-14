#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "storm/expressions/Variable.h"
#include "storm/storage/valuations/ValuationDescription.h"

namespace storm::jani {
class Model;
class Automaton;
}  // namespace storm::jani

namespace storm::builder::janisparse {

/*!
 * A (non-transient) state variable as it is stored in a bit-packed state.
 * The stored bits hold (value - lower), i.e., every variable is stored as an unsigned integer with an offset.
 * This is exactly the UMB encoding "uint with offset" (and "bool") used by storm::storage::sparse::ValuationsStorage,
 * so that a packed state can be copied byte-wise into a ValuationsStorage.
 */
struct PackedVariable {
    enum class Kind : uint8_t { Bool, Int, Location };

    storm::expressions::Variable variable;  // For location variables, this is the automaton's location expression variable.
    std::string name;
    Kind kind;
    int64_t lower;  // smallest representable value
    int64_t upper;  // largest representable value
    bool hasDeclaredBounds;  // false for (partially) unbounded integer variables whose range is only limited by the reserved bits
    uint32_t bitOffset;
    uint32_t bitWidth;

    // Derived data for fast access
    uint32_t word;   // index of the 64-bit word holding the least significant bit
    uint32_t shift;  // bit position within that word
    uint64_t mask;   // (1 << bitWidth) - 1
    bool straddles;  // true if the variable spans two 64-bit words

    inline uint64_t readRaw(uint64_t const* state) const {
        uint64_t v = state[word] >> shift;
        if (straddles) {
            v |= state[word + 1] << (64 - shift);
        }
        return v & mask;
    }

    inline int64_t read(uint64_t const* state) const {
        return static_cast<int64_t>(readRaw(state) + static_cast<uint64_t>(lower));
    }

    inline void writeRaw(uint64_t* state, uint64_t raw) const {
        state[word] = (state[word] & ~(mask << shift)) | (raw << shift);
        if (straddles) {
            uint64_t const highMask = mask >> (64 - shift);
            state[word + 1] = (state[word + 1] & ~highMask) | (raw >> (64 - shift));
        }
    }

    /// Writes the given value. The caller must make sure that the value is within [lower, upper].
    inline void write(uint64_t* state, int64_t value) const {
        writeRaw(state, static_cast<uint64_t>(value) - static_cast<uint64_t>(lower));
    }

    inline bool inBounds(int64_t value) const {
        return value >= lower && value <= upper;
    }
};

/*!
 * Describes how states are represented as a sequence of 64-bit words.
 * The layout is derived from a storm::storage::sparse::ValuationClassDescription (as used by storm::storage::sparse::ValuationsStorage)
 * so that the first getNumberOfBytes() bytes of a packed state are a valid valuation in the sense of ValuationsStorage (on little-endian machines).
 */
class StateLayout {
   public:
    /*!
     * Creates the layout for the given (preprocessed, flat) model.
     * @param automata The automata in the order in which they are put in parallel.
     * @param reservedBitsForUnboundedVariables The number of bits used to store integer variables without (some) bound.
     * @param outOfBoundsBit If set, a boolean variable is added that marks the special out-of-bounds state.
     */
    StateLayout(storm::jani::Model const& model, std::vector<std::reference_wrapper<storm::jani::Automaton const>> const& automata,
                uint64_t reservedBitsForUnboundedVariables, bool outOfBoundsBit);

    std::vector<PackedVariable> const& getVariables() const {
        return variables;
    }
    PackedVariable const& getVariable(uint64_t index) const {
        return variables[index];
    }

    /// Returns the index of the given state variable (in getVariables()) or std::nullopt if it is not a state variable (e.g. transient).
    std::optional<uint64_t> getVariableIndex(storm::expressions::Variable const& variable) const;

    /// Index (in getVariables()) of the location variable of the i-th automaton.
    uint64_t getLocationVariableIndex(uint64_t automatonIndex) const {
        return locationVariableIndices[automatonIndex];
    }

    std::optional<uint64_t> getOutOfBoundsVariableIndex() const {
        return outOfBoundsVariableIndex;
    }

    uint64_t getNumberOfBits() const {
        return numberOfBits;
    }
    uint64_t getNumberOfWords() const {
        return numberOfWords;
    }
    uint64_t getNumberOfBytes() const {
        return numberOfBytes;
    }

    /// The UMB-compliant description of a packed state.
    storm::storage::sparse::ValuationClassDescription const& getValuationDescription() const {
        return description;
    }

    std::string toString(uint64_t const* state) const;

   private:
    void addVariable(PackedVariable&& var);

    std::vector<PackedVariable> variables;
    std::unordered_map<uint64_t, uint64_t> variableIndexLookup;  // expression-variable index -> index in variables
    std::vector<uint64_t> locationVariableIndices;
    std::optional<uint64_t> outOfBoundsVariableIndex;
    storm::storage::sparse::ValuationClassDescription description;
    uint64_t numberOfBits{0};
    uint64_t numberOfWords{0};
    uint64_t numberOfBytes{0};
};

}  // namespace storm::builder::janisparse
