#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "storm/expressions/Variable.h"
#include "storm/storage/valuations/compiledexpressions/PackedLayout.h"

namespace storm::expressions {
class ExpressionManager;
}

namespace storm::builder::sparsemodel {

using storm::storage::sparse::compiledexpressions::PackedVariable;

/*!
 * Describes how states are represented as a sequence of 64-bit words.
 * All variables are stored as Booleans or as unsigned integers with an offset (which is the lower bound of the variable).
 * The first getNumberOfBytes() bytes of a packed state are a valuation as used by storm::storage::sparse::ValuationsStorage (on little-endian machines).
 */
class StateLayout : public storm::storage::sparse::compiledexpressions::PackedLayout {
   public:
    /// Index (in getVariables()) of the i-th location variable (in the order in which they were added).
    uint64_t getLocationVariableIndex(uint64_t i) const {
        return locationVariableIndices[i];
    }

    /// Index (in getVariables()) of the variable that marks the special out-of-bounds state.
    std::optional<uint64_t> getOutOfBoundsVariableIndex() const {
        return outOfBoundsVariableIndex;
    }

    /// False for (partially) unbounded integer variables whose range is only limited by the reserved bits
    bool hasDeclaredBounds(uint64_t variableIndex) const {
        return declaredBounds[variableIndex];
    }

    /// True iff the value of the variable can be observed. Only relevant for partially observable models.
    bool isObservable(uint64_t variableIndex) const {
        return observable[variableIndex];
    }

   private:
    friend class StateLayoutBuilder;
    using PackedLayout::PackedLayout;
    std::vector<uint64_t> locationVariableIndices;
    std::optional<uint64_t> outOfBoundsVariableIndex;
    std::vector<bool> declaredBounds, observable;
};

/*!
 * Collects the state variables of a model and creates the corresponding layout. The variables are ordered as follows: out-of-bounds bit, locations,
 * Boolean variables, integer variables. Within these categories, the order is given by the order in which the variables are added.
 */
class StateLayoutBuilder {
   public:
    /*!
     * @param reservedBitsForUnboundedVariables The number of bits used to store integer variables without (some) bound.
     */
    StateLayoutBuilder(storm::expressions::ExpressionManager& manager, uint64_t reservedBitsForUnboundedVariables);

    /// Declares a fresh Boolean variable that marks the special out-of-bounds state.
    void addOutOfBoundsVariable();
    void addLocationVariable(storm::expressions::Variable const& variable, uint64_t numberOfLocations);
    void addBooleanVariable(storm::expressions::Variable const& variable, bool observable = true);
    void addIntegerVariable(storm::expressions::Variable const& variable, std::optional<int64_t> lower, std::optional<int64_t> upper, bool observable = true);

    StateLayout build() const;

   private:
    struct Entry {
        storm::expressions::Variable variable;
        int64_t lower, upper;
        bool hasDeclaredBounds;
        bool observable;
    };
    storm::expressions::ExpressionManager& manager;
    uint64_t reservedBits;
    std::optional<Entry> outOfBounds;
    std::vector<Entry> locations, booleans, integers;
};

}  // namespace storm::builder::sparsemodel
