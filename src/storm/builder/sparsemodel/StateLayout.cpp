#include "storm/builder/sparsemodel/StateLayout.h"

#include <string>
#include <tuple>

#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/storage/valuations/ValuationDescriptionBuilder.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

namespace {
// Determines the range of values that is stored for an integer variable (mirrors the behavior of the legacy builder for unbounded variables).
std::pair<int64_t, int64_t> getIntegerRange(std::optional<int64_t> lower, std::optional<int64_t> upper, uint64_t reservedBits, std::string const& name) {
    if (lower && upper) {
        STORM_LOG_THROW(*lower <= *upper, storm::exceptions::WrongFormatException,
                        "Lower bound " << *lower << " of variable '" << name << "' is above its upper bound " << *upper << ".");
        return {*lower, *upper};
    }
    int64_t const largestOffset = static_cast<int64_t>((uint64_t(1) << reservedBits) - 1);
    int64_t result;
    if (lower) {
        STORM_LOG_THROW(!__builtin_add_overflow(*lower, largestOffset, &result), storm::exceptions::InvalidArgumentException,
                        "The range of variable '" << name << "' exceeds 64-bit integers. Reduce the number of bits reserved for unbounded variables.");
        return {*lower, result};
    } else if (upper) {
        STORM_LOG_THROW(!__builtin_sub_overflow(*upper, largestOffset, &result), storm::exceptions::InvalidArgumentException,
                        "The range of variable '" << name << "' exceeds 64-bit integers. Reduce the number of bits reserved for unbounded variables.");
        return {result, *upper};
    } else {
        return {-(int64_t(1) << (reservedBits - 1)), (int64_t(1) << (reservedBits - 1)) - 1};
    }
}
}  // namespace

StateLayoutBuilder::StateLayoutBuilder(storm::expressions::ExpressionManager& manager, uint64_t reservedBitsForUnboundedVariables)
    : manager(manager), reservedBits(reservedBitsForUnboundedVariables) {
    STORM_LOG_THROW(reservedBits >= 1 && reservedBits <= 63, storm::exceptions::InvalidArgumentException,
                    "The number of bits reserved for unbounded integer variables must be in [1,63], got " << reservedBits << ".");
}

void StateLayoutBuilder::addOutOfBoundsVariable() {
    std::string name = "_OutOfBoundsBit";
    while (manager.hasVariable(name)) {
        name += "_";
    }
    outOfBounds = Entry{manager.declareBooleanVariable(name), 0, 1, true, false};
}

void StateLayoutBuilder::addLocationVariable(storm::expressions::Variable const& variable, uint64_t numberOfLocations) {
    locations.push_back(Entry{variable, 0, static_cast<int64_t>(numberOfLocations) - 1, true, true});
}

void StateLayoutBuilder::addBooleanVariable(storm::expressions::Variable const& variable, bool observable) {
    booleans.push_back(Entry{variable, 0, 1, true, observable});
}

void StateLayoutBuilder::addIntegerVariable(storm::expressions::Variable const& variable, std::optional<int64_t> lower, std::optional<int64_t> upper,
                                            bool observable) {
    auto const [lowest, highest] = getIntegerRange(lower, upper, reservedBits, variable.getName());
    integers.push_back(Entry{variable, lowest, highest, lower.has_value() && upper.has_value(), observable});
}

StateLayout StateLayoutBuilder::build() const {
    storm::storage::sparse::ValuationDescriptionBuilder descriptionBuilder(manager.getSharedPointer());
    std::vector<uint64_t> locationVariableIndices;
    std::vector<bool> declaredBounds, observable;
    auto registerEntry = [&declaredBounds, &observable](Entry const& entry) {
        declaredBounds.push_back(entry.hasDeclaredBounds);
        observable.push_back(entry.observable);
    };
    if (outOfBounds) {
        descriptionBuilder.addBooleanVariable(outOfBounds->variable);
        registerEntry(*outOfBounds);
    }
    for (auto const& entry : locations) {
        locationVariableIndices.push_back(declaredBounds.size());
        descriptionBuilder.addIntegerVariable(entry.variable, entry.lower, entry.upper);
        registerEntry(entry);
    }
    for (auto const& entry : booleans) {
        descriptionBuilder.addBooleanVariable(entry.variable);
        registerEntry(entry);
    }
    for (auto const& entry : integers) {
        descriptionBuilder.addIntegerVariable(entry.variable, entry.lower, entry.upper);
        registerEntry(entry);
    }
    StateLayout result(descriptionBuilder.buildClassDescription(), manager);
    STORM_LOG_ASSERT(result.getVariables().size() == declaredBounds.size(), "Unexpected number of state variables.");
    result.locationVariableIndices = std::move(locationVariableIndices);
    result.declaredBounds = std::move(declaredBounds);
    result.observable = std::move(observable);
    if (outOfBounds) {
        result.outOfBoundsVariableIndex = 0;
    }
    return result;
}

}  // namespace storm::builder::sparsemodel
