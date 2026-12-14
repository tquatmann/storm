#include "storm/builder/janisparse/StateLayout.h"

#include <sstream>

#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/expressions/ExpressionManager.h"
#include "storm/languages/jani/Automaton.h"
#include "storm/languages/jani/Model.h"
#include "storm/storage/valuations/ValuationDescriptionBuilder.h"
#include "storm/utility/macros.h"

namespace storm::builder::janisparse {

namespace {

// Determines the range of values that is stored for an integer variable (mirrors the behavior of the old builder for unbounded variables).
std::pair<int64_t, int64_t> getIntegerRange(std::optional<int64_t> lower, std::optional<int64_t> upper, uint64_t reservedBits) {
    STORM_LOG_THROW(reservedBits >= 1 && reservedBits <= 63, storm::exceptions::InvalidArgumentException,
                    "The number of bits reserved for unbounded integer variables must be in [1,63], got " << reservedBits << ".");
    if (lower && upper) {
        STORM_LOG_THROW(*lower <= *upper, storm::exceptions::WrongFormatException, "Lower bound " << *lower << " is above upper bound " << *upper << ".");
        return {*lower, *upper};
    } else if (lower) {
        return {*lower, *lower + ((int64_t(1) << reservedBits) - 1)};
    } else if (upper) {
        return {*upper - ((int64_t(1) << reservedBits) - 1), *upper};
    } else {
        return {-(int64_t(1) << (reservedBits - 1)), (int64_t(1) << (reservedBits - 1)) - 1};
    }
}

}  // namespace

StateLayout::StateLayout(storm::jani::Model const& model, std::vector<std::reference_wrapper<storm::jani::Automaton const>> const& automata,
                         uint64_t reservedBitsForUnboundedVariables, bool outOfBoundsBit) {
    auto& manager = model.getManager();
    auto addVariableSet = [&](storm::jani::VariableSet const& variableSet, std::vector<PackedVariable>& bools, std::vector<PackedVariable>& ints,
                              std::string const& scope) {
        for (auto const& variable : variableSet) {
            if (variable.isTransient()) {
                continue;
            }
            auto const& type = variable.getType();
            STORM_LOG_THROW(type.isBasicType() || type.isBoundedType(), storm::exceptions::WrongFormatException,
                            "Variable '" << variable.getName() << "' " << scope << " has unsupported type " << type.getStringRepresentation() << ".");
            bool const isBool = type.isBasicType() && type.asBasicType().isBooleanType();
            bool const isInt = (type.isBasicType() && type.asBasicType().isIntegerType()) || (type.isBoundedType() && type.asBoundedType().isIntegerType());
            STORM_LOG_THROW(isBool || isInt, storm::exceptions::InvalidArgumentException,
                            "Cannot build model from JANI model that contains the non-transient real variable '" << variable.getName() << "' " << scope << ".");
            PackedVariable pv;
            pv.variable = variable.getExpressionVariable();
            pv.name = variable.getName();
            if (isBool) {
                pv.kind = PackedVariable::Kind::Bool;
                pv.lower = 0;
                pv.upper = 1;
                pv.hasDeclaredBounds = true;
                bools.push_back(std::move(pv));
            } else {
                std::optional<int64_t> lower, upper;
                if (type.isBoundedType()) {
                    auto const& bt = type.asBoundedType();
                    if (bt.hasLowerBound()) {
                        lower = bt.getLowerBound().evaluateAsInt();
                    }
                    if (bt.hasUpperBound()) {
                        upper = bt.getUpperBound().evaluateAsInt();
                    }
                }
                pv.kind = PackedVariable::Kind::Int;
                pv.hasDeclaredBounds = lower.has_value() && upper.has_value();
                std::tie(pv.lower, pv.upper) = getIntegerRange(lower, upper, reservedBitsForUnboundedVariables);
                ints.push_back(std::move(pv));
            }
        }
    };

    // Same variable order as the old builder: out-of-bounds bit, locations, booleans, integers.
    std::vector<PackedVariable> locations, bools, ints;
    addVariableSet(model.getGlobalVariables(), bools, ints, "(global)");
    for (auto const& automatonRef : automata) {
        auto const& automaton = automatonRef.get();
        PackedVariable pv;
        pv.variable = automaton.getLocationExpressionVariable();
        pv.name = pv.variable.getName();
        pv.kind = PackedVariable::Kind::Location;
        pv.lower = 0;
        pv.upper = static_cast<int64_t>(automaton.getNumberOfLocations()) - 1;
        pv.hasDeclaredBounds = true;
        locations.push_back(std::move(pv));
        addVariableSet(automaton.getVariables(), bools, ints, "(in automaton '" + automaton.getName() + "')");
    }

    storm::storage::sparse::ValuationDescriptionBuilder builder(manager.getSharedPointer());
    if (outOfBoundsBit) {
        std::string name = "_OutOfBoundsBit";
        while (manager.hasVariable(name)) {
            name += "_";
        }
        PackedVariable pv;
        pv.variable = manager.declareBooleanVariable(name);
        pv.name = name;
        pv.kind = PackedVariable::Kind::Bool;
        pv.lower = 0;
        pv.upper = 1;
        pv.hasDeclaredBounds = true;
        outOfBoundsVariableIndex = variables.size();
        addVariable(std::move(pv));
    }
    for (auto& v : locations) {
        locationVariableIndices.push_back(variables.size());
        addVariable(std::move(v));
    }
    for (auto& v : bools) {
        addVariable(std::move(v));
    }
    for (auto& v : ints) {
        addVariable(std::move(v));
    }

    // Build the (UMB-compliant) description and derive the bit positions from it so that both are guaranteed to coincide.
    for (auto const& v : variables) {
        if (v.kind == PackedVariable::Kind::Bool) {
            builder.addBooleanVariable(v.variable);
        } else {
            builder.addIntegerVariable(v.variable, v.lower, v.upper);
        }
    }
    description = builder.buildClassDescription();
    uint64_t offset = 0;
    auto varIt = variables.begin();
    for (auto const& entry : description.variables) {
        if (std::holds_alternative<storm::storage::sparse::ValuationClassDescription::Padding>(entry)) {
            offset += std::get<storm::storage::sparse::ValuationClassDescription::Padding>(entry).padding;
            continue;
        }
        auto const& descrVar = std::get<storm::storage::sparse::ValuationClassDescription::Variable>(entry);
        STORM_LOG_ASSERT(varIt != variables.end() && descrVar.name == varIt->variable.getName(), "Unexpected variable order in description.");
        uint64_t const width = descrVar.type.bitSize();
        STORM_LOG_THROW(width >= 1 && width <= 64, storm::exceptions::InvalidArgumentException,
                        "Variable '" << varIt->name << "' needs " << width << " bits, but at most 64 bits are supported.");
        varIt->bitOffset = static_cast<uint32_t>(offset);
        varIt->bitWidth = static_cast<uint32_t>(width);
        varIt->word = static_cast<uint32_t>(offset / 64);
        varIt->shift = static_cast<uint32_t>(offset % 64);
        varIt->mask = width == 64 ? ~uint64_t(0) : ((uint64_t(1) << width) - 1);
        varIt->straddles = varIt->shift + width > 64;
        offset += width;
        ++varIt;
    }
    STORM_LOG_ASSERT(varIt == variables.end(), "Not all variables found in description.");
    numberOfBits = offset;
    STORM_LOG_ASSERT(numberOfBits == description.sizeInBits(), "Inconsistent size.");
    numberOfBytes = (numberOfBits + 7) / 8;
    numberOfWords = std::max<uint64_t>(1, (numberOfBits + 63) / 64);

    variableIndexLookup.clear();
    for (uint64_t i = 0; i < variables.size(); ++i) {
        variableIndexLookup.emplace(variables[i].variable.getIndex(), i);
    }
}

void StateLayout::addVariable(PackedVariable&& var) {
    variables.push_back(std::move(var));
}

std::optional<uint64_t> StateLayout::getVariableIndex(storm::expressions::Variable const& variable) const {
    if (auto it = variableIndexLookup.find(variable.getIndex()); it != variableIndexLookup.end()) {
        return it->second;
    }
    return std::nullopt;
}

std::string StateLayout::toString(uint64_t const* state) const {
    std::stringstream ss;
    ss << "[";
    bool first = true;
    for (auto const& v : variables) {
        if (!first) {
            ss << ", ";
        }
        first = false;
        ss << v.name << "=";
        if (v.kind == PackedVariable::Kind::Bool) {
            ss << (v.read(state) ? "true" : "false");
        } else {
            ss << v.read(state);
        }
    }
    ss << "]";
    return ss.str();
}

}  // namespace storm::builder::janisparse
