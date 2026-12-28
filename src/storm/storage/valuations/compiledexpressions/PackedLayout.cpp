#include "storm/storage/valuations/compiledexpressions/PackedLayout.h"

#include <algorithm>
#include <limits>
#include <sstream>

#include "storm/expressions/ExpressionManager.h"
#include "storm/utility/int128.h"
#include "storm/utility/macros.h"

namespace storm::storage::sparse::compiledexpressions {

namespace {
int64_t clampToInt64(storm::int128_t value) {
    return static_cast<int64_t>(std::clamp<storm::int128_t>(value, std::numeric_limits<int64_t>::min(), std::numeric_limits<int64_t>::max()));
}

/// Sets the encoding of the variable. Returns false if variables of this type are not supported.
bool setEncoding(ValuationClassDescription::Variable const& description, PackedVariable& result) {
    result.offset = description.offset.value_or(0);
    storm::int128_t smallest, largest;  // representable values
    using enum storm::umb::Type;
    switch (static_cast<storm::umb::Type>(description.type.type)) {
        case Bool:
            if (result.bitWidth > 64) {
                return false;
            }
            result.encoding = PackedVariable::Encoding::Bool;
            result.offset = 0;
            result.lower = 0;
            result.upper = 1;
            return true;
        case Double:
            result.encoding = PackedVariable::Encoding::Double;
            result.offset = 0;
            return true;
        case Rational:
            result.encoding = PackedVariable::Encoding::Rational;
            result.offset = 0;
            return true;
        case Uint:
            if (result.bitWidth > 64) {
                result.encoding = PackedVariable::Encoding::WideUnsignedInt;
                return true;
            }
            result.encoding = PackedVariable::Encoding::UnsignedInt;
            smallest = result.offset;
            largest = static_cast<storm::int128_t>(result.mask) + result.offset;
            break;
        case Int:
            if (result.bitWidth > 64) {
                result.encoding = PackedVariable::Encoding::WideSignedInt;
                return true;
            }
            result.encoding = PackedVariable::Encoding::SignedInt;
            smallest = -(static_cast<storm::int128_t>(1) << (result.bitWidth - 1)) + result.offset;
            largest = (static_cast<storm::int128_t>(1) << (result.bitWidth - 1)) - 1 + result.offset;
            break;
        default:
            return false;
    }
    // We do not rely on declared bounds, here: the stored data might violate them.
    result.mayExceedInt64 = smallest < std::numeric_limits<int64_t>::min() || largest > std::numeric_limits<int64_t>::max();
    result.lower = std::max(description.lower.value_or(std::numeric_limits<int64_t>::min()), clampToInt64(smallest));
    result.upper = std::min(description.upper.value_or(std::numeric_limits<int64_t>::max()), clampToInt64(largest));
    if (result.encoding == PackedVariable::Encoding::UnsignedInt && description.upper.has_value() && description.lower.has_value() &&
        *description.lower >= result.offset) {
        // The common encoding of bounded integers. Stored bits beyond the upper bound would be ill-formed.
        result.mayExceedInt64 = false;
    }
    return true;
}
}  // namespace

PackedLayout::PackedLayout(ValuationClassDescription const& description, storm::expressions::ExpressionManager const& manager) : description(description) {
    uint64_t offset = 0;
    for (auto const& entry : description.variables) {
        if (std::holds_alternative<ValuationClassDescription::Padding>(entry)) {
            offset += std::get<ValuationClassDescription::Padding>(entry).padding;
            continue;
        }
        auto const& descrVar = std::get<ValuationClassDescription::Variable>(entry);
        PackedVariable pv;
        if (descrVar.isOptional.value_or(false)) {
            pv.presenceBit = static_cast<uint32_t>(offset);
            ++offset;
        }
        uint64_t const width = descrVar.type.bitSize();
        pv.bitOffset = static_cast<uint32_t>(offset);
        pv.bitWidth = static_cast<uint32_t>(width);
        pv.word = static_cast<uint32_t>(offset / 64);
        pv.shift = static_cast<uint32_t>(offset % 64);
        pv.mask = width >= 64 ? ~uint64_t(0) : ((uint64_t(1) << width) - 1);
        pv.straddles = pv.shift + width > 64;
        offset += width;
        if (width == 0 || !manager.hasVariable(descrVar.name)) {
            continue;
        }
        pv.variable = manager.getVariable(descrVar.name);
        if (setEncoding(descrVar, pv)) {
            variableIndexLookup.emplace(pv.variable.getIndex(), variables.size());
            variables.push_back(std::move(pv));
        } else {
            unsupportedVariables.push_back(pv.variable);
        }
    }
    numberOfBits = offset;
    STORM_LOG_ASSERT(numberOfBits == description.sizeInBits(), "Inconsistent size.");
    numberOfBytes = (numberOfBits + 7) / 8;
    numberOfWords = std::max<uint64_t>(1, (numberOfBits + 63) / 64);
}

std::optional<uint64_t> PackedLayout::getVariableIndex(storm::expressions::Variable const& variable) const {
    if (auto it = variableIndexLookup.find(variable.getIndex()); it != variableIndexLookup.end()) {
        return it->second;
    }
    return std::nullopt;
}

std::string PackedLayout::toString(uint64_t const* words) const {
    std::stringstream ss;
    ss << "[";
    bool first = true;
    for (auto const& v : variables) {
        if (!first) {
            ss << ", ";
        }
        first = false;
        ss << v.name() << "=";
        if (v.encoding == PackedVariable::Encoding::Bool) {
            ss << (v.read(words) ? "true" : "false");
        } else {
            ss << v.read(words);
        }
    }
    ss << "]";
    return ss.str();
}

}  // namespace storm::storage::sparse::compiledexpressions
