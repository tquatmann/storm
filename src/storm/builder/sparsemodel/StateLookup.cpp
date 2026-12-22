#include "storm/builder/sparsemodel/StateLookup.h"

#include <cstring>

#include "storm/builder/sparsemodel/StateLayout.h"
#include "storm/builder/sparsemodel/StateStorage.h"
#include "storm/exceptions/InvalidArgumentException.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

struct StateLookup::Data {
    Data(StateLayout const& layout, uint64_t numberOfStates) : layout(layout), storage(layout.getNumberOfWords(), numberOfStates) {}
    StateLayout layout;
    SequentialStateStorage<0> storage;
};

StateLookup::StateLookup(StateLayout const& layout, std::vector<char> const& stateBytes, uint64_t numberOfStates)
    : data(std::make_unique<Data>(layout, numberOfStates)) {
    std::vector<uint64_t> state(layout.getNumberOfWords() + 1, 0);
    uint64_t const bytes = layout.getNumberOfBytes();
    for (uint64_t s = 0; s < numberOfStates; ++s) {
        std::memcpy(state.data(), stateBytes.data() + s * bytes, bytes);
        [[maybe_unused]] auto const [id, isNew] = data->storage.findOrInsert(state.data());
        STORM_LOG_ASSERT(isNew && id == s, "Duplicate state.");
    }
}

StateLookup::~StateLookup() = default;
StateLookup::StateLookup(StateLookup&&) = default;

uint64_t StateLookup::lookup(std::map<storm::expressions::Variable, storm::expressions::Expression> const& stateDescription) const {
    auto const& layout = data->layout;
    std::vector<uint64_t> state(layout.getNumberOfWords() + 1, 0);
    for (uint64_t i = 0; i < layout.getVariables().size(); ++i) {
        auto const& variable = layout.getVariable(i);
        auto const it = stateDescription.find(variable.variable);
        if (it == stateDescription.end()) {
            bool const hasUniqueValue = layout.getOutOfBoundsVariableIndex() == i || variable.lower == variable.upper;
            STORM_LOG_THROW(hasUniqueValue, storm::exceptions::InvalidArgumentException, "Assignment for variable '" << variable.name() << "' missing.");
            continue;
        }
        int64_t const value = variable.encoding == PackedVariable::Encoding::Bool ? (it->second.evaluateAsBool() ? 1 : 0) : it->second.evaluateAsInt();
        STORM_LOG_THROW(variable.inBounds(value), storm::exceptions::InvalidArgumentException,
                        "The assignment leads to an out-of-bounds value (" << value << ") for the variable '" << variable.name() << "'.");
        variable.write(state.data(), value);
    }
    return data->storage.find(state.data()).value_or(size());
}

uint64_t StateLookup::size() const {
    return data->storage.getNumberOfStates();
}

}  // namespace storm::builder::sparsemodel
