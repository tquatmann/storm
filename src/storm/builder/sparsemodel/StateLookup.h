#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <vector>

#include "storm/expressions/Expression.h"
#include "storm/expressions/Variable.h"

namespace storm::builder::sparsemodel {

class StateLayout;

/*!
 * Maps variable assignments to the indices of states of a sparse model.
 */
class StateLookup {
   public:
    /*!
     * @param layout Describes how states are packed
     * @param stateBytes The packed states (layout.getNumberOfBytes() bytes per state) in the order of their indices
     */
    StateLookup(StateLayout const& layout, std::vector<char> const& stateBytes, uint64_t numberOfStates);
    ~StateLookup();
    StateLookup(StateLookup&&);

    /*!
     * @param stateDescription The value of each state variable (including the location variables of automata with more than one location).
     * @return The index of the state or size() if there is no such state
     */
    uint64_t lookup(std::map<storm::expressions::Variable, storm::expressions::Expression> const& stateDescription) const;
    /// The number of states
    uint64_t size() const;

   private:
    struct Data;
    std::unique_ptr<Data> data;
};

}  // namespace storm::builder::sparsemodel
