#pragma once

#include <cstdint>
#include <memory>
#include <vector>

#include "storm/builder/sparsemodel/StateGenerator.h"
#include "storm/expressions/Expression.h"
#include "storm/generator/StateBehavior.h"
#include "storm/languages/prism/Program.h"

namespace storm {
namespace modelchecker {
namespace exploration_detail {

template<typename StateType, typename ValueType>
class ExplorationInformation;

template<typename StateType, typename ValueType>
class StateGeneration {
   public:
    StateGeneration(storm::prism::Program const& program, ExplorationInformation<StateType, ValueType>& explorationInformation,
                    storm::expressions::Expression const& conditionStateExpression, storm::expressions::Expression const& targetStateExpression);
    ~StateGeneration();

    /// Sets the state (which must have been discovered before) that the functions below refer to.
    void load(StateType const& state);

    std::vector<StateType> getInitialStates();

    storm::generator::StateBehavior<ValueType, StateType> const& expand();

    void computeInitialStates();

    StateType getFirstInitialState() const;

    std::size_t getNumberOfInitialStates() const;

    bool isConditionState() const;

    bool isTargetState() const;

   private:
    struct Storage;  // Stores all discovered states

    /// Retrieves the id of the state. Informs the exploration information about new states.
    StateType getOrAddState(uint64_t const* state);
    uint64_t const* getCurrentState() const;

    ExplorationInformation<StateType, ValueType>& explorationInformation;
    storm::builder::sparsemodel::StateGenerator generator;
    std::unique_ptr<Storage> storage;
    std::vector<StateType> initialStates;
    StateType currentState;

    // Identifiers of the predicates
    uint64_t conditionPredicate;
    uint64_t targetPredicate;
};

}  // namespace exploration_detail
}  // namespace modelchecker
}  // namespace storm
