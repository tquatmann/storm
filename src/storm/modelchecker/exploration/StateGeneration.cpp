#include "storm/modelchecker/exploration/StateGeneration.h"

#include "storm/builder/BuilderOptions.h"
#include "storm/builder/sparsemodel/StateStorage.h"
#include "storm/languages/SymbolicModelDescription.h"
#include "storm/modelchecker/exploration/ExplorationInformation.h"

namespace storm {
namespace modelchecker {
namespace exploration_detail {

template<typename StateType, typename ValueType>
struct StateGeneration<StateType, ValueType>::Storage {
    explicit Storage(uint64_t wordsPerState) : states(wordsPerState) {}
    storm::builder::sparsemodel::SequentialStateStorage<0> states;
};

template<typename StateType, typename ValueType>
StateGeneration<StateType, ValueType>::StateGeneration(storm::prism::Program const& program,
                                                       ExplorationInformation<StateType, ValueType>& explorationInformation,
                                                       storm::expressions::Expression const& conditionStateExpression,
                                                       storm::expressions::Expression const& targetStateExpression)
    : explorationInformation(explorationInformation),
      generator(storm::languages::SymbolicModelDescription(program), storm::builder::BuilderOptions()),
      storage(std::make_unique<Storage>(generator.getNumberOfWords())),
      currentState(0),
      conditionPredicate(generator.addPredicate(conditionStateExpression)),
      targetPredicate(generator.addPredicate(targetStateExpression)) {
    // Intentionally left empty
}

template<typename StateType, typename ValueType>
StateGeneration<StateType, ValueType>::~StateGeneration() = default;

template<typename StateType, typename ValueType>
StateType StateGeneration<StateType, ValueType>::getOrAddState(uint64_t const* state) {
    auto const [id, isNew] = storage->states.findOrInsert(state);
    if (isNew) {
        explorationInformation.addUnexploredState(id);
    }
    return id;
}

template<typename StateType, typename ValueType>
uint64_t const* StateGeneration<StateType, ValueType>::getCurrentState() const {
    return storage->states.get(currentState);
}

template<typename StateType, typename ValueType>
void StateGeneration<StateType, ValueType>::load(StateType const& state) {
    currentState = state;
}

template<typename StateType, typename ValueType>
std::vector<StateType> StateGeneration<StateType, ValueType>::getInitialStates() {
    return initialStates;
}

template<typename StateType, typename ValueType>
storm::generator::StateBehavior<ValueType, StateType> const& StateGeneration<StateType, ValueType>::expand() {
    return generator.expand(getCurrentState(), [this](uint64_t const* state) { return getOrAddState(state); });
}

template<typename StateType, typename ValueType>
bool StateGeneration<StateType, ValueType>::isConditionState() const {
    return generator.satisfies(getCurrentState(), conditionPredicate);
}

template<typename StateType, typename ValueType>
bool StateGeneration<StateType, ValueType>::isTargetState() const {
    return generator.satisfies(getCurrentState(), targetPredicate);
}

template<typename StateType, typename ValueType>
void StateGeneration<StateType, ValueType>::computeInitialStates() {
    initialStates.clear();
    generator.enumerateInitialStates([this](uint64_t const* state) { initialStates.push_back(getOrAddState(state)); });
}

template<typename StateType, typename ValueType>
StateType StateGeneration<StateType, ValueType>::getFirstInitialState() const {
    return initialStates.front();
}

template<typename StateType, typename ValueType>
std::size_t StateGeneration<StateType, ValueType>::getNumberOfInitialStates() const {
    return initialStates.size();
}

template class StateGeneration<uint32_t, double>;
}  // namespace exploration_detail
}  // namespace modelchecker
}  // namespace storm
