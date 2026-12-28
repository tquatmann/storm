#include "storm/simulator/PrismProgramSimulator.h"

#include <set>

#include "storm/adapters/JsonAdapter.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/languages/SymbolicModelDescription.h"
#include "storm/utility/macros.h"

using namespace storm::generator;

namespace storm {
namespace simulator {

template<typename ValueType>
DiscreteTimePrismProgramSimulator<ValueType>::DiscreteTimePrismProgramSimulator(storm::prism::Program const& program,
                                                                                storm::builder::BuilderOptions const& options)
    : program(program.substituteConstantsFormulas()),
      stateGenerator(storm::languages::SymbolicModelDescription(this->program), options),
      variableInformation(this->program, options.getReservedBitsForUnboundedVariables(), options.isAddOutOfBoundsStateSet()),
      rewardNames(stateGenerator.getRewardModelNames()),
      zeroRewards(rewardNames.size(), storm::utility::zero<ValueType>()),
      lastActionRewards(zeroRewards) {
    for (auto const& label : this->program.getLabels()) {
        labelPredicates.push_back(stateGenerator.addPredicate(label.getStatePredicateExpression()));
    }
    // Current state needs to be overwritten to actual initial state.
    resetToInitial();
}

template<typename ValueType>
void DiscreteTimePrismProgramSimulator<ValueType>::setSeed(uint64_t newSeed) {
    generator = storm::utility::RandomProbabilityGenerator<ValueType>(newSeed);
}

template<typename ValueType>
bool DiscreteTimePrismProgramSimulator<ValueType>::step(uint64_t actionNumber) {
    uint32_t nextState = behavior.getChoices()[actionNumber].sampleFromDistribution(generator.random());
    lastActionRewards = behavior.getChoices()[actionNumber].getRewards();
    STORM_LOG_ASSERT(lastActionRewards.size() == rewardNames.size(), "Reward vector should have as many rewards as model.");
    currentState = *idToState[nextState];
    // TODO we do not need to do this in every step!
    clearStateCaches();
    explore();
    return true;
}

template<typename ValueType>
bool DiscreteTimePrismProgramSimulator<ValueType>::explore() {
    // TODO: This code currently expands all actions, while this is not necessary.
    // However, using the state generator ensures compatibility with the model builder.
    behavior = stateGenerator.expand(currentState.data(), [this](uint64_t const* state) { return getOrAddStateIndex(state); });
    STORM_LOG_ASSERT(behavior.getStateRewards().size() == lastActionRewards.size(), "Reward vectors should have same length.");
    for (uint64_t i = 0; i < behavior.getStateRewards().size(); i++) {
        lastActionRewards[i] += behavior.getStateRewards()[i];
    }
    return true;
}

template<typename ValueType>
bool DiscreteTimePrismProgramSimulator<ValueType>::isSinkState() const {
    if (behavior.empty()) {
        return true;
    }
    std::set<uint32_t> successorIds;
    for (Choice<ValueType, uint32_t> const& choice : behavior.getChoices()) {
        for (auto it = choice.begin(); it != choice.end(); ++it) {
            successorIds.insert(it->first);
            if (successorIds.size() > 1) {
                return false;
            }
        }
    }
    return *idToState.at(*successorIds.begin()) == currentState;
}

template<typename ValueType>
std::vector<std::string> DiscreteTimePrismProgramSimulator<ValueType>::getCurrentStateLabelling() const {
    std::vector<std::string> labels;
    for (uint64_t i = 0; i < labelPredicates.size(); ++i) {
        if (stateGenerator.satisfies(currentState.data(), labelPredicates[i])) {
            labels.push_back(program.getLabels()[i].getName());
        }
    }
    return labels;
}

template<typename ValueType>
std::span<generator::Choice<ValueType, uint32_t> const> DiscreteTimePrismProgramSimulator<ValueType>::getChoices() const {
    return behavior.getChoices();
}

template<typename ValueType>
std::vector<ValueType> const& DiscreteTimePrismProgramSimulator<ValueType>::getLastRewards() const {
    return lastActionRewards;
}

template<typename ValueType>
CompressedState DiscreteTimePrismProgramSimulator<ValueType>::getCurrentState() const {
    if (stateGenerator.isOutOfBoundsState(currentState.data())) {
        return createOutOfBoundsState(variableInformation);
    }
    return packStateFromValuation(getCurrentStateAsValuation(), variableInformation, false);
}

template<typename ValueType>
expressions::SimpleValuation DiscreteTimePrismProgramSimulator<ValueType>::getCurrentStateAsValuation() const {
    return stateGenerator.toValuation(currentState.data());
}

template<typename ValueType>
std::string DiscreteTimePrismProgramSimulator<ValueType>::getCurrentStateString() const {
    return toString(getCurrentState(), variableInformation);
}

template<typename ValueType>
storm::json<ValueType> DiscreteTimePrismProgramSimulator<ValueType>::getStateAsJson() const {
    return stateGenerator.toJson(currentState.data(), false);
}

template<typename ValueType>
storm::json<ValueType> DiscreteTimePrismProgramSimulator<ValueType>::getObservationAsJson() const {
    return stateGenerator.toJson(currentState.data(), true);
}

template<typename ValueType>
bool DiscreteTimePrismProgramSimulator<ValueType>::resetToInitial() {
    lastActionRewards = zeroRewards;
    std::set<uint32_t> indices;
    stateGenerator.enumerateInitialStates([this, &indices](uint64_t const* state) { indices.insert(getOrAddStateIndex(state)); });
    STORM_LOG_THROW(indices.size() == 1, storm::exceptions::NotSupportedException, "Program must have a unique initial state.");
    currentState = *idToState[*indices.begin()];
    return explore();
}

template<typename ValueType>
bool DiscreteTimePrismProgramSimulator<ValueType>::resetToState(generator::CompressedState const& newState) {
    if (variableInformation.hasOutOfBoundsBit() && newState.get(variableInformation.getOutOfBoundsBit())) {
        lastActionRewards = zeroRewards;
        currentState = stateGenerator.getOutOfBoundsState();
        return explore();
    }
    return resetToState(unpackStateIntoValuation(newState, variableInformation, program.getManager()));
}

template<typename ValueType>
bool DiscreteTimePrismProgramSimulator<ValueType>::resetToState(expressions::SimpleValuation const& valuation) {
    lastActionRewards = zeroRewards;
    currentState = stateGenerator.fromValuation(valuation);
    return explore();
}

template<typename ValueType>
std::vector<std::string> DiscreteTimePrismProgramSimulator<ValueType>::getRewardNames() const {
    return rewardNames;
}

template<typename ValueType>
uint32_t DiscreteTimePrismProgramSimulator<ValueType>::getOrAddStateIndex(uint64_t const* state) {
    auto const [it, isNew] =
        stateToId.try_emplace(std::vector<uint64_t>(state, state + stateGenerator.getNumberOfWords()), static_cast<uint32_t>(idToState.size()));
    if (isNew) {
        idToState.push_back(&it->first);
    }
    return it->second;
}

template<typename ValueType>
void DiscreteTimePrismProgramSimulator<ValueType>::clearStateCaches() {
    idToState.clear();
    stateToId.clear();
}

template class DiscreteTimePrismProgramSimulator<double>;
}  // namespace simulator
}  // namespace storm
