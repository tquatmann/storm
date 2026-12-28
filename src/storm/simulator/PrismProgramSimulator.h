#pragma once

#include <map>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

#include "storm/adapters/JsonForward.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/builder/sparsemodel/StateGenerator.h"
#include "storm/expressions/SimpleValuation.h"
#include "storm/generator/CompressedState.h"
#include "storm/generator/StateBehavior.h"
#include "storm/generator/VariableInformation.h"
#include "storm/languages/prism/Program.h"
#include "storm/utility/random.h"

namespace storm {
namespace simulator {

/**
 * This class provides a simulator interface on the prism program,
 * and uses the same code as the sparse model builder to compute the behavior of states. While this code has been tuned,
 * it is not targeted for simulation purposes. In particular, we (as of now)
 * always extend all actions as soon as we arrive in a state.
 * This may cause significant overhead, especially with a larger branching factor.
 *
 * On the other hand, this simulator is convenient for stepping through the model
 * as it potentially allows considering the next states.
 * Thus, while a performant alternative would be great, this simulator has its own merits.
 *
 * @tparam ValueType
 */
template<typename ValueType>
class DiscreteTimePrismProgramSimulator {
    static_assert(std::is_same_v<ValueType, double>, "The simulator only supports doubles.");

   public:
    /**
     * Initialize the simulator for a given prism program.
     *
     * @param program The prism program. Should have a unique initial state.
     * @param options The generator options that are used to generate successor states.
     */
    DiscreteTimePrismProgramSimulator(storm::prism::Program const& program, storm::builder::BuilderOptions const& options);
    /**
     * Set the simulation seed.
     */
    void setSeed(uint64_t);
    /**
     *
     * @return A list of choices that encode the possibilities in the current state.
     * @note successor states are encoded using state indices that will potentially be invalidated as soon as the internal state of the simulator changes
     */
    std::span<generator::Choice<ValueType, uint32_t> const> getChoices() const;

    bool isSinkState() const;

    /**
     * Make a step and randomly select the successor. The action is given as an argument, the index reflects the index of the getChoices vector that can be
     * accessed.
     *
     * @param actionNumber The action to select.
     * @return true, if this action can be taken.
     */
    bool step(uint64_t actionNumber);
    /**
     * Accessor for the last state action reward and the current state reward, added together.
     * @return A vector with te number of rewards.
     */
    std::vector<ValueType> const& getLastRewards() const;
    generator::CompressedState getCurrentState() const;
    expressions::SimpleValuation getCurrentStateAsValuation() const;
    std::vector<std::string> getCurrentStateLabelling() const;

    storm::json<ValueType> getStateAsJson() const;

    storm::json<ValueType> getObservationAsJson() const;

    std::string getCurrentStateString() const;
    /**
     * Reset to the (unique) initial state.
     *
     * @return
     */
    bool resetToInitial();

    bool resetToState(generator::CompressedState const& compressedState);

    bool resetToState(expressions::SimpleValuation const& valuationState);

    /**
     * The names of the rewards that are returned.
     */
    std::vector<std::string> getRewardNames() const;

   protected:
    bool explore();
    void clearStateCaches();
    /**
     * Helper function for (temp) storing states.
     */
    uint32_t getOrAddStateIndex(uint64_t const* state);

    /// The program that we are simulating (without constants and formulas).
    storm::prism::Program const program;
    /// Computes the behavior of states
    storm::builder::sparsemodel::StateGenerator stateGenerator;
    /// The representation of states that is used in the interface
    storm::generator::VariableInformation variableInformation;
    /// For each label of the program, the corresponding predicate of the state generator
    std::vector<uint64_t> labelPredicates;
    /// The current state in the program, as represented by the state generator.
    std::vector<uint64_t> currentState;
    /// Obtained behavior of a state
    generator::StateBehavior<ValueType> behavior;
    /// The names of the reward models.
    std::vector<std::string> rewardNames;
    /// Helper for last action reward construction
    std::vector<ValueType> zeroRewards;
    /// Stores the action rewards from the last action.
    std::vector<ValueType> lastActionRewards;
    /// Random number generator
    storm::utility::RandomProbabilityGenerator<ValueType> generator;
    /// Data structures to temp store states.
    std::map<std::vector<uint64_t>, uint32_t> stateToId;
    std::vector<std::vector<uint64_t> const*> idToState;  // points to the keys of stateToId
};
}  // namespace simulator
}  // namespace storm
