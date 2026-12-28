#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "storm/adapters/JsonForward.h"
#include "storm/builder/BuilderOptions.h"
#include "storm/expressions/Expression.h"
#include "storm/expressions/SimpleValuation.h"
#include "storm/generator/StateBehavior.h"
#include "storm/languages/SymbolicModelDescription.h"

namespace storm::builder::sparsemodel {

/*!
 * Computes the behavior of individual states on demand, e.g. for simulation. Uses the same code as SparseModelBuilder (in the default mode, i.e., with
 * 64-bit integers and doubles).
 * States are represented by a sequence of getNumberOfWords() words.
 * Objects of this class must not be used by several threads at the same time.
 */
class StateGenerator {
   public:
    using StateToId = std::function<uint32_t(uint64_t const*)>;
    using Behavior = storm::generator::StateBehavior<double, uint32_t>;

    StateGenerator(storm::languages::SymbolicModelDescription const& model, storm::builder::BuilderOptions const& options);
    ~StateGenerator();

    uint64_t getNumberOfWords() const;
    /// The names of the reward models. The rewards of states and choices are given in this order.
    std::vector<std::string> getRewardModelNames() const;

    void enumerateInitialStates(std::function<void(uint64_t const*)> const& callback) const;

    /*!
     * Computes the state rewards and the choices of the given state. There are no choices if the state is a deadlock or if it is terminal (see
     * BuilderOptions; the latter are not marked as expanded).
     * @param stateToId Yields the ids that represent the successors in the result.
     * @return The behavior, which is valid until the next call.
     */
    Behavior const& expand(uint64_t const* state, StateToId const& stateToId);

    /// Registers a Boolean expression over the state variables and returns an identifier for it. The expression may refer to constants of the model.
    uint64_t addPredicate(storm::expressions::Expression const& expression);
    /// Evaluates the predicate with the given identifier
    bool satisfies(uint64_t const* state, uint64_t predicate) const;

    storm::expressions::SimpleValuation toValuation(uint64_t const* state) const;
    std::vector<uint64_t> fromValuation(storm::expressions::SimpleValuation const& valuation) const;
    /// Retrieves the values of all (or all observable) state variables and all further observables.
    storm::json<double> toJson(uint64_t const* state, bool onlyObservable) const;

    /// Checks whether this is the artificial state for out-of-bounds values (see BuilderOptions).
    bool isOutOfBoundsState(uint64_t const* state) const;
    /// Retrieves the artificial state for out-of-bounds values. Must only be called if there is such a state.
    std::vector<uint64_t> getOutOfBoundsState() const;

   private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation;
};

}  // namespace storm::builder::sparsemodel
