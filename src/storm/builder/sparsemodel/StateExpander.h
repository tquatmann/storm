#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "storm/builder/sparsemodel/CompiledModel.h"
#include "storm/builder/sparsemodel/StateStorage.h"
#include "storm/storage/SparseMatrix.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/exceptions/OutOfRangeException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/utility/constants.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

namespace stateflags {
constexpr uint8_t Deadlock = 1;
constexpr uint8_t Unexplored = 2;
constexpr uint8_t Terminal = 4;  // not expanded because of terminal state conditions (or because it is the out-of-bounds state)
constexpr uint8_t OverlappingGuards = 8;
constexpr uint8_t Markovian = 16;
}  // namespace stateflags

/*!
 * A contiguous range of explored states together with their outgoing choices, stored in the (CSR) layout of storm::storage::SparseMatrix.
 * A sequential exploration writes all states into one segment which then directly becomes the transition matrix.
 * A parallel exploration produces one segment per batch of states; segments are appended to the global segment in the order of state ids.
 */
template<typename Real>
struct MatrixSegment {
    using Entry = storm::storage::MatrixEntry<uint64_t, Real>;

    uint64_t firstState{0};

    // Per state
    std::vector<uint64_t> rowGroupIndices;  // first row of each state
    std::vector<uint8_t> stateFlags;
    std::vector<std::vector<Real>> stateRewards;  // per state reward model
    std::vector<storm::storage::PlayerIndex> statePlayers;  // only for games
    std::vector<uint8_t> stateLabels;             // labelBytes per state (bit l%8 of byte l/8 is set iff label l holds)
    uint64_t labelBytes{0};

    // Per row (choice)
    std::vector<uint64_t> rowIndications;          // first entry of each row
    std::vector<std::vector<Real>> choiceRewards;  // per action reward model
    std::vector<uint64_t> choiceLabelBegin;        // only if choice labels are built
    std::vector<uint32_t> choiceLabelPool;
    std::vector<uint64_t> choiceOriginBegin;  // only if choice origins are built
    std::vector<uint64_t> choiceOriginPool;

    // Per entry
    std::vector<Entry> entries;

    void init(uint64_t numStateRewardModels, uint64_t numActionRewardModels, uint64_t numLabelWords) {
        stateRewards.assign(numStateRewardModels, {});
        choiceRewards.assign(numActionRewardModels, {});
        labelBytes = numLabelWords;
    }

    uint64_t getNumberOfStates() const {
        return rowGroupIndices.size();
    }
    uint64_t getNumberOfRows() const {
        return rowIndications.size();
    }
    bool empty() const {
        return rowGroupIndices.empty();
    }

    /// Removes all content but keeps the allocated memory
    void clear() {
        rowGroupIndices.clear();
        stateFlags.clear();
        statePlayers.clear();
        for (auto& v : stateRewards) {
            v.clear();
        }
        stateLabels.clear();
        rowIndications.clear();
        for (auto& v : choiceRewards) {
            v.clear();
        }
        choiceLabelBegin.clear();
        choiceLabelPool.clear();
        choiceOriginBegin.clear();
        choiceOriginPool.clear();
        entries.clear();
    }

    /*!
     * Makes sure that the given number of additional states/rows/entries can be added without reallocation.
     * Grows by a large factor: Reserved but untouched memory is typically not backed by physical memory, whereas every reallocation of a large
     * vector leaves behind a freed buffer that some allocators (e.g. macOS' large allocation cache) keep resident for a while.
     */
    void reserveAhead(uint64_t extraStates, uint64_t extraRows, uint64_t extraEntries) {
        constexpr uint64_t GrowthFactor = 4;
        auto grow = [](auto& v, uint64_t extra) {
            if (v.capacity() - v.size() < extra) {
                v.reserve(std::max<uint64_t>(v.size() + extra, v.capacity() * GrowthFactor));
            }
        };
        grow(rowGroupIndices, extraStates);
        grow(stateFlags, extraStates);
        if (!statePlayers.empty()) {
            grow(statePlayers, extraStates);
        }
        grow(stateLabels, extraStates * labelBytes);
        for (auto& v : stateRewards) {
            grow(v, extraStates);
        }
        grow(rowIndications, extraRows);
        for (auto& v : choiceRewards) {
            grow(v, extraRows);
        }
        if (!choiceLabelBegin.empty()) {
            grow(choiceLabelBegin, extraRows);
        }
        if (!choiceOriginBegin.empty()) {
            grow(choiceOriginBegin, extraRows);
        }
        grow(entries, extraEntries);
    }

    /// Appends the states of the other segment (which must directly follow the states of this segment).
    void append(MatrixSegment const& other) {
        reserveAhead(other.getNumberOfStates(), other.getNumberOfRows(), other.entries.size());
        STORM_LOG_ASSERT(other.firstState == firstState + getNumberOfStates(), "Segments are appended out of order.");
        auto appendShifted = [](std::vector<uint64_t>& target, std::vector<uint64_t> const& source, uint64_t offset) {
            uint64_t const oldSize = target.size();
            target.resize(oldSize + source.size());
            for (uint64_t i = 0; i < source.size(); ++i) {
                target[oldSize + i] = source[i] + offset;
            }
        };
        auto appendAll = [](auto& target, auto const& source) { target.insert(target.end(), source.begin(), source.end()); };
        appendShifted(rowGroupIndices, other.rowGroupIndices, rowIndications.size());
        appendAll(stateFlags, other.stateFlags);
        appendAll(statePlayers, other.statePlayers);
        for (uint64_t r = 0; r < stateRewards.size(); ++r) {
            appendAll(stateRewards[r], other.stateRewards[r]);
        }
        appendAll(stateLabels, other.stateLabels);
        appendShifted(rowIndications, other.rowIndications, entries.size());
        for (uint64_t r = 0; r < choiceRewards.size(); ++r) {
            appendAll(choiceRewards[r], other.choiceRewards[r]);
        }
        appendShifted(choiceLabelBegin, other.choiceLabelBegin, choiceLabelPool.size());
        appendAll(choiceLabelPool, other.choiceLabelPool);
        appendShifted(choiceOriginBegin, other.choiceOriginBegin, choiceOriginPool.size());
        appendAll(choiceOriginPool, other.choiceOriginPool);
        appendAll(entries, other.entries);
    }

    uint64_t memoryInBytes() const {
        auto bytes = [](auto const& v) { return v.capacity() * sizeof(typename std::decay_t<decltype(v)>::value_type); };
        uint64_t result = bytes(rowGroupIndices) + bytes(stateFlags) + bytes(statePlayers) + bytes(stateLabels) + bytes(rowIndications) + bytes(choiceLabelBegin) +
                          bytes(choiceLabelPool) + bytes(choiceOriginBegin) + bytes(choiceOriginPool) + bytes(entries);
        for (auto const& v : stateRewards) {
            result += bytes(v);
        }
        for (auto const& v : choiceRewards) {
            result += bytes(v);
        }
        return result;
    }
};

/// Sorts the entries in [begin, end) by column and merges entries with the same column. Returns the new end.
template<typename Entry>
inline Entry* sortAndMergeRow(Entry* begin, Entry* end) {
    if (end - begin <= 1) {
        return end;
    }
    if (end - begin <= 16) {
        // insertion sort is faster for short rows
        for (Entry* i = begin + 1; i != end; ++i) {
            Entry tmp = std::move(*i);
            Entry* j = i;
            while (j != begin && (j - 1)->getColumn() > tmp.getColumn()) {
                *j = std::move(*(j - 1));
                --j;
            }
            *j = std::move(tmp);
        }
    } else {
        std::sort(begin, end, [](Entry const& a, Entry const& b) { return a.getColumn() < b.getColumn(); });
    }
    Entry* out = begin;
    for (Entry* i = begin + 1; i != end; ++i) {
        if (i->getColumn() == out->getColumn()) {
            out->setValue(out->getValue() + i->getValue());
        } else {
            ++out;
            if (out != i) {
                *out = std::move(*i);
            }
        }
    }
    return out + 1;
}

/*!
 * Computes the behavior of states. Each thread owns one expander.
 */
template<typename Arithmetic, unsigned Words>
class StateExpander {
   public:
    using Value = typename Arithmetic::Value;
    using Real = typename Arithmetic::Real;

    StateExpander(CompiledModel<Arithmetic> const& model)
        : model(model),
          layout(model.getLayout()),
          evaluator(model.expressionCode),
          size(layout.getNumberOfWords()),
          stateTransients(model.transientDefaults),
          postTransients(model.transientDefaults),
          levelTransients(model.transientDefaults),
          successor(size.words() + 1, 0),
          levelState(size.words() + 1, 0),
          outOfBoundsState(size.words() + 1, 0),
          locations(model.automata.size(), 0),
          edgeStamp(model.edges.size(), 0),
          edgeEnabled(model.edges.size(), 0),
          writeStamp(layout.getVariables().size(), 0) {
        for (uint64_t r = 0; r < model.rewardModels.size(); ++r) {
            if (model.rewardModels[r].hasStateRewards()) {
                stateRewardModels.push_back(r);
            }
            if (model.rewardModels[r].hasActionRewards()) {
                actionRewardModels.push_back(r);
            }
        }
        labelBytes = (model.labels.size() + 7) / 8;
        if (auto oob = layout.getOutOfBoundsVariableIndex()) {
            layout.getVariable(*oob).write(outOfBoundsState.data(), 1);
            outOfBoundsVariable = *oob;
        }
        one = storm::utility::one<Real>();
        zero = storm::utility::zero<Real>();
    }

    uint64_t getNumberOfStateRewardModels() const {
        return stateRewardModels.size();
    }
    uint64_t getNumberOfActionRewardModels() const {
        return actionRewardModels.size();
    }
    std::vector<uint64_t> const& getStateRewardModels() const {
        return stateRewardModels;
    }
    std::vector<uint64_t> const& getActionRewardModels() const {
        return actionRewardModels;
    }
    uint64_t getNumberOfLabelWords() const {
        return labelBytes;
    }
    std::vector<uint64_t> const& getOutOfBoundsState() const {
        return outOfBoundsState;
    }

    /// If set, the entries of each row are kept in the order in which they were generated (and may contain duplicates). Needed for canonical renumbering.
    void setKeepGenerationOrder(bool value) {
        keepGenerationOrder = value;
    }

    /*!
     * Explores the given state and appends its behavior to the segment. States without choices (deadlocks, terminal and unexplored states) get a self-loop.
     * @param id the id of the state (used for self-loops)
     * @param idOf callable that maps a (packed) successor state to its id (inserting it if necessary)
     * @param expand if false, the state is not expanded (e.g. because the state limit is reached)
     */
    template<typename IdOf>
    void explore(uint32_t id, uint64_t const* state, MatrixSegment<Real>& segment, IdOf&& idOf, bool expand = true) {
        currentState = state;
        uint8_t flags = 0;
        if (model.hasLocations) {
            for (uint64_t i = 0; i < model.automata.size(); ++i) {
                locations[i] = static_cast<uint32_t>(layout.getVariable(model.automata[i].locationVariable).read(state));
            }
        }

        // Transient variable values in this state
        EvaluationContext<Arithmetic> stateCtx{state, model.transientDefaults.data()};
        if (model.needsLocationTransientsForState) {
            std::copy(model.transientDefaults.begin(), model.transientDefaults.end(), stateTransients.begin());
            for (uint64_t i = 0; i < model.automata.size(); ++i) {
                auto const& ca = model.automata[i];
                for (uint32_t a = ca.locationTransientOffsets[locations[i]]; a < ca.locationTransientOffsets[locations[i] + 1]; ++a) {
                    auto const& assignment = model.assignments[a];
                    uint32_t const slot =
                        assignment.target == CompiledAssignment::Target::ArrayElement ? resolveArrayElement(assignment, stateCtx) : assignment.index;
                    stateTransients[slot] = evaluator.evaluate(assignment.value, stateCtx);
                }
            }
            stateCtx.unpackedValues = stateTransients.data();
        }

        segment.rowGroupIndices.push_back(segment.rowIndications.size());
        for (uint64_t k = 0; k < stateRewardModels.size(); ++k) {
            segment.stateRewards[k].push_back(evaluator.evaluateReal(*model.rewardModels[stateRewardModels[k]].stateReward, stateCtx));
            checkFinite(segment.stateRewards[k].back(), "state reward");
        }
        if (labelBytes > 0) {
            uint64_t const offset = segment.stateLabels.size();
            segment.stateLabels.resize(offset + labelBytes, 0);
            for (uint64_t l = 0; l < model.labels.size(); ++l) {
                if (evaluator.evaluateBool(model.labels[l].second, stateCtx)) {
                    segment.stateLabels[offset + l / 8] |= static_cast<uint8_t>(1u << (l % 8));
                }
            }
        }

        bool const isOutOfBounds = outOfBoundsVariable.has_value() && layout.getVariable(*outOfBoundsVariable).read(state) != 0;
        bool isTerminal = isOutOfBounds;
        for (auto const& [expr, value] : model.terminalStates) {
            if (isTerminal) {
                break;
            }
            isTerminal = evaluator.evaluateBool(expr, stateCtx) == value;
        }
        // In partially observable models, states with the same observation must have the same choices. Terminal states thus keep their choices, but
        // all of them are self-loops.
        onlySelfLoops = isTerminal && !isOutOfBounds && model.kind == ModelKind::Pomdp;
        if ((!isTerminal || onlySelfLoops) && expand) {
            currentStateId = id;
            // Compute the choices
            resetChoices();
            if (model.applyMaximalProgress) {
                expandEdges(EdgeFilter::WithoutRate, idOf);
                if (choices.empty()) {
                    expandEdges(EdgeFilter::WithRate, idOf);
                }
            } else if (model.kind == ModelKind::Ma) {
                // The Markovian choices are emitted first (merged into a single row). Discovering their successors first, too, makes the
                // sequential BFS order coincide with the canonical order (which follows the rows). Each guard is still evaluated at most once
                // since the two filters are disjoint.
                expandEdges(EdgeFilter::WithRate, idOf);
                expandEdges(EdgeFilter::WithoutRate, idOf);
            } else {
                expandEdges(EdgeFilter::All, idOf);
            }
            if (!choices.empty()) {
                flags |= emitChoices(segment);
                segment.stateFlags.push_back(flags);
                return;
            }
            flags |= stateflags::Deadlock;
        } else {
            flags |= isTerminal ? stateflags::Terminal : stateflags::Unexplored;
        }
        if (model.kind == ModelKind::Ma) {
            flags |= stateflags::Markovian;  // to avoid Zeno behavior
        }
        segment.stateFlags.push_back(flags);
        if (model.kind == ModelKind::Smg) {
            segment.statePlayers.push_back(storm::storage::INVALID_PLAYER_INDEX);
        }
        emitSelfLoop(segment, id);
    }

    std::string stateToString(uint64_t const* state) const {
        return model.stateToString(state);
    }

   private:
    enum class EdgeFilter { All, WithRate, WithoutRate };

    struct ScratchChoice {
        uint64_t action;
        bool markovian;
        Real weight;  // DTMC: weight for resolving nondeterminism; CTMC/MA: total exit rate
        uint32_t entriesBegin, entriesEnd;
        uint32_t originsBegin, originsEnd;
        uint32_t rewardsBegin;
        storm::storage::PlayerIndex player;
    };

    void resetChoices() {
        choices.clear();
        entries.clear();
        origins.clear();
        choiceRewards.clear();
    }

    inline bool passesFilter(CompiledEdge const& edge, EdgeFilter filter) const {
        return filter == EdgeFilter::All || ((filter == EdgeFilter::WithRate) == edge.hasRate);
    }

    inline bool isEnabled(uint32_t e) {
        if (edgeStamp[e] != stamp) {
            edgeStamp[e] = stamp;
            auto const& edge = model.edges[e];
            edgeEnabled[e] = edge.passesPrefilter(currentState) &&
                             (edge.guardIsPrefilter || evaluator.evaluateBool(edge.guard, {currentState, model.transientDefaults.data()}));
        }
        return edgeEnabled[e] != 0;
    }

    template<typename IdOf>
    void expandEdges(EdgeFilter filter, IdOf& idOf) {
        if (++stamp == 0) {
            std::fill(edgeStamp.begin(), edgeStamp.end(), 0);
            stamp = 1;
        }
        // Edges that are taken independently (silent edges in a parallel composition or all edges of a single automaton)
        for (uint32_t ae : model.independentActionEdges) {
            auto const& actionEdges = model.actionEdges[ae];
            auto [it, ite] = actionEdges.edgesAt(locations[actionEdges.automaton], currentState);
            for (; it != ite; ++it) {
                auto const& edge = model.edges[*it];
                if (passesFilter(edge, filter) && isEnabled(*it)) {
                    combination.assign(1, *it);
                    expandCombination(edge.actionIndex, edge.player, false, idOf);
                }
            }
        }
        if (model.syncVectors.empty()) {
            return;
        }
        // Synchronizing edges: collect the candidate sync vectors
        candidateVectors.clear();
        for (uint64_t i = 0; i < model.automata.size(); ++i) {
            auto const& ca = model.automata[i];
            candidateVectors.insert(candidateVectors.end(), ca.candidateSyncVectors.begin() + ca.candidateSyncVectorOffsets[locations[i]],
                                    ca.candidateSyncVectors.begin() + ca.candidateSyncVectorOffsets[locations[i] + 1]);
        }
        std::sort(candidateVectors.begin(), candidateVectors.end());
        for (uint32_t v : candidateVectors) {
            auto const& sv = model.syncVectors[v];
            enabledEdges.clear();
            enabledOffsets.clear();
            enabledOffsets.push_back(0);
            bool productive = true;
            for (uint32_t p : sv.participants) {
                auto const& actionEdges = model.actionEdges[p];
                auto [it, ite] = actionEdges.edgesAt(locations[actionEdges.automaton], currentState);
                for (; it != ite; ++it) {
                    if (passesFilter(model.edges[*it], filter) && isEnabled(*it)) {
                        enabledEdges.push_back(*it);
                    }
                }
                if (enabledEdges.size() == enabledOffsets.back()) {
                    productive = false;
                    break;
                }
                enabledOffsets.push_back(static_cast<uint32_t>(enabledEdges.size()));
            }
            if (!productive) {
                continue;
            }
            uint64_t const k = sv.participants.size();
            comboCounters.assign(k, 0);
            while (true) {
                combination.resize(k);
                for (uint64_t j = 0; j < k; ++j) {
                    combination[j] = enabledEdges[enabledOffsets[j] + comboCounters[j]];
                }
                expandCombination(sv.outputAction, sv.player, sv.mayHaveWriteConflicts, idOf);
                uint64_t j = 0;
                for (; j < k; ++j) {
                    if (++comboCounters[j] < enabledOffsets[j + 1] - enabledOffsets[j]) {
                        break;
                    }
                    comboCounters[j] = 0;
                }
                if (j == k) {
                    break;
                }
            }
        }
    }

    /// Expands the combination of edges stored in 'combination' into a new choice.
    template<typename IdOf>
    void expandCombination(uint64_t action, storm::storage::PlayerIndex player, bool checkWriteConflicts, IdOf& idOf) {
        EvaluationContext<Arithmetic> preCtx{currentState, model.transientDefaults.data()};
        uint64_t const k = combination.size();
        ScratchChoice choice;
        choice.action = action;
        choice.player = player;
        choice.markovian = false;
        choice.weight = one;
        bool hasRate = false;
        Real rateProduct = one;
        for (uint32_t e : combination) {
            auto const& edge = model.edges[e];
            if (edge.hasRate) {
                if (!model.ratesAtDestinations) {
                    rateProduct *= evaluator.evaluateReal(edge.rate, preCtx);
                }
                hasRate = true;
            }
        }
        if (hasRate) {
            switch (model.kind) {
                case ModelKind::Dtmc:
                    choice.weight = rateProduct;  // the weight of the edge (JANI: resolves nondeterminism in DTMCs)
                    rateProduct = one;
                    break;
                case ModelKind::Ctmc:
                    break;
                case ModelKind::Ma:
                    STORM_LOG_THROW(k == 1, storm::exceptions::WrongFormatException, "Markovian edges in Markov automata must not synchronize with other edges.");
                    choice.markovian = true;
                    break;
                default:
                    STORM_LOG_THROW(false, storm::exceptions::WrongFormatException, "Edges with rates are not allowed in discrete-time nondeterministic models.");
            }
        }
        choice.entriesBegin = static_cast<uint32_t>(entries.size());
        choice.originsBegin = static_cast<uint32_t>(origins.size());
        if (model.buildChoiceOrigins) {
            for (uint32_t e : combination) {
                origins.push_back(model.edges[e].originEncoding);
            }
        }
        choice.originsEnd = static_cast<uint32_t>(origins.size());
        choice.rewardsBegin = static_cast<uint32_t>(choiceRewards.size());
        choiceRewards.resize(choiceRewards.size() + actionRewardModels.size(), zero);

        if (!actionRewardModels.empty()) {
            // Rewards that depend on the source state and the action
            for (uint64_t r = 0; r < actionRewardModels.size(); ++r) {
                if (auto const& rewards = model.rewardModels[actionRewardModels[r]].actionRewards; rewards && action < rewards->size() && (*rewards)[action]) {
                    choiceRewards[choice.rewardsBegin + r] = evaluator.evaluateReal(*(*rewards)[action], preCtx);
                }
            }
        }

        if (onlySelfLoops) {
            entries.emplace_back(currentStateId, one);
            choice.entriesEnd = static_cast<uint32_t>(entries.size());
            choices.push_back(choice);
            return;
        }

        // Iterate over all combinations of destinations
        destCounters.assign(k, 0);
        destinationsOfCombination.resize(k);
        levelCursor.resize(k);
        Real probabilitySum = zero;
        while (true) {
            Real probability = one;
            for (uint64_t j = 0; j < k; ++j) {
                auto const& edge = model.edges[combination[j]];
                destinationsOfCombination[j] = &model.destinations[edge.destinationsBegin + destCounters[j]];
                probability *= evaluator.evaluateReal(destinationsOfCombination[j]->probability, preCtx);
                if (storm::utility::isZero(probability)) {
                    break;
                }
            }
            if (!storm::utility::isZero(probability)) {
                checkFinite(probability, "probability or rate");
                applyDestinations(k, checkWriteConflicts);
                uint32_t const targetId = idOf(successorPointer);
                entries.emplace_back(targetId, hasRate && model.kind != ModelKind::Dtmc ? Real(probability * rateProduct) : probability);
                if (model.explorationChecks || model.ratesAtDestinations) {
                    STORM_LOG_THROW(!model.explorationChecks || probability >= zero, storm::exceptions::WrongFormatException,
                                    "Negative probability or rate " << probability << " in state " << model.stateToString(currentState) << ".");
                    probabilitySum += probability;
                }
                if (!actionRewardModels.empty()) {
                    EvaluationContext<Arithmetic> postCtx{successorPointer, postTransientsPointer};
                    for (uint64_t r = 0; r < actionRewardModels.size(); ++r) {
                        if (auto const& reward = model.rewardModels[actionRewardModels[r]].destinationReward) {
                            choiceRewards[choice.rewardsBegin + r] += probability * evaluator.evaluateReal(*reward, postCtx);
                        }
                    }
                }
            }
            uint64_t j = 0;
            for (; j < k; ++j) {
                auto const& edge = model.edges[combination[j]];
                if (++destCounters[j] < edge.destinationsEnd - edge.destinationsBegin) {
                    break;
                }
                destCounters[j] = 0;
            }
            if (j == k) {
                break;
            }
        }
        bool const probabilitySumIsRate = hasRate && model.ratesAtDestinations;
        if (model.explorationChecks && !probabilitySumIsRate) {
            bool ok;
            if constexpr (Arithmetic::IsExact) {
                ok = probabilitySum == one;
            } else {
                ok = std::abs(probabilitySum - one) <= model.stochasticTolerance;
            }
            STORM_LOG_THROW(ok, storm::exceptions::WrongFormatException,
                            "Probabilities do not sum to one for some edge (actually sum to " << probabilitySum << ") in state "
                                                                                              << model.stateToString(currentState) << ".");
        }
        if (hasRate && model.kind != ModelKind::Dtmc) {
            choice.weight = probabilitySumIsRate ? probabilitySum : rateProduct;
        }
        if (hasRate) {
            checkFinite(choice.weight, "rate");
        }
        for (uint64_t r = choice.rewardsBegin; r < choiceRewards.size(); ++r) {
            checkFinite(choiceRewards[r], "action reward");
        }
        choice.entriesEnd = static_cast<uint32_t>(entries.size());
        choices.push_back(choice);
    }

    /// Floating point computations might yield infinity or NaN (e.g. due to a division by zero), which is not a valid probability, rate, or reward.
    inline void checkFinite(Real const& value, char const* description) const {
        if constexpr (!Arithmetic::IsExact) {
            STORM_LOG_THROW(std::isfinite(value), storm::exceptions::WrongFormatException,
                            "The " << description << " " << value << " in state " << model.stateToString(currentState) << " is not finite.");
        }
    }

    /// Carries out the given assignment to a state variable. Right-hand sides are read from ctx.
    inline void writeStateAssignment(uint64_t* target, CompiledAssignment const& assignment, EvaluationContext<Arithmetic> const& ctx, bool& outOfBounds) {
        switch (assignment.shape) {
            case CompiledAssignment::Shape::Constant:
                writeStateVariable(target, assignment.index, assignment.constant, outOfBounds);
                return;
            case CompiledAssignment::Shape::VarPlusConst:
                if (int64_t v; !__builtin_add_overflow(layout.getVariable(assignment.source).read(ctx.words), assignment.constant, &v)) {
                    writeStateVariable(target, assignment.index, v, outOfBounds);
                    return;
                }
                break;  // overflow: let the evaluator report it
            case CompiledAssignment::Shape::General:
                break;
        }
        writeStateVariable(target, assignment.index, Arithmetic::toInt(evaluator.evaluate(assignment.value, ctx)), outOfBounds);
    }

    inline void writeStateVariable(uint64_t* target, uint32_t varIndex, int64_t v, bool& outOfBounds) {
        auto const& pv = layout.getVariable(varIndex);
        if (!pv.inBounds(v)) {
            STORM_LOG_THROW(model.addOutOfBoundsState, storm::exceptions::WrongFormatException,
                            "The assignment of value " << v << " to variable '" << pv.name() << "' is out of bounds [" << pv.lower << ", " << pv.upper
                                                       << "] (in state " << model.stateToString(currentState) << ").");
            outOfBounds = true;
            return;
        }
        pv.write(target, v);
    }

    inline void writeTransient(Value* transients, uint32_t slot, Value const& value) {
        if (model.explorationChecks && model.transientIntegerBounds[slot]) {
            int64_t const v = Arithmetic::toInt(value);
            auto const& [lower, upper] = *model.transientIntegerBounds[slot];
            STORM_LOG_THROW(v >= lower && v <= upper, storm::exceptions::WrongFormatException,
                            "The assignment of value " << v << " to transient variable '" << model.transientVariables.getVariable(slot).getName()
                                                       << "' is out of bounds.");
        }
        transients[slot] = value;
    }

    inline void markWrite(uint32_t varIndex) {
        STORM_LOG_THROW(writeStamp[varIndex] != writeStampValue, storm::exceptions::WrongFormatException,
                        "Multiple writes to variable '" << layout.getVariable(varIndex).name() << "' in synchronizing edges (in state "
                                                        << model.stateToString(currentState) << ").");
        writeStamp[varIndex] = writeStampValue;
    }

    /// Applies the destinations in destinationsOfCombination[0..k) to the current state. Sets successorPointer and postTransientsPointer.
    void applyDestinations(uint64_t k, bool checkWriteConflicts) {
        bool anyTransient = false;
        bool anyMultiLevel = false;
        std::optional<int64_t> commonLevel;
        for (uint64_t j = 0; j < k; ++j) {
            auto const* dest = destinationsOfCombination[j];
            anyTransient |= dest->hasTransientAssignments;
            anyMultiLevel |= dest->hasMultipleLevels;
            if (dest->levelsBegin != dest->levelsEnd) {
                // Destinations of synchronizing edges whose assignments are on different levels need the general case.
                int64_t const level = model.levels[dest->levelsBegin].level;
                anyMultiLevel |= commonLevel.has_value() && *commonLevel != level;
                commonLevel = level;
            }
        }
        bool outOfBounds = false;
        uint64_t* succ = successor.data();
        copyState<Words>(succ, currentState, size);
        if (model.hasLocations) {
            for (uint64_t j = 0; j < k; ++j) {
                auto const& edge = model.edges[combination[j]];
                layout.getVariable(model.automata[edge.automaton].locationVariable).write(succ, destinationsOfCombination[j]->targetLocation);
            }
        }
        postTransientsPointer = model.transientDefaults.data();
        if (anyTransient) {
            std::copy(model.transientDefaults.begin(), model.transientDefaults.end(), postTransients.begin());
            postTransientsPointer = postTransients.data();
        }

        if (!anyMultiLevel) {
            // Fast path: a single (atomic) set of assignments. All right-hand sides are evaluated in the current state.
            EvaluationContext<Arithmetic> ctx{currentState, model.transientDefaults.data()};
            if (checkWriteConflicts) {
                newWriteStamp();
            }
            for (uint64_t j = 0; j < k; ++j) {
                auto const* dest = destinationsOfCombination[j];
                for (uint32_t l = dest->levelsBegin; l < dest->levelsEnd; ++l) {
                    auto const& level = model.levels[l];
                    for (uint32_t a = level.begin; a < level.end; ++a) {
                        auto const& assignment = model.assignments[a];
                        if (assignment.target == CompiledAssignment::Target::StateVariable) {
                            if (checkWriteConflicts) {
                                markWrite(assignment.index);
                            }
                            writeStateAssignment(succ, assignment, ctx, outOfBounds);
                        } else if (assignment.target == CompiledAssignment::Target::TransientVariable) {
                            writeTransient(postTransients.data(), assignment.index, evaluator.evaluate(assignment.value, ctx));
                        } else {
                            writeArrayElement(succ, assignment, ctx, checkWriteConflicts, outOfBounds);
                        }
                    }
                }
            }
        } else {
            // General case: assignment levels are processed in ascending order. Each level reads the values produced by the previous levels.
            for (uint64_t j = 0; j < k; ++j) {
                levelCursor[j] = destinationsOfCombination[j]->levelsBegin;
            }
            if (!anyTransient) {
                std::copy(model.transientDefaults.begin(), model.transientDefaults.end(), postTransients.begin());
                postTransientsPointer = postTransients.data();
            }
            while (true) {
                int64_t currentLevel = std::numeric_limits<int64_t>::max();
                for (uint64_t j = 0; j < k; ++j) {
                    if (levelCursor[j] < destinationsOfCombination[j]->levelsEnd) {
                        currentLevel = std::min(currentLevel, model.levels[levelCursor[j]].level);
                    }
                }
                if (currentLevel == std::numeric_limits<int64_t>::max()) {
                    break;
                }
                // Snapshot of the values before this level
                copyState<Words>(levelState.data(), succ, size);
                std::copy(postTransients.begin(), postTransients.end(), levelTransients.begin());
                EvaluationContext<Arithmetic> ctx{levelState.data(), levelTransients.data()};
                if (checkWriteConflicts) {
                    newWriteStamp();
                }
                for (uint64_t j = 0; j < k; ++j) {
                    if (levelCursor[j] < destinationsOfCombination[j]->levelsEnd && model.levels[levelCursor[j]].level == currentLevel) {
                        auto const& level = model.levels[levelCursor[j]];
                        for (uint32_t a = level.begin; a < level.end; ++a) {
                            auto const& assignment = model.assignments[a];
                            if (assignment.target == CompiledAssignment::Target::StateVariable) {
                                if (checkWriteConflicts) {
                                    markWrite(assignment.index);
                                }
                                writeStateAssignment(succ, assignment, ctx, outOfBounds);
                            } else if (assignment.target == CompiledAssignment::Target::TransientVariable) {
                                writeTransient(postTransients.data(), assignment.index, evaluator.evaluate(assignment.value, ctx));
                            } else {
                                writeArrayElement(succ, assignment, ctx, checkWriteConflicts, outOfBounds);
                            }
                        }
                        ++levelCursor[j];
                    }
                }
            }
        }
        successorPointer = outOfBounds ? outOfBoundsState.data() : succ;
    }

    /// Retrieves the state variable or transient slot that is accessed by the given assignment to an array element.
    uint32_t resolveArrayElement(CompiledAssignment const& assignment, EvaluationContext<Arithmetic> const& ctx) {
        auto const& access = model.arrayAccesses[assignment.index];
        uint64_t position = 0;
        uint32_t element = CompiledArrayAccess::NoElement;
        bool inBounds = true;
        for (auto const& index : access.indices) {
            int64_t const value = evaluator.evaluateInt(index.value, ctx);
            inBounds &= value >= 0 && value < index.size;
            position += inBounds ? static_cast<uint64_t>(value) * index.stride : 0;
        }
        if (inBounds) {
            element = access.elements[position];
        }
        STORM_LOG_THROW(element != CompiledArrayAccess::NoElement, storm::exceptions::OutOfRangeException,
                        "Assignment to array '" << access.arrayName << "' uses an index that is out of bounds (in state " << model.stateToString(currentState)
                                                << ").");
        return element;
    }

    /// Executes an assignment to an array element
    void writeArrayElement(uint64_t* succ, CompiledAssignment const& assignment, EvaluationContext<Arithmetic> const& ctx, bool checkWriteConflicts,
                           bool& outOfBounds) {
        CompiledAssignment elementAssignment = assignment;
        elementAssignment.index = resolveArrayElement(assignment, ctx);
        if (model.arrayAccesses[assignment.index].isTransient) {
            writeTransient(postTransients.data(), elementAssignment.index, evaluator.evaluate(assignment.value, ctx));
        } else {
            if (checkWriteConflicts) {
                markWrite(elementAssignment.index);
            }
            writeStateAssignment(succ, elementAssignment, ctx, outOfBounds);
        }
    }

    void newWriteStamp() {
        if (++writeStampValue == 0) {
            std::fill(writeStamp.begin(), writeStamp.end(), 0);
            writeStampValue = 1;
        }
    }

    void emitSelfLoop(MatrixSegment<Real>& segment, uint32_t id) {
        segment.rowIndications.push_back(segment.entries.size());
        segment.entries.emplace_back(id, one);
        for (auto& v : segment.choiceRewards) {
            v.push_back(zero);
        }
        if (model.buildChoiceLabels) {
            segment.choiceLabelBegin.push_back(segment.choiceLabelPool.size());
        }
        if (model.buildChoiceOrigins) {
            segment.choiceOriginBegin.push_back(segment.choiceOriginPool.size());
        }
    }

    /// Writes the choices of the current state to the segment (merging choices as required by the model type). Returns state flags.
    uint8_t emitChoices(MatrixSegment<Real>& segment) {
        uint8_t flags = 0;
        auto emit = [&](std::vector<uint32_t> const& group, std::vector<Real> const* factors) {
            uint64_t const rowStart = segment.entries.size();
            segment.rowIndications.push_back(rowStart);
            for (uint64_t g = 0; g < group.size(); ++g) {
                auto const& c = choices[group[g]];
                for (uint32_t i = c.entriesBegin; i < c.entriesEnd; ++i) {
                    segment.entries.emplace_back(entries[i].first, factors ? Real(entries[i].second * (*factors)[g]) : entries[i].second);
                }
            }
            if (!keepGenerationOrder) {
                auto* begin = segment.entries.data() + rowStart;
                auto* newEnd = sortAndMergeRow(begin, segment.entries.data() + segment.entries.size());
                segment.entries.resize(newEnd - segment.entries.data());
            }
            for (uint64_t r = 0; r < actionRewardModels.size(); ++r) {
                Real sum = zero;
                for (uint64_t g = 0; g < group.size(); ++g) {
                    Real const& value = choiceRewards[choices[group[g]].rewardsBegin + r];
                    sum += rewardFactors.empty() ? value : Real(value * rewardFactors[g]);
                }
                segment.choiceRewards[r].push_back(sum);
            }
            if (model.buildChoiceLabels) {
                segment.choiceLabelBegin.push_back(segment.choiceLabelPool.size());
                uint64_t const start = segment.choiceLabelPool.size();
                for (auto g : group) {
                    if (choices[g].action != SilentActionIndex) {
                        segment.choiceLabelPool.push_back(static_cast<uint32_t>(choices[g].action));
                    }
                }
                std::sort(segment.choiceLabelPool.begin() + start, segment.choiceLabelPool.end());
                segment.choiceLabelPool.erase(std::unique(segment.choiceLabelPool.begin() + start, segment.choiceLabelPool.end()),
                                              segment.choiceLabelPool.end());
            }
            if (model.buildChoiceOrigins) {
                segment.choiceOriginBegin.push_back(segment.choiceOriginPool.size());
                uint64_t const start = segment.choiceOriginPool.size();
                for (auto g : group) {
                    segment.choiceOriginPool.insert(segment.choiceOriginPool.end(), origins.begin() + choices[g].originsBegin,
                                                    origins.begin() + choices[g].originsEnd);
                }
                std::sort(segment.choiceOriginPool.begin() + start, segment.choiceOriginPool.end());
                segment.choiceOriginPool.erase(std::unique(segment.choiceOriginPool.begin() + start, segment.choiceOriginPool.end()),
                                               segment.choiceOriginPool.end());
            }
        };

        group.clear();
        rewardFactors.clear();
        if (model.isDeterministic()) {
            for (uint32_t c = 0; c < choices.size(); ++c) {
                group.push_back(c);
            }
            if (choices.size() > 1) {
                if (model.addOverlappingGuardsLabel) {
                    flags |= stateflags::OverlappingGuards;
                }
                Real total = zero;
                for (auto const& c : choices) {
                    total += c.weight;
                }
                factors.clear();
                for (auto const& c : choices) {
                    if (model.kind == ModelKind::Dtmc) {
                        factors.push_back(c.weight / total);
                    }
                    rewardFactors.push_back(c.weight / total);
                }
                emit(group, model.kind == ModelKind::Dtmc ? &factors : nullptr);
            } else {
                emit(group, nullptr);
            }
            return flags;
        }
        if (model.kind == ModelKind::Ma) {
            for (uint32_t c = 0; c < choices.size(); ++c) {
                if (choices[c].markovian) {
                    group.push_back(c);
                }
            }
            if (!group.empty()) {
                flags |= stateflags::Markovian;
                emit(group, nullptr);
            }
        }
        if (model.kind == ModelKind::Smg) {
            segment.statePlayers.push_back(getUniquePlayer());
        }
        for (uint32_t c = 0; c < choices.size(); ++c) {
            if (!choices[c].markovian) {
                group.assign(1, c);
                emit(group, nullptr);
            }
        }
        return flags;
    }

    /// Retrieves the player that owns all choices of the current state.
    storm::storage::PlayerIndex getUniquePlayer() const {
        auto const player = choices.front().player;
        for (auto const& c : choices) {
            STORM_LOG_THROW(c.player != storm::storage::INVALID_PLAYER_INDEX, storm::exceptions::WrongFormatException,
                            "The " << (c.action == SilentActionIndex ? std::string("module of an unlabeled command") : "action '" + model.getActionName(c.action) + "'")
                                   << " that is enabled in state " << model.stateToString(currentState) << " is not owned by any player.");
            STORM_LOG_THROW(c.player == player, storm::exceptions::WrongFormatException,
                            "The player for state " << model.stateToString(currentState) << " is not unique. At least one choice is owned by player '" << player
                                                    << "' while another is owned by player '" << c.player << "'.");
        }
        return player;
    }

    CompiledModel<Arithmetic> const& model;
    StateLayout const& layout;
    CompiledExpressionEvaluator<Arithmetic> evaluator;
    StateSize<Words> size;
    Real one, zero;
    bool keepGenerationOrder{false};

    std::vector<uint64_t> stateRewardModels, actionRewardModels;
    uint64_t labelBytes;
    std::optional<uint64_t> outOfBoundsVariable;

    uint64_t const* currentState{nullptr};
    uint32_t currentStateId{0};
    bool onlySelfLoops{false};  // if true, each choice is replaced by a self-loop
    std::vector<Value> stateTransients, postTransients, levelTransients;
    std::vector<uint64_t> successor, levelState, outOfBoundsState;
    uint64_t const* successorPointer{nullptr};
    Value const* postTransientsPointer{nullptr};
    std::vector<uint32_t> locations;

    // guard cache
    std::vector<uint32_t> edgeStamp;
    std::vector<uint8_t> edgeEnabled;
    uint32_t stamp{0};
    // write conflict detection
    std::vector<uint32_t> writeStamp;
    uint32_t writeStampValue{0};

    // scratch for synchronization
    std::vector<uint32_t> candidateVectors, enabledEdges, enabledOffsets, comboCounters, combination, destCounters;
    std::vector<CompiledDestination const*> destinationsOfCombination;
    std::vector<uint32_t> levelCursor;

    // scratch for choices of the current state
    std::vector<ScratchChoice> choices;
    std::vector<std::pair<uint32_t, Real>> entries;
    std::vector<uint64_t> origins;
    std::vector<Real> choiceRewards;
    std::vector<uint32_t> group;
    std::vector<Real> factors, rewardFactors;
};

}  // namespace storm::builder::sparsemodel
