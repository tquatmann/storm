#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <type_traits>
#include <vector>

#include "storm/builder/sparsemodel/CompiledModel.h"
#include "storm/builder/sparsemodel/Numbers.h"
#include "storm/builder/sparsemodel/StateStorage.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/exceptions/OutOfRangeException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/storage/SparseMatrix.h"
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
template<typename Number>
struct MatrixSegment {
    using Entry = storm::storage::MatrixEntry<uint64_t, Number>;

    uint64_t firstState{0};

    // Per state
    std::vector<uint64_t> rowGroupIndices;  // first row of each state
    std::vector<uint8_t> stateFlags;
    std::vector<std::vector<Number>> stateRewards;          // per state reward model
    std::vector<storm::storage::PlayerIndex> statePlayers;  // only for games
    std::vector<uint8_t> stateLabels;                       // labelBytes per state (bit l%8 of byte l/8 is set iff label l holds)
    uint64_t labelBytes{0};

    // Per row (choice)
    std::vector<uint64_t> rowIndications;            // first entry of each row
    std::vector<std::vector<Number>> choiceRewards;  // per action reward model
    std::vector<uint64_t> choiceLabelBegin;          // only if choice labels are built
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
        uint64_t result = bytes(rowGroupIndices) + bytes(stateFlags) + bytes(statePlayers) + bytes(stateLabels) + bytes(rowIndications) +
                          bytes(choiceLabelBegin) + bytes(choiceLabelPool) + bytes(choiceOriginBegin) + bytes(choiceOriginPool) + bytes(entries);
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

/// Retrieves the state variable or transient slot that is accessed by the given assignment to an array element.
/// @param state the state that is currently explored (for error messages)
template<typename Arithmetic>
uint32_t resolveArrayElement(CompiledModel<Arithmetic> const& model, CompiledExpressionEvaluator<Arithmetic>& evaluator, CompiledAssignment const& assignment,
                             EvaluationContext<Arithmetic> const& ctx, uint64_t const* state) {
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
                    "Assignment to array '" << access.arrayName << "' uses an index that is out of bounds (in state " << model.stateToString(state) << ").");
    return element;
}

/// The context for evaluating numbers of the given type
template<typename Arithmetic, typename Number>
using NumberContext = std::conditional_t<numberDomainOf<Number> == NumberDomain::RationalFunctions, ParametricEvaluationContext, EvaluationContext<Arithmetic>>;

/// The values of all transient variables, indexed by their slots.
template<typename Arithmetic, typename Number>
struct TransientValues {
    static constexpr bool IsParametric = numberDomainOf<Number> == NumberDomain::RationalFunctions;
    std::vector<typename Arithmetic::Value> values;
    std::vector<storm::RationalFunction> parametricValues;  // only relevant for variables that depend on parameters. Empty if there are no parameters.

    /// Initializes all variables with their default value
    explicit TransientValues(CompiledModel<Arithmetic> const& model) : values(model.transientDefaults) {
        if constexpr (IsParametric) {
            for (uint64_t slot = 0; slot < values.size(); ++slot) {
                parametricValues.push_back(model.isParametricTransientVariable(slot)
                                               ? storm::utility::convertNumber<storm::RationalFunction>(Arithmetic::toReal(values[slot]))
                                               : storm::RationalFunction());
            }
        }
    }

    inline void copyFrom(TransientValues const& other) {
        std::copy(other.values.begin(), other.values.end(), values.begin());
        if constexpr (IsParametric) {
            std::copy(other.parametricValues.begin(), other.parametricValues.end(), parametricValues.begin());
        }
    }

    /// The context for evaluating expressions in the given state with these values.
    inline NumberContext<Arithmetic, Number> context(uint64_t const* state) const {
        if constexpr (IsParametric) {
            return {{state, values.data()}, parametricValues.data()};
        } else {
            return {state, values.data()};
        }
    }
};

/// Evaluates a probability, rate, or reward.
template<typename Number, typename Arithmetic>
inline Number evaluateNumber(CompiledModel<Arithmetic> const& model, CompiledExpressionEvaluator<Arithmetic>& evaluator, CompiledNumber const& number,
                             NumberContext<Arithmetic, Number> const& ctx) {
    if constexpr (numberDomainOf<Number> == NumberDomain::Reals) {
        return evaluator.evaluateReal(number.value, ctx);
    } else if constexpr (numberDomainOf<Number> == NumberDomain::Intervals) {
        auto const lower = evaluator.evaluateReal(number.value, ctx);
        auto const upper = number.hasExtension() ? evaluator.evaluateReal(model.upperBounds[number.extension], ctx) : lower;
        STORM_LOG_THROW(numbers::isFinite(lower) && numbers::isFinite(upper) && lower <= upper, storm::exceptions::WrongFormatException,
                        "Invalid interval [" << lower << ", " << upper << "] in state " << model.stateToString(ctx.words) << ".");
        return Number(lower, upper);
    } else {
        return number.hasExtension() ? model.parametricExpressions->evaluate(number.extension, evaluator, ctx)
                                     : storm::utility::convertNumber<Number>(evaluator.evaluateReal(number.value, ctx));
    }
}

/// Evaluates the right-hand side of the given assignment and writes the value of the given transient variable.
/// Checks the bounds of the variable if this is requested in the options.
template<typename Arithmetic, typename Number>
inline void writeTransientVariable(CompiledModel<Arithmetic> const& model, CompiledExpressionEvaluator<Arithmetic>& evaluator,
                                   TransientValues<Arithmetic, Number>& transients, uint32_t slot, CompiledAssignment const& assignment,
                                   NumberContext<Arithmetic, Number> const& ctx) {
    if constexpr (numberDomainOf<Number> == NumberDomain::RationalFunctions) {
        if (model.isParametricTransientVariable(slot)) {
            transients.parametricValues[slot] = evaluateNumber<Number>(model, evaluator, CompiledNumber{assignment.value, assignment.source}, ctx);
            return;
        }
    }
    auto const value = evaluator.evaluate(assignment.value, ctx);
    if (model.explorationChecks && model.transientIntegerBounds[slot]) {
        int64_t const v = Arithmetic::toInt(value);
        auto const& [lower, upper] = *model.transientIntegerBounds[slot];
        STORM_LOG_THROW(
            v >= lower && v <= upper, storm::exceptions::WrongFormatException,
            "The assignment of value " << v << " to transient variable '" << model.transientVariables.getVariable(slot).getName() << "' is out of bounds.");
    }
    transients.values[slot] = value;
}

/*!
 * Computes the values of the transient variables in the given state: the transient values of the current locations or the default values.
 * @param locations the current location of each automaton
 */
template<typename Arithmetic, typename Number>
void computeStateTransients(CompiledModel<Arithmetic> const& model, CompiledExpressionEvaluator<Arithmetic>& evaluator, uint64_t const* state,
                            std::vector<uint32_t> const& locations, TransientValues<Arithmetic, Number> const& defaults,
                            TransientValues<Arithmetic, Number>& transients) {
    auto const ctx = defaults.context(state);
    transients.copyFrom(defaults);
    for (uint64_t i = 0; i < model.automata.size(); ++i) {
        auto const& automaton = model.automata[i];
        for (uint32_t a = automaton.locationTransientOffsets[locations[i]]; a < automaton.locationTransientOffsets[locations[i] + 1]; ++a) {
            auto const& assignment = model.assignments[a];
            uint32_t const slot = assignment.target == CompiledAssignment::Target::ArrayElement ? resolveArrayElement(model, evaluator, assignment, ctx, state)
                                                                                                : assignment.index;
            writeTransientVariable(model, evaluator, transients, slot, assignment, ctx);
        }
    }
}

/// Decides whether the choices with the given action are considered in the given state.
using ActionFilter = std::function<bool(uint64_t const* state, uint64_t actionIndex)>;

/*!
 * Computes the behavior of states. Each thread owns one expander.
 * @tparam Number The type of probabilities, rates, and rewards. Must fit to the number domain of the model.
 */
template<typename Arithmetic, typename Number, unsigned Words>
class StateExpander {
   public:
    using Context = NumberContext<Arithmetic, Number>;
    using Segment = MatrixSegment<Number>;

    StateExpander(CompiledModel<Arithmetic> const& model)
        : model(model),
          layout(model.getLayout()),
          evaluator(model.expressionCode),
          size(layout.getNumberOfWords()),
          defaultTransients(model),
          stateTransients(model),
          postTransients(model),
          levelTransients(model),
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
        STORM_LOG_ASSERT(model.numberDomain == numberDomainOf<Number>, "Unexpected number type.");
        labelBytes = (model.labels.size() + 7) / 8;
        if (auto oob = layout.getOutOfBoundsVariableIndex()) {
            layout.getVariable(*oob).write(outOfBoundsState.data(), 1);
            outOfBoundsVariable = *oob;
        }
        one = storm::utility::one<Number>();
        zero = storm::utility::zero<Number>();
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
    /// Retrieves how many choices were merged into the first row of the most recently expanded state. All other rows correspond to just one choice.
    uint64_t getNumberOfMergedChoices() const {
        return numberOfMergedChoices;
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

    /// If set, only choices whose action passes the filter are considered. The filter is called at most once for each state and each enabled action.
    void setActionFilter(ActionFilter const& filter) {
        actionFilter = filter;
    }

    /*!
     * Explores the given state and appends its behavior to the segment. States without choices (deadlocks, terminal and unexplored states) get a self-loop.
     * @param id the id of the state (used for self-loops)
     * @param idOf callable that maps a (packed) successor state to its id (inserting it if necessary)
     * @param expand if false, the state is not expanded (e.g. because the state limit is reached)
     */
    template<typename IdOf>
    void explore(uint32_t id, uint64_t const* state, Segment& segment, IdOf&& idOf, bool expand = true) {
        currentState = state;
        uint8_t flags = 0;
        if (model.hasLocations) {
            for (uint64_t i = 0; i < model.automata.size(); ++i) {
                locations[i] = static_cast<uint32_t>(layout.getVariable(model.automata[i].locationVariable).read(state));
            }
        }

        // The artificial out-of-bounds state is not a state of the model: it has neither rewards nor labels.
        bool const isOutOfBounds = outOfBoundsVariable.has_value() && layout.getVariable(*outOfBoundsVariable).read(state) != 0;

        // Transient variable values in this state
        Context stateCtx = defaultTransients.context(state);
        sourceTransients = &defaultTransients;
        if ((model.needsLocationTransientsForState || model.needsLocationTransientsForEdges) && !isOutOfBounds) {
            computeStateTransients(model, evaluator, state, locations, defaultTransients, stateTransients);
            stateCtx = stateTransients.context(state);
            sourceTransients = &stateTransients;
        }

        segment.rowGroupIndices.push_back(segment.rowIndications.size());
        for (uint64_t k = 0; k < stateRewardModels.size(); ++k) {
            segment.stateRewards[k].push_back(isOutOfBounds ? zero : evaluate(*model.rewardModels[stateRewardModels[k]].stateReward, stateCtx));
            checkFinite(segment.stateRewards[k].back(), "state reward");
        }
        if (labelBytes > 0) {
            uint64_t const offset = segment.stateLabels.size();
            segment.stateLabels.resize(offset + labelBytes, 0);
            for (uint64_t l = 0; l < model.labels.size() && !isOutOfBounds; ++l) {
                if (evaluator.evaluateBool(model.labels[l].second, stateCtx)) {
                    segment.stateLabels[offset + l / 8] |= static_cast<uint8_t>(1u << (l % 8));
                }
            }
        }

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
        Number weight;  // DTMC: weight for resolving nondeterminism; CTMC/MA: total exit rate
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
        filteredActions.clear();
    }

    inline Number evaluate(CompiledNumber const& number, Context const& ctx) {
        return evaluateNumber<Number>(model, evaluator, number, ctx);
    }

    inline bool passesActionFilter(uint64_t action) {
        if (!actionFilter) {
            return true;
        }
        auto it = std::find_if(filteredActions.begin(), filteredActions.end(), [action](auto const& entry) { return entry.first == action; });
        if (it == filteredActions.end()) {
            filteredActions.emplace_back(action, actionFilter(currentState, action));
            return filteredActions.back().second;
        }
        return it->second;
    }

    inline bool passesFilter(CompiledEdge const& edge, EdgeFilter filter) const {
        return filter == EdgeFilter::All || ((filter == EdgeFilter::WithRate) == edge.hasRate);
    }

    inline bool isEnabled(uint32_t e) {
        if (edgeStamp[e] != stamp) {
            edgeStamp[e] = stamp;
            auto const& edge = model.edges[e];
            edgeEnabled[e] =
                edge.passesPrefilter(currentState) && (edge.guardIsPrefilter || evaluator.evaluateBool(edge.guard, sourceTransients->context(currentState)));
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
                if (passesFilter(edge, filter) && isEnabled(*it) && passesActionFilter(edge.actionIndex)) {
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
            if (!productive || !passesActionFilter(sv.outputAction)) {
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
        // Rates and probabilities refer to the values of the transient variables in the current state.
        // In contrast, assignments start with the default values (see applyDestinations).
        Context const preCtx = sourceTransients->context(currentState);
        uint64_t const k = combination.size();
        ScratchChoice choice;
        choice.action = action;
        choice.player = player;
        choice.markovian = false;
        choice.weight = one;
        bool hasRate = false;
        Number rateProduct = one;
        for (uint32_t e : combination) {
            auto const& edge = model.edges[e];
            if (edge.hasRate) {
                if (!model.ratesAtDestinations) {
                    Number const rate = evaluate(edge.rate, preCtx);
                    if (numbers::isNegative(rate)) [[unlikely]] {
                        throwNegative(rate, "rate");
                    }
                    rateProduct *= rate;
                }
                hasRate = true;
            }
        }
        if (hasRate) {
            if (storm::utility::isZero(rateProduct)) {
                return;  // an edge with rate (or weight) zero is never taken
            }
            switch (model.kind) {
                case ModelKind::Dtmc:
                    choice.weight = rateProduct;  // the weight of the edge (JANI: resolves nondeterminism in DTMCs)
                    rateProduct = one;
                    break;
                case ModelKind::Ctmc:
                    break;
                case ModelKind::Ma:
                    STORM_LOG_THROW(k == 1, storm::exceptions::WrongFormatException,
                                    "Markovian edges in Markov automata must not synchronize with other edges.");
                    choice.markovian = true;
                    break;
                default:
                    STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                                    "Edges with rates are not allowed in discrete-time nondeterministic models.");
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
                    choiceRewards[choice.rewardsBegin + r] = evaluate(*(*rewards)[action], preCtx);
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
        Number probabilitySum = zero;
        while (true) {
            Number probability = one;
            for (uint64_t j = 0; j < k; ++j) {
                auto const& edge = model.edges[combination[j]];
                destinationsOfCombination[j] = &model.destinations[edge.destinationsBegin + destCounters[j]];
                probability *= evaluate(destinationsOfCombination[j]->probability, preCtx);
                if (storm::utility::isZero(probability)) {
                    break;
                }
            }
            if (!storm::utility::isZero(probability)) {
                checkProbabilityOrRate(probability);
                applyDestinations(k, checkWriteConflicts);
                uint32_t const targetId = idOf(successorPointer);
                entries.emplace_back(targetId, hasRate && model.kind != ModelKind::Dtmc ? Number(probability * rateProduct) : probability);
                if (model.explorationChecks || model.ratesAtDestinations) {
                    probabilitySum += probability;
                }
                if (!actionRewardModels.empty()) {
                    Context const postCtx = postTransientsPointer->context(successorPointer);
                    for (uint64_t r = 0; r < actionRewardModels.size(); ++r) {
                        if (auto const& reward = model.rewardModels[actionRewardModels[r]].destinationReward) {
                            choiceRewards[choice.rewardsBegin + r] += probability * evaluate(*reward, postCtx);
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
        if (model.explorationChecks && !probabilitySumIsRate && !numbers::mightBeOne(probabilitySum, model.stochasticTolerance)) [[unlikely]] {
            throwProbabilitySum(probabilitySum);
        }
        if (hasRate && model.kind != ModelKind::Dtmc) {
            choice.weight = probabilitySumIsRate ? probabilitySum : rateProduct;
        }
        if (hasRate) {
            if (choice.entriesBegin == entries.size()) {
                // The rates of all destinations are zero, i.e., the edge is never taken.
                origins.resize(choice.originsBegin);
                choiceRewards.resize(choice.rewardsBegin);
                return;
            }
            checkFinite(choice.weight, "rate");
        }
        for (uint64_t r = choice.rewardsBegin; r < choiceRewards.size(); ++r) {
            checkFinite(choiceRewards[r], "action reward");
        }
        choice.entriesEnd = static_cast<uint32_t>(entries.size());
        choices.push_back(choice);
    }

    /// Floating point computations might yield infinity or NaN (e.g. due to a division by zero), which is not a valid probability, rate, or reward.
    inline void checkFinite(Number const& value, char const* description) const {
        if constexpr (!Arithmetic::IsExact) {
            if (!numbers::isFinite(value)) [[unlikely]] {
                throwNotFinite(value, description);
            }
        }
    }

    /// Checks that the given (non-zero) probability or rate is finite and not negative.
    inline void checkProbabilityOrRate(Number const& value) const {
        if constexpr (std::is_same_v<Number, double>) {
            // This check is carried out for each transition. Also covers NaN, for which all comparisons are false.
            if (value > 0.0 && value <= std::numeric_limits<double>::max()) [[likely]] {
                return;
            }
        }
        checkFinite(value, "probability or rate");
        if (numbers::isNegative(value)) [[unlikely]] {
            throwNegative(value, "probability or rate");
        }
    }

    // Assembling the error messages is kept out of the (performance critical) functions that detect the errors.
    [[noreturn, gnu::noinline, gnu::cold]] void throwNotFinite(Number const& value, char const* description) const {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                        "The " << description << " " << value << " in state " << model.stateToString(currentState) << " is not finite.");
    }

    [[noreturn, gnu::noinline, gnu::cold]] void throwNegative(Number const& value, char const* description) const {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                        "The " << description << " " << value << " in state " << model.stateToString(currentState) << " is negative.");
    }

    [[noreturn, gnu::noinline, gnu::cold]] void throwOutOfBounds(PackedVariable const& variable, int64_t value) const {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                        "The assignment of value " << value << " to variable '" << variable.name() << "' is out of bounds [" << variable.lower << ", "
                                                   << variable.upper << "] (in state " << model.stateToString(currentState) << ").");
    }

    [[noreturn, gnu::noinline, gnu::cold]] void throwWriteConflict(uint32_t varIndex) const {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                        "Multiple writes to variable '" << layout.getVariable(varIndex).name() << "' in synchronizing edges (in state "
                                                        << model.stateToString(currentState) << ").");
    }

    [[noreturn, gnu::noinline, gnu::cold]] void throwProbabilitySum(Number const& sum) const {
        STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                        "Probabilities do not sum to one for some edge (actually sum to " << sum << ") in state " << model.stateToString(currentState) << ".");
    }

    /// Carries out the given assignment to a state variable. Right-hand sides are read from ctx.
    [[gnu::always_inline]] inline void writeStateAssignment(uint64_t* target, CompiledAssignment const& assignment, EvaluationContext<Arithmetic> const& ctx,
                                                            bool& outOfBounds) {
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

    [[gnu::always_inline]] inline void writeStateVariable(uint64_t* target, uint32_t varIndex, int64_t v, bool& outOfBounds) {
        auto const& pv = layout.getVariable(varIndex);
        if (!pv.inBounds(v)) [[unlikely]] {
            if (!model.addOutOfBoundsState) {
                throwOutOfBounds(pv, v);
            }
            outOfBounds = true;
            return;
        }
        pv.write(target, v);
    }

    inline void markWrite(uint32_t varIndex) {
        if (writeStamp[varIndex] == writeStampValue) [[unlikely]] {
            throwWriteConflict(varIndex);
        }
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
        postTransientsPointer = &defaultTransients;
        if (anyTransient) {
            postTransients.copyFrom(defaultTransients);
            postTransientsPointer = &postTransients;
        }

        if (!anyMultiLevel) {
            // Fast path: a single (atomic) set of assignments. All right-hand sides are evaluated in the current state.
            Context const ctx = defaultTransients.context(currentState);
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
                            writeTransientVariable(model, evaluator, postTransients, assignment.index, assignment, ctx);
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
                postTransients.copyFrom(defaultTransients);
                postTransientsPointer = &postTransients;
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
                levelTransients.copyFrom(postTransients);
                Context const ctx = levelTransients.context(levelState.data());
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
                                writeTransientVariable(model, evaluator, postTransients, assignment.index, assignment, ctx);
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

    /// Executes an assignment to an array element
    void writeArrayElement(uint64_t* succ, CompiledAssignment const& assignment, Context const& ctx, bool checkWriteConflicts, bool& outOfBounds) {
        CompiledAssignment elementAssignment = assignment;
        elementAssignment.index = resolveArrayElement(model, evaluator, assignment, ctx, currentState);
        if (model.arrayAccesses[assignment.index].isTransient) {
            writeTransientVariable(model, evaluator, postTransients, elementAssignment.index, assignment, ctx);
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

    void emitSelfLoop(Segment& segment, uint32_t id) {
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
    uint8_t emitChoices(Segment& segment) {
        uint8_t flags = 0;
        auto emit = [&](std::vector<uint32_t> const& group, std::vector<Number> const* factors) {
            uint64_t const rowStart = segment.entries.size();
            segment.rowIndications.push_back(rowStart);
            for (uint64_t g = 0; g < group.size(); ++g) {
                auto const& c = choices[group[g]];
                for (uint32_t i = c.entriesBegin; i < c.entriesEnd; ++i) {
                    segment.entries.emplace_back(entries[i].first, factors ? Number(entries[i].second * (*factors)[g]) : entries[i].second);
                }
            }
            if (!keepGenerationOrder) {
                auto* begin = segment.entries.data() + rowStart;
                auto* newEnd = sortAndMergeRow(begin, segment.entries.data() + segment.entries.size());
                segment.entries.resize(newEnd - segment.entries.data());
            }
            for (uint64_t r = 0; r < actionRewardModels.size(); ++r) {
                Number sum = zero;
                for (uint64_t g = 0; g < group.size(); ++g) {
                    Number const& value = choiceRewards[choices[group[g]].rewardsBegin + r];
                    sum += rewardFactors.empty() ? value : Number(value * rewardFactors[g]);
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
        numberOfMergedChoices = 1;
        if (model.isDeterministic()) {
            numberOfMergedChoices = choices.size();
            for (uint32_t c = 0; c < choices.size(); ++c) {
                group.push_back(c);
            }
            if (choices.size() > 1) {
                if (model.addOverlappingGuardsLabel) {
                    flags |= stateflags::OverlappingGuards;
                }
                bool const isDtmc = model.kind == ModelKind::Dtmc;
                computeRelativeWeights(isDtmc || !actionRewardModels.empty());
                emit(group, isDtmc ? &rewardFactors : nullptr);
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
                numberOfMergedChoices = group.size();
                if (group.size() > 1 && !actionRewardModels.empty()) {
                    computeRelativeWeights(true);  // the reward of each edge is only collected if the edge wins the race
                }
                emit(group, nullptr);
                rewardFactors.clear();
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

    /// Checks that the total weight of the current group is positive. If requested, stores the relative weight of each choice in the group (i.e. the
    /// weight divided by the total weight of the group) in rewardFactors.
    void computeRelativeWeights(bool storeRelativeWeights) {
        Number total = zero;
        for (auto const c : group) {
            total += choices[c].weight;
        }
        STORM_LOG_THROW(
            numbers::isInvertible(total), storm::exceptions::WrongFormatException,
            "The sum " << total << " of the weights of the edges that are enabled in state " << model.stateToString(currentState) << " is not positive.");
        rewardFactors.clear();
        if (storeRelativeWeights) {
            for (auto const c : group) {
                rewardFactors.push_back(choices[c].weight / total);
            }
        }
    }

    /// Retrieves the player that owns all choices of the current state.
    storm::storage::PlayerIndex getUniquePlayer() const {
        auto const player = choices.front().player;
        for (auto const& c : choices) {
            STORM_LOG_THROW(
                c.player != storm::storage::INVALID_PLAYER_INDEX, storm::exceptions::WrongFormatException,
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
    Number one, zero;
    bool keepGenerationOrder{false};

    std::vector<uint64_t> stateRewardModels, actionRewardModels;
    uint64_t labelBytes;
    std::optional<uint64_t> outOfBoundsVariable;
    uint64_t numberOfMergedChoices{0};
    ActionFilter actionFilter;
    std::vector<std::pair<uint64_t, bool>> filteredActions;  // results of the filter in the current state

    uint64_t const* currentState{nullptr};
    uint32_t currentStateId{0};
    bool onlySelfLoops{false};  // if true, each choice is replaced by a self-loop
    TransientValues<Arithmetic, Number> const defaultTransients;
    TransientValues<Arithmetic, Number> stateTransients, postTransients, levelTransients;
    std::vector<uint64_t> successor, levelState, outOfBoundsState;
    uint64_t const* successorPointer{nullptr};
    TransientValues<Arithmetic, Number> const* sourceTransients{&defaultTransients};  // the values in the current state
    TransientValues<Arithmetic, Number> const* postTransientsPointer{nullptr};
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
    std::vector<std::pair<uint32_t, Number>> entries;
    std::vector<uint64_t> origins;
    std::vector<Number> choiceRewards;
    std::vector<uint32_t> group;
    std::vector<Number> rewardFactors;
};

}  // namespace storm::builder::sparsemodel
