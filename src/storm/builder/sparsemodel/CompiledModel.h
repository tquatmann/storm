#pragma once

#include <array>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "storm/builder/sparsemodel/Numbers.h"
#include "storm/builder/sparsemodel/ParametricExpressions.h"
#include "storm/builder/sparsemodel/StateLayout.h"
#include "storm/expressions/SimpleValuation.h"
#include "storm/storage/PlayerIndex.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCode.h"
#include "storm/storage/valuations/compiledexpressions/ExpressionCompiler.h"

namespace storm::builder {
class BuilderOptions;
}

namespace storm::storage::sparse {
class ChoiceOrigins;
}

namespace storm::builder::sparsemodel {

using storm::storage::sparse::compiledexpressions::CompiledExpression;
using storm::storage::sparse::compiledexpressions::CompiledExpressionEvaluator;
using storm::storage::sparse::compiledexpressions::DefaultArithmetic;
using storm::storage::sparse::compiledexpressions::EvaluationContext;
using storm::storage::sparse::compiledexpressions::ExactArithmetic;
using storm::storage::sparse::compiledexpressions::ExpressionCode;
using storm::storage::sparse::compiledexpressions::ExpressionCompiler;
using storm::storage::sparse::compiledexpressions::UnpackedVariables;
using storm::storage::sparse::compiledexpressions::ValueKind;

enum class ModelKind { Dtmc, Ctmc, Mdp, Ma, Pomdp, Smg };

/// Index of the action of edges without an action label. JANI's silent action and unlabelled commands in PRISM both have this index.
constexpr uint64_t SilentActionIndex = 0;

/// A probability, rate, or reward.
struct CompiledNumber {
    CompiledExpression value;  // the value or the lower bound of an interval. Not used if the number depends on parameters.
    /// The index of the upper bound (in CompiledModel::upperBounds) or the index of the expression in CompiledModel::parametricExpressions.
    uint32_t extension{None};
    static constexpr uint32_t None = std::numeric_limits<uint32_t>::max();
    bool hasExtension() const {
        return extension != None;
    }
};

struct CompiledAssignment {
    enum class Target : uint8_t { StateVariable, TransientVariable, ArrayElement };
    /// Common shapes of assignments to state variables that are carried out without evaluating an expression.
    enum class Shape : uint8_t {
        General,      // evaluate `value`
        Constant,     // the value is `constant`
        VarPlusConst  // the value is (state variable `source`) + `constant` (covers x + c, c + x, x - c)
    };
    Target target;
    uint32_t index;            // index of the state variable (in the layout), the transient slot, or the array access (in CompiledModel::arrayAccesses)
    CompiledExpression value;  // always compiled (also used as fallback, e.g., on integer overflow)
    Shape shape{Shape::General};
    uint32_t source{CompiledNumber::None};  // VarPlusConst: see above. Transient variables: the extension of the assigned number (see CompiledNumber).
    int64_t constant{0};
};

/// Access to an array element where the indices are only known during exploration.
struct CompiledArrayAccess {
    struct Index {
        CompiledExpression value;
        int64_t size;     // size of the array in this dimension
        uint64_t stride;  // distance of consecutive elements in `elements`
    };
    std::string arrayName;
    std::vector<Index> indices;      // one for each dimension
    std::vector<uint32_t> elements;  // the state variables (indices in the layout) or transient slots that represent the elements
    bool isTransient;
    static constexpr uint32_t NoElement = std::numeric_limits<uint32_t>::max();  // for arrays whose inner arrays have different sizes
};

/// Assignments of one level (JANI "index") of a destination.
struct AssignmentLevel {
    int64_t level;
    uint32_t begin, end;  // range in CompiledModel::assignments
};

struct CompiledDestination {
    uint32_t targetLocation;
    CompiledNumber probability;       // or the rate if CompiledModel::ratesAtDestinations holds
    uint32_t levelsBegin, levelsEnd;  // range in CompiledModel::levels
    bool hasTransientAssignments;
    bool hasMultipleLevels;
};

/// The data that is needed to decide whether an edge is enabled comes first, so that it fits into a single cache line. The whole edge should fit into two.
struct alignas(64) CompiledEdge {
    /*!
     * Guard prefilter: the guard can only hold if (state[prefilterWord[k]] & prefilterMask[k]) == prefilterValue[k] for all k < numPrefilterWords.
     * Derived from conjuncts of the form "v = c". If guardIsPrefilter, the prefilter is equivalent to the guard and the guard needs no evaluation.
     */
    std::array<uint64_t, 2> prefilterMask{};
    std::array<uint64_t, 2> prefilterValue{};
    std::array<uint32_t, 2> prefilterWord{};
    uint32_t numPrefilterWords{0};
    CompiledExpression guard;
    bool guardIsPrefilter{false};
    bool hasRate{false};  // true if the edge has an exponentially distributed delay (or, for DTMCs, a weight)
    uint32_t automaton;   // index of the automaton in the parallel composition
    uint32_t destinationsBegin, destinationsEnd;

    CompiledNumber rate;  // only if hasRate and not CompiledModel::ratesAtDestinations
    uint64_t actionIndex;
    uint64_t originEncoding;                                // identifies the edge in the input model (see CompiledModel::createChoiceOrigins)
    uint64_t player{storm::storage::INVALID_PLAYER_INDEX};  // owner if the edge is taken independently (games only)
    std::vector<uint32_t> writtenStateVariables;            // sorted

    inline bool passesPrefilter(uint64_t const* state) const {
        for (uint32_t k = 0; k < numPrefilterWords; ++k) {
            if ((state[prefilterWord[k]] & prefilterMask[k]) != prefilterValue[k]) {
                return false;
            }
        }
        return true;
    }
};

/*!
 * Guard dispatch: The edges at a location are partitioned according to the value of a state variable v such that (most) guards are of the form
 * "v = c & ...". Only the edges in the bucket of the current value of v need to be considered. This is very effective for models that were
 * translated from PRISM, where a single location has many edges whose guards test a "program counter" variable.
 */
struct EdgeDispatch {
    PackedVariable variable;
    std::vector<uint32_t> bucketOffsets;  // size = (variable.upper - variable.lower + 1) + 1
    std::vector<uint32_t> edges;          // edges of bucket b: [bucketOffsets[b], bucketOffsets[b+1]), in the original edge order
};

/// A set of edges of an automaton (e.g. those that are labelled with a given action), grouped by source location.
struct ActionEdges {
    uint32_t automaton;
    std::vector<uint32_t> locationOffsets;  // size = #locations + 1
    std::vector<uint32_t> edges;
    std::vector<int32_t> dispatchOfLocation;  // empty or (per location) index in dispatches or -1
    std::vector<EdgeDispatch> dispatches;

    /// All edges at the given location
    std::pair<uint32_t const*, uint32_t const*> edgesAt(uint64_t location) const {
        return {edges.data() + locationOffsets[location], edges.data() + locationOffsets[location + 1]};
    }
    /// A subset of the edges at the given location that contains all edges that might be enabled in the given state.
    inline std::pair<uint32_t const*, uint32_t const*> edgesAt(uint64_t location, uint64_t const* state) const {
        if (!dispatchOfLocation.empty()) {
            if (int32_t const d = dispatchOfLocation[location]; d >= 0) {
                auto const& dispatch = dispatches[d];
                uint64_t const bucket = dispatch.variable.readRaw(state);
                return {dispatch.edges.data() + dispatch.bucketOffsets[bucket], dispatch.edges.data() + dispatch.bucketOffsets[bucket + 1]};
            }
        }
        return edgesAt(location);
    }
    bool hasEdgesAt(uint64_t location) const {
        return locationOffsets[location] != locationOffsets[location + 1];
    }
};

struct SyncVector {
    uint64_t outputAction;
    std::vector<uint32_t> participants;  // indices in CompiledModel::actionEdges, ordered by automaton index
    bool mayHaveWriteConflicts{false};
    uint64_t player{storm::storage::INVALID_PLAYER_INDEX};  // owner (games only)
};

struct CompiledAutomaton {
    std::string name;
    uint32_t locationVariable;                         // index in the state layout. Only if CompiledModel::hasLocations
    std::vector<uint32_t> locationTransientOffsets;    // size = #locations + 1, ranges in CompiledModel::assignments
    std::vector<uint32_t> candidateSyncVectorOffsets;  // size = #locations + 1, ranges in candidateSyncVectors
    std::vector<uint32_t> candidateSyncVectors;        // sync vectors whose pivot participant is this automaton and that may be enabled at the location
};

struct CompiledRewardModel {
    std::string name;
    std::optional<CompiledNumber> stateReward;  // evaluated in each state
    // Rewards of choices are either given for each destination (evaluated in the state after taking the transition) or by the action of the choice
    // (evaluated in the source state). In the latter case, actions beyond the size of the vector and actions without expression yield no reward.
    std::optional<CompiledNumber> destinationReward;
    std::optional<std::vector<std::optional<CompiledNumber>>> actionRewards;

    bool hasStateRewards() const {
        return stateReward.has_value();
    }
    bool hasActionRewards() const {
        return destinationReward.has_value() || actionRewards.has_value();
    }
};

/// Part of the observation of a state that is given by an expression.
struct CompiledObservation {
    std::string name;
    storm::expressions::Variable variable;  // only initialized if observation valuations are built
    CompiledExpression expression;
};

/*!
 * A model that is compiled into a representation that is optimized for state space exploration: a parallel composition of automata whose guards,
 * probabilities, assignments, etc. are compiled expressions over packed states.
 * This class is independent of the modeling language. Subclasses translate a model description into this representation upon construction.
 * The compiled model is immutable after construction and can be shared among threads.
 */
template<typename Arithmetic>
class CompiledModel {
   public:
    using Value = typename Arithmetic::Value;
    using Real = typename Arithmetic::Real;

    virtual ~CompiledModel() = default;
    CompiledModel(CompiledModel const&) = delete;
    CompiledModel& operator=(CompiledModel const&) = delete;

    // --- general ---
    ModelKind kind;
    bool isDeterministic() const {
        return kind == ModelKind::Dtmc || kind == ModelKind::Ctmc;
    }
    bool isDiscreteTime() const {
        return kind != ModelKind::Ctmc && kind != ModelKind::Ma;
    }
    StateLayout const& getLayout() const {
        return *layout;
    }
    ExpressionCode<Arithmetic> expressionCode;

    // --- probabilities, rates, and rewards that are not just reals ---
    NumberDomain const numberDomain;
    std::vector<CompiledExpression> upperBounds;                   // only for intervals
    std::unique_ptr<ParametricExpressions> parametricExpressions;  // only for rational functions
    bool isParametricTransientVariable(uint64_t slot) const {
        return parametricExpressions && parametricExpressions->isParametricTransientVariable(slot);
    }

    // --- transient variables ---
    UnpackedVariables transientVariables;
    std::vector<Value> transientDefaults;
    std::vector<std::optional<std::pair<int64_t, int64_t>>> transientIntegerBounds;  // per transient variable (for exploration checks)

    // --- structure ---
    bool hasLocations{true};          // if false, each automaton has just one location which is not part of the state
    bool ratesAtDestinations{false};  // if true, the rates of an edge are given at its destinations (and not as rate of the edge and probabilities)
    std::vector<CompiledAutomaton> automata;
    std::vector<CompiledAssignment> assignments;
    std::vector<CompiledArrayAccess> arrayAccesses;
    std::vector<AssignmentLevel> levels;
    std::vector<CompiledDestination> destinations;
    std::vector<CompiledEdge> edges;
    std::vector<ActionEdges> actionEdges;
    std::vector<SyncVector> syncVectors;
    std::vector<uint32_t> independentActionEdges;  // indices in actionEdges whose edges are taken without synchronization
    uint64_t numberOfDispatchedLocations{0};
    uint64_t numberOfPrefilteredEdges{0};    // edges with a prefilter
    uint64_t numberOfPrefilterOnlyEdges{0};  // edges whose guard is fully captured by the prefilter
    bool hasLocationTransientAssignments{false};
    bool hasMultipleLevels{false};

    // --- rewards, labels, terminal states, observations, players ---
    std::vector<CompiledRewardModel> rewardModels;
    bool hasActionRewards{false};
    bool hasStateRewards{false};
    std::vector<std::pair<std::string, CompiledExpression>> labels;  // sorted by name, unique
    std::vector<std::pair<CompiledExpression, bool>> terminalStates;
    bool needsLocationTransientsForState{false};    // state rewards, labels or terminal states may depend on transient variables
    bool needsLocationTransientsForEdges{false};    // guards, rates or probabilities depend on transient variables that are assigned at locations
    std::vector<CompiledObservation> observations;  // in addition to observable variables
    std::map<std::string, storm::storage::PlayerIndex> playerNameToIndex;

    // --- special states and options ---
    bool addOutOfBoundsState;
    bool explorationChecks;
    bool applyMaximalProgress;
    bool buildChoiceLabels;
    bool buildChoiceOrigins;
    bool buildStateValuations;
    bool buildObservationValuations;
    bool addOverlappingGuardsLabel;
    Real stochasticTolerance;

    std::string stateToString(uint64_t const* state) const {
        return layout->toString(state);
    }

    /// Retrieves the values of all state variables (without the artificial out-of-bounds variable).
    storm::expressions::SimpleValuation toValuation(uint64_t const* state) const;

    /// Enumerates the initial states. The callback is invoked with a pointer to the packed state (getLayout().getNumberOfWords() words).
    void enumerateInitialStates(std::function<void(uint64_t const*)> const& callback) const;

    // --- language specific information ---
    virtual storm::expressions::ExpressionManager& getManager() const = 0;
    virtual std::string const& getActionName(uint64_t actionIndex) const = 0;
    /// The name of the modeling language (for messages).
    virtual std::string getLanguageName() const = 0;

    /*!
     * Creates the choice origins.
     * @param identifiers For each choice, the identifier of its origin
     * @param identifierToEdges For each identifier, the (sorted) origin encodings of the corresponding edges
     */
    virtual std::shared_ptr<storm::storage::sparse::ChoiceOrigins> createChoiceOrigins(std::vector<uint64_t>&& identifiers,
                                                                                       std::vector<std::vector<uint64_t>> const& identifierToEdges) const = 0;

   protected:
    CompiledModel(NumberDomain numberDomain);

    // --- information on initial states ---
    struct InitialVariable {
        uint64_t layoutIndex;
        std::optional<int64_t> value;  // if not given, all values of the variable's domain are considered
    };
    std::vector<InitialVariable> initialVariables;            // all variables except for locations
    storm::expressions::Expression initialStatesRestriction;  // not initialized if there is no restriction
    std::vector<std::vector<uint64_t>> initialLocations;      // for each automaton. Empty if the model has no locations
    /// All constraints that characterize the initial states. Only used if the initial states can not be enumerated explicitly.
    virtual std::vector<storm::expressions::Expression> getInitialStateConstraints() const = 0;

    // --- Functions for subclasses. To be called in the given order. ---
    /// Sets all members that directly correspond to a builder option. Requires that the kind is set.
    void setOptions(storm::builder::BuilderOptions const& options);
    /// Sets the layout. Expressions can be compiled after this point. Transient variables need to be added before.
    void setLayout(StateLayout&& stateLayout);

    /// Declares the parameters of the model. All probabilities, rates, and rewards may depend on them.
    void setParameters(std::set<storm::expressions::Variable> const& parameters);

    CompiledExpression compileExpression(storm::expressions::Expression const& expression, std::optional<ValueKind> kind);
    /// Compiles a probability, rate, or reward
    CompiledNumber compileNumber(storm::expressions::Expression const& expression);
    CompiledNumber compileInterval(storm::expressions::Expression const& lower, storm::expressions::Expression const& upper);
    /// Compiles the right-hand side of an assignment to a transient variable
    void compileTransientValue(storm::expressions::Expression const& expression, uint64_t slot, CompiledAssignment& assignment);
    /// Compiles an expression without variables and returns its value.
    Value evaluateConstantExpression(storm::expressions::Expression const& expression, ValueKind kind, std::string const& description) const;

    /// Starts a new destination. The subsequent calls of addAssignment refer to this destination (until endDestination is called).
    void beginDestination(uint64_t targetLocation, CompiledNumber const& probability);
    /// Assignments have to be added in ascending order of their level.
    void addAssignment(storm::expressions::Variable const& variable, storm::expressions::Expression const& expression, int64_t level = 0);
    /// Adds an assignment to an array element.
    /// @param elements The variables of the array elements in row-major order w.r.t. the given sizes (std::nullopt if there is no such element).
    void addArrayAssignment(std::string const& arrayName, std::vector<storm::expressions::Expression> const& indices, std::vector<uint64_t> const& sizes,
                            std::vector<std::optional<storm::expressions::Variable>> const& elements, storm::expressions::Expression const& expression,
                            int64_t level = 0);
    void endDestination();
    /// Adds an edge whose destinations are the ones in the range [edge.destinationsBegin, number of destinations). Returns the index of the edge.
    uint32_t addEdge(CompiledEdge&& edge, storm::expressions::Expression const& guard, uint64_t sourceLocation = 0);
    /// Groups the given edges by their location. Returns std::nullopt if there are no edges.
    std::optional<uint32_t> addActionEdges(uint64_t automaton, uint64_t numberOfLocations, std::vector<uint32_t> const& edgeIndices);
    /// Adds a synchronization of the given participants (indices in actionEdges, ordered by automaton)
    void addSyncVector(uint64_t outputAction, std::vector<uint32_t>&& participants, uint64_t player = storm::storage::INVALID_PLAYER_INDEX);
    /// To be called after all sync vectors have been added.
    void createSyncVectorCandidates();

    void addRewardModel(CompiledRewardModel&& rewardModel);
    /// Sorts the given labels by name, removes duplicates (keeping the first occurrence), and compiles them.
    void compileLabels(std::vector<std::pair<std::string, storm::expressions::Expression>>&& labelExpressions);
    /// To be called after rewards, labels, and terminal states are set.
    void finalize();

    /// Returns true if the label has a special meaning (such as init or deadlock)
    static bool isSpecialLabel(std::string const& label);

    /// Compiles an assignment to an array element (without adding it).
    CompiledAssignment compileArrayAssignment(std::string const& arrayName, std::vector<storm::expressions::Expression> const& indices,
                                              std::vector<uint64_t> const& sizes, std::vector<std::optional<storm::expressions::Variable>> const& elements,
                                              storm::expressions::Expression const& expression);

   private:
    /// Appends the assignment to the current destination
    void appendAssignment(CompiledAssignment const& assignment, int64_t level);
    void createDispatch(ActionEdges& actionEdges);
    void createPrefilter(CompiledEdge& edge, storm::expressions::Expression const& guard);
    void detectAssignmentShape(storm::expressions::Expression const& expression, CompiledAssignment& assignment) const;
    /// Retrieves the value of a constant Boolean (0 or 1) or integral expression. Returns std::nullopt if there is no such value (e.g. for 5/2).
    std::optional<int64_t> getIntegralConstant(storm::expressions::Expression const& expression) const;
    /// Collects the conjuncts of the form "v = c" (or "v" / "!v" for Boolean v) of the given guard as pairs of layout index and value.
    /// Returns true iff all conjuncts are of this form.
    bool collectEqualityConjuncts(storm::expressions::Expression const& expression, std::vector<std::pair<uint64_t, int64_t>>& result) const;

    std::unique_ptr<StateLayout> layout;
    std::unique_ptr<ExpressionCompiler<Arithmetic>> compiler;
    // Source expressions and locations of the compiled edges
    std::vector<storm::expressions::Expression> guards;
    std::vector<uint32_t> sourceLocations;
};

}  // namespace storm::builder::sparsemodel
