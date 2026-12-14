#pragma once

#include <array>

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "storm/builder/janisparse/ExpressionCompiler.h"
#include "storm/builder/janisparse/ExpressionProgram.h"
#include "storm/builder/janisparse/StateLayout.h"
#include "storm/languages/jani/Model.h"
#include "storm/languages/jani/eliminator/ArrayEliminator.h"

namespace storm::builder {
class BuilderOptions;
}

namespace storm::builder::janisparse {

enum class ModelKind { Dtmc, Ctmc, Mdp, Ma };

struct CompiledAssignment {
    enum class Target : uint8_t { StateVariable, TransientVariable };
    /// Common shapes of assignments to state variables that are carried out without the expression VM.
    enum class Shape : uint8_t {
        General,      // evaluate `value` with the VM
        Constant,     // the value is `constant`
        VarPlusConst  // the value is (state variable `source`) + `constant` (covers x + c, c + x, x - c)
    };
    Target target;
    uint32_t index;  // index of the state variable (in the layout) or the transient slot
    ExprRef value;   // always compiled (also used as fallback, e.g., on integer overflow)
    Shape shape{Shape::General};
    uint32_t source{0};
    int64_t constant{0};
};

/// Assignments of one level (JANI "index") of a destination.
struct AssignmentLevel {
    int64_t level;
    uint32_t begin, end;  // range in CompiledModel::assignments
};

struct CompiledDestination {
    uint32_t targetLocation;
    ExprRef probability;
    uint32_t levelsBegin, levelsEnd;  // range in CompiledModel::levels
    bool hasTransientAssignments;
    bool hasMultipleLevels;
};

struct CompiledEdge {
    uint32_t automaton;  // index of the automaton in the parallel composition
    uint64_t actionIndex;
    uint64_t originEncoding;  // storm::jani::Model::encodeAutomatonAndEdgeIndices(...)
    ExprRef guard;
    bool hasRate;
    ExprRef rate;
    uint32_t destinationsBegin, destinationsEnd;
    std::vector<uint32_t> writtenStateVariables;  // sorted

    /*!
     * Guard prefilter: the guard can only hold if (state[prefilterWord[k]] & prefilterMask[k]) == prefilterValue[k] for all k < numPrefilterWords.
     * Derived from conjuncts of the form "v = c". If guardIsPrefilter, the prefilter is equivalent to the guard and the guard needs no evaluation.
     */
    uint32_t numPrefilterWords{0};
    bool guardIsPrefilter{false};
    std::array<uint32_t, 2> prefilterWord{};
    std::array<uint64_t, 2> prefilterMask{};
    std::array<uint64_t, 2> prefilterValue{};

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

/// The edges of an automaton that are labelled with a given action, grouped by source location.
struct ActionEdges {
    uint32_t automaton;
    uint64_t action;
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
    std::optional<uint64_t> outputAction;  // none: use the action of the (single) edge
    std::vector<uint32_t> participants;    // indices in CompiledModel::actionEdges, ordered by automaton index
    bool mayHaveWriteConflicts;
};

struct CompiledAutomaton {
    std::string name;
    uint32_t locationVariable;                         // index in the state layout
    std::vector<uint32_t> locationTransientOffsets;    // size = #locations + 1, ranges in CompiledModel::assignments
    std::vector<uint32_t> candidateSyncVectorOffsets;  // size = #locations + 1, ranges in candidateSyncVectors
    std::vector<uint32_t> candidateSyncVectors;        // sync vectors whose pivot participant is this automaton and that may be enabled at the location
};

struct CompiledRewardModel {
    std::string name;
    ExprRef expression;
    bool hasStateRewards;
    bool hasActionRewards;  // including transition rewards that are lifted to actions
};

/*!
 * A JANI model that is preprocessed and compiled into a representation that is optimized for state space exploration.
 * The compiled model is immutable after construction and can be shared among threads.
 */
template<typename Arithmetic>
class CompiledModel {
   public:
    using Value = typename Arithmetic::Value;
    using Real = typename Arithmetic::Real;

    CompiledModel(storm::jani::Model const& model, storm::builder::BuilderOptions const& options);

    // --- general ---
    storm::jani::Model const& getPreprocessedModel() const {
        return *preprocessedModel;
    }
    std::shared_ptr<storm::jani::Model const> getPreprocessedModelPointer() const {
        return preprocessedModel;
    }
    ModelKind kind;
    bool isDeterministic() const {
        return kind == ModelKind::Dtmc || kind == ModelKind::Ctmc;
    }
    bool isDiscreteTime() const {
        return kind == ModelKind::Dtmc || kind == ModelKind::Mdp;
    }

    StateLayout const& getLayout() const {
        return *layout;
    }
    Program<Arithmetic> program;

    // --- transient variables ---
    TransientSlots transientSlots;
    std::vector<Value> transientDefaults;
    std::vector<std::optional<std::pair<int64_t, int64_t>>> transientIntegerBounds;  // per slot (for exploration checks)

    // --- structure ---
    std::vector<CompiledAutomaton> automata;
    std::vector<CompiledAssignment> assignments;
    std::vector<AssignmentLevel> levels;
    std::vector<CompiledDestination> destinations;
    std::vector<CompiledEdge> edges;
    std::vector<ActionEdges> actionEdges;
    std::vector<SyncVector> syncVectors;
    std::vector<uint32_t> independentActionEdges;  // indices in actionEdges whose edges are taken without synchronization (silent edges)
    uint64_t numberOfDispatchedLocations{0};
    uint64_t numberOfPrefilteredEdges{0};  // edges with a prefilter
    uint64_t numberOfPrefilterOnlyEdges{0};  // edges whose guard is fully captured by the prefilter
    bool hasLocationTransientAssignments{false};
    bool hasMultipleLevels{false};

    // --- rewards, labels, terminal states ---
    std::vector<CompiledRewardModel> rewardModels;
    bool hasActionRewards{false};
    bool hasStateRewards{false};
    std::vector<std::pair<std::string, ExprRef>> labels;  // sorted by name, unique
    std::vector<std::pair<ExprRef, bool>> terminalStates;
    bool needsLocationTransientsForState{false};  // state rewards, labels or terminal states may depend on transient variables

    // --- special states and options ---
    bool addOutOfBoundsState;
    bool explorationChecks;
    bool applyMaximalProgress;
    bool buildChoiceLabels;
    bool buildChoiceOrigins;
    bool buildStateValuations;
    bool addOverlappingGuardsLabel;
    Real stochasticTolerance;

    std::string const& getActionName(uint64_t actionIndex) const;
    std::string stateToString(uint64_t const* state) const {
        return layout->toString(state);
    }

    /// Enumerates the initial states. The callback is invoked with a pointer to the packed state (getLayout().getNumberOfWords() words).
    void enumerateInitialStates(std::function<void(uint64_t const*)> const& callback) const;

   private:
    void preprocess(storm::jani::Model const& model, storm::builder::BuilderOptions const& options);
    void createTransientSlots();
    void compileStructure();
    void compileRewardsLabelsAndTerminals(storm::builder::BuilderOptions const& options);
    void compileAssignments(storm::jani::OrderedAssignments const& orderedAssignments, CompiledDestination& destination);
    void createDispatch(ActionEdges& actionEdges, std::vector<storm::expressions::Expression> const& guards);
    void createPrefilter(CompiledEdge& edge, storm::expressions::Expression const& guard);
    void detectAssignmentShape(storm::expressions::Expression const& expression, CompiledAssignment& assignment) const;
    ExprRef compileExpression(storm::expressions::Expression const& expression, std::optional<ValueKind> kind);

    std::shared_ptr<storm::jani::Model> preprocessedModel;
    storm::jani::ArrayEliminatorData arrayEliminatorData;
    std::vector<std::reference_wrapper<storm::jani::Automaton const>> parallelAutomata;
    std::unique_ptr<StateLayout> layout;
    std::unique_ptr<ExpressionCompiler<Arithmetic>> compiler;
};

}  // namespace storm::builder::janisparse
