#pragma once

#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <string>

#include "storm/builder/BuilderOptions.h"
#include "storm/builder/ExplorationOrder.h"
#include "storm/languages/SymbolicModelDescription.h"
#include "storm/models/sparse/Model.h"

namespace storm::builder {

/*!
 * Settings of the sparse model builder that are not covered by storm::builder::BuilderOptions.
 */
struct SparseModelBuilderSettings {
    enum class StorageKind {
        Auto,        // Sequential for one thread, Sharded otherwise
        Sequential,  // only for a single thread
        Sharded,     // lock-striped hash table (concurrent)
        LockFree     // CAS-based open addressing hash table (concurrent)
    };

    /// Number of threads used for exploration. 0 means: use the number of hardware threads.
    uint64_t numberOfThreads{1};
    /// If true, states are renumbered so that the result does not depend on thread scheduling (BFS order w.r.t. the order of choices and destinations).
    bool canonicalStateOrder{false};
    StorageKind storage{StorageKind::Auto};
    /// Disables the specialized code paths for states that fit into 1, 2, 3, or 4 machine words (for benchmarking).
    bool forceGenericStateSize{false};
    /// Parallel exploration: if true, the results of batches of states are appended to the transition matrix as soon as all preceding batches are done.
    /// Otherwise, they are kept until the exploration finishes.
    bool inOrderCommit{true};
    /// If states fit into 32 bits, the hash table stores the states themselves (instead of a hash fragment).
    bool exactTags{true};
    ExplorationOrder explorationOrder{ExplorationOrder::Bfs};
    std::optional<uint64_t> explorationStateLimit;
    bool fixDeadlocks{true};
    /// If true, all computations during model building use integers and rational numbers of arbitrary precision (pedantic mode). The results are only
    /// converted to the value type of the model at the very end. This is always the case if the value type is storm::RationalNumber.
    bool exactArithmetic{false};
    /// Print timing and memory statistics.
    bool printStatistics{false};
    /// Exploration fails with an OutOfRangeException if the model has more states. Values above the (default) maximum of 2^32 - 2 are ignored.
    /// Only lowered for testing the error handling.
    uint64_t maximalNumberOfStates{std::numeric_limits<uint64_t>::max()};

    /// Creates the settings from the global settings (BuildSettings).
    static SparseModelBuilderSettings fromGlobalSettings();
};

struct SparseModelBuilderStatistics {
    double preprocessingSeconds{0};
    double explorationSeconds{0};
    double assemblySeconds{0};
    uint64_t numberOfStates{0};
    uint64_t numberOfChoices{0};
    uint64_t numberOfTransitions{0};
    uint64_t stateStorageBytes{0};
    uint64_t explorationBufferBytes{0};
    uint64_t wordsPerState{0};
    uint64_t bitsPerState{0};
    uint64_t threads{1};
    std::string toString() const;
};

/*!
 * Builds a sparse model from a JANI or PRISM model.
 *
 * In contrast to ExplicitModelBuilder (which uses a NextStateGenerator), the model is first compiled into a representation that is optimized for state
 * space exploration (see sparsemodel::CompiledModel). Exploration can use multiple threads.
 *
 * By default, expressions are evaluated using 64-bit integers (with overflow detection) and doubles.
 * If the ValueType is storm::RationalNumber or if SparseModelBuilderSettings::exactArithmetic is set, numbers of arbitrary precision are used.
 *
 * Supported model types are DTMCs, CTMCs, MDPs, and Markov automata as well as POMDPs and SMGs (PRISM only).
 */
template<typename ValueType>
class SparseModelBuilder {
   public:
    SparseModelBuilder(storm::languages::SymbolicModelDescription const& model, BuilderOptions const& options,
                       SparseModelBuilderSettings const& settings = SparseModelBuilderSettings());

    std::shared_ptr<storm::models::sparse::Model<ValueType>> build();

    SparseModelBuilderStatistics const& getStatistics() const {
        return statistics;
    }

    /// Quick check whether the builder supports the given model (over-approximation).
    static bool canHandle(storm::languages::SymbolicModelDescription const& model);

   private:
    template<typename Arithmetic>
    std::shared_ptr<storm::models::sparse::Model<ValueType>> buildWithArithmetic();

    storm::languages::SymbolicModelDescription model;
    BuilderOptions options;
    SparseModelBuilderSettings settings;
    SparseModelBuilderStatistics statistics;
};

}  // namespace storm::builder
