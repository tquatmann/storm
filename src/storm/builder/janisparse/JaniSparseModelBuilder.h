#pragma once

#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <string>

#include "storm/builder/BuilderOptions.h"
#include "storm/builder/ExplorationOrder.h"
#include "storm/models/sparse/Model.h"

namespace storm::jani {
class Model;
}

namespace storm::builder {

/*!
 * Settings of the JANI sparse model builder that are not covered by storm::builder::BuilderOptions.
 */
struct JaniSparseBuilderSettings {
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
    /// Print timing and memory statistics.
    bool printStatistics{false};
    /// Exploration fails with an OutOfRangeException if the model has more states. Values above the (default) maximum of 2^32 - 2 are ignored.
    /// Only lowered for testing the error handling.
    uint64_t maximalNumberOfStates{std::numeric_limits<uint64_t>::max()};

    /// Creates the settings from the global settings (BuildSettings).
    static JaniSparseBuilderSettings fromGlobalSettings();
};

struct JaniSparseBuilderStatistics {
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
 * Builds a sparse model from a JANI model (from scratch, i.e., without NextStateGenerator / ExplicitModelBuilder).
 *
 * ValueType double uses 64-bit integers and doubles for evaluating expressions (default mode).
 * ValueType storm::RationalNumber uses arbitrary precision rationals for all numerical computations (pedantic mode).
 */
template<typename ValueType>
class JaniSparseModelBuilder {
   public:
    JaniSparseModelBuilder(storm::jani::Model const& model, BuilderOptions const& options,
                           JaniSparseBuilderSettings const& settings = JaniSparseBuilderSettings());

    std::shared_ptr<storm::models::sparse::Model<ValueType>> build();

    JaniSparseBuilderStatistics const& getStatistics() const {
        return statistics;
    }

    /// Quick check whether the builder supports the given model (over-approximation).
    static bool canHandle(storm::jani::Model const& model);

   private:
    storm::jani::Model const& model;
    BuilderOptions options;
    JaniSparseBuilderSettings settings;
    JaniSparseBuilderStatistics statistics;
};

}  // namespace storm::builder
