#include "storm/builder/sparsemodel/SparseModelBuilder.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <exception>
#include <map>
#include <mutex>
#include <sstream>
#include <thread>
#include <unordered_map>

#include "storm/adapters/RationalNumberAdapter.h"
#include "storm/builder/sparsemodel/CompiledJaniModel.h"
#include "storm/builder/sparsemodel/CompiledModel.h"
#include "storm/builder/sparsemodel/CompiledPrismModel.h"
#include "storm/builder/sparsemodel/StateExpander.h"
#include "storm/builder/sparsemodel/StateStorage.h"
#include "storm/exceptions/AbortException.h"
#include "storm/exceptions/InvalidSettingsException.h"
#include "storm/exceptions/NotSupportedException.h"
#include "storm/exceptions/WrongFormatException.h"
#include "storm/languages/SymbolicModelDescription.h"
#include "storm/models/sparse/ChoiceLabeling.h"
#include "storm/models/sparse/StandardRewardModel.h"
#include "storm/models/sparse/StateLabeling.h"
#include "storm/settings/SettingsManager.h"
#include "storm/settings/modules/BuildSettings.h"
#include "storm/storage/SparseMatrix.h"
#include "storm/storage/sparse/ChoiceOrigins.h"
#include "storm/storage/sparse/ModelComponents.h"
#include "storm/storage/valuations/ValuationDescriptionBuilder.h"
#include "storm/storage/valuations/Valuations.h"
#include "storm/storage/valuations/ValuationsStorage.h"
#include "storm/utility/SignalHandler.h"
#include "storm/utility/builder.h"
#include "storm/utility/constants.h"
#include "storm/utility/macros.h"

namespace storm::builder {

namespace sparsemodel {
namespace {

using Clock = std::chrono::steady_clock;
double secondsSince(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

/// Everything that is known after exploration. Independent of the state size and the storage used during exploration.
template<typename Real>
struct ExplorationResult {
    /// All explored states with their choices. Row group i belongs to the state with id rowGroupToId[i] (or i if rowGroupToId is empty).
    MatrixSegment<Real> matrix;
    std::vector<uint32_t> rowGroupToId;
    bool rowsInGenerationOrder{false};     // if true, rows are neither sorted nor merged
    std::vector<uint32_t> initialStates;  // ids, unique, in enumeration order
    uint64_t numberOfStates{0};
    std::vector<char> stateBytes;  // packed valuations of all states (by id), only for state valuations and observations
    std::optional<uint32_t> outOfBoundsState;
    uint64_t storageBytes{0};
};

template<typename Storage>
constexpr bool hasGate = requires(Storage& s) {
    s.enter();
    s.leave();
};

template<typename Arithmetic>
bool useExactTags(CompiledModel<Arithmetic> const& cm, SparseModelBuilderSettings const& settings) {
    return settings.exactTags && cm.getLayout().getNumberOfBits() <= 32;
}

template<typename Arithmetic>
void initSegment(MatrixSegment<typename Arithmetic::Real>& segment, CompiledModel<Arithmetic> const& cm) {
    uint64_t numStateRewardModels = 0, numActionRewardModels = 0;
    for (auto const& rm : cm.rewardModels) {
        numStateRewardModels += rm.hasStateRewards() ? 1 : 0;
        numActionRewardModels += rm.hasActionRewards() ? 1 : 0;
    }
    segment.init(numStateRewardModels, numActionRewardModels, (cm.labels.size() + 7) / 8);
}

template<typename Arithmetic, unsigned Words, typename Storage>
void extractStates(CompiledModel<Arithmetic> const& cm, Storage const& storage, std::vector<uint64_t> const& outOfBoundsState,
                   ExplorationResult<typename Arithmetic::Real>& result) {
    result.numberOfStates = storage.getNumberOfStates();
    result.storageBytes = storage.memoryInBytes();
    if (cm.addOutOfBoundsState) {
        result.outOfBoundsState = storage.find(outOfBoundsState.data());
    }
    if (cm.buildStateValuations || cm.kind == ModelKind::Pomdp) {
        uint64_t const bytes = cm.getLayout().getNumberOfBytes();
        result.stateBytes.resize(result.numberOfStates * bytes);
        static_assert(std::endian::native == std::endian::little, "Packed states are only compatible with valuations on little endian machines.");
        for (uint64_t id = 0; id < result.numberOfStates; ++id) {
            std::memcpy(result.stateBytes.data() + id * bytes, storage.get(id), bytes);
        }
    }
}

template<typename Arithmetic>
void throwDeadlock(CompiledModel<Arithmetic> const& cm, uint64_t const* state) {
    STORM_LOG_THROW(false, storm::exceptions::WrongFormatException,
                    "Error while creating sparse model from " << cm.getLanguageName() << " model: found deadlock state (" << cm.stateToString(state)
                                                              << "). For fixing these, please provide the appropriate option.");
}

/*!
 * Sequential exploration. In BFS order, the state ids coincide with the order of exploration, so the expander writes directly into the final
 * transition matrix. In DFS order, row groups are in exploration order and are renumbered afterwards.
 */
template<typename Arithmetic, unsigned Words>
ExplorationResult<typename Arithmetic::Real> exploreSequentially(CompiledModel<Arithmetic> const& cm, SparseModelBuilderSettings const& settings) {
    ExplorationResult<typename Arithmetic::Real> result;
    SequentialStateStorage<Words> storage(cm.getLayout().getNumberOfWords(), 0, useExactTags(cm, settings));
    storage.setMaximalNumberOfStates(settings.maximalNumberOfStates);
    StateExpander<Arithmetic, Words> expander(cm);
    expander.setKeepGenerationOrder(settings.canonicalStateOrder);
    result.rowsInGenerationOrder = settings.canonicalStateOrder;
    auto& segment = result.matrix;
    initSegment(segment, cm);

    bool const dfs = settings.explorationOrder == ExplorationOrder::Dfs;
    std::vector<uint32_t> stack;
    cm.enumerateInitialStates([&](uint64_t const* state) {
        auto [id, isNew] = storage.findOrInsert(state);
        if (isNew) {
            result.initialStates.push_back(id);
            if (dfs) {
                stack.push_back(id);
            }
        }
    });
    if (dfs) {
        std::reverse(stack.begin(), stack.end());
    }
    auto idOf = [&storage, &stack, dfs](uint64_t const* state) -> uint32_t {
        auto [id, isNew] = storage.findOrInsert(state);
        if (dfs && isNew) {
            stack.push_back(id);
        }
        return id;
    };

    uint64_t next = 0;
    uint64_t explored = 0;
    while (true) {
        uint32_t id;
        if (dfs) {
            if (stack.empty()) {
                break;
            }
            id = stack.back();
            stack.pop_back();
            result.rowGroupToId.push_back(id);
        } else {
            if (next >= storage.getNumberOfStates()) {
                break;
            }
            id = static_cast<uint32_t>(next++);
        }
        bool const expand = !settings.explorationStateLimit || storage.getNumberOfStates() < *settings.explorationStateLimit;
        uint64_t const* state = storage.get(id);
        segment.reserveAhead(1, 256, 4096);
        expander.explore(id, state, segment, idOf, expand);
        if (!settings.fixDeadlocks && (segment.stateFlags.back() & stateflags::Deadlock)) {
            throwDeadlock(cm, state);
        }
        if ((++explored & 0xFFFF) == 0 && storm::utility::resources::isTerminate()) {
            STORM_LOG_THROW(false, storm::exceptions::AbortException, "Aborted in state space exploration after " << explored << " states.");
        }
    }
    extractStates<Arithmetic, Words>(cm, storage, expander.getOutOfBoundsState(), result);
    return result;
}

inline void cpuRelax() {
#if defined(__x86_64__)
    __builtin_ia32_pause();
#elif defined(__aarch64__)
    asm volatile("yield");
#endif
}

/*!
 * Collects the segments produced by the workers and appends them in the order of state ids to the global matrix.
 * In online mode, segments are committed as soon as all preceding segments are committed (so that memory is released early).
 * Otherwise, all segments are kept until the end of the exploration.
 */
template<typename Real>
class SegmentCommitter {
   public:
    SegmentCommitter(MatrixSegment<Real>& global, bool online) : global(global), online(online) {}

    void submit(MatrixSegment<Real>&& segment) {
        {
            std::lock_guard<std::mutex> lock(pendingMutex);
            pending.emplace(segment.firstState, std::move(segment));
        }
        if (online) {
            drain();
        }
    }

    /// Commits as many segments as possible. Thread-safe.
    void drain() {
        while (true) {
            std::unique_lock<std::mutex> commitLock(commitMutex, std::try_to_lock);
            if (!commitLock.owns_lock()) {
                return;  // Another thread is committing. It will re-check for our segment after releasing the lock.
            }
            while (true) {
                MatrixSegment<Real> segment;
                {
                    std::lock_guard<std::mutex> lock(pendingMutex);
                    auto it = pending.begin();
                    if (it == pending.end() || it->first != nextState.load()) {
                        break;
                    }
                    segment = std::move(it->second);
                    pending.erase(it);
                }
                global.append(segment);
                nextState.store(nextState.load() + segment.getNumberOfStates());
            }
            commitLock.unlock();
            // Re-check (a segment might have been submitted while we were holding the lock)
            std::lock_guard<std::mutex> lock(pendingMutex);
            if (pending.empty() || pending.begin()->first != nextState.load()) {
                return;
            }
        }
    }

    uint64_t getNumberOfCommittedStates() const {
        return nextState.load();
    }
    uint64_t getPendingBytes() {
        std::lock_guard<std::mutex> lock(pendingMutex);
        uint64_t result = 0;
        for (auto const& [first, segment] : pending) {
            result += segment.memoryInBytes();
        }
        return result;
    }

   private:
    MatrixSegment<Real>& global;
    bool online;
    std::mutex pendingMutex, commitMutex;
    std::map<uint64_t, MatrixSegment<Real>> pending;
    std::atomic<uint64_t> nextState{0};
};

/*!
 * Parallel exploration. States are numbered in the order in which they are inserted into the (concurrent) storage. Since ids are dense, the
 * set of states that still need to be explored is always the id range [next, #states). Workers claim batches (contiguous id ranges) from this range.
 * The result of a batch is a matrix segment which is committed to the global matrix in the order of the ids.
 */
template<typename Arithmetic, unsigned Words, typename Storage>
ExplorationResult<typename Arithmetic::Real> exploreInParallel(CompiledModel<Arithmetic> const& cm, SparseModelBuilderSettings const& settings,
                                                               uint64_t numThreads) {
    using Real = typename Arithmetic::Real;
    ExplorationResult<Real> result;
    Storage storage(cm.getLayout().getNumberOfWords(), numThreads, useExactTags(cm, settings));
    storage.setMaximalNumberOfStates(settings.maximalNumberOfStates);
    initSegment(result.matrix, cm);
    result.rowsInGenerationOrder = settings.canonicalStateOrder;
    SegmentCommitter<Real> committer(result.matrix, settings.inOrderCommit);

    if constexpr (hasGate<Storage>) {
        storage.enter();
    }
    cm.enumerateInitialStates([&](uint64_t const* state) {
        auto [id, isNew] = storage.findOrInsert(state);
        if (isNew) {
            result.initialStates.push_back(id);
        }
    });
    if constexpr (hasGate<Storage>) {
        storage.leave();
    }

    std::atomic<uint64_t> next{0};
    std::atomic<uint64_t> idle{0};
    std::atomic<bool> done{false};
    std::atomic<bool> abort{false};
    std::exception_ptr error;
    std::mutex errorMutex;
    std::vector<uint64_t> outOfBoundsState;

    auto worker = [&](uint64_t threadIndex) {
        bool inGate = false;
        auto enterGate = [&]() {
            if constexpr (hasGate<Storage>) {
                storage.enter();
            }
            inGate = true;
        };
        auto leaveGate = [&]() {
            if constexpr (hasGate<Storage>) {
                storage.leave();
            }
            inGate = false;
        };
        try {
            StateExpander<Arithmetic, Words> expander(cm);
            expander.setKeepGenerationOrder(settings.canonicalStateOrder);
            if (threadIndex == 0) {
                outOfBoundsState = expander.getOutOfBoundsState();
            }
            MatrixSegment<Real> segment;
            initSegment(segment, cm);
            auto idOf = [&storage](uint64_t const* state) -> uint32_t { return storage.findOrInsert(state).first; };
            enterGate();
            uint64_t explored = 0;
            while (!abort.load(std::memory_order_relaxed)) {
                uint64_t const available = storage.getNumberOfStates();
                uint64_t current = next.load();
                if (current < available) {
                    uint64_t const batch = std::clamp<uint64_t>((available - current) / (2 * numThreads), 1, 256);
                    uint64_t const end = std::min(current + batch, available);
                    if (!next.compare_exchange_weak(current, end)) {
                        continue;
                    }
                    segment.firstState = current;
                    for (uint64_t id = current; id < end; ++id) {
                        while (!storage.isReady(id)) {
                            if (abort.load(std::memory_order_relaxed)) {
                                throw ExplorationAborted();  // the thread that drew this id failed
                            }
                            cpuRelax();
                        }
                        bool const expand = !settings.explorationStateLimit || storage.getNumberOfStates() < *settings.explorationStateLimit;
                        uint64_t const* state = storage.get(id);
                        expander.explore(static_cast<uint32_t>(id), state, segment, idOf, expand);
                        if (!settings.fixDeadlocks && (segment.stateFlags.back() & stateflags::Deadlock)) {
                            throwDeadlock(cm, state);
                        }
                    }
                    committer.submit(std::move(segment));
                    segment = MatrixSegment<Real>();
                    initSegment(segment, cm);
                    explored += end - current;
                    if (explored >= 0x10000) {
                        explored = 0;
                        STORM_LOG_THROW(!storm::utility::resources::isTerminate(), storm::exceptions::AbortException,
                                        "Aborted in state space exploration.");
                    }
                    continue;
                }
                // No work available right now: become idle. If all threads are idle and there is no work, we are done.
                leaveGate();
                idle.fetch_add(1);
                bool finished = false;
                while (true) {
                    if (done.load() || abort.load()) {
                        finished = true;
                        break;
                    }
                    if (next.load() < storage.getNumberOfStates()) {
                        idle.fetch_sub(1);
                        break;
                    }
                    if (idle.load() == numThreads && next.load() >= storage.getNumberOfStates()) {
                        done.store(true);
                        finished = true;
                        break;
                    }
                    std::this_thread::yield();
                }
                if (finished) {
                    break;
                }
                enterGate();
            }
            if (inGate) {
                leaveGate();
            }
        } catch (ExplorationAborted const&) {
            // Another thread failed and reports the error.
            if (inGate) {
                leaveGate();
            }
            abort.store(true);
        } catch (...) {
            if (inGate) {
                leaveGate();
            }
            std::lock_guard<std::mutex> lock(errorMutex);
            if (!error) {
                error = std::current_exception();
            }
            abort.store(true);
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(numThreads - 1);
    for (uint64_t t = 1; t < numThreads; ++t) {
        threads.emplace_back(worker, t);
    }
    worker(0);
    for (auto& t : threads) {
        t.join();
    }
    if (error) {
        std::rethrow_exception(error);
    }
    committer.drain();
    STORM_LOG_ASSERT(committer.getNumberOfCommittedStates() == storage.getNumberOfStates(), "Not all states have been committed.");
    extractStates<Arithmetic, Words>(cm, storage, outOfBoundsState, result);
    return result;
}

template<typename Arithmetic, unsigned Words>
ExplorationResult<typename Arithmetic::Real> exploreWithStateSize(CompiledModel<Arithmetic> const& cm, SparseModelBuilderSettings const& settings,
                                                                  uint64_t numThreads) {
    using Kind = SparseModelBuilderSettings::StorageKind;
    Kind kind = settings.storage;
    if (kind == Kind::Auto) {
        kind = numThreads == 1 ? Kind::Sequential : Kind::Sharded;  // sharded was faster and leaner than lock-free in our experiments
    }
    switch (kind) {
        case Kind::Sequential:
            STORM_LOG_THROW(numThreads == 1, storm::exceptions::InvalidSettingsException, "The sequential state storage can only be used with one thread.");
            return exploreSequentially<Arithmetic, Words>(cm, settings);
        case Kind::Sharded:
            return exploreInParallel<Arithmetic, Words, ShardedStateStorage<Words>>(cm, settings, numThreads);
        case Kind::LockFree:
        default:
            return exploreInParallel<Arithmetic, Words, LockFreeStateStorage<Words>>(cm, settings, numThreads);
    }
}

template<typename Arithmetic>
ExplorationResult<typename Arithmetic::Real> explore(CompiledModel<Arithmetic> const& cm, SparseModelBuilderSettings const& settings, uint64_t numThreads) {
    if (!settings.forceGenericStateSize) {
        switch (cm.getLayout().getNumberOfWords()) {
            case 1:
                return exploreWithStateSize<Arithmetic, 1>(cm, settings, numThreads);
            case 2:
                return exploreWithStateSize<Arithmetic, 2>(cm, settings, numThreads);
            case 3:
                return exploreWithStateSize<Arithmetic, 3>(cm, settings, numThreads);
            case 4:
                return exploreWithStateSize<Arithmetic, 4>(cm, settings, numThreads);
            default:
                break;
        }
    }
    return exploreWithStateSize<Arithmetic, 0>(cm, settings, numThreads);
}

/// Converts the given vector. If the types coincide, the vector is just moved.
template<typename Target, typename Source>
std::vector<Target> convertVector(std::vector<Source>&& source) {
    if constexpr (std::is_same_v<Target, Source>) {
        return std::move(source);
    } else {
        std::vector<Target> result;
        result.reserve(source.size());
        for (auto const& value : source) {
            result.push_back(storm::utility::convertNumber<Target>(value));
        }
        std::vector<Source>().swap(source);
        return result;
    }
}

/*!
 * Creates the model from the result of the exploration.
 * @tparam ValueType The value type of the model, which may differ from the type of the numbers used during exploration.
 */
template<typename Arithmetic, typename ValueType>
class Assembler {
   public:
    using Real = typename Arithmetic::Real;
    using index_type = storm::storage::SparseMatrixIndexType;

    Assembler(CompiledModel<Arithmetic> const& cm, ExplorationResult<Real>& result) : cm(cm), result(result), numStates(result.numberOfStates) {
        STORM_LOG_ASSERT(result.matrix.getNumberOfStates() == numStates, "Unexpected number of states.");
    }

    std::shared_ptr<storm::models::sparse::Model<ValueType>> assemble(bool canonical) {
        if (canonical) {
            renumberCanonically();
        } else if (!result.rowGroupToId.empty()) {
            renumberToRowGroupOrder();
        } else if (result.rowsInGenerationOrder) {
            sortAllRows();
        }
        auto& segment = result.matrix;
        uint64_t const numRows = segment.getNumberOfRows();

        // Labels, Markovian states, choice labels, origins and valuations are derived first as they need data that is moved into the matrix.
        auto labeling = buildStateLabeling();
        boost::optional<storm::storage::BitVector> markovianStates;
        if (cm.kind == ModelKind::Ma) {
            markovianStates = buildMarkovianStates();
        }
        std::optional<storm::models::sparse::ChoiceLabeling> choiceLabeling;
        if (cm.buildChoiceLabels) {
            choiceLabeling = buildChoiceLabeling(numRows);
        }
        std::optional<std::shared_ptr<storm::storage::sparse::ChoiceOrigins>> choiceOrigins;
        if (cm.buildChoiceOrigins) {
            choiceOrigins = buildChoiceOrigins(numRows);
        }
        std::optional<storm::storage::sparse::Valuations> stateValuations;
        std::optional<std::vector<uint32_t>> observabilityClasses;
        std::optional<storm::storage::sparse::Valuations> observationValuations;
        if (cm.kind == ModelKind::Pomdp) {
            std::tie(observabilityClasses, observationValuations) = buildObservations();
        }
        if (cm.buildStateValuations) {
            stateValuations = buildStateValuations();
        }
        auto rewardModels = buildRewardModels();

        // Transition matrix (moving the CSR arrays)
        bool const nondeterministic = !cm.isDeterministic();
        segment.rowIndications.push_back(segment.entries.size());
        boost::optional<std::vector<index_type>> groups;
        if (nondeterministic) {
            segment.rowGroupIndices.push_back(numRows);
            groups = std::move(segment.rowGroupIndices);
        } else {
            STORM_LOG_ASSERT(numRows == numStates, "Deterministic model has multiple choices in a state.");
        }
        storm::storage::SparseMatrix<ValueType> matrix(numStates, std::move(segment.rowIndications), convertEntries(std::move(segment.entries)), std::move(groups));
        auto statePlayers = std::move(segment.statePlayers);
        segment = MatrixSegment<Real>();

        storm::storage::sparse::ModelComponents<ValueType> components(std::move(matrix), std::move(labeling), std::move(rewardModels),
                                                                      !cm.isDiscreteTime(), std::move(markovianStates));
        components.choiceLabeling = std::move(choiceLabeling);
        components.choiceOrigins = std::move(choiceOrigins);
        components.stateValuations = std::move(stateValuations);
        components.observabilityClasses = std::move(observabilityClasses);
        components.observationValuations = std::move(observationValuations);
        if (cm.kind == ModelKind::Smg) {
            components.statePlayerIndications = std::move(statePlayers);
            components.playerNameToIndexMap = cm.playerNameToIndex;
        }
        if constexpr (!Arithmetic::IsExact) {
            if (cm.stochasticTolerance != 0.0) {
                components.stochasticTolerance = cm.stochasticTolerance;
            }
        }
        storm::models::ModelType type = storm::models::ModelType::Dtmc;
        switch (cm.kind) {
            case ModelKind::Dtmc:
                type = storm::models::ModelType::Dtmc;
                break;
            case ModelKind::Ctmc:
                type = storm::models::ModelType::Ctmc;
                break;
            case ModelKind::Mdp:
                type = storm::models::ModelType::Mdp;
                break;
            case ModelKind::Ma:
                type = storm::models::ModelType::MarkovAutomaton;
                break;
            case ModelKind::Pomdp:
                type = storm::models::ModelType::Pomdp;
                break;
            case ModelKind::Smg:
                type = storm::models::ModelType::Smg;
                break;
        }
        return storm::utility::builder::buildModelFromComponents<ValueType>(type, std::move(components));
    }

   private:
    using RealEntries = decltype(MatrixSegment<Real>::entries);
    using ValueEntries = decltype(MatrixSegment<ValueType>::entries);

    static ValueEntries convertEntries(RealEntries&& entries) {
        if constexpr (std::is_same_v<Real, ValueType>) {
            return std::move(entries);
        } else {
            ValueEntries result;
            result.reserve(entries.size());
            for (auto const& entry : entries) {
                result.emplace_back(entry.getColumn(), storm::utility::convertNumber<ValueType>(entry.getValue()));
            }
            RealEntries().swap(entries);
            return result;
        }
    }

    inline uint32_t toFinal(uint32_t id) const {
        return idToFinal.empty() ? id : idToFinal[id];
    }
    inline uint32_t toId(uint64_t finalIndex) const {
        return finalToId.empty() ? static_cast<uint32_t>(finalIndex) : finalToId[finalIndex];
    }

    void sortAllRows() {
        auto& segment = result.matrix;
        compactRows(segment, [](uint64_t column) { return column; });
    }

    /// Applies the column mapping to all entries, sorts and merges the rows, and removes gaps.
    template<typename Mapping>
    static void compactRows(MatrixSegment<Real>& segment, Mapping const& mapping) {
        auto& entries = segment.entries;
        uint64_t out = 0;
        uint64_t const numRows = segment.getNumberOfRows();
        for (uint64_t row = 0; row < numRows; ++row) {
            uint64_t const begin = segment.rowIndications[row];
            uint64_t const end = row + 1 < numRows ? segment.rowIndications[row + 1] : entries.size();
            segment.rowIndications[row] = out;
            for (uint64_t e = begin; e < end; ++e) {
                entries[e].setColumn(mapping(entries[e].getColumn()));
            }
            auto* newEnd = sortAndMergeRow(entries.data() + begin, entries.data() + end);
            for (auto* it = entries.data() + begin; it != newEnd; ++it) {
                entries[out++] = std::move(*it);
            }
        }
        entries.resize(out);
    }

    /// The row groups are in the final order (e.g. DFS exploration order) but the columns refer to the ids.
    void renumberToRowGroupOrder() {
        finalToId = std::move(result.rowGroupToId);
        idToFinal.assign(numStates, 0);
        for (uint64_t f = 0; f < finalToId.size(); ++f) {
            idToFinal[finalToId[f]] = static_cast<uint32_t>(f);
        }
        compactRows(result.matrix, [this](uint64_t column) { return idToFinal[column]; });
    }

    /*!
     * Computes a canonical numbering that does not depend on the exploration (e.g. thread scheduling): BFS from the initial states, following choices
     * and transitions in the order in which they were generated. The rows are permuted accordingly.
     */
    void renumberCanonically() {
        auto& segment = result.matrix;
        STORM_LOG_ASSERT(result.rowsInGenerationOrder, "Canonical renumbering requires rows in generation order.");
        // row group of each id
        std::vector<uint32_t> idToRowGroup;
        if (!result.rowGroupToId.empty()) {
            idToRowGroup.resize(numStates);
            for (uint64_t g = 0; g < numStates; ++g) {
                idToRowGroup[result.rowGroupToId[g]] = static_cast<uint32_t>(g);
            }
        }
        auto rowGroupOf = [&](uint32_t id) -> uint64_t { return idToRowGroup.empty() ? id : idToRowGroup[id]; };
        auto rowEnd = [&](uint64_t row) { return row + 1 < segment.getNumberOfRows() ? segment.rowIndications[row + 1] : segment.entries.size(); };
        auto groupEnd = [&](uint64_t group) { return group + 1 < numStates ? segment.rowGroupIndices[group + 1] : segment.getNumberOfRows(); };

        uint32_t const unvisited = std::numeric_limits<uint32_t>::max();
        idToFinal.assign(numStates, unvisited);
        finalToId.clear();
        finalToId.reserve(numStates);
        auto visit = [&](uint32_t id) {
            if (idToFinal[id] == unvisited) {
                idToFinal[id] = static_cast<uint32_t>(finalToId.size());
                finalToId.push_back(id);
            }
        };
        for (auto s : result.initialStates) {
            visit(s);
        }
        for (uint64_t current = 0; current < finalToId.size(); ++current) {
            uint64_t const group = rowGroupOf(finalToId[current]);
            for (uint64_t row = segment.rowGroupIndices[group]; row < groupEnd(group); ++row) {
                for (uint64_t e = segment.rowIndications[row]; e < rowEnd(row); ++e) {
                    visit(static_cast<uint32_t>(segment.entries[e].getColumn()));
                }
            }
        }
        STORM_LOG_ASSERT(finalToId.size() == numStates, "Unreachable states found.");

        // Permute the rows
        MatrixSegment<Real> permuted;
        permuted.init(segment.stateRewards.size(), segment.choiceRewards.size(), segment.labelBytes);
        permuted.entries.reserve(segment.entries.size());
        permuted.rowIndications.reserve(segment.getNumberOfRows());
        permuted.rowGroupIndices.reserve(numStates);
        for (uint64_t f = 0; f < numStates; ++f) {
            uint64_t const group = rowGroupOf(finalToId[f]);
            permuted.rowGroupIndices.push_back(permuted.rowIndications.size());
            permuted.stateFlags.push_back(segment.stateFlags[group]);
            if (!segment.statePlayers.empty()) {
                permuted.statePlayers.push_back(segment.statePlayers[group]);
            }
            for (uint64_t r = 0; r < segment.stateRewards.size(); ++r) {
                permuted.stateRewards[r].push_back(segment.stateRewards[r][group]);
            }
            permuted.stateLabels.insert(permuted.stateLabels.end(), segment.stateLabels.begin() + group * segment.labelBytes,
                                        segment.stateLabels.begin() + (group + 1) * segment.labelBytes);
            for (uint64_t row = segment.rowGroupIndices[group]; row < groupEnd(group); ++row) {
                uint64_t const rowStart = permuted.entries.size();
                permuted.rowIndications.push_back(rowStart);
                for (uint64_t e = segment.rowIndications[row]; e < rowEnd(row); ++e) {
                    permuted.entries.emplace_back(idToFinal[segment.entries[e].getColumn()], segment.entries[e].getValue());
                }
                auto* newEnd = sortAndMergeRow(permuted.entries.data() + rowStart, permuted.entries.data() + permuted.entries.size());
                permuted.entries.resize(newEnd - permuted.entries.data());
                for (uint64_t r = 0; r < segment.choiceRewards.size(); ++r) {
                    permuted.choiceRewards[r].push_back(segment.choiceRewards[r][row]);
                }
                auto copyPool = [&](auto const& begins, auto const& pool, auto& newBegins, auto& newPool) {
                    if (begins.empty()) {
                        return;
                    }
                    uint64_t const b = begins[row];
                    uint64_t const e = row + 1 < begins.size() ? begins[row + 1] : pool.size();
                    newBegins.push_back(newPool.size());
                    newPool.insert(newPool.end(), pool.begin() + b, pool.begin() + e);
                };
                copyPool(segment.choiceLabelBegin, segment.choiceLabelPool, permuted.choiceLabelBegin, permuted.choiceLabelPool);
                copyPool(segment.choiceOriginBegin, segment.choiceOriginPool, permuted.choiceOriginBegin, permuted.choiceOriginPool);
            }
        }
        segment = std::move(permuted);
        result.rowGroupToId.clear();
    }

    storm::models::sparse::StateLabeling buildStateLabeling() const {
        auto const& segment = result.matrix;
        storm::models::sparse::StateLabeling labeling(numStates);
        for (uint64_t l = 0; l < cm.labels.size(); ++l) {
            storm::storage::BitVector bv(numStates, false);
            uint64_t const byte = l / 8;
            uint8_t const bit = static_cast<uint8_t>(1u << (l % 8));
            for (uint64_t s = 0; s < numStates; ++s) {
                if (segment.stateLabels[s * segment.labelBytes + byte] & bit) {
                    bv.set(s);
                }
            }
            labeling.addLabel(cm.labels[l].first, std::move(bv));
        }
        auto statesWithFlag = [&](uint8_t flag) {
            storm::storage::BitVector bv(numStates, false);
            for (uint64_t s = 0; s < numStates; ++s) {
                if (segment.stateFlags[s] & flag) {
                    bv.set(s);
                }
            }
            return bv;
        };
        auto addSpecialLabel = [&labeling](std::string const& label, storm::storage::BitVector&& states) {
            if (!labeling.containsLabel(label)) {
                labeling.addLabel(label, std::move(states));
            }
        };
        storm::storage::BitVector initial(numStates, false);
        for (auto s : result.initialStates) {
            initial.set(toFinal(s));
        }
        addSpecialLabel("init", std::move(initial));
        addSpecialLabel("deadlock", statesWithFlag(stateflags::Deadlock));
        if (auto unexplored = statesWithFlag(stateflags::Unexplored); !unexplored.empty()) {
            addSpecialLabel("unexplored", std::move(unexplored));
        }
        if (cm.addOverlappingGuardsLabel) {
            STORM_LOG_THROW(!labeling.containsLabel("overlap_guards"), storm::exceptions::WrongFormatException,
                            "Label 'overlap_guards' is reserved when adding overlapping guard labels.");
            addSpecialLabel("overlap_guards", statesWithFlag(stateflags::OverlappingGuards));
        }
        if (cm.addOutOfBoundsState && result.outOfBoundsState) {
            STORM_LOG_THROW(!labeling.containsLabel("out_of_bounds"), storm::exceptions::WrongFormatException,
                            "Label 'out_of_bounds' is reserved when adding out of bounds states.");
            storm::storage::BitVector oob(numStates, false);
            oob.set(toFinal(*result.outOfBoundsState));
            addSpecialLabel("out_of_bounds", std::move(oob));
        }
        return labeling;
    }

    std::unordered_map<std::string, storm::models::sparse::StandardRewardModel<ValueType>> buildRewardModels() {
        auto& segment = result.matrix;
        std::unordered_map<std::string, storm::models::sparse::StandardRewardModel<ValueType>> rewardModels;
        uint64_t stateRewardIndex = 0, actionRewardIndex = 0;
        for (auto const& rm : cm.rewardModels) {
            std::optional<std::vector<ValueType>> stateRewards, actionRewards;
            if (rm.hasStateRewards()) {
                stateRewards = convertVector<ValueType>(std::move(segment.stateRewards[stateRewardIndex++]));
            }
            if (rm.hasActionRewards()) {
                actionRewards = convertVector<ValueType>(std::move(segment.choiceRewards[actionRewardIndex++]));
            }
            rewardModels.emplace(rm.name, storm::models::sparse::StandardRewardModel<ValueType>(std::move(stateRewards), std::move(actionRewards)));
        }
        return rewardModels;
    }

    storm::storage::BitVector buildMarkovianStates() const {
        auto const& segment = result.matrix;
        storm::storage::BitVector markovian(numStates, false);
        for (uint64_t s = 0; s < numStates; ++s) {
            if (segment.stateFlags[s] & stateflags::Markovian) {
                markovian.set(s);
            }
        }
        return markovian;
    }

    storm::models::sparse::ChoiceLabeling buildChoiceLabeling(uint64_t numRows) const {
        auto const& segment = result.matrix;
        storm::models::sparse::ChoiceLabeling labeling(numRows);
        std::map<uint32_t, storm::storage::BitVector> actionToRows;
        for (uint64_t r = 0; r < numRows; ++r) {
            uint64_t const end = r + 1 < numRows ? segment.choiceLabelBegin[r + 1] : segment.choiceLabelPool.size();
            for (uint64_t l = segment.choiceLabelBegin[r]; l < end; ++l) {
                auto it = actionToRows.try_emplace(segment.choiceLabelPool[l], numRows, false).first;
                it->second.set(r);
            }
        }
        for (auto& [action, rows] : actionToRows) {
            labeling.addLabel(cm.getActionName(action), std::move(rows));
        }
        return labeling;
    }

    std::shared_ptr<storm::storage::sparse::ChoiceOrigins> buildChoiceOrigins(uint64_t numRows) const {
        auto const& segment = result.matrix;
        STORM_LOG_ASSERT(storm::storage::sparse::ChoiceOrigins::getIdentifierForChoicesWithNoOrigin() == 0, "Unexpected identifier.");
        std::vector<uint64_t> identifiers(numRows, 0);
        std::map<std::vector<uint64_t>, uint64_t> setToIdentifier;
        setToIdentifier.emplace(std::vector<uint64_t>(), 0);
        std::vector<uint64_t> current;
        for (uint64_t r = 0; r < numRows; ++r) {
            uint64_t const end = r + 1 < numRows ? segment.choiceOriginBegin[r + 1] : segment.choiceOriginPool.size();
            current.assign(segment.choiceOriginPool.begin() + segment.choiceOriginBegin[r], segment.choiceOriginPool.begin() + end);
            identifiers[r] = setToIdentifier.try_emplace(current, setToIdentifier.size()).first->second;
        }
        std::vector<std::vector<uint64_t>> identifierToEdges(setToIdentifier.size());
        for (auto const& [set, id] : setToIdentifier) {
            identifierToEdges[id] = set;
        }
        return cm.createChoiceOrigins(std::move(identifiers), identifierToEdges);
    }

    /*!
     * States with the same values for all observable variables and expressions get the same observation. Observations are numbered in the order of the
     * first state that has this observation.
     */
    std::pair<std::vector<uint32_t>, std::optional<storm::storage::sparse::Valuations>> buildObservations() const {
        auto const& layout = cm.getLayout();
        uint64_t const numWords = layout.getNumberOfWords();
        uint64_t const layoutBytes = layout.getNumberOfBytes();
        std::vector<uint64_t> mask(numWords + 1, 0);
        for (uint64_t i = 0; i < layout.getVariables().size(); ++i) {
            if (layout.isObservable(i)) {
                layout.getVariable(i).writeRaw(mask.data(), layout.getVariable(i).mask);
            }
        }

        CompiledExpressionEvaluator<Arithmetic> evaluator(cm.expressionCode);
        std::vector<uint32_t> classes(numStates);
        std::map<std::vector<uint64_t>, uint32_t> observationToClass;
        std::vector<std::vector<uint64_t>> observationOfClass;
        std::vector<uint64_t> state(numWords + 1, 0);
        std::vector<uint64_t> observation(numWords + cm.observations.size());
        for (uint64_t s = 0; s < numStates; ++s) {
            std::memcpy(state.data(), result.stateBytes.data() + uint64_t(toId(s)) * layoutBytes, layoutBytes);
            for (uint64_t w = 0; w < numWords; ++w) {
                observation[w] = state[w] & mask[w];
            }
            EvaluationContext<Arithmetic> const context{state.data(), cm.transientDefaults.data()};
            for (uint64_t o = 0; o < cm.observations.size(); ++o) {
                observation[numWords + o] = static_cast<uint64_t>(evaluator.evaluateInt(cm.observations[o].expression, context));
            }
            auto const [it, isNew] = observationToClass.try_emplace(observation, static_cast<uint32_t>(observationOfClass.size()));
            if (isNew && cm.buildObservationValuations) {
                observationOfClass.push_back(observation);
            } else if (isNew) {
                observationOfClass.emplace_back();  // only the number of classes is relevant
            }
            classes[s] = it->second;
        }

        std::optional<storm::storage::sparse::Valuations> valuations;
        if (cm.buildObservationValuations) {
            auto const manager = cm.getManager().getSharedPointer();
            storm::storage::sparse::ValuationDescriptionBuilder builder(manager);
            for (uint64_t i = 0; i < layout.getVariables().size(); ++i) {
                auto const& variable = layout.getVariable(i);
                if (layout.isObservable(i)) {
                    if (variable.encoding == PackedVariable::Encoding::Bool) {
                        builder.addBooleanVariable(variable.variable);
                    } else {
                        builder.addIntegerVariable(variable.variable, variable.lower, variable.upper);
                    }
                }
            }
            for (auto const& o : cm.observations) {
                if (o.expression.kind == ValueKind::Bool) {
                    builder.addBooleanVariable(o.variable);
                } else {
                    builder.addIntegerVariable(o.variable, std::numeric_limits<int64_t>::min(), std::numeric_limits<int64_t>::max());
                }
            }
            storm::storage::sparse::ValuationsStorage storage(builder.buildClassDescription(), manager);
            storage.resize(observationOfClass.size());
            for (uint64_t c = 0; c < observationOfClass.size(); ++c) {
                for (uint64_t i = 0; i < layout.getVariables().size(); ++i) {
                    auto const& variable = layout.getVariable(i);
                    if (layout.isObservable(i)) {
                        writeIntegerOrBoolean(storage, c, variable.variable, variable.encoding == PackedVariable::Encoding::Bool,
                                              variable.read(observationOfClass[c].data()));
                    }
                }
                for (uint64_t o = 0; o < cm.observations.size(); ++o) {
                    writeIntegerOrBoolean(storage, c, cm.observations[o].variable, cm.observations[o].expression.kind == ValueKind::Bool,
                                          static_cast<int64_t>(observationOfClass[c][numWords + o]));
                }
            }
            valuations.emplace(std::move(storage));
        }
        return {std::move(classes), std::move(valuations)};
    }

    static void writeIntegerOrBoolean(storm::storage::sparse::ValuationsStorage& storage, uint64_t entity, storm::expressions::Variable const& variable,
                                      bool isBoolean, int64_t value) {
        if (isBoolean) {
            storage.writeValue(entity, variable, value != 0);
        } else {
            storage.writeValue(entity, variable, value);
        }
    }

    storm::storage::sparse::Valuations buildStateValuations() {
        auto const& layout = cm.getLayout();
        auto manager = cm.getManager().getSharedPointer();
        storm::storage::sparse::ValuationDescriptionBuilder builder(manager);
        builder.addVariables(layout.getDescription(), true);
        for (uint64_t slot = 0; slot < cm.transientVariables.size(); ++slot) {
            auto const& var = cm.transientVariables.getVariable(slot);
            switch (cm.transientVariables.getKind(slot)) {
                case ValueKind::Bool:
                    builder.addBooleanVariable(var);
                    break;
                case ValueKind::Int:
                    if (cm.transientIntegerBounds[slot]) {
                        builder.addIntegerVariable(var, cm.transientIntegerBounds[slot]->first, cm.transientIntegerBounds[slot]->second);
                    } else {
                        builder.addIntegerVariable(var, std::numeric_limits<int64_t>::min(), std::numeric_limits<int64_t>::max());
                    }
                    break;
                case ValueKind::Real:
                    if constexpr (Arithmetic::IsExact) {
                        builder.addRationalVariable(var, 128);
                    } else {
                        builder.addDoubleVariable(var);
                    }
                    break;
            }
        }
        auto description = builder.buildClassDescription();
        uint64_t const layoutBytes = layout.getNumberOfBytes();
        uint64_t const entityBytes = description.sizeInBits() / 8;
        STORM_LOG_ASSERT(entityBytes >= layoutBytes, "Unexpected valuation size.");
        std::vector<char> bytes;
        if (entityBytes == layoutBytes && finalToId.empty()) {
            bytes = std::move(result.stateBytes);
        } else {
            bytes.assign(numStates * entityBytes, 0);
            for (uint64_t s = 0; s < numStates; ++s) {
                std::memcpy(bytes.data() + s * entityBytes, result.stateBytes.data() + uint64_t(toId(s)) * layoutBytes, layoutBytes);
            }
        }
        storm::storage::sparse::ValuationsStorage storage(numStates, description, std::move(bytes), manager);
        if (cm.transientVariables.size() > 0) {
            // The values of transient variables in a state are given by the transient values of the locations (or their initial values).
            CompiledExpressionEvaluator<Arithmetic> evaluator(cm.expressionCode);
            std::vector<uint64_t> state(layout.getNumberOfWords() + 1, 0);
            std::vector<typename Arithmetic::Value> transients(cm.transientDefaults);
            for (uint64_t s = 0; s < numStates; ++s) {
                std::fill(state.begin(), state.end(), 0);
                std::memcpy(state.data(), result.stateBytes.data() + uint64_t(toId(s)) * layoutBytes, layoutBytes);
                std::copy(cm.transientDefaults.begin(), cm.transientDefaults.end(), transients.begin());
                EvaluationContext<Arithmetic> ctx{state.data(), cm.transientDefaults.data()};
                for (auto const& automaton : cm.automata) {
                    uint64_t const location = static_cast<uint64_t>(layout.getVariable(automaton.locationVariable).read(state.data()));
                    for (uint32_t a = automaton.locationTransientOffsets[location]; a < automaton.locationTransientOffsets[location + 1]; ++a) {
                        auto const& assignment = cm.assignments[a];
                        transients[assignment.index] = evaluator.evaluate(assignment.value, ctx);
                    }
                }
                for (uint64_t slot = 0; slot < cm.transientVariables.size(); ++slot) {
                    auto const& var = cm.transientVariables.getVariable(slot);
                    switch (cm.transientVariables.getKind(slot)) {
                        case ValueKind::Bool:
                            storage.writeValue(s, var, Arithmetic::toBool(transients[slot]));
                            break;
                        case ValueKind::Int:
                            storage.writeValue(s, var, static_cast<int64_t>(Arithmetic::toInt(transients[slot])));
                            break;
                        case ValueKind::Real:
                            if constexpr (Arithmetic::IsExact) {
                                storage.writeValue(s, var, storm::RationalNumber(Arithmetic::toReal(transients[slot])));
                            } else {
                                storage.writeValue(s, var, static_cast<double>(Arithmetic::toReal(transients[slot])));
                            }
                            break;
                    }
                }
            }
        }
        std::vector<char>().swap(result.stateBytes);
        return storm::storage::sparse::Valuations(std::move(storage));
    }

    CompiledModel<Arithmetic> const& cm;
    ExplorationResult<Real>& result;
    uint64_t const numStates;
    std::vector<uint32_t> idToFinal, finalToId;  // empty if final index == id
};

}  // namespace
}  // namespace sparsemodel

std::string SparseModelBuilderStatistics::toString() const {
    std::stringstream ss;
    ss << "Sparse model builder statistics:\n";
    ss << "  preprocessing/compilation: " << preprocessingSeconds << "s\n";
    ss << "  exploration:               " << explorationSeconds << "s (" << threads << " thread(s))\n";
    ss << "  assembly:                  " << assemblySeconds << "s\n";
    ss << "  states: " << numberOfStates << ", choices: " << numberOfChoices << ", transitions: " << numberOfTransitions << "\n";
    ss << "  state size: " << bitsPerState << " bits (" << wordsPerState << " word(s))\n";
    ss << "  state storage: " << stateStorageBytes / (1024.0 * 1024.0) << " MiB, matrix data after exploration: " << explorationBufferBytes / (1024.0 * 1024.0)
       << " MiB\n";
    return ss.str();
}

SparseModelBuilderSettings SparseModelBuilderSettings::fromGlobalSettings() {
    SparseModelBuilderSettings result;
    auto const& buildSettings = storm::settings::getModule<storm::settings::modules::BuildSettings>();
    result.numberOfThreads = buildSettings.getSparseBuilderThreads();
    result.canonicalStateOrder = buildSettings.isSparseBuilderCanonicalOrderSet();
    std::string const storage = buildSettings.getSparseBuilderStorage();
    if (storage == "sequential") {
        result.storage = StorageKind::Sequential;
    } else if (storage == "sharded") {
        result.storage = StorageKind::Sharded;
    } else if (storage == "lockfree") {
        result.storage = StorageKind::LockFree;
    } else {
        result.storage = StorageKind::Auto;
    }
    result.forceGenericStateSize = buildSettings.isSparseBuilderGenericStateSizeSet();
    result.inOrderCommit = buildSettings.getSparseBuilderCommitMode() == "online";
    result.exactTags = !buildSettings.isSparseBuilderNoExactTagsSet();
    result.printStatistics = buildSettings.isSparseBuilderStatisticsSet();
    if (buildSettings.isExplorationOrderSet()) {
        result.explorationOrder = buildSettings.getExplorationOrder();
    }
    if (buildSettings.isExplorationStateLimitSet()) {
        result.explorationStateLimit = buildSettings.getExplorationStateLimit();
    }
    result.exactArithmetic = buildSettings.isPedanticSet();
    result.fixDeadlocks = !buildSettings.isDontFixDeadlocksSet();
    return result;
}

template<typename ValueType>
SparseModelBuilder<ValueType>::SparseModelBuilder(storm::languages::SymbolicModelDescription const& model, BuilderOptions const& options,
                                                  SparseModelBuilderSettings const& settings)
    : model(model), options(options), settings(settings) {
    // Intentionally left empty
}

template<typename ValueType>
std::shared_ptr<storm::models::sparse::Model<ValueType>> SparseModelBuilder<ValueType>::build() {
    if constexpr (std::is_same_v<ValueType, double>) {
        if (!settings.exactArithmetic) {
            return buildWithArithmetic<sparsemodel::DefaultArithmetic>();
        }
    }
    return buildWithArithmetic<sparsemodel::ExactArithmetic>();
}

template<typename ValueType>
template<typename Arithmetic>
std::shared_ptr<storm::models::sparse::Model<ValueType>> SparseModelBuilder<ValueType>::buildWithArithmetic() {
    auto start = sparsemodel::Clock::now();
    std::unique_ptr<sparsemodel::CompiledModel<Arithmetic>> compiledModel;
    if (model.isJaniModel()) {
        compiledModel = std::make_unique<sparsemodel::CompiledJaniModel<Arithmetic>>(model.asJaniModel(), options);
    } else {
        STORM_LOG_THROW(model.isPrismProgram(), storm::exceptions::NotSupportedException, "Can not build a sparse model from this model description.");
        compiledModel = std::make_unique<sparsemodel::CompiledPrismModel<Arithmetic>>(model.asPrismProgram(), options);
    }
    auto const& cm = *compiledModel;
    statistics.preprocessingSeconds = sparsemodel::secondsSince(start);
    statistics.wordsPerState = cm.getLayout().getNumberOfWords();
    statistics.bitsPerState = cm.getLayout().getNumberOfBits();

    uint64_t numThreads = settings.numberOfThreads;
    if (numThreads == 0) {
        numThreads = std::max<uint64_t>(1, std::thread::hardware_concurrency());
    }
    if (settings.explorationOrder == ExplorationOrder::Dfs && numThreads > 1) {
        STORM_LOG_WARN("Depth-first exploration is only supported with a single thread. Using breadth-first exploration in parallel.");
    }
    statistics.threads = numThreads;

    // In the sequential BFS case, the ids are already canonical. Otherwise, we renumber on request.
    bool const sequential = numThreads == 1 && settings.storage != SparseModelBuilderSettings::StorageKind::Sharded &&
                            settings.storage != SparseModelBuilderSettings::StorageKind::LockFree;
    SparseModelBuilderSettings effectiveSettings = settings;
    effectiveSettings.canonicalStateOrder = settings.canonicalStateOrder && !(sequential && settings.explorationOrder == ExplorationOrder::Bfs);

    start = sparsemodel::Clock::now();
    auto explorationResult = sparsemodel::explore(cm, effectiveSettings, numThreads);
    statistics.explorationSeconds = sparsemodel::secondsSince(start);
    statistics.stateStorageBytes = explorationResult.storageBytes;
    statistics.explorationBufferBytes = explorationResult.matrix.memoryInBytes();

    start = sparsemodel::Clock::now();
    sparsemodel::Assembler<Arithmetic, ValueType> assembler(cm, explorationResult);
    auto result = assembler.assemble(effectiveSettings.canonicalStateOrder);
    statistics.assemblySeconds = sparsemodel::secondsSince(start);
    statistics.numberOfStates = result->getNumberOfStates();
    statistics.numberOfChoices = result->getNumberOfChoices();
    statistics.numberOfTransitions = result->getNumberOfTransitions();
    if (settings.printStatistics) {
        std::cout << statistics.toString();
    }
    return result;
}

template<typename ValueType>
bool SparseModelBuilder<ValueType>::canHandle(storm::languages::SymbolicModelDescription const& model) {
    if (model.isJaniModel()) {
        return sparsemodel::CompiledJaniModel<sparsemodel::ExactArithmetic>::canHandle(model.asJaniModel());
    }
    return model.isPrismProgram() && sparsemodel::CompiledPrismModel<sparsemodel::ExactArithmetic>::canHandle(model.asPrismProgram());
}

template class SparseModelBuilder<double>;
template class SparseModelBuilder<storm::RationalNumber>;

}  // namespace storm::builder
