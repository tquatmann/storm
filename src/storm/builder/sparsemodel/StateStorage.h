#pragma once

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstring>
#include <memory>
#include <mutex>
#include <optional>
#include <shared_mutex>
#include <thread>
#include <vector>

#include "storm/exceptions/OutOfRangeException.h"
#include "storm/utility/macros.h"

namespace storm::builder::sparsemodel {

/*!
 * Number of 64-bit words of a packed state. If Words == 0, the number of words is only known at runtime.
 * Words == 1 is the "small state optimization": a state is a single uint64_t.
 */
template<unsigned Words>
struct StateSize {
    static constexpr bool IsDynamic = (Words == 0);
    explicit StateSize(uint64_t runtimeWords) : runtime(runtimeWords) {
        STORM_LOG_ASSERT(IsDynamic || runtimeWords == Words, "Inconsistent state size.");
    }
    inline uint64_t words() const {
        if constexpr (IsDynamic) {
            return runtime;
        } else {
            return Words;
        }
    }
    uint64_t runtime;
};

inline uint64_t mix64(uint64_t x) {
    // A 64-bit finalizer (based on MurmurHash3 / splitmix64)
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

template<unsigned Words>
inline uint64_t hashState(uint64_t const* state, StateSize<Words> size) {
    if constexpr (Words == 1) {
        return mix64(state[0]);
    } else {
        uint64_t h = 0x9E3779B97F4A7C15ULL;
        for (uint64_t i = 0; i < size.words(); ++i) {
            h = mix64(h ^ state[i]) + i;
        }
        return h;
    }
}

template<unsigned Words>
inline bool statesEqual(uint64_t const* a, uint64_t const* b, StateSize<Words> size) {
    if constexpr (Words == 1) {
        return a[0] == b[0];
    } else if constexpr (Words == 2) {
        return a[0] == b[0] && a[1] == b[1];
    } else {
        return std::memcmp(a, b, size.words() * sizeof(uint64_t)) == 0;
    }
}

template<unsigned Words>
inline void copyState(uint64_t* dst, uint64_t const* src, StateSize<Words> size) {
    if constexpr (Words == 1) {
        dst[0] = src[0];
    } else {
        std::memcpy(dst, src, size.words() * sizeof(uint64_t));
    }
}

/*!
 * Stores the states by id in chunks of fixed size. Chunks are never moved, so pointers to states remain valid and the arena can be filled concurrently.
 */
class StateArena {
   public:
    static constexpr uint64_t ChunkShift = 16;
    static constexpr uint64_t ChunkSize = uint64_t(1) << ChunkShift;
    static constexpr uint64_t MaxChunks = (uint64_t(1) << 32) / ChunkSize;

    explicit StateArena(uint64_t words) : words(words), chunks(new std::atomic<uint64_t*>[MaxChunks]) {
        for (uint64_t i = 0; i < MaxChunks; ++i) {
            chunks[i].store(nullptr, std::memory_order_relaxed);
        }
    }
    ~StateArena() {
        for (uint64_t i = 0; i < MaxChunks; ++i) {
            delete[] chunks[i].load(std::memory_order_relaxed);
        }
    }
    StateArena(StateArena const&) = delete;
    StateArena& operator=(StateArena const&) = delete;

    inline uint64_t* get(uint64_t id) {
        return chunks[id >> ChunkShift].load(std::memory_order_acquire) + (id & (ChunkSize - 1)) * words;
    }
    inline uint64_t const* get(uint64_t id) const {
        return chunks[id >> ChunkShift].load(std::memory_order_acquire) + (id & (ChunkSize - 1)) * words;
    }

    /// Makes sure that the chunk holding the given id exists. Thread-safe.
    inline uint64_t* getOrCreate(uint64_t id) {
        uint64_t const chunkIndex = id >> ChunkShift;
        STORM_LOG_THROW(chunkIndex < MaxChunks, storm::exceptions::OutOfRangeException, "Too many states (at most 2^32 states are supported).");
        uint64_t* chunk = chunks[chunkIndex].load(std::memory_order_acquire);
        if (chunk == nullptr) {
            uint64_t* fresh = new uint64_t[ChunkSize * words];
            if (chunks[chunkIndex].compare_exchange_strong(chunk, fresh, std::memory_order_acq_rel)) {
                chunk = fresh;
            } else {
                delete[] fresh;
            }
        }
        return chunk + (id & (ChunkSize - 1)) * words;
    }

    uint64_t getNumberOfWords() const {
        return words;
    }

    uint64_t memoryInBytes(uint64_t numStates) const {
        return ((numStates + ChunkSize - 1) / ChunkSize) * ChunkSize * words * sizeof(uint64_t) + MaxChunks * sizeof(void*);
    }

   private:
    uint64_t words;
    std::unique_ptr<std::atomic<uint64_t*>[]> chunks;
};

/*!
 * Computes the 32-bit tag that is stored in a hash table slot. If states fit into 32 bits ("exact tags"), the tag is the state itself.
 * Then, two states are equal iff their tags are equal and the state does not need to be fetched from the arena for comparisons.
 */
template<unsigned Words>
inline uint32_t computeTag(uint64_t const* state, uint64_t hash, bool exactTags, unsigned shift) {
    if constexpr (Words == 1) {
        if (exactTags) {
            return static_cast<uint32_t>(state[0]);
        }
    }
    return static_cast<uint32_t>(hash >> shift);
}

template<unsigned Words>
inline bool tagMatches(uint32_t slotTag, uint32_t tag, bool exactTags, StateArena const& arena, uint32_t id, uint64_t const* state, StateSize<Words> size) {
    if (slotTag != tag) {
        return false;
    }
    if constexpr (Words == 1) {
        if (exactTags) {
            return true;
        }
    }
    return statesEqual<Words>(arena.get(id), state, size);
}

/// Hash table slot: upper 32 bits hold a hash tag, lower 32 bits the state id.
namespace slot {
constexpr uint64_t Empty = ~uint64_t(0);
constexpr uint32_t BusyId = 0xFFFFFFFEu;
inline uint32_t id(uint64_t s) {
    return static_cast<uint32_t>(s);
}
inline uint32_t tag(uint64_t s) {
    return static_cast<uint32_t>(s >> 32);
}
inline uint64_t make(uint32_t tag, uint32_t id) {
    return (uint64_t(tag) << 32) | id;
}
}  // namespace slot

/// State ids are 32 bit. The two largest values are reserved (empty and busy slots).
constexpr uint64_t MaxNumberOfStates = slot::BusyId;

[[noreturn]] inline void throwTooManyStates(uint64_t limit) {
    throw storm::exceptions::OutOfRangeException() << "The state space has more than " << limit
                                                   << " states, which is the maximal number of states supported by the sparse model builder"
                                                   << (limit == MaxNumberOfStates ? " (state indices are 32 bit)." : " (as configured).");
}

/// Thrown by threads that wait for another thread that failed. The failing thread reports the actual error.
struct ExplorationAborted {};

/*!
 * Sequential state storage: open addressing with linear probing on (tag, id) slots. The states themselves live in the arena.
 */
template<unsigned Words>
class SequentialStateStorage {
   public:
    static constexpr bool IsConcurrent = false;
    SequentialStateStorage(uint64_t words, uint64_t expectedStates = 0, bool exactTags = false) : size(words), arena(words), exactTags(exactTags) {
        uint64_t capacity = 1 << 12;
        while (capacity < 2 * expectedStates) {
            capacity <<= 1;
        }
        table.assign(capacity, slot::Empty);
        mask = capacity - 1;
    }

    /// Returns the id of the state and whether it was newly inserted.
    inline std::pair<uint32_t, bool> findOrInsert(uint64_t const* state) {
        uint64_t const h = hashState<Words>(state, size);
        uint32_t const tag = computeTag<Words>(state, h, exactTags, 32);
        uint64_t idx = h & mask;
        while (true) {
            uint64_t const s = table[idx];
            if (s == slot::Empty) {
                if (count >= maxStates) {
                    throwTooManyStates(maxStates);
                }
                uint32_t const id = static_cast<uint32_t>(count);
                copyState<Words>(arena.getOrCreate(id), state, size);
                table[idx] = slot::make(tag, id);
                ++count;
                if (count * 4 > table.size() * 3) {
                    grow();
                }
                return {id, true};
            }
            if (tagMatches<Words>(slot::tag(s), tag, exactTags, arena, slot::id(s), state, size)) {
                return {slot::id(s), false};
            }
            idx = (idx + 1) & mask;
        }
    }

    /// Returns the id of the state if it is present
    inline std::optional<uint32_t> find(uint64_t const* state) const {
        uint64_t const h = hashState<Words>(state, size);
        uint32_t const tag = computeTag<Words>(state, h, exactTags, 32);
        uint64_t idx = h & mask;
        while (true) {
            uint64_t const s = table[idx];
            if (s == slot::Empty) {
                return std::nullopt;
            }
            if (tagMatches<Words>(slot::tag(s), tag, exactTags, arena, slot::id(s), state, size)) {
                return slot::id(s);
            }
            idx = (idx + 1) & mask;
        }
    }

    inline uint64_t const* get(uint64_t id) const {
        return arena.get(id);
    }
    inline bool isReady(uint64_t) const {
        return true;
    }
    uint64_t getNumberOfStates() const {
        return count;
    }
    /// Lowers the maximal number of states (used for testing the error handling)
    void setMaximalNumberOfStates(uint64_t limit) {
        maxStates = std::min(limit, MaxNumberOfStates);
    }
    StateArena const& getArena() const {
        return arena;
    }
    uint64_t memoryInBytes() const {
        return table.size() * sizeof(uint64_t) + arena.memoryInBytes(count);
    }

   private:
    void grow() {
        std::vector<uint64_t> newTable(table.size() * 2, slot::Empty);
        uint64_t const newMask = newTable.size() - 1;
        for (uint64_t const s : table) {
            if (s != slot::Empty) {
                uint64_t idx = hashState<Words>(arena.get(slot::id(s)), size) & newMask;
                while (newTable[idx] != slot::Empty) {
                    idx = (idx + 1) & newMask;
                }
                newTable[idx] = s;
            }
        }
        table = std::move(newTable);
        mask = newMask;
    }

    StateSize<Words> size;
    StateArena arena;
    bool exactTags;
    std::vector<uint64_t> table;
    uint64_t mask;
    uint64_t count{0};
    uint64_t maxStates{MaxNumberOfStates};
};

/*!
 * Concurrent state storage based on sharding: The hash determines a shard, each shard is a sequential hash table protected by its own lock.
 * New ids are drawn from a global atomic counter.
 */
template<unsigned Words>
class ShardedStateStorage {
   public:
    static constexpr bool IsConcurrent = true;
    ShardedStateStorage(uint64_t words, uint64_t numThreads, bool exactTags = false) : size(words), arena(words), exactTags(exactTags) {
        uint64_t numShards = 64;
        while (numShards < numThreads * 64) {
            numShards <<= 1;
        }
        shardBits = 0;
        while ((uint64_t(1) << shardBits) < numShards) {
            ++shardBits;
        }
        shards = std::vector<Shard>(numShards);
        for (auto& s : shards) {
            s.table.assign(256, slot::Empty);
            s.mask = 255;
        }
        ready = std::make_unique<ReadyFlags>();
    }

    inline std::pair<uint32_t, bool> findOrInsert(uint64_t const* state) {
        uint64_t const h = hashState<Words>(state, size);
        uint32_t const tag = computeTag<Words>(state, h, exactTags, 20);
        Shard& shard = shards[h >> (64 - shardBits)];
        std::lock_guard<SpinLock> guard(shard.lock);
        uint64_t idx = h & shard.mask;
        while (true) {
            uint64_t const s = shard.table[idx];
            if (s == slot::Empty) {
                uint64_t const id = counter.fetch_add(1, std::memory_order_relaxed);
                if (id >= maxStates) {
                    throwTooManyStates(maxStates);  // the id is never used: getNumberOfStates() is capped
                }
                copyState<Words>(arena.getOrCreate(id), state, size);
                ready->set(id);
                shard.table[idx] = slot::make(tag, static_cast<uint32_t>(id));
                if (++shard.count * 4 > shard.table.size() * 3) {
                    growShard(shard);
                }
                return {static_cast<uint32_t>(id), true};
            }
            if (tagMatches<Words>(slot::tag(s), tag, exactTags, arena, slot::id(s), state, size)) {
                return {slot::id(s), false};
            }
            idx = (idx + 1) & shard.mask;
        }
    }

    inline uint64_t const* get(uint64_t id) const {
        return arena.get(id);
    }
    inline bool isReady(uint64_t id) const {
        return ready->isSet(id);
    }
    /// The number of states with an id. Ids beyond the limit are drawn only by failing insertions and are never used.
    uint64_t getNumberOfStates() const {
        return std::min(counter.load(std::memory_order_acquire), maxStates);
    }
    /// Lowers the maximal number of states (used for testing the error handling)
    void setMaximalNumberOfStates(uint64_t limit) {
        maxStates = std::min(limit, MaxNumberOfStates);
    }
    StateArena const& getArena() const {
        return arena;
    }
    uint64_t memoryInBytes() const {
        uint64_t result = arena.memoryInBytes(getNumberOfStates()) + ready->memoryInBytes(getNumberOfStates());
        for (auto const& s : shards) {
            result += s.table.size() * sizeof(uint64_t);
        }
        return result;
    }

    std::optional<uint32_t> find(uint64_t const* state) const {
        uint64_t const h = hashState<Words>(state, size);
        uint32_t const tag = computeTag<Words>(state, h, exactTags, 20);
        Shard const& shard = shards[h >> (64 - shardBits)];
        uint64_t idx = h & shard.mask;
        while (true) {
            uint64_t const s = shard.table[idx];
            if (s == slot::Empty) {
                return std::nullopt;
            }
            if (tagMatches<Words>(slot::tag(s), tag, exactTags, arena, slot::id(s), state, size)) {
                return slot::id(s);
            }
            idx = (idx + 1) & shard.mask;
        }
    }

    /// Ready flags signal that a state has been completely written to the arena (needed because ids are allocated before the state is written).
    class ReadyFlags {
       public:
        ReadyFlags() : chunks(new std::atomic<std::atomic<uint8_t>*>[StateArena::MaxChunks]) {
            for (uint64_t i = 0; i < StateArena::MaxChunks; ++i) {
                chunks[i].store(nullptr, std::memory_order_relaxed);
            }
        }
        ~ReadyFlags() {
            for (uint64_t i = 0; i < StateArena::MaxChunks; ++i) {
                delete[] chunks[i].load(std::memory_order_relaxed);
            }
        }
        void set(uint64_t id) {
            auto* chunk = getChunk(id >> StateArena::ChunkShift, true);
            chunk[id & (StateArena::ChunkSize - 1)].store(1, std::memory_order_release);
        }
        bool isSet(uint64_t id) const {
            auto* chunk = const_cast<ReadyFlags*>(this)->getChunk(id >> StateArena::ChunkShift, false);
            return chunk != nullptr && chunk[id & (StateArena::ChunkSize - 1)].load(std::memory_order_acquire) != 0;
        }
        uint64_t memoryInBytes(uint64_t numStates) const {
            return ((numStates + StateArena::ChunkSize - 1) / StateArena::ChunkSize) * StateArena::ChunkSize;
        }

       private:
        std::atomic<uint8_t>* getChunk(uint64_t chunkIndex, bool create) {
            auto* chunk = chunks[chunkIndex].load(std::memory_order_acquire);
            if (chunk == nullptr && create) {
                auto* fresh = new std::atomic<uint8_t>[StateArena::ChunkSize];
                for (uint64_t i = 0; i < StateArena::ChunkSize; ++i) {
                    fresh[i].store(0, std::memory_order_relaxed);
                }
                if (chunks[chunkIndex].compare_exchange_strong(chunk, fresh, std::memory_order_acq_rel)) {
                    chunk = fresh;
                } else {
                    delete[] fresh;
                }
            }
            return chunk;
        }
        std::unique_ptr<std::atomic<std::atomic<uint8_t>*>[]> chunks;
    };

   private:
    class SpinLock {
       public:
        void lock() {
            while (flag.exchange(true, std::memory_order_acquire)) {
                while (flag.load(std::memory_order_relaxed)) {
#if defined(__x86_64__)
                    __builtin_ia32_pause();
#elif defined(__aarch64__)
                    asm volatile("yield");
#endif
                }
            }
        }
        void unlock() {
            flag.store(false, std::memory_order_release);
        }

       private:
        std::atomic<bool> flag{false};
    };

    struct alignas(64) Shard {
        SpinLock lock;
        std::vector<uint64_t> table;
        uint64_t mask{0};
        uint64_t count{0};
        Shard() = default;
        Shard(Shard&& other) noexcept : table(std::move(other.table)), mask(other.mask), count(other.count) {}
        Shard& operator=(Shard&& other) noexcept {
            table = std::move(other.table);
            mask = other.mask;
            count = other.count;
            return *this;
        }
    };

    void growShard(Shard& shard) {
        std::vector<uint64_t> newTable(shard.table.size() * 2, slot::Empty);
        uint64_t const newMask = newTable.size() - 1;
        for (uint64_t const s : shard.table) {
            if (s != slot::Empty) {
                uint64_t idx = hashState<Words>(arena.get(slot::id(s)), size) & newMask;
                while (newTable[idx] != slot::Empty) {
                    idx = (idx + 1) & newMask;
                }
                newTable[idx] = s;
            }
        }
        shard.table = std::move(newTable);
        shard.mask = newMask;
    }

    StateSize<Words> size;
    StateArena arena;
    bool exactTags;
    std::vector<Shard> shards;
    uint64_t shardBits;
    std::atomic<uint64_t> counter{0};
    uint64_t maxStates{MaxNumberOfStates};
    std::unique_ptr<ReadyFlags> ready;
};

/*!
 * Lock-free concurrent state storage: a single open addressing table whose slots are claimed with CAS. The table is grown in a
 * stop-the-world fashion: threads hold a shared "gate" while inserting and the thread that triggers the resize takes it exclusively.
 */
template<unsigned Words>
class LockFreeStateStorage {
   public:
    static constexpr bool IsConcurrent = true;
    LockFreeStateStorage(uint64_t words, uint64_t /*numThreads*/, bool exactTags = false) : size(words), arena(words), exactTags(exactTags) {
        capacity = uint64_t(1) << 16;
        table.reset(new std::atomic<uint64_t>[capacity]);
        for (uint64_t i = 0; i < capacity; ++i) {
            table[i].store(slot::Empty, std::memory_order_relaxed);
        }
        ready = std::make_unique<typename ShardedStateStorage<Words>::ReadyFlags>();
    }

    /// Must be called by a worker thread before it starts inserting and after it stopped inserting (resp.)
    void enter() {
        while (resizePending.load(std::memory_order_acquire)) {
            std::this_thread::yield();
        }
        gate.lock_shared();
    }
    void leave() {
        gate.unlock_shared();
    }

    inline std::pair<uint32_t, bool> findOrInsert(uint64_t const* state) {
        if (resizePending.load(std::memory_order_relaxed)) {
            // Somebody wants to resize. Let them do so.
            leave();
            enter();
        }
        uint64_t const h = hashState<Words>(state, size);
        uint32_t const tag = computeTag<Words>(state, h, exactTags, 32);
        uint64_t const m = capacity - 1;
        uint64_t idx = h & m;
        while (true) {
            uint64_t s = table[idx].load(std::memory_order_acquire);
            if (s == slot::Empty) {
                uint64_t const busy = slot::make(tag, slot::BusyId);
                if (table[idx].compare_exchange_strong(s, busy, std::memory_order_acq_rel)) {
                    uint64_t const id = counter.fetch_add(1, std::memory_order_relaxed);
                    // On failure, the slot stays busy. Threads waiting for it are released via the failed flag.
                    if (id >= maxStates) {
                        failed.store(true, std::memory_order_release);
                        throwTooManyStates(maxStates);
                    }
                    try {
                        copyState<Words>(arena.getOrCreate(id), state, size);
                    } catch (...) {
                        failed.store(true, std::memory_order_release);
                        throw;
                    }
                    ready->set(id);
                    table[idx].store(slot::make(tag, static_cast<uint32_t>(id)), std::memory_order_release);
                    uint64_t const c = filled.fetch_add(1, std::memory_order_relaxed) + 1;
                    if (c * 5 > capacity * 3) {  // load factor > 0.6
                        requestResize();
                    }
                    return {static_cast<uint32_t>(id), true};
                }
                // CAS failed: s now holds the current value; re-examine this slot.
                continue;
            }
            if (slot::tag(s) == tag) {
                while (slot::id(s) == slot::BusyId) {
                    // Another thread is inserting a state with the same tag here. Wait until it is done.
                    if (failed.load(std::memory_order_acquire)) {
                        throw ExplorationAborted();
                    }
                    s = table[idx].load(std::memory_order_acquire);
                }
                if (tagMatches<Words>(slot::tag(s), tag, exactTags, arena, slot::id(s), state, size)) {
                    return {slot::id(s), false};
                }
            }
            idx = (idx + 1) & m;
        }
    }

    inline uint64_t const* get(uint64_t id) const {
        return arena.get(id);
    }
    inline bool isReady(uint64_t id) const {
        return ready->isSet(id);
    }
    /// The number of states with an id. Ids beyond the limit are drawn only by failing insertions and are never used.
    uint64_t getNumberOfStates() const {
        return std::min(counter.load(std::memory_order_acquire), maxStates);
    }
    /// Lowers the maximal number of states (used for testing the error handling)
    void setMaximalNumberOfStates(uint64_t limit) {
        maxStates = std::min(limit, MaxNumberOfStates);
    }
    StateArena const& getArena() const {
        return arena;
    }
    uint64_t memoryInBytes() const {
        return capacity * sizeof(uint64_t) + arena.memoryInBytes(getNumberOfStates()) + ready->memoryInBytes(getNumberOfStates());
    }

    std::optional<uint32_t> find(uint64_t const* state) const {
        uint64_t const h = hashState<Words>(state, size);
        uint32_t const tag = computeTag<Words>(state, h, exactTags, 32);
        uint64_t idx = h & (capacity - 1);
        while (true) {
            uint64_t const s = table[idx].load(std::memory_order_acquire);
            if (s == slot::Empty) {
                return std::nullopt;
            }
            if (tagMatches<Words>(slot::tag(s), tag, exactTags, arena, slot::id(s), state, size)) {
                return slot::id(s);
            }
            idx = (idx + 1) & (capacity - 1);
        }
    }

   private:
    void requestResize() {
        bool expected = false;
        if (!resizePending.compare_exchange_strong(expected, true, std::memory_order_acq_rel)) {
            return;  // Somebody else is resizing
        }
        // We are the resizer. The capacity does not change until we are done.
        uint64_t const newCapacity = capacity * 2;
        std::unique_ptr<std::atomic<uint64_t>[]> newTable;
        try {
            newTable.reset(new std::atomic<uint64_t>[newCapacity]);
        } catch (...) {
            resizePending.store(false, std::memory_order_release);  // release the threads that wait for the resize
            throw;
        }
        gate.unlock_shared();
        gate.lock();
        for (uint64_t i = 0; i < newCapacity; ++i) {
            newTable[i].store(slot::Empty, std::memory_order_relaxed);
        }
        uint64_t const m = newCapacity - 1;
        for (uint64_t i = 0; i < capacity; ++i) {
            uint64_t const s = table[i].load(std::memory_order_relaxed);
            // Slots are only busy at this point if an insertion failed. There is no state in this case (and the exploration is about to be aborted).
            if (s != slot::Empty && slot::id(s) != slot::BusyId) {
                uint64_t idx = hashState<Words>(arena.get(slot::id(s)), size) & m;
                while (newTable[idx].load(std::memory_order_relaxed) != slot::Empty) {
                    idx = (idx + 1) & m;
                }
                newTable[idx].store(s, std::memory_order_relaxed);
            }
        }
        table = std::move(newTable);
        capacity = newCapacity;
        resizePending.store(false, std::memory_order_release);
        gate.unlock();
        gate.lock_shared();
    }

    StateSize<Words> size;
    StateArena arena;
    bool exactTags;
    std::unique_ptr<std::atomic<uint64_t>[]> table;
    uint64_t capacity;
    std::atomic<uint64_t> counter{0};
    uint64_t maxStates{MaxNumberOfStates};
    std::atomic<bool> failed{false};
    std::atomic<uint64_t> filled{0};
    std::atomic<bool> resizePending{false};
    std::shared_mutex gate;
    std::unique_ptr<typename ShardedStateStorage<Words>::ReadyFlags> ready;
};

}  // namespace storm::builder::sparsemodel
