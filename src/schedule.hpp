// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
// schedule.hpp: Schedule global order of messages on a neuromorphic chip
#ifndef SCHEDULE_HEADER_INCLUDED_
#define SCHEDULE_HEADER_INCLUDED_

#include <array>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <functional> // For std::reference_wrapper
#include <limits>
#include <list>
#include <mutex>
#include <queue>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <booksim_config.hpp>

#include "chip.hpp"
#include "fwd.hpp"
#include "timestep.hpp"

namespace sanafe
{

enum Direction : uint8_t
{
    // Router link direction
    north = 0U,
    east = 1U,
    south = 2U,
    west = 3U,
    ndirections = 4U,
};

using MessageFifo = std::list<Message>;
using MessagePriorityQueue = std::priority_queue<Message, std::vector<Message>, CompareMessagesBySentTime>;
using TimingModelFunc = std::function<double(TimestepHandle &, Scheduler &)>;
constexpr size_t max_buffered_timesteps{256UL};

template <typename T, typename Container = std::vector<T>,
        typename Compare = std::less<T>>
class ThreadSafePriorityQueue
{
public:
    ThreadSafePriorityQueue()
            : pq_()
    {
    }

    // Wait until the queue is empty or terminated
    void wait_until_empty()
    {
        std::unique_lock<std::mutex> lock(mutex_);
        empty_cv_.wait(lock, [this] { return pq_.empty() || terminated_; });
    }

    template <typename... Args> void push(Args &&...args)
    {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            pq_.push(std::forward<Args>(args)...);
        }
        cv_.notify_one();
    }

    bool pop(T &value)
    {
        std::unique_lock<std::mutex> lock(mutex_);
        cv_.wait(lock, [this] { return !pq_.empty() || terminated_; });
        if (pq_.empty())
        {
            return false;
        }

        value = pq_.top();
        pq_.pop();
        // If queue is now empty, notify any threads waiting for empty state
        if (pq_.empty())
        {
            empty_cv_.notify_all();
        }

        return true;
    }

    bool try_pop(T &value)
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (pq_.empty())
        {
            return false;
        }
        value = pq_.top();
        pq_.pop();
        if (pq_.empty())
        {
            empty_cv_.notify_all();
        }

        return true;
    }

    bool empty() const
    {
        std::lock_guard<std::mutex> lock(mutex_);
        return pq_.empty();
    }

    size_t size() const
    {
        std::lock_guard<std::mutex> lock(mutex_);
        return pq_.size();
    }

    void set_terminate()
    {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            terminated_ = true;
        }
        cv_.notify_all();
        empty_cv_.notify_all();
    }

private:
    std::priority_queue<T, Container, Compare> pq_;
    mutable std::mutex mutex_;
    std::condition_variable cv_;
    std::condition_variable empty_cv_;
    bool terminated_ = false;
};

// For comparing timesteps when maintaining priority queue of timesteps
struct CompareTimesteps
{
    bool operator()(const TimestepHandle &lhs, const TimestepHandle &rhs) const
    {
        return lhs->timestep > rhs->timestep;
    }
};

// Circular buffer for per-core time-step latencies
class TimingHistory
{
public:
    explicit TimingHistory(size_t history_size)
            : history(history_size, 0.0)
            , write_idx(history_size - 1UL)
    {
        if (history_size == 0)
        {
            throw std::invalid_argument("History size must be greater than 0");
        }
    }
    void push(double t);
    double at(size_t idx);
private:
    std::vector<double> history;
    size_t write_idx;
};

struct Scheduler
{
    std::vector<std::unordered_set<size_t>> core_fan_in;
    std::vector<std::unordered_set<size_t>> core_fan_out;
    std::vector<TimingHistory> core_timing_histories;
    std::vector<double> core_sync_costs; // Per-core sync work before overlap (s)
    // Declare queues before worker threads so threads are stopped/destroyed
    //  while the queues and their condition variables are still alive
    std::atomic<bool> should_stop{false};
    ThreadSafePriorityQueue<TimestepHandle, std::vector<TimestepHandle>,
            CompareTimesteps>
            timesteps_to_schedule;
    ThreadSafePriorityQueue<TimestepHandle, std::vector<TimestepHandle>,
            CompareTimesteps>
            timesteps_to_write;
    std::shared_ptr<BookSimConfig> booksim_config;
    std::vector<std::thread> scheduler_threads;

    TimingModel timing_model{timing_model_detailed};
    SyncProtocol sync_protocol{SyncProtocol::sync_barrier};
    size_t noc_width_in_tiles{0UL};
    size_t noc_height_in_tiles{0UL};
    size_t buffer_size{1UL};
    size_t core_count{0UL};
    size_t max_cores_per_tile{0UL};
    size_t max_steps_async{0UL}; // TODO: could be made per-core
    double latency_timestep_fixed{0.0};
    double sync_barrier_delay{0.0}; // Chip-wide size-dependent synchronization cost
    double timestep_sync_delay{0.0};

    Scheduler() = default;
    ~Scheduler()
    {
        should_stop = true;
        timesteps_to_schedule.set_terminate();
        timesteps_to_write.set_terminate();
        for (auto &thread : scheduler_threads)
        {
            if (thread.joinable())
            {
                thread.join();
            }
        }
    }
    Scheduler(const Scheduler &) = delete;
    Scheduler &operator=(const Scheduler &) = delete;
    Scheduler(Scheduler &&) = delete;
    Scheduler &operator=(Scheduler &&) = delete;
};

// NetworkOnChipState is used by the scheduler to track the high-level state of
//  the NoC at a given time
class NetworkOnChipState
{
public:
    // Messages in-flight to each core, stored in send order
    std::vector<MessageFifo> messages_received;
    double next_retire_time{std::numeric_limits<double>::infinity()};
    size_t noc_width_in_tiles;
    size_t noc_height_in_tiles;
    size_t core_count;
    size_t max_cores_per_tile;
    // Message density is the distribution of messages buffered in different
    //  links across the NoC. This vector is flattened row-major order
    //  where indexes are (x, y, links) and the links idx change fastest
    std::vector<double> message_density;
    // The time that cores finish receiving their last message, i.e. the
    //  time at which they become free again to process more messages
    std::vector<double> core_finished_receiving;
    double mean_in_flight_receive_delay{0.0};
    long int messages_in_noc{0L};

    explicit NetworkOnChipState(const Scheduler &scheduler);
    [[nodiscard]] size_t idx(const size_t x, const size_t y, const size_t link) const
    {
        const size_t links_per_router = max_cores_per_tile + ndirections;
        return (x * noc_height_in_tiles * links_per_router) + (y * links_per_router) +
                link;
    }

    void update_message_density(const Message &message, bool entering_noc);
    void update_rolling_averages(const Message& message, bool entering_noc);
    [[nodiscard]] double calculate_route_congestion(
            const Message &message) const;

private:
    static std::pair<int, int> get_route_xy_increments(const Message &m) noexcept;
};

MessagePriorityQueue schedule_init_timing_priority(std::vector<MessageFifo> &message_queues_per_core);
void schedule_messages(TimestepHandle &ts, Scheduler &scheduler, std::shared_ptr<BookSimConfig> config);
double schedule_messages_timestep_analytical_barrier(TimestepHandle &ts, Scheduler &scheduler);
double schedule_messages_timestep_analytical_neuroscale(TimestepHandle &ts, Scheduler &scheduler);
double schedule_messages_timestep_semianalytical(TimestepHandle &ts, Scheduler &scheduler);
double schedule_messages_timestep_cycle(TimestepHandle &ts, Scheduler &scheduler);

void schedule_create_threads(Scheduler &scheduler, int scheduler_thread_count);
void schedule_messages_thread(Scheduler &scheduler, int thread_id);
void schedule_stop_all_threads(Scheduler &scheduler);

std::vector<MessageFifo> schedule_init_message_queues(const Timestep &ts, NetworkOnChipState &noc);

void schedule_messages_thread(Scheduler &scheduler, const int thread_id);
void schedule_handle_message(Message &m, const Scheduler &scheduler, NetworkOnChipState &noc);
double schedule_push_next_message(std::vector<MessageFifo> &messages_sent_per_core, MessagePriorityQueue &priority, const Message &current_message);
void noc_update_message_tracking(const Message &m, NetworkOnChipState &noc, bool entering_noc);
void noc_update_all_tracked_messages(double t, NetworkOnChipState &noc);
double schedule_neuroscale_update_core_timestamp(const size_t core, const double neuron_processing_latency, Scheduler &scheduler, const double message_processing_latency);

// TODO: in the future, allow these strings to be setup dynamically. That way
//  the user can specify the NoC parameters within the architecture
//  description file.
constexpr std::array<std::string_view, 26> booksim_config_str = {{
        "topology = cmesh",
        "subnets = 2",
        "k = 8",
        "n = 2",
        "x = 8",
        "y = 4",
        "c = 4",
        "xr = 2",
        "yr = 2",
        "routing_function = dor_no_express",
        "use_noc_latency = 0",
        "num_vcs = 1",
        "vc_buf_size = 8",
        "vc_allocator = islip",
        "sw_allocator = islip",
        "alloc_iters = 1",
        "credit_delay = 0",
        "routing_delay = 0",
        "vc_alloc_delay = 1",
        "sw_alloc_delay = 1",
        "input_speedup = 1",
        "output_speedup = 1",
        "internal_speedup = 1.0",
        "packet_size = 1",
        "injection_rate = 0.0",
        "clock_period = 1e-9"
}};

}

#endif