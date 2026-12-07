// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
// schedule.cpp: Schedule global order of messages on a neuromorphic chip
//  The schedule then determines on-chip timing and predicts run-time.
//  The scheduler maintains a priority queue of messages and accounts for
//  message generation delays, receiving delays and network delays. Generation
//  and receive delays are calculated earlier in sim.cpp. To calculate
//  network delays accurately, keep track of predicted NoC state by counting
//  the numbers of messages that are travelling through routes / flows at
//  different times
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional> // For std::reference_wrapper
#include <limits>
#include <list>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <booksim_lib.hpp>

#include "arch.hpp"
#include "chip.hpp"
#include "message.hpp"
#include "print.hpp"
#include "schedule.hpp"
#include "timestep.hpp"

// Performance critical code, so don't add a ton of extra bounds checking. There
//  may be a better/safer way to do this, for now, disable this linter noise
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

namespace
{
sanafe::TimingModelFunc get_model_function(
        sanafe::TimingModel model, const sanafe::SyncProtocol sync_protocol)
{
    switch (model)
    {
    case sanafe::TimingModel::timing_model_simple:
        if (sync_protocol == sanafe::SyncProtocol::sync_neuroscale)
        {
            return &sanafe::schedule_messages_timestep_analytical_neuroscale;
        }
        else
        {
            // TODO: add function for clock-based sync (simply returns clock
            //  period as the timestep latency)?
            return &sanafe::schedule_messages_timestep_analytical_barrier;
        }
    case sanafe::TimingModel::timing_model_detailed:
        return &sanafe::schedule_messages_timestep_semianalytical;
    case sanafe::TimingModel::timing_model_cycle_accurate:
        return &sanafe::schedule_messages_timestep_cycle;
    default:
        throw std::invalid_argument("Unknown timing model");
    }
}

// Move one tile along a dimension-order route, in the direction of increment
size_t route_step(const size_t position, const int increment) noexcept
{
    return (increment > 0) ? (position + 1UL) : (position - 1UL);
}
}

void sanafe::TimingHistory::push(const double t)
{
    write_idx = (write_idx + 1UL) % history.size();
    history.at(write_idx) = t;
}

double sanafe::TimingHistory::at(const size_t read_idx)
{
    if (read_idx >= history.size())
    {
        throw std::out_of_range("Timing history access out of range.");
    }
    const size_t access =
            (history.size() + write_idx - read_idx) % history.size();
    return history.at(access);
}

sanafe::NetworkOnChipState::NetworkOnChipState(const Scheduler &scheduler)
        : noc_width_in_tiles(scheduler.noc_width_in_tiles)
        , noc_height_in_tiles(scheduler.noc_height_in_tiles)
        , core_count(scheduler.core_count)
        , max_cores_per_tile(scheduler.max_cores_per_tile)
{
    messages_received = std::vector<sanafe::MessageFifo>(core_count);
    core_finished_receiving = std::vector<double>(core_count);
}

double sanafe::schedule_messages_timestep_analytical_barrier(
        TimestepHandle &ts, Scheduler &scheduler)
{
    // Simple analytical model, that takes the maximum of either neuron or
    //  message processing for each core, and takes the maximum latency of
    //  any core in the design.
    //
    // This scheduler is extremely simple and therefore fast (also easily run
    //  in parallel), however, it won't capture any network interactions or
    //  resource contention.
    Timestep &ts_data = ts.get();
    const size_t cores = ts_data.messages.size();
    std::vector<double> neuron_processing_latencies(cores, 0.0);
    std::vector<double> message_processing_latencies =
            scheduler.core_sync_costs;
    for (size_t sending_core = 0; sending_core < ts_data.messages.size();
            ++sending_core)
    {
        std::list<Message> &q = ts_data.messages.at(sending_core);
        for (Message &m : q)
        {
            neuron_processing_latencies[sending_core] += m.generation_delay;
            message_processing_latencies[m.dest_core_id] += m.processing_delay;
            // Update message delays using very simple timing model
            m.blocking_delay = 0.0; // No blocking modeled
            m.network_delay = m.min_hop_delay;
        }
    }

    const double max_message_processing = message_processing_latencies.empty() ?
            0.0 :
            *std::max_element(message_processing_latencies.begin(),
                    message_processing_latencies.end());
    const double max_neuron_processing = neuron_processing_latencies.empty() ?
            0.0 :
            *std::max_element(neuron_processing_latencies.begin(),
                    neuron_processing_latencies.end());

    ts_data.sim_time = std::max(max_message_processing, max_neuron_processing);
    // Account for fixed costs per timestep e.g., house-keeping or global sync
    ts_data.sim_time +=
            scheduler.latency_timestep_fixed + scheduler.sync_barrier_delay;
    scheduler.timesteps_to_write.push(ts);

    return ts_data.sim_time;
}

double sanafe::schedule_neuroscale_update_core_timestamp(const size_t core,
        const double neuron_processing_latency, Scheduler &scheduler,
        const double message_processing_latency)
{
    // Neuron and input-message stages overlap. Shared-resource contention
    // is approximated by the larger workload.
    const double core_latency =
            std::max(neuron_processing_latency, message_processing_latency);

    // Latest fan-in completion at the preceding timestep.
    double max_fan_in = 0.0;
    for (const auto fan_in : scheduler.core_fan_in.at(core))
    {
        // cppcheck-suppress useStlAlgorithm
        max_fan_in = std::max(
                max_fan_in, scheduler.core_timing_histories[fan_in].at(0UL));
    }
    // Latest fan-out completion allowed by the advance window.
    double max_fan_out = 0.0;
    for (const auto fan_out : scheduler.core_fan_out.at(core))
    {
        // cppcheck-suppress useStlAlgorithm
        max_fan_out = std::max(max_fan_out,
                scheduler.core_timing_histories[fan_out].at(
                        scheduler.max_steps_async - 1UL));
    }
    const double prev_time = scheduler.core_timing_histories[core].at(0UL);
    // Only sync work that cannot overlap local processing delays a
    // dependency. Keep self progress independent of this additional delay.
    const double sync_cost = scheduler.core_sync_costs.at(core);
    const double sync_delay =
            std::clamp(message_processing_latency + sync_cost - core_latency,
                    0.0, sync_cost);
    const double timestamp = core_latency + scheduler.latency_timestep_fixed +
            scheduler.sync_barrier_delay +
            std::max({prev_time, max_fan_in + sync_delay,
                    max_fan_out + sync_delay});

    return timestamp;
}

double sanafe::schedule_messages_timestep_analytical_neuroscale(
        TimestepHandle &ts, Scheduler &scheduler)
{
    // Simple analytical model for the Neuroscale sync protocol. This is
    //  slightly different from the barrier sync methods, as cores can run-ahead
    //  from each other and diverge from their dependencies by up to a finite
    //  number of steps.
    //
    // T[c,t] = fixed + core_latency + max(
    //     T[c,t-1], max_fan_in + sync_delay, max_fan_out + sync_delay)
    // core_latency overlaps neuron and spike processing. sync_delay is only
    // the sync work that remains exposed after that overlap.
    Timestep &ts_data = ts.get();
    const size_t cores = scheduler.core_count;

    std::vector<double> neuron_processing_latencies(cores, 0.0);
    std::vector<double> message_processing_latencies(cores, 0.0);
    std::vector<double> updated_times(cores, 0.0);
    for (size_t sending_core = 0UL; sending_core < cores; ++sending_core)
    {
        std::list<Message> &q = ts_data.messages.at(sending_core);
        for (Message &m : q)
        {
            neuron_processing_latencies[sending_core] += m.generation_delay;
            message_processing_latencies[m.dest_core_id] += m.processing_delay;
            // Update message delays using very simple timing model
            m.blocking_delay = 0.0; // No blocking modeled
            m.network_delay = m.min_hop_delay;
            message_processing_latencies[m.dest_core_id] += m.network_delay;
        }
    }

    for (size_t core = 0UL; core < cores; ++core)
    {
        updated_times[core] = schedule_neuroscale_update_core_timestamp(core,
                neuron_processing_latencies[core], scheduler,
                message_processing_latencies[core]);
    }

    // Update timing for all cores
    for (size_t idx = 0UL; idx < cores; ++idx)
    {
        scheduler.core_timing_histories[idx].push(updated_times[idx]);
        // Record the timing in the last (placeholder) message struct
        std::list<Message> &q = ts_data.messages.at(idx);
        const double ts_timing = updated_times[idx];
        for (Message &m : q)
        {
            // Account for any fixed processing delay, i.e., the time each core
            //  requires to step if doing nothing
            m.sent_timestamp = ts_timing;
        }
    }

    // Since the simulator assumes we sum timesteps at the end, for this
    //  asynchronous protocol to work, we must always return 0.0 for the
    //  timestep duration until we force a sync up (e.g. at the end of
    //  a simulated run). When the kernel sums over all timesteps, it will get
    //  the correct final time
    ts_data.sim_time = 0.0;
    if (ts_data.force_sync_barrier)
    {
        for (size_t idx = 0UL; idx < cores; ++idx)
        {
            const double core_time =
                    scheduler.core_timing_histories[idx].at(0UL);
            ts_data.sim_time = std::max(ts_data.sim_time, core_time);
        }
    }
    scheduler.timesteps_to_write.push(ts);

    return ts_data.sim_time;
}

double sanafe::schedule_messages_timestep_cycle(
        TimestepHandle &ts, Scheduler &scheduler)
{
    // Cycle-accurate (NoC)-based timing model for highly accurate network
    //  simulation, using external simulator Booksim 2. This is the most
    //  accurate model, but is probably too slow for meaningful design-space
    //  exploration (about 1000x/100x slower than the simple/detailed models).
    //  The timings within each core's pipeline is predictible, but network
    //  effects are more complex. Booksim 2 has been developed in Stanford and
    //  accurately models the transactions happening within an NoC [Jiang 2013]
    //
    // The version of Booksim 2 used here has had substantial modifications,
    //  including a new static library interface (instead of being standalone)
    Timestep &ts_data = ts.get();
    for (auto &core_messages : ts_data.messages)
    {
        for (auto &message : core_messages)
        {
            if (message.mid == placeholder_mid)
            {
                std::pair<std::string, int> src_neuron =
                        std::make_pair(message.src_neuron_group_id,
                                static_cast<int>(message.src_neuron_offset));
                std::pair<int, int> src_hw =
                        std::make_pair(static_cast<int>(message.src_tile_id),
                                static_cast<int>(message.src_core_offset));

                booksim_create_processing_event(
                        static_cast<int>(message.timestep),
                        std::move(src_neuron), std::move(src_hw),
                        message.generation_delay);
            }
            else
            {
                std::pair<std::string, int> src_neuron =
                        std::make_pair(message.src_neuron_group_id,
                                static_cast<int>(message.src_neuron_offset));
                std::pair<int, int> src_hw =
                        std::make_pair(static_cast<int>(message.src_tile_id),
                                static_cast<int>(message.src_core_offset));
                std::pair<int, int> dest_hw =
                        std::make_pair(static_cast<int>(message.dest_tile_id),
                                static_cast<int>(message.dest_core_offset));

                booksim_create_spike_event(static_cast<int>(message.timestep),
                        std::move(src_neuron), std::move(src_hw),
                        std::move(dest_hw), message.generation_delay,
                        message.processing_delay);
            }
        }
    }

    // Messages have been sent to the library, so now just execute the
    //  simulation and return simulated time
    TRACE1(SCHEDULER, "Running Booksim2 simulation\n");
    const double booksim_time = booksim_run(scheduler.booksim_config);

    ts_data.sim_time = booksim_time;
    // Account for fixed costs per timestep e.g., house-keeping or global sync
    ts_data.sim_time +=
            scheduler.latency_timestep_fixed + scheduler.sync_barrier_delay;
    scheduler.timesteps_to_write.push(ts);

    return ts_data.sim_time;
}

void sanafe::schedule_create_threads(
        Scheduler &scheduler, const int scheduler_thread_count)
{
    if (scheduler.timing_model == TimingModel::timing_model_cycle_accurate &&
            std::any_of(scheduler.core_sync_costs.begin(),
                    scheduler.core_sync_costs.end(),
                    [](double delay) { return delay > 0.0; }))
    {
        throw std::invalid_argument(
                "Sync processing latency requires simple or detailed timing");
    }
    if ((scheduler.sync_protocol == SyncProtocol::sync_neuroscale) &&
            (scheduler_thread_count > 1))
    {
        // Do not support multithreaded Neuroscale simulations. Its asynchronous
        //  timing model does not synchronize cores between steps, therefore we
        //  cannot simulate each time-step in isolation
        const std::string error(
                "SANA-FE does not support multi-threaded NeuroScale "
                "timing simulations.");
        INFO("Error: %s\n", error.c_str());
        throw std::runtime_error(error);
    }

    TRACE1(CHIP, "Creating %d scheduler threads\n", scheduler_thread_count);
    for (int thread_id = 0; thread_id < scheduler_thread_count; thread_id++)
    {
        TRACE1(CHIP, "Created scheduler thread:%d\n", thread_id);
        scheduler.scheduler_threads.emplace_back(
                &schedule_messages_thread, std::ref(scheduler), thread_id);
    }
}

// **** Detailed scheduler implementation ****
void sanafe::schedule_messages(TimestepHandle &ts, Scheduler &scheduler,
        std::shared_ptr<BookSimConfig> config)
{
    scheduler.booksim_config = config;
    if (scheduler.scheduler_threads.empty()) // i.e. no scheduling threads
    {
        // Execute the timing algorithm on the main program thread
        const sanafe::TimingModelFunc timing_model = get_model_function(
                scheduler.timing_model, scheduler.sync_protocol);
        timing_model(ts, scheduler);
    }
    else // if one or more scheduling threads active
    {
        // Make sure the timestep queue stays within sensible size bounds
        while (scheduler.timesteps_to_schedule.size() > max_buffered_timesteps)
        {
            TRACE1(SCHEDULER, "Warning: Timestep queue full (%zu>%zu)\n",
                    scheduler.timesteps_to_schedule.size(),
                    max_buffered_timesteps);
        }
        TRACE1(SCHEDULER, "Pushing timestep:%ld to be scheduled\n",
                ts->timestep);
        scheduler.timesteps_to_schedule.push(ts);
        return;
    }
}

double sanafe::schedule_messages_timestep_semianalytical(
        TimestepHandle &ts, Scheduler &scheduler)
{
    // Schedule the global order of messages using a semi-analytical timing
    //  model. This sits in between the complexity of the simple and
    //  cycle-accurate model, capturing some but not all network effects. This
    //  takes a vector containing a list of messages per core, and scheduler
    //  parameters (mostly NoC configuration parameters). Returns the timestamp
    //  of the last scheduled event, i.e., the total time-step delay
    MessagePriorityQueue priority;
    NetworkOnChipState noc(scheduler);
    noc.core_finished_receiving = scheduler.core_sync_costs;
    double last_timestamp =
            *std::max_element(noc.core_finished_receiving.begin(),
                    noc.core_finished_receiving.end());
    Timestep &ts_data = ts.get();

    auto messages_sent_per_core = schedule_init_message_queues(ts_data, noc);
    std::vector<MessageFifo> scheduled_messages_per_core(noc.core_count);

    priority = schedule_init_timing_priority(messages_sent_per_core);

    // Each core has a queue of received messages. A structure tracks how
    //  many in-flight messages are in the NoC and occupy each tile. We
    //  track the number of messages passing through each tile at
    //  the point of sending, and the average processing delay of
    //  all of those messages. When a message is added or removed from the
    //  NoC we update the average counts.
    TRACE1(SCHEDULER, "Scheduling global order of messages.\n");
    while (!priority.empty())
    {
        // Get the core's queue with the earliest simulation time
        Message m = priority.top();
        priority.pop();
        last_timestamp = std::max(last_timestamp, m.sent_timestamp);

        // Update the Network-on-Chip state
        noc_update_all_tracked_messages(m.sent_timestamp, noc);

        if (!m.placeholder)
        {
            schedule_handle_message(m, scheduler, noc);
            last_timestamp = std::max(last_timestamp, m.processed_timestamp);
        }
        // Else messages without a destination (neuron) are placeholders.
        //  Dummy messages account for processing time that does not
        //  result in any spike messages.

        // Get the next message for this core
        const size_t src_core = m.src_core_id;
        if (!messages_sent_per_core[src_core].empty())
        {
            const double next_sent_timestamp = schedule_push_next_message(
                    messages_sent_per_core, priority, m);
            last_timestamp = std::max(last_timestamp, next_sent_timestamp);
        }
        else
        {
            TRACE1(SCHEDULER, "\tCore finished simulating\n");
        }

        // Push the updated message with its delays and timestamps set
        scheduled_messages_per_core[src_core].emplace_back(m);

#ifdef DEBUG
        // Print contents of priority queue. Because of how the queue works,
        //  to view all elements we need to copy and pop off elements
        auto view = priority;
        INFO("***\n");
        while (const Message &curr = view.pop())
        {
            INFO("m:%e\n", curr.sent_timestamp);
        }
        INFO("***\n");
        INFO("Priority size:%zu\n", priority.size());
#endif
    }
    TRACE1(SCHEDULER, "Scheduler finished.\n");

    // Account for fixed costs per timestep e.g., house-keeping or global sync
    ts_data.sim_time = last_timestamp + scheduler.latency_timestep_fixed +
            scheduler.sync_barrier_delay;

    // Update all messages with delays and timestamps set
    ts_data.messages = std::move(scheduled_messages_per_core);
    scheduler.timesteps_to_write.push(ts);

    return ts_data.sim_time;
}

std::vector<sanafe::MessageFifo> sanafe::schedule_init_message_queues(
        const Timestep &ts, NetworkOnChipState &noc)
{
    const size_t total_links = noc.noc_height_in_tiles *
            noc.noc_width_in_tiles *
            (sanafe::ndirections + noc.max_cores_per_tile);
    noc.message_density = std::vector<double>(total_links, 0.0);

    // Return a local copy of the per-core messages
    return ts.messages;
}

void sanafe::schedule_handle_message(
        Message &m, const Scheduler &scheduler, NetworkOnChipState &noc)
{
    TRACE1(SCHEDULER, "Processing message for nid:%s.%zu\n",
            m.src_neuron_group_id.c_str(), m.src_neuron_offset);
    TRACE1(SCHEDULER, "Send delay:%e\n", m.generation_delay);
    TRACE1(SCHEDULER, "Receive delay:%e\n", m.processing_delay);
    const size_t dest_core = m.dest_core_id;
    // Figure out if we are able to send a message into the
    //  network i.e., is the route to the dest core
    //  saturated and likely to block? Sum along the route
    //  and see the density of messages along all links.
    m.messages_along_route = noc.calculate_route_congestion(m);
    const auto path_capacity =
            static_cast<double>((m.hops + 1UL) * scheduler.buffer_size);

    if (m.messages_along_route > path_capacity)
    {
        // Use heuristic for estimating delay based on route congestion,
        //  path capacity in messages and the mean delay per message
        m.blocking_delay = (m.messages_along_route - path_capacity) *
                noc.mean_in_flight_receive_delay;
        m.sent_timestamp += m.blocking_delay;
    }
    else
    {
        m.blocking_delay = 0.0; // Path isn't at capacity; no blocking
    }

    const double congestion_delay = m.messages_along_route *
            noc.mean_in_flight_receive_delay /
            (static_cast<double>(m.hops) + 1.0);
    TRACE1(SCHEDULER, "Path capacity:%lf messages:%lf congestion delay:%e\n",
            path_capacity, m.messages_along_route, congestion_delay);

    // Update the messages timestamps, both when the message is received and
    //  when the receiving core has finished processing it
    m.network_delay = std::max(m.min_hop_delay, congestion_delay);
    const double earliest_received_time = m.sent_timestamp + m.network_delay;
    m.received_timestamp = std::max(
            noc.core_finished_receiving[dest_core], earliest_received_time);

    noc.core_finished_receiving[dest_core] = std::max(
            (noc.core_finished_receiving[dest_core] + m.processing_delay),
            (earliest_received_time + m.processing_delay));
    m.processed_timestamp = noc.core_finished_receiving[dest_core];

    // Now, push the message into the right receiving queue. Calculate the
    //  network delay and when the message is received
    m.in_noc = true;
    auto &received_q = noc.messages_received[dest_core];
    // received_timestamp is monotonic, i.e., always increasing.
    assert(received_q.empty() ||
            (m.received_timestamp >= received_q.back().received_timestamp));
    if (received_q.empty())
    {
        noc.next_retire_time =
                std::min(noc.next_retire_time, m.received_timestamp);
    }
    received_q.push_back(m);
    noc_update_message_tracking(m, noc, true);
}

double sanafe::schedule_push_next_message(
        std::vector<MessageFifo> &messages_sent_per_core,
        MessagePriorityQueue &priority, const Message &current_message)
{
    auto &q = messages_sent_per_core[current_message.src_core_id];
    Message &next_message = q.front();

    // If applicable, schedule this next message immediately
    //  after the current message finishes sending
    next_message.sent_timestamp =
            current_message.sent_timestamp + next_message.generation_delay;
    priority.push(next_message);

    // Record the latest timestamp before deleting the copy of the message
    const double last_timestamp = next_message.sent_timestamp;
    q.pop_front();

    return last_timestamp;
}

void sanafe::noc_update_all_tracked_messages(
        const double t, NetworkOnChipState &noc)
{
    // Update the tracked state of the NoC at a given time, t, by removing every
    //  message that has been processed and retired by then. Each core's queue
    //  is sorted by received_timestamp, so the front of the queue is the next
    //  message to retire
    if (t < noc.next_retire_time)
    {
        return; // Nothing in flight has been received yet
    }
    double next_retire_time = std::numeric_limits<double>::infinity();
    for (auto &q : noc.messages_received)
    {
        while (!q.empty() && (t >= q.front().received_timestamp))
        {
            Message &m = q.front();
            m.in_noc = false;
            noc_update_message_tracking(m, noc, false);
            TRACE1(SCHEDULER, "Removing message mid:%ld\n", m.mid);
            q.pop_front();
        }
        if (!q.empty())
        {
            next_retire_time =
                    std::min(next_retire_time, q.front().received_timestamp);
        }
    }
    noc.next_retire_time = next_retire_time;
}

void sanafe::noc_update_message_tracking(
        const Message &m, NetworkOnChipState &noc, const bool entering_noc)
{
    // Update the tracked state of the NoC, accounting for a single message
    //  either entering or leaving the NoC (message_in)
    noc.update_message_density(m, entering_noc);
    noc.update_rolling_averages(m, entering_noc);
#if (DEBUG_LEVEL_SCHEDULER > 0)
    INFO("Message density:");
    for (auto &val : noc.message_density)
    {
        printf("%.2lf,", val);
    }
    printf("\n");
#endif
    TRACE1(SCHEDULER, "Mean receive delay:%e\n",
            noc.mean_in_flight_receive_delay);
    TRACE1(SCHEDULER, "Messages:%ld\n", noc.messages_in_noc);
}

sanafe::MessagePriorityQueue sanafe::schedule_init_timing_priority(
        std::vector<MessageFifo> &message_queues_per_core)
{
    MessagePriorityQueue priority;

    TRACE1(SCHEDULER, "Initializing priority queue.\n");
    for (auto &message_queue : message_queues_per_core)
    {
        // Initialize each per-core queue with the first message for that core
        //  We use priority queues so that we can sort by simulation time and
        //  always pop the next timing event
        if (!message_queue.empty()) // messages
        {
            Message message = message_queue.front();
            message_queue.pop_front();
            message.sent_timestamp = message.generation_delay;
            priority.push(message);
        }
        else
        {
            TRACE1(SCHEDULER, "No messages for core\n");
        }
    }

    return priority;
}

void sanafe::NetworkOnChipState::update_rolling_averages(
        const Message &message, const bool entering_noc)
{
    if (entering_noc)
    {
        // Message entering NoC
        mean_in_flight_receive_delay +=
                (message.processing_delay - mean_in_flight_receive_delay) /
                (static_cast<double>(messages_in_noc) + 1.0);
        messages_in_noc++;
    }
    else
    {
        // Message leaving the NoC
        if (messages_in_noc > 1)
        {
            mean_in_flight_receive_delay +=
                    (mean_in_flight_receive_delay - message.processing_delay) /
                    (static_cast<double>(messages_in_noc) - 1.0);
        }
        else
        {
            mean_in_flight_receive_delay = 0.0;
        }

        messages_in_noc--;
    }
}

void sanafe::NetworkOnChipState::update_message_density(
        const Message &message, const bool entering_noc)
{
    // Start with some sanity checks
    if ((message.src_x >= noc_width_in_tiles) ||
            (message.dest_x >= noc_width_in_tiles))
    {
        INFO("Error: Message x >= noc width. Fix the NoC dimensions in the arch "
             "description.\n");
        throw std::runtime_error("Message x >= NoC width");
    }
    if ((message.src_y >= noc_height_in_tiles) ||
            (message.dest_y >= noc_height_in_tiles))
    {
        INFO("Error: Message y >= noc height. Fix the NoC dimensions in the arch "
             "description.\n");
        throw std::runtime_error("Message y >= NoC height");
    }

    // Adjust by dividing by the total number of links along the path, also
    //  including the output link at the sending core and input link at the
    //  receiving core, i.e. the hops plus 2. The total sum of the added
    //  densities along both the path and receiving core buffer should equal one
    //  for one new message.
    constexpr double input_plus_output_link = 2.0;
    double adjust = (1.0 /
            (input_plus_output_link + static_cast<double>(message.hops)));

    if (!entering_noc)
    {
        // Remove message from NoC
        adjust *= -1.0;
    }

    auto [x_increment, y_increment] = get_route_xy_increments(message);
    size_t prev_direction = sanafe::ndirections + (message.src_core_offset);
    for (size_t x = message.src_x; x != message.dest_x;
            x = route_step(x, x_increment))
    {
        const size_t direction = (x_increment > 0) ? sanafe::east :
                                                     sanafe::west;
        if (x == message.src_x)
        {
            const size_t link = sanafe::ndirections + (message.src_core_offset);
            message_density[idx(x, message.src_y, link)] += adjust;
        }
        else
        {
            message_density[idx(x, message.src_y, direction)] += adjust;
        }
        prev_direction = direction;
    }
    for (size_t y = message.src_y; y != message.dest_y;
            y = route_step(y, y_increment))
    {
        const size_t direction = (y_increment > 0) ? sanafe::north :
                                                     sanafe::south;
        if ((message.src_x == message.dest_x) && (y == message.src_y))
        {
            const size_t link = sanafe::ndirections + message.src_core_offset;
            message_density[idx(message.dest_x, y, link)] += adjust;
        }
        else
        {
            message_density[idx(message.dest_x, y, prev_direction)] += adjust;
        }

        prev_direction = direction;
    }

    if ((message.src_x == message.dest_x) && (message.src_y == message.dest_y))
    {
        const size_t link = sanafe::ndirections + (message.src_core_offset);
        message_density[idx(message.dest_x, message.dest_y, link)] += adjust;
    }
    else
    {
        message_density[idx(message.dest_x, message.dest_y, prev_direction)] +=
                adjust;
    }
}

double sanafe::NetworkOnChipState::calculate_route_congestion(
        const Message &m) const
{
    // Calculate the total flow density as a metric for route congestion along a
    //  spike message's route. This is given by the sum of the densities, for
    //  all links the message will travel i.e., the message path. Note that we
    //  calculate the path assuming a dimension-order routing scheme.
    auto [x_increment, y_increment] = get_route_xy_increments(m);
    double flow_density = 0.0;

    size_t prev_direction = sanafe::ndirections + (m.src_core_offset);
    for (size_t x = m.src_x; x != m.dest_x; x = route_step(x, x_increment))
    {
        const size_t direction = (x_increment > 0) ? sanafe::east :
                                                     sanafe::west;
        if (x == m.src_x)
        {
            const size_t link = sanafe::ndirections + m.src_core_offset;
            flow_density += message_density[idx(x, m.src_y, link)];
        }
        else
        {
            flow_density += message_density[idx(x, m.src_y, direction)];
        }
        prev_direction = direction;
    }

    for (size_t y = m.src_y; y != m.dest_y; y = route_step(y, y_increment))
    {
        const size_t direction = (y_increment > 0) ? sanafe::north :
                                                     sanafe::south;
        if (m.src_x == m.dest_x && y == m.src_y)
        {
            const size_t link = sanafe::ndirections + m.src_core_offset;
            flow_density += message_density[idx(m.dest_x, y, link)];
        }
        else
        {
            flow_density += message_density[idx(m.dest_x, y, prev_direction)];
        }
        prev_direction = direction;
    }
    // Handle the last (destination) tile
    if ((m.src_x == m.dest_x) && (m.src_y == m.dest_y))
    {
        const size_t link = sanafe::ndirections + m.src_core_offset;
        flow_density += message_density[idx(m.dest_x, m.dest_y, link)];
    }
    else
    {
        flow_density +=
                message_density[idx(m.dest_x, m.dest_y, prev_direction)];
    }

#ifndef NDEBUG
    constexpr double epsilon = 0.1; // In case density is very slightly below 0
#endif
    assert(flow_density >= (-epsilon));
    return flow_density;
}

std::pair<int, int> sanafe::NetworkOnChipState::get_route_xy_increments(
        const Message &m) noexcept
{
    const int x_increment = (m.src_x < m.dest_x) ? 1 : -1;
    const int y_increment = (m.src_y < m.dest_y) ? 1 : -1;

    return std::make_pair(x_increment, y_increment);
}

void sanafe::schedule_messages_thread(
        Scheduler &scheduler, [[maybe_unused]] const int thread_id)
{
    while (!scheduler.should_stop)
    {
        TimestepHandle ts;
        const bool got_ts = scheduler.timesteps_to_schedule.pop(ts);
        if (got_ts)
        {
            TRACE1(SCHEDULER, "tid:%d Scheduling ts:%ld sz:%zu\n", thread_id,
                    ts->timestep, scheduler.timesteps_to_schedule.size());
            const TimingModelFunc timing_model = get_model_function(
                    scheduler.timing_model, scheduler.sync_protocol);
            timing_model(ts, scheduler);
        }
    }

    TRACE1(SCHEDULER, "Scheduler thread tid:%d terminating gracefully\n",
            thread_id);
}

void sanafe::schedule_stop_all_threads(Scheduler &scheduler)
{
    TRACE1(SCHEDULER, "Stopping all scheduling threads.\n");
    scheduler.timesteps_to_schedule.wait_until_empty();
    TRACE1(SCHEDULER, "All messages scheduled so terminate threads.\n");
    scheduler.should_stop = true;
    scheduler.timesteps_to_schedule.set_terminate();
    scheduler.timesteps_to_write.set_terminate();

    // This function is blocking i.e., waits for all workers to finish
    for (auto &thread : scheduler.scheduler_threads)
    {
        if (thread.joinable())
        {
            thread.join();
        }
    }

    TRACE1(SCHEDULER, "All threads stopped successfully.\n");
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
