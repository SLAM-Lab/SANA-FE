// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
//  chip.cpp

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <functional>
#include <iostream>
#include <iterator>
#include <list>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <booksim_lib.hpp> // For cycle-accurate NoC simulation
#ifdef HAVE_OPENMP
#include <omp.h>
#endif

#include "arch.hpp"
#include "chip.hpp"
#include "core.hpp"
#include "mapped.hpp"
#include "message.hpp"
#include "network.hpp"
#include "pipeline.hpp"
#include "print.hpp"
#include "schedule.hpp"
#include "tile.hpp"
#include "timestep.hpp"
#include "utils.hpp" // For abs_diff

namespace // anonymous
{
// This function template generates an OpenMP parallel for loop over cores with
//  correct exception handling
template <typename Func>
void parallel_for_each_core(
        std::vector<std::reference_wrapper<sanafe::Core>> &core_list,
        const Func &func)
{
    std::exception_ptr error{nullptr};
#ifdef HAVE_OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    // NOLINTNEXTLINE(modernize-loop-convert)
    for (size_t idx = 0UL; idx < core_list.size(); idx++)
    {
        try
        {
            func(core_list.at(idx).get());
        }
        catch (...)
        {
            // Exceptions thrown within an OpenMP parallel region cannot leave
            //  the region unhandled (doing so calls std::terminate), so keep
            //  the first exception and rethrow it after
#ifdef HAVE_OPENMP
#pragma omp critical(sanafe_parallel_error)
#endif
            {
                if (!error)
                {
                    error = std::current_exception();
                }
            }
        }
    }
    if (error)
    {
        std::rethrow_exception(error);
    }
}
} // namespace

sanafe::RunData::RunData(const long int start)
        : timestep_start(start)
{
}

std::atomic<int> sanafe::SpikingChip::chip_count = 0;

sanafe::SpikingChip::SpikingChip(const Architecture &arch)
        : latency_timestep_fixed(arch.latency_timestep_fixed)
        , energy_timestep_fixed(arch.energy_timestep_fixed)
        , energy_sync(arch.energy_sync)
        , latency_sync(arch.latency_sync)
        , sync_protocol(arch.sync_protocol)
        , core_count(arch.core_count)
        , max_cores_per_tile(arch.max_cores_per_tile)
        , noc_width_in_tiles(arch.noc_width_in_tiles)
        , noc_height_in_tiles(arch.noc_height_in_tiles)
        , noc_buffer_size(arch.noc_buffer_size)
        , max_steps_async(arch.max_steps_async)
{
    validate_sync_costs();
    INFO("Initializing simulation.\n");
    for (const TileConfiguration &tile_config : arch.tiles)
    {
        tiles.emplace_back(tile_config);
        Tile &hardware_tile = tiles.back();
        for (const CoreConfiguration &core_config : tile_config.cores)
        {
            hardware_tile.cores.emplace_back(core_config);
            Core &hardware_core = hardware_tile.cores.back();

            for (const AxonInConfiguration &axon_config : core_config.axon_in)
            {
                hardware_core.create_axon_in(axon_config);
            }
            for (const PipelineUnitConfiguration &unit_config :
                    core_config.pipeline_hw)
            {
                hardware_core.create_pipeline_unit(unit_config);
            }
            for (const AxonOutConfiguration &axon_config : core_config.axon_out)
            {
                hardware_core.create_axon_out(axon_config);
            }
        }
    }

    std::vector<std::string> booksim_config_vec(
            std::begin(booksim_config_str), std::end(booksim_config_str));
    const BookSimConfig new_config =
            booksim_load_config(std::move(booksim_config_vec));
    // Use a unique_ptr for the config so that we don't need to include Booksim
    //  library in the header (meaning that plugins using chip.hpp don't need to
    //  also include this library)
    booksim_config = std::make_shared<BookSimConfig>(new_config);
    chip_count++;
}

sanafe::SpikingChip::~SpikingChip()
{
    close_traces();
    chip_count--;
}

void sanafe::SpikingChip::close_traces()
{
    // Close any open trace files
    if (spike_trace.is_open())
    {
        spike_trace.close();
    }
    if (potential_trace.is_open())
    {
        potential_trace.close();
    }
    if (perf_trace.is_open())
    {
        perf_trace.close();
    }
    if (message_trace.is_open())
    {
        message_trace.close();
    }
    if (neuron_trace.is_open())
    {
        neuron_trace.close();
    }
}

void sanafe::SpikingChip::validate_sync_costs()
{
    for (const auto &[name, cost] : {
                 std::pair{"energy_timestep_fixed", energy_timestep_fixed},
                 std::pair{"latency_timestep_fixed", latency_timestep_fixed}})
    {
        if (!std::isfinite(cost) || cost < 0.0)
        {
            throw std::invalid_argument(
                    std::string(name) + " must be finite and nonnegative");
        }
    }
    for (const auto &[name, metrics] : {std::pair{"energy_sync", &energy_sync},
                 std::pair{"latency_sync", &latency_sync}})
    {
        for (const auto &[tile_count, cost] : metrics->per_tile.values)
        {
            if (!std::isfinite(cost) || cost < 0.0)
            {
                throw std::invalid_argument(std::string(name) +
                        " per_tile costs must be finite and nonnegative");
            }
        }
        for (const double cost : {metrics->per_sending_core,
                     metrics->per_receiving_core, metrics->per_message_sent,
                     metrics->per_message_received})
        {
            if (!std::isfinite(cost) || cost < 0.0)
            {
                throw std::invalid_argument(std::string(name) +
                        " costs must be finite and nonnegative");
            }
        }
    }
}

void sanafe::SpikingChip::load(const SpikingNetwork &net, const bool overwrite)
{
    if (overwrite)
    {
        clear_hw();
    }
    else
    {
        for (const auto &[name, group] : net.groups)
        {
            if (mapped_neuron_groups.count(name) > 0)
            {
                throw std::invalid_argument("Group '" + name +
                        "' is already loaded on this chip; rename it or load "
                        "with overwrite=true.");
            }
        }
    }
    map_neurons(net);
    map_connections(net);
    record_hw_in_use();
    track_forced_updates();
}

void sanafe::SpikingChip::track_forced_updates()
{
    for (Core &core : cores())
    {
        core.forced_synapse_updates.clear();
        std::copy_if(core.connections_in.begin(), core.connections_in.end(),
                std::back_inserter(core.forced_synapse_updates),
                [](const MappedConnection *con) {
                    return con->synapse_hw->update_every_timestep;
                });
    }
}

void sanafe::SpikingChip::record_hw_in_use()
{
    for (auto &tile : tiles)
    {
        for (auto &core : tile.cores)
        {
            core.update_hw_in_use();
        }
    }
}

void sanafe::SpikingChip::clear_hw()
{
    INFO("Cleared programmed h/w\n");
    // Reset h/w ready to be programmed with a spiking network
    for (Tile &tile : tiles)
    {
        for (Core &core : tile.cores)
        {
            // Tear down connectivity structures, these can be reprogrammed
            core.neurons.clear();
            core.axons_in.clear();
            core.axons_out.clear();
            core.connections_in.clear();
            core.forced_synapse_updates.clear();
            core.neurons_mapped = 0UL;

            mapped_tiles = 0UL;
            mapped_cores = 0UL;

            // Clear any core pipeline buffers
            core.message_buffer.clear();
            std::fill(core.neuron_buffer.begin(), core.neuron_buffer.end(),
                    PipelineResult{});

            for (const auto &hw : core.pipeline_hw)
            {
                // Reset counters and any internal model state
                hw->neuron_count = 0;
                hw->connection_count = 0;
                hw->is_used = false;
                (*hw).clear();
            }
            // Clear core-core tracking
            core.fan_in.clear();
            core.fan_out.clear();
        }
    }

    mapped_neuron_groups.clear();
    total_neurons_mapped = 0UL;
    total_timesteps = 0L;
}

void sanafe::SpikingChip::map_neurons(const SpikingNetwork &net)
{
    std::vector<std::reference_wrapper<const Neuron>> neurons_in_mapped_order;

    // Figure out which order to map the neurons in to hardware
    for (const auto &[name, group] : net.groups)
    {
        mapped_neuron_groups[name].reserve(group.neurons.size());
        for (const Neuron &neuron : group.neurons)
        {
            // cppcheck-suppress useStlAlgorithm
            neurons_in_mapped_order.emplace_back(neuron);
        }
    }
    INFO("Total neurons to map: %zu\n", neurons_in_mapped_order.size());
    std::sort(neurons_in_mapped_order.begin(), neurons_in_mapped_order.end(),
            [](const Neuron &a, const Neuron &b) {
                return a.mapping_order < b.mapping_order;
            });

    auto list_of_cores = cores();
    // Map all neurons in a given order, which may be non-obvious (e.g., if the
    //  user gives a specific nontrivial mapping ordering)
    for (const Neuron &neuron : neurons_in_mapped_order)
    {
        if (!neuron.core_address.has_value())
        {
            const std::string error = "Neuron: " + neuron.parent_group_name +
                    "." + std::to_string(neuron.offset) + " not mapped.";
            INFO("%s", error.c_str());
            throw HardwareMappingError(error);
        }
        TRACE1(CHIP, "Mapping neuron %s.%zu to core:%zu\n",
                neuron.parent_group_name.c_str(), neuron.offset,
                neuron.core_address.value().id);
        Core &mapped_core = list_of_cores.at(neuron.core_address.value().id);
        mapped_core.map_neuron(neuron, total_neurons_mapped);

        // Keep a global count of mapped neurons so we can assign unique ids
        ++total_neurons_mapped;
    }

    // Link mapped neurons to their neuron addresses (group.offset), making it
    //  easier to connect mapped neurons to each other. Note this is where we
    track_mapped_neurons();

    // Record how many tiles and cores have been mapped in total
    track_mapped_tiles_and_cores();
}

void sanafe::SpikingChip::track_mapped_neurons()
{
    // Create a structure tracking each neuron address against the corresponding
    //  mapped neuron, object
    mapped_neuron_groups.clear();
    auto list_of_cores = cores();

    //  Push neurons first in their mapped order, causing this vector to
    //  initially be out of order i.e., with vector idx != correct group offset.
    //  As a second pass we sort the vectors by group offset order.
    //
    //  Note we can't populate this vector earlier when we map neurons, because
    //  the core's neuron vector is dynamically populated. As the vector grows,
    //  previous references would be invalidated. Also, as we use
    //  reference_wrappers instead of pointers, we can't simply resize() the
    //  vector at the beginning and fill them as we go
    // cppcheck-suppress useStlAlgorithm
    for (Core &core : list_of_cores)
    {
        for (MappedNeuron &mapped_neuron : core.neurons)
        {
            mapped_neuron_groups[mapped_neuron.parent_group_name].emplace_back(
                    std::ref(mapped_neuron));
        }
    }

    // Now for every neuron group, sort by group offset so that we should get
    //  the vector in offset order
    for (auto &[group_name, neuron_refs] : mapped_neuron_groups)
    {
        std::sort(neuron_refs.begin(), neuron_refs.end(),
                [](const auto &a, const auto &b) {
                    return a.get().offset < b.get().offset;
                });

        // Validate that offset == index
        for (size_t i = 0; i < neuron_refs.size(); ++i)
        {
            if (neuron_refs.at(i).get().offset != i)
            {
                throw std::logic_error("Offset incorrect in group '" +
                        group_name + "' at index " + std::to_string(i) + "(" +
                        std::to_string(neuron_refs.at(i).get().offset) + ")");
            }
        }
    }
}

void sanafe::SpikingChip::track_mapped_tiles_and_cores() noexcept
{
    // Reset in case this gets called multiple times
    mapped_tiles = 0UL;
    mapped_cores = 0UL;

    for (const Tile &tile : tiles)
    {
        bool tile_used = false;
        for (const Core &core : tile.cores)
        {
            if (!core.neurons.empty())
            {
                tile_used = true;
                ++mapped_cores;
            }
        }

        if (tile_used)
        {
            ++mapped_tiles;
        }
    }
}

std::string sanafe::SpikingChip::get_synapse_hw_name(
        const SpikingNetwork &net, const Connection &con)
{
    const NeuronAddress address = con.post_neuron;
    if (!address.neuron_offset.has_value())
    {
        throw std::invalid_argument("Neuron doesn't specify group offset");
    }
    const NeuronGroup &post_group = net.groups.at(address.group_name);
    const Neuron &post_neuron =
            post_group.neurons.at(address.neuron_offset.value());

    const bool use_per_connection_mapping = (!con.synapse_hw_name.empty());
    std::string hw_name;
    if (use_per_connection_mapping)
    {
        hw_name = con.synapse_hw_name;
    }
    else
    {
        hw_name = post_neuron.default_synapse_hw_name;
    }

    return hw_name;
}

void sanafe::SpikingChip::map_connections(const SpikingNetwork &net)
{
    for (const auto &[name, group] : net.groups)
    {
        for (const Neuron &src_neuron : group.neurons)
        {
            if (!src_neuron.edges_out.empty())
            {
                // Calculate the number of connections to add; std::vector can
                //  resize() itself, but it may be overly generous with how much
                //  space it reserves (which adds up over all neurons)
                const Connection &first = src_neuron.edges_out.front();
                if (first.pre_neuron.neuron_offset.has_value())
                {
                    MappedNeuron &pre =
                            mapped_neuron_groups.at(first.pre_neuron.group_name)
                                    .at(first.pre_neuron.neuron_offset.value());
                    pre.connections_out.reserve(pre.connections_out.size() +
                            src_neuron.edges_out.size());
                }
            }

            for (const Connection &con : src_neuron.edges_out)
            {
                TRACE2(CHIP, "Mapping %s.%zu->%s.%zu\n",
                        con.pre_neuron.group_name.c_str(),
                        con.pre_neuron.neuron_offset.value(),
                        con.post_neuron.group_name.c_str(),
                        con.post_neuron.neuron_offset.value());

                // Sanity check the connection before we go looking for the
                //  mapped neurons to connect
                if (!con.pre_neuron.neuron_offset.has_value())
                {
                    throw std::invalid_argument(
                            "Pre neuron doesn't specify group offset");
                }
                if (!con.post_neuron.neuron_offset.has_value())
                {
                    throw std::invalid_argument(
                            "Post neuron doesn't specify group offset");
                }

                // Find the pre-synaptic and post-synaptic mapped neurons
                auto &pre_group =
                        mapped_neuron_groups.at(con.pre_neuron.group_name);
                auto &post_group =
                        mapped_neuron_groups.at(con.post_neuron.group_name);
                MappedNeuron &pre_neuron =
                        pre_group.at(con.pre_neuron.neuron_offset.value());
                MappedNeuron &post_neuron =
                        post_group.at(con.post_neuron.neuron_offset.value());

                Core &post_core = *(post_neuron.core);
                std::string hw_name = get_synapse_hw_name(net, con);
                post_core.map_connection(
                        con, pre_neuron, post_neuron, std::move(hw_name));
            }
        }
    }

    map_axons();
}

void sanafe::SpikingChip::map_axons()
{
    // Map on-chip connectivity using the axon addressing scheme used by
    //  neuromorphic architectures. In this scheme, each core has a list of
    //  axons and each spike targets a single axon. The axon then points to one
    //  or more synaptic weights. In other words, an axon is a record of all the
    //  synapses a given spike will trigger reads for.
    //
    // Note we have to map axons in a second pass, once all connections have
    //  been mapped to h/w. This is because the MappedConnection objects may be
    //  reallocated by the containing vectors as the vectors are iteratively
    //  built.
    TRACE1(CHIP, "Creating all connection maps.\n");
    for (Tile &tile : tiles)
    {
        for (Core &core : tile.cores)
        {
            for (size_t n = core.neurons_mapped; n < core.neurons.size(); ++n)
            {
                sim_create_neuron_axons(core.neurons[n]);
            }
            core.neurons_mapped = core.neurons.size();
        }
    }

    TRACE1(CHIP, "Finished creating connection maps.\n");
    sim_print_axon_summary();
}

void sanafe::SpikingChip::flush_timestep_data(
        sanafe::RunData &rd, sanafe::Scheduler &scheduler)
{
    while (!scheduler.timesteps_to_write.empty())
    {
        TimestepHandle timestep_handle;
        const bool got_ts = scheduler.timesteps_to_write.pop(timestep_handle);

        // Attempt to get the timestep. Note that if someone else is writing to
        //  the queue, we will have to wait until they are finished
        if (got_ts && timestep_handle.valid())
        {
            const Timestep &ts = timestep_handle.get();
            TRACE1(CHIP, "Retiring ts:%ld\n", ts.timestep);
            if (perf_trace.is_open())
            {
                sim_trace_record_perf(perf_trace, ts);
            }

            if (message_trace.is_open())
            {
                sim_sort_and_record_messages(ts);
            }
            update_run_data(rd, ts);
            retire_timestep(ts);
        }
        // else someone else was writing, try again
    }
}

void sanafe::SpikingChip::sim_sort_and_record_messages(const Timestep &ts)
{
    // Not crucial, but its nice to print messages in ID order.
    //  Copy all the messages into a single vector and sort
    std::vector<std::reference_wrapper<const Message>> all_messages;
    for (const auto &q : ts.messages)
    {
        for (const Message &m : q)
        {
            // cppcheck-suppress useStlAlgorithm
            all_messages.emplace_back(m);
        }
    }
    // Sort messages in message ID order (with placeholders last)
    std::sort(all_messages.begin(), all_messages.end(), CompareMessagesByID{});
    // Save the messages in sorted order
    for (const Message &m : all_messages)
    {
        sim_trace_record_message(message_trace, m);
    }
}

void sanafe::SpikingChip::update_run_data(
        sanafe::RunData &rd, const sanafe::Timestep &ts)
{
    rd.total_energy += ts.total_energy;
    rd.synapse_energy += ts.synapse_energy;
    rd.dendrite_energy += ts.dendrite_energy;
    rd.soma_energy += ts.soma_energy;
    rd.network_energy += ts.network_energy;
    rd.sync_energy += ts.sync_energy;
    rd.sim_time += ts.sim_time;
    rd.spikes += ts.spike_count;
    rd.packets_sent += ts.packets_sent;
    rd.neurons_updated += ts.neurons_updated;
    rd.neurons_fired += ts.neurons_fired;
}

void sanafe::SpikingChip::sim_open_traces(
        const TraceFlags trace_flags, const std::string &output_dir)
{
    if (total_timesteps <= 0)
    {
        // If no timesteps have been simulated, open the trace files
        if (trace_flags.record_spikes)
        {
            spike_trace = sim_trace_open_spike_trace(output_dir);
        }
        if (trace_flags.record_potentials)
        {
            potential_trace = sim_trace_open_potential_trace(output_dir);
        }
        if (trace_flags.record_neuron_state)
        {
            neuron_trace = sim_trace_open_neuron_trace(output_dir);
        }
        if (trace_flags.record_perf)
        {
            perf_trace = sim_trace_open_perf_trace(output_dir);
        }
        if (trace_flags.record_messages)
        {
            message_trace = sim_trace_open_message_trace(output_dir);
        }
    }
}

sanafe::RunData sanafe::SpikingChip::sim(const long int timesteps,
        const TimingModel timing_model, const int scheduler_thread_count,
        const TraceFlags trace_flags, const std::string &output_dir,
        const bool force_sync_barrier)
{
    RunData rd(total_timesteps + 1);
    rd.timesteps_executed += timesteps;
    optional_trace_sources.reset();

    Scheduler scheduler;
    scheduler.noc_width_in_tiles = noc_width_in_tiles;
    scheduler.noc_height_in_tiles = noc_height_in_tiles;
    scheduler.buffer_size = noc_buffer_size;
    scheduler.core_count = core_count;
    scheduler.max_cores_per_tile = max_cores_per_tile;
    scheduler.timing_model = timing_model;
    scheduler.sync_protocol = sync_protocol;
    scheduler.max_steps_async = max_steps_async;

    scheduler.core_timing_histories.resize(core_count,
            TimingHistory(scheduler.max_steps_async)); // Tadv in Neuroscale
    scheduler.core_fan_in.resize(core_count);
    scheduler.core_fan_out.resize(core_count);
    scheduler.core_sync_costs.resize(core_count);
    for (const auto &core_ref : cores())
    {
        const Core &core = core_ref.get();
        scheduler.core_fan_in.at(core.id) = core.fan_in;
        scheduler.core_fan_out.at(core.id) = core.fan_out;
        scheduler.core_sync_costs.at(core.id) =
                sim_calculate_sync_cost(sync_activity(core), latency_sync);
    }

    schedule_create_threads(scheduler, scheduler_thread_count);
    sim_open_traces(trace_flags, output_dir);

    for (long int timestep = 1; timestep <= timesteps; timestep++)
    {
        if ((timestep % heartbeat) == 0)
        {
            // Print a heart-beat message to show that the simulation is running
            INFO("*** Time-step %ld ***\n", timestep);
        }

        // Architectures may require all cores to be synchronized at the end of
        //  a simulation run
        const bool sync_last = force_sync_barrier && (timestep == timesteps);
        step(scheduler, sync_last);
        flush_timestep_data(rd, scheduler);
    }

    schedule_stop_all_threads(scheduler);
    flush_timestep_data(rd, scheduler);

    return rd;
}

void sanafe::SpikingChip::sim_update_total_energy_and_counts(const Timestep &ts)
{
    // Update global chip performance counters
    total_energy += ts.total_energy;
    synapse_energy += ts.synapse_energy;
    dendrite_energy += ts.dendrite_energy;
    soma_energy += ts.soma_energy;
    network_energy += ts.network_energy;
    sync_energy += ts.sync_energy;

    total_spikes += ts.spike_count;
    total_neurons_updated += ts.neurons_updated;
    total_neurons_fired += ts.neurons_fired;
}

void sanafe::SpikingChip::step(Scheduler &scheduler, const bool force_sync)
{
    // Run neuromorphic hardware simulation for one timestep
    //  Measure the CPU time it takes and accumulate the stats
    ++total_timesteps;

    // Run and measure the wall-clock time taken to run the simulation
    const auto timestep_handle =
            sim_hw_timestep(total_timesteps, scheduler, force_sync);
    sim_update_total_energy_and_counts(timestep_handle.get());
    // The total_messages_sent is incremented during the simulation since it's
    //  used to calculate the message id, so nothing needs to be done here
}

void sanafe::SpikingChip::sim_timestep_sync(Scheduler &scheduler) const
{
    // Simulate the end of timestep where all tiles synchronize. This
    //  could be using a fixed clock frequency or dynamically waiting until all
    //  cores finish processing. This can also account for other fixed costs
    //  on the chip e.g., initialization/monitoring by a housekeeping CPU
    //
    // TODO: in future we may want to have the option of simulating this
    //  dynamically e.g., by modeling synchronization messages in the NoC

    scheduler.latency_timestep_fixed = latency_timestep_fixed;
    scheduler.sync_barrier_delay = latency_sync.per_tile.get(mapped_tiles);
}

void sanafe::SpikingChip::reset()
{
    for (Tile &tile : tiles)
    {
        for (Core &core : tile.cores)
        {
            // Clear any core pipeline buffers
            core.message_buffer.clear();
            std::fill(core.neuron_buffer.begin(), core.neuron_buffer.end(),
                    PipelineResult{});

            for (const auto &hw : core.pipeline_hw)
            {
                (*hw).reset();
            }
        }
    }

    for (auto &[group_name, neurons] : mapped_neuron_groups)
    {
        for (MappedNeuron &neuron : neurons)
        {
            neuron.status = neuron_state_unset;
        }
    }
    total_timesteps = 0L;
}

void sanafe::SpikingChip::retire_timestep(const Timestep &ts)
{
    total_sim_time += ts.sim_time;
}

double sanafe::SpikingChip::get_power() const noexcept
{
    double power = NAN; // Watts
    if (total_sim_time > 0.0)
    {
        power = total_energy / total_sim_time;
    }
    else
    {
        // Avoid divide by 0
        power = 0.0;
    }

    return power;
}

// Each time-step is executed in two phases. The time-step double buffer
//  determines which neural operations execute in each phase. When messages are
//  received, their spikes progress through the pipeline stages up to the
//  time-step buffer. In the following neuron update, the remaining stages
//  execute for every neuron. SANA-FE executes one stage at a time over all
//  spikes (or neurons) on a core, storing the results between stages in the
//  core's message or neuron buffer. This is *not* totally true to the hardware
//  (which is purely spike-driven), but executing each neural stage in turn
//  is simpler and makes it easier for other simulation optimizations, e.g.,
//  batch processing

// Keep as constexpr (rather than enum) to make arithmetic possible later
namespace // anonymous
{
constexpr size_t synapse_stage = 0UL;
constexpr size_t dendrite_stage = 1UL;
constexpr size_t soma_stage = 2UL;
constexpr size_t axon_out_stage = 3UL;

size_t get_buffer_stage(const sanafe::Core &core)
{
    switch (core.pipeline_config.buffer_position)
    {
    case sanafe::buffer_before_synapse_unit:
    case sanafe::buffer_inside_synapse_unit:
        return synapse_stage;
    case sanafe::buffer_before_dendrite_unit:
    case sanafe::buffer_inside_dendrite_unit:
        return dendrite_stage;
    case sanafe::buffer_before_soma_unit:
    case sanafe::buffer_inside_soma_unit:
        return soma_stage;
    default:
        return axon_out_stage;
    }
}

// If inside, the unit (plug-in) manages buffered state itself (instead of in
//  the SANA-FE kernel). The unit will then be executed in both time-step
//  phases: first for every spike message, then in the next neuron update
bool buffer_inside_unit(const sanafe::Core &core)
{
    const sanafe::BufferPosition position =
            core.pipeline_config.buffer_position;
    return (position == sanafe::buffer_inside_synapse_unit) ||
            (position == sanafe::buffer_inside_dendrite_unit) ||
            (position == sanafe::buffer_inside_soma_unit);
}

sanafe::PipelineUnit *get_neuron_unit(
        size_t stage, const sanafe::MappedNeuron &n)
{
    return (stage == dendrite_stage) ? n.dendrite_hw : n.soma_hw;
}

sanafe::PipelineUnit *get_con_unit(const size_t stage,
        const sanafe::MappedConnection &con, const sanafe::MappedNeuron &n)
{
    return (stage == synapse_stage) ? con.synapse_hw :
                                      get_neuron_unit(stage, n);
}

// Read an id that the pipeline must have set by this stage
size_t required_id(const std::optional<size_t> &id, const char *what)
{
    if (!id.has_value())
    {
        throw std::logic_error(std::string("Missing ") + what);
    }
    return *id;
}
}

void sanafe::SpikingChip::process_neurons(Timestep &ts)
{
    auto core_list = cores();
    parallel_for_each_core(core_list, [&](Core &core) {
        // Fixed latency of every unit in use, called once per time-step
        for (PipelineUnit &unit : core.pipeline_hw_in_use)
        {
            const PipelineResult result = unit.begin_timestep(ts.timestep);
            unit.energy += result.energy.value_or(0.0);
            unit.latency += result.latency.value_or(0.0);
            core.next_message_generation_delay += result.latency.value_or(0.0);
        }

        // Per-spike updates, i.e., synapse and dendrite ops
        if (!core.message_buffer.empty())
        {
            for (size_t stage = get_buffer_stage(core); stage <= dendrite_stage;
                    ++stage)
            {
                process_message(ts, core, stage, false);
            }
        }
        core.message_buffer.clear();

        // Per-neuron updates
        const size_t first_neuron_processing_stage =
                std::max(get_buffer_stage(core), dendrite_stage);
        std::vector<double> neuron_latencies(core.neuron_buffer.size(), 0.0);
        for (size_t stage = first_neuron_processing_stage; stage <= soma_stage;
                ++stage)
        {
            process_neuron(ts, core, stage, first_neuron_processing_stage,
                    neuron_latencies);
        }

        // Finally send spikes for any neurons that fired
        for (MappedNeuron &n : core.neurons)
        {
            core.neuron_buffer.at(n.mapped_offset_within_core) =
                    PipelineResult{};
            core.next_message_generation_delay +=
                    neuron_latencies.at(n.mapped_offset_within_core);
            if (n.status == fired)
            {
                pipeline_process_axon_out(ts, n);
            }
        }

        // Account for any remaining neuron processing
        const bool placeholder_event =
                (core.next_message_generation_delay != 0.0);
        if (placeholder_event)
        {
            const MappedNeuron &last_neuron = core.neurons.back();
            Message placeholder =
                    Message(placeholder_mid, *this, last_neuron, ts.timestep);
            placeholder.generation_delay = core.next_message_generation_delay;
            // Create a dummy placeholder message
            auto &message_queue = ts.messages;
            message_queue.at(core.id).push_back(placeholder);
        }
    });
}

void sanafe::SpikingChip::process_messages(Timestep &ts)
{
    // Assign outgoing spike messages to their respective destination
    //  cores, and calculate network costs
    auto &message_queue = ts.messages;
    for (auto &q : message_queue)
    {
        for (auto &m : q)
        {
            if (!m.placeholder)
            {
                receive_message(m);
            }
        }
    }

    // Now process all messages at receiving cores
    auto core_list = cores();
    parallel_for_each_core(core_list, [&](Core &core) {
        TRACE1(CHIP, "Processing %zu message(s) for cid:%zu\n",
                core.messages_in.size(), core.id);
        for (auto &m_ref : core.messages_in)
        {
            Message &m = m_ref;
            m.processing_delay += pipeline_process_axon_in(core, m);
            core.axons_in.at(m.dest_axon_id).message = &m;

            PipelineResult spike{};
            spike.axon_id = m.dest_axon_id;
            core.message_buffer.push_back(spike);
        }

        // Execute any units before the timestep buffer
        const size_t end_stage =
                get_buffer_stage(core) + (buffer_inside_unit(core) ? 1UL : 0UL);
        for (size_t stage = synapse_stage;
                stage < std::min(end_stage, axon_out_stage); ++stage)
        {
            process_message(ts, core, stage, true);
        }
        buffer_synapse_results(core);
    });
}

void sanafe::SpikingChip::receive_message(Message &m)
{
    assert(static_cast<size_t>(m.src_tile_id) < tiles.size());
    assert(static_cast<size_t>(m.dest_tile_id) < tiles.size());

    const Tile &src_tile = tiles.at(m.src_tile_id);
    Tile &dest_tile = tiles.at(m.dest_tile_id);

    m.min_hop_delay = sim_estimate_network_costs(src_tile, dest_tile);
    m.hops = abs_diff(src_tile.x, dest_tile.x) +
            abs_diff(src_tile.y, dest_tile.y);

    Core &core = dest_tile.cores.at(m.dest_core_offset);
    core.messages_in.emplace_back(m);
}

void sanafe::SpikingChip::process_message(
        Timestep &ts, Core &core, const size_t stage, const bool receiving)
{
    // Process every spike in the message buffer. Latency is added to each
    //  spike's message when it is received, or delays the core's next spikes
    //  when processed in the next update
    if (stage == synapse_stage)
    {
        axon_lookups(core);
    }
    for (PipelineResult &result : core.message_buffer)
    {
        // NOLINTNEXTLINE(misc-const-correctness)
        MappedConnection *const con = core.connections_in.at(
                required_id(result.synapse_id, "synapse id"));
        MappedNeuron &n = *(con->post_neuron);
        PipelineUnit *unit = get_con_unit(stage, *con, n);
        if ((stage > synapse_stage) &&
                (unit == get_con_unit(stage - 1UL, *con, n)))
        {
            continue; // Combined unit, already ran in the previous stage
        }
        result = process_unit(*unit, ts, n, con, result);

        const double latency = result.latency.value_or(0.0);
        if (receiving) // Message processing delay
        {
            const size_t axon_id = required_id(result.axon_id, "axon id");
            core.axons_in.at(axon_id).message->processing_delay += latency;
        }
        else // neuron processing delay
        {
            core.next_message_generation_delay += latency;
        }
    }
}

void sanafe::SpikingChip::process_neuron(Timestep &ts, Core &core,
        const size_t stage, const size_t first_neuron_processing_stage,
        std::vector<double> &neuron_latencies)
{
    // Process all neurons at a given pipeline stage
    const auto &barriers = core.pipeline_config.barriers;
    // Pipeline barriers are buffers inserted between h/w units where
    //  intermediate processing results are stored. Barriers break event-driven
    //  chains by processing messages or neurons sequentially. These must be
    //  modeled to accurately predict timings. Specifically, delays before
    //  barriers only contribute to the first generated or received spike.
    //  Only units after the *last* barrier contribute to delays for spike
    //  message > 1.
    const bool before_last_barrier = !barriers.empty() &&
            (stage < static_cast<size_t>(*barriers.rbegin()));
    for (MappedNeuron &n : core.neurons)
    {
        PipelineUnit *unit = get_neuron_unit(stage, n);
        if ((stage > first_neuron_processing_stage) &&
                (unit == get_neuron_unit(stage - 1UL, n)))
        {
            continue; // Combined unit, already updated in the previous stage
        }
        PipelineResult &result =
                core.neuron_buffer.at(n.mapped_offset_within_core);
        result = process_unit(*unit, ts, n, std::nullopt, result);
        const double latency = result.latency.value_or(0.0);
        if (before_last_barrier)
        {
            // Only contributes to the first spike message delay
            core.next_message_generation_delay += latency;
        }
        else
        {
            // Track here and apply later to corresponding spike message
            neuron_latencies.at(n.mapped_offset_within_core) += latency;
        }
    }
}

void sanafe::SpikingChip::buffer_synapse_results(Core &core)
{
    const bool spikes_buffered = (get_buffer_stage(core) == synapse_stage) ||
            ((get_buffer_stage(core) == dendrite_stage) &&
                    !buffer_inside_unit(core));
    // Received spikes have been processed up to the time-step buffer
    if (spikes_buffered)
    {
        if ((get_buffer_stage(core) == synapse_stage) &&
                buffer_inside_unit(core))
        {
            // The synapse holds the input; keep which synapses to deliver from
            for (PipelineResult &result : core.message_buffer)
            {
                PipelineResult delivery{};
                delivery.synapse_id = result.synapse_id;
                result = delivery;
            }
        }
        // Spikes wait in the message buffer until the next update
        return;
    }

    if ((get_buffer_stage(core) == soma_stage) && !buffer_inside_unit(core))
    {
        // The buffer is before the soma: each neuron's dendritic output is
        //  the soma's input in the next update. Later spikes for the same
        //  neuron overwrite earlier ones, as the dendrite accumulates them
        for (const PipelineResult &result : core.message_buffer)
        {
            const MappedConnection &con = *(core.connections_in.at(
                    required_id(result.synapse_id, "synapse id")));
            core.neuron_buffer.at(con.post_neuron->mapped_offset_within_core)
                    .current = result.current;
        }
    }
    // Otherwise, any units after this point read their state from inside
    //  the unit holding the buffer
    core.message_buffer.clear();
}

void sanafe::SpikingChip::axon_lookups(Core &core)
{
    // Lookup axons over all buffered spike messages in a single pass. This
    //  updates the buffer with all read synapse addresses
    std::vector<PipelineResult> synapse_results;
    synapse_results.reserve(core.message_buffer.size());
    for (const PipelineResult &result : core.message_buffer)
    {
        if (result.synapse_id.has_value())
        {
            synapse_results.push_back(result);
            continue;
        }
        const AxonInModel &axon =
                core.axons_in.at(required_id(result.axon_id, "axon id"));
        for (const uint32_t synapse_address : axon.synapse_addresses)
        {
            PipelineResult synapse_result = result;
            synapse_result.synapse_id = synapse_address;
            synapse_results.push_back(synapse_result);
        }
    }
    core.message_buffer = std::move(synapse_results);
}

sanafe::PipelineResult sanafe::SpikingChip::process_unit(PipelineUnit &unit,
        Timestep &ts, MappedNeuron &n, std::optional<MappedConnection *> con,
        const PipelineResult &input)
{
    PipelineResult output = unit.process(ts, n, con, input);
    if (output.status != NeuronStatus::neuron_state_unset)
    {
        n.status = output.status;
    }
    return output;
}

double sanafe::SpikingChip::pipeline_process_axon_in(
        Core &core, const Message &m)
{
    assert(m.dest_axon_hw >= 0);
    const auto axon_idx = static_cast<size_t>(m.dest_axon_hw);
    AxonInUnit &axon_unit = core.axon_in_hw.at(axon_idx);
    axon_unit.spike_messages_in++;

    return axon_unit.latency_spike_message;
}

sanafe::PipelineResult sanafe::SpikingChip::pipeline_process_axon_out(
        Timestep &ts, MappedNeuron &n)
{
    PipelineResult axon_result{};
    axon_result.latency = 0.0;
    axon_result.energy = 0.0;

    TRACE1(CHIP, "nid:%s.%zu sending spike message to %zu axons out\n",
            n.parent_group_name.c_str(), n.id, n.axon_out_addresses.size());
    for (const size_t axon_address : n.axon_out_addresses)
    {
        // Save and increment atomically to ensure each message ID is unique,
        //  even when creating messages on multiple threads
        const long int id = total_messages_sent.fetch_add(1);
        Message m(id, *this, axon_address, n, ts.timestep);
        // Add axon access cost to message latency and energy
        AxonOutUnit &axon_out_hw = *(n.axon_out_hw);
        axon_out_hw.energy += axon_out_hw.energy_access;

        m.generation_delay = n.core->next_message_generation_delay +
                axon_out_hw.latency_access;
        n.core->next_message_generation_delay = 0.0;

        auto &message_queue = ts.messages;
        message_queue.at(n.core->id).push_back(m);
        ++axon_out_hw.packets_out;

        axon_result.energy.value() += axon_out_hw.energy_access;
        axon_result.latency.value() += axon_out_hw.latency_access;
    }

    return axon_result;
}

std::vector<std::reference_wrapper<sanafe::Core>> sanafe::SpikingChip::cores()
{
    std::vector<std::reference_wrapper<Core>> all_cores_in_hw;

    for (Tile &tile : tiles)
    {
        std::copy(tile.cores.begin(), tile.cores.end(),
                std::back_inserter(all_cores_in_hw));
    }

    return all_cores_in_hw;
}

void sanafe::SpikingChip::sim_output_run_summary(
        const std::filesystem::path &output_dir, const RunData &run_data) const
{
    // Summarize and output the run data using a YAML format to the console
    sim_format_run_summary(std::cout, run_data);

    // Output the same YAML-formatted summary to the given output file
    const std::filesystem::path summary_filename("run_summary.yaml");
    const std::filesystem::path summary_path = output_dir / summary_filename;
    std::ofstream summary_file(summary_path);
    if (summary_file.is_open())
    {
        sim_format_run_summary(summary_file, run_data);
    }
    else
    {
        INFO("Summary file %s couldn't open.\n", summary_path.string().c_str());
    }
}

#ifndef GIT_COMMIT
#define GIT_COMMIT "git-hash-unknown"
#endif

void sanafe::SpikingChip::sim_format_run_summary(
        std::ostream &out, const RunData &run_data) const
{
    out << "build_git_version: '" << GIT_COMMIT << "'\n";
    out << "timesteps_executed: " << run_data.timesteps_executed << "\n";
    out << "total_spikes: " << run_data.spikes << "\n";
    out << "total_messages_sent: " << run_data.packets_sent << "\n";
    out << "total_neurons_updated: " << run_data.neurons_updated << "\n";
    out << "total_neurons_fired: " << run_data.neurons_fired << "\n";
    out << "sim_time: " << std::scientific << run_data.sim_time << "\n";
    // Give a more detailed energy breakdown, as this is often useful
    out << "energy:\n";
    out << "  synapse: " << std::scientific << run_data.synapse_energy << "\n";
    out << "  dendrite: " << std::scientific << run_data.dendrite_energy
        << "\n";
    out << "  soma: " << std::scientific << run_data.soma_energy << "\n";
    out << "  network: " << std::scientific << run_data.network_energy << "\n";
    out << "  sync: " << std::scientific << run_data.sync_energy << "\n";
    out << "  total: " << std::scientific << run_data.total_energy << "\n";
    // Give a more detailed simulator walltime breakdown too
    out << "wall_time:\n";
    out << "  neuron_processing: " << std::fixed << neuron_processing_wall
        << "\n";
    out << "  message_processing: " << std::fixed << message_processing_wall
        << "\n";
    out << "  scheduler: " << std::fixed << scheduler_wall << "\n";
    out << "  setup: " << std::fixed << setup_wall << "\n";
    out << "  energy: " << std::fixed << energy_stats_wall << "\n";
}

std::ofstream sanafe::SpikingChip::sim_trace_open_spike_trace(
        const std::filesystem::path &out_dir)
{
    const std::filesystem::path spike_path = out_dir / "spikes.csv";
    std::ofstream spike_file(spike_path);

    if (!spike_file.is_open())
    {
        throw std::runtime_error(
                "Error: Couldn't open trace file for writing.");
    }
    sim_trace_write_spike_header(spike_file);
    return spike_file;
}

std::ofstream sanafe::SpikingChip::sim_trace_open_neuron_trace(
        const std::filesystem::path &out_dir)
{
    const std::filesystem::path neuron_path = out_dir / "neurons.csv";
    std::ofstream neuron_trace_file(neuron_path);

    if (!neuron_trace_file.is_open())
    {
        throw std::runtime_error(
                "Error: Couldn't open trace file for writing.");
    }
    sim_trace_write_neuron_trace_header(neuron_trace_file);
    return neuron_trace_file;
}

std::ofstream sanafe::SpikingChip::sim_trace_open_potential_trace(
        const std::filesystem::path &out_dir)
{
    const std::filesystem::path potential_path = out_dir / "potentials.csv";
    std::ofstream potential_file(potential_path);

    if (!potential_file.is_open())
    {
        throw std::runtime_error(
                "Error: Couldn't open trace file for writing.");
    }
    sim_trace_write_potential_header(potential_file);
    return potential_file;
}

std::ofstream sanafe::SpikingChip::sim_trace_open_perf_trace(
        const std::filesystem::path &out_dir)
{
    const std::filesystem::path perf_path = out_dir / "perf.csv";
    std::ofstream perf_file(perf_path);
    if (!perf_file.is_open())
    {
        throw std::runtime_error(
                "Error: Couldn't open trace file for writing.");
    }
    sim_trace_write_perf_header(perf_file);

    return perf_file;
}

std::ofstream sanafe::SpikingChip::sim_trace_open_message_trace(
        const std::filesystem::path &out_dir)
{
    const std::filesystem::path message_path = out_dir / "messages.csv";
    std::ofstream message_file(message_path);
    if (!message_file.is_open())
    {
        throw std::runtime_error(
                "Error: Couldn't open trace file for writing.");
    }
    sim_trace_write_message_header(message_file);
    return message_file;
}

void sanafe::SpikingChip::forced_updates(const Timestep &ts)
{
    // You can optionally force a neuron to update its associated h/w
    //  every time-step, regardless of whether it received inputs or not.
    //  Note that energy is accounted for, but latency is not considered here.
    auto core_list = cores();
    parallel_for_each_core(core_list, [&](Core &core) {
        for (MappedConnection *con_ptr : core.forced_synapse_updates)
        {
            MappedConnection &con = *con_ptr;
            if (con.synapse_hw->update_every_timestep)
            {
                PipelineResult result = con.synapse_hw->update(
                        con.mapped_synapse_hw_address, false, ts.timestep);
                if (result.energy.has_value())
                {
                    con.synapse_hw->energy += result.energy.value();
                }
                // Latency is not considered; as it isn't within
                //  either neuron processing or message processing
            }
        }
        for (MappedNeuron &n : core.neurons)
        {
            if (n.dendrite_hw->update_every_timestep)
            {
                sanafe::PipelineResult result =
                        n.dendrite_hw->update(n.mapped_dendrite_hw_address,
                                std::nullopt, std::nullopt, ts.timestep);
                if (core.pipeline_config.buffer_position ==
                        buffer_before_soma_unit)
                {
                    core.neuron_buffer.at(n.mapped_offset_within_core).current =
                            result.current;
                }
                if (result.energy.has_value())
                {
                    n.dendrite_hw->energy += result.energy.value();
                }
                // Latency is not considered; as it isn't within
                //  either neuron processing or message processing
            }
            // Note that soma updates will always be handled in the neuron
            //  processing loop and so don't need to be supported here
        }
    });
}

void sanafe::SpikingChip::sim_update_ts_counters(Timestep &ts)
{
    for (const auto &tile : tiles)
    {
        ts.total_hops += tile.hops;
        for (const auto &core : tile.cores)
        {
            for (const auto &hw_ref : core.pipeline_hw_in_use)
            {
                const PipelineUnit &hw = hw_ref.get();
                assert(hw.is_used);
                ts.spike_count += hw.spikes_processed;
                ts.neurons_updated += hw.neurons_updated;
                ts.neurons_fired += hw.neurons_fired;
            }
            for (const auto &axon_out : core.axon_out_hw)
            {
                ts.packets_sent += axon_out.packets_out;
            }
        }
    }

    TRACE1(CHIP, "Spikes sent: %ld\n", ts.spike_count);
}

sanafe::TimestepHandle sanafe::SpikingChip::sim_hw_timestep(
        const long int timestep, Scheduler &scheduler, const bool force_sync)
{
    SimTimings sim_timings;

    // Start the next time-step, clear all buffers
    sim_timings.setup_start_tm = std::chrono::steady_clock::now();
    auto ts = TimestepHandle(timestep);
    Timestep &ts_data = ts.get(); // Get reference to timestep data
    ts_data.force_sync_barrier = force_sync;
    ts_data.set_cores(core_count);
    sim_reset_measurements();
    sim_timings.setup_end_tm = std::chrono::steady_clock::now();

    sim_timings.neuron_processing_start_tm = sim_timings.setup_end_tm;
    process_neurons(ts_data);
    sim_timings.neuron_processing_end_tm = std::chrono::steady_clock::now();

    // Record spiking and neuron potentials after processing them
    if (spike_trace.is_open())
    {
        sim_trace_record_spikes(spike_trace, total_timesteps);
    }
    if (potential_trace.is_open())
    {
        sim_trace_record_potentials(potential_trace, total_timesteps);
    }
    if (neuron_trace.is_open())
    {
        sim_trace_record_neuron_traces(neuron_trace, total_timesteps);
    }

    sim_timings.message_processing_start_tm =
            sim_timings.neuron_processing_end_tm;
    process_messages(ts_data);
    forced_updates(ts_data);
    // The timestep ends once cores are synchronized
    sim_timestep_sync(scheduler);
    sim_timings.message_processing_end_tm = std::chrono::steady_clock::now();

    sim_timings.energy_calculation_start_tm =
            sim_timings.message_processing_end_tm;
    sim_calculate_ts_energy(ts_data);
    sim_update_ts_counters(ts_data);
    sim_timings.energy_calculation_end_tm = std::chrono::steady_clock::now();

    sim_timings.scheduler_start_tm = sim_timings.energy_calculation_end_tm;
    schedule_messages(ts, scheduler, booksim_config);
    sim_timings.scheduler_end_tm = std::chrono::steady_clock::now();

    update_simulator_timings(sim_timings);
    TRACE1(CHIP, "neuron:%e message:%e scheduler:%e energy:%e\n",
            neuron_processing_wall, message_processing_wall, scheduler_wall,
            energy_stats_wall);

    return ts;
}

void sanafe::SpikingChip::update_simulator_timings(const SimTimings &timings)
{
    const auto get_elapsed = [](TimePoint start, TimePoint end) {
        return std::chrono::duration<double>(end - start).count(); // seconds
    };

    setup_wall += get_elapsed(timings.setup_start_tm, timings.setup_end_tm);
    neuron_processing_wall += get_elapsed(timings.neuron_processing_start_tm,
            timings.neuron_processing_end_tm);
    message_processing_wall += get_elapsed(timings.message_processing_start_tm,
            timings.message_processing_end_tm);
    scheduler_wall +=
            get_elapsed(timings.scheduler_start_tm, timings.scheduler_end_tm);
    energy_stats_wall += get_elapsed(timings.energy_calculation_start_tm,
            timings.energy_calculation_end_tm);
}

double sanafe::SpikingChip::sim_estimate_network_costs(
        const Tile &src, Tile &dest)
{
    double network_latency = NAN;
    size_t x_hops = 0;
    size_t y_hops = 0;

    network_latency = 0.0;

    // Calculate the energy and time for sending spike packets
    x_hops = abs_diff(src.x, dest.x);
    y_hops = abs_diff(src.y, dest.y);
    // E-W hops

    if (src.x < dest.x)
    {
        dest.east_hops += x_hops;
        network_latency += static_cast<double>(x_hops) * src.latency_east_hop;
    }
    else
    {
        dest.west_hops += x_hops;
        network_latency += static_cast<double>(x_hops) * src.latency_west_hop;
    }

    // N-S hops
    if (src.y < dest.y)
    {
        dest.north_hops += y_hops;
        network_latency += static_cast<double>(y_hops) * src.latency_north_hop;
    }
    else
    {
        dest.south_hops += y_hops;
        network_latency += static_cast<double>(y_hops) * src.latency_south_hop;
    }

    dest.hops += (x_hops + y_hops);
    dest.messages_received++;
    TRACE1(CHIP, "xhops:%zu yhops%zu total hops:%zu latency:%e\n", x_hops,
            y_hops, x_hops + y_hops, network_latency);
    return network_latency;
}

void sanafe::SpikingChip::sim_calculate_ts_energy(Timestep &ts)
{
    // Returns the total energy across the design, for this timestep
    ts.synapse_energy = 0.0;
    ts.dendrite_energy = 0.0;
    ts.soma_energy = 0.0;
    ts.network_energy = 0.0;
    const double timestep_energy =
            energy_timestep_fixed + energy_sync.per_tile.get(mapped_tiles);
    ts.sync_energy = timestep_energy;
    ts.total_energy = timestep_energy;

    for (auto &tile : tiles)
    {
        ts.total_energy += sim_calculate_tile_energy(ts, tile);
    }

    TRACE1(CHIP, "total_energy:%e\n", ts.total_energy);
    TRACE1(CHIP, "\tnetwork_energy:%e\n", ts.network_energy);
}

double sanafe::SpikingChip::sim_calculate_tile_energy(
        Timestep &ts, Tile &tile) const
{
    double total_hop_energy =
            (static_cast<double>(tile.east_hops) * tile.energy_east_hop);
    total_hop_energy +=
            (static_cast<double>(tile.west_hops) * tile.energy_west_hop);
    total_hop_energy +=
            (static_cast<double>(tile.south_hops) * tile.energy_south_hop);
    total_hop_energy +=
            (static_cast<double>(tile.north_hops) * tile.energy_north_hop);
    tile.energy = total_hop_energy;
    ts.network_energy += total_hop_energy;
    TRACE1(CHIP, "east:%zu west:%zu north:%zu south:%zu\n", tile.east_hops,
            tile.west_hops, tile.north_hops, tile.south_hops);

    for (auto &core : tile.cores)
    {
        tile.energy += sim_calculate_core_energy(ts, core);
    }

    return tile.energy;
}

sanafe::SyncActivity sanafe::SpikingChip::sync_activity(const Core &core) const
{
    // Sync messages a core sends and receives each timestep. This is where
    //  each sync protocol defines its message pattern
    SyncActivity activity{};
    switch (sync_protocol)
    {
    case SyncProtocol::sync_neuroscale:
        // Point-to-point handshakes: every step, each core exchanges sync
        //  messages with the cores it sends spikes to and receives spikes from.
        //  Recurrently connected cores count themselves as a partner
    case SyncProtocol::sync_barrier:
    case SyncProtocol::sync_clock:
    default:
        // TODO: barrier and clock protocols use the same connectivity-based
        //  pattern for now. A barrier implemented as, e.g., a tree or a mesh
        //  wave would send and receive messages differently
        activity.messages_sent = core.fan_out.size();
        activity.messages_received = core.fan_in.size();
        break;
    }
    return activity;
}

double sanafe::SpikingChip::sim_calculate_sync_cost(
        const SyncActivity &activity, const SyncMetrics &costs)
{
    double cost = 0.0;
    if (activity.messages_sent > 0UL)
    {
        cost += costs.per_sending_core;
    }
    if (activity.messages_received > 0UL)
    {
        cost += costs.per_receiving_core;
    }
    cost += static_cast<double>(activity.messages_sent) *
            costs.per_message_sent;
    cost += static_cast<double>(activity.messages_received) *
            costs.per_message_received;
    return cost;
}

double sanafe::SpikingChip::sim_calculate_core_energy(
        Timestep &ts, Core &core) const
{
    double axon_in_energy{0.0};
    for (const auto &axon : core.axon_in_hw)
    {
        axon_in_energy += static_cast<double>(axon.spike_messages_in) *
                axon.energy_spike_message;
        TRACE1(CHIP, "spikes in: %ld, energy:%e\n", axon.spike_messages_in,
                axon.energy_spike_message);
    }
    ts.network_energy += axon_in_energy;

    double pipeline_energy{0.0};
    for (auto &pipeline_unit_ref : core.pipeline_hw_in_use)
    {
        const PipelineUnit &pipeline_unit = pipeline_unit_ref.get();
        // Separately track the total pipeline energy, as the same
        //  energy values may be added to multiple categories, i.e., if
        //  the pipeline h/w unit implements multiple functionality
        pipeline_energy += pipeline_unit.energy;

        if (pipeline_unit.implements_synapse)
        {
            ts.synapse_energy += pipeline_unit.energy;
        }
        if (pipeline_unit.implements_dendrite)
        {
            ts.dendrite_energy += pipeline_unit.energy;
        }
        if (pipeline_unit.implements_soma)
        {
            ts.soma_energy += pipeline_unit.energy;
        }
    }

    double axon_out_energy{0.0};
    for (const auto &axon : core.axon_out_hw)
    {
        axon_out_energy += axon.energy;
        TRACE1(CHIP, "packets: %ld, energy per packet:%e\n", axon.packets_out,
                axon.energy_access);
    }
    ts.network_energy += axon_out_energy;

    const double sync_cost =
            sim_calculate_sync_cost(sync_activity(core), energy_sync);
    ts.sync_energy += sync_cost;

    core.energy = axon_in_energy;
    core.energy += pipeline_energy;
    core.energy += axon_out_energy;
    core.energy += sync_cost;

    return core.energy;
}

void sanafe::SpikingChip::sim_create_neuron_axons(MappedNeuron &pre_neuron)
{
    // Setup the connections between neurons and map them to hardware
    const auto cores_out = sim_get_post_synaptic_cores(pre_neuron);
    TRACE1(CHIP, "Creating connections for neuron nid:%zu to %zu core(s)\n",
            pre_neuron.id, cores_out.size());
    for (Core *const dest_core : cores_out)
    {
        // Create the axon, and add it to both the destination and source cores
        sim_allocate_axon(pre_neuron, *dest_core);
    }
    TRACE3(CHIP, "Allocated all axons for nid:%zu count: %d\n", pre_neuron.id,
            pre_neuron.maps_out_count);

    for (MappedConnection &curr_connection : pre_neuron.connections_out)
    {
        // Add every connection to the axon. Also link to the map in the
        //  post synaptic core / neuron
        const MappedNeuron &post_neuron = *(curr_connection.post_neuron);
        Core &post_core = *(post_neuron.core);
        TRACE3(CHIP, "\tAdding connection:%s.%zu->%s.%zu\n",
                curr_connection.pre_neuron->parent_group_name.c_str(),
                curr_connection.pre_neuron->offset,
                curr_connection.post_neuron->parent_group_name.c_str(),
                curr_connection.post_neuron->offset);
        sim_add_connection_to_axon(curr_connection, post_core);
    }
    TRACE1(CHIP, "Finished mapping connections to hardware for nid:%s.%zu.\n",
            pre_neuron.parent_group_name.c_str(), pre_neuron.id);
}

std::vector<sanafe::Core *> sanafe::SpikingChip::sim_get_post_synaptic_cores(
        const MappedNeuron &neuron)
{
    // Get the set of cores that this neuron broadcasts
    TRACE1(CHIP, "Counting connections for neuron nid:%zu\n", neuron.id);
    std::vector<Core *> cores_out;
    for (const MappedConnection &curr_connection : neuron.connections_out)
    {
        const MappedNeuron &post_neuron = *(curr_connection.post_neuron);
        cores_out.push_back(post_neuron.core);
        TRACE1(CHIP, "Connected to dest core: %zu\n", post_neuron.core->id);
    }

    // Sort cores by their unique IDs and maintain them in this order
    std::sort(cores_out.begin(), cores_out.end(),
            [](const Core *a, const Core *b) { return a->id < b->id; });
    cores_out.erase(
            std::unique(cores_out.begin(), cores_out.end()), cores_out.end());
    return cores_out;
}

void sanafe::SpikingChip::sim_add_connection_to_axon(
        MappedConnection &con, Core &post_core)
{
    // Add a connection to an axon in the post-synaptic core
    TRACE3(CHIP, "Adding to connection to axon:%zu\n",
            post_core.axons_out.size() - 1UL);

    // Track inbound connections for the receiving (post-synaptic) core.
    //  Give the connection an address relative to its position in this buffer.
    post_core.connections_in.push_back(&con);
    if (post_core.connections_in.size() > UINT32_MAX)
    {
        throw std::overflow_error("Too many connections mapped to one core");
    }
    con.connection_offset =
            static_cast<uint32_t>(post_core.connections_in.size() - 1);

    // Add to the most recently created axon (for this post-synaptic core)
    AxonInModel &last_added_target_axon = post_core.axons_in.back();
    last_added_target_axon.synapse_addresses.push_back(con.connection_offset);
}

void sanafe::SpikingChip::sim_print_axon_summary() const noexcept
{
    [[maybe_unused]] size_t in_count = 0UL;
    [[maybe_unused]] size_t out_count = 0UL;

    INFO("** Mapping summary **\n");
    for (const Tile &tile : tiles)
    {
        // For debug only, print the axon maps
        for (const Core &core : tile.cores)
        {
#if (DEBUG_LEVEL_CHIP == 2)
            for (const auto &n : core.neurons)
            {
                TRACE2(CHIP, "\tnid:%s.%zu ", n.parent_group_name.c_str(),
                        n.id);
                TRACE2(CHIP, "i:%d o:%d\n", n.maps_in_count, n.maps_out_count);
            }
#endif
            if (!core.neurons.empty())
            {
                in_count += core.axons_in.size();
                out_count += core.axons_out.size();
            }
        }
    }
    INFO("Total cores: %zu\n", core_count);
    if (core_count > 0)
    {
        INFO("Average in map count: %lf\n",
                static_cast<double>(in_count) /
                        static_cast<double>(core_count));
        INFO("Average out map count: %lf\n",
                static_cast<double>(out_count) /
                        static_cast<double>(core_count));
    }
}

void sanafe::SpikingChip::sim_allocate_axon(
        MappedNeuron &pre_neuron, Core &post_core)
{
    // Create a new input axon at a receiving (destination) core. Then create
    //  the output axon at the sending core. Finally update the presynaptic
    //  neuron and postsynaptic neuron
    assert(pre_neuron.core != nullptr);
    Core &pre_core = *(pre_neuron.core);

    TRACE3(CHIP, "Adding connection to core.\n");
    // Allocate the axon and its connections at the post-synaptic core
    post_core.axons_in.emplace_back();
    const size_t new_axon_in_address = post_core.axons_in.size() - 1;

    // Add the axon at the sending, pre-synaptic core
    TRACE1(CHIP, "Axon in address:%zu for core:%zu.%zu\n", new_axon_in_address,
            post_core.parent_tile_id, post_core.id);
    AxonOutModel out;
    out.dest_axon_id = new_axon_in_address;
    out.dest_core_offset = post_core.offset;
    out.dest_tile_id = post_core.parent_tile_id;
    out.src_neuron_offset = pre_neuron.offset;
    pre_core.axons_out.push_back(out);
    const size_t new_axon_out_address = pre_core.axons_out.size() - 1;

    // Then add the output axon to the sending pre-synaptic neuron
    pre_neuron.axon_out_addresses.push_back(new_axon_out_address);

    // Track core-core connectivity using pre/post core IDs
    pre_core.fan_out.insert(post_core.id);
    post_core.fan_in.insert(pre_core.id);

    TRACE1(CHIP, "nid:%s.%zu cid:%zu.%zu added one output axon address %zu.\n",
            pre_neuron.parent_group_name.c_str(), pre_neuron.id,
            pre_core.parent_tile_id, pre_core.offset, new_axon_out_address);
}

void sanafe::SpikingChip::sim_reset_measurements()
{
    // Reset any energy, time latency or other measurements of network hardware
    //  This is called every timestep
    for (auto &t : tiles)
    {
        // Reset tile
        t.energy = 0.0;
        t.hops = 0;
        t.east_hops = 0;
        t.west_hops = 0;
        t.south_hops = 0;
        t.north_hops = 0;
        t.messages_received = 0;
        for (auto &c : t.cores)
        {
            // Reset core
            c.energy = 0.0;
            c.next_message_generation_delay = 0.0;

            for (auto &axon : c.axon_in_hw)
            {
                axon.spike_messages_in = 0L;
                axon.energy = 0.0;
                axon.latency = 0.0;
            }

            for (auto &hw_ref : c.pipeline_hw_in_use)
            {
                PipelineUnit &hw = hw_ref.get();
                hw.energy = 0.0;
                hw.latency = 0.0;
                hw.spikes_processed = 0;
                hw.neurons_updated = 0L;
                hw.neurons_fired = 0L;
            }

            for (auto &axon : c.axon_out_hw)
            {
                axon.energy = 0.0;
                axon.latency = 0.0;
                axon.packets_out = 0;
            }

            // Reset the message buffer
            c.messages_in.clear();
        }
    }
}

void sanafe::SpikingChip::sim_trace_write_spike_header(
        std::ostream &spike_trace_file)
{
    assert(spike_trace_file.good());
    spike_trace_file << "neuron,timestep" << '\n';
}

void sanafe::SpikingChip::sim_trace_write_potential_header(
        std::ostream &potential_trace_file)
{
    // Write csv header for probe outputs - record which neurons have been
    //  probed
    assert(potential_trace_file.good());
    potential_trace_file << "timestep,";
    for (auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (const MappedNeuron &neuron : group_neurons)
        {
            // Neuron potential trace support is required for any h/w models
            //  This trace is handled by the SANA-FE kernel
            if (neuron.log_potential)
            {
                potential_trace_file << "neuron " << group_name;
                potential_trace_file << "." << neuron.offset << ",";
            }
        }
    }
    potential_trace_file << "\n";
    potential_trace_file.flush();
}

void sanafe::SpikingChip::sim_trace_write_neuron_trace_header(
        std::ostream &neuron_trace_file)
{
    // Write csv header for probe outputs - record which neurons have been
    //  probed
    assert(neuron_trace_file.good());
    neuron_trace_file << "timestep,";
    for (auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (MappedNeuron &neuron : group_neurons)
        {
            // The user can specify any number of additional state trace
            //  variables. The user tracks them by setting neuron attributes
            //  which are handled in the respective h/w models
            auto neuron_traces = neuron.dendrite_hw->get_neuron_traces(
                    neuron.mapped_dendrite_hw_address);
            // Merge dendrite and soma traces, overwriting one another if needed
            neuron_traces.merge(neuron.soma_hw->get_neuron_traces(
                    neuron.mapped_soma_hw_address));
            for (const auto &[trace_name, placeholder_value] : neuron_traces)
            {
                if (trace_name.find(',') != std::string::npos)
                {
                    const std::string error = "Trace '" + trace_name +
                            "' cannot contain , (comma). This delimiter is "
                            "required for the CSV trace.";
                    INFO("Error: %s\n", error.c_str());
                    throw std::invalid_argument(error);
                }
                // Custom user traces are stored with similar format to neuron
                //  potentials, but must include a unique trace specifier
                neuron.trace_names.insert(trace_name);
                neuron_trace_file << "neuron " << group_name;
                neuron_trace_file << "." << neuron.offset << "/";
                neuron_trace_file << trace_name << ",";
            }
        }
    }
    neuron_trace_file << "\n";
    neuron_trace_file.flush();
}

std::map<std::string, double>
sanafe::SpikingChip::sim_trace_get_optional_traces()
{
    std::map<std::string, double> optional_perf_traces{};
    for (const Tile &t : tiles)
    {
        if (t.log_energy)
        {
            optional_perf_traces[t.name + ".energy"] = t.energy;
        }
        for (const Core &c : t.cores)
        {
            if (c.log_energy)
            {
                optional_perf_traces[t.name + "." + c.name + ".energy"] =
                        c.energy;
            }

            for (const auto &hw : c.pipeline_hw)
            {
                if (hw->log_energy)
                {
                    optional_perf_traces[t.name + "." + c.name + "." +
                            hw->name + ".energy"] = hw->energy;
                }
                if (hw->log_latency)
                {
                    optional_perf_traces[t.name + "." + c.name + "." +
                            hw->name + ".latency"] = hw->latency;
                }
            }
        }
    }

    return optional_perf_traces;
}

void sanafe::SpikingChip::sim_trace_write_perf_header(
        std::ostream &perf_trace_file)
{
    assert(perf_trace_file.good());
    perf_trace_file << "timestep,";

    // Mandatory performance metrics
    perf_trace_file << "fired,";
    perf_trace_file << "updated,";
    perf_trace_file << "packets,";
    perf_trace_file << "hops,";
    perf_trace_file << "spikes,";
    perf_trace_file << "sim_time,";
    perf_trace_file << "synapse_energy,";
    perf_trace_file << "dendrite_energy,";
    perf_trace_file << "soma_energy,";
    perf_trace_file << "network_energy,";
    perf_trace_file << "sync_energy,";
    perf_trace_file << "total_energy";

    // Optional performance metrics
    const std::map<std::string, double> optional_perf_traces =
            sim_trace_get_optional_traces();
    for (const auto &[name, trace] : optional_perf_traces)
    {
        perf_trace_file << "," << name;
    }
    perf_trace_file << "\n";
    perf_trace_file.flush();
}

void sanafe::SpikingChip::sim_trace_write_message_header(
        std::ostream &message_trace_file)
{
    assert(message_trace_file.good());
    message_trace_file << "timestep,";
    message_trace_file << "mid,";
    message_trace_file << "src_neuron,";
    message_trace_file << "src_hw,";
    message_trace_file << "dest_hw,";
    message_trace_file << "hops,";
    message_trace_file << "spikes,";
    message_trace_file << "sent_timestamp,";
    message_trace_file << "received_timestamp,";
    message_trace_file << "processed_timestamp,";
    message_trace_file << "generation_delay,";
    message_trace_file << "processing_delay,";
    message_trace_file << "network_delay,";
    message_trace_file << "blocking_delay,";
    message_trace_file << "min_hop_delay,";
    message_trace_file << "messages_along_route\n";
    message_trace_file.flush();
}

void sanafe::SpikingChip::sim_trace_record_spikes(
        std::ostream &spike_trace_file, const long int timestep)
{
    // A trace of all spikes that are generated
    assert(spike_trace_file.good());

    for (const auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (const MappedNeuron &neuron : group_neurons)
        {
            if (neuron.log_spikes && (neuron.status == sanafe::fired))
            {
                spike_trace_file << neuron.parent_group_name << ".";
                spike_trace_file << neuron.offset << ",";
                spike_trace_file << timestep;
                spike_trace_file << "\n";
            }
        }
    }
    // One flush per time-step, not per spike (a write syscall per spike
    //  dominated the run time of spike-heavy simulations)
    spike_trace_file.flush();
}

void sanafe::SpikingChip::sim_trace_record_potentials(
        std::ostream &potential_trace_file, const long int timestep)
{
    // Each line of this csv file is the potential of all probed neurons for
    //  one time-step
    assert(potential_trace_file.good());
    TRACE1(CHIP, "Recording potential for timestep: %ld\n", timestep);
    potential_trace_file << timestep << ",";

    // Format into a single buffer with std::to_chars then write it once; this
    //  saves on per-value ostream formatting which quickly becomes expensive
    thread_local std::string line;
    line.clear();
    std::array<char, 64> number{};
    long int potential_probe_count = 0;
    for (const auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (const MappedNeuron &neuron : group_neurons)
        {
            if (neuron.log_potential)
            {
                const double v = neuron.soma_hw->get_potential(
                        neuron.mapped_soma_hw_address);
                const auto res = std::to_chars(number.data(),
                        std::next(number.data(),
                                static_cast<std::ptrdiff_t>(number.size())),
                        v, std::chars_format::general, 6);
                line.append(number.data(), res.ptr);
                line.push_back(',');
                potential_probe_count++;
            }
        }
    }
    potential_trace_file.write(
            line.data(), static_cast<std::streamsize>(line.size()));

    // Each timestep takes up a line in the respective csv file
    if (potential_probe_count > 0)
    {
        potential_trace_file << "\n";
        potential_trace_file.flush();
    }
}

void sanafe::SpikingChip::sim_trace_record_neuron_traces(
        std::ostream &neuron_trace_file, const long int timestep)
{
    // Each line of this csv file is the traces for all probed neurons for
    //  one time-step
    assert(neuron_trace_file.good());
    TRACE1(CHIP, "Recording user neuron traces for timestep: %ld\n", timestep);
    neuron_trace_file << timestep << ",";

    long int neuron_probe_count = 0;
    for (const auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (const MappedNeuron &neuron : group_neurons)
        {
            // Store model-defined traces in the same file as potentials.
            //  We only iterate over traces discovered when creating the
            //  trace file header. Any new ones returned are ignored.
            //  If the user fails to provide any, an out-of-range exception
            //  will be raised
            auto neuron_traces = neuron.dendrite_hw->get_neuron_traces(
                    neuron.mapped_dendrite_hw_address);
            neuron_traces.merge(neuron.soma_hw->get_neuron_traces(
                    neuron.mapped_soma_hw_address));
            for (const std::string &trace_name : neuron.trace_names)
            {
                const double trace_value = neuron_traces.at(trace_name);
                neuron_trace_file << trace_value << ',';
                neuron_probe_count++;
            }
        }
    }

    // Each timestep takes up a line in the respective csv file
    if (neuron_probe_count > 0)
    {
        neuron_trace_file << "\n";
        neuron_trace_file.flush();
    }
}

void sanafe::SpikingChip::sim_trace_record_perf(
        std::ostream &perf_trace_file, const Timestep &ts)
{
    perf_trace_file << ts.timestep << ",";
    // Start with the mandatory counters and traces
    perf_trace_file << ts.neurons_fired << ",";
    perf_trace_file << ts.neurons_updated << ",";
    perf_trace_file << ts.packets_sent << ",";
    perf_trace_file << ts.total_hops << ",";
    perf_trace_file << ts.spike_count << ",";
    perf_trace_file << std::scientific << ts.sim_time << ",";
    perf_trace_file << std::scientific << ts.synapse_energy << ",";
    perf_trace_file << std::scientific << ts.dendrite_energy << ",";
    perf_trace_file << std::scientific << ts.soma_energy << ",";
    perf_trace_file << std::scientific << ts.network_energy << ",";
    perf_trace_file << std::scientific << ts.sync_energy << ",";
    perf_trace_file << std::scientific << ts.total_energy;
    // Finish with the optional traces, which can be enabled or disabled per
    //  tile, core, or pipeline h/w unit
    if (!optional_trace_sources.has_value())
    {
        std::map<std::string, const double *> sources;
        for (const Tile &t : tiles)
        {
            if (t.log_energy)
            {
                sources[t.name + ".energy"] = &t.energy;
            }
            for (const Core &c : t.cores)
            {
                if (c.log_energy)
                {
                    sources[t.name + "." + c.name + ".energy"] = &c.energy;
                }
                for (const auto &hw : c.pipeline_hw)
                {
                    if (hw->log_energy)
                    {
                        sources[t.name + "." + c.name + "." + hw->name +
                                ".energy"] = &hw->energy;
                    }
                    if (hw->log_latency)
                    {
                        sources[t.name + "." + c.name + "." + hw->name +
                                ".latency"] = &hw->latency;
                    }
                }
            }
        }
        optional_trace_sources.emplace(sources.begin(), sources.end());
    }
    for (const auto &[name, source] : optional_trace_sources.value())
    {
        perf_trace_file << "," << std::scientific << *source;
    }
    perf_trace_file << "\n";
    perf_trace_file.flush();
}

void sanafe::sim_trace_record_message(
        std::ostream &message_trace_file, const Message &m)
{
    assert(message_trace_file.good());
    message_trace_file << m.timestep << ",";
    message_trace_file << m.mid << ",";
    message_trace_file << m.src_neuron_group_id << ".";
    message_trace_file << m.src_neuron_offset << ",";
    message_trace_file << m.src_tile_id << "." << m.src_core_offset << ",";

    if (m.placeholder)
    {
        message_trace_file << "x.x,";
    }
    else
    {
        message_trace_file << m.dest_tile_id << ".";
        message_trace_file << m.dest_core_offset << ",";
    }

    message_trace_file << m.hops << ",";
    message_trace_file << m.spikes << ",";
    message_trace_file << m.sent_timestamp << ",";
    message_trace_file << m.received_timestamp << ",";
    message_trace_file << m.processed_timestamp << ",";
    message_trace_file << m.generation_delay << ",";
    message_trace_file << m.processing_delay << ",";
    message_trace_file << m.network_delay << ",";
    message_trace_file << m.blocking_delay << ",";
    message_trace_file << m.min_hop_delay << ",";
    message_trace_file << m.messages_along_route;
    message_trace_file << "\n";
}

std::vector<sanafe::NeuronAddress> sanafe::SpikingChip::get_spikes() const
{
    std::vector<NeuronAddress> spikes;

    for (const auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (const MappedNeuron &neuron : group_neurons)
        {
            const NeuronAddress address{
                    neuron.parent_group_name, neuron.offset};
            if (neuron.log_spikes && (neuron.status == sanafe::fired))
            {
                spikes.emplace_back(address);
            }
        }
    }

    return spikes;
}

std::vector<double> sanafe::SpikingChip::get_potentials() const
{
    // Return current traces for all mapped neurons, for the current timestep
    std::vector<double> potentials;

    for (const auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (const MappedNeuron &neuron : group_neurons)
        {
            // For now, neuron membrane potential is a special required case
            if (neuron.log_potential)
            {
                potentials.emplace_back(neuron.soma_hw->get_potential(
                        neuron.mapped_soma_hw_address));
            }
        }
    }

    return potentials;
}

std::map<std::string, std::vector<double>>
sanafe::SpikingChip::get_traces() const
{
    // Return current traces for all mapped neurons, for the current timestep
    std::map<std::string, std::vector<double>> timestep_traces;

    for (const auto &[group_name, group_neurons] : mapped_neuron_groups)
    {
        for (const MappedNeuron &neuron : group_neurons)
        {
            auto neuron_traces = neuron.dendrite_hw->get_neuron_traces(
                    neuron.mapped_dendrite_hw_address);
            neuron_traces.merge(neuron.soma_hw->get_neuron_traces(
                    neuron.mapped_soma_hw_address));
            for (const auto &[trace_name, trace_value] : neuron_traces)
            {
                timestep_traces[trace_name].emplace_back(trace_value);
            }
        }
    }

    return timestep_traces;
}

sanafe::TimingModel sanafe::parse_timing_model(
        const std::string_view &timing_model_str)
{
    sanafe::TimingModel timing_model{
            sanafe::TimingModel::timing_model_detailed};

    if (timing_model_str == "simple")
    {
        timing_model = sanafe::timing_model_simple;
    }
    else if (timing_model_str == "detailed")
    {
        timing_model = sanafe::timing_model_detailed;
    }
    else if (timing_model_str == "cycle")
    {
        timing_model = sanafe::timing_model_cycle_accurate;
    }
    else
    {
        const std::string error = "Timing model '" +
                std::string(timing_model_str) +
                "' not recognized; use 'simple', 'detailed' or 'cycle'.";
        INFO("Error: %s\n", error.c_str());
        throw std::invalid_argument(error);
    }

    return timing_model;
}
