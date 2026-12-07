// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
// chip.hpp - Neuromorphic simulator kernel
//
// Time-step based simulation, based on loop:
// 1) seed any input spikes
// 2) route spikes
// 3) update neurons and check firing
#ifndef CHIP_HEADER_INCLUDED_
#define CHIP_HEADER_INCLUDED_

#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <list>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "arch.hpp"
#include "core.hpp"
#include "fwd.hpp"
#include "pipeline.hpp"
#include "tile.hpp"

namespace sanafe
{

constexpr long int default_heartbeat_timesteps = 1000L;

enum TimingModel : uint8_t
{
    timing_model_simple, // analytical model
    timing_model_detailed, // semi-analytical model
    timing_model_cycle_accurate, // Booksim2 simulator
};

struct TraceFlags
{
    bool record_spikes{false};
    bool record_potentials{false};
    bool record_neuron_state{false};
    bool record_perf{false};
    bool record_messages{false};
};

// Timestep synchronization messages sent and received by one core, per step
struct SyncActivity
{
    size_t messages_sent{0UL};
    size_t messages_received{0UL};
};

class SpikingChip
{
public:
    std::vector<Tile> tiles;
    // Keep a reference to the different neuron groups mapped to the H/W
    std::map<std::string, std::vector<std::reference_wrapper<MappedNeuron>>> mapped_neuron_groups;

    explicit SpikingChip(const Architecture &arch);
    ~SpikingChip();
    // Flush and close any open trace files (also done by the destructor)
    void close_traces();
    // Do not allow copying
    SpikingChip(const SpikingChip &copy) = delete;
    SpikingChip(SpikingChip &&other) = delete;
    SpikingChip &operator=(const SpikingChip &copy) = delete;
    SpikingChip &operator=(SpikingChip &&other) = delete;
    RunData sim(long int timesteps = 1, TimingModel timing_model = timing_model_detailed, int scheduler_thread_count = 1, TraceFlags trace_flags = TraceFlags(), const std::string &output_dir = "", bool force_sync_barrier = true);
    void step(Scheduler &scheduler, bool force_sync = true);
    [[nodiscard]] static double sim_calculate_sync_cost(const SyncActivity &activity, const SyncMetrics &costs);
    void load(const SpikingNetwork &net, bool overwrite = true);
    void reset();
    void flush_timestep_data(RunData &rd, Scheduler &scheduler);
    void retire_timestep(const Timestep &ts);

    void set_heartbeat(long int timesteps)
    {
        if (timesteps <= 0L)
        {
            throw std::invalid_argument("Heartbeat timesteps must be > 0");
        }
        heartbeat = timesteps;
    }
    double get_power() const noexcept;
    std::vector<NeuronAddress> get_spikes() const;
    std::vector<double> get_potentials() const;
    std::map<std::string, std::vector<double>> get_traces() const;
    long int get_total_timesteps() const noexcept { return total_timesteps; }
    static void update_run_data(RunData &rd, const Timestep &ts);
    std::map<std::string, double> sim_trace_get_optional_traces();
    [[nodiscard]] SyncActivity sync_activity(const Core &core) const;
    // Sorted list of enabled (optional) perf traces
    std::optional<std::vector<std::pair<std::string, const double *>>> optional_trace_sources;

    static void sim_trace_write_spike_header(std::ostream &spike_trace_file);
    void sim_trace_write_potential_header(std::ostream &potential_trace_file);
    void sim_trace_write_neuron_trace_header(std::ostream &neuron_trace_file);
    void sim_trace_write_perf_header(std::ostream &perf_trace_file);
    static void sim_trace_write_message_header(std::ostream &message_trace_file);

    void sim_trace_record_spikes(std::ostream &spike_trace_file, long int timesteps);
    void sim_trace_record_potentials(std::ostream &potential_trace_file, long int timestep);
    void sim_trace_record_neuron_traces(std::ostream &neuron_trace_file, long int timestep);
    void sim_trace_record_perf(std::ostream &perf_trace_file, const Timestep &ts);
    void sim_output_run_summary(const std::filesystem::path &output_dir, const RunData &run_data) const;

    std::vector<std::reference_wrapper<Core>> cores();
    double latency_timestep_fixed{0.0};
    double energy_timestep_fixed{0.0};
    SyncMetrics energy_sync{};
    SyncMetrics latency_sync{};
    SyncProtocol sync_protocol{SyncProtocol::sync_barrier};

    size_t core_count{0UL};
    size_t mapped_cores{0UL};
    size_t mapped_tiles{0UL};
    size_t max_cores_per_tile{0UL};
    size_t noc_width_in_tiles{1UL};
    size_t noc_height_in_tiles{1UL};
    size_t noc_buffer_size{1UL};
    size_t max_steps_async{1UL};

private:
    using TimePoint = std::chrono::steady_clock::time_point;
    struct SimTimings
    {
        TimePoint setup_start_tm{TimePoint::min()};
        TimePoint setup_end_tm{TimePoint::min()};
        TimePoint neuron_processing_start_tm{TimePoint::min()};
        TimePoint neuron_processing_end_tm{TimePoint::min()};
        TimePoint message_processing_start_tm{TimePoint::min()};
        TimePoint message_processing_end_tm{TimePoint::min()};
        TimePoint energy_calculation_start_tm{TimePoint::min()};
        TimePoint energy_calculation_end_tm{TimePoint::min()};
        TimePoint scheduler_start_tm{TimePoint::min()};
        TimePoint scheduler_end_tm{TimePoint::min()};
    };

    std::shared_ptr<BookSimConfig> booksim_config;
    std::atomic<long int> total_messages_sent{0L};
    size_t total_neurons_mapped{0UL};
    long int total_neurons_updated{0L};
    long int total_neurons_fired{0L};
    long int total_timesteps{0L};
    long int total_spikes{0L};
    long int heartbeat{default_heartbeat_timesteps};
    double total_sim_time{0.0};
    double total_energy{0.0};
    double synapse_energy{0.0};
    double dendrite_energy{0.0};
    double soma_energy{0.0};
    double network_energy{0.0};
    double sync_energy{0.0};

    // Performance and other misc tracking
    static std::atomic<int> chip_count;
    double setup_wall{0.0};
    double neuron_processing_wall{0.0};
    double message_processing_wall{0.0};
    double energy_stats_wall{0.0};
    double scheduler_wall{0.0};

    // Filestreams
    std::ofstream spike_trace;
    std::ofstream potential_trace;
    std::ofstream neuron_trace;
    std::ofstream message_trace;
    std::ofstream perf_trace;

    // Private helper routines
    //
    // Sanity checks
    void validate_sync_costs();

    // Chip SNN programming and clearing
    void clear_hw();
    void map_neurons(const SpikingNetwork &net);
    void map_connections(const SpikingNetwork &net);
    static std::string get_synapse_hw_name(const SpikingNetwork &net, const Connection &con);
    void record_hw_in_use();
    void track_forced_updates();
    void map_axons();
    void track_mapped_neurons();
    void track_mapped_tiles_and_cores() noexcept;

    // Energy and latency measurements
    void sim_reset_measurements();
    TimestepHandle sim_hw_timestep(long int timestep, Scheduler &scheduler, bool force_sync);
    void sim_timestep_sync(Scheduler &scheduler) const;
    void sim_update_ts_counters(Timestep &ts);
    static double sim_estimate_network_costs(const Tile &src, Tile &dest);
    void sim_calculate_ts_energy(Timestep &ts);
    double sim_calculate_tile_energy(Timestep &ts, Tile &tile) const;
    double sim_calculate_core_energy(Timestep &ts, Core &core) const;
    void sim_update_total_energy_and_counts(const Timestep &ts);
    void update_simulator_timings(const SimTimings &timings);

    // Misc outputting and formatting
    void sim_format_run_summary(std::ostream &out, const RunData &run_data) const;
    void sim_print_axon_summary() const noexcept;

    // Axon allocation
    static void sim_create_neuron_axons(MappedNeuron &pre_neuron);
    static void sim_allocate_axon(MappedNeuron &pre_neuron, Core &post_core);
    static void sim_add_connection_to_axon(MappedConnection &con, Core &post_core);
    static std::vector<Core *> sim_get_post_synaptic_cores(const MappedNeuron &neuron);

    // Essential time-step loop and pipeline modeling
    void process_neurons(Timestep &ts);
    void process_messages(Timestep &ts);
    void forced_updates(const Timestep &ts);
    void receive_message(Message &m);
    static void process_message(Timestep &ts, Core &core, size_t stage, bool receiving);
    static void process_neuron(Timestep &ts, Core &core, size_t stage, size_t first_neuron_processing_stage, std::vector<double> &neuron_latencies);
    static void buffer_synapse_results(Core &core);
    static void axon_lookups(Core &core);
    static PipelineResult process_unit(PipelineUnit &unit, Timestep &ts, MappedNeuron &n, std::optional<MappedConnection *> con, const PipelineResult &input);
    static double pipeline_process_axon_in(Core &core, const Message &m);
    PipelineResult pipeline_process_axon_out(Timestep &ts, MappedNeuron &n);

    // Spike/potential/message traces
    void sim_open_traces(const TraceFlags trace_flags, const std::string &output_dir);
    void sim_sort_and_record_messages(const Timestep &ts);
    std::ofstream sim_trace_open_perf_trace(const std::filesystem::path &out_dir);
    static std::ofstream sim_trace_open_spike_trace(const std::filesystem::path &out_dir);
    std::ofstream sim_trace_open_potential_trace(const std::filesystem::path &out_dir);
    std::ofstream sim_trace_open_neuron_trace(const std::filesystem::path &out_dir);
    static std::ofstream sim_trace_open_message_trace(const std::filesystem::path &out_dir);
};

void sim_trace_record_message(std::ostream &message_trace_file, const Message &m);
TimingModel parse_timing_model(const std::string_view &timing_model_str);

struct RunData
{
    double wall_time{0.0};
    long int spikes{0L};
    long int packets_sent{0L};
    long int neurons_updated{0L};
    long int neurons_fired{0L};
    long int timestep_start;
    long int timesteps_executed{0L};

    double total_energy{0.0};
    double synapse_energy{0.0};
    double dendrite_energy{0.0};
    double soma_energy{0.0};
    double network_energy{0.0};
    double sync_energy{0.0};
    double sim_time{0.0};

    explicit RunData(long int start);
};
}

#endif
