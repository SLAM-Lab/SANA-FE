// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
// arch.hpp
//
//  Classes to specify different neuromorphic (spiking) architectures.
//  In SANA-FE, an architecture is a represented as a hierarchy of different
//  hardware tiles, cores, and spike pipeline hardware units. Within a
//  neuromorphic chip, cores share some network resources (tiles) and
//  communicate over a Network-on-Chip (NoC). An architecture contains one or
//  more network tiles, where each tile contains one or more cores. Each core
//  has a neuromorphic pipeline composed of a sequence of neural-inspired
//  hardware units: implementing synaptic, dendritic and somatic models. SANA-FE
//  uses these classes to represent an abstract architecture. The Architecture
//  TileConfiguration, and CoreConfiguration classes are later used by SANA-FE
//  to construct a SpikingChip, which is a simulation of the realized hardware.
//  One Architecture can later be used to define multiple SpikingChip
//  simulations.

#ifndef ARCH_HEADER_INCLUDED_
#define ARCH_HEADER_INCLUDED_

#include <cstdint>
#include <cstring>
#include <filesystem> // For std::filesystem::path
#include <functional> // For std::reference_wrapper
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <unordered_map>
#include <vector>

#include "attribute.hpp"
#include "fwd.hpp"
#include "utils.hpp"

namespace sanafe
{

enum BufferPosition : uint8_t
{
    buffer_before_synapse_unit = 0U,
    buffer_inside_synapse_unit = 1U,
    buffer_before_dendrite_unit = 2U,
    buffer_inside_dendrite_unit = 3U,
    buffer_before_soma_unit = 4U,
    buffer_inside_soma_unit = 5U,
    buffer_before_axon_out_unit = 6U,
    buffer_positions = 7U,
};

// Barriers can be inserted into core pipelines, which temporarily buffer
//  intermediate inputs/outputs. Unlike the time-step buffer they do not carry
//  across time-steps, but force all messages or neurons to be processed before
//  going to the next unit. By default, a pipeline has no additional barriers.
enum PipelineBarrier : uint8_t
{
    barrier_before_synapse_unit = 0U,
    barrier_after_synapse_unit = 1U,
    barrier_before_dendrite_unit = 1U, // alias
    barrier_after_dendrite_unit = 2U,
    barrier_before_soma_unit = 2U, // alias
    barrier_after_soma_unit = 3U,
    barrier_before_axon_out_unit = 3U, // alias
};

struct ModelInfo
{
    std::map<std::string, ModelAttribute> model_attributes;
    std::optional<std::filesystem::path> plugin_library_path;
    std::string name;
    bool log_energy{false};
    bool log_latency{false};
    bool update_every_timestep{false};
};

enum NeuronResetModes : uint8_t
{
    neuron_no_reset = 0U,
    neuron_reset_soft = 1U,
    neuron_reset_hard = 2U,
    neuron_reset_saturate = 3U,
    neuron_reset_mode_count = 4U,
};

enum SyncProtocol : uint8_t
{
    sync_clock, // Regular clock with fixed period, e.g., TrueNorth
    sync_barrier, // Barrier sync per-timestep, e.g., used by Loihi 1&2
    sync_neuroscale, // NeuroScale's async protocol as described in []
};

// Synchronization costs in joules or seconds. The tile-count lookup supplies
// a chip-wide addition; endpoint fields describe local activity costs.
struct SyncMetrics
{
    // Chip-wide addition selected by mapped tile count, not multiplied by it.
    LookupTable<double> per_tile{{{0UL, 0.0}}};
    double per_sending_core{0.0};
    double per_receiving_core{0.0};
    double per_message_sent{0.0};
    double per_message_received{0.0};
};

class Architecture
{
public:
    std::vector<TileConfiguration> tiles;
    double latency_timestep_fixed{0.0};
    double energy_timestep_fixed{0.0};
    SyncMetrics energy_sync{};
    SyncMetrics latency_sync{};
    SyncProtocol sync_protocol{SyncProtocol::sync_barrier};
    std::string name;
    size_t core_count{0UL};
    size_t max_cores_per_tile{0UL};
    size_t noc_width_in_tiles{1UL};
    size_t noc_height_in_tiles{1UL};
    size_t noc_buffer_size{0UL};
    size_t max_steps_async{1UL};

    double timestep_delay{0.0};

    Architecture(std::string name, const NetworkOnChipConfiguration &noc);
    [[nodiscard]] std::vector<std::reference_wrapper<CoreConfiguration>> cores();
    TileConfiguration &create_tile(std::string tile_name, const TilePowerMetrics &power_metrics);
    CoreConfiguration &create_core(std::string core_name, size_t parent_tile_id, const CorePipelineConfiguration &pipeline_config);
    [[nodiscard]] std::string info() const noexcept;

private:
    [[nodiscard]] std::pair<size_t, size_t> calculate_tile_coordinates(size_t tile_id) const;
};

Architecture load_arch(const std::filesystem::path &path);

struct NetworkOnChipConfiguration
{
    double latency_timestep_fixed{0.0};
    double energy_timestep_fixed{0.0};
    SyncMetrics energy_sync{};
    SyncMetrics latency_sync{};
    SyncProtocol sync_protocol{SyncProtocol::sync_barrier};
    size_t width_in_tiles{1UL};
    size_t height_in_tiles{1UL};
    size_t link_buffer_size{0UL};
    size_t max_steps_async{1UL};

    double timestep_delay{0.0};
};

struct TilePowerMetrics
{
    double energy_north_hop{0.0};
    double latency_north_hop{0.0};
    double energy_east_hop{0.0};
    double latency_east_hop{0.0};
    double energy_south_hop{0.0};
    double latency_south_hop{0.0};
    double energy_west_hop{0.0};
    double latency_west_hop{0.0};
    bool log_energy{false};
};

struct TileConfiguration
{
    std::vector<CoreConfiguration> cores;
    TilePowerMetrics power_metrics{};
    std::string name;
    size_t id{};
    size_t x{};
    size_t y{};

    TileConfiguration(std::string tile_name, size_t id,
            const TilePowerMetrics &metrics);
};

constexpr size_t default_max_neurons = 1024; // The same as Loihi 1
struct CorePipelineConfiguration
{
    BufferPosition buffer_position{buffer_before_soma_unit};
    size_t max_neurons_supported{default_max_neurons};
    bool log_energy{false};
    std::set<PipelineBarrier> barriers{};
};

struct CoreAddress
{
    size_t parent_tile_id{};
    size_t offset_within_tile{};
    size_t id{};
};

struct CoreConfiguration
{
    CorePipelineConfiguration pipeline{};
    std::string name;
    CoreAddress address{};

    std::vector<AxonInConfiguration> axon_in;
    std::vector<PipelineUnitConfiguration> pipeline_hw;
    std::vector<AxonOutConfiguration> axon_out;
    // Reverse h/w unit name to index lookup
    std::unordered_map<std::string, size_t> pipeline_hw_index;

    AxonInConfiguration &create_axon_in(std::string axon_name, const AxonInPowerMetrics &power_metrics);
    PipelineUnitConfiguration &create_hardware_unit(std::string unit_name, const ModelInfo &model_details);
    AxonOutConfiguration &create_axon_out(std::string axon_name, const AxonOutPowerMetrics &power_metrics);

    CoreConfiguration(std::string name, const CoreAddress &address, CorePipelineConfiguration pipeline);
};

struct AxonInPowerMetrics
{
    double energy_message_in{0.0};
    double latency_message_in{0.0};
};

struct AxonInConfiguration
{
    AxonInPowerMetrics metrics{};
    std::string name;
    AxonInConfiguration(const AxonInPowerMetrics &metrics, std::string name) : metrics(metrics), name(std::move(name)) {}
};

struct PipelineUnitConfiguration
{
    ModelInfo model_info{};
    std::string name;
    size_t tile_id{};
    size_t core_offset{};
    size_t core_id{};
    bool implements_synapse{false};
    bool implements_dendrite{false};
    bool implements_soma{false};

    PipelineUnitConfiguration(ModelInfo &&model_info, std::string &&name) : model_info(std::move(model_info)), name(std::move(name)) {}
    PipelineUnitConfiguration(const ModelInfo &model_info, const std::string &name) : model_info(model_info), name(name) {}
};

struct AxonOutPowerMetrics
{
    double energy_message_out{0.0};
    double latency_message_out{0.0};
};

struct AxonOutConfiguration
{
    AxonOutPowerMetrics metrics{};
    std::string name;
    AxonOutConfiguration(AxonOutPowerMetrics metrics, std::string name) : metrics(metrics), name(std::move(name)) {}
};
}

#endif
