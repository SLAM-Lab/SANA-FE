// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
// core.hpp
#ifndef CORE_HEADER_INCLUDED_
#define CORE_HEADER_INCLUDED_

#include <cstddef>
#include <functional>
#include <list>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

#include "arch.hpp"
#include "fwd.hpp"
#include "mapped.hpp"
#include "message.hpp"
#include "pipeline.hpp"

namespace sanafe
{
struct AxonInModel
{
    // List of all neuron connections to send spikes to
    std::vector<uint32_t> synapse_addresses;
    Message *message{nullptr};
    int spikes_received{0};
    int active_synapses{0};
};

struct AxonOutModel
{
    size_t dest_axon_id{};
    size_t dest_tile_id{};
    size_t dest_core_offset{};
    size_t src_neuron_offset{};
};

class AxonInUnit
{
public:
    std::string name;
    long int spike_messages_in{0L};
    double energy{0.0};
    double latency{0.0};
    double energy_spike_message;
    double latency_spike_message;

    explicit AxonInUnit(const AxonInConfiguration &config);
};

class AxonOutUnit
{
public:
    // The axon output points to a number of axons, stored at the
    //  post-synaptic core. A neuron can point to a number of these
    std::string name;
    long int packets_out{0L};
    double energy{0.0};
    double latency{0.0};
    double energy_access;
    double latency_access;

    explicit AxonOutUnit(const AxonOutConfiguration &config);
};

class Core
{
public:
    std::vector<AxonInUnit> axon_in_hw;
    std::vector<std::shared_ptr<PipelineUnit>> pipeline_hw;
    std::vector<AxonOutUnit> axon_out_hw;

    // Store a subset of pipeline hw that is currently in use by the
    //  mapped application. This is an optimization that improves performance
    //  when there are a large number of h/w units e.g., circuits, and avoids
    //  us making redundant updates
    std::vector<std::reference_wrapper<PipelineUnit>> pipeline_hw_in_use;

    std::vector<std::reference_wrapper<Message>> messages_in;
    std::vector<AxonInModel> axons_in;
    std::vector<MappedNeuron> neurons;
    std::vector<MappedConnection *> connections_in;
    // During mapping, we track which connections are forced to update so we
    //  can efficiently process these every time-step
    std::vector<MappedConnection *> forced_synapse_updates;
    std::vector<AxonOutModel> axons_out;
    // Pipeline results stored between stages. Results for spikes (before
    //  the dendrite reduces them) go in the message buffer, identified by
    //  axon_id/synapse_id. Results after that go in the neuron buffer, one per
    //  neuron. The time-step buffer is the position between the two halves of
    //  each time-step, and whichever buffer is used there is kept until the
    //  next update
    std::vector<PipelineResult> message_buffer;
    std::vector<PipelineResult> neuron_buffer;

    std::unordered_set<size_t> fan_out;
    std::unordered_set<size_t> fan_in;

    std::list<BufferPosition> neuron_processing_units;
    std::list<BufferPosition> message_processing_units;
    CorePipelineConfiguration pipeline_config{};
    std::string name;
    double energy{0.0};
    double next_message_generation_delay{0.0};
    size_t id;
    size_t offset;
    size_t parent_tile_id;
    size_t neurons_mapped{0UL};
    int message_count{0};
    bool log_energy{false};

    explicit Core(const CoreConfiguration &config);
    Core(const Core &copy) = delete;
    Core &operator=(const Core &other) = delete;
    Core(Core &&other) = default;
    Core &operator=(Core &&other) = default;
    ~Core() = default;
    void map_neuron(const Neuron &n, size_t neuron_id);
    void map_connection(const Connection &con, MappedNeuron &pre_neuron, MappedNeuron &post_neuron, std::string synapse_hw_name);
    AxonInUnit &create_axon_in(const AxonInConfiguration &config);
    PipelineUnit &create_pipeline_unit(const PipelineUnitConfiguration &config);
    AxonOutUnit &create_axon_out(const AxonOutConfiguration &config);
    void update_hw_in_use();
    [[nodiscard]] size_t get_id() const { return id; }
    [[nodiscard]] size_t get_offset() const { return offset; }
    [[nodiscard]] std::string info() const noexcept;

private:
    // The most recent successful get_hw() lookup and its result
    struct HwLookupCache
    {
        std::string name;
        PipelineUnit *unit{nullptr};
        bool is_synapse{false};
        bool is_dendrite{false};
        bool is_soma{false};
    } last_hw_lookup;
    PipelineUnit *get_hw(const std::string &hw_name, bool is_synapse, bool is_dendrite, bool is_soma);
    PipelineUnit *get_synapse_hw(const std::string &synapse_hw_name);
    PipelineUnit *get_dendrite_hw(const std::string &dendrite_hw_name);
    PipelineUnit *get_soma_hw(const std::string &soma_hw_name);
    static std::string print_hw_not_found(const std::string &hw_name, const std::vector<std::string> &hw_candidates, const bool is_synapse, const bool is_dendrite, const bool is_soma);
};

}

#endif