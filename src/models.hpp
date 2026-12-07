// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
// models.hpp
#ifndef MODELS_HEADER_INCLUDED_
#define MODELS_HEADER_INCLUDED_

#include <cstddef>
#include <cstdint>
#include <fstream>
#include <map>
#include <memory> // For shared_ptr<T>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "arch.hpp"
#include "fwd.hpp"
#include "pipeline.hpp"

namespace sanafe
{
constexpr int default_weight_bits = 8; // Based on real-world H/W e.g., Loihi
constexpr int loihi_max_compartments{1024};
constexpr int neuroscale_max_compartments{1024}; // ? what is this?

class CurrentBasedSynapseModel : public SynapseUnit
{
public:
    CurrentBasedSynapseModel() { register_attributes(current_based_synapse_attributes); }
    CurrentBasedSynapseModel(const CurrentBasedSynapseModel &copy) = default;
    CurrentBasedSynapseModel(CurrentBasedSynapseModel &&other) = default;
    ~CurrentBasedSynapseModel() override = default;
    CurrentBasedSynapseModel &operator=(const CurrentBasedSynapseModel &other) = delete;
    CurrentBasedSynapseModel &operator=(CurrentBasedSynapseModel &&other) = delete;

    PipelineResult update(size_t synapse_address, bool read, long int simulation_time) override;
    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_edge(size_t synapse_address, const std::string &attribute_name, const ModelAttribute &param) override;
    void reset() override;
    void clear() override { weights.clear(); }
    static inline const std::unordered_map<std::string, std::string> current_based_synapse_attributes{
        {"weight", "(float) Synaptic weight associated with connection."},
        {"w", "(float) Synaptic weight associated with connection."}
    };

private:
    std::vector<double> weights;
    double min_synaptic_resolution{0.0};
    int weight_bits{default_weight_bits};
};

// NeuroScale's synapse unit. Each step it scans every input axon up to the
//  highest axon id seen so far, whether or not that axon spiked, and then reads
//  the synapse table for every spike. The scan cost is therefore dynamic: it
//  grows when an axon with a higher id than any before spikes. Every step costs
//  one scan slot per id up to the high-water mark of earlier steps
//  (begin_timestep), plus one slot for each id the mark rises by (update). Axon
//  ids come from the synapses' "axon" edge attribute (the chip flow's
//  numbering); without it a source's id is its rank by neuron id on the core.
//  Since the framework forbids a model simulating latency while a default
//  per-spike latency is set, this model charges both (latency_process_spike
//  must not be set in the architecture).
class NeuroScaleSynapseModel : public CurrentBasedSynapseModel
{
public:
    NeuroScaleSynapseModel() { register_attributes(neuroscale_synapse_attributes); }
    PipelineResult update(size_t synapse_address, bool read, long int simulation_time) override;
    PipelineResult begin_timestep(long int timestep) override;
    void set_attribute_hw(const std::string &attribute_name, const ModelAttribute &param) override;
    void track_connection(size_t synapse_address,
            const MappedConnection &connection) override;
    void set_attribute_edge(size_t synapse_address, const std::string &attribute_name, const ModelAttribute &param) override;
    void reset() override;
    static inline const std::unordered_map<std::string, std::string> neuroscale_synapse_attributes{
            {"axon",
                    "(int) Input axon id of the synapse's source on this core (the scan runs up to the highest id seen)."},
            {"energy_read_synapse",
                    "(float) Energy for one synapse table read (J)."},
            {"latency_read_synapse",
                    "(float) Latency for one synapse table read (s)."},
            {"energy_scan_axon",
                    "(float) Per-step energy for scanning one input axon (J)."},
            {"latency_scan_axon",
                    "(float) Per-step latency for scanning one input axon (s)."},
    };

private:
    std::vector<size_t> axon_of_synapse;
    size_t generate_default_axon_ids(size_t src_neuron_id);
    std::vector<long int> axon_id;
    std::vector<size_t> neuron_ids;
    bool neuron_ids_sorted{true};
    size_t scanned_axons{0};
    double energy_read_synapse{0.0};
    double latency_read_synapse{0.0};
    double energy_scan_axon{0.0};
    double latency_scan_axon{0.0};
};

class AccumulatorModel : public DendriteUnit
{
public:
    AccumulatorModel()
            : accumulated_charges(loihi_max_compartments, std::nullopt)
            , next_charges(loihi_max_compartments, 0.0)
            , timesteps_simulated(loihi_max_compartments, 0UL)

    {
        register_attributes(accumulator_attributes);
    }
    AccumulatorModel(const AccumulatorModel &copy) = default;
    AccumulatorModel(AccumulatorModel &&other) = default;
    ~AccumulatorModel() override = default;
    AccumulatorModel &operator=(const AccumulatorModel &other) = delete;
    AccumulatorModel &operator=(AccumulatorModel &&other) = delete;

    PipelineResult update(size_t neuron_address, std::optional<double> current, std::optional<size_t> synapse_address, long int simulation_time) override;
    void reset() override
    {
        accumulated_charges.assign(accumulated_charges.size(), std::nullopt);
        timesteps_simulated.assign(timesteps_simulated.size(), 0L);
        next_charges.assign(next_charges.size(), 0.0);
    }
    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t /*neuron_address*/, const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_edge(size_t /*synapse_address*/, const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    // Technically soma attributes, but due to common usage, suppress warnings
    //  for these in the dendrite H/W too
    static inline const std::set<std::string> accumulator_attributes{
            "reset_mode",
            "reverse_reset_mode",
            "reset",
            "reverse_reset",
            "bias",
            "threshold",
            "reverse_threshold",
            "leak_decay",
            "noise",
            "weight",
            "w",
            "latency",
    };

private:
    std::vector<std::optional<double>> accumulated_charges;
    std::vector<double> next_charges; // Only used when holding the buffer
    std::vector<long int> timesteps_simulated;
};

class AccumulatorWithDelayModel : public DendriteUnit
{
public:
    AccumulatorWithDelayModel()
            : accumulated_charges(loihi_max_compartments, std::nullopt)
            , timesteps_simulated(loihi_max_compartments, 0UL)
    {
        next_accumulated_charges.resize(max_delay + 1UL);
        for (auto &accumulator : next_accumulated_charges)
        {
            accumulator = std::vector<std::optional<double>>(loihi_max_compartments, std::nullopt);
        }
        register_attributes(accumulator_attributes);
    }
    AccumulatorWithDelayModel(const AccumulatorWithDelayModel &copy) = default;
    AccumulatorWithDelayModel(AccumulatorWithDelayModel &&other) = default;
    ~AccumulatorWithDelayModel() override = default;
    AccumulatorWithDelayModel &operator=(const AccumulatorWithDelayModel &other) = delete;
    AccumulatorWithDelayModel &operator=(AccumulatorWithDelayModel &&other) = delete;

    PipelineResult update(size_t neuron_address, std::optional<double> current, std::optional<size_t> synapse_address, long int simulation_time) override;
    void reset() override
    {
        accumulated_charges.assign(accumulated_charges.size(), std::nullopt);
        timesteps_simulated.assign(timesteps_simulated.size(), 0L);
        for (auto &accumulator : next_accumulated_charges)
        {
            accumulator.assign(accumulator.size(), std::nullopt);
        }
    }
    void clear() override
    {
        reset();
        delays.clear();
    }
    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t /*neuron_address*/, const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_edge(size_t synapse_address, const std::string &attribute_name, const ModelAttribute &param) override;
    void track_connection(size_t synapse_address,
            const MappedConnection &connection) override;

    static inline const std::set<std::string> accumulator_attributes{
            "reset_mode",
            "reverse_reset_mode",
            "reset",
            "reverse_reset",
            "bias",
            "threshold",
            "reverse_threshold",
            "leak_decay",
            "noise",
            "weight",
            "w",
            "latency",
            "delay",
            "d",
    };

private:
    // Technically soma attributes, but due to common usage, suppress warnings
    //  for these in the dendrite H/W too
    const size_t max_delay{5UL};
    std::vector<std::optional<double>> accumulated_charges;
    std::vector<std::vector<std::optional<double>>> next_accumulated_charges;
    std::vector<long int> timesteps_simulated;
    std::vector<size_t> delays;
};

class MultiTapModel1D : public DendriteUnit
{
public:
    MultiTapModel1D()
    {
        register_attributes(multitap_attributes);
        max_neurons = 1UL;
    }
    MultiTapModel1D(const MultiTapModel1D &copy) = default;
    MultiTapModel1D(MultiTapModel1D &&other) = default;
    ~MultiTapModel1D() override = default;
    MultiTapModel1D &operator=(const MultiTapModel1D &other) = delete;
    MultiTapModel1D &operator=(MultiTapModel1D &&other) = delete;

    PipelineResult update(size_t neuron_address, std::optional<double> current, std::optional<size_t> synapse_address, long int simulation_time) override;
    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    void set_attribute_edge(size_t synapse_address, const std::string &attribute_name, const ModelAttribute &param) override;
    void reset() override;
    void clear() override { reset(); synapse_to_tap.clear(); }
    static inline const std::unordered_map<std::string, std::string> multitap_attributes{
            {"taps", "(int) Number of N dendritic 'taps' or compartments."},
            {"time_constants", "(list[float]) List of RC line time constants, one per tap."},
            {"space_constants", "(list[float]) List of RC line space constants, N-1 in total."},
            {"tap", "(int) Edge attribute: the tap a connection's current is added to."},
    };

private:
    // Modeling a 1D dendrite with taps
    std::vector<double> tap_voltages{std::vector<double>(1, 0.0)};
    std::vector<double> next_voltages{std::vector<double>(1, 0.0)};
    // (tap, current) inputs waiting for the next time-step, only used when
    //  holding the buffer
    std::vector<std::pair<size_t, double>> buffered_inputs;
    std::vector<double> space_constants{std::vector<double>(0)};
    std::vector<double> time_constants{std::vector<double>(1, 0.0)};
    std::vector<int> synapse_to_tap;
    long int timesteps_simulated{0L};

    void calculate_next_state();
    void input_current(double current, std::optional<size_t> synapse_address);
    void print_taps();
};

class LoihiLifModel : public SomaUnit
{
public:
    LoihiLifModel() { register_attributes(loihi_lif_attributes); }
    LoihiLifModel(const LoihiLifModel &copy) = delete;
    LoihiLifModel(LoihiLifModel &&other) = delete;
    ~LoihiLifModel() override = default;
    LoihiLifModel &operator=(const LoihiLifModel &other) = delete;
    LoihiLifModel &operator=(LoihiLifModel &&other) = delete;

    void set_attribute_hw(const std::string &attribute_name, const ModelAttribute &param) override;
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    void clear() override
    {
        compartments.assign(loihi_max_compartments, LoihiCompartment{});
    }
    double get_potential(const size_t neuron_address) override
    {
        return compartments[neuron_address].potential;
    }
    std::map<std::string, double> get_neuron_traces(size_t neuron_address) override;
    std::uniform_real_distribution<double> uniform_distribution{0.0, 1.0}; // TODO: hack
    std::mt19937 gen{1}; // TODO: hack

    struct LoihiCompartment
    {
        double bias{0.0};
        std::vector<double> biases;
        bool force_update_every_timestep{false};
        double input_current{0.0};
        double input_decay{0.0};
        double leak_decay{1.0};
        bool log_current{false};
        double potential{0.0};
        int refractory_delay{0};
        int refractory_count{0};
        double reset{0.0};
        int reset_mode{neuron_reset_hard};
        double reverse_reset{0.0};
        int reverse_reset_mode{neuron_no_reset};
        double reverse_threshold{0.0};
        double threshold{0.0};
        long int timesteps_simulated{0L};
    };

    enum NoiseType : uint8_t
    {
        noise_none = 0U,
        noise_file_stream = 1U,
    };

    static inline const std::unordered_map<std::string, std::string> loihi_lif_attributes{
            {"bias", "Bias current applied every step: v[t+1] = bias + v[t]*leak_decay + u[t]"},
            {"force_update", "(bool) Force soma to update every step, regardless of inputs."},
            {"force_update_every_timestep", "(bool) Force soma to update every step, regardless of inputs."},
            {"force_potential", ""},
            {"leak_decay", "(float) Decay term applied every step: v[t+1] = bias + v[t]*leak_decay + u[t]"},
            {"log_u", "(bool) Record input current (u) for Loihi soma."},
            {"input_decay", "(float) Decay factor applied to the input current each time-step."},
            {"potential", "(float) Initial membrane potential."},
            {"noise", "(str) Noise source. Only file-based noise stream supported"},
            {"noise_bits", "(int) The number of noise bits simulated."},
            {"refractory_delay", "(int) The number of refractory steps after a spike, default=0."},
            {"reset_mode", "(str) The type of reset to apply on spikes [none/soft/hard/saturate]. Default=hard"},
            {"reverse_reset_mode", "(str) The type of reset to apply on negative/reverse spikes [none/soft/hard/saturate]. Default=None"},
            {"reset", "(float) The potential to reset to after a spike. Default=0.0"},
            {"reverse_reset", "(float) The potential to reset to after a reverse spike."},
            {"reverse_threshold", "(float) Fires when V < reverse_threshold, then V <- f(reverse_reset_mode, reverse_reset)."},
            {"threshold", "(float) Fires when V > threshold, then V <- f(reset_mode, reset)."},
    };

private:

    std::vector<LoihiCompartment> compartments{loihi_max_compartments};
    NoiseType noise_type{noise_none};
    std::ifstream noise_stream;
    long int sign_mask{0x100}; // One more than the max noise bits (=8)
    long int random_mask{0x7f};
    int noise_bits{7};

    static void check_timestep(const LoihiCompartment &cx, const long int simulation_time);
    static void loihi_leak(LoihiCompartment &cx);
    static void loihi_quantize(LoihiCompartment &cx);
    static bool loihi_threshold_and_reset(LoihiCompartment &cx);

    double loihi_generate_noise();
    int loihi_read_noise_stream();
    void loihi_reset_noise_stream();
};

constexpr int truenorth_max_neurons{4096};
class TrueNorthModel : public SomaUnit
{
public:
    TrueNorthModel() { register_attributes(truenorth_attributes); }
    TrueNorthModel(const TrueNorthModel &copy) = default;
    TrueNorthModel(TrueNorthModel &&other) = default;
    ~TrueNorthModel() override = default;
    TrueNorthModel &operator=(const TrueNorthModel &other) = delete;
    TrueNorthModel &operator=(TrueNorthModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address,
            const std::string &attribute_name,
            const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address,
            std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    void clear() override
    {
        neurons.assign(truenorth_max_neurons, TrueNorthNeuron{});
    }
    double get_potential(const size_t neuron_address) override
    {
        return neurons[neuron_address].potential;
    }

    struct TrueNorthNeuron
    {
        bool force_update{false};
        unsigned int random_range_mask{0U};
        int reset_mode{neuron_reset_hard};
        int reverse_reset_mode{neuron_no_reset};
        bool leak_towards_zero{true};
        // int noise_type;
        double potential{0.0};
        double leak{0.0}; // Default is no leak (potential decay)
        double bias{0.0};
        double threshold{0.0};
        double reverse_threshold{0.0};
        double reset{0.0};
        double reverse_reset{0.0};
    };

    static inline const std::unordered_map<std::string, std::string> truenorth_attributes{
        {"reset", "(float) The potential to reset to after a spike. Default=0.0"},
        {"reverse_reset", "(float) The potential to reset to after a reverse spike."},
        {"reset_mode", "(str) The type of reset to apply on spikes [none/soft/hard/saturate]. Default=hard"},
        {"reverse_reset_mode", "(str) The type of reset to apply on negative/reverse spikes [none/soft/hard/saturate]. Default=None"},
        {"bias", "Additive bias current applied every step."},
        {"threshold", "(float) The potential at which a spike is triggered."},
        {"reverse_threshold", "(float) The potential at which a reverse spike is triggered."},
        {"leak", "(float) Subtractive leak term applied every step"},
        {"leak_towards_zero", "(bool) Leak towards zero if true, leak away otherwise."},
        {"random_mask", "(int) Positive mask to apply to randomly generated noise."},
        {"force_update", "(bool) Update the neuron every time-step."},
        {"force_update_every_timestep", "(bool) Update the neuron every time-step."},
    };

private:
    std::vector<TrueNorthNeuron> neurons{truenorth_max_neurons};
    std::mt19937 rng{1};

    static void truenorth_leak(TrueNorthNeuron &n);
    bool truenorth_threshold_and_reset(TrueNorthNeuron &n);
};

class InputModel : public SomaUnit
{
public:
    InputModel() : seed(++instance_counter)
    {
        register_attributes(input_attributes);
        max_neurons = 1UL; // Spike train and counters are per unit
    }
    InputModel(const InputModel &copy) = delete; // Because of random_device
    InputModel(InputModel &&other) = delete; // Because of random_device
    ~InputModel() override = default;
    InputModel &operator=(const InputModel &other) = delete;
    InputModel &operator=(InputModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override
    {
        send_spike = false;
        curr_spike = 0UL;
    }
    static inline const std::unordered_map<std::string, std::string> input_attributes{
        {"rate", "(float) Rate-based input encoding."},
        {"poisson", "(float) Randomized Poisson input encoding, i.e., random > poisson: spike, else no spike."},
        {"spikes", "(list[bool]) A per-time-step spike-train."},
    };

private:
    static inline unsigned int instance_counter = 0;
    std::vector<bool> spikes;
    size_t curr_spike{0UL};
    std::uniform_real_distribution<double> uniform_distribution{0.0, 1.0};
    // Intentionally use a fixed seed to get deterministic results across runs
    // To truly randomize, use:
    //std::random_device rd;
    //std::mt19937 gen{rd()};
    // mt19937 is ~5 KB; most input units never draw a random number, so the
    //  generator is created lazily with the same per-instance seed as before
    std::unique_ptr<std::mt19937> gen;
    unsigned int seed;
    double poisson_probability{0.0};
    double rate{0.0};
    bool send_spike{false};
};

constexpr int sango_max_compartments{1024};

// A baseline LIF that is faithful to the Sango DSL's own LIF model, rather
//  than to any particular chip. Parameter names and update order match
//  sango.model.LIF and the reference Brian 2 backend exactly, so that a Sango
//  network simulated here produces the same spike train it would in Brian or
//  STACS. Use `leaky_integrate_fire` instead when you want Loihi's behavior.
//
// Per time-step, for each compartment:
//   v += input current   (spikes emitted in the previous time-step)
//   v += bias
//   if (v > threshold) { fire; v = reset; }
//   v *= (1 - leak)
//
// Note that `leak` is the fraction of the potential *lost* each step, which is
//  the Sango/Fugu convention and the opposite of Loihi's `leak_decay`.
class SangoLifModel : public SomaUnit
{
public:
    SangoLifModel() { register_attributes(sango_lif_attributes); }
    SangoLifModel(const SangoLifModel &copy) = delete;
    SangoLifModel(SangoLifModel &&other) = delete;
    ~SangoLifModel() override = default;
    SangoLifModel &operator=(const SangoLifModel &other) = delete;
    SangoLifModel &operator=(SangoLifModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    double get_potential(const size_t neuron_address) override
    {
        return compartments[neuron_address].voltage;
    }

    struct SangoCompartment
    {
        double voltage{0.0};
        double threshold{1.0};
        double reset{0.0};
        double bias{0.0};
        double leak{1.0};
    };

    static inline const std::unordered_map<std::string, std::string> sango_lif_attributes{
            {"voltage", "(float) Membrane potential. Default=0.0"},
            {"threshold", "(float) Fires when v > threshold, then v <- reset. Default=1.0"},
            {"reset", "(float) The potential to reset to after a spike. Default=0.0"},
            {"bias", "(float) Bias applied every step before the threshold check. Default=0.0"},
            {"leak", "(float) Fraction of potential lost every step: v <- v*(1-leak). Default=1.0 (full leak)"},
    };

private:
    std::vector<SangoCompartment> compartments{sango_max_compartments};
};

// Probabilistic LIF, matching sango.model.pLIF. Identical to SangoLifModel
//  except that crossing the threshold resets the neuron unconditionally but
//  only emits a spike with probability `prob`.
class SangoProbLifModel : public SomaUnit
{
public:
    SangoProbLifModel() { register_attributes(sango_plif_attributes); }
    SangoProbLifModel(const SangoProbLifModel &copy) = delete;
    SangoProbLifModel(SangoProbLifModel &&other) = delete;
    ~SangoProbLifModel() override = default;
    SangoProbLifModel &operator=(const SangoProbLifModel &other) = delete;
    SangoProbLifModel &operator=(SangoProbLifModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    double get_potential(const size_t neuron_address) override
    {
        return compartments[neuron_address].voltage;
    }

    struct SangoProbCompartment
    {
        double voltage{0.0};
        double threshold{1.0};
        double reset{0.0};
        double bias{0.0};
        double leak{1.0};
        double prob{1.0};
    };

    static inline const std::unordered_map<std::string, std::string> sango_plif_attributes{
            {"voltage", "(float) Membrane potential. Default=0.0"},
            {"threshold", "(float) Crosses when v > threshold. Default=1.0"},
            {"reset", "(float) Potential to reset to after crossing. Default=0.0"},
            {"bias", "(float) Bias applied every step. Default=0.0"},
            {"leak", "(float) Fraction of potential lost every step. Default=1.0"},
            {"prob", "(float) Probability of emitting a spike once the threshold is crossed. Default=1.0"},
    };

private:
    std::vector<SangoProbCompartment> compartments{sango_max_compartments};
    std::uniform_real_distribution<double> uniform_distribution{0.0, 1.0};
    // Fixed seed, for deterministic results across runs
    std::mt19937 gen{42};
};

// The NeuroScale random-walker neuron. Neurons are probabilistic. Neurons
//  can randomly draw from a random number generator (Fibonacci LFSR).
//  The `decay` bit clears the potential at the end of every time-step.
class NeuroScaleRwModel : public SomaUnit
{
public:
    NeuroScaleRwModel() { register_attributes(neuroscale_rw_attributes); }
    NeuroScaleRwModel(const NeuroScaleRwModel &copy) = delete;
    NeuroScaleRwModel(NeuroScaleRwModel &&other) = delete;
    ~NeuroScaleRwModel() override = default;
    NeuroScaleRwModel &operator=(const NeuroScaleRwModel &other) = delete;
    NeuroScaleRwModel &operator=(NeuroScaleRwModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    double get_potential(const size_t neuron_address) override
    {
        return compartments[neuron_address].potential;
    }

    struct NeuroScaleRwCompartment
    {
        double potential{0.0};
        double threshold{1.0};
        double bias{0.0};
        int refractory_delay{0};
        int refractory_count{0};
        bool decay{false};
        double spike_probability{1.0};
        // Quantized probability code; negative means derive it from
        //  spike_probability and the LFSR width
        long int prob_spike{-1};
    };

    static inline const std::unordered_map<std::string, std::string> neuroscale_rw_attributes{
            {"potential", "(float) Initial membrane potential. Default=0.0"},
            {"voltage", "(float) Alias for potential"},
            {"threshold", "(float) Fires when potential >= threshold. Default=1.0"},
            {"bias", "(float) Added every tick. Default=0.0"},
            {"refractory_delay", "(int) Ticks skipped after a spike. Default=0"},
            {"decay", "(int) 1 clears the potential at the end of every tick. Default=0"},
            {"spike_probability", "(float) Probability of firing on crossing, quantized to the LFSR width. Default=1.0"},
            {"prob_spike", "(int) Quantized probability code, overrides spike_probability. Default=derived"},
            {"lfsr_bits", "(int) LFSR width: 8, 12 or 16. Default=8"},
            {"lfsr_seed", "(int) Seed for this core's LFSR (non-zero; zero is ignored, as in the RTL). Default=1"},
    };

private:
    [[nodiscard]] unsigned int lfsr();
    [[nodiscard]] long int probability_code(const NeuroScaleRwCompartment &cx) const;

    std::vector<NeuroScaleRwCompartment> compartments{neuroscale_max_compartments};
    unsigned int lfsr_bits{8};
    unsigned int lfsr_state{1};
};

// The NeuroScale `lif` neuron: a standard LIF but with nonnegative potential
//  and subtractive leak
class NeuroScaleLifModel : public SomaUnit
{
public:
    NeuroScaleLifModel() { register_attributes(neuroscale_lif_attributes); }
    NeuroScaleLifModel(const NeuroScaleLifModel &copy) = delete;
    NeuroScaleLifModel(NeuroScaleLifModel &&other) = delete;
    ~NeuroScaleLifModel() override = default;
    NeuroScaleLifModel &operator=(const NeuroScaleLifModel &other) = delete;
    NeuroScaleLifModel &operator=(NeuroScaleLifModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    double get_potential(const size_t neuron_address) override
    {
        return compartments[neuron_address].potential;
    }

    struct NeuroScaleLifCompartment
    {
        double potential{0.0};
        double threshold{1.0};
        double bias{0.0};
        int refractory_delay{0};
        int refractory_count{0};
    };

    static inline const std::unordered_map<std::string, std::string> neuroscale_lif_attributes{
            {"potential", "(float) Initial membrane potential. Default=0.0"},
            {"voltage", "(float) Alias for potential"},
            {"threshold", "(float) Fires when potential >= threshold. Default=1.0"},
            {"bias", "(float) Added every tick (the RTL's negated leak). Default=0.0"},
            {"refractory_delay", "(int) Ticks skipped after a spike. Default=0"},
    };

private:
    std::vector<NeuroScaleLifCompartment> compartments{neuroscale_max_compartments};
};

// The NeuroScale spiking-LCA trace neuron (neuron_models/lca_t*): the
//  synaptic input goes through a decaying current I, which is an integer with
//  `trace_frac_bits` fractional bits:
//      I <- I - (I >> trace_shift) + (d << trace_frac_bits)    (>> floors)
//      u <- max(u + bias + (I >> trace_frac_bits), 0)
//  Bit shifts are used to approximate division without requiring a full fixed-
//  point implementation. d is the current time-step's summed input. The trace
//  only advances on steps if the neuron is not refractory.
class NeuroScaleLcaModel : public SomaUnit
{
public:
    NeuroScaleLcaModel() { register_attributes(neuroscale_lca_attributes); }
    NeuroScaleLcaModel(const NeuroScaleLcaModel &copy) = delete;
    NeuroScaleLcaModel(NeuroScaleLcaModel &&other) = delete;
    ~NeuroScaleLcaModel() override = default;
    NeuroScaleLcaModel &operator=(const NeuroScaleLcaModel &other) = delete;
    NeuroScaleLcaModel &operator=(NeuroScaleLcaModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    double get_potential(const size_t neuron_address) override
    {
        return compartments[neuron_address].potential;
    }
    std::map<std::string, double> get_neuron_traces(size_t neuron_address) override;

    struct NeuroScaleLcaCompartment
    {
        double potential{0.0};
        double threshold{1.0};
        double bias{0.0};
        int refractory_delay{0};
        int refractory_count{0};
        long int trace{0};
        int trace_shift{5};
        int trace_frac_bits{8};
    };

    static inline const std::unordered_map<std::string, std::string> neuroscale_lca_attributes{
            {"potential", "(float) Initial membrane potential. Default=0.0"},
            {"voltage", "(float) Alias for potential"},
            {"threshold", "(float) Fires when potential >= threshold. Default=1.0"},
            {"bias", "(float) Added every tick (the RTL's negated leak). Default=0.0"},
            {"refractory_delay", "(int) Ticks skipped after a spike. Default=0"},
            {"trace_shift", "(int) The trace decays by 2^-trace_shift per tick (TRACE_SHIFT). Default=5"},
            {"trace_frac_bits", "(int) Fractional bits of the trace (TRACE_BITS - 16). Default=8"},
    };

private:
    std::vector<NeuroScaleLcaCompartment> compartments{neuroscale_max_compartments};
};

// Synaptic conductances for a current-based (CUBA) neuron. Two channels with
//  independent exponential decay, selected per-edge by the `channel`
//  attribute
class SangoCubaDendriteModel : public DendriteUnit
{
public:
    SangoCubaDendriteModel() { register_attributes(cuba_dendrite_attributes); }
    SangoCubaDendriteModel(const SangoCubaDendriteModel &copy) = delete;
    SangoCubaDendriteModel(SangoCubaDendriteModel &&other) = delete;
    ~SangoCubaDendriteModel() override = default;
    SangoCubaDendriteModel &operator=(const SangoCubaDendriteModel &other) = delete;
    SangoCubaDendriteModel &operator=(SangoCubaDendriteModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    void set_attribute_edge(size_t synapse_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, std::optional<size_t> synapse_address, long int simulation_time) override;
    void reset() override;

    struct CubaConductances
    {
        double excitatory{0.0};
        double inhibitory{0.0};
        double taue{5.0};
        double taui{10.0};
        double dt{1.0};
        // Derived from dt and the time constants above. Recalculated whenever
        //  one of them is set, never in update()
        double decay_excitatory{std::exp(-1.0 / 5.0)};
        double decay_inhibitory{std::exp(-1.0 / 10.0)};
        long int timesteps_simulated{0L};
    };

    static inline const std::unordered_map<std::string, std::string> cuba_dendrite_attributes{
            {"taue", "(float) Excitatory decay time constant, same units as dt. Default=5.0"},
            {"taui", "(float) Inhibitory decay time constant, same units as dt. Default=10.0"},
            {"dt", "(float) Duration of one time-step. Default=1.0"},
            {"channel", "(int) Per-edge: 0 for the excitatory channel, 1 for the inhibitory one. Default=0"},
    };

private:
    static void recalculate_constants(CubaConductances &cx)
    {
        cx.decay_excitatory = std::exp(-cx.dt / cx.taue);
        cx.decay_inhibitory = std::exp(-cx.dt / cx.taui);
    }

    std::vector<CubaConductances> compartments{sango_max_compartments};
    std::vector<int> channels;
};

// CUBA soma: dv/dt = (I - (v - El)) / taum, with a refractory period
class SangoCubaSomaModel : public SomaUnit
{
public:
    SangoCubaSomaModel() { register_attributes(cuba_soma_attributes); }
    SangoCubaSomaModel(const SangoCubaSomaModel &copy) = delete;
    SangoCubaSomaModel(SangoCubaSomaModel &&other) = delete;
    ~SangoCubaSomaModel() override = default;
    SangoCubaSomaModel &operator=(const SangoCubaSomaModel &other) = delete;
    SangoCubaSomaModel &operator=(SangoCubaSomaModel &&other) = delete;

    void set_attribute_hw(const std::string &/*attribute_name*/, const ModelAttribute &/*param*/) override {};
    void set_attribute_neuron(size_t neuron_address, const std::string &attribute_name, const ModelAttribute &param) override;
    PipelineResult update(size_t neuron_address, std::optional<double> current_in, long int simulation_time) override;
    void reset() override;
    double get_potential(const size_t neuron_address) override
    {
        return compartments[neuron_address].voltage;
    }

    struct CubaCompartment
    {
        double voltage{0.0};
        double threshold{10.0};   // Vt
        double reset{0.0};        // Vr
        double rest{5.0};         // El
        double taum{20.0};
        double tref{0.0};
        double dt{1.0};
        // Derived from the values above, recalculated when any of them is set
        double decay_voltage{std::exp(-1.0 / 20.0)};
        long int refractory_steps{0L};
        long int refractory_left{0L};
    };

    static inline const std::unordered_map<std::string, std::string> cuba_soma_attributes{
            {"v", "(float) Membrane potential. Default=0.0"},
            {"Vt", "(float) Firing threshold. Default=10.0"},
            {"Vr", "(float) Reset potential. Default=0.0"},
            {"El", "(float) Resting potential. Default=5.0"},
            {"taum", "(float) Membrane time constant, same units as dt. Default=20.0"},
            {"tref", "(float) Refractory period, same units as dt. Default=0.0"},
            {"dt", "(float) Duration of one time-step. Default=1.0"},
    };

private:
    static void recalculate_constants(CubaCompartment &cx)
    {
        cx.decay_voltage = std::exp(-cx.dt / cx.taum);
        cx.refractory_steps = (cx.tref > 0.0) ?
                static_cast<long int>(std::lround(cx.tref / cx.dt)) :
                0L;
    }

    std::vector<CubaCompartment> compartments{sango_max_compartments};
};


std::shared_ptr<PipelineUnit> model_get_pipeline_unit(const std::string &model_name);
NeuronResetModes model_parse_reset_mode(const std::string &str);

using ModelMap = std::map<std::string, const std::unordered_map<std::string, std::string>*>;
const ModelMap &get_builtin_models();

}


#endif
