// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

#include "arch.hpp"
#include "attribute.hpp"
#include "mapped.hpp"
#include "pipeline.hpp"
#include "print.hpp"
#include "timestep.hpp"

void sanafe::PipelineUnit::check_implemented(
        const bool check_implements_synapse,
        const bool check_implements_dendrite,
        const bool check_implements_soma) const
{
    if (check_implements_synapse != implements_synapse)
    {
        const std::string error = check_implements_synapse ?
                "Unit " + name + " (model: " + model +
                        ") does not support synapse functionality, "
                        "remove from arch description's 'synapse' section" :
                "Unit " + name + " (model: " + model +
                        ") supports synapse functionality but was not added to "
                        "'synapse' hardware section. "
                        "Add it or pick a different model.";
        INFO("Error: %s\n", error.c_str());
        throw std::runtime_error(error);
    }

    if (check_implements_dendrite != implements_dendrite)
    {
        const std::string error = check_implements_dendrite ?
                "Unit " + name + " (model: " + model +
                        ") does not support dendrite functionality, "
                        "remove from arch description's 'dendrite' section" :
                "Unit " + name + " (model: " + model +
                        ") supports dendrite functionality but was not added "
                        "to 'dendrite' hardware section. "
                        "Add it or pick a different model.";
        INFO("Error: %s\n", error.c_str());
        throw std::runtime_error(error);
    }

    if (check_implements_soma != implements_soma)
    {
        const std::string error = check_implements_soma ?
                "Unit " + name + " (model: " + model +
                        ") does not support soma functionality, "
                        "remove from arch description's 'soma' section" :
                "Unit " + name + " (model: " + model +
                        ") supports soma functionality but was not added to "
                        "'soma' hardware section. "
                        "Add it or pick a different model.";
        INFO("Error: %s\n", error.c_str());
        throw std::runtime_error(error);
    }
}

size_t sanafe::PipelineUnit::add_connection(MappedConnection &con)
{
    // Add connection and update connection's address
    // TODO: we track this in the synapse but not the dendrite h/w?

    // Allow the implemented h/w unit to add its own tracking for each
    //  connection if needed
    if (connection_count > static_cast<long int>(UINT32_MAX))
    {
        throw std::overflow_error("Too many connections mapped to one unit");
    }
    con.mapped_synapse_hw_address = static_cast<uint32_t>(connection_count);
    track_connection(con.mapped_synapse_hw_address, con);

    is_used = true;
    connection_count++;

    return con.mapped_synapse_hw_address;
}

size_t sanafe::PipelineUnit::add_neuron()
{
    if (max_neurons.has_value() &&
            (static_cast<size_t>(neuron_count) >= max_neurons.value()))
    {
        const std::string error = "H/w unit '" + name + "' (model: " + model +
                ") supports at most " + std::to_string(max_neurons.value()) +
                " neuron(s). Map each neuron to its own unit, e.g., by "
                "defining a replicated unit such as '" +
                name + "[0..N]'.";
        INFO("Error: %s\n", error.c_str());
        throw HardwareMappingError(error);
    }
    neuron_count++;
    is_used = true;

    return static_cast<size_t>(neuron_count - 1);
}

sanafe::PipelineResult sanafe::PipelineUnit::process(Timestep &ts,
        MappedNeuron &n, std::optional<MappedConnection *> con,
        const PipelineResult &input)
{
    TRACE2(CHIP, "Updating nid:%zu (ts:%ld)\n", n.id, ts.timestep);
    // Process inputs
    PipelineResult output = process_input_fn(ts, n, con, input);
    output.axon_id = input.axon_id;
    output.synapse_id = input.synapse_id;

    // Post-processing on outputs
    process_output_fn(n, con, output);

#ifndef NDEBUG
    check_outputs(n, output);
#endif
    energy += output.energy.value_or(0.0);
    latency += output.latency.value_or(0.0);

    return output;
}

void sanafe::PipelineUnit::check_outputs(
        const MappedNeuron & /*n*/, const PipelineResult &result) const
{
    // Check the hw returns a valid value for the next unit to process
    if (implements_soma && result.status == neuron_state_unset)
    {
        throw std::runtime_error("Soma output; should return valid "
                                 "neuron state.");
    }
    // Dendrites may legitimately have no current to pass on (e.g., all input
    //  is delayed to a later time-step), but a synapse lookup must produce one
    if (implements_synapse && !implements_dendrite && !implements_soma &&
            !result.current.has_value())
    {
        throw std::runtime_error("Synaptic output; should return synaptic "
                                 "current");
    }
}

bool sanafe::PipelineUnit::check_attribute(const std::string &attribute_name)
{
    const bool supported = (supported_attributes->find(attribute_name) !=
            supported_attributes->end());
    if (!supported && (attribute_warnings < max_attribute_warnings))
    {
        INFO("Warning: Attribute (%s) not supported by model: %s, may be "
             "ignored.\nEither remove this attribute from the SNN/Architecture "
             "description file, be more specific which hardware requires it "
             "(using synapse/dendrite/soma sections), or register the "
             "attribute in the constructor to suppress this warning. To "
             "disable these warnings, set max_attribute_warnings to 0\n",
                attribute_name.c_str(), name.c_str());

        attribute_warnings++;
        if (attribute_warnings == max_attribute_warnings)
        {
            INFO("Warning: Reached max attribute warnings (%ld) for this h/w "
                 "unit and future warnings will be suppressed. To print all, "
                 "rebuild and increase PipelineUnit::max_attribute_warnings\n",
                    max_attribute_warnings);
        }
    }

    return supported;
}

void sanafe::PipelineUnit::warn_unsupported_attribute(
        const std::string &attribute_name,
        [[maybe_unused]] const std::string &context)
{
    // Warn once per unit and attribute
    if (unsupported_attributes_warned.insert(attribute_name).second)
    {
        INFO("Warning: %s attribute '%s' is not supported by any h/w unit it "
             "was forwarded to (e.g., '%s', model: %s) and will be ignored. "
             "Check the attribute name and the mapped h/w models.\n",
                context.c_str(), attribute_name.c_str(), name.c_str(),
                model.c_str());
    }
}

std::string sanafe::PipelineUnit::get_attribute_help(
        const std::string &attribute_name) const
{
    std::string help;
    if (supported_attributes->find(attribute_name) ==
            supported_attributes->end())
    {
        help = "Attribute (" + attribute_name + ") is not supported.\n";
    }
    else
    {
        help = supported_attributes->at(attribute_name);
    }

    return help;
}

void sanafe::PipelineUnit::set_attributes_hw(
        std::string unit_name, const ModelInfo &model_info)
{
    model_attributes = model_info.model_attributes;
    plugin_lib = model_info.plugin_library_path;
    model = model_info.name;
    name = std::move(unit_name);
    log_energy = model_info.log_energy;
    log_latency = model_info.log_latency;
    update_every_timestep = model_info.update_every_timestep;

    synapse_set_default_attributes();
    dendrite_set_default_attributes();
    soma_set_default_attributes();

    // Finally, forward all attributes from the architecture description to the
    //  model. This might be useful if you want to define any additional
    //  model-specific attributes here, e.g., fault-rate or maximum memory size.
    //  Note that it isn't required for the model to handle any h/w attributes,
    //  like it is with SNN/neuron attributes.
    for (auto &[key, attribute] : model_attributes)
    {
        check_attribute(key);
        set_attribute_hw(key, attribute);
    }
    // The attributes have been applied to the model; the arch description
    //  keeps the canonical copy, so release this per-unit duplicate
    std::map<std::string, ModelAttribute>().swap(model_attributes);
}

void sanafe::PipelineUnit::synapse_set_default_attributes()
{
    if (model_attributes.find("energy_process_spike") != model_attributes.end())
    {
        default_energy_process_spike =
                static_cast<double>(model_attributes["energy_process_spike"]);
    }
    if (model_attributes.find("latency_process_spike") !=
            model_attributes.end())
    {
        default_latency_process_spike =
                static_cast<double>(model_attributes["latency_process_spike"]);
    }
}

void sanafe::PipelineUnit::dendrite_set_default_attributes()
{
    if (model_attributes.find("energy_update") != model_attributes.end())
    {
        default_energy_update =
                static_cast<double>(model_attributes["energy_update"]);
    }
    if (model_attributes.find("latency_update") != model_attributes.end())
    {
        default_latency_update =
                static_cast<double>(model_attributes["latency_update"]);
    }
}

void sanafe::PipelineUnit::soma_set_default_attributes()
{
    // Lambda for finding keys later
    auto key_exists = [this](const std::string &key) {
        return model_attributes.find(key) != model_attributes.end();
    };

    // Soma energy attributes
    const std::set<std::string> energy_metric_names{
            "energy_access_neuron", "energy_update_neuron", "energy_spike_out"};
    const bool parse_energy_metrics = std::any_of(
            energy_metric_names.begin(), energy_metric_names.end(), key_exists);
    if (parse_energy_metrics)
    {
        for (const auto &metric : energy_metric_names)
        {
            if (!key_exists(metric))
            // cppcheck-suppress useStlAlgorithm
            {
                const std::string error = "Metric not defined: " + metric;
                INFO("Error: %s\n", error.c_str());
                throw std::invalid_argument(error);
            }
        }
        SomaEnergyMetrics energy_metrics;
        energy_metrics.energy_access_neuron =
                static_cast<double>(model_attributes["energy_access_neuron"]);
        energy_metrics.energy_update_neuron =
                static_cast<double>(model_attributes["energy_update_neuron"]);
        energy_metrics.energy_spike_out =
                static_cast<double>(model_attributes["energy_spike_out"]);
        default_soma_energy_metrics = energy_metrics;
    }

    // Soma latency attributes
    const std::set<std::string> latency_metric_names{"latency_access_neuron",
            "latency_update_neuron", "latency_spike_out"};
    const bool parse_latency_metrics = std::any_of(latency_metric_names.begin(),
            latency_metric_names.end(), key_exists);
    if (parse_latency_metrics)
    {
        for (const auto &metric : latency_metric_names)
        {
            if (!key_exists(metric))
            // cppcheck-suppress useStlAlgorithm
            {
                const std::string error = "Missing metric: " + metric;
                INFO("Error: %s\n", error.c_str());
                throw std::invalid_argument(error);
            }
        }
        SomaLatencyMetrics latency_metrics;
        latency_metrics.latency_access_neuron =
                static_cast<double>(model_attributes["latency_access_neuron"]);
        latency_metrics.latency_update_neuron =
                static_cast<double>(model_attributes["latency_update_neuron"]);
        latency_metrics.latency_spike_out =
                static_cast<double>(model_attributes["latency_spike_out"]);
        default_soma_latency_metrics = latency_metrics;
    }
}

sanafe::BufferPosition sanafe::pipeline_parse_buffer_position_str(
        const std::string &buffer_pos_str, const bool buffer_inside_unit)
{
    BufferPosition buffer_pos{buffer_before_soma_unit};
    // H/w either has SANA-FE insert and manage a time-step buffer on the h/w
    //  unit's inputs (before the unit), or can assume that the unit manages its
    //  own state that is internally buffered over consecutive time-steps e.g.,
    //  using a double buffer managed by a plugin
    if (buffer_pos_str == "synapse")
    {
        buffer_pos = buffer_inside_unit ? buffer_inside_synapse_unit :
                                          buffer_before_synapse_unit;
    }
    else if (buffer_pos_str == "dendrite")
    {
        buffer_pos = buffer_inside_unit ? buffer_inside_dendrite_unit :
                                          buffer_before_dendrite_unit;
    }
    else if (buffer_pos_str == "soma")
    {
        buffer_pos = buffer_inside_unit ? buffer_inside_soma_unit :
                                          buffer_before_soma_unit;
    }
    else if (buffer_pos_str == "axon_out")
    {
        buffer_pos = buffer_before_axon_out_unit;
    }
    else
    {
        INFO("Error: Buffer position %s not supported", buffer_pos_str.c_str());
        throw std::invalid_argument("Error: Buffer position not supported");
    }

    return buffer_pos;
}

sanafe::PipelineBarrier sanafe::pipeline_parse_barrier_str(
        const std::string &barrier_str)
{
    // Every barrier can be named after the stage on either side of it
    if ((barrier_str == "before_synapse") || (barrier_str == "after_axon_in"))
    {
        return barrier_before_synapse_unit;
    }
    if ((barrier_str == "before_dendrite") || (barrier_str == "after_synapse"))
    {
        return barrier_before_dendrite_unit;
    }
    if ((barrier_str == "before_soma") || (barrier_str == "after_dendrite"))
    {
        return barrier_before_soma_unit;
    }
    if ((barrier_str == "before_axon_out") || (barrier_str == "after_soma"))
    {
        return barrier_before_axon_out_unit;
    }
    INFO("Error: Pipeline barrier %s not supported\n", barrier_str.c_str());
    throw std::invalid_argument(
            "Error: Pipeline barrier not supported: " + barrier_str);
}
