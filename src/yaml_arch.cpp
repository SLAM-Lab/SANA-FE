#include <cstddef>
#include <fstream>
#include <ios>
#include <iosfwd>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <c4/yml/event_handler_tree.hpp>
#include <c4/yml/fwd.hpp>
#include <c4/yml/node.hpp>
#include <c4/yml/parse.hpp>
#include <c4/yml/tree.hpp>
#include <ryml.hpp> // NOLINT(misc-include-cleaner)
#include <ryml_std.hpp> // NOLINT(misc-include-cleaner)

#include "arch.hpp"
#include "pipeline.hpp"
#include "print.hpp"
#include "utils.hpp"
#include "yaml_arch.hpp"
#include "yaml_common.hpp"

constexpr std::string_view range_delimiter = "..";

// Don't lint unchecked [] accesses, since this gets confused by the RapidYAML
//  accesses (these accesses are checked and throw if the entry doesn't exist)
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void sanafe::yaml_parse_axon_in(const ryml::Parser &parser,
        const ryml::ConstNodeRef axon_in_node, CoreConfiguration &parent_core,
        const std::string_view & /*type*/, const std::string &name)
{
    const ryml::ConstNodeRef &attributes =
            axon_in_node.find_child("attributes");
    if (attributes.invalid())
    {
        throw YamlDescriptionParsingError(
                "No attributes section defined", parser, axon_in_node);
    }
    const AxonInPowerMetrics in_metrics =
            yaml_parse_axon_in_attributes(parser, attributes);
    parent_core.create_axon_in(name, in_metrics);
}

void sanafe::yaml_parse_axon_out(const ryml::Parser &parser,
        const ryml::ConstNodeRef axon_out_node, CoreConfiguration &parent_core,
        const std::string_view & /*type*/, const std::string &name)
{
    const auto &attributes = axon_out_node.find_child("attributes");
    if (attributes.invalid())
    {
        throw YamlDescriptionParsingError(
                "No attributes section defined", parser, axon_out_node);
    }
    const AxonOutPowerMetrics out_metrics =
            yaml_parse_axon_out_attributes(parser, attributes);

    parent_core.create_axon_out(name, out_metrics);
}

// Generic helper for parsing model info attributes
void sanafe::yaml_parse_processing_unit(const ryml::Parser &parser,
        const ryml::ConstNodeRef node, CoreConfiguration &parent_core,
        const std::string_view &type, const std::string &unit_name)
{
    auto model = yaml_parse_processing_unit_attributes(
            parser, node.find_child("attributes"));

    yaml_merge_or_create_hardware_unit(parent_core, unit_name, model, type);
}

// NOLINTNEXTLINE(misc-include-cleaner)
sanafe::AxonInPowerMetrics sanafe::yaml_parse_axon_in_attributes(
        const ryml::Parser &parser, const ryml::ConstNodeRef attributes)
{
    AxonInPowerMetrics axon_in_metrics;
    axon_in_metrics.energy_message_in = yaml_required_field<double>(
            parser, attributes, "energy_message_in");
    axon_in_metrics.latency_message_in = yaml_required_field<double>(
            parser, attributes, "latency_message_in");

    return axon_in_metrics;
}

sanafe::AxonOutPowerMetrics sanafe::yaml_parse_axon_out_attributes(
        const ryml::Parser &parser, const ryml::ConstNodeRef attributes)
{
    AxonOutPowerMetrics axon_out_metrics;
    axon_out_metrics.energy_message_out = yaml_required_field<double>(
            parser, attributes, "energy_message_out");
    axon_out_metrics.latency_message_out = yaml_required_field<double>(
            parser, attributes, "latency_message_out");

    return axon_out_metrics;
}

sanafe::ModelInfo sanafe::yaml_parse_processing_unit_attributes(
        const ryml::Parser &parser, const ryml::ConstNodeRef &attributes)
{
    ModelInfo model_details;
    model_details.name =
            yaml_required_field<std::string>(parser, attributes, "model");

    // NOLINTNEXTLINE(misc-include-cleaner)
    const ryml::ConstNodeRef energy_node = attributes.find_child("log_energy");
    if (!energy_node.invalid())
    {
        energy_node.load(&model_details.log_energy);
    }

    const ryml::ConstNodeRef latency_node =
            attributes.find_child("log_latency");
    if (!latency_node.invalid())
    {
        latency_node.load(&model_details.log_latency);
    }

    const ryml::ConstNodeRef update_node =
            attributes.find_child("update_every_timestep");
    if (!update_node.invalid())
    {
        update_node.load(&model_details.update_every_timestep);
    }

    // Handle plugin path NOLINTNEXTLINE(misc-include-cleaner)
    const ryml::ConstNodeRef plugin_path_node = attributes.find_child("plugin");
    if (!plugin_path_node.invalid())
    {
        if (plugin_path_node.has_val() && !plugin_path_node.val_is_null())
        {
            std::string plugin_path;
            plugin_path_node.load(&plugin_path);
            model_details.plugin_library_path = plugin_path;
        }
        else
        {
            throw YamlDescriptionParsingError(
                    "Expected plugin path to be string", parser,
                    plugin_path_node);
        }
    }

    model_details.model_attributes =
            description_parse_model_attributes_yaml(parser, attributes);
    return model_details;
}

void sanafe::yaml_merge_or_create_hardware_unit(CoreConfiguration &parent_core,
        const std::string &name, ModelInfo &model_details,
        const std::string_view &section)
{
    bool hw_exists = false;
    const auto found = parent_core.pipeline_hw_index.find(name);
    if ((found != parent_core.pipeline_hw_index.end()) &&
            (found->second < parent_core.pipeline_hw.size()) &&
            (parent_core.pipeline_hw[found->second].name == name))
    {
        PipelineUnitConfiguration &hw = parent_core.pipeline_hw[found->second];
        {
            hw_exists = true;
            yaml_set_implements_flag(hw, section);

            // Merge attributes and handle plugin path conflicts
            hw.model_info.model_attributes.merge(
                    model_details.model_attributes);
            if (model_details.plugin_library_path.has_value())
            {
                if (hw.model_info.plugin_library_path.has_value() &&
                        hw.model_info.plugin_library_path !=
                                model_details.plugin_library_path)
                {
                    INFO("Warning: overwriting plugin path:%s\n",
                            model_details.plugin_library_path.value()
                                    .string()
                                    .c_str());
                }
                hw.model_info.plugin_library_path =
                        model_details.plugin_library_path;
            }
        }
    }

    if (!hw_exists)
    {
        PipelineUnitConfiguration &new_unit =
                parent_core.create_hardware_unit(name, model_details);
        yaml_set_implements_flag(new_unit, section);
    }
}

template <typename ParseFunc>
void sanafe::yaml_parse_pipeline_entry(const ryml::Parser &parser,
        const ryml::ConstNodeRef &unit_node, CoreConfiguration &parent_core,
        const std::string_view &type, ParseFunc parsing_function)
{
    auto name = yaml_required_field<std::string>(parser, unit_node, "name");
    std::pair<size_t, size_t> range = {0UL, 0UL};

    // Check if name contains range notation (e.g., "foo[0..3]")
    if (name.find(range_delimiter) != std::string::npos)
    {
        range = yaml_parse_range(name);
    }

    // Parse attributes once per range and then duplicate
    const bool is_processing_unit = (type == "synapse") ||
            (type == "dendrite") || (type == "soma");
    if (is_processing_unit && (range.second > range.first))
    {
        const ModelInfo model = yaml_parse_processing_unit_attributes(
                parser, unit_node.find_child("attributes"));
        const std::string prefix = name.substr(0, name.find('['));
        parent_core.pipeline_hw.reserve(parent_core.pipeline_hw.size() +
                (range.second - range.first) + 1UL);
        for (size_t i = range.first; i <= range.second; ++i)
        {
            ModelInfo unit_model = model; // merge() consumes its argument
            yaml_merge_or_create_hardware_unit(parent_core,
                    prefix + '[' + std::to_string(i) + ']', unit_model, type);
        }
        return;
    }

    // Parse the same entry for each unit in the range
    for (size_t i = range.first; i <= range.second; ++i)
    {
        // Generate unique name for each unit in the range
        std::string unit_name(name);
        if (name.find(range_delimiter) != std::string::npos)
        {
            unit_name = name.substr(0, name.find('[')) + '[' +
                    std::to_string(i) + ']';
        }

        // Delegate to the appropriate parsing function
        parsing_function(parser, unit_node, parent_core, type, unit_name);
    }
}

void sanafe::yaml_set_implements_flag(
        PipelineUnitConfiguration &hw, const std::string_view &section)
{
    // Sets the appropriate implementation flag based on the section type
    //  This determines which type of processing unit (synapse/dendrite/soma) is
    //  being configured. Note that a hardware unit can configured to implement
    //  multiple units' functionality, in which case we would see the same unit
    //  defined in multiple YAML sections
    if (section == "synapse")
    {
        hw.implements_synapse = true;
    }
    else if (section == "dendrite")
    {
        hw.implements_dendrite = true;
    }
    else if (section == "soma")
    {
        hw.implements_soma = true;
    }
    else
    {
        throw std::runtime_error("Section not recognized");
    }
}

void sanafe::description_parse_core_yaml(const ryml::Parser &parser,
        const ryml::ConstNodeRef core_node, const size_t parent_tile_id,
        Architecture &arch, const std::string_view &name)
{
    // Parses a complete core configuration from YAML
    //  A core contains multiple types of pipeline units (axon_in, synapse,
    //  dendrite, soma, axon_out)
    const CorePipelineConfiguration pipeline_config =
            description_parse_core_pipeline_yaml(
                    parser, core_node["attributes"]);
    CoreConfiguration &core = arch.create_core(
            std::string(name), parent_tile_id, pipeline_config);

    // Define required hardware sections with their parsing functions
    const std::vector<PipelineUnitSectionInfo> required_sections = {
            {"axon_in", yaml_parse_axon_in},
            // Synapse, dendrite and soma units share a common parsing routine
            {"synapse", yaml_parse_processing_unit},
            {"dendrite", yaml_parse_processing_unit},
            {"soma", yaml_parse_processing_unit},
            {"axon_out", yaml_parse_axon_out}};

    for (const auto &section : required_sections)
    {
        const ryml::ConstNodeRef section_node =
                core_node.find_child(std::string(section.name).c_str());
        if (section_node.invalid())
        {
            const std::string error = std::string("No ") +
                    std::string(section.name) + " section defined";
            throw YamlDescriptionParsingError(error, parser, core_node);
        }

        if (section_node.is_seq())
        {
            for (const auto &item_node : section_node)
            {
                yaml_parse_pipeline_entry(parser, item_node, core, section.name,
                        section.parsing_function);
            }
        }
        else
        {
            yaml_parse_pipeline_entry(parser, section_node, core, section.name,
                    section.parsing_function);
        }
    }
}

void sanafe::description_parse_core_section_yaml(const ryml::Parser &parser,
        const ryml::ConstNodeRef core_node, const size_t parent_tile_id,
        Architecture &arch)
{
    auto core_name =
            yaml_required_field<std::string>(parser, core_node, "name");
    std::pair<size_t, size_t> core_range = {0UL, 0UL};

    if (core_name.find(range_delimiter) != std::string::npos)
    {
        core_range = yaml_parse_range(core_name);
    }

    for (size_t c = core_range.first; c <= core_range.second; c++)
    {
        const std::string name = core_name.substr(0, core_name.find('[')) +
                '[' + std::to_string(c) + ']';
        // Every core in a range is identical apart from its name and address.
        //  Parse the node once into a cache which is copied N times
        const size_t node_key = core_node.id();
        auto cached = parsed_core_templates().find(node_key);
        if (cached != parsed_core_templates().end())
        {
            const CoreConfiguration &config = cached->second;
            CoreConfiguration &core =
                    arch.create_core(name, parent_tile_id, config.pipeline);
            core.axon_in = config.axon_in;
            core.pipeline_hw = config.pipeline_hw;
            core.pipeline_hw_index = config.pipeline_hw_index;
            core.axon_out = config.axon_out;
            continue;
        }
        description_parse_core_yaml(
                parser, core_node, parent_tile_id, arch, name);
        const TileConfiguration &tile = arch.tiles.at(parent_tile_id);
        parsed_core_templates().emplace(node_key, tile.cores.back());
    }
}

sanafe::CorePipelineConfiguration sanafe::description_parse_core_pipeline_yaml(
        const ryml::Parser &parser, const ryml::ConstNodeRef attributes)
{
    CorePipelineConfiguration pipeline_config{};

    bool buffer_inside_unit = false;

    const ryml::ConstNodeRef buffer_inside_node =
            attributes.find_child("buffer_inside_unit");
    if (!buffer_inside_node.invalid())
    {
        buffer_inside_node.load(&buffer_inside_unit);
    }
    const ryml::ConstNodeRef energy_node = attributes.find_child("log_energy");
    if (!energy_node.invalid())
    {
        energy_node.load(&pipeline_config.log_energy);
    }

    pipeline_config.buffer_position = pipeline_parse_buffer_position_str(
            yaml_required_field<std::string>(
                    parser, attributes, "buffer_position"),
            buffer_inside_unit);

    // Optional, either a single barrier or a list of barriers
    const ryml::ConstNodeRef barriers_node =
            attributes.find_child("pipeline_barriers");
    if (!barriers_node.invalid())
    {
        const auto add_barrier = [&](const ryml::ConstNodeRef node) {
            if (!node.has_val())
            {
                throw YamlDescriptionParsingError(
                        "pipeline_barriers must be a name or list of names",
                        parser, node);
            }
            std::string barrier_str;
            node.load(&barrier_str);
            pipeline_config.barriers.insert(
                    pipeline_parse_barrier_str(barrier_str));
        };
        if (barriers_node.is_seq())
        {
            for (const auto &node : barriers_node.children())
            {
                add_barrier(node);
            }
        }
        else
        {
            add_barrier(barriers_node);
        }
    }

    const int max_neurons_supported = yaml_required_field<int>(
            parser, attributes, "max_neurons_supported");
    if (max_neurons_supported <= 0)
    {
        throw YamlDescriptionParsingError(
                "max_neurons_supported must be positive", parser, attributes);
    }
    pipeline_config.max_neurons_supported =
            static_cast<size_t>(max_neurons_supported);

    return pipeline_config;
}

sanafe::TilePowerMetrics sanafe::description_parse_tile_metrics_yaml(
        const ryml::Parser &parser, const ryml::ConstNodeRef attributes)
{
    TilePowerMetrics tile_metrics;

    tile_metrics.energy_north_hop =
            yaml_required_field<double>(parser, attributes, "energy_north_hop");
    tile_metrics.latency_north_hop = yaml_required_field<double>(
            parser, attributes, "latency_north_hop");

    tile_metrics.energy_east_hop =
            yaml_required_field<double>(parser, attributes, "energy_east_hop");
    tile_metrics.latency_east_hop =
            yaml_required_field<double>(parser, attributes, "latency_east_hop");

    tile_metrics.energy_south_hop =
            yaml_required_field<double>(parser, attributes, "energy_south_hop");
    tile_metrics.latency_south_hop = yaml_required_field<double>(
            parser, attributes, "latency_south_hop");

    tile_metrics.energy_west_hop =
            yaml_required_field<double>(parser, attributes, "energy_west_hop");
    tile_metrics.latency_west_hop =
            yaml_required_field<double>(parser, attributes, "latency_west_hop");

    if (!attributes.find_child("log_energy").invalid())
    {
        const ryml::ConstNodeRef energy = attributes["log_energy"];
        energy.load(&tile_metrics.log_energy);
    }

    return tile_metrics;
}

void sanafe::description_parse_tile_section_yaml(const ryml::Parser &parser,
        const ryml::ConstNodeRef tile_node, Architecture &arch)
{
    std::string tile_name;
    tile_node["name"].load(&tile_name);
    std::pair<size_t, size_t> range = {0UL, 0UL};

    if (tile_name.find(range_delimiter) != std::string::npos)
    {
        range = yaml_parse_range(tile_name);
    }

    for (size_t t = range.first; t <= range.second; t++)
    {
        std::string name = tile_name.substr(0, tile_name.find('[')) + "[" +
                std::to_string(t) + "]";
        const TilePowerMetrics power_metrics =
                description_parse_tile_metrics_yaml(
                        parser, tile_node["attributes"]);

        const TileConfiguration &new_tile =
                arch.create_tile(std::move(name), power_metrics);

        if (tile_node.find_child("core").invalid())
        {
            const std::string error = "No core section defined";
            throw YamlDescriptionParsingError(error, parser, tile_node);
        }
        const ryml::ConstNodeRef core_section = tile_node["core"];
        if (core_section.is_seq())
        {
            for (const auto &core : core_section)
            {
                description_parse_core_section_yaml(
                        parser, core, new_tile.id, arch);
            }
        }
        else // Is a single core
        {
            description_parse_core_section_yaml(
                    parser, core_section, new_tile.id, arch);
        }
    }
}

namespace
{
size_t yaml_check_positive(const ryml::Parser &parser,
        const ryml::ConstNodeRef node, const std::string &key, const int value)
{
    if (value < 1)
    {
        throw sanafe::YamlDescriptionParsingError(
                "'" + key + "' must be at least 1", parser, node);
    }
    return static_cast<size_t>(value);
}

void yaml_set_optional_value(
        const ryml::ConstNodeRef node, const std::string &key, double &value)
{
    value = sanafe::yaml_optional_field<double>(node, key).value_or(value);
}

double yaml_parse_fixed_scalar(
        const ryml::Parser &parser, const ryml::ConstNodeRef node)
{
    if (node.invalid())
    {
        return 0.0;
    }
    if (node.is_map() || node.is_seq())
    {
        throw sanafe::YamlDescriptionParsingError(
                "Fixed timestep cost must be a scalar; use sync.per_tile for tables",
                parser, node);
    }
    double value = 0.0;
    node.load(&value);
    return value;
}

sanafe::SyncMetrics yaml_parse_sync_metrics(const ryml::Parser &parser,
        const ryml::ConstNodeRef node, const std::string &name)
{
    sanafe::SyncMetrics metrics;
    if (node.invalid())
    {
        return metrics;
    }
    if (!node.is_map())
    {
        throw sanafe::YamlDescriptionParsingError(
                name + " must be a map", parser, node);
    }

    sanafe::yaml_check_keys(parser, node,
            {"per_tile", "per_sending_core", "per_receiving_core",
                    "per_message_sent", "per_message_received"},
            name);

    metrics.per_tile =
            sanafe::yaml_parse_tile_cost(parser, node.find_child("per_tile"));
    yaml_set_optional_value(node, "per_sending_core", metrics.per_sending_core);
    yaml_set_optional_value(
            node, "per_receiving_core", metrics.per_receiving_core);
    yaml_set_optional_value(node, "per_message_sent", metrics.per_message_sent);
    yaml_set_optional_value(
            node, "per_message_received", metrics.per_message_received);
    return metrics;
}
}

sanafe::NetworkOnChipConfiguration
sanafe::description_parse_noc_configuration_yaml(
        const ryml::Parser &parser, const ryml::ConstNodeRef noc_attributes)
{
    NetworkOnChipConfiguration noc;
    for (const auto &[key, field] : {std::pair{"width", &noc.width_in_tiles},
                 std::pair{"height", &noc.height_in_tiles},
                 std::pair{"link_buffer_size", &noc.link_buffer_size}})
    {
        *field = yaml_check_positive(parser, noc_attributes, key,
                yaml_required_field<int>(parser, noc_attributes, key));
    }

    const std::string sync_protocol_str =
            yaml_optional_field<std::string>(noc_attributes, "sync_protocol")
                    .value_or("barrier");
    noc.sync_protocol = yaml_parse_sync_protocol(sync_protocol_str);
    noc.max_steps_async = yaml_check_positive(parser, noc_attributes,
            "max_steps_async",
            yaml_optional_field<int>(noc_attributes, "max_steps_async")
                    .value_or(1));

    const auto energy_fixed =
            noc_attributes.find_child("energy_timestep_fixed");
    noc.energy_timestep_fixed = yaml_parse_fixed_scalar(parser, energy_fixed);

    const auto energy_node = noc_attributes.find_child("energy_sync");
    noc.energy_sync =
            yaml_parse_sync_metrics(parser, energy_node, "energy_sync");

    const auto latency_fixed =
            noc_attributes.find_child("latency_timestep_fixed");
    noc.latency_timestep_fixed = yaml_parse_fixed_scalar(parser, latency_fixed);

    const auto latency = noc_attributes.find_child("latency_sync");
    noc.latency_sync = yaml_parse_sync_metrics(parser, latency, "latency_sync");
    return noc;
}

sanafe::LookupTable<double> sanafe::yaml_parse_tile_cost(
        const ryml::Parser &parser, const ryml::ConstNodeRef &node)
{
    LookupTable<double> table;
    if (node.invalid())
    {
        table.values[0] = 0.0;
    }
    else if (node.is_seq())
    {
        size_t index = 0;
        for (const auto &entry : node)
        {
            double value = 0.0;
            entry.load(&value);
            table.values[index++] = value;
        }
    }
    else if (node.is_map())
    {
        for (const auto &entry : node)
        {
            size_t index = 0;
            double value = 0.0;
            entry.load_key(&index);
            entry.load(&value);
            table.values[index] = value;
        }
    }
    else
    {
        double value = 0.0;
        node.load(&value);
        table.values[0] = value;
    }
    if (table.values.empty())
    {
        throw YamlDescriptionParsingError(
                "Tile-count cost table must not be empty", parser, node);
    }
    return table;
}

sanafe::SyncProtocol sanafe::yaml_parse_sync_protocol(
        const std::string_view &sync_protocol_str)
{
    sanafe::SyncProtocol sync_protocol{sanafe::SyncProtocol::sync_barrier};

    if (sync_protocol_str == "clock")
    {
        sync_protocol = sanafe::SyncProtocol::sync_clock;
    }
    else if (sync_protocol_str == "barrier")
    {
        sync_protocol = sanafe::SyncProtocol::sync_barrier;
    }
    else if (sync_protocol_str == "neuroscale")
    {
        sync_protocol = sanafe::SyncProtocol::sync_neuroscale;
    }
    else
    {
        INFO("Error: Sync protocol %s not recognized, default is 'barrier'.\n",
                std::string(sync_protocol_str).c_str());
    }

    return sync_protocol;
}

std::map<size_t, sanafe::CoreConfiguration> &sanafe::parsed_core_templates()
{
    // Valid only while one architecture file is being parsed
    thread_local std::map<size_t, CoreConfiguration> templates;
    return templates;
}

sanafe::Architecture sanafe::description_parse_arch_section_yaml(
        const ryml::Parser &parser, const ryml::ConstNodeRef arch_node)
{
    // Clear at the beginning just in case there's any stale cached templates
    //  E.g., from a previously failed run in a persistent Python env
    parsed_core_templates().clear();
    if (arch_node.invalid())
    {
        throw YamlDescriptionParsingError(
                "No top-level architecture section defined.\n", parser,
                arch_node);
    }
    std::string arch_name;
    arch_node["name"].load(&arch_name);
    if (arch_name.find('[') != std::string::npos)
    {
        throw YamlDescriptionParsingError(
                "Multiple architectures not supported", parser, arch_node);
    }
    const NetworkOnChipConfiguration noc =
            description_parse_noc_configuration_yaml(
                    parser, arch_node["attributes"]);
    Architecture new_arch(std::move(arch_name), noc);
    if (!arch_node.find_child("tile").invalid())
    {
        const ryml::ConstNodeRef tiles = arch_node["tile"];
        const bool is_list_of_tiles = tiles.is_seq();
        if (is_list_of_tiles)
        {
            for (const auto &tile : tiles)
            {
                description_parse_tile_section_yaml(parser, tile, new_arch);
            }
        }
        else // Only one tile defined
        {
            description_parse_tile_section_yaml(parser, tiles, new_arch);
        }
    }
    else
    {
        throw YamlDescriptionParsingError(
                "No tile section defined", parser, arch_node);
    }

    parsed_core_templates().clear();
    return new_arch;
}

sanafe::Architecture sanafe::description_parse_arch_file_yaml(std::ifstream &fp)
{
    if (!fp.is_open())
    {
        throw std::runtime_error("Error opening file\n");
    }
    // Get file size
    fp.seekg(0, std::ios::end);
    const std::streampos file_size = fp.tellg();
    fp.seekg(0, std::ios::beg);
    if (file_size < 0)
    {
        throw std::runtime_error("Error reading file size");
    }

    // Allocate memory
    std::string file_content;
    file_content.reserve(static_cast<size_t>(file_size));

    // Read the file
    file_content.assign((std::istreambuf_iterator<char>(fp)),
            std::istreambuf_iterator<char>());
    fp.close();

    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    INFO("Loading YAML information from file.\n");
    ryml::Tree top_level_yaml =
            ryml::parse_in_place(&parser, file_content.data());
    // NOLINTEND(misc-include-cleaner)
    INFO("YAML information loaded from file.\n");

    if (top_level_yaml["architecture"].invalid())
    {
        throw YamlDescriptionParsingError(
                "No architecture section defined", parser, top_level_yaml);
    }
    return description_parse_arch_section_yaml(
            parser, top_level_yaml["architecture"]);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
