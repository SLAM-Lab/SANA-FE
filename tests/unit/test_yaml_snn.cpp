#include <gtest/gtest.h> // NOLINT(build/include_subdir)

#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "arch.hpp"
#include "network.hpp"
#include "yaml_common.hpp"
#include "yaml_snn.hpp"

// any helper functions go here
namespace
{
// NOLINTBEGIN(misc-include-cleaner)
ryml::Tree parse_yaml_snippet(std::string &yaml_text, ryml::Parser &parser)
{
    ryml::Tree tree = ryml::parse_in_place(&parser, yaml_text.data());
    return tree;
}
}
// NOLINTEND(misc-include-cleaner)

TEST(YamlSnnTest, ParseEdgeDescription_Valid)
{
    std::string edge_description = R"(A.1 -> B.2)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(edge_description, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    auto [src, tgt] = sanafe::description_parse_edge_description(
            edge_description, parser, node);

    EXPECT_EQ(src.group_name, "A");
    EXPECT_EQ(src.neuron_offset, 1);
    EXPECT_EQ(tgt.group_name, "B");
    EXPECT_EQ(tgt.neuron_offset, 2);
}

TEST(YamlSnnTest, ParseEdgeDescription_MissingDotThrows)
{
    std::string placeholder_yaml = R"(p)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(placeholder_yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::description_parse_edge_description(
                         "A -> B.2", parser, node),
            sanafe::YamlDescriptionParsingError);
    EXPECT_THROW(sanafe::description_parse_edge_description(
                         "A.1 -> B", parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseEdgeDescription_ExtremeWhitespace)
{
    std::string placeholder_yaml = R"(p)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(placeholder_yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    auto [src, tgt] = sanafe::description_parse_edge_description(
            "\n\t  A.1  \r\n  ->  \t\n  B.2  \r\n\t", parser, node);

    EXPECT_EQ(src.group_name, "A");
    EXPECT_EQ(src.neuron_offset, 1);
    EXPECT_EQ(tgt.group_name, "B");
    EXPECT_EQ(tgt.neuron_offset, 2);
}

TEST(YamlSnnTest, CountNeurons_WithGapsThrows)
{
    // Ids must be contiguous from 0; a gap is a clear error rather than a
    //  group whose size doesn't match its ids
    std::string yaml = R"(
- 0..2
- 5
- 10..12
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    ryml::Tree tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    EXPECT_THROW(sanafe::description_count_neurons(parser, node),
            std::invalid_argument);
}

TEST(YamlSnnTest, CountNeurons_WithRangesAndSingles)
{
    // A neuron may appear in more than one entry (an override); the group
    //  size comes from the highest id
    std::string yaml = R"(
- 0..2
- 1
- 3
- 4..6
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    ryml::Tree tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    const auto count = sanafe::description_count_neurons(parser, node);
    EXPECT_EQ(count, 7); // 0..6, with neuron 1 listed twice
}

TEST(YamlSnnTest, CountNeurons_InvalidFormatThrows)
{
    std::string yaml = R"(
invalid: stuff
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    EXPECT_THROW(sanafe::description_count_neurons(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNeuronSimAttributesListOfMapsFlow)
{
    std::string yaml = R"(
- log_spikes: True
- log_potential: True
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    auto config = sanafe::yaml_parse_neuron_attributes(parser, node);
    EXPECT_EQ(config.log_spikes, true);
    EXPECT_EQ(config.log_potential, true);
    // Other attributes should be unset
    EXPECT_EQ(config.default_synapse_hw_name, std::nullopt);
}

TEST(YamlSnnTest, ParseNeuronSimAttributesMapFlow)
{
    std::string yaml = R"(
log_spikes: True
log_potential: False
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    auto config = sanafe::yaml_parse_neuron_attributes(parser, node);
    EXPECT_EQ(config.log_spikes, true);
    EXPECT_EQ(config.log_potential, false);
    // Other attributes should be unset
    EXPECT_EQ(config.default_synapse_hw_name, std::nullopt);
}

TEST(YamlSnnTest, ParseNeuronSimAttributesListOfMapsInline)
{
    std::string yaml = R"(
[log_spikes: True, log_potential: True]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    auto config = sanafe::yaml_parse_neuron_attributes(parser, node);
    EXPECT_EQ(config.log_spikes, true);
    EXPECT_EQ(config.log_potential, true);
    // Other attributes should be unset
    EXPECT_EQ(config.default_synapse_hw_name, std::nullopt);
}

TEST(YamlSnnTest, ParseNeuronSimAttributesMapInline)
{
    std::string yaml = R"(
{log_spikes: True, log_potential: False}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    auto config = sanafe::yaml_parse_neuron_attributes(parser, node);
    // NOLINTEND(misc-include-cleaner)
    EXPECT_EQ(config.log_spikes, true);
    EXPECT_EQ(config.log_potential, false);
    // Other attributes should be unset
    EXPECT_EQ(config.default_synapse_hw_name, std::nullopt);
}

TEST(YamlSnnTest, ParseFullNetworkSection)
{
    std::string yaml = R"(
  name: example
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input.0 -> Output.0: [weight: -1.0]
    - Input.1 -> Output.1: [weight: -2.0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    sanafe::SpikingNetwork net =
            sanafe::yaml_parse_network_section(parser, node);
    ASSERT_EQ(net.groups.size(), 2);
    ASSERT_TRUE(net.groups.find("Input") != net.groups.end());
    ASSERT_TRUE(net.groups.find("Output") != net.groups.end());

    EXPECT_EQ(net.groups.at("Input").neurons.size(), 2);
    EXPECT_EQ(net.groups.at("Output").neurons.size(), 2);

    const auto &input0 = net.groups.at("Input").neurons[0];
    const auto &input1 = net.groups.at("Input").neurons[1];

    ASSERT_EQ(input0.edges_out.size(), 1);
    ASSERT_EQ(input1.edges_out.size(), 1);

    EXPECT_EQ(input0.edges_out[0].post_neuron.group_name, "Output");
    EXPECT_EQ(input1.edges_out[0].post_neuron.group_name, "Output");

    EXPECT_EQ(input0.edges_out[0].post_neuron.neuron_offset, 0);
    EXPECT_EQ(input1.edges_out[0].post_neuron.neuron_offset, 1);
}

TEST(YamlSnnTest, ParseNetworkSection_InvalidFormatThrows)
{
    std::string yaml = R"(
  name: example
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input.0 -> Output.0: [weight: -1.0]
    - Input.1 -> Output.1: [weight: -2.0]
    - oops: [weight: -3.0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseMultipleNetworks)
{
    std::string yaml = R"(
  name: example[0..2]
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input.0 -> Output.0: [weight: -1.0]
    - Input.1 -> Output.1: [weight: -2.0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, WriteEdgeFormat)
{
    const sanafe::NeuronAddress src{"A", 1};
    const sanafe::NeuronAddress tgt{"B", 2};
    sanafe::Connection conn(0);
    conn.pre_neuron = src;
    conn.post_neuron = tgt;

    EXPECT_EQ(sanafe::write_edge_format(conn), "A.1 -> B.2");
}

TEST(YamlSnnTest, SerializeNetworkToYaml)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    // FAIL() << "Current path: " << path.string() + "/arch/example_snn.yaml";
    sanafe::Architecture arch =
            sanafe::load_arch((path / "arch" / "example_chip.yaml").string());
    const sanafe::SpikingNetwork net = sanafe::load_net(
            (path / "snn" / "example_snn.yaml").string(), arch);
    // FAIL() << "loaded network\n";
    const std::filesystem::path output_path = path / "tests/output.yaml";
    // FAIL() << "opening output path: " << output_path.string();
    net.save(output_path);

    // Now read back the file and check if it matches the original
    sanafe::SpikingNetwork loaded_net = sanafe::load_net(output_path, arch);
    ASSERT_EQ(loaded_net.groups.size(), 2);
    ASSERT_TRUE(loaded_net.groups.find("in") != loaded_net.groups.end());
    ASSERT_TRUE(loaded_net.groups.find("out") != loaded_net.groups.end());

    EXPECT_EQ(loaded_net.groups.at("in").neurons.size(), 2);
    EXPECT_EQ(loaded_net.groups.at("out").neurons.size(), 2);

    const auto &input0 = loaded_net.groups.at("in").neurons[0];
    const auto &input1 = loaded_net.groups.at("in").neurons[1];

    ASSERT_EQ(input0.edges_out.size(), 2);
    ASSERT_EQ(input1.edges_out.size(), 2);

    EXPECT_EQ(input0.edges_out[0].post_neuron.group_name, "out");
    EXPECT_EQ(input0.edges_out[1].post_neuron.group_name, "out");
    EXPECT_EQ(input1.edges_out[0].post_neuron.group_name, "out");
    EXPECT_EQ(input1.edges_out[1].post_neuron.group_name, "out");

    EXPECT_EQ(input0.edges_out[0].post_neuron.neuron_offset, 0);
    EXPECT_EQ(input0.edges_out[1].post_neuron.neuron_offset, 1);
    EXPECT_EQ(input1.edges_out[0].post_neuron.neuron_offset, 0);
    EXPECT_EQ(input1.edges_out[1].post_neuron.neuron_offset, 1);

    EXPECT_DOUBLE_EQ(input0.edges_out[0].attributes.synapse_map().at("weight"), -1.0);
    EXPECT_DOUBLE_EQ(input0.edges_out[1].attributes.synapse_map().at("weight"), 2.0);
    EXPECT_DOUBLE_EQ(input1.edges_out[0].attributes.synapse_map().at("weight"), 1.0);
    EXPECT_DOUBLE_EQ(input1.edges_out[1].attributes.synapse_map().at("weight"), 3.0);

    std::filesystem::remove(output_path); // Clean up the output file
}

TEST(YamlSnnTest, SerializeEdgeAttributeKeys)
{
    // Edge attribute keys must remain valid until the YAML tree is emitted
    sanafe::SpikingNetwork net("test");
    const sanafe::NeuronConfiguration config{};
    sanafe::NeuronGroup &group = net.create_neuron_group("a", 3, config);
    for (size_t dest = 1; dest < 3; ++dest)
    {
        sanafe::Neuron &src = group.neurons[0];
        const size_t idx = src.connect_to_neuron(group.neurons[dest]);
        sanafe::ModelAttribute weight;
        weight.value = 1.5;
        sanafe::ModelAttribute delay;
        delay.value = 2;
        src.edges_out[idx].attributes.set_synapse("weight", weight);
        src.edges_out[idx].attributes.set_dendrite("delay", delay);
        sanafe::ModelAttribute item = delay;
        item.name = "inner";
        sanafe::ModelAttribute list;
        list.value = std::vector<sanafe::ModelAttribute>{item};
        src.edges_out[idx].attributes.set_dendrite("list", list);
    }

    const std::filesystem::path output_path =
            std::filesystem::temp_directory_path() / "sanafe_edge_keys.yaml";
    std::filesystem::remove(output_path);
    sanafe::yaml_write_network(output_path, net);
    std::ifstream file(output_path);
    const std::string contents{std::istreambuf_iterator<char>(file),
            std::istreambuf_iterator<char>()};
    std::filesystem::remove(output_path);

    for (const char *edge : {"a.0 -> a.1", "a.0 -> a.2"})
    {
        EXPECT_NE(contents.find(std::string(edge) +
                          ": {weight: 1.5,delay: 2,list: [{inner: 2}]}"),
                std::string::npos)
                << contents;
    }
}

TEST(YamlSnnTest, ParseEdgeDescription_NoArrowThrows)
{
    std::string edge_description = R"(A.1 B.2)";

    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(edge_description, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::description_parse_edge_description(
                         edge_description, parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseEdgeDescription_HyperedgeNoNeuronOffset)
{
    std::string edge_description = R"(A -> B)";

    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(edge_description, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    auto [src, tgt] = sanafe::description_parse_edge_description(
            edge_description, parser, node);

    EXPECT_EQ(src.group_name, "A");
    EXPECT_FALSE(src.neuron_offset.has_value());
    EXPECT_EQ(tgt.group_name, "B");
    EXPECT_FALSE(tgt.neuron_offset.has_value());
}

TEST(YamlSnnTest, ParseEdgeDescription_WithWhitespace)
{
    std::string edge_description = R"(A.1  ->  B.2)";

    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    // Enable location tracking for helpful error prints
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(edge_description, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    auto [src, tgt] = sanafe::description_parse_edge_description(
            edge_description, parser, node);

    EXPECT_EQ(src.group_name, "A");
    EXPECT_EQ(src.neuron_offset, 1);
    EXPECT_EQ(tgt.group_name, "B");
    EXPECT_EQ(tgt.neuron_offset, 2);
}

TEST(YamlSnnTest, CountNeurons_MapFormatThrows)
{
    std::string yaml = R"(
0:
  1:
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::description_count_neurons(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, CountNeurons_NestedMapInList)
{
    std::string yaml = R"(
- 0: {attr: value}
- 1: {attr: value}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    const auto count = sanafe::description_count_neurons(parser, node);
    EXPECT_EQ(count, 2);
}

TEST(YamlSnnTest, ParseNeuronAttributes_HardwareUnits)
{
    std::string yaml = R"(
synapse_hw_name: syn_unit_1
dendrite_hw_name: dend_unit_1
soma_hw_name: soma_unit_1
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    auto config = sanafe::yaml_parse_neuron_attributes(parser, node);
    EXPECT_EQ(config.default_synapse_hw_name, "syn_unit_1");
    EXPECT_EQ(config.dendrite_hw_name, "dend_unit_1");
    EXPECT_EQ(config.soma_hw_name, "soma_unit_1");
}

TEST(YamlSnnTest, ParseNeuronAttributes_UnitSpecificModelAttributes)
{
    std::string yaml = R"(
shared_attr: 1.0
dendrite:
  dend_specific: 2.0
soma:
  soma_specific: 3.0
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    auto config = sanafe::yaml_parse_neuron_attributes(parser, node);

    ASSERT_TRUE(config.model_attributes.find("shared_attr") !=
            config.model_attributes.end());
    EXPECT_TRUE(config.model_attributes.at("shared_attr").forward_to_dendrite);
    EXPECT_TRUE(config.model_attributes.at("shared_attr").forward_to_soma);

    ASSERT_TRUE(config.model_attributes.find("dend_specific") !=
            config.model_attributes.end());
    EXPECT_FALSE(
            config.model_attributes.at("dend_specific").forward_to_synapse);
    EXPECT_FALSE(config.model_attributes.at("dend_specific").forward_to_soma);

    ASSERT_TRUE(config.model_attributes.find("soma_specific") !=
            config.model_attributes.end());
    EXPECT_FALSE(
            config.model_attributes.at("soma_specific").forward_to_synapse);
    EXPECT_FALSE(
            config.model_attributes.at("soma_specific").forward_to_dendrite);
}

TEST(YamlSnnTest, ParseNeuronSection_InvalidNeuronId)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
        - 5: {weight: 1.0}
  edges: []
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            std::invalid_argument);
}

TEST(YamlSnnTest, ParseNetworkSection_MissingGroupsThrows)
{
    std::string yaml = R"(
  name: example
  edges: []
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNetworkSection_MissingEdgesThrows)
{
    std::string yaml = R"(
  name: example
  groups:
    - name: Input
      neurons:
        - 0
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNeuronConnection_InvalidSourceGroup)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Output
      neurons:
        - 0
  edges:
    - Invalid.0 -> Output.0: {}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNeuronConnection_InvalidTargetGroup)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0
  edges:
    - Input.0 -> Invalid.0: {}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNeuronConnection_OutOfBoundsNeuronId)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0
    - name: Output
      neurons:
        - 0
  edges:
    - Input.5 -> Output.0: {}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseHyperedge_NoTypeThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input -> Output: {weight: 1.0}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)
    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseHyperedge_InvalidTypeThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input -> Output: {type: invalid_type}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseEdgeAttributes_UnitSpecific)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0
    - name: Output
      neurons:
        - 0
  edges:
    - Input.0 -> Output.0:
        synapse:
          weight: 1.5
        dendrite:
          delay: 2
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    sanafe::SpikingNetwork net =
            sanafe::yaml_parse_network_section(parser, node);

    const auto &conn = net.groups.at("Input").neurons[0].edges_out[0];
    EXPECT_DOUBLE_EQ(conn.attributes.synapse_map().at("weight"), 1.5);
    EXPECT_EQ(static_cast<int>(conn.attributes.dendrite_map().at("delay")), 2);
}

TEST(YamlSnnTest, ParseMappingSection_InvalidNeuronGroup)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    std::string yaml = R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0
  edges: []
mappings:
  - InvalidGroup.0: {core: 0.0}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    // NOLINTEND(misc-include-cleaner)

    auto snn = sanafe::yaml_parse_network_section(parser, tree["network"]);
    EXPECT_THROW(sanafe::description_parse_mapping_section_yaml(
                         parser, tree["mappings"], arch, snn),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseMappingSection_OutOfBoundsTile)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    std::string yaml = R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0
  edges: []
mappings:
  - Input.0: {core: 999.0}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    // NOLINTEND(misc-include-cleaner)

    auto snn = sanafe::yaml_parse_network_section(parser, tree["network"]);
    EXPECT_THROW(sanafe::description_parse_mapping_section_yaml(
                         parser, tree["mappings"], arch, snn),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseMappingSection_NeuronRange)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    std::string yaml = R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0..2
  edges: []
mappings:
  - Input.0..2: {core: 0.0}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    // NOLINTEND(misc-include-cleaner)

    sanafe::SpikingNetwork net =
            sanafe::yaml_parse_network_section(parser, tree["network"]);

    EXPECT_NO_THROW(sanafe::description_parse_mapping_section_yaml(
            parser, tree["mappings"], arch, net));

    EXPECT_TRUE(net.groups.at("Input").neurons[0].core_address.has_value());
    EXPECT_TRUE(net.groups.at("Input").neurons[1].core_address.has_value());
    EXPECT_TRUE(net.groups.at("Input").neurons[2].core_address.has_value());
}

TEST(YamlSnnTest, ParseHyperedgeType_FromSequence)
{
    // Tests type extraction from a sequence of attributes
    std::string yaml = R"(
- type: dense
- weight: [1.0, 2.0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    const auto type = sanafe::description_parse_hyperedge_type(parser, node);
    EXPECT_EQ(type, "dense");
}

TEST(YamlSnnTest, ParseConv2dHyperedge_AllParameters)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..8
    - name: Output
      neurons:
        - 0..3
  edges:
    - Input -> Output:
        type: conv2d
        input_height: 3
        input_width: 3
        input_channels: 1
        kernel_height: 2
        kernel_width: 2
        kernel_count: 1
        stride_height: 1
        stride_width: 1
        weight: [1.0, 2.0, 3.0, 4.0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_NO_THROW(sanafe::yaml_parse_network_section(parser, node));
}

TEST(YamlSnnTest, ParseDenseHyperedge_NonListAttributeThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input -> Output:
        type: dense
        weight: 1.0
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseSparseHyperedge_InvalidPairFormat)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input -> Output:
        type: sparse
        source_target_pairs: [[0, 1, 2]]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseSparseHyperedge_NonListPairsThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input -> Output:
        type: sparse
        source_target_pairs: "not a list"
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseSparseHyperedge_InvalidPairTypeThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
    - name: Output
      neurons:
        - 0..1
  edges:
    - Input -> Output:
        type: sparse
        source_target_pairs: [0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNetworkFile_FileNotOpen)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    // Intentionally use unopened/bad stream
    std::ifstream bad_stream; // NOLINT(cppcoreguidelines-init-variables)
    EXPECT_THROW(sanafe::yaml_parse_network_file(bad_stream, arch),
            std::runtime_error);
}
TEST(YamlSnnTest, ParseNetworkFile_MissingNetworkSection)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    const std::filesystem::path test_file =
            path / "tests" / "missing_network_section.yaml";

    // Create temporary file without 'network' section
    std::ofstream out(test_file);
    out << R"(
some_other_section:
  data: value
mappings: []
)";
    out.close();

    std::ifstream fp(test_file);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    EXPECT_THROW(sanafe::yaml_parse_network_file(fp, arch),
            sanafe::YamlDescriptionParsingError);

    fp.close();
    std::filesystem::remove(test_file);
}

TEST(YamlSnnTest, ParseNetworkFile_MissingMappingsSection)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    const std::filesystem::path test_file =
            path / "tests" / "missing_mappings_section.yaml";

    // Create temporary file without 'mappings' section
    std::ofstream out(test_file);
    out << R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0
  edges: []
)";
    out.close();

    std::ifstream fp(test_file);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    EXPECT_THROW(sanafe::yaml_parse_network_file(fp, arch),
            sanafe::YamlDescriptionParsingError);

    fp.close();
    std::filesystem::remove(test_file);
}

TEST(YamlSnnTest, ParseNetworkFile_InvalidTopLevelFormat)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    const std::filesystem::path test_file = path / "tests/invalid_format.yaml";

    // Create file with non-map top level (should be a map)
    std::ofstream out(test_file);
    out << "- item1\n- item2\n"; // List instead of map
    out.close();

    std::ifstream fp(test_file);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    EXPECT_THROW(sanafe::yaml_parse_network_file(fp, arch),
            sanafe::YamlDescriptionParsingError);

    fp.close();
    std::filesystem::remove(test_file);
}

TEST(YamlSnnTest, WriteMappings_NeuronNotMapped)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    const sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    sanafe::SpikingNetwork net("test");
    net.create_neuron_group("TestGroup", 1, {});
    // Don't map the neuron

    const std::filesystem::path output_path =
            path / "tests" / "unmapped_output.yaml";

    EXPECT_THROW(sanafe::yaml_write_mappings_file(output_path, net),
            std::runtime_error);
}

TEST(YamlSnnTest, ParseNeuronGroup_NoNeuronsSection)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: BadGroup
      attributes: {}
  edges: []
)";
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNeuronGroup_EmptyName)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: ""
      neurons:
        - 0
  edges: []
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_NO_THROW(sanafe::yaml_parse_network_section(parser, node));
}

TEST(YamlSnnTest, ParseMappingInfo_AllHardwareUnits)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    std::string yaml = R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0
  edges: []
mappings:
  - Input.0:
      core: 0.0
      synapse: syn1
      dendrite: dend1
      soma: soma1
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    // NOLINTEND(misc-include-cleaner)

    sanafe::SpikingNetwork net =
            sanafe::yaml_parse_network_section(parser, tree["network"]);

    sanafe::description_parse_mapping_section_yaml(
            parser, tree["mappings"], arch, net);

    const auto &neuron = net.groups.at("Input").neurons[0];
    EXPECT_EQ(neuron.default_synapse_hw_name, "syn1");
    EXPECT_EQ(neuron.dendrite_hw_name, "dend1");
    EXPECT_EQ(neuron.soma_hw_name, "soma1");
}

TEST(YamlSnnTest, ParseMappingSection_NotSequenceThrows)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch((path / "arch" / "example_chip.yaml").string());

    std::string yaml = R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0
  edges: []
mappings:
  not_a_sequence: value
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    // NOLINTEND(misc-include-cleaner)

    sanafe::SpikingNetwork net =
            sanafe::yaml_parse_network_section(parser, tree["network"]);

    EXPECT_THROW(sanafe::description_parse_mapping_section_yaml(
                         parser, tree["mappings"], arch, net),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseMapping_MultipleEntriesThrows)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    std::string yaml = R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0..1
  edges: []
mappings:
  - Input.0: {core: 0.0}
    Input.1: {core: 0.1}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    // NOLINTEND(misc-include-cleaner)

    sanafe::SpikingNetwork net =
            sanafe::yaml_parse_network_section(parser, tree["network"]);

    EXPECT_THROW(sanafe::description_parse_mapping_section_yaml(
                         parser, tree["mappings"], arch, net),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseEdgesSection_NotSequenceThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0
  edges:
    not_a_list: value
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNeuronSection_NotSequenceThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        not_a_list: value
  edges: []
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

TEST(YamlSnnTest, ParseNeuronGroupSection_NotSequenceThrows)
{
    std::string yaml = R"(
  name: test
  groups:
    not_a_list: value
  edges: []
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            sanafe::YamlDescriptionParsingError);
}

// Additional file-based IO tests, which are slightly more involved
TEST(YamlSnnTest, WriteNetwork_EmptyNetworkName)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch((path / "arch" / "example_chip.yaml").string());

    sanafe::SpikingNetwork net("");
    auto &group = net.create_neuron_group("TestGroup", 1, {});

    // Must map the neuron before saving
    const sanafe::TileConfiguration &tile = arch.tiles[0];
    const sanafe::CoreConfiguration &core = tile.cores[0];
    group.neurons[0].map_to_core(core);

    const std::filesystem::path output_path =
            std::filesystem::path(SANAFE_ROOT_PATH) /
            "tests/empty_name_output.yaml";
    EXPECT_NO_THROW(net.save(output_path));

    std::ifstream file(output_path);
    const std::string content{std::istreambuf_iterator<char>(file),
            std::istreambuf_iterator<char>()};
    EXPECT_TRUE(content.find("name: \" \"") != std::string::npos ||
            content.find("name: ' '") != std::string::npos);

    file.close();
    std::filesystem::remove(output_path);
}

TEST(YamlSnnTest, WriteNetwork_ExistingFileWithInvalidYAML)
{
    const std::filesystem::path output_path =
            std::filesystem::path(SANAFE_ROOT_PATH) / "tests" /
            "invalid_yaml.yaml";

    // Create file with invalid YAML
    std::ofstream file(output_path);
    file << "this is not valid: yaml: content\n[[[";
    file.close();

    sanafe::SpikingNetwork net("test");
    net.create_neuron_group("TestGroup", 1, {});

    EXPECT_THROW(net.save(output_path), std::runtime_error);

    std::filesystem::remove(output_path);
}

TEST(YamlSnnTest, SerializeNeuronRuns_MultipleRuns)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    sanafe::SpikingNetwork net("test");
    auto &group = net.create_neuron_group("TestGrp", 5, {});

    // Create pattern: [same][same][different][same][same]
    group.neurons[0].model_attributes["attr"].value = 1.0;
    group.neurons[1].model_attributes["attr"].value = 1.0;
    group.neurons[2].model_attributes["attr"].value = 2.0;
    group.neurons[3].model_attributes["attr"].value = 3.0;
    group.neurons[4].model_attributes["attr"].value = 3.0;

    const sanafe::TileConfiguration &tile = arch.tiles[0];
    const sanafe::CoreConfiguration &core = tile.cores[0];
    for (auto &neuron : group.neurons)
    {
        neuron.map_to_core(core);
    }

    const std::filesystem::path output_path =
            path / "tests/neuron_runs_test.yaml";
    net.save(output_path);

    // Reload and verify all attributes preserved correctly
    sanafe::SpikingNetwork loaded = sanafe::load_net(output_path, arch);
    EXPECT_DOUBLE_EQ(
            loaded.groups.at("TestGrp").neurons[0].model_attributes.at("attr"),
            1.0);
    EXPECT_DOUBLE_EQ(
            loaded.groups.at("TestGrp").neurons[1].model_attributes.at("attr"),
            1.0);
    EXPECT_DOUBLE_EQ(
            loaded.groups.at("TestGrp").neurons[2].model_attributes.at("attr"),
            2.0);
    EXPECT_DOUBLE_EQ(
            loaded.groups.at("TestGrp").neurons[3].model_attributes.at("attr"),
            3.0);
    EXPECT_DOUBLE_EQ(
            loaded.groups.at("TestGrp").neurons[4].model_attributes.at("attr"),
            3.0);

    std::filesystem::remove(output_path);
}

TEST(YamlSnnTest, WriteNetwork_PreservesOtherSections)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    const std::filesystem::path output_path =
            path / "tests/preserve_sections_test.yaml";

    // Create file with custom section
    std::ofstream out(output_path);
    out << R"(
custom_section:
  data: should_be_preserved
network:
  name: old
  groups: []
  edges: []
)";
    out.close();

    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    sanafe::SpikingNetwork net("new");
    auto &group = net.create_neuron_group("TestGroup", 1, {});

    const sanafe::TileConfiguration &tile = arch.tiles[0];
    const sanafe::CoreConfiguration &core = tile.cores[0];
    group.neurons[0].map_to_core(core);

    net.save(output_path);

    // Verify custom section preserved and network updated
    std::ifstream file(output_path);
    const std::string content{std::istreambuf_iterator<char>(file),
            std::istreambuf_iterator<char>()};
    file.close();

    EXPECT_TRUE(content.find("custom_section") != std::string::npos);
    EXPECT_TRUE(content.find("should_be_preserved") != std::string::npos);
    EXPECT_TRUE(content.find("name: new") != std::string::npos);

    std::filesystem::remove(output_path);
}

TEST(YamlSnnTest, WriteMappings_PreservesNetworkSection)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    const std::filesystem::path output_path =
            path / "tests/preserve_network_test.yaml";

    // Create file with network section
    std::ofstream out(output_path);
    out << R"(
network:
  name: important_network
  groups:
    - name: Input
      neurons:
        - 0
  edges: []
mappings:
  - Input.0: {core: 0.0}
)";
    out.close();

    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");
    const sanafe::SpikingNetwork net = sanafe::load_net(output_path, arch);

    // Save just mappings (which calls yaml_write_mappings_file)
    sanafe::yaml_write_mappings_file(output_path, net);

    // Verify network section still exists
    std::ifstream file(output_path);
    const std::string content{std::istreambuf_iterator<char>(file),
            std::istreambuf_iterator<char>()};
    file.close();

    EXPECT_TRUE(content.find("network:") != std::string::npos);
    EXPECT_TRUE(content.find("important_network") != std::string::npos);

    std::filesystem::remove(output_path);
}

TEST(YamlSnnTest, ParseMapping_AllNeuronsInGroup)
{
    const std::filesystem::path path(SANAFE_ROOT_PATH);
    sanafe::Architecture arch =
            sanafe::load_arch(path.string() + "/arch/example_chip.yaml");

    std::string yaml = R"(
network:
  name: test
  groups:
    - name: Input
      neurons:
        - 0..2
  edges: []
mappings:
  - Input: {core: 0.0}
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    // NOLINTEND(misc-include-cleaner)

    sanafe::SpikingNetwork net =
            sanafe::yaml_parse_network_section(parser, tree["network"]);

    sanafe::description_parse_mapping_section_yaml(
            parser, tree["mappings"], arch, net);

    // All three neurons should be mapped
    EXPECT_TRUE(net.groups.at("Input").neurons[0].core_address.has_value());
    EXPECT_TRUE(net.groups.at("Input").neurons[1].core_address.has_value());
    EXPECT_TRUE(net.groups.at("Input").neurons[2].core_address.has_value());
}

TEST(YamlSnnTest, Conv2D_WrongOutputNeuronCount)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..8  # 3x3 input
    - name: Output
      neurons:
        - 0..2  # Wrong size! Should be 4 for 2x2 output
  edges:
    - Input -> Output:
        type: conv2d
        input_height: 3
        input_width: 3
        input_channels: 1
        kernel_height: 2
        kernel_width: 2
        kernel_count: 1
        stride_height: 1
        stride_width: 1
        weight: [1.0, 2.0, 3.0, 4.0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            std::invalid_argument);
}

TEST(YamlSnnTest, Conv2D_WrongInputNeuronCount)
{
    std::string yaml = R"(
  name: test
  groups:
    - name: Input
      neurons:
        - 0..7  # Wrong size! Should be 9 for 3x3
    - name: Output
      neurons:
        - 0..3  # 2x2 output
  edges:
    - Input -> Output:
        type: conv2d
        input_height: 3
        input_width: 3
        input_channels: 1
        kernel_height: 2
        kernel_width: 2
        kernel_count: 1
        stride_height: 1
        stride_width: 1
        weight: [1.0, 2.0, 3.0, 4.0]
)";
    // NOLINTBEGIN(misc-include-cleaner)
    ryml::EventHandlerTree event_handler = {};
    ryml::Parser parser(&event_handler, ryml::ParserOptions().locations(true));
    auto tree = parse_yaml_snippet(yaml, parser);
    auto node = tree.rootref();
    // NOLINTEND(misc-include-cleaner)

    EXPECT_THROW(sanafe::yaml_parse_network_section(parser, node),
            std::invalid_argument);
}
