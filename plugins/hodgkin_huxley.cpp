// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
// hodgkin_huxley.cpp
//
// Plugin implementation of the Hodgkin-Huxley neuron model. Implemented by
//  Robin Sam.
//
// Model inspired by this paper: https://ieeexplore.ieee.org/document/9235538
//  and this textbook: https://mrgreene09.github.io/computational-neuroscience-textbook
#include <cmath>
#include <cstring>
#include <optional>
#include <string>

#include "attribute.hpp"
#include "mapped.hpp"
#include "pipeline.hpp"
#include "print.hpp"

class HodgkinHuxley : public sanafe::SomaUnit
{
    // HodgkinHuxley specific
public:
    // system variables
    double C_m{
            10.0}; // Effective capacitance per area of membrane; default is 1
    double g_Na{1200.0}; // Conductance of sodium
    double g_K{360.0}; // Conductance of potassium
    double g_L{3.0}; // Conductance of leak channel
    double V_Na{50.0}; // Reverse potential of sodium
    double V_K{-77.0}; // Reverse potential of potassium
    double V_L{-54.387}; // Reverse potential of leak channel
    double dt{0.1};
    static constexpr double V_rest{-65.0}; // Initial membrane potential

    // main parameters
    double V{V_rest};
    double prev_V{V_rest}; // Membrane potential
    double I{}; // Stimulation current per area
    double m{}; // m, n, h are coeff
    double n{};
    double h{};

    // internal results of various differential equations
    double alpha_m{};
    double alpha_n{};
    double alpha_h{};
    double beta_m{};
    double beta_n{};
    double beta_h{};

    double tau_m{0.0};
    double tau_n{0.0};
    double tau_h{0.0};
    double pm{};
    double pn{};
    double ph{};
    double denominator{0.0};
    double tau_V{0.0};
    double Vinf{0.0};

    HodgkinHuxley()
    {
        register_attributes({"m", "n", "h", "current", "V"});
        max_neurons = 1UL;
    }

    double get_potential(const size_t /*neuron_address*/) override
    {
        return V;
    }

    void reset() override
    {
        prev_V = V_rest;
        V = V_rest;
        m = 0.0;
        n = 0.0;
        h = 0.0;
        tau_n = 0.0;
        tau_m = 0.0;
        tau_h = 0.0;
        pm = 0.0;
        pn = 0.0;
        ph = 0.0;
        denominator = 0.0;
        tau_V = 0.0;
        Vinf = 0.0;
    }

    void set_attribute_hw(const std::string & /*attribute_name*/,
            const sanafe::ModelAttribute & /*param*/) override {};

    void set_attribute_neuron(const size_t /*neuron_address*/,
            const std::string &attribute_name,
            const sanafe::ModelAttribute &param) override
    {
        if (attribute_name == "m")
        {
            m = static_cast<double>(param);
        }
        else if (attribute_name == "n")
        {
            n = static_cast<double>(param);
        }
        else if (attribute_name == "h")
        {
            h = static_cast<double>(param);
        }
        else if (attribute_name == "current")
        {
            I = static_cast<double>(param);
        }
        else if (attribute_name == "V")
        {
            V = static_cast<double>(param);
            prev_V = V;
        }
    }

    sanafe::PipelineResult update(const size_t /*neuron_address*/,
            const std::optional<double> current_in,
            const long int /*timestep*/) override
    {
        sanafe::NeuronStatus status = sanafe::idle;

        // Calculate the change in potential since the last update e.g.
        //  integate inputs and apply any potential leak
        TRACE1(MODELS, "Updating potential, before:%f\n", V);

        const double d_n = V + 55.0;
        alpha_n = (std::fabs(d_n) < 1e-7) ?
                0.1 :
                (0.01 * d_n) / (1.0 - exp(-0.1 * d_n));
        const double d_m = V + 40.0;
        alpha_m = (std::fabs(d_m) < 1e-7) ?
                1.0 :
                (0.1 * d_m) / (1.0 - exp(-0.1 * d_m));
        alpha_h = 0.07 * exp(-0.05 * (V + 65));

        beta_n = 0.125 * exp(-0.01125 * (V + 55));
        beta_m = 4 * exp(-0.05556 * (V + 65));
        beta_h = 1 / (1 + exp(-0.1 * (V + 35)));

        tau_n = 1 / (alpha_n + beta_n);
        tau_m = 1 / (alpha_m + beta_m);
        tau_h = 1 / (alpha_h + beta_h);

        pm = alpha_m / (alpha_m + beta_m);
        pn = alpha_n / (alpha_n + beta_n);
        ph = alpha_h / (alpha_h + beta_h);

        denominator = g_L + g_K * (pow(n, 4)) + g_Na * (pow(m, 3) * h);
        tau_V = C_m / denominator;
        const double total_I = I + current_in.value_or(0.0);
        Vinf = ((g_L) *V_L + g_K * (pow(n, 4)) * V_K +
                       g_Na * (pow(m, 3)) * h * V_Na + total_I) /
                denominator;

        // update main parameters
        prev_V = V;
        V = Vinf + (V - Vinf) * exp(-1 * dt / tau_V);
        m = pm + (m - pm) * exp(-1 * dt / tau_m);
        n = pn + (n - pn) * exp(-1 * dt / tau_n);
        h = ph + (h - ph) * exp(-1 * dt / tau_h);

        // Check against threshold potential (for spiking)
        if ((prev_V < 25) && (V > 25))
        {
            // If voltage just crossed the 25 mV boundary, then
            //  spike
            status = sanafe::fired;
        }
        else
        {
            status = sanafe::updated;
        }

        INFO("Updating potential, after:%f\n", V);

        sanafe::PipelineResult update_result;
        update_result.status = status;
        return update_result;
    }
};

// the Class factories
extern "C" sanafe::PipelineUnit *create_hodgkin_huxley()
{
    TRACE1(MODELS, "Creating HH soma instance\n");
    return (sanafe::PipelineUnit *) new HodgkinHuxley();
}

extern "C" void destroy_hodgkin_huxley(sanafe::PipelineUnit *unit)
{
    delete unit;
}
