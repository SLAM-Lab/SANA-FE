"""
Copyright (c) 2026 - The University of Texas at Austin
This work was produced under contract #2317831 to National Technology and
Engineering Solutions of Sandia, LLC which is under contract
No. DE-NA0003525 with the U.S. Department of Energy.

Modified for my PhD progress review
"""
import csv
import yaml  # Only used by the disabled potential-probe analysis at the bottom
from matplotlib import pyplot as plt
import pandas as pd
import numpy as np

import os
import sys
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.abspath((os.path.join(SCRIPT_DIR, os.pardir, os.pardir)))
sys.path.insert(0, PROJECT_DIR)
import sanafe

ARCH_FILENAME = "loihi.yaml"
NETWORK_FILENAME = "dvs_gesture_32x32.net.tagged"
LOIHI_TIME_DATA_FILENAME = "loihi_gesture_32x32_time.csv"
LOIHI_ENERGY_DATA_FILENAME = "loihi_gesture_32x32_energy.csv"

NETWORK_DIR = os.path.join(PROJECT_DIR, "runs", "dvs", "loihi_gesture_32x32")
DVS_RUN_DIR = os.path.join(PROJECT_DIR, "runs", "dvs")
OUTPUT_DIR = os.path.join(PROJECT_DIR, "runs", "progressreview")

ARCH_PATH = os.path.join(PROJECT_DIR, "arch", ARCH_FILENAME)
GENERATED_NETWORK_PATH = os.path.join(DVS_RUN_DIR, NETWORK_FILENAME)
# Measured Loihi data is an input, so it stays with the original DVS runs
LOIHI_TIME_DATA_PATH = os.path.join(DVS_RUN_DIR, LOIHI_TIME_DATA_FILENAME)
LOIHI_ENERGY_DATA_PATH = os.path.join(DVS_RUN_DIR, LOIHI_ENERGY_DATA_FILENAME)

# Timing models to run. Plots use matplotlib's default color cycle for the
#  simulated results and black for the measured data
TIMING_MODELS = {
    "simple": {"label": "Analytical)",
               "short": "Analytical", "color": "C0", "marker": "x"},
    "detailed": {"label": "Semi-analytical",
                 "short": "Semi-analytical", "color": "C1", "marker": "+"},
}
MEASURED_LABEL = "Measured on Loihi"
MEASURED_SHORT_LABEL = "Measured"
MEASURED_COLOR = "k"

RUN_EXPERIMENTS = False
PLOT_EXPERIMENTS = True
EXPERIMENTS = ("time", "energy")  # Which results to plot
WRITE_MESSAGE_TRACE = True  # Message traces are large, disable if not needed
SHOW_PLOTS = True

TIMESTEPS = 128
FRAMES = 100

def output_path(filename):
    return os.path.join(OUTPUT_DIR, filename)


def sim_data_path(kind, timing_model):
    # kind is "time" or "energy"
    return output_path(f"sim_gesture_32x32_{kind}_{timing_model}.csv")


def parse_stats(stats):
    print("Parsing statistics")
    analysis = {}
    analysis["hops"] = stats.loc[:, "hops"]
    analysis["fired"] = stats.loc[:, "fired"]
    analysis["packets"] = stats.loc[:, "packets"]
    analysis["times"] = stats.loc[:, "sim_time"]
    analysis["total_energy"] = sum(stats.loc[:, "total_energy"])

    print("Finished parsing statistics")
    return analysis


def parse_loihi_spiketrains(total_timesteps):
    # Parse the CSV generated from the DVS gesture runs on Loihi
    #  The format is - first line is the neuron ID
    #  Second line is the timestep
    files = ("inputs.csv", "0Conv2D_15x15x16.csv", "1Conv2D_13x13x32.csv",
             "2Conv2D_11x11x64.csv", "3Conv2D_9x9x11.csv", "5Dense_11.csv")

    neurons = []
    timesteps = []

    for i in range(0, len(files)):
        f = files[i]
        path = os.path.join(DVS_RUN_DIR, "spiketrains", f)

        with open(path, "r") as spiketrain:
            reader = csv.reader(spiketrain)

            neurons += next(reader)
            timesteps += next(reader)

    spiketrain = {}
    for t in range(0, total_timesteps+1):
        spiketrain[t] = []

    for n, t in zip(neurons, timesteps):
        # Why are we -2 out of sync?
        #  Need to subtract 1, because the SNN toolbox starts from timestep 1,
        #   whereas my simulator goes from timestep 0
        t = int(t) - 2
        n = int(n)
        spiketrain[t].append(int(n))

    return spiketrain


def run_simulation(timing_model, inputs):
    """Run all frames with one timing model and save the per-timestep
    simulated time and energy"""
    print(f"Running {FRAMES} frames with timing model: {timing_model}")
    perf_path = output_path(f"perf_{timing_model}.csv")
    message_path = output_path(f"messages_{timing_model}.csv")
    # Traces are appended to across frames, so always start from scratch
    for path in (perf_path, message_path):
        if os.path.exists(path):
            os.remove(path)

    trace_args = {"perf_trace": perf_path}
    if WRITE_MESSAGE_TRACE:
        trace_args["message_trace"] = message_path

    # Use a pre-generated network for a realistic use case i.e.
    #  dvs-gesture. Reload for each timing model so every run starts clean
    arch = sanafe.load_arch(ARCH_PATH)
    net = sanafe.load_net(GENERATED_NETWORK_PATH, arch,
                          use_netlist_format=True)
    chip = sanafe.SpikingChip(arch)
    chip.load(net)

    #for frame in range(0, 1):
    ##for frame in range(1, 2):
    ##for frame in range(50, frames):
    for frame in range(0, FRAMES):
        print(f"[{timing_model}] Running for input: {frame}")
        dvs_inputs = inputs[frame, :]
        mapped_inputs = chip.mapped_neuron_groups["0"]
        for id, mapped_neuron in enumerate(mapped_inputs):
            mapped_neuron.set_attributes(
                model_attributes={"bias": dvs_inputs[id]})
        is_first_frame = (frame == 0)
        chip.sim(TIMESTEPS, write_trace_headers=is_first_frame,
                 timing_model=timing_model, processing_threads=8,
                 scheduler_threads=8, **trace_args)
        chip.reset()

    # Parse the detailed perf statistics
    print(f"[{timing_model}] Reading performance data")
    stats = pd.read_csv(perf_path)
    analysis = parse_stats(stats)

    np.savetxt(sim_data_path("time", timing_model), analysis["times"],
               delimiter=",")
    np.savetxt(sim_data_path("energy", timing_model), stats["total_energy"],
               delimiter=",")
    print(f"[{timing_model}] Total energy: {analysis['total_energy']}")
    return analysis


def load_sim_per_timestep(kind, timing_model):
    """Load simulated per-timestep data and return an array with shape
    (FRAMES, TIMESTEPS-1)"""
    data = np.loadtxt(sim_data_path(kind, timing_model), delimiter=",")
    expected = TIMESTEPS * FRAMES
    if data.size != expected:
        raise ValueError(
            f"{sim_data_path(kind, timing_model)} has {data.size} entries, "
            f"expected {expected} ({FRAMES} frames x {TIMESTEPS} timesteps)")
    # There is a weird effect, that the last sample of all frames is a
    #  0 value. Just ignore these entries (so we have timestep-1)
    data = np.delete(data, np.arange(TIMESTEPS-1, expected, TIMESTEPS))
    return data.reshape(FRAMES, TIMESTEPS-1)


def report_time_errors(timing_model, measured_total, sim_total,
                       measured_average, sim_average, measured_ts, sim_ts):
    print(f"--- Time results: {timing_model} ---")

    # Calculate total error
    relative_error = np.abs(measured_total - sim_total) / measured_total
    mean_error = np.sum(relative_error) / len(relative_error)
    print("Time Absolute Mean error: {0} ({1} %)".format(
        mean_error, mean_error * 100))

    total_error = ((np.sum(measured_total) - np.sum(sim_total)) /
                   np.sum(measured_total))
    print("Time Total error: {0} ({1} %)".format(
        total_error, total_error * 100))

    # Calculate correlation
    frame_correlation = np.corrcoef(measured_average, sim_average)[0, 1]
    print(f"Pearson correlation for frame: {frame_correlation}")

    # Do some per time-step analysis since this should be more revealing
    per_timestep_correlation = np.corrcoef(sim_ts.ravel(),
                                           measured_ts.ravel())[0, 1]
    print(f"Pearson correlation for ts: {per_timestep_correlation}")

    mask = measured_ts.ravel() != 0
    error = (np.abs(measured_ts.ravel()[mask] - sim_ts.ravel()[mask]) /
             measured_ts.ravel()[mask])
    error = np.sum(error) / len(error)
    print(f"Timestep MAPE: {error} ({error * 100} %)")


def plot_time_experiment():
    plt.rcParams.update({'font.size': 6, 'lines.markersize': 4})
    print("Reading Loihi data")
    loihi_data = pd.read_csv(LOIHI_TIME_DATA_PATH)
    loihi_times = np.array(loihi_data.loc[:, :] / 1.0e6)

    total_loihi_times = np.sum(loihi_times[0:128, :], axis=0)
    print(f"Total Loihi: {total_loihi_times}")
    print(f"Max Total Loihi: {np.max(total_loihi_times)}")
    print(f"Min Total Loihi: {np.min(total_loihi_times)}")

    print("Preprocessing data")
    # Loihi data has shape (timesteps, frames), convert to (frames, timesteps)
    #  Simulated entries for the first time-step of each frame are ignored, so
    #  the simulated time-step t+1 lines up with Loihi time-step t
    measured_ts = loihi_times[0:TIMESTEPS-2, 0:FRAMES].T
    measured_total = np.sum(measured_ts, axis=1)
    measured_average = measured_total / (TIMESTEPS-1)

    sim = {}
    for timing_model in TIMING_MODELS:
        sim_ts = load_sim_per_timestep("time", timing_model)[:, 1:]
        sim_total = np.sum(sim_ts, axis=1)
        sim[timing_model] = {"ts": sim_ts, "total": sim_total,
                             "average": sim_total / (TIMESTEPS-1)}

    # Plot the latency
    print("Plotting latency")
    plt.figure(figsize=(4.0, 1.6))
    plt.rcParams.update({'font.size': 6})
    start_frame = 0
    x = np.arange(1, TIMESTEPS-1)
    plt.plot(x, measured_ts[start_frame, :] * 1.0e6, "-",
             color=MEASURED_COLOR, label=MEASURED_LABEL)
    for timing_model, config in TIMING_MODELS.items():
        plt.plot(x, sim[timing_model]["ts"][start_frame, :] * 1.0e6, "--",
                 color=config["color"], label=config["label"])

    plt.legend(fontsize=6, ncol=3, loc="upper right", frameon=False)
    plt.ylabel(r"Time-step Latency ($\mu$s)")
    plt.xlabel("Time-step")
    plt.yticks(np.arange(0, 61, 10))
    plt.ylim(0, 70)  # Leave some headroom for the legend
    plt.minorticks_on()
    plt.tight_layout(pad=0.3)
    plt.savefig(output_path("dvs_gesture_sim_time.pdf"))
    plt.savefig(output_path("dvs_gesture_sim_time.png"))

    # Plot the correlation between simulated and measured time-step latency
    plt.figure(figsize=(1.5, 1.5))
    plt.minorticks_on()
    plt.gca().set_box_aspect(1)

    plt.rcParams.update({'font.size': 6, 'lines.markersize': 2})
    scatter_lines = {}
    for timing_model, config in TIMING_MODELS.items():
        scatter_lines[timing_model] = plt.plot(
            sim[timing_model]["average"] * 1.0e6, measured_average * 1.0e6,
            config["marker"], color=config["color"], alpha=0.8,
            label=config["short"])[0]
    all_averages = np.concatenate(
        [s["average"] for s in sim.values()]) * 1.0e6
    # The measured data lies on the y=x line by definition
    ideal = np.linspace(min(all_averages), max(all_averages))
    plt.plot(ideal, ideal, "--", color=MEASURED_COLOR,
             label=MEASURED_SHORT_LABEL)
    plt.ylabel(r"Measured Latency ($\mu$s)")
    plt.xlabel(r"Simulated Latency ($\mu$s)")
    plt.xlim((10, 30))
    plt.ylim((10, 30))
    plt.xticks(np.arange(10, 31, 10))
    plt.yticks(np.arange(10, 31, 10))
    plt.legend(fontsize=4.5, loc="upper left", frameon=False,
               handlelength=1.2, borderpad=0.2, labelspacing=0.2)
    plt.tight_layout(pad=0.3)
    plt.savefig(output_path("dvs_gesture_sim_correlation.pdf"))
    plt.savefig(output_path("dvs_gesture_sim_correlation.png"), dpi=300)

    def on_click(event):
        if event.inaxes != plt.gca():
            return
        # Find the closest point (across all timing models) within a threshold
        threshold = 0.5  # adjust this value to change click sensitivity
        best = None
        for model, line in scatter_lines.items():
            xdata = np.asarray(line.get_xdata())
            ydata = np.asarray(line.get_ydata())
            distances = np.sqrt((xdata - event.xdata)**2 +
                                (ydata - event.ydata)**2)
            idx = int(np.argmin(distances))
            if best is None or distances[idx] < best[0]:
                best = (distances[idx], model, idx)
        if best is not None and best[0] < threshold:
            print(f"Frame: {best[2]} ({best[1]})")

    # Connect the click event to the figure
    plt.gcf().canvas.mpl_connect('button_press_event', on_click)

    # Same correlation, but for individual time-steps
    plt.figure(figsize=(3.0, 3.0))
    measured_flat = measured_ts.ravel()
    for timing_model, config in TIMING_MODELS.items():
        plt.plot(sim[timing_model]["ts"].ravel()[0:1000] * 1.0e6,
                 measured_flat[0:1000] * 1.0e6, "o", color=config["color"],
                 alpha=0.6, label=config["short"])
    ideal = np.linspace(min(measured_flat) * 1.0e6, max(measured_flat) * 1.0e6)
    plt.plot(ideal, ideal, "--", color=MEASURED_COLOR,
             label=MEASURED_SHORT_LABEL)
    plt.ylabel(r"Measured Latency ($\mu$s)")
    plt.xlabel(r"Simulated Latency ($\mu$s)")
    plt.legend(fontsize=6, loc="upper left", frameon=False)
    plt.tight_layout(pad=0.3)
    plt.savefig(output_path("dvs_gesture_sim_correlation_ts.pdf"))
    plt.savefig(output_path("dvs_gesture_sim_correlation_ts.png"), dpi=300)

    for timing_model in TIMING_MODELS:
        report_time_errors(
            timing_model, measured_total, sim[timing_model]["total"],
            measured_average, sim[timing_model]["average"],
            measured_ts, sim[timing_model]["ts"])
    print("Time simulations finished")


def plot_energy_experiment():
    plt.rcParams.update({'font.size': 6, 'lines.markersize': 2})
    loihi_data = pd.read_csv(LOIHI_ENERGY_DATA_PATH, delimiter=",")
    loihi_energies = np.array(loihi_data).flatten()[0:FRAMES] * 1.0e6

    mean_energies = {}
    for timing_model in TIMING_MODELS:
        energies = load_sim_per_timestep("energy", timing_model) * 1.0e6
        mean_energies[timing_model] = np.mean(energies[:, 1:], axis=1)

    plt.figure(figsize=(1.7, 1.7))
    plt.minorticks_on()
    plt.gca().set_box_aspect(1)

    for timing_model, config in TIMING_MODELS.items():
        plt.plot(mean_energies[timing_model], loihi_energies,
                 config["marker"], color=config["color"], alpha=0.8,
                 label=config["short"])
    # The measured data lies on the y=x line by definition
    ideal = np.linspace(min(loihi_energies), max(loihi_energies))
    plt.plot(ideal, ideal, "--", color=MEASURED_COLOR,
             label=MEASURED_SHORT_LABEL)
    plt.ticklabel_format(style="sci", axis="y", scilimits=(0, 0))
    plt.xlim((1, 4))
    plt.ylim((1, 4))
    plt.ylabel(r"Measured Energy ($\mu$J)")
    plt.xlabel(r"Simulated Energy ($\mu$J)")
    plt.xticks(np.arange(1, 4.1, 1))
    plt.yticks(np.arange(1, 4.1, 1))
    plt.legend(fontsize=4.5, loc="upper left", frameon=False,
               handlelength=1.2, borderpad=0.2, labelspacing=0.2)
    plt.tight_layout(pad=0.5)
    plt.savefig(output_path("dvs_gesture_sim_energy.png"))
    plt.savefig(output_path("dvs_gesture_sim_energy.pdf"))

    for timing_model in TIMING_MODELS:
        print(f"--- Energy results: {timing_model} ---")
        sim_energies = mean_energies[timing_model]
        relative_error = abs(loihi_energies - sim_energies) / loihi_energies
        mean_error = sum(relative_error) / len(relative_error)
        print(f"Energy Absolute Mean error: {mean_error} "
              f"({mean_error*100.0} %)")

        total_error = ((sum(loihi_energies) - sum(sim_energies)) /
                       sum(loihi_energies))
        print(f"Energy Total error: {total_error} ({total_error*100.0} %)")


if __name__ == "__main__":
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    if RUN_EXPERIMENTS:
        print("Reading input CSV file")
        input_csv_filename = os.path.join(NETWORK_DIR, "inputs.csv")
        with open(input_csv_filename, "r") as input_csv:
            inputs = np.loadtxt(input_csv, delimiter=",", skiprows=1)

        for timing_model in TIMING_MODELS:
            run_simulation(timing_model, inputs)
        print("Finished running experiments")

    if PLOT_EXPERIMENTS:
        if "time" in EXPERIMENTS:
            plot_time_experiment()
        if "energy" in EXPERIMENTS:
            plot_energy_experiment()

        if SHOW_PLOTS:
            print("Showing plots")
            plt.show()
