
import os
import pandas as pd
import matplotlib.pyplot as plt

INPUT_FILE = "monte_carlo_results.csv"
OUTPUT_DIR = "graphs"

os.makedirs(OUTPUT_DIR, exist_ok=True)

df = pd.read_csv(INPUT_FILE)

experiments = {
    "message_size": {
        "x": "n",
        "xlabel": "Message size (n)",
        "title": "Message size vs decoding time"
    },
    "error_magnitude": {
        "x": "magnitude",
        "xlabel": "Error magnitude",
        "title": "Error magnitude vs decoding time"
    },
    "error_count": {
        "x": "e",
        "xlabel": "Number of errors",
        "title": "Number of errors vs decoding time"
    }
}

for (p, N), config in df.groupby(["p", "N"]):

    for experiment, settings in experiments.items():

        subset = config[config["experiment"] == experiment]

        if subset.empty:
            continue

        grouped = (
            subset.groupby(["decoder", settings["x"]])
            .agg(
                mean_time=("time_ns", "mean"),
                success_rate=("success", "mean")
            )
            .reset_index()
        )

        plt.figure(figsize=(9, 6))

        for decoder in ["standard", "optimised"]:

            data = grouped[grouped["decoder"] == decoder]
            data = data.sort_values(settings["x"])

            if data.empty:
                continue

            plt.plot(
                data[settings["x"]],
                data["mean_time"] / 1_000_000,
                marker="o",
                label=decoder.capitalize()
            )

        plt.xlabel(settings["xlabel"])
        plt.ylabel("Mean decoding time (milliseconds)")

        plt.title(
            f"{settings['title']}\n"
            f"Finite field F_{p}, code length N={N}"
        )

        plt.legend()
        plt.grid(True)
        plt.tight_layout()

        filename = (
            f"{experiment}_p{p}_N{N}.png"
        )

        plt.savefig(os.path.join(OUTPUT_DIR, filename))
        plt.close()

print(f"Graphs saved in '{OUTPUT_DIR}/'.")

