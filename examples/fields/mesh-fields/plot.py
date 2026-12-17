import matplotlib
import numpy as np
import PyOmega_h as omega_h

matplotlib.use("Agg")
from matplotlib import pyplot as plt

from main import DIVISIONS, interpolation_errors


def main():
    library = omega_h.OmegaHLibrary()
    world = library.world()
    orders, errors = interpolation_errors(world)
    if world.rank() != 0:
        return

    side_lengths = 1 / np.array(DIVISIONS)
    fig, ax = plt.subplots(figsize=(5.4, 3.5), layout="constrained")
    for (order, _), error in zip(orders, errors):
        (line,) = ax.loglog(side_lengths, error, "o-", label=f"Order {order}")
        reference_sizes = side_lengths[-2:] / side_lengths[-2]
        reference = 1.45 * error[-2] * reference_sizes ** (order + 1)
        ax.loglog(side_lengths[-2:], reference, "--", lw=1, color=line.get_color())
    ax.set(xlabel="Subdivision size", ylabel="$L^2$ error",
           xlim=(side_lengths[-1] * 0.9, side_lengths[0] * 1.1))
    ax.set_xticks(side_lengths, [f"$1/{n}$" for n in DIVISIONS])
    ax.tick_params(axis="x", which="minor", bottom=False, labelbottom=False)
    ax.grid(which="major", alpha=0.25)
    ax.legend(frameon=False)
    fig.savefig("mesh-fields.svg", bbox_inches="tight", pad_inches=0.1)


if __name__ == "__main__":
    main()
