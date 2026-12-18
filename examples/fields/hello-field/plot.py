import matplotlib
import numpy as np
import pcms

matplotlib.use("Agg")
from matplotlib import pyplot as plt

from main import create_field, query_points


def main():
    cartesian = pcms.csys.create_cartesian(2)
    grid, u = create_field(cartesian)
    x, y = [
        np.linspace(origin, origin + length, 8 * divisions + 1)
        for origin, length, divisions in zip(
            grid.bot_left, grid.edge_length, grid.divisions)
    ]
    xx, yy = np.meshgrid(x, y)
    coordinates = pcms.CoordinateView(
        cartesian, np.column_stack([xx.ravel(), yy.ravel()]))
    values = pcms.evaluate(u, coordinates).get_values()[:, 0].reshape(xx.shape)
    points = query_points()

    fig, ax = plt.subplots(figsize=(4.6, 3.8), layout="constrained")
    image = ax.pcolormesh(xx, yy, values, cmap="RdBu_r", shading="auto",
                          vmin=-1, vmax=1, rasterized=True)
    for axis, origin, length, divisions in zip(
            (ax.xaxis, ax.yaxis), grid.bot_left, grid.edge_length, grid.divisions):
        axis.set_ticks(np.linspace(origin, origin + length, divisions + 1),
                       minor=True)
    ax.grid(which="both", color="#172533", alpha=0.30, lw=0.5)
    ax.tick_params(which="minor", length=0)
    ax.scatter(*points.T, facecolors="white", edgecolors="#172533",
               s=38, zorder=3, clip_on=False)
    ax.set(xlabel="$x$", ylabel="$y$", aspect="equal", xlim=(0, 1), ylim=(0, 1),
           xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
    fig.colorbar(image, ax=ax, label="$u$", shrink=0.86)
    fig.savefig("hello-field.svg", dpi=180, bbox_inches="tight", pad_inches=0.1)


if __name__ == "__main__":
    main()
