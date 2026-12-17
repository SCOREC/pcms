import matplotlib
import numpy as np
import pcms

matplotlib.use("Agg")
from matplotlib import pyplot as plt

from main import create_cartesian_space, physical, to_cartesian


def main():
    cartesian = pcms.csys.create_cartesian(3)
    space = create_cartesian_space(cartesian)
    vector = to_cartesian(physical, pcms.ValueBasis.physical_vector(), space,
                          pcms.ValueBasis(variance=pcms.values.Vector))

    z = 0.5
    x, y = np.meshgrid(np.linspace(0.5, 1.5, 6), np.linspace(0, 1, 6))
    target_points = np.column_stack([x.ravel(), y.ravel(), np.full(x.size, z)])
    target_values = pcms.evaluate(
        vector, pcms.CoordinateView(cartesian, target_points)).get_values()

    r, theta = np.meshgrid(np.linspace(0.6, 1.8, 7), np.linspace(0, 1.05, 8))
    r, theta = r.ravel(), theta.ravel()
    px, py = r * np.cos(theta), r * np.sin(theta)
    inside = (0.5 <= px) & (px <= 1.5) & (py <= 1)
    r, theta, px, py = (v[inside] for v in (r, theta, px, py))
    tangential = physical(np.column_stack([r, theta, np.full(r.size, z)]))[:, 1]

    fig, (source, target) = plt.subplots(
        1, 2, figsize=(7, 3.65), layout="constrained", sharex=True, sharey=True)
    angles = np.linspace(0, 1.15, 100)
    for radius in np.linspace(0.6, 1.8, 7):
        source.plot(radius * np.cos(angles), radius * np.sin(angles),
                    color="#52687a", alpha=0.35, linewidth=0.65)
    for angle in np.linspace(0, 1.05, 8):
        source.plot([0, 1.85 * np.cos(angle)], [0, 1.85 * np.sin(angle)],
                    color="#52687a", alpha=0.35, linewidth=0.65)
    arrow_style = dict(angles="xy", scale_units="xy", scale=16, pivot="middle",
                       color="#2775a8", width=0.009)
    source.quiver(px, py, -tangential * np.sin(theta),
                  tangential * np.cos(theta), **arrow_style)
    target.quiver(x.ravel(), y.ravel(), *target_values[:, :2].T, **arrow_style)
    target.grid(color="#52687a", alpha=0.35, linewidth=0.65, which="both")
    for ax, title in zip((source, target),
                         ("Cylindrical source", "Cartesian target")):
        ax.set(title=title, xlabel="$x$", aspect="equal", xlim=(0.42, 1.58),
               ylim=(-0.08, 1.08), xticks=[0.5, 1, 1.5], yticks=[0, 0.5, 1])
    target.set_xticks(np.linspace(0.5, 1.5, 11), minor=True)
    target.set_yticks(np.linspace(0, 1, 11), minor=True)
    target.tick_params(which="minor", length=0)
    source.set_ylabel("$y$")
    fig.savefig("vector-fields.svg", bbox_inches="tight", pad_inches=0.1)


if __name__ == "__main__":
    main()
