import matplotlib
import numpy as np
import pcms

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle

from main import TIME_STEP, create_spaces, temperature_r_theta_z


def slice_at(field, z):
    coords = field.get_layout().get_dof_holder_coordinates().get_values()
    values = field.get_dof_holder_data().get_values()[:, 0]
    keep = np.isclose(coords[:, 2], z)
    q0, q1 = coords[keep, :2].T
    order = np.lexsort((q1, q0))
    shape = (len(np.unique(q0)), len(np.unique(q1)))
    return tuple(a[order].reshape(shape) for a in (q0, q1, values[keep]))


def main():
    time, z = 2 * TIME_STEP, 0.5
    cylindrical = pcms.csys.create_cylindrical_r_theta_z()
    cartesian = pcms.csys.create_cartesian(3)
    source_space, target_space = create_spaces(cylindrical, cartesian)
    source = source_space.create_function("T")
    target = target_space.create_function("T")
    pcms.interpolate(lambda x: temperature_r_theta_z(x, time), source)
    mapped_source = pcms.create_mapped_space(
        source_space, pcms.create_cartesian_to_cylindrical())
    pcms.create_interpolator(mapped_source, target_space).apply(source, target)

    radius, theta, source_values = slice_at(source, z)
    x, y, target_values = slice_at(target, z)
    panels = [(radius * np.cos(theta), radius * np.sin(theta), source_values),
              (x, y, target_values)]
    norm = TwoSlopeNorm(vcenter=0,
                        vmin=min(values.min() for _, _, values in panels),
                        vmax=max(values.max() for _, _, values in panels))

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.0), layout="constrained")
    for ax, title, (px, py, values) in zip(
            axes, ("Cylindrical source", "Cartesian target"), panels):
        field = ax.pcolormesh(px, py, values, shading="gouraud", cmap="coolwarm",
                              norm=norm, rasterized=True)
        ax.plot(px, py, color="#273746", alpha=0.42, linewidth=0.35)
        ax.plot(px.T, py.T, color="#273746", alpha=0.42, linewidth=0.35)
        ax.set(title=title, xlabel="$x$", ylabel="$y$", aspect="equal")

    axes[0].add_patch(Rectangle((x.min(), y.min()), np.ptp(x), np.ptp(y),
                                fill=False, edgecolor="#152533", linewidth=1.5,
                                linestyle="--", label="Target footprint"))
    axes[0].legend(loc="lower left")
    axes[1].set(xticks=[0.5, 1.0, 1.5], yticks=[0, 0.5, 1])
    fig.suptitle(f"Temperature at $t={time:g}$, $z={z:g}$")
    fig.colorbar(field, ax=axes, label="$T$", shrink=0.84)
    fig.savefig("coordinate-systems.svg", dpi=180)


if __name__ == "__main__":
    main()
