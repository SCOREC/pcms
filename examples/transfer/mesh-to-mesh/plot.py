import matplotlib
import numpy as np
import PyOmega_h as omega_h

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.tri import Triangulation

from main import transfer_fields


def mesh_field(mesh, field):
    points = np.asarray(mesh.coords()).reshape(-1, 2)
    triangles = np.asarray(mesh.ask_elem_verts()).reshape(-1, 3)
    values = field.get_dof_holder_data().get_values()[:, 0]
    return Triangulation(points[:, 0], points[:, 1], triangles), values


def main():
    library = omega_h.OmegaHLibrary()
    if library.world().size() != 1:
        raise SystemExit("Run the plot on one MPI rank.")

    source_mesh, target_mesh, source, target = transfer_fields(library)
    panels = [mesh_field(source_mesh, source), mesh_field(target_mesh, target)]
    norm = Normalize(min(values.min() for _, values in panels),
                     max(values.max() for _, values in panels))

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.8), layout="constrained",
                             sharex=True, sharey=True)
    fig.get_layout_engine().set(h_pad=0.10, wspace=0.10)
    for ax, title, (mesh, values) in zip(
            axes, ("Fine source", "Coarse target"), panels):
        field = ax.tripcolor(mesh, values, shading="gouraud", cmap="viridis",
                             norm=norm, rasterized=True)
        ax.triplot(mesh, color="#172533", alpha=0.55, linewidth=0.45)
        ax.set(title=f"{title}\n{len(mesh.triangles)} triangles",
               xlabel="$x$", aspect="equal", xlim=(-0.01, 1.01), ylim=(-0.01, 1.01),
               xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
    axes[0].set_ylabel("$y$")
    fig.colorbar(field, ax=axes, label="$u$", shrink=0.84)
    fig.savefig("mesh-to-mesh.svg", dpi=180, bbox_inches="tight", pad_inches=0.1)


if __name__ == "__main__":
    main()
