"""Draw the client mesh partitions using the local MPI launcher."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.collections import PolyCollection

CLIENT_DIVISIONS = 16
COLORS = ("#60a5cb", "#8abe8a", "#edba65", "#b7a3d3")


def draw_partition(ax, triangles, ranks):
    for rank in np.unique(ranks):
        cells = triangles[ranks == rank]
        ax.add_collection(PolyCollection(
            cells, facecolors=COLORS[rank], edgecolors="#52687a",
            linewidths=0.55, alpha=0.55))
        x, y = cells.mean(axis=(0, 1))
        ax.text(x, y, f"Rank {rank}", ha="center", va="center",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
    ax.set(xlim=(-0.02, 1.02), ylim=(-0.02, 1.02), aspect="equal",
           xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x$")


def collect_client_triangles(output):
    import PyOmega_h as omega_h

    library = omega_h.OmegaHLibrary()
    world = library.world()
    mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0,
        CLIENT_DIVISIONS, CLIENT_DIVISIONS, 0, False)
    vertices = np.asarray(mesh.coords()).reshape(-1, 2)
    connectivity = np.asarray(mesh.ask_elem_verts()).reshape(-1, 3)
    np.save(output / f"rank-{world.rank()}.npy", vertices[connectivity])


def main():
    script = Path(__file__).resolve()
    with TemporaryDirectory() as directory:
        subprocess.run(
            ["mpiexec", "-n", "2", sys.executable, str(script), directory],
            check=True)
        partitions = [np.load(Path(directory) / f"rank-{rank}.npy")
                      for rank in range(2)]

    triangles = np.concatenate(partitions)
    client_ranks = np.repeat(np.arange(len(partitions)), [len(p) for p in partitions])
    x, y = triangles.mean(axis=1).T
    server_ranks = 2 * (x >= 0.5) + (y >= 0.5)

    fig, (client, exchange, server) = plt.subplots(
        1, 3, figsize=(7.6, 3.2), layout="constrained",
        gridspec_kw={"width_ratios": [1, 0.85, 1]})
    draw_partition(client, triangles, client_ranks)
    draw_partition(server, triangles, server_ranks)
    client.set(ylabel="$y$", title="Client mesh (2 ranks)")
    server.set_title("Server copy (4 ranks)")
    server.axvline(0.5, color="#52687a", lw=1.2)
    server.axhline(0.5, color="#52687a", lw=1.2)

    exchange.axis("off")
    exchange.annotate("", xy=(0.97, 0.49), xytext=(0.03, 0.49),
                      xycoords="axes fraction",
                      arrowprops=dict(arrowstyle="->", lw=1.6, color="#2775a8"))
    exchange.text(0.5, 0.53, "Route by position", ha="center",
                  transform=exchange.transAxes)
    exchange.text(0.5, 0.39, "Match by global ID", ha="center",
                  transform=exchange.transAxes)
    fig.savefig("distributed.svg", bbox_inches="tight", pad_inches=0.1)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        collect_client_triangles(Path(sys.argv[1]))
    else:
        main()
