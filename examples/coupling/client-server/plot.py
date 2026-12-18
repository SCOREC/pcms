import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection


def mesh(ax, divisions, triangular):
    positions = [i / divisions for i in range(divisions + 1)]
    segments = [((x, 0), (x, 1)) for x in positions]
    segments += [((0, y), (1, y)) for y in positions]
    if triangular:
        segments += [((x0, y0), (x1, y1))
                     for x0, x1 in zip(positions, positions[1:])
                     for y0, y1 in zip(positions, positions[1:])]
    ax.add_collection(LineCollection(segments, colors="#52687a", linewidths=0.55))
    ax.set(xlim=(-0.03, 1.03), ylim=(-0.04, 1.04), aspect="equal")
    ax.axis("off")


def main():
    fig, (client, exchange, server) = plt.subplots(
        1, 3, figsize=(7.8, 2.9), layout="constrained",
        gridspec_kw={"width_ratios": [1.1, 1.4, 1.1]})
    mesh(client, 8, triangular=False)
    mesh(server, 12, triangular=True)
    client.set_title("Client", fontweight="bold")
    server.set_title("Server", fontweight="bold")
    client.text(0.5, -0.09, "Uniform grid", ha="center", transform=client.transAxes)
    server.text(0.5, -0.09, "Triangular mesh", ha="center", transform=server.transAxes)
    exchange.axis("off")
    for y, start, end, label in (
            (0.66, 0.04, 0.96, "Send field on client grid"),
            (0.34, 0.96, 0.04, "Return projected field")):
        exchange.annotate("", xy=(end, y), xytext=(start, y),
                          xycoords="axes fraction",
                          arrowprops={"arrowstyle": "->", "lw": 1.6, "color": "#2775a8"})
        exchange.text(0.5, y + 0.05, label, ha="center", va="bottom",
                      transform=exchange.transAxes)
    server.text(0.5, -0.21, "Interpolate onto mesh\nProject back to client grid",
                ha="center", va="top", fontsize=9, transform=server.transAxes)
    fig.savefig("client-server.svg", bbox_inches="tight")


if __name__ == "__main__":
    main()
