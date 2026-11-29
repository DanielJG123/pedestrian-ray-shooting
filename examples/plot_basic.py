#!/usr/bin/env python3
"""Optional plot of examples/basic.cpp's rays (issue #32).

Usage: python examples/plot_basic.py [data-file] [output.png]

The example writes the data file (ray_shooting_plot.txt by default) as plain floats:

    polygon x y             one line per polygon vertex
    ray x0 y0 x1 y1         a ray from its source (x0, y0) to its hit (x1, y1)
    segment x0 y0 x1 y1 v   a segment, v = 1 inside the room, 0 outside

The coordinates are the approximate values the example prints; the library's results are
inexact only in this file and the figure. Requires matplotlib (pip install matplotlib).
"""
import sys


def main() -> int:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("plot_basic.py needs matplotlib: pip install matplotlib", file=sys.stderr)
        return 1

    data = sys.argv[1] if len(sys.argv) > 1 else "ray_shooting_plot.txt"
    out = sys.argv[2] if len(sys.argv) > 2 else "ray_shooting.png"
    polygon, rays, segments = [], [], []
    with open(data) as f:
        for line in f:
            parts = line.split()
            if parts and parts[0] == "polygon" and len(parts) == 3:
                polygon.append((float(parts[1]), float(parts[2])))
            elif parts and parts[0] == "ray" and len(parts) == 5:
                rays.append([float(v) for v in parts[1:5]])
            elif parts and parts[0] == "segment" and len(parts) == 6:
                segments.append(([float(v) for v in parts[1:5]], parts[5] == "1"))
    if not polygon:
        print(f"{data}: no polygon lines", file=sys.stderr)
        return 1

    px = [p[0] for p in polygon] + [polygon[0][0]]
    py = [p[1] for p in polygon] + [polygon[0][1]]
    plt.plot(px, py, "k-", label="room")
    for x0, y0, x1, y1 in rays:
        (line,) = plt.plot([x0, x1], [y0, y1], "b-", label="ray")
        plt.plot([x1], [y1], marker="o", color=line.get_color())
    for (x0, y0, x1, y1), inside in segments:
        plt.plot([x0, x1], [y0, y1], "g-" if inside else "r--", label="inside" if inside else "outside")
    # One legend entry per style.
    handles, labels = plt.gca().get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    plt.legend(by_label.values(), by_label.keys())
    plt.gca().set_aspect("equal", adjustable="box")  # equal axes
    plt.savefig(out, dpi=150)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())