# utils_plot.py
import matplotlib as mpl
from matplotlib.ticker import EngFormatter, FormatStrFormatter
import numpy as np

def set_paper_style():
    """
    Configure Matplotlib global settings for consistent figure style
    across all scripts used in the paper.
    """

    # ----- PDF & PostScript: text editable -----
    mpl.rcParams["pdf.fonttype"] = 42      # TrueType, editable in Illustrator
    mpl.rcParams["ps.fonttype"] = 42

    # ----- Axes styling -----
    mpl.rcParams["axes.linewidth"] = 1.1   # thicker axis border
    mpl.rcParams["axes.labelsize"] = 6    # x/y label font size
    mpl.rcParams["axes.titlesize"] = 6    # subplot title font

    # ----- Tick labels -----
    mpl.rcParams["xtick.labelsize"] = 6
    mpl.rcParams["ytick.labelsize"] = 6

    # ----- Legend -----
    mpl.rcParams["legend.fontsize"] = 6
    mpl.rcParams["legend.frameon"] = False

    # ----- Figure DPI settings -----
    mpl.rcParams["savefig.dpi"] = 300      # output quality
    mpl.rcParams["figure.dpi"] = 150       # notebook display quality

    # ----- Default font -----
    # Do NOT force Arial — matplotlib chooses the best available system font
    mpl.rcParams["font.family"] = "sans-serif"

    # Optional: choose better default sans-serif list
    mpl.rcParams["font.sans-serif"] = [
        "Helvetica", "DejaVu Sans", "Arial", "Liberation Sans"
    ]

    # ----- Other nice aesthetic tweaks -----
    mpl.rcParams["axes.spines.top"] = True
    mpl.rcParams["axes.spines.right"] = True
    mpl.rcParams["figure.autolayout"] = False   # let tight_layout handle layout

    # Optionally define a consistent colormap palette
    mpl.rcParams["image.cmap"] = "viridis"

    print("[utils_plot] Paper style has been applied.")

def beautify_ax(ax, show_top_right_border=False):
    # Add lightweight grid + thinner axis lines and ticks
    # ax.grid(True, which="major", linestyle="--", linewidth=0.6, alpha=0.25)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(show_top_right_border)  # hide top/right borders
        ax.spines[side].set_linewidth(0.6)  # emphasize left/bottom borders
    for side in ["left", "bottom"]:
        ax.spines[side].set_linewidth(0.6)  # emphasize left/bottom borders
    ax.tick_params(axis="both", which="major", length=4, width=0.6)  # main ticks
    ax.tick_params(axis="both", which="minor", length=2, width=0.4)  # minor ticks

def format_bp_ticks(ax, chrom, show_xaxis_label=True):
    # Make genomic coordinates more readable: scientific notation or k/M units
    # ax.xaxis.set_major_formatter(EngFormatter(unit="bp"))
    # Add chromosome name under the axis
    # ax.set_xlabel(f"Genomic position ({chrom})")

    def mbp_formatter(x, pos):
        return f"{x/1e6:.3f}"

    ax.xaxis.set_major_formatter(mbp_formatter)
    if show_xaxis_label:
        ax.set_xlabel(f"Genomic position ({chrom}, Mbp)")
    else:
        xmin, xmax = ax.get_xlim()

        # 1. 自己决定要几个刻度，比如 5 个
        ticks = np.linspace(xmin, xmax, 5)

        ax.set_xticks(ticks)

        # 2. 给最后一个刻度加单位
        labels = []
        for i, t in enumerate(ticks):
            if i == len(ticks) - 1:
                labels.append(f"{t/1e6:.3f} Mbp")   # 最右端
            else:
                labels.append(f"{t/1e6:.3f}")

        ax.set_xticklabels(labels)        


def enforce_endpoint_ticks(ax, nx=5, ny=5):
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    if nx is not None:
        ax.set_xticks(np.linspace(xmin, xmax, nx))
    if ny is not None:
        ax.set_yticks(np.linspace(ymin, ymax, ny))


# def enforce_endpoint_ticks(ax, nx=5, ny=5, y_step=None, y_format="%.2f"):
#     """
#     Force x-axis to have `nx` ticks including endpoints (linspace),
#     and y-axis either:
#       - use `y_step` as fixed tick spacing (preferred), or
#       - fall back to `ny` linspace ticks if y_step is None.
#     """
#     xmin, xmax = ax.get_xlim()
#     ymin, ymax = ax.get_ylim()

#     # ---- X 轴：保持你原来的逻辑 ----
#     if nx is not None:
#         ax.set_xticks(np.linspace(xmin, xmax, nx))

#     # ---- Y 轴：两种模式 ----
#     if y_step is not None:
#         # 1) 用固定步长，刻度整齐好看
#         #    覆盖数据范围即可，不一定刚好等于 ymin/ymax
#         start = np.floor(ymin / y_step) * y_step
#         end   = np.ceil(ymax / y_step) * y_step
#         ticks = np.arange(start, end + 0.5 * y_step, y_step)
#         ax.set_yticks(ticks)
#         ax.yaxis.set_major_formatter(FormatStrFormatter(y_format))
#     elif ny is not None:
#         # 2) 没有指定 y_step，就退回到原来的 linspace 模式
#         ax.set_yticks(np.linspace(ymin, ymax, ny))