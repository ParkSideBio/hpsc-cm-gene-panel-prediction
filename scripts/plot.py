from argparse import ArgumentParser

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

from common import FIGURES, LABELS, PANELS, STAGE_SLUGS, TABLES

# Canonical colors: fishualize, Scarus_globiceps (https://nschiett.github.io/fishualize/).
COLORS = {
    "predictor": "#C84B50",
    "canonical": "#05BFCB",
    "canonical_no_tnnt2": "#05BFCB",
    "canonical_with_tnnt2": "#107C88",
}
FIGURE_STYLE = {
    "font.family": "Arial", "font.size": 10,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    "axes.labelsize": 10, "axes.titlesize": 11, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 10.5,
    "pdf.fonttype": 42, "ps.fonttype": 42,
}


def panel_handle(panel, label=None):
    return Line2D([], [], color=COLORS[panel], marker="o", linestyle="none", markersize=6,
                  markeredgecolor="white", markeredgewidth=0.4,
                  label=LABELS[panel] if label is None else label)


def add_panel_legend(fig, panels, fontsize=None):
    fig.legend(handles=[panel_handle(panel) for panel in panels], loc="upper center",
               bbox_to_anchor=(0.5, 1), ncol=len(panels), frameon=False,
               fontsize=fontsize, handlelength=1, handletextpad=0.5, columnspacing=1.3)


def draw_mae(ax, performance, stage, value_fontsize=13):
    panels = PANELS[stage]
    metrics = performance.loc[performance["stage"].eq(stage)].set_index("panel")
    for x, panel in enumerate(panels):
        mae = metrics.loc[panel, "mae"]
        ax.bar(x, mae, width=0.58, color=COLORS[panel], edgecolor="white", linewidth=0.5)
        ax.annotate(f"{mae:.2f}", xy=(x, mae), xytext=(0, 4),
                    textcoords="offset points", ha="center", va="bottom", fontsize=value_fontsize)
    ax.set(xticks=range(len(panels)), xticklabels=["\n".join(genes) for genes in panels.values()],
           ylim=(0, performance["mae"].max() * 1.25))
    ax.tick_params(axis="x", labelsize=9, length=0, pad=6)


def draw_parity(ax, predictions, performance, stage, stats_below=False):
    panels = PANELS[stage]
    points = predictions.loc[predictions["stage"].eq(stage)]
    metrics = performance.loc[performance["stage"].eq(stage)].set_index("panel")
    limits = (min(0, points["predicted_ctnt"].min()) - 4,
              max(100, points["predicted_ctnt"].max()) + 4)
    ax.plot(limits, limits, color="0.65", linewidth=0.8, linestyle="--", zorder=1)
    for panel in panels:
        group = points.loc[points["panel"].eq(panel)]
        ax.scatter(group["observed_ctnt"], group["predicted_ctnt"], marker="o",
                   color=COLORS[panel], edgecolors="white",
                   s=28, alpha=0.9, linewidths=0.4, zorder=2)
    ax.set(xlim=limits, ylim=limits, xlabel="Observed (% cTnT+)", aspect="equal")
    handles = [panel_handle(panel, fr"$\rho$ = {metrics.loc[panel, 'spearman_rho']:.2f}")
               for panel in panels]
    ax.legend(handles=handles, loc="upper center" if stats_below else "lower right",
              bbox_to_anchor=(0.5, -0.20) if stats_below else None,
              fontsize=11, frameon=False,
              handlelength=1, handletextpad=0.4, borderpad=0.3, labelspacing=0.3)


def plot_main(predictions, performance, stage):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.8), gridspec_kw={"width_ratios": [1, 1.2]})
    draw_parity(axes[0], predictions, performance, stage)
    draw_mae(axes[1], performance, stage)
    axes[0].set_ylabel("Predicted (% cTnT+)")
    axes[1].set_ylabel("MAE (% cTnT+)")
    add_panel_legend(fig, PANELS[stage])
    fig.tight_layout(rect=(0, 0, 1, 0.91), pad=0.6, w_pad=1.1)
    if stage == "+INS":
        positions = [ax.get_position().frozen() for ax in axes]
        fig.set_size_inches(10.8, 3.8)
        for ax, position, scale in zip(axes, positions, (1, 2)):
            ax.set_position((position.x0 / 1.5, position.y0,
                             position.width * scale / 1.5, position.height))
    return fig


def plot_supplemental(predictions, performance, kind):
    fig, axes = plt.subplots(1, len(PANELS), figsize=(7.2, 3.2 if kind == "mae" else 3.6))
    for ax, stage in zip(axes, PANELS):
        if kind == "mae":
            draw_mae(ax, performance, stage, value_fontsize=12)
        else:
            draw_parity(ax, predictions, performance, stage, stats_below=True)
        ax.set(title=stage, anchor="N")
    axes[0].set_ylabel("MAE (% cTnT+)" if kind == "mae" else "Predicted (% cTnT+)")
    add_panel_legend(fig, PANELS["+INS"], fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.91), pad=0.6, w_pad=1.1)
    return fig


def save_figure(fig, output, name):
    for extension in ("png", "pdf"):
        fig.savefig(output / f"{name}.{extension}", dpi=300, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def main(analysis="qpcr_rbf"):
    tables, output = TABLES / analysis, FIGURES / analysis
    predictions = pd.read_csv(tables / "predictions.csv")
    performance = pd.read_csv(tables / "performance.csv")
    output.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(FIGURE_STYLE):
        if analysis == "qpcr_rbf":
            for stage, slug in STAGE_SLUGS.items():
                save_figure(plot_main(predictions, performance, stage), output, slug)
        else:
            for kind in ("parity", "mae"):
                save_figure(plot_supplemental(predictions, performance, kind), output, kind)
    print(f"Figures saved to {output}.")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--analysis", choices=("qpcr_rbf", "qpcr_linear", "strober_rbf"), default="qpcr_rbf")
    main(parser.parse_args().analysis)
