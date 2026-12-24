"""Plot the two global comparisons. Adapted from the original Fig 1F and 1G scripts."""
from __future__ import annotations
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.stats import mannwhitneyu, false_discovery_control
ROOT = Path(__file__).resolve().parent
OUTPUT_STEM = 'Fig1G_Dominant_vs_Non-dominant'
BLUE = "#2E86AB"
BLUE_EDGE = "#075E87"
GREEN = "#78A96B"
GREEN_EDGE = "#4A873E"
JITTER_SEED = 20260927
PURPLE = "#8A007A"
PURPLE_LIGHT = "#B54AA7"
ZERO_LINE = "#B247A1"
HEADER_FILL = "#E8E8E8"
def style():
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 13,
            "axes.labelsize": 18,
            "xtick.labelsize": 15,
            "ytick.labelsize": 15,
            "axes.linewidth": 1.8,
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def plot_f(item: dict[str, object], output_dir: Path) -> None:
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    prepared: pd.DataFrame = item["prepared"]
    stats_out: dict[str, object] = item["stats"]
    left_name = str(item["left_name"])
    right_name = str(item["right_name"])
    group_names = [left_name, right_name]
    colors = [BLUE, GREEN]
    edges = [BLUE_EDGE, GREEN_EDGE]
    positions = [0, 1]
    arrays = [
        prepared.loc[prepared["Group"].eq(group), "ARG_density"].to_numpy(dtype=float)
        for group in group_names
    ]

    # Square final page; the axes height matches the B/C plotting panels.
    fig, ax = plt.subplots(figsize=(170 / 25.4, 170 / 25.4), facecolor="white")
    violin = ax.violinplot(
        arrays,
        positions=positions,
        widths=0.62,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        bw_method=0.35,
        points=240,
    )
    for body, color, edge in zip(violin["bodies"], colors, edges):
        # Keep the violin interior completely white/transparent.  Color is
        # reserved for the outer distribution contour and the box itself.
        body.set_facecolor("none")
        body.set_edgecolor(edge)
        body.set_linewidth(2.6)
        body.set_alpha(1.0)

    for position, group, color, edge, values in zip(positions, group_names, colors, edges, arrays):
        box = ax.boxplot(
            [values],
            positions=[position],
            widths=0.28,
            patch_artist=True,
            showfliers=False,
            whis=1.5,
            manage_ticks=False,
            zorder=4,
            boxprops={
                "facecolor": mpl.colors.to_rgba(color, 0.52),
                "edgecolor": edge,
                "linewidth": 1.9,
            },
            medianprops={"color": "#222222", "linewidth": 2.1},
            whiskerprops={"color": edge, "linewidth": 1.7},
            capprops={"color": edge, "linewidth": 1.7},
        )
        for patch in box["boxes"]:
            patch.set_zorder(4)

        subset = prepared.loc[prepared["Group"].eq(group)]
        large_group = len(subset) > 500
        ax.scatter(
            subset["plot_x"],
            subset["plot_y"],
            s=7 if large_group else 23,
            facecolors=mpl.colors.to_rgba(color, 0.08 if large_group else 0.24),
            edgecolors=mpl.colors.to_rgba(edge, 0.18 if large_group else 0.48),
            linewidths=0.30 if large_group else 0.75,
            zorder=3,
        )

    data_max = max(float(np.max(arrays[0])), float(np.max(arrays[1])))
    bracket_y = data_max + 0.60
    bracket_h = 0.36
    ax.plot(
        [0, 0, 1, 1],
        [bracket_y, bracket_y + bracket_h, bracket_y + bracket_h, bracket_y],
        color="#333333",
        linewidth=1.35,
        clip_on=False,
    )
    mantissa, exponent = f"{stats_out['P_BH']:.2e}".split('e')
    annotation = (
        f"$r_{{rb}}$ = {float(stats_out['r_rb']):.3f}\n"
        rf"$p_{{\mathrm{{BH}}}}$ = {mantissa} $\times 10^{{{int(exponent)}}}$"
    )
    ax.text(
        0.5,
        bracket_y + bracket_h + 0.18,
        annotation,
        ha="center",
        va="bottom",
        fontsize=14,
        linespacing=1.15,
    )

    top = data_max + 3.55
    ax.set_xlim(-0.58, 1.58)
    ax.set_ylim(-0.55, top)
    ax.set_yticks(np.arange(0, data_max + 0.001, 5))
    ax.set_ylabel(r"ARG density (ARGs Mb$^{-1}$)", labelpad=12)
    ax.set_xlabel("")
    labels = [
        f"{left_name}\n(n = {int(stats_out['n_left'])})",
        f"{right_name}\n(n = {int(stats_out['n_right']):,})",
    ]
    ax.set_xticks(positions, labels)
    ax.tick_params(axis="y", width=1.2, length=4)
    ax.tick_params(axis="x", width=1.2, length=4, pad=5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.8)
    ax.spines["bottom"].set_linewidth(1.8)
    ax.grid(False)
    ax.set_facecolor("white")
    ax.text(-0.16, 1.02, "(F)", transform=ax.transAxes, fontsize=22, fontweight="bold", ha="left", va="top")
    fig.subplots_adjust(left=0.22, right=0.965, bottom=0.20, top=0.84)

    stem = str(item["stem"])
    fig.savefig(output_dir / f"{stem}.pdf", facecolor="white")
    plt.close(fig)
    prepared.to_csv(output_dir / f"{stem}_plot_data.csv", index=False, encoding="utf-8-sig")


def plot_g(data: pd.DataFrame, output_dir: Path) -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.unicode_minus": False,
        }
    )

    fig, ax = plt.subplots(figsize=(2.95, 4.80), facecolor="white")
    x = np.arange(len(data), dtype=float)
    estimate = data["Estimate"].to_numpy(dtype=float)
    ci_low = data["CI95_low"].to_numpy(dtype=float)
    ci_high = data["CI95_high"].to_numpy(dtype=float)
    yerr = np.vstack([estimate - ci_low, ci_high - estimate])
    colors = [PURPLE, PURPLE_LIGHT]

    ax.axhline(
        0.0,
        color=ZERO_LINE,
        linewidth=1.25,
        linestyle=(0, (3, 3)),
        alpha=0.85,
        zorder=1,
    )

    for i, color in enumerate(colors):
        ax.errorbar(
            x[i],
            estimate[i],
            yerr=yerr[:, i : i + 1],
            fmt="o",
            markersize=8.2,
            markerfacecolor="white",
            markeredgecolor=color,
            markeredgewidth=2.2,
            ecolor=color,
            elinewidth=2.0,
            capsize=5.0,
            capthick=1.8,
            zorder=3,
        )
        ax.text(
            x[i],
            ci_high[i] + 0.020,
            data.loc[i, "p_label"],
            ha="center",
            va="bottom",
            fontsize=8.8,
            color="#222222",
        )

    ax.set_xlim(-0.58, 1.58)
    ax.set_ylim(-0.055, 0.285)
    ax.set_yticks([0.0, 0.1, 0.2])
    ax.set_yticklabels(["0.0", "0.1", "0.2"])
    ax.set_xticks(x)
    ax.set_xticklabels(data["model_label"].tolist(), fontsize=10.8)
    ax.set_ylabel("Effect size", fontsize=13.0, labelpad=8)
    ax.set_xlabel("")
    ax.tick_params(axis="y", labelsize=10.5, width=1.15, length=4)
    ax.tick_params(axis="x", width=1.15, length=4, pad=6)

    for side in ["left", "bottom", "right", "top"]:
        ax.spines[side].set_color("#222222")
        ax.spines[side].set_linewidth(1.25)
    ax.grid(False)
    ax.set_facecolor("white")

    header = Rectangle(
        (0.0, 1.015),
        1.0,
        0.095,
        transform=ax.transAxes,
        facecolor=HEADER_FILL,
        edgecolor="none",
        clip_on=False,
        zorder=0,
    )
    ax.add_patch(header)
    ax.text(
        0.5,
        1.062,
        "ARG density",
        transform=ax.transAxes,
        ha="center",
        va="center",
        fontsize=12.8,
        fontweight="bold",
        color="#202020",
        clip_on=False,
    )
    ax.text(
        -0.30,
        1.105,
        "(G)",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=14,
        fontweight="bold",
        color="black",
        clip_on=False,
    )

    fig.subplots_adjust(left=0.27, right=0.97, bottom=0.19, top=0.84)
    fig.savefig(
        output_dir / f"{OUTPUT_STEM}.pdf",
        facecolor="white",
        bbox_inches="tight",
        pad_inches=0.04,
    )
    plt.close(fig)

def main():
    out=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'recomputed'
    if any((out/p).exists() for p in ['Fig1F_Dominant_vs_Non-dominant.pdf',
            'Fig1F_Dominant_vs_Non-dominant_plot_data.csv',OUTPUT_STEM+'.pdf']):
        raise FileExistsError('Use a fresh output directory.')
    dat=pd.read_csv(ROOT/'S2_bacteria_6281.csv')
    stats=pd.read_csv(out/'Fig1F_statistics.csv')
    models=pd.read_csv(out/'Fig1G_PGLS_plot_data.csv')
    names=['Dominant','Non-dominant']
    assert len(dat)==dat.Genome.nunique()==6281
    assert list(dat.Group.value_counts().reindex(names))==[59,6222]
    assert np.allclose(dat.ARG_count*1e6/dat.Genome_size,dat.ARG_density)
    prob=[]
    for row in stats.itertuples():
        x,y=[dat.loc[dat.Group==lab,row.metric] for lab in names]
        u,p=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
        assert u==row.U and np.isclose(p,row.P_raw,rtol=1e-8,atol=0)
        prob.append(p)
    assert np.allclose(false_discovery_control(prob,method='bh'),stats.P_BH,rtol=1e-8,atol=0)
    rng=np.random.default_rng(JITTER_SEED)
    frames=[]
    for i,lab in enumerate(names):
        part=dat.loc[dat.Group==lab].sort_values('Genome').copy()
        part['jitter_x']=np.clip(rng.normal(0,.105,len(part)),-.24,.24)
        part['plot_x']=i+part.jitter_x
        part['plot_y']=part.ARG_density
        part['group_order']=i+1
        part['group_n']=len(part)
        part['group_color']=[BLUE,GREEN][i]
        frames.append(part)
    style()
    plot_f(dict(prepared=pd.concat(frames,ignore_index=True),
        stats=stats.loc[stats.metric=='ARG_density'].iloc[0].to_dict(),
        left_name=names[0],right_name=names[1],stem='Fig1F_Dominant_vs_Non-dominant'),out)
    assert (models.N==6281).all() and list(models.model_order)==[1,2]
    models['p_label']=models['p.value'].map(lambda p: f'$p$ = {p:.5f}')
    plot_g(models,out)

if __name__=='__main__':
    main()
