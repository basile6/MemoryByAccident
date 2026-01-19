import numpy as np
import jax.numpy as jnp
import matplotlib.pyplot as plt
from jax import value_and_grad, random, grad
import random as rand

def get_ind_stable(data):
    # rates [0.1, 50]Hz for all break durations (used to be 0.1)
    cond_rate = np.all(np.logical_and(0.1 <= data["rate"], data["rate"] <= 100), axis=1)
    print(np.sum(cond_rate),"/",len(data), "rules fulfill the rate condition", np.sum(cond_rate)/len(data)*100,"%")

    # cv > 0.7 for all break durations
    cond_cv = np.all((data["cv_isi"] >= 0.7), axis=1)
    print(np.sum(cond_cv),"/",len(data), "rules fulfill the cv condition", np.sum(cond_cv)/len(data)*100,"%")

    # weef weif < 0.5, wief, wiif < 5 after 4h
    cond_wf = np.logical_and( np.logical_and(data["weef"][:,-1] <= 0.5, data["weif"][:,-1] <= 0.5), np.logical_and(data["wief"][:,-1] <= 5, data["wiif"][:,-1] <= 5) )
    print(np.sum(cond_wf),"/",len(data), "rules fulfill the wf condition", np.sum(cond_wf)/len(data)*100,"%")

    # w_blow <= 0.1 after 4h (allowing for weights to do crazy stuff during the task itself), used to be fpr
    cond_wb = data["w_blow"][:,-1] <= 0.1
    print(np.sum(cond_wb),"/",len(data), "rules fulfill the w_blow condition", np.sum(cond_wb)/len(data)*100,"%")

    # # w_creep < 0.2
    # cond_wc = np.logical_and(data["w_creep"][:,-1] <= 0.2, data["w_creep"][:,-2] <= 0.2)
    # print(np.sum(cond_wc),"/",len(data), "rules fulfill the wc condition", np.sum(cond_wc)/len(data)*100,"%")

    cond_all = np.logical_and(np.logical_and(np.logical_and(cond_rate,cond_cv), cond_wf), cond_wb)
    print(np.sum(cond_all),"/",len(data), "rules fulfill all conditions", np.sum(cond_all)/len(data)*100,"%")
    return(cond_all)

def plot_4_rules(thetas,
                n_bins=1000,
                x_lim=[-0.2,0.2],
                y_lim = [-1,1],
                y_ticks=[],
                x_ticks=[],
                x_ticklabels=None,
                x_label=r'$\Delta t$',
                y_label=r'$\Delta w$',
                color_ee=(165/256,42/256,42/256),
                color_ei=(242/256, 140/256, 40/256),
                color_ie=(8/256, 143/256, 143/256),
                color_ii=(47/256, 85/256, 151/256),
                color_ylabel="black",
                figsize=(0.6,0.1),
                labelpad_xlabel=1,
                fontsize=10,
                labelpad_ylabel=27,
                linewidth=0.8,
                axwidth=0.8,
                dpi=600,
                xticks_pad=0,
                yticks_pad=0,
                rotation=0,
                font='arial',
                y_ticklabels=None,
                save_fig=False,
                path=""):
    fig, (ax1, ax2, ax3, ax4) = plt.subplots(1,4,figsize=figsize, dpi=dpi, gridspec_kw={'width_ratios': [1, 1, 1, 1]})

    ts = np.linspace(x_lim[0], x_lim[1],num=n_bins)
    ind_t_pos = 0
    while ts[ind_t_pos] < 0:
        ind_t_pos += 1

    dws = np.array([thetas[2] + thetas[3] + thetas[5]*np.exp(-np.abs(ts[i])/thetas[1]) for i in range(ind_t_pos)])
    dws = np.append(dws, np.array([thetas[2] + thetas[3] + thetas[4]*np.exp(-np.abs(ts[i])/thetas[0]) for i in range(ind_t_pos, len(ts))]), axis=0)
    line1_1, = ax1.plot(ts[:n_bins//2], dws[:n_bins//2], color=color_ee, linewidth=linewidth)
    line1_2, = ax1.plot(ts[n_bins//2:], dws[n_bins//2:], color=color_ee, linewidth=linewidth)
    ax1.set_xlim(x_lim)
    ax1.set_xticks(x_ticks)
    ax1.set_ylim([-1.15*np.max(np.abs(dws)), 1.15*np.max(np.abs(dws))])
    ax1.set_yticks(y_ticks)
    # ax1.set_ylabel(y_label, fontsize=fontsize, fontname=font, labelpad = labelpad_ylabel, color=color_ylabel)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['bottom'].set_linewidth(axwidth)
    ax1.spines['left'].set_linewidth(axwidth)
    ax1.spines['bottom'].set_position('zero')
    ax1.spines['left'].set_position('zero')
    ax1.tick_params(axis='x', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=xticks_pad)
    ax1.tick_params(axis='y', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=yticks_pad)
    line1_1.set_solid_capstyle('round')
    line1_2.set_solid_capstyle('round')

    dws = np.array([thetas[2+6] + thetas[3+6] + thetas[5+6]*np.exp(-np.abs(ts[i])/thetas[1+6]) for i in range(ind_t_pos)])
    dws = np.append(dws, np.array([thetas[2+6] + thetas[3+6] + thetas[4+6]*np.exp(-np.abs(ts[i])/thetas[0+6]) for i in range(ind_t_pos, len(ts))]), axis=0)
    # line2 = ax2.plot(ts, dws, color=color_ei, linewidth=linewidth)
    line2_1, = ax2.plot(ts[:n_bins//2], dws[:n_bins//2], color=color_ei, linewidth=linewidth)
    line2_2, = ax2.plot(ts[n_bins//2:], dws[n_bins//2:], color=color_ei, linewidth=linewidth)
    ax2.set_xlim(x_lim)
    ax2.set_xticks(x_ticks)
    ax2.set_ylim([-1.15*np.max(np.abs(dws)), 1.15*np.max(np.abs(dws))])
    ax2.set_yticks(y_ticks)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.spines['bottom'].set_linewidth(axwidth)
    ax2.spines['left'].set_linewidth(axwidth)
    ax2.spines['bottom'].set_position('zero')
    ax2.spines['left'].set_position('zero')
    ax2.tick_params(axis='x', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=xticks_pad)
    ax2.tick_params(axis='y', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=yticks_pad)
    line2_1.set_solid_capstyle('round')
    line2_2.set_solid_capstyle('round')

    dws = np.array([thetas[2+2*6] + thetas[3+2*6] + thetas[5+2*6]*np.exp(-np.abs(ts[i])/thetas[1+2*6]) for i in range(ind_t_pos)])
    dws = np.append(dws, np.array([thetas[2+2*6] + thetas[3+2*6] + thetas[4+2*6]*np.exp(-np.abs(ts[i])/thetas[0+2*6]) for i in range(ind_t_pos, len(ts))]), axis=0)
    # line3 = ax3.plot(ts, dws, color=color_ie, linewidth=linewidth)
    line3_1, = ax3.plot(ts[:n_bins//2], dws[:n_bins//2], color=color_ie, linewidth=linewidth)
    line3_2, = ax3.plot(ts[n_bins//2:], dws[n_bins//2:], color=color_ie, linewidth=linewidth)
    ax3.set_xlim(x_lim)
    ax3.set_xticks(x_ticks)
    ax3.set_ylim([-1.15*np.max(np.abs(dws)), 1.15*np.max(np.abs(dws))])
    ax3.set_yticks(y_ticks)
    ax3.spines['top'].set_visible(False)
    ax3.spines['right'].set_visible(False)
    ax3.spines['bottom'].set_linewidth(axwidth)
    ax3.spines['left'].set_linewidth(axwidth)
    ax3.spines['bottom'].set_position('zero')
    ax3.spines['left'].set_position('zero')
    ax3.tick_params(axis='x', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=xticks_pad)
    ax3.tick_params(axis='y', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=yticks_pad)
    line3_1.set_solid_capstyle('round')
    line3_2.set_solid_capstyle('round')

    dws = np.array([thetas[2+3*6] + thetas[3+3*6] + thetas[5+3*6]*np.exp(-np.abs(ts[i])/thetas[1+3*6]) for i in range(ind_t_pos)])
    dws = np.append(dws, np.array([thetas[2+3*6] + thetas[3+3*6] + thetas[4+3*6]*np.exp(-np.abs(ts[i])/thetas[0+3*6]) for i in range(ind_t_pos, len(ts))]), axis=0)
    # line4 = ax4.plot(ts, dws, color=color_ii, linewidth=linewidth)
    line4_1, = ax4.plot(ts[:n_bins//2], dws[:n_bins//2], color=color_ii, linewidth=linewidth)
    line4_2, = ax4.plot(ts[n_bins//2:], dws[n_bins//2:], color=color_ii, linewidth=linewidth)
    ax4.set_xlim(x_lim)
    ax4.set_xticks(x_ticks)
    ax4.set_ylim([-1.15*np.max(np.abs(dws)), 1.15*np.max(np.abs(dws))])
    ax4.set_yticks(y_ticks)
    ax4.spines['top'].set_visible(False)
    ax4.spines['right'].set_visible(False)
    ax4.spines['bottom'].set_linewidth(axwidth)
    ax4.spines['left'].set_linewidth(axwidth)
    ax4.spines['bottom'].set_position('zero')
    ax4.spines['left'].set_position('zero')
    ax4.tick_params(axis='x', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=xticks_pad)
    ax4.tick_params(axis='y', width=axwidth, labelsize=fontsize, length=2*axwidth, pad=yticks_pad)
    line4_1.set_solid_capstyle('round') #'butt', 'projecting', 'round'
    line4_2.set_solid_capstyle('round')

    # fig.text(0.1, 0.05, x_label, ha='center')
    # fig.text(0.05, 0.6, y_label, va='center', rotation='vertical')
    plt.subplots_adjust(wspace=0.2, hspace=0)
    if save_fig:
        plt.savefig(path, transparent=True)
    fig.show()

def plot_regression_bars(coeffs,
                         figsize=(10, 4), dpi=300,
                         fontsize=18, font='DejaVu Sans',
                         linewidth=2.5, axwidth=2,
                         bar_color='steelblue',
                         group_lines=(0, 6, 12, 18, 24),
                         thin_lines=None,
                         xtick_labels=None,
                         xtick_label_colors=None,
                         background_colors=None,
                         background_regions=None,
                         x_lim=None,
                         title=None):
    """
    Plot regression coefficients with grouped lines, custom tick label layout, and label coloring.

    Parameters
    ----------
    xtick_label_colors : list of str
        List of color strings for each x-tick label (must match length of coeffs or xtick_labels).
    """

    n = len(coeffs)
    if thin_lines is None:
        thin_lines = range(n)

    if xtick_labels is None:
        xtick_labels = [''] * n
    else:
        xtick_labels = xtick_labels + [''] * (n - len(xtick_labels))

    # Offset every other label with newline
    formatted_labels = [f'\n{lbl}' if i % 2 else lbl for i, lbl in enumerate(xtick_labels)]

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)

    # Background bands
    if background_colors and background_regions:
        for i in range(len(background_regions) - 1):
            color = background_colors[i % len(background_colors)]
            ax.axvspan(background_regions[i], background_regions[i+1], color=color, zorder=-1)

    ax.bar(range(n), coeffs, width=0.7, color=bar_color, alpha=1, align='center')

    # Bold separators
    for x in np.array(group_lines) - 0.5:
        ax.axvline(x=x, color='black', linewidth=axwidth)

    # Thin dashed lines
    for x in thin_lines:
        ax.axvline(x=x, color='black', linestyle='--', linewidth=0.5, zorder=0.5)

    ax.axhline(0, color='black', linewidth=axwidth)

    ax.set_xticks(range(n))
    ax.set_xticklabels(formatted_labels, fontsize=fontsize)

    for i, tick in enumerate(ax.get_xticklabels()):
        tick.set_fontname(font)
        if xtick_label_colors and i < len(xtick_label_colors):
            tick.set_color(xtick_label_colors[i])

    for tick in ax.get_yticklabels():
        tick.set_fontname(font)

    ax.tick_params(width=axwidth, labelsize=fontsize, pad=0)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_linewidth(axwidth)
    ax.spines['left'].set_linewidth(axwidth)

    if x_lim is not None:
        ax.set_xlim(x_lim)

    if title is not None:
        plt.title(title, fontsize=fontsize, fontname=font)

    plt.show()