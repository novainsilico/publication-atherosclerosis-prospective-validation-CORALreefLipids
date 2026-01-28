import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib import rcParams


def set_up_graphical_backend(fontscale=1.2, context='notebook'):
    sns.set_theme(context=context, font_scale=fontscale)
    text_color = 'black'
    sns.set_style('whitegrid', {'grid.color': '#e0edf5',
                                'axes.edgecolor': '#88bcdd',
                                'axes.labelcolor': text_color,
                                'patches.edgecolor': text_color,
                                'text.color': text_color})
    rcParams['axes.spines.right'] = False
    rcParams['axes.spines.top'] = False
    rcParams['text.color'] = text_color
    rcParams['font.family'] = 'sans-serif'
    rcParams['font.sans-serif'] = ['Inter'] + rcParams['font.sans-serif']


def validation_plot():
    table = pd.read_csv("data/summarized-ldlc.csv")
    print(table)

    color1 = sns.color_palette()[0]
    color2 = "#F8766D"
    color3 = "#07BEC3"

    cat2 = 'Merck primary analysis'
    cat3 = 'Merck post hoc reanalysis'

    ax = sns.lineplot(table[table.Origin == 'Simu'], x='Time', y='Value')

    width = table[table.Origin == cat2].High - table[table.Origin == cat2].Low
    ax.errorbar(table[table.Origin == cat2].Time-0.1, table[table.Origin == cat2].Value2, width/2, capsize=4, fmt=' ', ecolor=color2)

    width = table[table.Origin == cat3].High - table[table.Origin == cat3].Low
    ax.errorbar(table[table.Origin == cat3].Time+0.1, table[table.Origin == cat3].Value2, width/2, capsize=4, fmt=' ', ecolor=color3)

    width = table[table.Origin == 'Simu'].High - table[table.Origin == 'Simu'].Low
    ax.errorbar(table[table.Origin == 'Simu'].Time, table[table.Origin == 'Simu'].Value2, width/2, capsize=4, fmt=' ', ecolor=color1)

    ax.scatter(table[table.Origin == 'Simu'].Time, table[table.Origin == 'Simu'].Value, s=10, color=color1)

    ax.set_xlabel('Time (weeks)')
    ax.set_ylabel('Reduction in LDL-C compared to placebo (%)')

    ax.set_ylim(-100, 1)
    ax.set_xticks([0, 8, 12, 24, 36, 52])
    ax.tick_params(axis='both', which='both', direction='out', length=4, left=True, bottom=True)
    plt.savefig("plots/plot_validation_original.svg")


    fig = plt.figure(figsize=(2.8, 1.8), layout='tight')
    ax = fig.add_subplot()

    width = table[table.Origin == cat2].High - table[table.Origin == cat2].Low
    ax.errorbar(table[table.Origin == cat2].Time-1.5, table[table.Origin == cat2].Value2, width/2, capsize=4, fmt=' ', ecolor=color2)

    width = table[table.Origin == cat3].High - table[table.Origin == cat3].Low
    ax.errorbar(table[table.Origin == cat3].Time+1.5, table[table.Origin == cat3].Value2, width/2, capsize=4, fmt=' ', ecolor=color3)

    subtable = table[(table.Origin == 'Simu') & ((table.Time == 24) | (table.Time == 52))]
    width = subtable.High - subtable.Low
    ax.errorbar(subtable.Time, subtable.Value2, width/2, capsize=4, fmt=' ', ecolor=color1)
    ax.scatter(subtable.Time, subtable.Value, s=15, color=color1)
    ax.scatter(table[table.Origin == cat2].Time-1.5, table[table.Origin == cat2].Value2, s=15, marker='x', color=color2)
    ax.scatter(table[table.Origin == cat3].Time+1.5, table[table.Origin == cat3].Value2, s=15, marker='^', color=color3)
    ax.set_xticks([24, 52])
    ax.set_yticks([-60, -50, -40])
    ax.set_xlim(18, 59)
    ax.tick_params(axis='both', which='both', direction='out', length=4, left=True, bottom=True)

    plt.savefig("plots/plot_validation_zoom.svg")

    fig = plt.figure(figsize=(6, 4), layout='tight')
    ax = fig.add_subplot()
    ax = sns.lineplot(table, x='Time', y='Value', hue='Origin', hue_order=['Simu', cat2, cat3])
    plt.savefig("plots/plot_validation_legend.svg")


set_up_graphical_backend()
validation_plot()
