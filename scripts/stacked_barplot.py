#!/usr/bin/env python3
"""
Create stacked bar plots from readlength.tsv data
Generates normal, logarithmic and percentage Y-axis versions
Shows read length distribution by sample
"""

import argparse
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os
from pathlib import Path


def create_plots(input_file, output_folder):
    """
    Create normal, log scale and percentage stacked bar plots
    
    Args:
        input_file: Path to input TSV file
        output_folder: Path to output folder for PNG files
    """
    # Ensure output folder exists
    Path(output_folder).mkdir(parents=True, exist_ok=True)
    
    df = pd.read_csv(input_file, sep='\t')
    columns = [
        'reads_0-20bp', 'reads_21-35bp', 'reads_36-50bp',
        'reads_51-100bp', 'reads_101-250bp', 'reads_251-500bp',
        'reads_501+bp',
    ]
    samples = df['sample'].values
    data_to_plot = df[columns].values
    totals = df['total_reads'].values
    if (df[columns].isna().any().any() or df['total_reads'].isna().any()
            or (data_to_plot < 0).any() or (totals < 0).any()
            or (data_to_plot.sum(axis=1) != totals).any()):
        raise ValueError('Read counts must be non-negative and bins must sum to total_reads')
    x = np.arange(len(samples))
    width = 0.8
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2']
    labels = ['0-20 bp', '21-35 bp', '36-50 bp', '51-100 bp',
              '101-250 bp', '251-500 bp', '501+ bp']
    
    # ===== NORMAL SCALE PLOTS =====
    # Plot 1: Stacked bar chart (normal scale, ranges)
    fig, ax = plt.subplots(figsize=(18, 10))
    
    bottom = np.zeros(len(samples))
    for i, (label, color) in enumerate(zip(labels, colors)):
        ax.bar(x, data_to_plot[:, i], width, label=label, bottom=bottom, color=color)
        bottom += data_to_plot[:, i]
    
    ax.set_xlabel('Sample', fontsize=12, fontweight='bold')
    ax.set_ylabel('Number of Reads', fontsize=12, fontweight='bold')
    ax.set_title('Stacked Bar Plot of Read Length Distribution by Sample', fontsize=14, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(samples, rotation=90, ha='right', fontsize=9)
    ax.legend(loc='upper right', fontsize=10)
    ax.grid(axis='y', alpha=0.3)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{x/1e6:.1f}M' if x >= 1e6 else f'{x/1e3:.0f}K'))
    
    plt.tight_layout()
    output_path_1 = os.path.join(output_folder, 'stacked_barplot.png')
    plt.savefig(output_path_1, dpi=300, bbox_inches='tight')
    print(f"Stacked bar plot saved to: {output_path_1}")
    plt.close()
    
    # ===== LOG SCALE PLOTS =====
    fig3, ax3 = plt.subplots(figsize=(18, 10))
    
    bottom3 = np.zeros(len(samples))
    for i, (label, color) in enumerate(zip(labels, colors)):
        ax3.bar(x, data_to_plot[:, i], width, label=label, bottom=bottom3, color=color)
        bottom3 += data_to_plot[:, i]
    
    ax3.set_xlabel('Sample', fontsize=12, fontweight='bold')
    ax3.set_ylabel('Number of Reads (log scale)', fontsize=12, fontweight='bold')
    ax3.set_title('Stacked Bar Plot of Read Length Distribution by Sample (Log Y-axis)', fontsize=14, fontweight='bold')
    ax3.set_xticks(x)
    ax3.set_xticklabels(samples, rotation=90, ha='right', fontsize=9)
    ax3.legend(loc='upper right', fontsize=10)
    ax3.set_yscale('log')
    ax3.grid(axis='y', alpha=0.3, which='both')
    
    plt.tight_layout()
    output_path_3 = os.path.join(output_folder, 'stacked_barplot_log.png')
    plt.savefig(output_path_3, dpi=300, bbox_inches='tight')
    print(f"Stacked bar plot (log scale) saved to: {output_path_3}")
    plt.close()

    percentages = np.divide(
        data_to_plot * 100.0, totals[:, None],
        out=np.zeros_like(data_to_plot, dtype=float), where=totals[:, None] != 0,
    )
    fig_percent, ax_percent = plt.subplots(figsize=(18, 10))
    bottom_percent = np.zeros(len(samples))
    for i, (label, color) in enumerate(zip(labels, colors)):
        ax_percent.bar(x, percentages[:, i], width, label=label, bottom=bottom_percent, color=color)
        bottom_percent += percentages[:, i]
    for i in np.flatnonzero(totals == 0):
        ax_percent.text(x[i], 2, 'No reads', rotation=90, ha='center', va='bottom')
    ax_percent.set_xlabel('Sample', fontsize=12, fontweight='bold')
    ax_percent.set_ylabel('Reads (%)', fontsize=12, fontweight='bold')
    ax_percent.set_title('Read Length Distribution by Sample (%)', fontsize=14, fontweight='bold')
    ax_percent.set_xticks(x)
    ax_percent.set_xticklabels(samples, rotation=90, ha='right', fontsize=9)
    ax_percent.set_ylim(0, 100)
    ax_percent.legend(loc='upper right', fontsize=10)
    ax_percent.grid(axis='y', alpha=0.3)
    plt.tight_layout()
    output_path_percent = os.path.join(output_folder, 'stacked_barplot_percent.png')
    plt.savefig(output_path_percent, dpi=300, bbox_inches='tight')
    print(f"Stacked bar plot (percent) saved to: {output_path_percent}")
    plt.close()
    
    print("\nAll plots generated successfully!")


def main():
    parser = argparse.ArgumentParser(
        description='Create stacked bar plots from readlength data (normal, log and percent)'
    )
    parser.add_argument('-i', '--input', required=True, help='Input TSV file path')
    parser.add_argument('-o', '--output', required=True, help='Output folder path')
    
    args = parser.parse_args()
    
    if not os.path.exists(args.input):
        print(f"Error: Input file '{args.input}' not found!")
        exit(1)
    
    create_plots(args.input, args.output)


if __name__ == '__main__':
    main()
