#!/usr/bin/env python3

import pandas as pd
import numpy as np
import os
import re
import sys

def abs_ab_cal_zotu_data(
    zotu_table_path=None,
    stats_table_path=None,
    filter_out_reads=None,
    homogenate_volume=None,
    volume_to_dna_extraction=None,
    spikein=None,
    output_name_file="Absolute_Abundance.txt"
):
    # Load zOTU or OTU table
    zotu_table = pd.read_csv(zotu_table_path, sep="\t")

    # Identify key columns
    if "#OTU" in zotu_table.columns:
        key_columns = ["#OTU", "Sequence", "Taxonomy", "Class"]
    elif "X.OTU" in zotu_table.columns:
        zotu_table = zotu_table.rename(columns={"X.OTU": "#OTU"})
        key_columns = ["#OTU", "Sequence", "Taxonomy", "Class"]
    elif all(col in zotu_table.columns for col in ["OTU_ID", "OTU_assignment", "Taxonomy"]):
        key_columns = ["OTU_ID", "OTU_assignment", "Sequence", "Taxonomy", "Class"]
    else:
        raise ValueError("Unrecognized OTU table structure.")

    # Detect sample columns (e.g., STA0123)
    sample_columns = [col for col in zotu_table.columns if re.match(r"^[A-Za-z]{3}\d{4}.*$", col)]

    # Filter low-read counts
    #zotu_table[sample_columns] = zotu_table[sample_columns].applymap(lambda x: 0 if x < filter_out_reads else x)
    zotu_table[sample_columns] = zotu_table[sample_columns].where(zotu_table[sample_columns] >= filter_out_reads, 0)

    # Total reads per sample
    total_reads_per_sample = zotu_table[sample_columns].sum(axis=0)

    # Load statistics table
    stats_table = pd.read_csv(stats_table_path, sep="\t")
    symbiont_ratio_row = stats_table[stats_table["Statistics"] == "Symbiont_to_Extraction_Spikein_Ratio"]
    if symbiont_ratio_row.empty:
        raise ValueError("Symbiont ratio row not found.")
    symbiont_ratio = symbiont_ratio_row.iloc[0, 1:]

    # Compute multiplier
    multiplier = homogenate_volume / volume_to_dna_extraction

    # Restrict to common samples
    common_samples = [s for s in sample_columns if s in symbiont_ratio.index and s in total_reads_per_sample.index]
    # Report sample matching
    zotu_samples = set(sample_columns)
    stats_samples = set(symbiont_ratio.index)

    print("\n📊 Sample Matching Report:")
    print(f"  • Number of common samples: {len(common_samples)}")
    print(f"  • Number of samples in zOTU but not in stats table: {len(zotu_samples - stats_samples)}")
    print(f"  • Number of samples in stats table but not in zOTU: {len(stats_samples - zotu_samples)}")
    symbiont_ratio_filtered = symbiont_ratio[common_samples].astype(float)
    total_reads_filtered = total_reads_per_sample[common_samples]

    # Compute abundance factors
    abundance_factors = symbiont_ratio_filtered * spikein * multiplier / total_reads_filtered

    # Multiply abundances by factors
    abundance_matrix = zotu_table[common_samples].multiply(abundance_factors, axis=1)

    # Final output
    absolute_abundance_zotu = pd.concat([zotu_table[key_columns], abundance_matrix], axis=1)
    absolute_abundance_zotu[common_samples] = absolute_abundance_zotu[common_samples].round(4)

    # Save to file
    output_dir = os.path.dirname(zotu_table_path)
    output_path = os.path.join(output_dir, output_name_file)
    absolute_abundance_zotu.to_csv(output_path, sep="\t", index=False, float_format="%.4f")

    print(f"\n✅ Absolute abundance table saved to: {output_path}")

def print_help():
    print(
        "\nUsage:\n"
        "  python abs_abun_function5.py <zotu_table_path> <stats_table_path> <filter_out_reads> "
        "<homogenate_volume> <volume_to_dna_extraction> <spikein> <output_name_file>\n"
        "\nArguments:\n"
        "  zotu_table_path          Path to the decontaminated zOTU or OTU table (tab-separated .txt).\n"
        "  stats_table_path         Path to the statistics table from QUACK (tab-separated .txt).\n"
        "  filter_out_reads         Integer. Reads below this threshold will be set to 0 (e.g., 20).\n"
        "  homogenate_volume        Volume used for homogenate (μL), typically 200.\n"
        "  volume_to_dna_extraction Volume used for DNA purification (μL), typically 40.\n"
        "  spikein                  Number of spike-ins per sample (e.g., 20000).\n"
        "  output_name_file         Name of output file (e.g., Absolute_Abundance.txt).\n"
    )

if __name__ == "__main__":
    if len(sys.argv) != 8:
        print_help()
    else:
        abs_ab_cal_zotu_data(
            zotu_table_path=sys.argv[1],
            stats_table_path=sys.argv[2],
            filter_out_reads=int(sys.argv[3]),
            homogenate_volume=float(sys.argv[4]),
            volume_to_dna_extraction=float(sys.argv[5]),
            spikein=int(sys.argv[6]),
            output_name_file=sys.argv[7]
        )
