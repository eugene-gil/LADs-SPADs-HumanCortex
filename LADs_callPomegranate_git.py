from pybedtools import BedTool
from pomegranate.hmm import DenseHMM
from pomegranate.distributions import Normal
from functools import reduce
import torch
import pyBigWig  
import argparse
import os
import sys
import numpy as np
import pandas as pd
import logging

FORMAT = '%(levelname)s @ %(asctime)s: %(message)s'
DATEFMT = '%m/%d/%Y %I:%M:%S %p'
logging.basicConfig(
        stream=sys.stderr,
        level=logging.INFO,
        format=FORMAT,
        datefmt=DATEFMT
    )

# Device configuration
device = "cpu" if torch.cuda.is_available() else "cpu"
chroms_canonical = ["chr" + str(x) for x in range(1,23)] + ["chrX", "chrY"]
bl_bed_hg38 = BedTool("/nfs/mcole/genomes/hg38/bowtie2/gencode/ENCFF356LFX.bed.gz")
bl_bed_mm10 = BedTool("/nfs/mcole/genomes/mm10/bowtie2/gencode/ENCFF547MET.bed.gz")



def bigwig_to_dataframe(bigwig_file, bin_size=10 ** 4):
    """
    Adjusts binsize of bigwig_file and converts it to a DataFrame.
    
    Parameters:
    - bigwig_file: Path to the BigWig file.
    - bin_size: Size of each bin (default is 10^4).
    
    Returns:
    - A pandas DataFrame with adjusted binsize values.
    
    Raises:
    - FileNotFoundError: If the specified BigWig file does not exist.
    - ValueError: For various issues such as invalid chromosome data or bin size.
    """
    try:
        # Open the BigWig file
        bw = pyBigWig.open(bigwig_file, "r")
    except FileNotFoundError:
        raise FileNotFoundError(f"The file {bigwig_file} was not found.")
    except Exception as e:
        raise ValueError(f"Error opening the file {bigwig_file}: {e}")

    try:
        # Initialize lists to hold data
        chrom_data = []
        start_data = []
        end_data = []
        value_data = []

        # Check if chroms_canonical is defined
        if 'chroms_canonical' not in globals():
            raise ValueError("The variable 'chroms_canonical' is not defined.")

        # Iterate over each chromosome in the BigWig file
        for chrom, chrom_size in bw.chroms().items():
            if chrom in chroms_canonical:
                try:
                    # Read the values for the entire chromosome
                    values = bw.values(chrom, 0, chrom_size)
                except Exception as e:
                    raise ValueError(f"Error reading values from chromosome {chrom}: {e}")

                if values is None:
                    continue

                # Adjust the bin size
                new_bin_size = bin_size

                if new_bin_size <= 0:
                    raise ValueError("Bin size must be greater than zero.")

                # Calculate the number of bins based on the new bin size
                num_bins = chrom_size // new_bin_size

                # Aggregate values based on the new bin size
                for i in range(num_bins):
                    start = i * new_bin_size
                    end = min(start + new_bin_size, chrom_size)
                    
                    if start < end:
                        value = sum(values[start:end]) / (end - start) if any(values[start:end]) else float('nan')
                    else:
                        value = float('nan')

                    # Append the data to the lists
                    chrom_data.append(chrom)
                    start_data.append(start)
                    end_data.append(end)
                    value_data.append(value)

        # Create a DataFrame from the lists
        df = pd.DataFrame({
            'chromosome': chrom_data,
            'start': start_data,
            'end': end_data,
            'value': value_data
        })

        df = df[(df["end"] - df["start"]) == bin_size]
        """
        bed = BedTool.from_dataframe(df)

        if "grch38" in bigwig_file:
            bl_bed = bl_bed_hg38
        elif "grcm38" in bigwig_file:
            bl_bed = bl_bed_mm10
        else:
            raise ValueError("Unable to determine reference genome from file name.")

        bed_final = bed.subtract(bl_bed, A=True)
        df_final = bed_final.to_dataframe()
        """
    except Exception as e:
        bw.close()
        raise ValueError(f"Error processing the BigWig data: {e}")

    finally:
        # Ensure the BigWig file is closed
        bw.close()

    try:
        df_final = df
        df_final.columns = ['chromosome', 'start', 'end', 'value']
        df_final['value'] = pd.to_numeric(df_final['value'], errors='coerce')
        df_final = df_final[~df_final['value'].isna()]
        df_final = df_final[df_final['value'] != 0]
        df_final = df_final.sort_values(by=['chromosome', 'start'])

    except Exception as e:
        raise ValueError(f"Error processing the DataFrame: {e}")

    return df_final

def mergeReps(dfs):
    df = reduce(lambda df_a, df_b: pd.merge(df_a, df_b, on=['chromosome','start','end'], how='inner'), dfs)
    df.columns = ['chromosome', 'start', 'end'] + [f'Rep_{i+1}' for i in range(len(dfs))]
    df = df.sort_values(by=['chromosome', 'start'])
    return df

def calculate_median_values(df):
    median_df = df.copy()
    median_df['value'] = median_df.iloc[:, 3:].median(axis=1)
    return median_df[['chromosome', 'start', 'end', 'value']].sort_values(by=['chromosome', 'start'])

def hmm(bigwig_files, output_file, state_names, n_components=2, binsize=10**4, seed=1234):
    logging.info("Converting bin size of bigwigs")
    
    dfs = [bigwig_to_dataframe(bw_file, binsize) for bw_file in bigwig_files]
    merged_df = mergeReps(dfs)
    median_df = calculate_median_values(merged_df)
    X_train_np = [
    np.array([[[val] for val in merged_df[f'Rep_{i+1}'].tolist()]])
    for i, _ in enumerate(bigwig_files)
    ]
    X_train_tensor = [torch.from_numpy(X) for X in X_train_np]

    X_train = torch.cat(X_train_tensor, dim=0).to(device)
    X_pred = np.array([[[val] for val in median_df['value'].tolist()]])
    X_pred = torch.from_numpy(X_pred).to(device)
    
    model = DenseHMM([Normal().to(device) for _ in range(n_components)]).to(device)
    logging.info("Starting model fitting and prediction")
    model.fit(X_train)
    prediction = model.predict(X_pred)
    logging.info("Finished model fitting and prediction")

    median_df['group'] = prediction.cpu().detach().numpy().flatten()
    group_dict = median_df.groupby('group').agg({'value':'mean'}).sort_values(by='value')
    group_dict['states'] = state_names
    median_df = median_df.merge(group_dict[['states']], how='left', left_on='group', right_index=True)
    median_df = median_df.drop(columns=['group'])
    
    for name, group in median_df.groupby('states'):
        outfile_group = f"{output_file}.{name}.bed"
        df_merged = merge_adjacent_sequences(group)
        df_merged.iloc[:,:3].to_csv(outfile_group, sep="\t", index=False, header=False)

def merge_adjacent_sequences(bed_df, distance=1):
    """
    Merge intervals in a bed file represented as a pandas DataFrame that are within a specified distance.

    Parameters:
        bed_df (pd.DataFrame): A DataFrame representing a BED file with at least the columns 
                               'chrom', 'start', and 'end'.
        distance (int): The maximum gap between features to merge. Defaults to 1 (i.e. merge if they are 1 bp apart).

    Returns:
        pd.DataFrame: A DataFrame with the merged intervals.
    """
    # Convert the pandas DataFrame into a pybedtools BedTool object.
    bedtool_obj = BedTool.from_dataframe(bed_df)
    
    # Merge intervals that are within `distance` base pairs apart.
    # The parameter d=distance ensures that intervals with a gap of 1 (or less) bp are merged.
    merged_bedtool = bedtool_obj.merge(d=distance)
    
    # Convert the merged BedTool object back to a pandas DataFrame.
    merged_df = merged_bedtool.to_dataframe()

    return merged_df




def main():
    
    
    parser = argparse.ArgumentParser(
        description='Call Nuclear Compartment Domains using HMM',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument('-bws', '--bigwig_files', type=str, nargs='+',
                       help='Paths to bigwig files')
    parser.add_argument('-o', '--output_file', type=str, required=True,
                       help='Path to output bed file prefix')
    parser.add_argument('-n', '--n_components', type=int, default=2,
                       help='Number of expected states for compartment')
    parser.add_argument('--comp_names', type=str, default="Inter-LAD,LAD",
                       help='Comma separated list of state names')
    parser.add_argument('-bs', '--binsize', type=int, default=10**4,
                       help='Minimum expected size of compartment')
    parser.add_argument('-s', '--seed', type=int, default=1234,
                       help='Seed for random number generator')

    args = parser.parse_args()

    ret = hmm(
        args.bigwig_files, 
        args.output_file, 
        args.comp_names.split(','),
        n_components=args.n_components, 
        binsize=args.binsize,
        seed=args.seed
    )
    return ret

if __name__ == "__main__":
    main()
