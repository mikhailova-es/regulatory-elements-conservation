import os
import numpy as np
import pandas as pd
from Bio import SeqIO


folder_paths = ['intermediate_data/E_coli/intergenic_regions/ortologs_divergons_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_sinvergons+_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_sinvergons-_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_convergons_align/tf_factors_alignments/']

ic_threshold = 1.0

complement = {
    'a': 't',
    't': 'a',
    'g': 'c',
    'c': 'g'
}


tf_name = {}

with open('data/E_coli/regulatory_elements/tf-factors.tsv', 'r') as inp:
    for line in inp:
        parts = line.strip().split('\t')
        if len(parts) >= 2:
            tf_name[parts[0]] = parts[1]


tf_ic = {}

for folder_path in folder_paths:

    for file in os.listdir(folder_path):

        filepath = os.path.join(folder_path, file)

        if not os.path.isfile(filepath):
            continue

        factor_id = file.split('_')[-3].strip()

        if factor_id not in tf_name:
            continue

        name = tf_name[factor_id]

        try:
            sequences = [
                str(record.seq).lower()
                for record in SeqIO.parse(filepath, "fasta")
            ]

            if not sequences:
                continue

            sequence_length = len(sequences[0])

        except Exception:
            continue

        part_size = sequence_length // 3

        position_counts = {
            i: {'a': 0, 't': 0, 'g': 0, 'c': 0}
            for i in range(part_size, 2 * part_size)
        }

        empty_el = 0

        for seq in sequences:

            count = seq[part_size:2 * part_size].count("-")

            if count * 1.5 > part_size:
                empty_el += 1
                continue

            for i in range(part_size, 2 * part_size):
                if seq[i] in position_counts[i]:
                    position_counts[i][seq[i]] += 1

        if empty_el > 500:
            continue

        consensus = ''

        for pos, counts in position_counts.items():
            most_common = max(counts, key=counts.get)
            consensus += most_common

        tf_ic.setdefault(name, []).append(consensus)


final_tf_ic = {}

for name, consensuses in tf_ic.items():

    lengths = set(len(c) for c in consensuses)

    if len(lengths) == 1:
        final_tf_ic[name] = consensuses


palindromic_results = []

for name, sequences in final_tf_ic.items():

    length = len(sequences[0])

    position_counts = {
        i: {'a': 0, 't': 0, 'g': 0, 'c': 0}
        for i in range(length)
    }

    for seq in sequences:
        for i in range(length):
            if seq[i] in position_counts[i]:
                position_counts[i][seq[i]] += 1

    ic_count = {}
    consensus = {}

    for pos, counts in position_counts.items():

        total = sum(counts.values())

        if total == 0:
            continue

        consensus[pos] = max(counts, key=counts.get)

        entropy = 0

        for base in ['a', 't', 'g', 'c']:

            p = counts[base] / total

            if p > 0:
                entropy -= p * np.log2(p)

        correction = 3 / (2 * np.log(2) * total)

        ic = 2 - entropy - correction

        ic_count[pos] = ic

    consensus_seq = ''.join(
        consensus[pos] for pos in sorted(consensus)
    )

    pairs = [
        (i, length - 1 - i)
        for i in range(length // 2)
    ]

    valuable_pairs = 0
    palindromic_pairs = 0

    for pos1, pos2 in pairs:

        if (
            pos1 not in ic_count
            or pos2 not in ic_count
            or ic_count[pos1] < ic_threshold
            or ic_count[pos2] < ic_threshold
        ):
            continue

        valuable_pairs += 1

        letter1 = consensus_seq[pos1]
        letter2 = consensus_seq[pos2]

        if complement.get(letter1) == letter2:
            palindromic_pairs += 1

    if valuable_pairs == 0:
        continue

    palindromic_positions = palindromic_pairs * 2

    palindromic_ratio = palindromic_positions / length

    palindromic_results.append({
        'regulatorName': name,
        'palindromic_ratio': palindromic_ratio
    })



pal_df = pd.DataFrame(palindromic_results)

mean_df = pd.read_csv('results/E_coli/tf_mean.tsv', sep='\t')

mean_df = mean_df[
    ['regulatorName', 'mean_in_site', 'mean_out_site']
]

final_df = mean_df.merge(
    pal_df,
    on='regulatorName',
    how='inner'
)

numeric_cols = ['mean_in_site', 'mean_out_site', 'palindromic_ratio']

final_df[numeric_cols] = final_df[numeric_cols].round(4)

final_df.to_csv('results/E_coli/tf_with_palindromic_ratio.tsv', sep='\t', index=False)
