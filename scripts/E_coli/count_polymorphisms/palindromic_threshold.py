import os
from Bio import SeqIO
import numpy as np
import matplotlib.pyplot as plt

folder_paths = ['intermediate_data/E_coli/intergenic_regions/ortologs_divergons_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_sinvergons+_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_sinvergons-_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_convergons_align/tf_factors_alignments/']


thresholds = np.round(np.arange(0.2, 1.5, 0.1), 2)

results = {
    threshold: {
        'valuable': [],
        'palindromic': []
    }
    for threshold in thresholds
}

complement = {
    'a': 't',
    't': 'a',
    'g': 'c',
    'c': 'g'
}
tf_name = {}
tf_ic ={}

with open('data/E_coli/regulatory_elements/tf-factors.tsv', 'r') as inp:
    for line in inp:
        idd = line.split('\t')[0].strip()
        tf_name[idd] = line.strip().split('\t')[1]

for folder_path in folder_paths:
    for file in os.listdir(folder_path):

        out_file = os.path.join(folder_path, file)
        id =  file.split('_')[-3].strip()
        try:
            name = tf_name[id]
        except:
            continue
        try:
            sequences = [
                str(record.seq).lower()
                for record in SeqIO.parse(out_file, "fasta")
            ]
            if not sequences:
                continue
            sequence_length = len(sequences[0])
        except:
            continue

        empty_el = 0
        part_size = sequence_length // 3

        position_counts = {
            i: {'a': 0, 't': 0, 'g': 0, 'c': 0}
            for i in range(part_size, 2 * part_size)
        }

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
        for key, counts in position_counts.items():
            most_common_letter = max(counts, key=counts.get)
            consensus += most_common_letter
        if name in tf_ic:
            tf_ic[name].append(consensus)
        else:
            tf_ic[name] = [consensus]
final_tf_ic = {}


from collections import Counter

final_tf_ic = {}


for name, consensuses in tf_ic.items():
        
    lengths = set(len(c) for c in consensuses)
    

    if len(lengths) == 1:
        final_tf_ic[name] = consensuses
all_ic = []

for key, value in final_tf_ic.items():
    leng = len(value[0])
    position_counts = {
            i: {'a': 0, 't': 0, 'g': 0, 'c': 0}
            for i in range(leng)
        }

    for seq in value:

        for i in range(leng):
                if seq[i] in position_counts[i]:
                    position_counts[i][seq[i]] += 1


    ic_count = {}

    consensus = {}

    for pos, counts in position_counts.items():
        consensus[pos] = max(counts, key=counts.get)

        total = sum(counts.values())
        entropy = 0

        for base in ['a', 't', 'g', 'c']:
            p = counts[base] / total
            if p > 0:
                entropy -= p * np.log2(p)

        correction = 3 / (2 * np.log(2) * total)
        ic = 2 - entropy - correction
        ic_count[pos] = ic

    consensus_seq = ''.join(consensus[pos] for pos in sorted(consensus))


    for threshold in thresholds:
        valuable = sum(1 for value in ic_count.values() if value >= threshold)

        palindromic = 0
        valuable_pair = 0
        leng = len(consensus_seq)
        pairs = [(i, leng - 1 - i) for i in range(leng // 2)]

        for pos1, pos2 in pairs:
            letter1 = consensus_seq[pos1]
            letter2 = consensus_seq[pos2]
            if ic_count[pos1] >= threshold and ic_count[pos2] >= threshold:
                valuable_pair += 1
                if complement[letter1] == letter2:
                    palindromic += 1
        if valuable_pair > 0:
            palindromic_fraction = palindromic / valuable_pair

            results[threshold]['palindromic'].append(palindromic_fraction)
            results[threshold]['valuable'].append(valuable / len(consensus_seq))

n = len(thresholds)
ncols = min(5, n)
nrows = int(np.ceil(n / ncols))

fig, axes = plt.subplots(
    nrows, ncols,
    figsize=(5*ncols, 5*nrows),
    sharex=True, sharey=True, squeeze=False
)
axes = axes.ravel()

for ax, t in zip(axes, thresholds):
    ax.scatter(
        results[t]['valuable'],
        results[t]['palindromic'],
        s=28, alpha=0.7
    )
    ax.set_title(
        f'IC ≥ {t:.1f}  (n={len(results[t]["valuable"])})',
        fontsize=18
    )
    ax.tick_params(axis='both', labelsize=17)
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-0.05, 1.05)

for ax in axes[n:]:
    ax.axis('off')

fig.supxlabel('Fraction of informative pairs', fontsize=22)
fig.supylabel(
    'Fraction of palindromic pairs among informative pairs',
    fontsize=22
)

plt.tight_layout()
fig.savefig('figures/palindromicity_IC_thresholds.png', dpi=300, bbox_inches='tight')
plt.show()
