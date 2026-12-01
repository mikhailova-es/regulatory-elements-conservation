import os
import subprocess
from itertools import product
from Bio import SeqIO
import shutil
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

phylo_files = os.listdir("data/E_coli/phylogroups/")

folder_paths = ['intermediate_data/E_coli/intergenic_regions/ortologs_divergons_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_sinvergons+_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_sinvergons-_align/tf_factors_alignments/', 
                'intermediate_data/E_coli/intergenic_regions/ortologs_convergons_align/tf_factors_alignments/']

def count_pol(result, start, end):
    part_count = 0
    for i in range(start, end):
        if result[i] > 1:
            part_count += 1 
    return part_count
 

tf = {}

with open('data/E_coli/regulatory_elements/tf-factors.tsv', 'r') as inp:
    for line in inp:
        idd = line.split('\t')[0].strip()
        tf[idd]  = line.strip()

for phylo_file in phylo_files:
    selected_genomes = []
    with open("split_files/" + phylo_file, 'r') as phylo:
        for line in phylo:
            genome = line.split('\t')[0].strip()[0:-4]
            selected_genomes.append(genome)
    out_name = "results/E_coli/tf_ecoli_" + phylo_file[0:-4] + ".tsv"
    with open(out_name, 'w') as out1:
        print("riId	regulatorName	seq	class	gene	sigma	reg_gene	confidenceLevel	in_site	left_site	right_site	size	ort	mezhgen	orientation	mean_x	mean_y	sd_low	sd_up",file=out1)
        for folder_path in folder_paths:
            dir_names = os.listdir(folder_path)

            for file in dir_names:
                empty_el = 0
                mezh_gen = ('_'.join(file.split('_')[0:-3]))
                orientation = file.split('_')[-1]
                out_file = folder_path + '/' + file 
                name = file.split('_')[-3].strip()
                try:
                    sequences = [str(record.seq) for record in SeqIO.parse(out_file, "fasta") if record.id in selected_genomes]
                    sequence_length = len(sequences[0])
                except:
                    continue

                if not sequences:
                    continue
                
                size = len(sequences)
                print(size)
                part_size = int(sequence_length / 3)
                position_counts = {}

                for i in range(sequence_length):
                    position_counts[i] = {'a' : 0, 't' : 0, 'g' : 0, 'c' : 0, '-' : 0}

                for seq in sequences:
                    count = seq[part_size: 2 * part_size].count("-")
                    if count * 1.5 > part_size:
                        empty_el += 1
                        continue

                    for i in range(sequence_length):
                        if seq[i] in position_counts[i]:
                            position_counts[i][seq[i]] += 1
                if empty_el > 1:
                    if name in tf:
                        print(empty_el, tf[name], folder_path, mezh_gen, orientation)
                if empty_el > 150:
                    continue
                result = {}
                pos = 0
                for key, counts in position_counts.items():
                    most_common_letter = max(counts, key=counts.get)
                    total_count = 0
                    for letter, value in counts.items():
                        if letter != most_common_letter:
                            total_count += value

                    result[pos] = total_count
                    pos += 1

                        
                first_part_count = count_pol(result, 0, part_size)
                second_part_count = count_pol(result, part_size, 2 * part_size)
                third_part_count = count_pol(result, 2 * part_size, 3 * part_size)
                total_pol = first_part_count + second_part_count + third_part_count

                x_random_list = []
                y_random_list = []
                log_ratios = []
                deviations = []
                for i in range(5000):
                    random_positions = np.random.choice(sequence_length, size=total_pol, replace=False)
                    poly_in_left = sum(1 for pos in random_positions if pos < part_size)
                    poly_in_site = sum(1 for pos in random_positions if part_size <= pos < part_size * 2)
                    poly_in_right = sum(1 for pos in random_positions if pos >= part_size * 2)
        
                    x_random = poly_in_site / part_size
                    y_random = (poly_in_left + poly_in_right) / (2 * part_size)
                    x_random_list.append(x_random)
                    y_random_list.append(y_random)
                    d = (y_random - x_random) / np.sqrt(2)
                    deviations.append(d)


                x_random_list = np.array(x_random_list)
                y_random_list = np.array(y_random_list)
                deviations = np.array(deviations)

                mean_x = np.mean(x_random_list)
                mean_y = np.mean(y_random_list)

                median_x = np.median(x_random_list)
                median_y = np.median(y_random_list)

                mean_d = np.mean(deviations)
                sd_d = np.std(deviations)

                lower_sd = mean_d - sd_d
                upper_sd = mean_d + sd_d

                lower_percentile = np.percentile(deviations, 2.5)
                upper_percentile = np.percentile(deviations, 97.5)
                in_site = second_part_count/part_size

                if orientation == '1':
                    left_site = first_part_count/part_size
                    right_site = third_part_count/part_size

                else:
                    right_site = first_part_count/part_size
                    left_site = third_part_count/part_size
                
                if name in tf:
                    print(tf[name], in_site, left_site, right_site, size, folder_path, mezh_gen, orientation, mean_x, mean_y, lower_sd, upper_sd, sep = '\t', file =out1)
